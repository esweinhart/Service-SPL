"""
ServiceSPL - pro sound level meter for Mac and Windows.

Main meter + Leq / Ln statistics, calibration wizard with per-mic profiles (UMIK-style cal files),
1/3-octave RTA + spectrogram, OSHA/NIOSH dosimeter, pink-noise speaker calibration,
session logging with markers and alarms (CSV + PDF report), mini meter, menu-bar meter, web view.

Requires: numpy, scipy, PySide6, sounddevice
Optional on Mac: pyobjc-framework-Cocoa (live number in the menu bar)
"""

import sys, os, re, json, time, csv, queue, math, datetime, socket, threading, base64, collections, array, copy
import struct, subprocess, ctypes, urllib.request, urllib.parse, urllib.error, ssl
from http.server import ThreadingHTTPServer, BaseHTTPRequestHandler
import numpy as np
from scipy import signal
from PySide6 import QtCore, QtGui, QtWidgets, QtSvg

os.environ.setdefault("SD_ENABLE_ASIO", "1")  # show ASIO drivers (Waves SoundGrid, Focusrite ASIO)
try:
    import sounddevice as sd
except Exception:  # PortAudio missing -> simulator only
    sd = None

APP_NAME = "ServiceSPL"
APP_VERSION = "2.5.2"
if sys.platform == "darwin":
    _CFG_BASE = os.path.expanduser("~/Library/Application Support")
else:
    _CFG_BASE = os.environ.get("APPDATA", os.path.expanduser("~"))
CFG_DIR = os.path.join(_CFG_BASE, "ServiceSPL")
CFG_PATH = os.path.join(CFG_DIR, "config.json")
OLD_CFG_PATH = os.path.join(_CFG_BASE, "SPLMonitor", "config.json")   # settings from the "SPL Monitor" days
SIM_NAME = "Simulated pink noise (test)"
SIM_CAL_NAME = "Simulated 94 dB calibrator (test)"
SIM_OUT = "Simulated (no audio out)"

ALARM_METRICS = ["LAS (live)", "LAeq 1 min", "LAeq long", "LCeq long", "LCpeak", "LAFmax",
                 "OSHA HC dose %", "NIOSH dose %"]

DEFAULTS = dict(
    device=None, channel=1, warn_gap=5.0, alarm=100.0, main_weight="A", main_time="S",
    long_leq_min=15, log_interval=1, thumb_src="live", web_port=8080, mini_on_top=True, mini_pos=None,
    log_dir=os.path.join(os.path.expanduser("~"), "Documents", "SPL Logs"),
    profiles={"Default": dict(offset=120.0, calibrated=False, cal_info="", method="", date="",
                              cal_points=None, cal_file="", use_curve=True, sens_factor=None,
                              serial="", device_hint="", auto_select=False)},
    profile="Default",
    theme="auto", meter_style="history", history_secs=300,
    menubar=True, menubar_style="dot",
    alarm_beep=True,
    alarm_rules=[dict(on=True, metric="LAeq long", thr=100.0),
                 dict(on=True, metric="LCpeak", thr=135.0),
                 dict(on=False, metric="LCeq long", thr=115.0)],
    rta_weight="Z", rta_speed="F", rta_view="Bars", rta_scale="Auto", rta_res=3, rta_peak="Falling",
    rta_target="Off", rta_feedback=True, rta_ref=None, spec_top=100.0, spec_range=70.0,
    noise=dict(out_device=None, channels="Left + Right", level=-20.0),
    session_view=600, venue="", operator="",
    companion_on=False, companion_host="127.0.0.1", companion_port=12321, companion_button="", companion_layout="one",
    ndi_name="ServiceSPL", ndi_size="1280x720", ndi_transparent=False, ndi_lib="",
    autosave_dir="", autosave_reports=True, schedule=[],
    pink_source="app", pink_target=85.0,
    pco_app_id="", pco_target=95.0, pco_service_type=None, pco_note=False,
    win_geom=None, dock_state=None, bar_order={}, popups={}, vu_skin=False, compact="auto", mini_graph=False,
    # level targets (shown as a band + "in range" note on the meter, mini meter and session graph)
    targets=[dict(name="Worship", lo=80.0, hi=90.0), dict(name="Speaking", lo=65.0, hi=70.0)],
    target="Worship", target_src="leq1m",
)

TARGET_SRCS = {"leq1m": "LAeq 1 min (steady, recommended)", "live": "Live meter (moves with every hit)"}


def target_state(v, tg):
    """'under' / 'in' / 'over' for a level against a target dict (None when there's no reading or target)."""
    if tg is None or v is None or not np.isfinite(v):
        return None
    return "under" if v < tg["lo"] else "over" if v > tg["hi"] else "in"


def target_label(tg):
    return f"{tg['name']} {tg['lo']:g}–{tg['hi']:g} dB" if tg else "No target"

# ---------------------------------------------------------------- DSP ----

def weighting_sos(kind, fs):
    """IEC 61672 A / C weighting as a digital SOS filter (normalised to 0 dB @ 1 kHz)."""
    if kind == "Z":
        return None
    f1, f2, f3, f4 = 20.598997, 107.65265, 737.86223, 12194.217
    w1, w2, w3 = (2 * np.pi * f for f in (f1, f2, f3))
    w4 = 2 * fs * np.tan(np.pi * f4 / fs)  # pre-warped HF pole -> within Class 1 tolerance to 12.5 kHz
    den = np.polymul([1, 2 * w4, w4 ** 2], [1, 2 * w1, w1 ** 2])
    if kind == "A":
        num = [w4 ** 2, 0, 0, 0, 0]
        den = np.polymul(np.polymul(den, [1, w3]), [1, w2])
    else:  # C
        num = [w4 ** 2, 0, 0]
    b, a = signal.bilinear(num, den, fs)
    sos = signal.tf2sos(b, a)
    _, h = signal.sosfreqz(sos, worN=[1000.0], fs=fs)
    sos[0, :3] /= abs(h[0])
    return sos


def weighting_db(kind, f):
    """Analog IEC 61672 weighting in dB (used to weight RTA bands for display)."""
    f = np.asarray(f, dtype=float)
    if kind == "Z":
        return np.zeros_like(f)
    f1, f2, f3, f4 = 20.598997, 107.65265, 737.86223, 12194.217

    def c(f):
        return 20 * np.log10(f4 ** 2 * f ** 2 / ((f ** 2 + f1 ** 2) * (f ** 2 + f4 ** 2)))

    def a(f):
        return 20 * np.log10(f4 ** 2 * f ** 4 / ((f ** 2 + f1 ** 2) * np.sqrt(f ** 2 + f2 ** 2)
                                                * np.sqrt(f ** 2 + f3 ** 2) * (f ** 2 + f4 ** 2)))
    g = a if kind == "A" else c
    return g(f) - g(np.array(1000.0))


class TruePeak:
    """4x oversampled peak detector so LCpeak catches inter-sample peaks."""
    def __init__(self, up=4, half_taps=12):
        self.up = up
        self.h = signal.firwin(2 * up * half_taps + 1, 0.9 / up) * up
        self.keep = len(self.h) // up + 1
        self.tail = np.zeros(self.keep)

    def peak_sq(self, x):
        xx = np.concatenate([self.tail, x])
        self.tail = xx[-self.keep:]
        y = signal.upfirdn(self.h, xx, up=self.up)[len(self.h):len(xx) * self.up]
        return float(np.max(y * y)) if len(y) else 0.0


def _num(tok):
    return float(tok.replace(",", ".")) if re.fullmatch(r"[-+]?\d+,\d+", tok) else float(tok)


def parse_cal_file(path):
    """Read a microphone calibration file.
    Works with UMIK / UMM-6 (miniDSP), REW .cal/.frd, Audix TM1 (and other analog measurement mics), Dayton EMM-6
    and plain CSV exports.
    Header examples:  "Sens Factor =-0.7716dB, AGain =18dB, SERNO: 7023270"   (UMIK)
                      "Audix TM1  Serial: 12345  Sensitivity: 9.4 mV/Pa"       (TM1 / analog mics)
    Data lines:       <freq Hz> <dB> [phase], separated by spaces, tabs, commas or semicolons
                      (European decimal commas like "1000,0;-0,25" are fine too)."""
    pts, sens, serial, again, mv_pa, model = [], None, "", None, None, ""
    with open(path, encoding="utf-8-sig", errors="replace") as f:
        lines = f.read().replace("\r", "\n").split("\n")
    for line in lines:
        s = line.strip().strip('"').strip()
        if not s:
            continue
        m = re.search(r"Sens\s*Factor\s*=\s*([-+]?\d+(?:\.\d+)?)", s, re.I)
        if m:
            sens = float(m.group(1))
        m = re.search(r"(?:SERNO|S/N|SN|Serial(?:\s*(?:No\.?|Number|#))?)\s*[:#=]?\s*#?\s*([A-Za-z0-9][\w-]*)", s, re.I)
        if m and not serial and not s[0].isdigit():
            serial = m.group(1)
        m = re.search(r"AGain\s*=\s*([-+]?\d+(?:\.\d+)?)", s, re.I)
        if m:
            again = float(m.group(1))
        m = re.search(r"([-+]?\d+(?:[.,]\d+)?)\s*mV\s*/\s*Pa", s, re.I)
        if m:
            mv_pa = _num(m.group(1))
        else:
            m = re.search(r"([-+]?\d+(?:[.,]\d+)?)\s*dBV(?:\s*/\s*Pa|\s*re\.?\s*1\s*V\s*/\s*Pa)?", s, re.I)
            if m and "sens" in s.lower():
                mv_pa = 1000 * 10 ** (_num(m.group(1)) / 20)
        m = re.search(r"\b(TM-?1|TM-?2|M-?\d{2,}|EMM-?6|UMIK-?\d|UMM-?6|ECM-?8000|M30|M50|8030|M23|M2211|M2230|C-?\d+)\b",
                      s, re.I)
        if m and not model:
            model = m.group(1).upper()
        first = s[0]
        if first.isdigit() or (first in "+-." and len(s) > 1 and (s[1].isdigit() or s[1] in ".,")):
            if ";" in s:
                tok = [t for t in re.split(r"[;\s]+", s) if t]
            elif "\t" in s or re.search(r"\d,\d+\s+[-+]?\d", s):
                tok = [t for t in re.split(r"[\t ]+", s) if t]
            else:
                tok = [t for t in re.split(r"[\s,]+", s) if t]
            try:
                fr, g = _num(tok[0]), _num(tok[1])
            except (ValueError, IndexError):
                continue
            if fr > 0 and math.isfinite(g):
                pts.append([fr, g])
    if len(pts) < 2:
        raise ValueError("No frequency / dB pairs found in that file.")
    pts.sort(key=lambda p: p[0])
    uniq = []
    for p in pts:                       # drop repeated frequencies
        if not uniq or p[0] > uniq[-1][0]:
            uniq.append(p)
    pts = uniq
    if len(pts) < 2:
        raise ValueError("No frequency / dB pairs found in that file.")
    # Some files give the absolute response (e.g. 94.1 dB) instead of a deviation: make it relative to 1 kHz.
    g = np.array([p[1] for p in pts])
    if np.median(np.abs(g)) > 30:
        ref = float(np.interp(3.0, np.log10([p[0] for p in pts]), g))
        pts = [[p[0], p[1] - ref] for p in pts]
    return dict(points=pts, sens_factor=sens, serial=serial, again=again, mv_pa=mv_pa, model=model,
                name=os.path.basename(path))


class CalFilter:
    """Linear-phase FIR that applies the inverse of a mic calibration curve."""
    def __init__(self, points, fs):
        f = np.array([p[0] for p in points], float)
        g = np.array([p[1] for p in points], float)
        n = int(fs / 12) | 1
        nf = 2 ** int(math.ceil(math.log2(n))) + 1
        grid = np.linspace(0, fs / 2, nf)
        corr = -np.interp(np.log10(np.clip(grid, f[0], f[-1])), np.log10(f), g)
        corr = np.clip(corr, -20, 20)
        self.h = signal.firwin2(n, grid, 10 ** (corr / 20), fs=fs, nfreqs=nf)
        self.hist = np.zeros(n - 1)

    def process(self, x):
        xx = np.concatenate([self.hist, x])
        self.hist = xx[-(len(self.h) - 1):]
        return signal.fftconvolve(xx, self.h, mode="valid")


RTA_LABELS = ["20", "25", "31.5", "40", "50", "63", "80", "100", "125", "160", "200", "250", "315", "400",
              "500", "630", "800", "1k", "1.25k", "1.6k", "2k", "2.5k", "3.15k", "4k", "5k", "6.3k", "8k",
              "10k", "12.5k", "16k", "20k"]


def band_label(fc):
    """Short label for a band centre: 63, 125, 1.25k, 12.5k ..."""
    if fc < 100:
        return f"{fc:.1f}".rstrip("0").rstrip(".")
    if fc < 1000:
        return f"{fc:.0f}"
    k = fc / 1000
    return (f"{k:.2f}" if k < 10 else f"{k:.1f}").rstrip("0").rstrip(".") + "k"


RTA_RES = {"1/1": 1, "1/3": 3, "1/6": 6, "1/12": 12}


try:
    # scipy's own filter loop. signal.sosfilt() wraps it in ~60 us of argument checks per call, which is most of
    # the RTA's cost: up to 120 bands x 47 blocks a second.
    from scipy.signal._sosfilt import _sosfilt as _sos_kernel
except ImportError:
    _sos_kernel = None


def sos_run(sos, x, zi):
    """signal.sosfilt for one float64 block; zi has shape (1, sections, 2) and is updated in place."""
    if _sos_kernel is not None:
        y = np.array(x, dtype=np.float64, ndmin=2, order="C")        # a copy: the kernel works in place
        _sos_kernel(sos, y, zi)
        return y[0]
    y, zi[0] = signal.sosfilt(sos, x, zi=zi[0])
    return y


class OctaveBank:
    """IEC 61260 style 1/b-octave bank (base-10, 6th-order Butterworth bands), 20 Hz - 20 kHz.
    b = 1, 3, 6 or 12. Odd b: bands centred on 1 kHz; even b: 1 kHz sits on a band edge (IEC 61260)."""
    def __init__(self, fs, frac=3):
        self.fs, self.frac = fs, frac
        self.fc, self.labels, self.sos = [], [], []
        G = 10 ** 0.3
        for n in range(-24 * frac, 24 * frac):
            x = n / frac if frac % 2 else (2 * n + 1) / (2 * frac)
            fc = 1000.0 * G ** x
            if fc < 17.5 or fc > 21000:
                continue
            lo, hi = fc * G ** (-1 / (2 * frac)), fc * G ** (1 / (2 * frac))
            if hi >= 0.49 * fs:
                break
            self.fc.append(fc)
            if frac == 3 and -17 <= n <= 13:
                self.labels.append(RTA_LABELS[n + 17])
            elif frac == 1 and -17 <= 3 * n <= 13:
                self.labels.append(RTA_LABELS[3 * n + 17])
            else:
                self.labels.append(band_label(fc))
            self.sos.append(signal.butter(3, [lo, hi], btype="bandpass", fs=fs, output="sos"))
        self.sos = [np.ascontiguousarray(s, dtype=np.float64) for s in self.sos]
        self.zi = [np.zeros((1, s.shape[0], 2)) for s in self.sos]
        nb = len(self.fc)
        self.fast = np.full(nb, 1e-20)
        self.slow = np.full(nb, 1e-20)
        self.reset_leq()

    def reset_leq(self):
        self.leq_sum = np.zeros(len(self.fc))
        self.leq_n = 0

    def process(self, x):
        n = len(x)
        dt = n / self.fs
        af, a_s = 1 - math.exp(-dt / 0.125), 1 - math.exp(-dt / 1.0)
        for i, sos in enumerate(self.sos):
            y = sos_run(sos, x, self.zi[i])
            e = float(np.dot(y, y))
            self.leq_sum[i] += e
            e /= n
            self.fast[i] += af * (e - self.fast[i])
            self.slow[i] += a_s * (e - self.slow[i])
        self.leq_n += n

    def levels(self, speed):
        if speed == "Leq":
            return self.leq_sum / max(self.leq_n, 1)
        return self.fast if speed == "F" else self.slow


class ThirdOctaveBank(OctaveBank):
    """The classic 31-band 1/3-octave bank (room EQ, tests)."""
    def __init__(self, fs):
        super().__init__(fs, 3)


class Dosimeter:
    """Noise dose per OSHA / NIOSH style criteria (criterion level, exchange rate, threshold)."""
    def __init__(self, name, criterion, exchange, threshold, desc):
        self.name, self.criterion, self.exchange, self.threshold, self.desc = name, criterion, exchange, threshold, desc
        self.reset()

    def reset(self):
        self.dose = 0.0          # fraction, 1.0 = 100 %
        self.elapsed = 0.0
        self.peak_over = False

    def add(self, level, dt):
        self.elapsed += dt
        if np.isfinite(level) and level >= self.threshold:
            t_allowed = 8 * 3600.0 / 2 ** ((level - self.criterion) / self.exchange)
            self.dose += dt / t_allowed

    def twa(self):
        if self.dose <= 0:
            return float("nan")
        return self.criterion + self.exchange / math.log10(2) * math.log10(self.dose)

    def projected(self):
        """Projected 8-hour dose in percent at the average rate so far."""
        return self.dose * 100 * 8 * 3600 / self.elapsed if self.elapsed > 60 else float("nan")

    def time_to_full(self):
        if self.dose >= 1:
            return 0.0
        rate = self.dose / self.elapsed if self.elapsed else 0
        return (1 - self.dose) / rate if rate > 0 else float("inf")


def make_dosimeters():
    return [Dosimeter("OSHA PEL", 90, 5, 90, "90 dBA criterion · 5 dB exchange · 90 dB threshold · Slow"),
            Dosimeter("OSHA HC", 90, 5, 80, "Hearing conservation / action level · 80 dB threshold · Slow"),
            Dosimeter("NIOSH", 85, 3, 80, "85 dBA REL · 3 dB exchange · 80 dB threshold")]


class StatLevels:
    """0.1 dB histogram of LAF samples -> L10 / L50 / L90 since reset."""
    LO, HI, STEP = -60.0, 200.0, 0.1

    def __init__(self):
        self.hist = np.zeros(int((self.HI - self.LO) / self.STEP) + 1, np.int64)
        self.n = 0

    def add(self, levels):
        if len(levels):
            idx = np.clip(((np.asarray(levels) - self.LO) / self.STEP).astype(int), 0, len(self.hist) - 1)
            np.add.at(self.hist, idx, 1)
            self.n += len(levels)

    def ln(self, pct):
        if not self.n:
            return float("nan")
        c = np.cumsum(self.hist[::-1])
        i = int(np.searchsorted(c, pct / 100.0 * self.n))
        return self.HI - i * self.STEP


def ln_of(samples, pct):
    """Level exceeded pct % of the time."""
    return float(np.percentile(samples, 100 - pct)) if len(samples) else float("nan")


class Engine:
    """All metering maths. Feed it mono float blocks via process()."""
    HIST_MAX = 7200          # 2 h of per-second data
    LN_RATE = 10             # LAF samples per second for L10 / L90

    def __init__(self, fs, offset, long_min, cal_points=None):
        self.fs = fs
        self.offset = offset
        self.long_min = long_min
        self.calfilt = CalFilter(cal_points, fs) if cal_points else None
        self.sos = {k: weighting_sos(k, fs) for k in "ACZ"}
        self.zi = {k: (np.zeros((s.shape[0], 2)) if s is not None else None)
                   for k, s in self.sos.items()}
        self.alpha = {"F": 1 - math.exp(-1 / (0.125 * fs)), "S": 1 - math.exp(-1 / (1.0 * fs))}
        self.tz = {(k, t): np.zeros(1) for k in "ACZ" for t in "FS"}
        self.cur = {(k, t): 1e-20 for k in "ACZ" for t in "FS"}
        self.hist_sum = {k: [] for k in "ACZ"}
        self.hist_n = []
        self.laf_hist = collections.deque(maxlen=self.HIST_MAX)
        self.records = []
        self.tp = TruePeak()
        self.ln_step = max(1, fs // self.LN_RATE)
        self.samples = 0
        self.rta = None          # ThirdOctaveBank when the RTA panel is visible
        self.extra = []          # more banks (room EQ measurements)
        self.tap = None          # list of corrected blocks for the spectrogram
        self.rec = None          # list of corrected blocks while a room measurement records
        self.dose = make_dosimeters()
        self.cal_target = 0
        self.cal_sum = 0.0
        self.cal_n = 0
        self.cal_weight = "Z"
        self.reset_stats()
        self._new_second()

    # --- helpers
    def L(self, ms):
        return 10 * math.log10(max(ms, 1e-20)) + self.offset

    def reset_stats(self):
        self.tot_sum = {k: 0.0 for k in "ACZ"}
        self.tot_n = 0
        self.max_af = 1e-20
        self.max_pk = 1e-20
        self.stat = StatLevels()
        self.reset_time = time.time()

    def reset_dose(self):
        for d in self.dose:
            d.reset()

    def _new_second(self):
        self.sec_sum = {k: 0.0 for k in "ACZ"}
        self.sec_n = 0
        self.sec_pk = 1e-20
        self.sec_maxaf = 1e-20
        self.sec_laf = []

    # --- main processing
    def process(self, x):
        x = np.asarray(x, dtype=np.float64)
        n = len(x)
        if n == 0:
            return
        if self.calfilt is not None:
            x = self.calfilt.process(x)
        if self.tap is not None:
            self.tap.append(x)
            del self.tap[:-400]
        if self.rec is not None:
            self.rec.append(x.copy())
        if self.rta is not None:
            self.rta.process(x)
        for b in self.extra:
            b.process(x)
        blk_a = 0.0
        for k in "ACZ":
            if self.sos[k] is None:
                xw = x
            else:
                xw, self.zi[k] = signal.sosfilt(self.sos[k], x, zi=self.zi[k])
            sq = xw * xw
            for t in "FS":
                a = self.alpha[t]
                y, self.tz[(k, t)] = signal.lfilter([a], [1.0, a - 1.0], sq, zi=self.tz[(k, t)])
                self.cur[(k, t)] = float(y[-1])
                if k == "A" and t == "F":
                    self.sec_maxaf = max(self.sec_maxaf, float(y.max()))
                    self.max_af = max(self.max_af, self.sec_maxaf)
                    i0 = (-self.samples) % self.ln_step
                    picks = y[i0::self.ln_step]
                    if len(picks):
                        self.sec_laf.extend((10 * np.log10(np.maximum(picks, 1e-20)) + self.offset).tolist())
            s = float(sq.sum())
            self.sec_sum[k] += s
            self.tot_sum[k] += s
            if k == "A":
                blk_a = s / n
            if k == "C":
                self.sec_pk = max(self.sec_pk, float(sq.max()), self.tp.peak_sq(xw))
            if k == self.cal_weight and self.cal_target:
                self.cal_sum += s
                self.cal_n += n
        dt = n / self.fs
        las, laeq = self.L(self.cur[("A", "S")]), self.L(blk_a)
        self.dose[0].add(las, dt)
        self.dose[1].add(las, dt)
        self.dose[2].add(laeq, dt)
        self.samples += n
        self.sec_n += n
        self.tot_n += n
        self.max_pk = max(self.max_pk, self.sec_pk)
        if self.L(self.sec_pk) >= 140:
            for d in self.dose:
                d.peak_over = True
        if self.sec_n >= self.fs:
            self._close_second()

    def _close_second(self):
        for k in "ACZ":
            self.hist_sum[k].append(self.sec_sum[k])
            del self.hist_sum[k][:-self.HIST_MAX]
        self.hist_n.append(self.sec_n)
        del self.hist_n[:-self.HIST_MAX]
        laf = np.array(self.sec_laf, np.float32)
        self.laf_hist.append(laf)
        self.stat.add(laf)
        L, c, sn = self.L, self.cur, self.sec_n
        lw = int(self.long_min * 60)
        win = self.ln_window(lw)
        self.records.append({
            "time": time.time(),
            "LAS": L(c["A", "S"]), "LAF": L(c["A", "F"]),
            "LCS": L(c["C", "S"]), "LZS": L(c["Z", "S"]),
            "LAeq1s": L(self.sec_sum["A"] / sn), "LCeq1s": L(self.sec_sum["C"] / sn),
            "LZeq1s": L(self.sec_sum["Z"] / sn),
            "LAeq1m": self.leq("A", 60), "LCeq1m": self.leq("C", 60),
            "LAeqLong": self.leq("A", lw), "LCeqLong": self.leq("C", lw),
            "LCpeak1s": L(self.sec_pk), "LAFmax1s": L(self.sec_maxaf),
            "LAF10": laf,
            "L10": ln_of(win, 10), "L50": ln_of(win, 50), "L90": ln_of(win, 90),
            "doseOSHA": self.dose[1].dose * 100, "doseNIOSH": self.dose[2].dose * 100,
            "dosePEL": self.dose[0].dose * 100,
        })
        self._new_second()

    def ln_window(self, secs):
        n = min(secs, len(self.laf_hist))
        if not n:
            return np.zeros(0)
        return np.concatenate([self.laf_hist[-i] for i in range(n, 0, -1)])

    def leq(self, k, secs):
        if not self.hist_n:
            return float("nan")
        return self.L(sum(self.hist_sum[k][-secs:]) / sum(self.hist_n[-secs:]))

    def level(self, k, t):
        return self.L(self.cur[(k, t)])

    def leq_total(self, k):
        return self.L(self.tot_sum[k] / self.tot_n) if self.tot_n else float("nan")

    # --- calibration
    def begin_cal(self, seconds=5.0, weight="Z"):
        self.cal_sum, self.cal_n = 0.0, 0
        self.cal_weight = weight
        self.cal_target = int(seconds * self.fs)

    @property
    def cal_done(self):
        return bool(self.cal_target) and self.cal_n >= self.cal_target

    @property
    def cal_progress(self):
        return min(1.0, self.cal_n / self.cal_target) if self.cal_target else 0.0

    def finish_cal(self):
        """Returns the raw (un-offset) level of the calibration period."""
        ms = self.cal_sum / max(self.cal_n, 1)
        self.cal_target = 0
        return 10 * math.log10(max(ms, 1e-20))


def make_pink(fs, lo, hi, rms_dbfs, seconds=10.0, seed=1):
    """Seamless loop of band-limited pink noise. Level is AES17 dBFS RMS (full-scale sine = 0 dBFS)."""
    n = 2 ** int(round(math.log2(fs * seconds)))
    rng = np.random.default_rng(seed)
    f = np.fft.rfftfreq(n, 1 / fs)
    spec = rng.standard_normal(len(f)) + 1j * rng.standard_normal(len(f))
    mag = np.zeros(len(f))
    band = (f >= lo) & (f <= hi)
    mag[band] = 1 / np.sqrt(f[band])
    x = np.fft.irfft(spec * mag, n)
    x *= (10 ** (rms_dbfs / 20) / math.sqrt(2)) / np.sqrt(np.mean(x * x))
    return x.astype(np.float32)


NOISE_TYPES = {"SMPTE band-limited (500 Hz - 2 kHz)": (500, 2000),
               "Full-band pink (20 Hz - 20 kHz)": (20, 20000),
               "LFE band (20 - 120 Hz)": (20, 120)}


class NoisePlayer:
    """Plays a looping noise buffer into one output channel."""
    def __init__(self):
        self.stream = None
        self.buf = None
        self.pos = 0
        self.ch = 0
        self.chs = [0]
        self.gain = 1.0
        self.once = False        # play the buffer once (room measurements), then silence
        self.lock = threading.Lock()

    @property
    def playing(self):
        return self.buf is not None

    def set_buffer(self, buf, once=False):
        """buf: 1-D (same signal on every channel) or 2-D (one column per channel in `chs`)."""
        with self.lock:
            self.buf, self.pos, self.once = buf, 0, once

    @property
    def finished(self):
        return self.buf is not None and self.once and self.pos >= len(self.buf)

    def read(self, n):
        with self.lock:
            if self.buf is None:
                return np.zeros(n, np.float32)
            if self.once:
                seg = self.buf[self.pos:self.pos + n]
                self.pos += len(seg)
                if len(seg) < n:
                    seg = np.concatenate([seg, np.zeros((n - len(seg),) + self.buf.shape[1:], np.float32)])
                return seg * self.gain
            idx = (self.pos + np.arange(n)) % len(self.buf)
            self.pos = (self.pos + n) % len(self.buf)
            return self.buf[idx] * self.gain

    def open(self, device, ch):
        """device None = no audio out (simulator reads the noise directly). ch: one output index or a list
        (e.g. [0, 1] for left + right)."""
        self.close()
        chs = list(ch) if isinstance(ch, (list, tuple)) else [ch]
        self.ch = chs[0]
        self.chs = chs
        if device is None or sd is None:
            return 48000
        info = sd.query_devices(device)
        fs = int(info["default_samplerate"])
        api = sd.query_hostapis(info["hostapi"])["name"]
        nout = info["max_output_channels"]
        if "ASIO" not in api:
            if nout == 1:
                chs = [0]                      # mono output: play it there
            elif max(chs) + 1 > nout:
                raise RuntimeError(f"That output only has {nout} channel(s).")

        def cb(out, frames, t, status):
            out.fill(0)
            x = self.read(frames)
            for j, col in enumerate(range(len(chs)) if "ASIO" in api else chs):
                out[:, col] = x if x.ndim == 1 else x[:, min(j, x.shape[1] - 1)]

        if "ASIO" in api:
            self.stream = sd.OutputStream(device=device, channels=len(chs), samplerate=fs, dtype="float32",
                                          callback=cb, extra_settings=sd.AsioSettings(channel_selectors=chs))
        else:
            self.stream = sd.OutputStream(device=device, channels=nout, samplerate=fs, dtype="float32", callback=cb)
        self.stream.start()
        return fs

    def close(self):
        if self.stream is not None:
            try:
                self.stream.stop(); self.stream.close()
            except Exception:
                pass
        self.stream = None

    def stop(self):
        self.set_buffer(None)
        self.close()


class SimRoom:
    """A pretend church for the simulator: each output channel reaches the mic through its own impulse
    response (direct sound, a reflection, a 1.3 s reverb tail with longer bass decay, two room modes).
    Output 3 and up act like a subwoofer that arrives late and with flipped polarity, so the alignment
    tool has something to find."""
    RT = {63: 2.0, 125: 1.8, 250: 1.6, 500: 1.4, 1000: 1.3, 2000: 1.15, 4000: 0.95, 8000: 0.75}

    def __init__(self, fs, seed=5):
        self.fs = fs
        rng = np.random.default_rng(seed)
        n = int(fs * 2.6)
        t = np.arange(n) / fs
        tail = np.zeros(n)
        for fc, rt in self.RT.items():
            if fc * 1.41 < fs / 2:
                tail += signal.sosfilt(octave_sos(fs, fc), rng.standard_normal(n)) * np.exp(-6.91 * t / rt)
        tail *= np.clip((t - 0.012) / 0.01, 0, 1)       # the reverb builds up after the first reflections
        tail *= 0.75 / math.sqrt(float(np.sum(tail ** 2)))
        vary = seed != 5                                                   # another seat: other level / modes
        dgain = rng.uniform(0.55, 1.5) if vary else 1.0
        level = 10 ** ((rng.uniform(-5, 2) if vary else 0) / 20)
        for f0, g, q in ((56.0, rng.uniform(2, 10) if vary else 7.0, 6.0),
                         (112.0, rng.uniform(-6, 7) if vary else 5.0, 8.0)):     # room modes
            A = 10 ** (g / 40); w0 = 2 * math.pi * f0 / fs; al = math.sin(w0) / (2 * q)
            tail = signal.lfilter([1 + al * A, -2 * math.cos(w0), 1 - al * A],
                                  [1 + al / A, -2 * math.cos(w0), 1 - al / A], tail)
        self.irs = {}
        for ch in range(2):
            h = tail.copy()
            d = int(fs * (0.004 + 0.0006 * ch))
            h[d] += dgain
            h[d + int(fs * 0.0029)] += 0.45 * dgain * (1 if ch == 0 else 0.5)     # a reflection off the stage lip
            self.irs[ch] = h / math.sqrt(float(np.sum(h ** 2))) * level
        sub = np.zeros(n)
        sub[int(fs * 0.0095)] = -1.0                                       # arrives 5.5 ms late, polarity flipped
        sub = signal.sosfilt(signal.butter(4, 90, fs=fs, output="sos"), sub)
        sub = sub + 0.5 * signal.sosfilt(signal.butter(2, 90, fs=fs, output="sos"), tail)
        self.irs["sub"] = sub / math.sqrt(float(np.sum(sub ** 2))) * 0.15 * level   # ~6 dB above the mains in the lows
        self.state = {}

    def ir(self, ch):
        return self.irs[ch] if ch in self.irs else self.irs["sub"] if ch >= 2 else self.irs[0]

    def process(self, ch, x, B=8192):
        """Stream x through channel ch's impulse response (FFT overlap-add in blocks of B, B samples late)."""
        st = self.state.get(ch)
        if st is None:
            h = self.ir(ch)
            N = 2 ** int(math.ceil(math.log2(B + len(h))))
            st = self.state[ch] = dict(H=np.fft.rfft(h, N), N=N, inp=np.zeros(0), out=np.zeros(B), ola=np.zeros(N))
        st["inp"] = np.concatenate([st["inp"], x])
        while len(st["inp"]) >= B:
            blk, st["inp"] = st["inp"][:B], st["inp"][B:]
            st["ola"] += np.fft.irfft(np.fft.rfft(blk, st["N"]) * st["H"], st["N"])
            st["out"] = np.concatenate([st["out"], st["ola"][:B]])
            st["ola"] = np.concatenate([st["ola"][B:], np.zeros(B)])
        o, st["out"] = st["out"][:len(x)], st["out"][len(x):]
        return o


class SimSource:
    """Test input paced by the wall clock: pink noise with a slow swell, a 94 dB calibrator tone,
    or the pink-noise generator routed through a fake room (per-channel speaker gains)."""
    B = [0.049922035, -0.095993537, 0.050612699, -0.004408786]
    A = [1, -2.494956002, 2.017265875, -0.522189400]
    ROOM = [0.0, -1.2, 0.8, 4.0, -2.5, -1.8, 1.5, -3.0, 0.4, -0.9, 1.1, -1.6]   # dB per output channel

    def __init__(self, fs, mode="pink"):
        self.fs = fs
        self.mode = mode
        self.t0 = time.monotonic()
        self.done = 0
        self.zi = np.zeros(3)
        self.inject = None           # NoisePlayer when the pink-noise generator plays to "Simulated"
        self.room = None             # SimRoom, made the first time noise plays into the simulator
        self.extra = None            # one-off sound (a simulated balloon pop) mixed into the next reads
        self.quiet = False           # an empty, silent room (listening for balloon pops)

    def read(self):
        target = int((time.monotonic() - self.t0) * self.fs)
        n = min(target - self.done, self.fs)
        if n <= 0:
            return []
        t = (self.done + np.arange(n)) / self.fs
        self.done = target
        if self.extra is not None:
            seg, self.extra = self.extra[:n], (self.extra[n:] if len(self.extra) > n else None)
            pad = np.zeros(n); pad[:len(seg)] = seg
            return [pad + 1e-4 * np.random.randn(n)]
        if self.inject is not None and self.inject.playing:
            if self.room is None:
                self.room = SimRoom(self.fs)
            x = self.inject.read(n).astype(np.float64)
            chs = getattr(self.inject, "chs", [self.inject.ch])
            cols = [x] if x.ndim == 1 else [x[:, j] for j in range(x.shape[1])]
            y = np.zeros(n)
            for j, c in enumerate(cols):
                ch = chs[min(j, len(chs) - 1)] if x.ndim > 1 else chs[0]
                g = 10 ** ((self.ROOM[ch % len(self.ROOM)] - 12) / 20)
                y += self.room.process(ch, c * g)
            return [y + 1e-4 * np.random.randn(n)]
        if self.quiet:
            return [1e-4 * np.random.randn(n)]
        if self.mode == "cal":   # 1 kHz tone that reads 94.0 dB with the default 120 dB offset
            return [math.sqrt(2) * 10 ** ((94 - 120) / 20) * np.sin(2 * np.pi * 1000 * t)
                    + 1e-5 * np.random.randn(n)]
        p, self.zi = signal.lfilter(self.B, self.A, np.random.randn(n), zi=self.zi)
        env = 0.05 * (1 + 0.8 * np.sin(2 * np.pi * t / 20))
        return [p * env]


class TidyScroll(QtWidgets.QScrollArea):
    """Scroll area that hides a scrollbar when the panel is squashed too small to show a usable one
    (instead of a clipped stub in the corner)."""
    MIN = 56

    def resizeEvent(self, e):
        on, off = QtCore.Qt.ScrollBarAsNeeded, QtCore.Qt.ScrollBarAlwaysOff
        self.setVerticalScrollBarPolicy(on if e.size().height() >= self.MIN else off)
        self.setHorizontalScrollBarPolicy(on if e.size().width() >= self.MIN else off)
        super().resizeEvent(e)


# --------------------------------------------------------------- theme ----

PALETTES = {
    "dark": dict(bg="#121417", panel="#1b1e23", border="#2a2e35", btn="#2a2e35", hover="#353a42",
                 btn_border="#3a3f47", field="#22262c", fg="#e8e8e8", dim="#8a9099", track="#0c0d0f",
                 grid="#262a31", green="#3ddc84", yellow="#ffcc33", red="#ff4d4d", accent="#4da3ff",
                 checked="#1f6f43", rec="#7a1f1f", banner="#5c1a1a", off="#3a3f47"),
    "light": dict(bg="#eef0f3", panel="#ffffff", border="#d3d7dd", btn="#e6e9ed", hover="#d9dde3",
                  btn_border="#c2c8cf", field="#ffffff", fg="#1b1e23", dim="#5f6670", track="#e1e4e8",
                  grid="#e3e6ea", green="#14a457", yellow="#c99300", red="#dc3030", accent="#1f6fd1",
                  checked="#c9ecd8", rec="#f5cccc", banner="#fbe0e0", off="#b9bfc7"),
}
T = dict(PALETTES["dark"])


def _check_svg():
    """A white tick for checked check boxes (the style sheet needs an image file)."""
    import tempfile
    path = os.path.join(tempfile.gettempdir(), "servicespl-check.svg")
    try:
        if not os.path.exists(path):
            with open(path, "w") as fh:
                fh.write('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 16 16">'
                         '<path d="M3.5 8.5l3 3 6-7" fill="none" stroke="#ffffff" stroke-width="2.4" '
                         'stroke-linecap="round" stroke-linejoin="round"/></svg>')
    except OSError:
        return ""
    return path.replace("\\", "/")


def rec_icon(on):
    """A big round REC dot for the Log button: red with a dark ring when idle, bright red with a white ring when
    recording."""
    pm = QtGui.QPixmap(64, 64); pm.fill(QtCore.Qt.transparent)
    p = QtGui.QPainter(pm); p.setRenderHint(QtGui.QPainter.Antialiasing)
    p.setPen(QtGui.QPen(QtGui.QColor("#ffffff" if on else "#000000"), 5 if on else 3))
    p.setBrush(QtGui.QColor("#ff2d2d" if on else "#d93636"))
    p.drawEllipse(QtCore.QRectF(5, 5, 54, 54))
    p.end()
    return QtGui.QIcon(pm)


COMPACT = False     # compact mode: smaller fonts and padding so a quarter-screen window fits more


def style_sheet():
    return _style_sheet() + (_compact_qss() if COMPACT else "")


def _compact_qss():
    """Later rules win: tighter everything for compact mode."""
    return f"""
QWidget {{ font-size:9pt; }}
QPushButton, QToolButton {{ padding:3px 8px; }}
QPushButton#lockbtn {{ padding:2px 6px; font-size:10pt; }}
QComboBox, QSpinBox, QDoubleSpinBox, QLineEdit {{ padding:1px 4px; }}
QDockWidget::title {{ padding:2px 6px; }}
QMainWindow::separator {{ width:7px; height:7px; }}
QToolBar {{ spacing:2px; padding:0px; }}
"""


def _style_sheet():
    tick = _check_svg()
    return f"""
QRadioButton, QCheckBox {{ spacing:7px; background:transparent; }}
QRadioButton::indicator, QCheckBox::indicator {{ width:14px; height:14px; border:2px solid {T['dim']};
    background:{T['field']}; }}
QRadioButton::indicator {{ border-radius:9px; }}
QCheckBox::indicator {{ border-radius:4px; }}
QRadioButton::indicator:hover, QCheckBox::indicator:hover {{ border-color:{T['accent']}; }}
QRadioButton::indicator:checked {{ border-color:{T['accent']};
    background:qradialgradient(cx:0.5, cy:0.5, radius:0.5, fx:0.5, fy:0.5, stop:0 {T['accent']}, stop:0.55 {T['accent']},
    stop:0.6 {T['field']}, stop:1 {T['field']}); }}
QCheckBox::indicator:checked {{ border-color:{T['accent']}; background:{T['accent']}; image:url({tick}); }}
QRadioButton::indicator:disabled, QCheckBox::indicator:disabled {{ border-color:{T['off']}; }}
QRadioButton:disabled, QCheckBox:disabled {{ color:{T['dim']}; }}
QWidget {{ background:{T['bg']}; color:{T['fg']}; font-family:'Segoe UI','Helvetica Neue',Arial; font-size:10pt; }}
QFrame#tile {{ background:{T['panel']}; border:1px solid {T['border']}; border-radius:6px; }}
QMainWindow::separator {{ width:9px; height:9px; }}
QMainWindow::separator:vertical {{ background:qlineargradient(x1:0,y1:0,x2:1,y2:0, stop:0 {T['bg']}, stop:0.38 {T['bg']}, stop:0.39 {T['btn_border']}, stop:0.61 {T['btn_border']}, stop:0.62 {T['bg']}, stop:1 {T['bg']}); }}
QMainWindow::separator:horizontal {{ background:qlineargradient(x1:0,y1:0,x2:0,y2:1, stop:0 {T['bg']}, stop:0.38 {T['bg']}, stop:0.39 {T['btn_border']}, stop:0.61 {T['btn_border']}, stop:0.62 {T['bg']}, stop:1 {T['bg']}); }}
QMainWindow::separator:hover {{ background:{T['accent']}; }}
QSplitter::handle:horizontal {{ background:qlineargradient(x1:0,y1:0,x2:1,y2:0, stop:0 {T['bg']}, stop:0.38 {T['bg']}, stop:0.39 {T['btn_border']}, stop:0.61 {T['btn_border']}, stop:0.62 {T['bg']}, stop:1 {T['bg']}); }}
QSplitter::handle:vertical {{ background:qlineargradient(x1:0,y1:0,x2:0,y2:1, stop:0 {T['bg']}, stop:0.38 {T['bg']}, stop:0.39 {T['btn_border']}, stop:0.61 {T['btn_border']}, stop:0.62 {T['bg']}, stop:1 {T['bg']}); }}
QSplitter::handle:hover {{ background:{T['accent']}; }}
QScrollBar:vertical {{ background:{T['track']}; width:14px; margin:2px 1px; border:1px solid {T['border']}; border-radius:5px; }}
QScrollBar:horizontal {{ background:{T['track']}; height:14px; margin:1px 2px; border:1px solid {T['border']}; border-radius:5px; }}
QScrollBar::handle:vertical {{ background:{T['dim']}; min-height:28px; margin:1px 2px; border-radius:4px; }}
QScrollBar::handle:horizontal {{ background:{T['dim']}; min-width:28px; margin:2px 1px; border-radius:4px; }}
QScrollBar::handle:hover {{ background:{T['accent']}; }}
QScrollBar::handle:pressed {{ background:{T['green']}; }}
QScrollBar::add-line, QScrollBar::sub-line {{ width:0; height:0; border:none; background:none; }}
QScrollBar::add-page, QScrollBar::sub-page {{ background:none; }}
QAbstractScrollArea::corner {{ background:{T['bg']}; border:none; }}
QFrame#tile QLabel {{ background:transparent; }}
QPushButton, QToolButton {{ background:{T['btn']}; border:1px solid {T['btn_border']}; border-radius:4px; padding:5px 12px; }}
QPushButton:hover, QToolButton:hover {{ background:{T['hover']}; }}
QPushButton:checked {{ background:{T['checked']}; border-color:{T['green']}; }}
QPushButton#log:checked {{ background:{T['rec']}; border-color:{T['red']}; }}
QPushButton:disabled {{ color:{T['dim']}; }}
QComboBox, QSpinBox, QDoubleSpinBox, QLineEdit, QPlainTextEdit {{ background:{T['field']}; border:1px solid {T['btn_border']};
    border-radius:4px; padding:3px 6px; }}
QComboBox {{ combobox-popup: 0; }}
QComboBox QAbstractItemView {{ background:{T['panel']}; color:{T['fg']}; border:1px solid {T['btn_border']};
    selection-background-color:{T['hover']}; selection-color:{T['fg']}; outline:0; padding:2px; }}
QComboBox QAbstractItemView::item {{ min-height:22px; padding:2px 10px; color:{T['fg']}; }}
QComboBox QAbstractItemView::item:selected, QComboBox QAbstractItemView::item:hover {{ background:{T['hover']}; }}
QToolButton:checked {{ background:{T['checked']}; border-color:{T['green']}; }}
QToolBar#tools_bar QToolButton {{ padding:3px 10px; margin:1px 2px; }}
QTableWidget, QListWidget {{ background:{T['panel']}; border:1px solid {T['border']}; gridline-color:{T['border']}; }}
QHeaderView::section {{ background:{T['btn']}; color:{T['dim']}; border:none; padding:3px; }}
QDockWidget {{ color:{T['dim']}; font-weight:600; }}
QDockWidget::title {{ background:{T['panel']}; padding:5px 8px; border-bottom:1px solid {T['border']}; }}
QProgressBar {{ background:{T['track']}; border:1px solid {T['border']}; border-radius:4px; text-align:center; }}
QStatusBar {{ color:{T['dim']}; }}
QMenu {{ background:{T['panel']}; border:1px solid {T['border']}; }}
QMenu::item:selected {{ background:{T['hover']}; }}
QToolTip {{ background:{T['panel']}; color:{T['fg']}; border:1px solid {T['border']}; }}
"""


def system_is_dark():
    try:
        return QtGui.QGuiApplication.styleHints().colorScheme() != QtCore.Qt.ColorScheme.Light
    except Exception:
        return True


LOG_INTERVALS = {"1 second": 1, "10 seconds": 10, "1 minute": 60}
MONO = "font-family:Menlo,Consolas,'Courier New',monospace;"


def fmt(v, nd=1):
    return "--.-" if v is None or not np.isfinite(v) else f"{v:5.{nd}f}"


def hms(secs):
    secs = int(max(secs, 0))
    return f"{secs // 3600}:{secs // 60 % 60:02d}:{secs % 60:02d}"


def energy_mean(vals):
    v = np.asarray(vals, float)
    v = v[np.isfinite(v)]
    return 10 * math.log10(np.mean(10 ** (v / 10))) if len(v) else float("nan")


# ------------------------------------------------------------- widgets ----

# ---------- plain-English glossary for the little "!" tips
WEIGHT_TXT = {
    "A": "<b>A-weighting</b> hears the way your ears do at normal listening levels: it turns down the deep "
         "lows and the very top. It's the standard for loudness and hearing safety (OSHA, WHO, venue limits).",
    "C": "<b>C-weighting</b> is almost flat and keeps the low end. Use it to see bass and subwoofer energy, "
         "and for peaks and speaker level calibration (85 dBC).",
    "Z": "<b>Z-weighting</b> is zero weighting, completely flat from 10 Hz to 20 kHz, with no ear correction.",
}
TIME_TXT = {
    "F": "<b>Fast</b> (125 ms) follows quick changes: drum hits and speech syllables.",
    "S": "<b>Slow</b> (1 s) is smoother and easier to read. It's used for OSHA dose and speaker calibration.",
}
METRIC_TXT = {
    "eq": "<b>eq</b> (equivalent continuous level) is the energy average over the period. It's the one number "
          "that sums up how loud a song, set or service really was. Short loud moments count more than you'd think.",
    "max": "<b>max</b> is the highest time-weighted level reached since you last pressed Reset.",
    "min": "<b>min</b> is the lowest time-weighted level reached since you last pressed Reset.",
    "peak": "<b>peak</b> is the highest instantaneous (true) peak, with no averaging. It catches transients like a "
            "kick drum or a dropped mic that the meter needle would miss. It's measured 4x oversampled.",
    "10": "<b>L10</b> is the level exceeded 10 % of the time: the loud parts of the program.",
    "50": "<b>L50</b> is the level exceeded half the time: the median level.",
    "90": "<b>L90</b> is the level exceeded 90 % of the time: the background noise floor "
          "(HVAC, crowd, room tone) under the program.",
}
GLOSSARY = {
    "Weighting": "<b>Frequency weighting</b> is a filter that decides how much each frequency counts.<br><br>"
                 + WEIGHT_TXT["A"] + "<br><br>" + WEIGHT_TXT["C"] + "<br><br>" + WEIGHT_TXT["Z"],
    "Speed": "<b>Time weighting</b> is how quickly the meter reacts.<br><br>" + TIME_TXT["F"] + "<br><br>" + TIME_TXT["S"],
    "RTA speed": "How quickly the bars react.<br><br>" + TIME_TXT["F"] + "<br><br>" + TIME_TXT["S"]
                 + "<br><br><b>Leq</b> is the long average: it averages everything since Reset. It's great for a steady, settled view "
                   "while you EQ the room with pink noise.",
    "RTA res": "<b>Resolution</b>: how many bands per octave.<br><br>"
               "<b>1/1</b>: 10 wide octave bands, the big picture.<br>"
               "<b>1/3</b>: the classic 31-band RTA, matches a 31-band graphic EQ.<br>"
               "<b>1/6</b> and <b>1/12</b>: narrow bands for hunting feedback and ringing frequencies.<br><br>"
               "Narrower bands each catch less energy, so the whole trace sits lower at 1/6 and 1/12. That's normal.",
    "RTA freeze": "<b>Freeze</b> grabs the current trace as a reference (yellow line) and keeps it on screen while the "
                  "live trace carries on, so you can compare. Great for: freeze the pink-noise check before the "
                  "service, then watch how the room sounds with people in it.<br><br>"
                  "It stays saved until you click Freeze again to clear it. Changing resolution clears it.",
    "RTA options": "<b>Peak hold</b>: Falling caps hang at each band's max for a moment, then drift down. "
                   "Hold keeps them until Reset. Off hides them.<br><br>"
                   "<b>Target curve</b>: draws a house curve (green) lined up with your trace from 250 Hz to 4 kHz. "
                   "EQ toward it.<br><br>"
                   "<b>Flag feedback</b>: a band that rings 10 dB or more above its neighbours for half a second "
                   "turns red and gets labelled at the top. Works best at 1/6 or 1/12.",
    "RTA view": "<b>Bars</b>: one bar per band, with peak-hold caps.<br><br>"
                "<b>Line</b>: a smooth curve through the bands, with the peak hold as a dashed line. "
                "Easier to read the overall tilt of the room.",
    "RTA scale": "The dB SPL range on the left of the RTA.<br><br>"
                 "<b>Auto</b> sets itself from the loudest band but stays put: it only moves up if a band would go "
                 "off the top, and only comes back down after things have been quieter for about 6 seconds.<br><br>"
                 "Pick a fixed range (like <b>20–120</b>) if you never want it to move.",
    "RTA": "<b>RTA (real-time analyzer)</b> splits the sound into bands from 20 Hz to 20 kHz "
           "(31 one-third-octave bands by default; pick 1/1, 1/6 or 1/12 under Resolution). "
           "Each bar is the level of one band, and the white caps hold the peaks. Use it with pink noise to spot "
           "room modes and to EQ: a flat room shows roughly level bars.",
    "Spectrogram": "<b>Spectrogram</b> shows the spectrum over time. Frequency runs low to high, time scrolls, "
                   "and brighter means louder. It's handy for catching feedback rings (a bright steady line), hum "
                   "(lines at 60/120 Hz) and how the bass builds through a song.",
    "Red at": "The level where the big number turns <b>red</b> (fader-down icon). It turns yellow a few dB before "
              "this (set in Settings, Meter). Alarm rules in the Session panel can also log or flash at their own levels.",
    "Dose": "<b>Noise dose</b> is how much of a day's allowed sound exposure has been used so far. 100 % is the "
            "full daily limit. Louder sound uses it up much faster: with a 3 dB exchange rate, every +3 dB halves "
            "the safe time.",
    "OSHA PEL": "<b>OSHA PEL</b> (Permissible Exposure Limit) is the US legal limit: 90 dBA for 8 hours with a "
                "5 dB exchange rate (95 dBA = 4 h, 100 dBA = 2 h). Sound under 90 dB isn't counted. Slow response.",
    "OSHA HC": "<b>OSHA HC</b> (Hearing Conservation) is the action level. At 50 % here (85 dBA TWA), employers "
               "must start a hearing conservation program. It counts sound from 80 dB up.",
    "NIOSH": "<b>NIOSH REL</b> (Recommended Exposure Limit) is the stricter, science-based recommendation: "
             "85 dBA for 8 hours with a 3 dB exchange rate (88 dBA = 4 h, 94 dBA = 1 h). Use this one to "
             "protect your team's and congregation's hearing.",
    "Dose line": "<b>TWA</b> (time-weighted average) is the steady level that would give the same dose over "
                 "8 hours.<br><b>8 h projection</b> is the dose you'd reach if this level kept going for a "
                 "full 8 hours.<br><b>100 % in</b> is how long until the daily limit at the current pace.",
    "dBFS": "<b>dBFS</b> is decibels relative to digital full scale. 0 dBFS is the loudest the converter can "
            "do. This uses the AES17 convention, where a full-scale sine reads 0 dBFS RMS. Cinema pink noise "
            "is -20 dBFS RMS.",
    "dBC Slow": "Measured C-weighted with Slow response, as the cinema calibration standard (SMPTE RP 200) calls for.",
    "Mic profile": "A <b>mic profile</b> stores a microphone's calibration offset and its frequency-response "
                   "file (for example a miniDSP UMIK .txt). That way readings are correct for that mic. Use "
                   "Settings → Meter → Calibration wizard… to make one.",
    "Long window": "The window used by the long LAeq / LCeq and by L10 / L90. 15 minutes is common for "
                   "worship and live sound, and 60 minutes for venue noise limits.",
}


def explain(term):
    """Plain-English help for a meter label such as 'LAeq 15 min', 'LCpeak', 'LAF' or 'LA90'."""
    term = (term or "").strip()
    if term in GLOSSARY:
        return GLOSSARY[term]
    m = re.match(r"^L([ACZ])(F|S)?(eq|max|min|peak|10|50|90)?\b(.*)$", term.split("   ")[0])
    if not m:
        return ""
    w, t, metric, rest = m.groups()
    rest = rest.strip()
    when = f", over the last {rest}" if rest[:1].isdigit() else f", {rest}" if rest else ""
    parts = [f"<b>{m.group(0).strip()}</b>: sound level in decibels (dB){when}."]
    if metric:
        parts.append(METRIC_TXT[metric])
    parts.append(WEIGHT_TXT[w])
    if t:
        parts.append(TIME_TXT[t])
    if term.split("   ")[0].strip() in ("LAF", "LAS", "LCF", "LCS", "LZF", "LZS"):
        parts.insert(1, "This is the live level, updated many times a second.")
    if metric in ("10", "90"):
        parts.append("They're computed from the A-weighted Fast level.")
    return "<br><br>".join(parts)


class InfoTip(QtWidgets.QLabel):
    """A small round '!' you hover (or click) for an explanation."""

    def __init__(self, text="", parent=None):
        super().__init__(parent)
        self.setFixedSize(15, 15)
        self.setCursor(QtCore.Qt.WhatsThisCursor)
        self.set_text(text)

    def set_text(self, text):
        self.text_html = text
        self.setToolTip(f"<div style='max-width:320px'>{text}</div>" if text else "")
        self.setVisible(bool(text))

    def paintEvent(self, ev):
        p = QtGui.QPainter(self)
        p.setRenderHint(QtGui.QPainter.Antialiasing)
        col = QtGui.QColor(T["dim"])
        p.setPen(QtGui.QPen(col, 1.3))
        p.setBrush(QtCore.Qt.NoBrush)
        p.drawEllipse(QtCore.QRectF(1, 1, 13, 13))
        f = self.font(); f.setPointSizeF(7.5); f.setBold(True)
        p.setFont(f)
        p.drawText(QtCore.QRectF(0, 0, 15, 15), QtCore.Qt.AlignCenter, "!")

    def enterEvent(self, ev):
        QtWidgets.QToolTip.showText(self.mapToGlobal(QtCore.QPoint(16, 16)), self.toolTip(), self)

    def mousePressEvent(self, ev):
        QtWidgets.QToolTip.showText(self.mapToGlobal(QtCore.QPoint(16, 16)), self.toolTip(), self)


def with_tip(widget, key, stretch=True):
    """Wrap a control with a '!' tip beside it (for form rows)."""
    box = QtWidgets.QWidget()
    h = QtWidgets.QHBoxLayout(box)
    h.setContentsMargins(0, 0, 0, 0); h.setSpacing(6)
    h.addWidget(widget, 1 if stretch else 0)
    h.addWidget(InfoTip(GLOSSARY.get(key) or explain(key)))
    if not stretch:
        h.addStretch()
    return box


class ComboFixer(QtCore.QObject):
    """App-wide: give every drop-down a plain list whose items always show, sized to the
    longest option and kept on screen (the macOS-style popup hid items and got clipped)."""

    def eventFilter(self, obj, ev):
        t = ev.type()
        if t == QtCore.QEvent.Polish and isinstance(obj, QtWidgets.QComboBox) and not obj.property("_fixed"):
            obj.setProperty("_fixed", True)
            obj.setItemDelegate(QtWidgets.QStyledItemDelegate(obj))
        elif t == QtCore.QEvent.Show and obj.isWidgetType() and obj.isWindow() \
                and isinstance(obj.parent(), QtWidgets.QComboBox):
            QtCore.QTimer.singleShot(0, lambda o=obj: self.fit(o))
        return False

    @staticmethod
    def fit(popup):
        combo = popup.parent()
        view = combo.view()
        need = view.sizeHintForColumn(0) + 2 * view.frameWidth() + 28
        if view.verticalScrollBar().isVisible():
            need += view.verticalScrollBar().width()
        g = popup.geometry()
        if g.width() < need:
            g.setWidth(need)
        scr = (combo.screen() or QtGui.QGuiApplication.primaryScreen()).availableGeometry()
        if g.right() > scr.right():
            g.moveRight(scr.right())
        if g.left() < scr.left():
            g.moveLeft(scr.left())
        if g.bottom() > scr.bottom():
            g.moveBottom(scr.bottom())
        if g.top() < scr.top():
            g.moveTop(scr.top())
        if g != popup.geometry():
            popup.setGeometry(g)


def install_combo_fixer(app):
    if not getattr(app, "_combo_fixer", None):
        app._combo_fixer = ComboFixer(app)
        app.installEventFilter(app._combo_fixer)


# ---------- dialogs open inside the main window (not as separate windows)
HOST = None       # the MainWindow that hosts in-window dialogs


class DialogCover(QtWidgets.QWidget):
    """Dims the main window and holds one dialog as a card in the middle of it."""
    def __init__(self, host, dlg):
        super().__init__(host)
        self.host, self.dlg = host, dlg
        self.setAttribute(QtCore.Qt.WA_StyledBackground, False)
        self.card = QtWidgets.QFrame(self)
        self.card.setObjectName("dlgcard")
        self.card.setStyleSheet(f"QFrame#dlgcard {{ background:{T['bg']}; border:1px solid {T['btn_border']}; "
                                "border-radius:10px; }")
        shadow = QtWidgets.QGraphicsDropShadowEffect(self.card)
        shadow.setBlurRadius(40); shadow.setOffset(0, 8); shadow.setColor(QtGui.QColor(0, 0, 0, 160))
        self.card.setGraphicsEffect(shadow)
        v = QtWidgets.QVBoxLayout(self.card)
        v.setContentsMargins(14, 10, 14, 14); v.setSpacing(8)
        head = QtWidgets.QHBoxLayout()
        self.title = QtWidgets.QLabel(dlg.windowTitle() or APP_NAME)
        self.title.setStyleSheet("font-size:12pt; font-weight:700; background:transparent;")
        x = QtWidgets.QToolButton(); x.setText("✕"); x.setAutoRaise(True); x.setToolTip("Close (Esc)")
        x.setCursor(QtCore.Qt.PointingHandCursor)
        x.clicked.connect(dlg.reject)
        head.addWidget(self.title, 1); head.addWidget(x)
        v.addLayout(head)
        self.scroll = QtWidgets.QScrollArea()
        self.scroll.setWidgetResizable(True)
        self.scroll.setFrameShape(QtWidgets.QFrame.NoFrame)
        v.addWidget(self.scroll, 1)
        self.want = None
        host.installEventFilter(self)

    def place(self):
        r = self.host.rect()
        self.setGeometry(r)
        if self.want is None:
            d = self.dlg
            w = max(d.sizeHint().width(), d.minimumWidth(), d.width() if d.testAttribute(QtCore.Qt.WA_Resized) else 0)
            h = max(d.sizeHint().height(), d.minimumHeight(),
                    d.height() if d.testAttribute(QtCore.Qt.WA_Resized) else 0)
            self.want = QtCore.QSize(w + 56, h + 76)   # card margins + title row + scrollbar room
        w = min(self.want.width(), r.width() - 24)
        h = min(self.want.height(), r.height() - 24)
        self.card.setGeometry((r.width() - w) // 2, max(12, (r.height() - h) // 2), w, h)

    def eventFilter(self, obj, ev):
        if obj is self.host and ev.type() == QtCore.QEvent.Resize:
            self.place()
        return False

    def paintEvent(self, ev):
        p = QtGui.QPainter(self)
        p.fillRect(self.rect(), QtGui.QColor(0, 0, 0, 120))

    def mousePressEvent(self, ev):       # clicks on the dimmed area do nothing (the dialog stays modal)
        ev.accept()


def exec_in_window(dlg):
    """Run a dialog as a card inside the main window instead of a separate window.
    Falls back to a normal window when the main window isn't showing (e.g. in Mini mode)."""
    host = HOST
    if host is None or not host.isVisible() or host.isMinimized() or dlg is host:
        return dlg.exec()
    parent, flags = dlg.parentWidget(), dlg.windowFlags()
    cover = DialogCover(host, dlg)
    dlg.setWindowFlags(QtCore.Qt.Widget)
    lay = dlg.layout()
    if lay is not None:        # never squash the fields below their normal size: the card scrolls instead
        dlg.setMinimumSize(dlg.minimumSize().expandedTo(lay.totalMinimumSize()))
    cover.scroll.setWidget(dlg)
    cover.place()
    cover.show(); cover.raise_()
    host._covers = getattr(host, "_covers", 0) + 1
    try:
        host.menuBar().setEnabled(False)
        if getattr(host, "ham_btn", None) is not None:
            host.ham_btn.setEnabled(False)
    except Exception:
        pass
    dlg.setFocus()
    try:
        return dlg.exec()
    finally:
        host._covers -= 1
        if host._covers <= 0:
            try:
                host.menuBar().setEnabled(True)
                if getattr(host, "ham_btn", None) is not None:
                    host.ham_btn.setEnabled(True)
            except Exception:
                pass
        host.removeEventFilter(cover)
        cover.hide()
        try:
            cover.scroll.takeWidget()
            dlg.setParent(parent, flags)       # keep the dialog object usable for the caller
        except RuntimeError:
            pass
        cover.deleteLater()


_MSG_ICONS = {"info": QtWidgets.QMessageBox.Information, "warn": QtWidgets.QMessageBox.Warning,
              "error": QtWidgets.QMessageBox.Critical, "ask": QtWidgets.QMessageBox.Question}


def message(parent, kind, title, text, buttons=QtWidgets.QMessageBox.Ok, default=None):
    """In-window replacement for QMessageBox.information/warning/critical/question."""
    box = QtWidgets.QMessageBox(parent)
    box.setIcon(_MSG_ICONS[kind])
    box.setWindowTitle(title or APP_NAME)
    box.setText(text)
    box.setStandardButtons(buttons)
    if default is not None:
        box.setDefaultButton(default)
    r = exec_in_window(box)
    clicked = box.standardButton(box.clickedButton()) if box.clickedButton() else QtWidgets.QMessageBox.NoButton
    box.deleteLater()
    return clicked if clicked != QtWidgets.QMessageBox.NoButton else r


def ask_box(parent, title, text, buttons=QtWidgets.QMessageBox.Yes | QtWidgets.QMessageBox.No, default=None):
    """In-window replacement for QMessageBox.question."""
    return message(parent, "ask", title, text, buttons, default)


def ask_yes(parent, title, text, default_yes=True):
    yes, no = QtWidgets.QMessageBox.Yes, QtWidgets.QMessageBox.No
    return message(parent, "ask", title, text, yes | no, yes if default_yes else no) == yes


def get_text(parent, title, label, text=""):
    """In-window replacement for QInputDialog.getText."""
    d = QtWidgets.QInputDialog(parent)
    d.setWindowTitle(title); d.setLabelText(label); d.setTextValue(text)
    ok = exec_in_window(d) == QtWidgets.QDialog.Accepted
    val = d.textValue()
    d.deleteLater()
    return val, ok


# ---------- "Logging complete" celebration when a scheduled logging window ends
class LoggingComplete(QtWidgets.QWidget):
    """Full-window animation: a ring sweeps around, a check mark draws itself, sparks burst out,
    then the summary fades in. Click anywhere (or wait) to dismiss."""
    DUR = 1600          # ms for the draw-in
    HOLD = 12000        # ms before it fades away by itself

    def __init__(self, host, lines, night=False):
        super().__init__(host)
        self.host, self.lines, self.night = host, lines, night
        self.t = 0.0
        self.alpha = 1.0
        rng = np.random.default_rng()
        self.sparks = [(rng.uniform(0, 2 * math.pi), rng.uniform(0.6, 1.0), rng.uniform(3, 6)) for _ in range(28)]
        self.setGeometry(host.rect())
        host.installEventFilter(self)
        self.anim = QtCore.QVariantAnimation(self, startValue=0.0, endValue=1.0, duration=self.DUR)
        self.anim.setEasingCurve(QtCore.QEasingCurve.Linear)
        self.anim.valueChanged.connect(self._step)
        self.fade = QtCore.QVariantAnimation(self, startValue=1.0, endValue=0.0, duration=600)
        self.fade.valueChanged.connect(self._fade)
        self.fade.finished.connect(self.close_it)
        QtCore.QTimer.singleShot(self.HOLD, self.dismiss)
        self.setCursor(QtCore.Qt.PointingHandCursor)
        self.show(); self.raise_()
        self.anim.start()

    def _step(self, v):
        self.t = float(v); self.update()

    def _fade(self, v):
        self.alpha = float(v); self.update()

    def dismiss(self):
        if self.fade.state() != QtCore.QAbstractAnimation.Running and self.alpha > 0:
            self.fade.start()

    def close_it(self):
        self.host.removeEventFilter(self)
        self.hide(); self.deleteLater()

    def mousePressEvent(self, ev):
        self.dismiss()

    def eventFilter(self, obj, ev):
        if obj is self.host and ev.type() == QtCore.QEvent.Resize:
            self.setGeometry(self.host.rect())
        return False

    def paintEvent(self, ev):
        p = QtGui.QPainter(self)
        p.setRenderHint(QtGui.QPainter.Antialiasing)
        p.setOpacity(self.alpha)
        ease = lambda x: 1 - (1 - min(max(x, 0.0), 1.0)) ** 3
        p.fillRect(self.rect(), QtGui.QColor(0, 0, 0, int(150 * ease(self.t / 0.25))))
        cx, cy = self.width() / 2, self.height() * 0.40
        R = max(40.0, min(self.width(), self.height()) * 0.14)
        green = QtGui.QColor(T["green"])
        if self.night:                     # after-midnight wrap: a moon rises instead of the check mark
            self._paint_moon(p, cx, cy, R, ease)
        else:
            self._paint_check(p, cx, cy, R, ease, green)
        self._paint_tail(p, cx, cy, R, ease)

    def _paint_moon(self, p, cx, cy, R, ease):
        rise = ease(self.t / 0.55)
        y = cy + (1 - rise) * R * 0.8
        glow = QtGui.QRadialGradient(QtCore.QPointF(cx, y), R * 1.8)
        glow.setColorAt(0, QtGui.QColor(255, 220, 140, int(90 * rise))); glow.setColorAt(1, QtGui.QColor(255, 220, 140, 0))
        p.setPen(QtCore.Qt.NoPen); p.setBrush(glow)
        p.drawEllipse(QtCore.QPointF(cx, y), R * 1.8, R * 1.8)
        disc = QtGui.QPainterPath(); disc.addEllipse(QtCore.QPointF(cx, y), R, R)
        bite = QtGui.QPainterPath(); bite.addEllipse(QtCore.QPointF(cx + R * 0.55, y - R * 0.25), R * 0.9, R * 0.9)
        c = QtGui.QColor("#f4d27a"); c.setAlpha(int(255 * rise))
        p.setBrush(c)
        p.drawPath(disc.subtracted(bite))
        # a little "zz" drifting up once the moon is out
        z = ease((self.t - 0.5) / 0.5)
        if z > 0:
            f = QtGui.QFont(self.font()); f.setBold(True)
            for i, (dx, dy, sz) in enumerate(((1.15, -0.55, 0.30), (1.45, -0.95, 0.22), (1.7, -1.3, 0.16))):
                a = min(1.0, max(0.0, z * 3 - i))
                if a <= 0:
                    continue
                f.setPointSizeF(max(8.0, R * sz)); p.setFont(f)
                p.setPen(QtGui.QColor(220, 228, 240, int(220 * a)))
                p.drawText(QtCore.QPointF(cx + R * dx * 0.7, y + R * dy * (0.7 + 0.3 * z)), "z")

    def _paint_check(self, p, cx, cy, R, ease, green):
        # 1. ring sweeps around (0 - 45 %)
        ring = ease(self.t / 0.45)
        pen = QtGui.QPen(green, R * 0.12, QtCore.Qt.SolidLine, QtCore.Qt.RoundCap)
        p.setPen(pen); p.setBrush(QtCore.Qt.NoBrush)
        rect = QtCore.QRectF(cx - R, cy - R, 2 * R, 2 * R)
        p.drawArc(rect, 90 * 16, int(-360 * 16 * ring))
        # 2. disc fills and check mark draws (40 - 75 %)
        fill = ease((self.t - 0.40) / 0.2)
        if fill > 0:
            c = QtGui.QColor(green); c.setAlpha(int(70 * fill))
            p.setPen(QtCore.Qt.NoPen); p.setBrush(c)
            p.drawEllipse(QtCore.QPointF(cx, cy), R * 0.94, R * 0.94)
        chk = ease((self.t - 0.45) / 0.30)
        if chk > 0:
            a, b, c2 = (QtCore.QPointF(cx - R * 0.45, cy + R * 0.02), QtCore.QPointF(cx - R * 0.12, cy + R * 0.35),
                        QtCore.QPointF(cx + R * 0.50, cy - R * 0.32))
            l1 = math.hypot(b.x() - a.x(), b.y() - a.y()); l2 = math.hypot(c2.x() - b.x(), c2.y() - b.y())
            d = chk * (l1 + l2)
            path = QtGui.QPainterPath(a)
            if d <= l1:
                path.lineTo(a + (b - a) * (d / l1))
            else:
                path.lineTo(b); path.lineTo(b + (c2 - b) * ((d - l1) / l2))
            p.setPen(QtGui.QPen(QtGui.QColor("#ffffff"), R * 0.16, QtCore.Qt.SolidLine, QtCore.Qt.RoundCap,
                                QtCore.Qt.RoundJoin))
            p.setBrush(QtCore.Qt.NoBrush)
            p.drawPath(path)

    def _paint_tail(self, p, cx, cy, R, ease):
        # 3. sparks (or, at night, stars) burst outwards (60 - 100 %)
        burst = (self.t - 0.6) / 0.4
        if 0 < burst <= 1:
            p.setPen(QtCore.Qt.NoPen)
            for ang, spd, size in self.sparks:
                dist = R * (1.1 + 1.3 * spd * ease(burst))
                c = QtGui.QColor(("#fff4c8" if size > 4.5 else "#cfe0ff") if self.night else
                                 (T["yellow"] if size > 4.5 else T["green"]))
                c.setAlpha(int(255 * (1 - burst)))
                p.setBrush(c)
                p.drawEllipse(QtCore.QPointF(cx + math.cos(ang) * dist, cy + math.sin(ang) * dist), size, size)
        # 4. text slides up and fades in (55 - 100 %)
        tx = ease((self.t - 0.55) / 0.45)
        if tx > 0:
            p.setOpacity(self.alpha * tx)
            f = QtGui.QFont(self.font()); f.setPointSizeF(max(18.0, R * 0.30)); f.setBold(True)
            p.setFont(f); p.setPen(QtGui.QColor("#ffffff"))
            y0 = cy + R * 1.35 + (1 - tx) * 20
            fh = QtGui.QFontMetricsF(f).height()
            p.drawText(QtCore.QRectF(0, y0, self.width(), fh * 1.2), QtCore.Qt.AlignHCenter,
                       "That's a wrap, get some sleep" if self.night else "Logging Complete")
            f2 = QtGui.QFont(self.font()); f2.setPointSizeF(max(11.0, R * 0.12))
            p.setFont(f2); p.setPen(QtGui.QColor("#d8dde3"))
            y = y0 + fh * 1.3
            lh = QtGui.QFontMetricsF(f2).height() * 1.25
            for line in self.lines + ["Click anywhere to close"]:
                if line == "Click anywhere to close":
                    p.setPen(QtGui.QColor("#9aa1ab"))
                p.drawText(QtCore.QRectF(20, y, self.width() - 40, lh), QtCore.Qt.AlignHCenter, line)
                y += lh


# ---------- toolbar rows whose buttons can be dragged into a new order
class FlowLayout(QtWidgets.QLayout):
    """Left-to-right row of widgets that wraps onto more rows when it runs out of width."""
    def __init__(self, parent=None, spacing=4):
        super().__init__(parent)
        self._items = []
        self._sp = spacing

    def addItem(self, item):
        self._items.append(item)

    def count(self):
        return len(self._items)

    def itemAt(self, i):
        return self._items[i] if 0 <= i < len(self._items) else None

    def takeAt(self, i):
        return self._items.pop(i) if 0 <= i < len(self._items) else None

    def expandingDirections(self):
        return QtCore.Qt.Orientations()

    def hasHeightForWidth(self):
        return True

    def heightForWidth(self, w):
        return self._do(QtCore.QRect(0, 0, w, 0), True)

    def setGeometry(self, r):
        super().setGeometry(r)
        self._do(r, False)

    def sizeHint(self):
        """One row: everything side by side."""
        m = self.contentsMargins()
        vis = [it for it in self._items if not it.isEmpty()]
        w = sum(it.sizeHint().width() for it in vis) + self._sp * max(len(vis) - 1, 0)
        h = max([it.sizeHint().height() for it in vis] or [0])
        return QtCore.QSize(w + m.left() + m.right(), h + m.top() + m.bottom())

    def minimumSize(self):
        """As narrow as the widest single item (the rest wraps)."""
        m = self.contentsMargins()
        w = max([it.minimumSize().width() for it in self._items if not it.isEmpty()] or [0])
        return QtCore.QSize(w + m.left() + m.right(), self.heightForWidth(w + m.left() + m.right()))

    def _do(self, rect, test):
        m = self.contentsMargins()
        r = rect.adjusted(m.left(), m.top(), -m.right(), -m.bottom())
        x, y, row_h = r.x(), r.y(), 0
        row = []

        rows = []

        def place(row, y, row_h):
            if row:
                rows.append((y, y + row_h, [it for it, _, _ in row]))
            if not test:
                for it, xx, sz in row:           # centre each item vertically in its row
                    it.setGeometry(QtCore.QRect(QtCore.QPoint(xx, y + (row_h - sz.height()) // 2), sz))

        for it in self._items:
            if it.isEmpty():
                continue
            sz = it.sizeHint()
            if sz.width() > r.width():          # wider than the whole row (long combo text): squeeze it to fit
                sz = QtCore.QSize(max(r.width(), it.minimumSize().width()), sz.height())
            if row and x + sz.width() > r.right() + 1:
                place(row, y, row_h)
                y += row_h + self._sp
                x, row_h, row = r.x(), 0, []
            row.append((it, x, sz))
            x += sz.width() + self._sp
            row_h = max(row_h, sz.height())
        place(row, y, row_h)
        if not test:
            self.rows = rows
        return y + row_h - rect.y() + m.bottom()


def flow_row(*widgets, spacing=6):
    """A row of widgets that wraps onto more lines in a narrow panel instead of getting cut off."""
    holder = QtWidgets.QWidget()
    fl = FlowLayout(holder, spacing)
    fl.setContentsMargins(0, 0, 0, 0)
    for w in widgets:
        fl.addWidget(w)
    holder.setSizePolicy(QtWidgets.QSizePolicy.Preferred, QtWidgets.QSizePolicy.Preferred)
    sp = holder.sizePolicy(); sp.setHeightForWidth(True); holder.setSizePolicy(sp)
    return holder


def h_group(*widgets, spacing=4):
    """Keep a label + control (+ tip) together as one unit inside a flow_row."""
    g = QtWidgets.QWidget()
    h = QtWidgets.QHBoxLayout(g); h.setContentsMargins(0, 0, 0, 0); h.setSpacing(spacing)
    for w in widgets:
        h.addWidget(w)
    return g


class ReorderBar(QtWidgets.QWidget):
    """A row of widgets (buttons, dividers...) that can be dragged into a new order while unlocked.
    The order is saved as a list of keys."""
    MIME = "application/x-servicespl-bar"
    changed = QtCore.Signal(list)

    def __init__(self, name):
        super().__init__()
        self.name = name
        self.setObjectName("reorderbar")
        self.setAttribute(QtCore.Qt.WA_StyledBackground, True)
        self.lay = FlowLayout(self)       # wraps onto a second row when the window is narrow
        self.lay.setContentsMargins(2, 2, 2, 2)
        self.avail = None                 # width the toolbar can give us (set by the main window)
        self.items = {}          # key -> widget
        self.locked = True
        self._press = None
        self._marker = QtWidgets.QFrame(self)
        self._marker.setFixedWidth(3); self._marker.hide()
        self.setAcceptDrops(True)

    def add(self, key, w):
        w.setProperty("bar_key", key)
        self.items[key] = w
        self.lay.addWidget(w)
        t = getattr(self, "tail", None)               # the lock button stays at the end
        if t is not None:
            self.lay.removeWidget(t)
            self.lay.addWidget(t)
        w.installEventFilter(self)
        for c in w.findChildren(QtWidgets.QWidget):
            c.installEventFilter(self)
        return w

    def divider(self, key):
        f = QtWidgets.QFrame(); f.setFrameShape(QtWidgets.QFrame.NoFrame)
        f.setObjectName("bardiv")
        f.setToolTip("Divider. Right-click to add or remove dividers. Unlock 🔓 to drag it "
                     "(drag it off the bar to remove it).")
        h = QtWidgets.QHBoxLayout(f); h.setContentsMargins(0, 0, 0, 0); h.setSpacing(0)
        grip = QtWidgets.QLabel("⋮", f)               # grip dots while unlocked; dragging it drags the divider
        grip.setAlignment(QtCore.Qt.AlignCenter)
        grip.setStyleSheet(f"QLabel {{ background:transparent; border:none; color:{T['accent']}; "
                           "font-size:12pt; font-weight:700; }")
        grip.hide()
        h.addWidget(grip)
        f._grip = grip
        self._style_divider(f, True)
        return self.add(key, f)

    def _style_divider(self, f, locked):
        """Locked: a thin line. Unlocked: a wider dashed handle with a ✕, easy to grab or remove."""
        f.setFixedHeight(28)       # as tall as the buttons, so it's easy to right-click or grab
        if locked:
            f.setFixedWidth(14)
            f.setStyleSheet(f"QFrame#bardiv {{ border:none; "
                            f"background:qlineargradient(x1:0,y1:0,x2:1,y2:0, stop:0.45 transparent, "
                            f"stop:0.46 {T['btn_border']}, stop:0.54 {T['btn_border']}, stop:0.55 transparent); "
                            "margin:3px 0; }")
        else:
            f.setFixedWidth(26)
            f.setStyleSheet(f"QFrame#bardiv {{ border:1px dashed {T['accent']}; border-radius:4px; "
                            f"background:{T['btn']}; margin:2px 0; }}")
        f._grip.setVisible(not locked)

    def sizeHint(self):
        one = self.lay.sizeHint()
        if not self.avail or self.avail >= one.width():
            return one
        return QtCore.QSize(self.avail, self.lay.heightForWidth(self.avail))

    def minimumSizeHint(self):
        """Narrow enough to never hold the window open; tall enough for the rows we wrap into."""
        return QtCore.QSize(self.lay.minimumSize().width(), self.sizeHint().height())

    def resizeEvent(self, ev):
        super().resizeEvent(ev)
        # the toolbar gave us less room than we asked for: wrap for the width we really got
        if self.avail and 0 < self.width() < self.avail and \
                self.lay.heightForWidth(self.width()) > self.height():
            self.avail = max(self.width(), self.lay.minimumSize().width())
            QtCore.QTimer.singleShot(0, self.updateGeometry)

    def set_avail(self, w):
        w = max(int(w), self.lay.minimumSize().width())
        if w != self.avail:
            self.avail = w
            self.updateGeometry()

    def order(self):
        out = []
        for i in range(self.lay.count()):
            w = self.lay.itemAt(i).widget()
            if w is not None and w.property("bar_key"):
                out.append(w.property("bar_key"))
        return out

    # ---- dividers: add / remove while unlocked
    def _drop_widget(self, key):
        w = self.items.pop(key)
        self.lay.removeWidget(w)
        w.hide(); w.deleteLater()

    def remove_divider(self, key):
        if key in self.items and key.startswith("div_"):
            self._drop_widget(key)
            self.updateGeometry()
            self.changed.emit(self.order())

    def add_divider(self, index):
        key = f"div_u{int(time.time() * 1000) % 10 ** 9}"
        self.divider(key)
        self.set_locked(self.locked)
        keys = [k for k in self.order() if k != key]
        keys.insert(max(0, min(index, len(keys))), key)
        self.apply_order(keys)
        self.updateGeometry()
        self.changed.emit(keys)

    def contextMenuEvent(self, ev):
        """Right-click (locked or not): add a divider where you clicked, or remove the one under the pointer."""
        pos = QtCore.QPointF(ev.pos())            # Qt maps this into our coordinates when a child passes it up
        hit = self._top_item(self.childAt(pos.toPoint()))
        menu = QtWidgets.QMenu(self)
        idx = self._drop_index(pos)
        menu.addAction("Add a divider here", lambda: self.add_divider(idx))
        if hit is not None and hit.property("bar_key").startswith("div_"):
            k = hit.property("bar_key")
            menu.addAction("Remove this divider", lambda: self.remove_divider(k))
        menu.exec(ev.globalPos())

    def set_tail(self, w):
        """A widget that always sits after the reorderable items and can't be dragged (the lock button)."""
        self.tail = w
        self.lay.addWidget(w)
        self.lay.removeWidget(w); self.lay.addWidget(w)

    def apply_order(self, keys):
        if not keys:
            return
        for k in keys:                                   # dividers you added come back
            if k.startswith("div_") and k not in self.items:
                self.divider(k)
                self.set_locked(self.locked)
        for k in [k for k in self.items if k.startswith("div_") and k not in keys]:
            self._drop_widget(k)                         # ...and ones you removed stay gone
        seen = [k for k in keys if k in self.items]
        rest = [k for k in self.order() if k not in seen]
        for k in seen + rest:
            w = self.items[k]
            self.lay.removeWidget(w)
            self.lay.addWidget(w)
        t = getattr(self, "tail", None)                  # the lock button always rides at the end
        if t is not None:
            self.lay.removeWidget(t)
            self.lay.addWidget(t)

    def set_locked(self, locked):
        self.locked = locked
        for w in self.items.values():
            if hasattr(w, "_grip"):
                self._style_divider(w, locked)
        self.updateGeometry()
        for w in self.items.values():
            w.setCursor(QtCore.Qt.ArrowCursor if locked else QtCore.Qt.OpenHandCursor)
            for c in w.findChildren(QtWidgets.QWidget):
                c.setCursor(QtCore.Qt.ArrowCursor if locked else QtCore.Qt.OpenHandCursor)
        self.setStyleSheet("QWidget#reorderbar { border:1px solid transparent; }" if locked else
                           f"QWidget#reorderbar {{ border:1px dashed {T['accent']}; border-radius:6px; }}")
        self.update()

    def _top_item(self, obj):
        while obj is not None and obj is not self:
            if obj.property("bar_key") and obj.parent() is self:
                return obj
            obj = obj.parent()
        return None

    def eventFilter(self, obj, ev):
        if self.locked:
            return False
        t = ev.type()
        if t in (QtCore.QEvent.MouseButtonPress, QtCore.QEvent.MouseButtonDblClick) \
                and ev.button() == QtCore.Qt.LeftButton:
            self._press = (self._top_item(obj), ev.globalPosition().toPoint())
            return True
        if t == QtCore.QEvent.MouseMove and self._press and self._press[0] is not None:
            w, p0 = self._press
            if (ev.globalPosition().toPoint() - p0).manhattanLength() >= QtWidgets.QApplication.startDragDistance():
                self._press = None
                self._drag(w)
            return True
        if t == QtCore.QEvent.MouseButtonRelease:
            self._press = None
            return True
        if t in (QtCore.QEvent.Wheel, QtCore.QEvent.KeyPress):
            return True
        return False

    def _drag(self, w):
        drag = QtGui.QDrag(w)
        md = QtCore.QMimeData()
        md.setData(self.MIME, w.property("bar_key").encode())
        drag.setMimeData(md)
        drag.setPixmap(w.grab())
        drag.setHotSpot(QtCore.QPoint(w.width() // 2, w.height() // 2))
        res = drag.exec(QtCore.Qt.MoveAction)
        self._marker.hide()
        key = w.property("bar_key")
        # a divider dragged off the toolbar and let go somewhere else is removed
        if res == QtCore.Qt.IgnoreAction and key and key.startswith("div_") \
                and not self.rect().contains(self.mapFromGlobal(QtGui.QCursor.pos())):
            self.remove_divider(key)

    def _drop_index(self, pos):
        """Where a dragged button lands: find the row under the pointer, then the gap within that row."""
        x, y = pos.x(), pos.y()
        keys = self.order()
        rows = [[it.widget().property("bar_key") for it in r[2]
                 if it.widget() is not None and it.widget().property("bar_key")]
                for r in getattr(self.lay, "rows", [])] or [keys]
        bands = getattr(self.lay, "rows", [(0, self.height(), None)])
        ri = len(rows) - 1
        for i, (top, bot, _) in enumerate(bands):
            if y < bot + self.lay._sp / 2:
                ri = i
                break
        row = [k for k in rows[ri] if k in keys]
        for k in row:
            if x < self.items[k].geometry().center().x():
                return keys.index(k)
        if not row:
            return len(keys)
        return keys.index(row[-1]) + 1

    def dragEnterEvent(self, ev):
        if ev.mimeData().hasFormat(self.MIME) and bytes(ev.mimeData().data(self.MIME)).decode() in self.items:
            ev.acceptProposedAction()

    def dragMoveEvent(self, ev):
        if not ev.mimeData().hasFormat(self.MIME):
            return
        ev.acceptProposedAction()
        keys = self.order()
        i = self._drop_index(ev.position())
        g = self.items[keys[i]].geometry() if i < len(keys) else self.items[keys[-1]].geometry()
        x = g.left() - 3 if i < len(keys) else g.right() + 1
        self._marker.setStyleSheet(f"background:{T['accent']};")
        self._marker.setGeometry(max(0, x), g.top(), 3, g.height())
        self._marker.show(); self._marker.raise_()

    def dragLeaveEvent(self, ev):
        self._marker.hide()

    def dropEvent(self, ev):
        self._marker.hide()
        key = bytes(ev.mimeData().data(self.MIME)).decode()
        if key not in self.items:
            return
        keys = self.order()
        i = self._drop_index(ev.position())
        old = keys.index(key)
        keys.remove(key)
        keys.insert(i - 1 if i > old else i, key)
        self.apply_order(keys)
        ev.acceptProposedAction()
        self.changed.emit(keys)


# ---------- pink noise out of your speakers (calibration + room EQ)
SPEAKER_CHANNELS = ["Left + Right", "Left only", "Right only"] + [f"Output {i}" for i in range(1, 33)]


def speaker_chs(c):
    """Output channel indices for a SPEAKER_CHANNELS entry."""
    if c == "Left + Right":
        return [0, 1]
    if c == "Left only":
        return [0]
    if c == "Right only":
        return [1]
    return [int(c.split()[-1]) - 1]


class NoiseControls(QtWidgets.QWidget):
    """Output picker + Play/Stop for pink noise. One shared player in the main window, so only one plays."""
    def __init__(self, main, noise="Full-band pink (20 Hz - 20 kHz)", compact=False):
        super().__init__()
        self.main = main
        self.player = main.noise_player
        g = QtWidgets.QGridLayout(self)
        g.setContentsMargins(0, 0, 0, 0)
        self.out = QtWidgets.QComboBox()
        self.out.setSizeAdjustPolicy(QtWidgets.QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.out.setMinimumContentsLength(18)
        self.chan = QtWidgets.QComboBox(); self.chan.addItems(SPEAKER_CHANNELS)
        self.noise = QtWidgets.QComboBox(); self.noise.addItems(list(NOISE_TYPES))
        self.noise.setCurrentText(noise)
        self.level = QtWidgets.QDoubleSpinBox(); self.level.setRange(-60, -6); self.level.setDecimals(0)
        self.level.setSuffix(" dBFS"); self.level.setSingleStep(1)
        nc = main.cfg.get("noise", {})
        self.level.setValue(nc.get("level", -20.0))
        self.populate()
        i = self.chan.findText(nc.get("channels", "Left + Right"))
        self.chan.setCurrentIndex(max(i, 0))
        self.play_text = "▶  Play pink noise"
        self.play = QtWidgets.QPushButton(self.play_text); self.play.setCheckable(True)
        self.play.clicked.connect(self.toggle)
        g.addWidget(QtWidgets.QLabel("Speakers out of"), 0, 0); g.addWidget(self.out, 0, 1, 1, 3)
        g.addWidget(QtWidgets.QLabel("Channels"), 1, 0); g.addWidget(self.chan, 1, 1)
        g.addWidget(QtWidgets.QLabel("Level"), 1, 2); g.addWidget(with_tip(self.level, "dBFS"), 1, 3)
        g.addWidget(QtWidgets.QLabel("Noise"), 2, 0); g.addWidget(self.noise, 2, 1)
        g.addWidget(self.play, 2, 2, 1, 2)
        g.setColumnStretch(1, 1); g.setColumnStretch(3, 1)
        for w in (self.out, self.chan, self.noise):
            w.currentIndexChanged.connect(self.changed)
        self.level.valueChanged.connect(self.changed)

    def populate(self):
        self.out.clear()
        if sd is not None:
            try:
                apis = sd.query_hostapis()
                default_out = sd.default.device[1] if sd.default.device else -1
                for i, d in enumerate(sd.query_devices()):
                    if d["max_output_channels"] > 0:
                        tag = "  (system output)" if i == default_out else ""
                        self.out.addItem(f"{d['name']}  [{apis[d['hostapi']]['name']}]{tag}", i)
            except Exception:
                pass
        self.out.addItem(SIM_OUT, None)
        want = self.main.cfg.get("noise", {}).get("out_device") or ""
        i = self.out.findText(want)
        if i < 0 and sd is not None:
            try:                       # default: the computer's current sound output
                i = self.out.findData(sd.default.device[1])
            except Exception:
                i = -1
        self.out.setCurrentIndex(i if i >= 0 else 0)

    def channels(self):
        return speaker_chs(self.chan.currentText())

    def changed(self, *_):
        self.main.cfg["noise"] = dict(out_device=self.out.currentText(), channels=self.chan.currentText(),
                                      level=self.level.value())
        if self.play.isChecked():
            self.start()

    def toggle(self, on):
        if on:
            if not self.main.running():
                self.main.run_btn.click()
            self.start()
        else:
            self.stop()

    def start(self):
        lo, hi = NOISE_TYPES[self.noise.currentText()]
        try:
            fs = self.player.open(self.out.currentData(), self.channels())
        except Exception as ex:
            self.play.setChecked(False)
            self.play.setText(self.play_text)
            message(self, "error", APP_NAME, f"Could not open the output:\n{ex}")
            return
        self.player.set_buffer(make_pink(fs, lo, min(hi, fs * 0.45), self.level.value(), seed=7))
        if self.main.sim is not None:
            self.main.sim.inject = self.player if self.out.currentData() is None else None
        self.player.owner = self
        self.play.setChecked(True)
        self.play.setText("■  Stop noise")

    def stop(self):
        if getattr(self.player, "owner", None) in (self, None):
            self.player.stop()
            if self.main.sim is not None and self.main.sim.inject is self.player:
                self.main.sim.inject = None
        self.play.setChecked(False)
        self.play.setText(self.play_text)


class Tile(QtWidgets.QFrame):
    def __init__(self, title, size=22, tip=""):
        super().__init__()
        self.setObjectName("tile")
        self.tip = tip
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(10, 6, 10, 6)
        lay.setSpacing(0)
        self.t = QtWidgets.QLabel(title)
        self.v = QtWidgets.QLabel()
        self.v.setAlignment(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
        self.v.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred)
        self.t.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred)
        self.s = QtWidgets.QLabel("")
        self.s.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred)
        self.s.setAlignment(QtCore.Qt.AlignRight)
        self.size = size
        self.color = None
        self.info = InfoTip()
        row = QtWidgets.QHBoxLayout(); row.setContentsMargins(0, 0, 0, 0); row.setSpacing(5)
        row.addWidget(self.t, 1); row.addWidget(self.info, 0, QtCore.Qt.AlignTop)
        lay.addLayout(row)
        for w in (self.v, self.s):
            lay.addWidget(w)
        self._update_info(title)
        self.refresh_theme()
        self.set(None)

    def _update_info(self, title):
        self.info.set_text(explain(title) or self.tip)

    def refresh_theme(self):
        m = (6, 2, 6, 2) if COMPACT else (10, 6, 10, 6)     # compact mode: tighter tiles, the numbers get the room
        self.layout().setContentsMargins(*m)
        if getattr(self, "big_title", False):      # main meter: make the weighting impossible to miss
            self.t.setStyleSheet(f"color:{T['fg']}; font-size:{10 if COMPACT else 12}pt; font-weight:700; "
                                 "background:transparent;")
        else:
            self.t.setStyleSheet(f"color:{T['dim']}; font-size:{8 if COMPACT else 9}pt; background:transparent;")
        self.s.setStyleSheet(f"color:{T['dim']}; font-size:8pt; background:transparent;")
        self._paint_value()

    def _paint_value(self):
        self.v.setStyleSheet(f"color:{self.color or T['fg']}; font-size:{self.size}pt; font-weight:600;"
                             f"{MONO} background:transparent;")

    def set_size(self, pt):
        pt = int(pt)
        if pt != self.size:
            self.size = pt
            self._paint_value()

    def set(self, val, color=None, sub=None, title=None, text=None):
        if text is None and (val is None or not np.isfinite(val)):
            color = T["dim"]          # stopped / no data yet: a quiet grey "--.-"
        self.v.setText(text if text is not None else fmt(val))
        if color != self.color:
            self.color = color
            self._paint_value()
        if sub is not None:
            self.s.setText(sub)
        if title and title != self.t.text():
            self.t.setText(title)
            self._update_info(title)


# colours for the extra ranges you tick "Show" on (the active target is always green)
TARGET_EXTRA_COLORS = ["#4f8ff7", "#b07cf0", "#f0a04b", "#3fc1c9", "#e86fa8"]


def paint_target_band(p, rect, tg, label=True, color=None, fill_alpha=40):
    """Soft stripe + dashed edges for a level target (rect = the band's area in widget coordinates).
    Green for the active target; extra 'shown' ranges pass their own colour."""
    c = QtGui.QColor(color or T["green"]); c.setAlpha(fill_alpha)
    p.fillRect(rect, c)
    c.setAlpha(170)
    p.setPen(QtGui.QPen(c, 1, QtCore.Qt.DashLine))
    if rect.height() > rect.width():           # vertical band (level bar): edges are left / right
        p.drawLine(rect.topLeft(), rect.bottomLeft()); p.drawLine(rect.topRight(), rect.bottomRight())
    else:
        p.drawLine(rect.topLeft(), rect.topRight()); p.drawLine(rect.bottomLeft(), rect.bottomRight())
    if label and rect.width() > 60:
        p.setPen(c)
        p.drawText(rect.adjusted(6, 0, -4, 0), QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter,   # left: "now" is right
                   f"🎯 {tg['name']} {tg['lo']:g}–{tg['hi']:g}")


class LevelBar(QtWidgets.QWidget):
    """Horizontal bar meter with 2-second peak hold."""
    def __init__(self, lo=30, hi=130):
        super().__init__()
        self.lo, self.hi = lo, hi
        self.level = self.peak = lo
        self.peak_t = 0
        self.warn, self.alarm = 95, 100
        self.target = None
        self.extra = []          # other ranges ticked "Show" in Settings → Targets: [(target, colour)]
        self.setMinimumHeight(40)

    def setLevel(self, v):
        v = v if np.isfinite(v) else self.lo
        self.level = v
        now = time.time()
        if v >= self.peak or now - self.peak_t > 2:
            self.peak, self.peak_t = v, now
        self.update()

    def paintEvent(self, _):
        p = QtGui.QPainter(self)
        r = self.rect().adjusted(8, 4, -8, -16)
        p.fillRect(r, QtGui.QColor(T["track"]))
        frac = lambda v: (min(max(v, self.lo), self.hi) - self.lo) / (self.hi - self.lo)
        x = lambda v: r.left() + frac(v) * r.width()
        g = QtGui.QLinearGradient(r.left(), 0, r.right(), 0)
        fw, fa = frac(self.warn), frac(self.alarm)
        for pos, col in ((0, T["green"]), (max(fw - 1e-3, 0), T["green"]), (fw, T["yellow"]),
                         (max(fa - 1e-3, fw), T["yellow"]), (fa, T["red"]), (1, T["red"])):
            g.setColorAt(pos, QtGui.QColor(col))
        p.fillRect(QtCore.QRectF(r.left(), r.top(), x(self.level) - r.left(), r.height()), g)
        for tg, col in self.extra:
            paint_target_band(p, QtCore.QRectF(QtCore.QPointF(x(tg["lo"]), r.top()),
                                               QtCore.QPointF(x(tg["hi"]), r.bottom())), tg, False, col, 28)
        if self.target:
            tr = QtCore.QRectF(QtCore.QPointF(x(self.target["lo"]), r.top()),
                               QtCore.QPointF(x(self.target["hi"]), r.bottom()))
            paint_target_band(p, tr, self.target, label=False)
        p.setPen(QtGui.QPen(QtGui.QColor(T["fg"]), 2))
        p.drawLine(QtCore.QPointF(x(self.peak), r.top()), QtCore.QPointF(x(self.peak), r.bottom()))
        p.setPen(QtGui.QColor(T["dim"]))
        f = p.font(); f.setPointSize(8); p.setFont(f)
        for v in range(self.lo, self.hi + 1, 10):
            xx = x(v)
            p.drawLine(QtCore.QPointF(xx, r.bottom()), QtCore.QPointF(xx, r.bottom() + 3))
            p.drawText(QtCore.QRectF(xx - 20, r.bottom() + 2, 40, 14), QtCore.Qt.AlignCenter, str(v))


GRAPH_FLOOR = 20     # dB: level graphs never scale below this (quiet rooms sit at 25-35 dBA)


def robust_low(vals):
    """Lowest level worth scaling a graph to: ignores the odd dropout / start-up sample far below the rest
    (one silent buffer when the input opens used to pull the axis down to -80 dB)."""
    a = np.asarray(vals, dtype=float)
    a = a[np.isfinite(a)]
    if not len(a):
        return 40.0
    return float(np.percentile(a, 2)) if len(a) >= 20 else float(a.min())


class HistoryStrip(QtWidgets.QWidget):
    """Scrolling level history (default 5 minutes) under the big number."""
    def __init__(self, secs=300):
        super().__init__()
        self.secs = secs
        self.pts = collections.deque()
        self.warn, self.alarm = 95, 100
        self.lo, self.hi = 40, 120
        self.target = None
        self.extra = []          # other ranges ticked "Show" in Settings → Targets: [(target, colour)]
        self.leq_pts = collections.deque()
        self._last = 0
        self.setMinimumHeight(50)

    def add(self, v, leq1m=None):
        now = time.time()
        if now - self._last < 0.1:
            return
        self._last = now
        self.pts.append((now, v if np.isfinite(v) else float("nan")))
        if leq1m is not None:
            self.leq_pts.append((now, leq1m))
        while self.pts and self.pts[0][0] < now - self.secs:
            self.pts.popleft()
        while self.leq_pts and self.leq_pts[0][0] < now - self.secs:
            self.leq_pts.popleft()
        self.update()

    def clear(self):
        self.pts.clear(); self.leq_pts.clear(); self.update()

    def paintEvent(self, _):
        p = QtGui.QPainter(self)
        p.setRenderHint(QtGui.QPainter.Antialiasing)
        r = QtCore.QRectF(self.rect().adjusted(34, 6, -8, -16))
        p.fillRect(r, QtGui.QColor(T["track"]))
        vals = [v for _, v in self.pts if np.isfinite(v)]
        if vals:   # auto-range in 10 dB steps, always showing the red line (and the target band)
            lo = min([robust_low(vals), self.warn] + [tg["lo"] for tg in ([self.target] if self.target else [])
                                               + [t for t, _ in self.extra]]) - 5
            hi = max(max(vals), self.alarm) + 3
            self.lo, self.hi = max(GRAPH_FLOOR, 10 * math.floor(lo / 10)), 10 * math.ceil(hi / 10)
        span = max(self.hi - self.lo, 10)
        y = lambda v: r.bottom() - (min(max(v, self.lo), self.hi) - self.lo) / span * r.height()
        now = time.time()
        x = lambda t: r.right() - (now - t) / self.secs * r.width()
        f = p.font(); f.setPointSize(8); p.setFont(f)
        for v in range(int(self.lo), int(self.hi) + 1, 10):
            p.setPen(QtGui.QPen(QtGui.QColor(T["grid"]), 1))
            p.drawLine(QtCore.QPointF(r.left(), y(v)), QtCore.QPointF(r.right(), y(v)))
            p.setPen(QtGui.QColor(T["dim"]))
            p.drawText(QtCore.QRectF(0, y(v) - 7, 30, 14), QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter, str(v))
        for m in range(0, int(self.secs) + 1, 60):
            xx = r.right() - m / self.secs * r.width()
            p.drawText(QtCore.QRectF(xx - 25, r.bottom() + 1, 50, 14), QtCore.Qt.AlignCenter,
                       "now" if m == 0 else f"-{m // 60}m")
        for tg, col in self.extra:
            paint_target_band(p, QtCore.QRectF(QtCore.QPointF(r.left(), y(tg["hi"])),
                                               QtCore.QPointF(r.right(), y(tg["lo"]))), tg, True, col, 28)
        if self.target:
            paint_target_band(p, QtCore.QRectF(QtCore.QPointF(r.left(), y(self.target["hi"])),
                                               QtCore.QPointF(r.right(), y(self.target["lo"]))), self.target)
        if len(self.pts) > 1:
            path = QtGui.QPainterPath()
            path.moveTo(x(self.pts[0][0]), r.bottom())
            for t, v in self.pts:
                path.lineTo(x(t), y(v if np.isfinite(v) else self.lo))
            path.lineTo(x(self.pts[-1][0]), r.bottom())
            g = QtGui.QLinearGradient(0, r.bottom(), 0, r.top())
            fw = (self.warn - self.lo) / span
            fa = (self.alarm - self.lo) / span
            for pos, col in ((0, T["green"]), (fw - 1e-3, T["green"]), (fw, T["yellow"]),
                             (fa - 1e-3, T["yellow"]), (fa, T["red"]), (1, T["red"])):
                c = QtGui.QColor(col); c.setAlpha(150)
                g.setColorAt(min(max(pos, 0), 1), c)
            p.fillPath(path, g)
        if len(self.leq_pts) > 1:
            p.setPen(QtGui.QPen(QtGui.QColor(T["fg"]), 1.5))
            pl = QtGui.QPolygonF([QtCore.QPointF(x(t), y(v)) for t, v in self.leq_pts if np.isfinite(v)])
            p.drawPolyline(pl)
        p.setPen(QtGui.QPen(QtGui.QColor(T["red"]), 1, QtCore.Qt.DashLine))
        p.drawLine(QtCore.QPointF(r.left(), y(self.alarm)), QtCore.QPointF(r.right(), y(self.alarm)))
        p.setPen(QtGui.QColor(T["dim"]))
        p.drawText(r.adjusted(6, 2, 0, 0), QtCore.Qt.AlignLeft | QtCore.Qt.AlignTop, "— LAeq 1 min")


# The hand's visual weight sits low (the palm and fist are below the thumb), so lift it a little for optical centering.
THUMB_NUDGE = "translate(1 -5)"
THUMB_SVG = """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 100 100">
<circle cx="50" cy="50" r="48" fill="{bg}"/>
<g transform="{xf}" fill="#ffffff">
  <rect x="20" y="47" width="13" height="33" rx="3"/>
  <path d="M37 50 L37 76 Q37 80 41 80 L68 80 Q74 80 75 74 L79 56 Q80 49 73 49 L58 49
           L60 33 Q61 22 53 21 Q49 21 48 26 L44 42 Q42 47 37 50 Z"/>
</g>
<g transform="{xf}" stroke="{bg}" stroke-width="2.5" stroke-linecap="round">
  <line x1="62" y1="58" x2="77" y2="58"/>
  <line x1="62" y1="66" x2="76" y2="66"/>
  <line x1="62" y1="73" x2="75" y2="73"/>
</g>
</svg>"""
# "Too loud": a red disc with a fader being pulled down (friendlier than a thumbs-down).
FADER_SVG = """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 100 100">
<defs>
  <linearGradient id="fdrBg" x1="0" y1="0" x2="0" y2="1">
    <stop offset="0" stop-color="#f05a5a"/><stop offset="1" stop-color="#c92e2e"/>
  </linearGradient>
  <linearGradient id="fdrCap" x1="0" y1="0" x2="0" y2="1">
    <stop offset="0" stop-color="#ffffff"/><stop offset="1" stop-color="#d4d7dc"/>
  </linearGradient>
</defs>
<circle cx="50" cy="50" r="48" fill="url(#fdrBg)"/>
<g stroke="#ffffff" stroke-opacity="0.45" stroke-width="2.5" stroke-linecap="round">
  <line x1="24" y1="26" x2="32" y2="26"/>
  <line x1="24" y1="38" x2="32" y2="38"/>
  <line x1="24" y1="50" x2="32" y2="50"/>
  <line x1="24" y1="62" x2="32" y2="62"/>
  <line x1="24" y1="74" x2="32" y2="74"/>
</g>
<rect x="38.5" y="18" width="9" height="64" rx="4.5" fill="#8a1c1c"/>
<rect x="28" y="56" width="30" height="17" rx="3.5" fill="url(#fdrCap)"/>
<line x1="31" y1="64.5" x2="55" y2="64.5" stroke="#c92e2e" stroke-width="2.5" stroke-linecap="round"/>
<g stroke="#ffffff" stroke-width="5.5" stroke-linecap="round" stroke-linejoin="round" fill="none">
  <line x1="72" y1="32" x2="72" y2="66"/>
  <polyline points="63,57 72,67 81,57"/>
</g>
</svg>"""


def meter_svg(state):
    """The meter icon for a state: green thumbs-up (good), red fader-down (bad), grey thumb (off)."""
    if state == "bad":
        return FADER_SVG
    return THUMB_SVG.format(bg="#2ea866" if state == "good" else "#8a9099", xf=THUMB_NUDGE)


class Thumb(QtWidgets.QWidget):
    """Green thumbs-up below the red level, red fader-down at/above it, grey when stopped."""
    def __init__(self, size=150):
        super().__init__()
        self.setFixedSize(size, size)
        self.r = {k: QtSvg.QSvgRenderer(QtCore.QByteArray(meter_svg(k).encode())) for k in ("good", "bad", "off")}
        self.state = "off"

    def set_size(self, px):
        px = int(px)
        if px != self.width():
            self.setFixedSize(px, px)

    def setState(self, st):
        if st != self.state:
            self.state = st
            self.update()

    def paintEvent(self, _):
        p = QtGui.QPainter(self)
        p.setRenderHint(QtGui.QPainter.Antialiasing)
        self.r[self.state].render(p, QtCore.QRectF(self.rect()))


# ---------- easter eggs: little moments drawn over the big meter (never block clicks, never hide alarms long)
class EggOverlay(QtWidgets.QWidget):
    """Transparent layer over the main meter tile: gold-star 'Reference Level Achieved' and the
    over-110 dB 'needle snapped' glitch with a Warranty Void sticker."""
    def __init__(self, panel, target):
        super().__init__(panel)
        self.panel, self.target = panel, target      # target() -> the widget we draw over right now
        self.setAttribute(QtCore.Qt.WA_TransparentForMouseEvents, True)
        self.setAttribute(QtCore.Qt.WA_NoSystemBackground, True)
        self.kind, self.t0, self.dur = None, 0.0, 1.0
        self.rng = np.random.default_rng()
        self.stars = []
        self.timer = QtCore.QTimer(self); self.timer.timeout.connect(self._frame)
        panel.installEventFilter(self)
        self.hide()

    def eventFilter(self, obj, ev):
        if ev.type() == QtCore.QEvent.Resize:
            self.setGeometry(self.target().geometry())
        return False

    def play(self, kind):
        self.kind, self.t0 = kind, time.time()
        self.dur = 2.6 if kind == "ref" else 1.1
        if kind == "ref":
            self.stars = [(self.rng.uniform(0, 2 * math.pi), self.rng.uniform(0.35, 1.0), self.rng.uniform(5, 11),
                           self.rng.uniform(-3, 3)) for _ in range(22)]
        self.setGeometry(self.target().geometry())
        self.show(); self.raise_()
        self.timer.start(16)

    def _frame(self):
        if time.time() - self.t0 > self.dur:
            self.timer.stop(); self.hide(); self.kind = None
        self.update()

    @staticmethod
    def _star(cx, cy, r):
        path = QtGui.QPainterPath()
        for i in range(10):
            a = -math.pi / 2 + i * math.pi / 5
            rr = r if i % 2 == 0 else r * 0.45
            pt = QtCore.QPointF(cx + math.cos(a) * rr, cy + math.sin(a) * rr)
            path.moveTo(pt) if i == 0 else path.lineTo(pt)
        path.closeSubpath()
        return path

    def paintEvent(self, _):
        if not self.kind:
            return
        p = QtGui.QPainter(self)
        p.setRenderHint(QtGui.QPainter.Antialiasing)
        t = (time.time() - self.t0) / self.dur
        w, h = self.width(), self.height()
        if self.kind == "ref":
            ease = 1 - (1 - min(t * 2.2, 1.0)) ** 3
            fade = 1.0 if t < 0.75 else max(0.0, (1 - t) / 0.25)
            cx, cy = w * 0.5, h * 0.42
            R = min(w, h) * 0.45
            p.setPen(QtCore.Qt.NoPen)
            for ang, spd, size, spin in self.stars:
                d = R * spd * ease
                c = QtGui.QColor("#ffd34d"); c.setAlpha(int(255 * fade))
                p.setBrush(c)
                p.save()
                p.translate(cx + math.cos(ang) * d, cy + math.sin(ang) * d)
                p.rotate(spin * 120 * t)
                p.drawPath(self._star(0, 0, size * (0.6 + 0.4 * ease)))
                p.restore()
            p.setOpacity(fade)
            f = QtGui.QFont(self.font()); f.setBold(True); f.setPointSizeF(max(12.0, min(w * 0.035, h * 0.07)))
            p.setFont(f)
            fm = QtGui.QFontMetricsF(f)
            text = "★  Reference Level Achieved  ★"
            tw = fm.horizontalAdvance(text) + 36
            box = QtCore.QRectF(cx - tw / 2, h * 0.72 - fm.height(), tw, fm.height() * 1.6)
            p.setBrush(QtGui.QColor(20, 16, 4, 200)); p.setPen(QtGui.QPen(QtGui.QColor("#ffd34d"), 2))
            p.drawRoundedRect(box, 10, 10)
            p.setPen(QtGui.QColor("#ffd34d"))
            p.drawText(box, QtCore.Qt.AlignCenter, text)
        else:   # "glitch": the meter 'breaks' for a moment, then pulls itself together
            k = max(0.0, 1 - t)
            for _ in range(int(14 * k) + 2):           # torn scanlines
                y = self.rng.uniform(0, h); hh = self.rng.uniform(2, 10)
                c = QtGui.QColor(*(self.rng.integers(120, 255, 3).tolist()), int(90 * k))
                p.fillRect(QtCore.QRectF(self.rng.uniform(-40, 40), y, w, hh), c)
            pen = QtGui.QPen(QtGui.QColor(255, 230, 120, int(255 * k)), 2.2)
            p.setPen(pen)
            for _ in range(5):                         # sparks zig-zagging off the number
                x, y = self.rng.uniform(w * 0.45, w * 0.95), self.rng.uniform(h * 0.15, h * 0.5)
                path = QtGui.QPainterPath(QtCore.QPointF(x, y))
                for _ in range(4):
                    x += self.rng.uniform(-24, 24); y += self.rng.uniform(-18, 18)
                    path.lineTo(x, y)
                p.drawPath(path)
            # the sticker, slapped on at an angle in the corner (not over the number)
            p.save()
            sw, sh = max(120.0, w * 0.16), max(44.0, w * 0.055)
            p.translate(w * 0.16, h * 0.72)
            p.rotate(-12 + 4 * math.sin(t * 20) * k)
            r = QtCore.QRectF(-sw / 2, -sh / 2, sw, sh)
            p.setPen(QtGui.QPen(QtGui.QColor("#7a5c00"), 2)); p.setBrush(QtGui.QColor("#ffd21f"))
            p.drawRoundedRect(r, 6, 6)
            p.setPen(QtGui.QPen(QtGui.QColor("#111111"), 1, QtCore.Qt.DashLine))
            p.drawRoundedRect(r.adjusted(4, 4, -4, -4), 4, 4)
            f = QtGui.QFont(self.font()); f.setBold(True); f.setPointSizeF(sh * 0.30)
            p.setFont(f); p.setPen(QtGui.QColor("#111111"))
            p.drawText(r, QtCore.Qt.AlignCenter, "WARRANTY\nVOID")
            p.restore()


class RetroVu(QtWidgets.QWidget):
    """Secret skin for the big meter: walnut panel, cream VU face, swinging needle, glowing tubes and a little
    nixie-style readout. All drawn here from scratch."""
    LO, HI = 40.0, 120.0

    def __init__(self):
        super().__init__()
        self.level = float("nan")
        self.needle = self.LO
        self.vel = 0.0
        self.alarm = 100.0
        self.warn = 95.0
        self.color = "#e8e8e8"
        self._last = time.time()
        rng = np.random.default_rng(7)
        self.grain = [(rng.uniform(0, 1), rng.uniform(0.002, 0.012), rng.uniform(-0.15, 0.15), rng.uniform(0, 6.28))
                      for _ in range(70)]
        self.setMinimumSize(200, 120)

    def set_level(self, v, color, warn, alarm):
        self.level, self.color, self.warn, self.alarm = v, color, warn, alarm
        now = time.time(); dt = min(0.1, now - self._last); self._last = now
        target = v if np.isfinite(v) else self.LO
        target = min(max(target, self.LO - 2), self.HI + 1.5)
        # a damped spring: the needle swings up, overshoots a touch and settles, like a real movement
        k, damp = 90.0, 13.0
        self.vel += (k * (target - self.needle) - damp * self.vel) * dt
        self.needle += self.vel * dt
        self.update()

    def _ang(self, v):                                 # dB -> needle angle (degrees from vertical)
        f = (min(max(v, self.LO - 2), self.HI + 1.5) - self.LO) / (self.HI - self.LO)
        return -48 + 96 * f

    def paintEvent(self, _):
        p = QtGui.QPainter(self)
        p.setRenderHint(QtGui.QPainter.Antialiasing)
        W, H = self.width(), self.height()
        # walnut panel
        wood = QtGui.QLinearGradient(0, 0, 0, H)
        wood.setColorAt(0, QtGui.QColor("#6b3f22")); wood.setColorAt(0.5, QtGui.QColor("#5a321a"))
        wood.setColorAt(1, QtGui.QColor("#3f2312"))
        panel = QtCore.QRectF(0, 0, W, H).adjusted(1, 1, -1, -1)
        p.setPen(QtGui.QPen(QtGui.QColor("#2a160a"), 2)); p.setBrush(wood)
        p.drawRoundedRect(panel, 10, 10)
        p.save(); p.setClipRect(panel)
        for y, thick, tilt, ph in self.grain:
            c = QtGui.QColor(30, 14, 4, 50)
            p.setPen(QtGui.QPen(c, max(1.0, thick * H)))
            path = QtGui.QPainterPath(QtCore.QPointF(0, y * H))
            for i in range(1, 13):
                x = W * i / 12
                path.lineTo(x, y * H + tilt * x * 0.2 + math.sin(ph + i * 0.9) * H * 0.012)
            p.drawPath(path)
        p.restore()
        for sx, sy in ((14, 14), (W - 14, 14), (14, H - 14), (W - 14, H - 14)):   # brass screws
            g = QtGui.QRadialGradient(QtCore.QPointF(sx - 2, sy - 2), 7)
            g.setColorAt(0, QtGui.QColor("#f3d98a")); g.setColorAt(1, QtGui.QColor("#8a6a22"))
            p.setPen(QtCore.Qt.NoPen); p.setBrush(g); p.drawEllipse(QtCore.QPointF(sx, sy), 5, 5)
            p.setPen(QtGui.QPen(QtGui.QColor("#5a4512"), 1.2)); p.drawLine(QtCore.QPointF(sx - 3, sy + 2), QtCore.QPointF(sx + 3, sy - 2))
        # layout: face on top, tubes + readout underneath
        tube_h = max(34.0, H * 0.2)
        face = QtCore.QRectF(W * 0.08, H * 0.07, W * 0.84, H - tube_h - H * 0.14)
        fg = QtGui.QLinearGradient(0, face.top(), 0, face.bottom())
        fg.setColorAt(0, QtGui.QColor("#fbf1d6")); fg.setColorAt(1, QtGui.QColor("#e9d9ae"))
        p.setPen(QtGui.QPen(QtGui.QColor("#1b120a"), 3)); p.setBrush(fg)
        p.drawRoundedRect(face, 8, 8)
        # scale arc
        cx = face.center().x()
        R = min(face.width() * 0.48, face.height() * 0.92)
        cy = face.top() + face.height() * 0.12 + R
        arc = QtCore.QRectF(cx - R * 0.86, cy - R * 0.86, R * 1.72, R * 1.72)
        p.setPen(QtGui.QPen(QtGui.QColor("#2b2118"), 2)); p.setBrush(QtCore.Qt.NoBrush)
        a0, a1 = 90 + 48, 90 - 48
        a_red = 90 - self._ang(self.alarm)
        p.drawArc(arc, int(a1 * 16), int((a0 - a1) * 16))
        p.setPen(QtGui.QPen(QtGui.QColor("#c3261e"), max(4.0, R * 0.05), QtCore.Qt.SolidLine, QtCore.Qt.FlatCap))
        p.drawArc(arc, int(a1 * 16), int((a_red - a1) * 16))
        f = QtGui.QFont(self.font()); f.setPointSizeF(max(7.0, R * 0.075)); f.setBold(True)
        p.setFont(f)
        for v in range(int(self.LO), int(self.HI) + 1, 5):
            ang = math.radians(self._ang(v))
            major = v % 10 == 0
            r0, r1 = R * 0.86, R * (0.96 if major else 0.92)
            col = QtGui.QColor("#c3261e" if v >= self.alarm else "#2b2118")
            p.setPen(QtGui.QPen(col, 2 if major else 1.2))
            p.drawLine(QtCore.QPointF(cx + math.sin(ang) * r0, cy - math.cos(ang) * r0),
                       QtCore.QPointF(cx + math.sin(ang) * r1, cy - math.cos(ang) * r1))
            if major:
                rt = R * 1.06
                p.drawText(QtCore.QRectF(cx + math.sin(ang) * rt - 20, cy - math.cos(ang) * rt - 10, 40, 20),
                           QtCore.Qt.AlignCenter, str(v))
        f2 = QtGui.QFont(f); f2.setPointSizeF(max(8.0, R * 0.09)); f2.setItalic(True)
        p.setFont(f2); p.setPen(QtGui.QColor("#2b2118"))
        p.drawText(QtCore.QRectF(cx - R * 0.5, cy - R * 0.5, R, R * 0.2), QtCore.Qt.AlignCenter, "dB SPL")
        # needle (+ a soft shadow), pivot cap hidden below the face edge like a real meter
        ang = math.radians(self._ang(self.needle))
        tip = QtCore.QPointF(cx + math.sin(ang) * R * 0.95, cy - math.cos(ang) * R * 0.95)
        base = QtCore.QPointF(cx, cy)
        p.save(); p.setClipRect(face.adjusted(3, 3, -3, -3))
        p.setPen(QtGui.QPen(QtGui.QColor(0, 0, 0, 60), 4)); p.drawLine(base + QtCore.QPointF(3, 3), tip + QtCore.QPointF(3, 3))
        p.setPen(QtGui.QPen(QtGui.QColor("#111111"), 2.2)); p.drawLine(base, tip)
        p.restore()
        # glowing tubes, brighter when it's loud
        lvl = self.level if np.isfinite(self.level) else self.LO
        heat = min(max((lvl - 55) / 50, 0.08), 1.0)
        n = 2
        ty = face.bottom() + H * 0.04
        tw = max(22.0, tube_h * 0.6)
        read_w = max(110.0, W * 0.3)
        xs = [W * 0.5 - read_w / 2 - 18 - tw, W * 0.5 + read_w / 2 + 18]
        for i in range(n):
            x = xs[i]
            body = QtCore.QRectF(x, ty, tw, tube_h)
            glow = QtGui.QRadialGradient(body.center(), tw * 1.4)
            flick = 0.85 + 0.15 * math.sin(time.time() * (9 + i * 3))
            glow.setColorAt(0, QtGui.QColor(255, 150, 40, int(200 * heat * flick)))
            glow.setColorAt(1, QtGui.QColor(255, 120, 20, 0))
            p.setPen(QtCore.Qt.NoPen); p.setBrush(glow); p.drawEllipse(body.center(), tw * 1.4, tw * 1.4)
            glass = QtGui.QLinearGradient(body.left(), 0, body.right(), 0)
            glass.setColorAt(0, QtGui.QColor(255, 255, 255, 40)); glass.setColorAt(0.5, QtGui.QColor(255, 210, 150, 90))
            glass.setColorAt(1, QtGui.QColor(255, 255, 255, 30))
            p.setPen(QtGui.QPen(QtGui.QColor(255, 230, 200, 120), 1)); p.setBrush(glass)
            p.drawRoundedRect(body, tw / 2, tw / 2)
            p.setPen(QtGui.QPen(QtGui.QColor(255, 170, 60, int(80 + 175 * heat)), 2))
            p.drawLine(QtCore.QPointF(body.center().x(), body.top() + tube_h * 0.3),
                       QtCore.QPointF(body.center().x(), body.bottom() - tube_h * 0.2))
        # nixie-style readout
        rd = QtCore.QRectF(W * 0.5 - read_w / 2, ty, read_w, tube_h)
        p.setPen(QtGui.QPen(QtGui.QColor("#1a0d05"), 2)); p.setBrush(QtGui.QColor("#120a06"))
        p.drawRoundedRect(rd, 6, 6)
        f3 = QtGui.QFont("Menlo"); f3.setStyleHint(QtGui.QFont.Monospace); f3.setBold(True)
        f3.setPointSizeF(max(10.0, tube_h * 0.5))
        p.setFont(f3)
        txt = fmt(self.level).strip() if np.isfinite(self.level) else "--.-"
        col = QtGui.QColor("#ff9a3c")
        if np.isfinite(self.level) and self.level >= self.alarm:
            col = QtGui.QColor("#ff4a3a")
        for blur, a in ((3, 60), (1.5, 110)):
            p.setPen(QtGui.QColor(col.red(), col.green(), col.blue(), a))
            p.drawText(rd.translated(blur, 0), QtCore.Qt.AlignCenter, txt)
            p.drawText(rd.translated(-blur, 0), QtCore.Qt.AlignCenter, txt)
        p.setPen(col); p.drawText(rd, QtCore.Qt.AlignCenter, txt)


class KeyCombo(QtCore.QObject):
    """Watches the arrow keys typed while ServiceSPL is in front; fires when the secret sequence comes up."""
    SEQ = [QtCore.Qt.Key_Up, QtCore.Qt.Key_Up, QtCore.Qt.Key_Down, QtCore.Qt.Key_Down,
           QtCore.Qt.Key_Left, QtCore.Qt.Key_Right, QtCore.Qt.Key_Left, QtCore.Qt.Key_Right]

    def __init__(self, main, fn):
        super().__init__(main)
        self.main, self.fn, self.buf, self.t = main, fn, [], 0.0
        self._seen = None
        QtWidgets.QApplication.instance().installEventFilter(self)

    def eventFilter(self, obj, ev):
        if ev.type() == QtCore.QEvent.KeyPress and not ev.isAutoRepeat() \
                and QtWidgets.QApplication.activeWindow() is self.main:
            fw = QtWidgets.QApplication.focusWidget() or self.main
            if obj is not fw:                         # a key press reaches several widgets: count it once
                return False
            now = time.time()
            if now - self.t > 2.0:
                self.buf = []
            self.t = now
            self.buf = (self.buf + [ev.key()])[-len(self.SEQ):]
            if self.buf == self.SEQ:
                self.buf = []
                QtCore.QTimer.singleShot(0, self.fn)
        return False


SPEC_LUT = None


def spec_lut():
    """256-entry dark-blue -> purple -> orange -> yellow colour map (ARGB32)."""
    global SPEC_LUT
    if SPEC_LUT is None:
        anchors = np.array([[0, 0, 4], [40, 11, 84], [101, 21, 110], [159, 42, 99], [212, 72, 66],
                            [245, 125, 21], [250, 193, 39], [252, 255, 164]], float)
        xs = np.linspace(0, 1, len(anchors))
        t = np.linspace(0, 1, 256)
        rgb = np.stack([np.interp(t, xs, anchors[:, i]) for i in range(3)], 1).astype(np.uint32)
        SPEC_LUT = (0xFF000000 | (rgb[:, 0] << 16) | (rgb[:, 1] << 8) | rgb[:, 2]).astype(np.uint32)
    return SPEC_LUT


RTA_SCALES = ["Auto", "0–120", "20–120", "30–110", "40–100"]   # dB SPL ranges for the RTA's left axis


class SteadyScale:
    """Auto range that doesn't jump: goes up at once when a level would clip, comes down only after
    the spectrum has stayed well below the top for a few seconds. Always 10 dB steps."""
    def __init__(self, span=90, floor=0, min_top=60, drop_db=20, hold_s=6.0):
        self.span, self.floor, self.min_top, self.drop_db, self.hold_s = span, floor, min_top, drop_db, hold_s
        self.hi, self._low_since = None, None

    def update(self, peak, now=None):
        now = time.monotonic() if now is None else now
        want = max(10 * math.ceil((peak + 8) / 10), self.min_top)
        if self.hi is None or want > self.hi:
            self.hi, self._low_since = want, None
        elif want <= self.hi - self.drop_db:
            if self._low_since is None:
                self._low_since = now
            elif now - self._low_since >= self.hold_s:
                self.hi, self._low_since = want, None
        else:
            self._low_since = None
        return max(self.hi - self.span, self.floor), self.hi

    def reset(self):
        self.hi, self._low_since = None, None


RTA_SCALES = ["Auto", "0–120", "20–120", "30–110", "40–100"]   # dB SPL ranges for the RTA's left axis
RTA_PEAK_HOLD_S, RTA_PEAK_FALL_DB_S = 1.5, 8.0                  # falling peak caps: hang, then drift down
RTA_FB_DB, RTA_FB_MIN_SPL, RTA_FB_HOLD_S = 10.0, 55.0, 0.5      # feedback flag: dB above neighbours, floor, time


class SteadyScale:
    """Auto range that doesn't jump: goes up at once when a level would clip, comes down only after
    the spectrum has stayed well below the top for a few seconds. Always 10 dB steps."""
    def __init__(self, span=90, floor=0, min_top=60, drop_db=20, hold_s=6.0):
        self.span, self.floor, self.min_top, self.drop_db, self.hold_s = span, floor, min_top, drop_db, hold_s
        self.hi, self._low_since = None, None

    def update(self, peak, now=None):
        now = time.monotonic() if now is None else now
        want = max(10 * math.ceil((peak + 8) / 10), self.min_top)
        if self.hi is None or want > self.hi:
            self.hi, self._low_since = want, None
        elif want <= self.hi - self.drop_db:
            if self._low_since is None:
                self._low_since = now
            elif now - self._low_since >= self.hold_s:
                self.hi, self._low_since = want, None
        else:
            self._low_since = None
        return max(self.hi - self.span, self.floor), self.hi

    def reset(self):
        self.hi, self._low_since = None, None


def feedback_bands(levels, frac, thr=RTA_FB_DB, floor=RTA_FB_MIN_SPL):
    """Indexes of bands that stick up thr dB or more above their neighbourhood (median of the bands
    2-4 away on each side at 1/6 and 1/12, 1-3 away at 1/1 and 1/3) and are a local maximum."""
    lv = np.asarray(levels, float)
    n = len(lv)
    near, far = (2, 4) if frac >= 6 else (1, 3)
    out = []
    for i in range(1, n - 1):
        if lv[i] < floor or lv[i] < lv[i - 1] or lv[i] < lv[i + 1]:
            continue
        nb = [lv[j] for d in range(near, far + 1) for j in (i - d, i + d) if 0 <= j < n]
        if len(nb) >= 2 and lv[i] - float(np.median(nb)) >= thr:
            out.append(i)
    return out


class RtaWidget(QtWidgets.QWidget):
    def __init__(self):
        super().__init__()
        self.labels, self.levels, self.fc = [], np.zeros(0), np.zeros(0)
        self.peaks, self.peak_t = np.zeros(0), np.zeros(0)
        self.lo, self.hi = 20, 120
        self.view, self.scale, self.peak_mode = "Bars", "Auto", "Falling"
        self.frac, self.target, self.flag_fb = 3, "Off", True
        self.ref = None              # frozen reference trace (np.array), same bands as the live one
        self.auto = SteadyScale()
        self._anchor = None          # smoothed 250 Hz - 4 kHz level the target curve sits on
        self._fb_since = {}          # band -> time it started ringing
        self.fb_now = []
        self.setMinimumHeight(90)

    def set_view(self, view):
        self.view = view
        self.update()

    def set_scale(self, scale):
        self.scale = scale
        self.auto.reset()
        self.update()

    def set_data(self, labels, levels, fc=None):
        now = time.monotonic()
        if len(labels) != len(self.labels) or list(labels) != list(self.labels):
            self.peaks = np.full(len(labels), -999.0)
            self.peak_t = np.full(len(labels), now)
            self._fb_since = {}
        self.labels, self.levels = list(labels), np.asarray(levels, float)
        if fc is not None:
            self.fc = np.asarray(fc, float)
        if self.peak_mode == "Falling":
            age = now - self.peak_t
            fall = np.where(age > RTA_PEAK_HOLD_S, (age - RTA_PEAK_HOLD_S) * RTA_PEAK_FALL_DB_S, 0.0)
            shown = self.peaks - fall
            new = self.levels >= shown
            self.peaks = np.where(new, self.levels, self.peaks)
            self.peak_t = np.where(new, now, self.peak_t)
        else:
            self.peaks = np.maximum(self.peaks, self.levels)
        if self.flag_fb:
            hot = set(feedback_bands(self.levels, self.frac))
            self._fb_since = {i: self._fb_since.get(i, now) for i in hot}
            self.fb_now = sorted(i for i, t0 in self._fb_since.items() if now - t0 >= RTA_FB_HOLD_S)
        else:
            self._fb_since, self.fb_now = {}, []
        self.update()

    def shown_peaks(self):
        if self.peak_mode == "Falling" and len(self.peaks):
            age = time.monotonic() - self.peak_t
            return self.peaks - np.where(age > RTA_PEAK_HOLD_S, (age - RTA_PEAK_HOLD_S) * RTA_PEAK_FALL_DB_S, 0.0)
        return self.peaks

    def reset_peaks(self):
        self.peaks = np.full(len(self.labels), -999.0)
        self.peak_t = np.full(len(self.labels), time.monotonic())
        self._fb_since, self.fb_now = {}, []
        self._anchor = None
        self.auto.reset()

    def web_data(self, title):
        """What the panel shows right now, as plain numbers for the web view's RTA."""
        r1 = lambda a: [round(float(v), 1) for v in a]
        n = len(self.levels)
        lo, hi = self._range()
        tgt = self._target_curve()
        return {"title": title, "view": self.view, "lo": lo, "hi": hi, "labels": self.labels, "fc": r1(self.fc),
                "levels": r1(self.levels), "peaks": None if self.peak_mode == "Off" else r1(self.shown_peaks()),
                "target": None if tgt is None else r1(tgt),
                "ref": r1(self.ref) if self.ref is not None and len(self.ref) == n else None,
                "fb": list(self.fb_now)}

    def _range(self):
        if self.scale != "Auto":
            try:
                lo, hi = (int(t) for t in self.scale.replace("–", "-").split("-"))
                return lo, hi
            except ValueError:
                pass
        if len(self.levels) and np.isfinite(np.nanmax(self.levels)):
            top = float(np.nanmax(self.levels))
            if self.ref is not None and len(self.ref) == len(self.levels):
                top = max(top, float(np.nanmax(self.ref)))
            return self.auto.update(top)
        return self.lo, self.hi

    def _target_curve(self):
        """Target levels per band, or None. Sits on the (smoothed) 250 Hz - 4 kHz level of the
        frozen reference if there is one, else the live trace."""
        fn = EQ_TARGETS.get(self.target)
        if fn is None or not len(self.fc) or len(self.fc) != len(self.levels):
            return None
        mid = (self.fc >= 250) & (self.fc <= 4000)
        if not mid.any():
            return None
        tgt = fn(self.fc)
        src = self.ref if self.ref is not None and len(self.ref) == len(self.levels) else self.levels
        a = float(np.mean(src[mid] - tgt[mid]))
        self._anchor = a if self._anchor is None or src is self.ref else self._anchor + 0.05 * (a - self._anchor)
        return tgt + self._anchor

    def paintEvent(self, _):
        p = QtGui.QPainter(self)
        r = QtCore.QRectF(self.rect().adjusted(32, 6, -6, -18))
        p.fillRect(r, QtGui.QColor(T["track"]))
        f = p.font(); f.setPointSize(8); p.setFont(f)
        self.lo, self.hi = self._range()
        span = max(self.hi - self.lo, 10)
        y = lambda v: r.bottom() - (min(max(v, self.lo), self.hi) - self.lo) / span * r.height()
        step = 10 if span <= 100 else 20
        for v in range(int(self.lo), int(self.hi) + 1, step):
            p.setPen(QtGui.QColor(T["grid"]))
            p.drawLine(QtCore.QPointF(r.left(), y(v)), QtCore.QPointF(r.right(), y(v)))
            p.setPen(QtGui.QColor(T["dim"]))
            p.drawText(QtCore.QRectF(0, y(v) - 7, 28, 14), QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter, str(v))
        n = len(self.levels)
        if not n:
            p.setPen(QtGui.QColor(T["dim"]))
            p.drawText(r, QtCore.Qt.AlignCenter, "Turn the meter ON to see the spectrum")
            return
        bw = r.width() / n
        cx = lambda i: r.left() + (i + 0.5) * bw
        line = lambda vals: QtGui.QPolygonF([QtCore.QPointF(cx(i), y(v)) for i, v in enumerate(vals)])
        acc, red = QtGui.QColor(T["accent"]), QtGui.QColor(T["red"])
        fb = set(self.fb_now)
        peaks = self.shown_peaks() if self.peak_mode != "Off" else None
        p.setRenderHint(QtGui.QPainter.Antialiasing)
        if self.view == "Line":
            pts = line(self.levels)
            fill = QtGui.QPolygonF([QtCore.QPointF(cx(0), r.bottom())] + list(pts) + [QtCore.QPointF(cx(n - 1), r.bottom())])
            g = QtGui.QLinearGradient(0, r.bottom(), 0, r.top())
            c0, c1 = QtGui.QColor(acc), QtGui.QColor(acc)
            c0.setAlpha(25); c1.setAlpha(110)
            g.setColorAt(0, c0); g.setColorAt(1, c1)
            p.setPen(QtCore.Qt.NoPen); p.setBrush(g); p.drawPolygon(fill)
            p.setBrush(QtCore.Qt.NoBrush)
            if peaks is not None:
                p.setPen(QtGui.QPen(QtGui.QColor(T["dim"]), 1.2, QtCore.Qt.DashLine))
                p.drawPolyline(line(peaks))
            p.setPen(QtGui.QPen(acc.lighter(120), 2.4, QtCore.Qt.SolidLine, QtCore.Qt.RoundCap, QtCore.Qt.RoundJoin))
            p.drawPolyline(pts)
            for i in fb:
                p.setPen(QtCore.Qt.NoPen); p.setBrush(red)
                p.drawEllipse(QtCore.QPointF(cx(i), y(self.levels[i])), 4, 4)
            p.setBrush(QtCore.Qt.NoBrush)
        else:
            g = QtGui.QLinearGradient(0, r.bottom(), 0, r.top())
            g.setColorAt(0, acc.darker(130))
            g.setColorAt(1, acc.lighter(130))
            gap = 1 if bw >= 4 else 0
            p.setRenderHint(QtGui.QPainter.Antialiasing, False)
            for i, v in enumerate(self.levels):
                x0 = r.left() + i * bw
                p.fillRect(QtCore.QRectF(x0 + gap, y(v), bw - 2 * gap, r.bottom() - y(v)), red if i in fb else g)
                if peaks is not None:
                    p.setPen(QtGui.QPen(QtGui.QColor(T["fg"]), 2))
                    p.drawLine(QtCore.QPointF(x0 + gap, y(peaks[i])), QtCore.QPointF(x0 + bw - gap, y(peaks[i])))
            p.setRenderHint(QtGui.QPainter.Antialiasing)
        tgt = self._target_curve()
        if tgt is not None:
            tc = QtGui.QColor(T["green"]); tc.setAlpha(200)
            p.setPen(QtGui.QPen(tc, 2.0, QtCore.Qt.DashLine)); p.drawPolyline(line(tgt))
        if self.ref is not None and len(self.ref) == n:
            p.setPen(QtGui.QPen(QtGui.QColor(T["yellow"]), 1.8)); p.drawPolyline(line(self.ref))
        p.setRenderHint(QtGui.QPainter.Antialiasing, False)
        # legend for the overlays, top-left inside the plot
        lx = r.left() + 6
        for on, col, txt in ((self.ref is not None and len(self.ref) == n, T["yellow"], "Frozen"),
                             (tgt is not None, T["green"], "Target")):
            if on:
                p.setPen(QtGui.QColor(col))
                p.drawText(QtCore.QRectF(lx, r.top() + 2, 80, 14), QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter, "— " + txt)
                lx += p.fontMetrics().horizontalAdvance("— " + txt) + 12
        # feedback labels across the top
        if fb:
            bf = p.font(); bf.setBold(True); p.setFont(bf)
            p.setPen(red)
            for i in fb:
                txt = "⚠ " + self.labels[i]
                wdt = p.fontMetrics().horizontalAdvance(txt) + 4
                x = min(max(cx(i) - wdt / 2, r.left()), r.right() - wdt)
                p.drawText(QtCore.QRectF(x, r.top() + 16, wdt, 14), QtCore.Qt.AlignCenter, txt)
            p.setFont(f)
        # frequency labels: every 3rd band at 1/3, every band at 1/1, octave centres at 1/6 and 1/12
        p.setPen(QtGui.QColor(T["dim"]))
        if self.frac <= 3:
            every = 1 if (self.frac == 1 or n <= 12) else 3
            for i, lab in enumerate(self.labels):
                if every == 1 or i % 3 == 2:
                    p.drawText(QtCore.QRectF(cx(i) - bw / 2 - 12, r.bottom() + 2, bw + 24, 14), QtCore.Qt.AlignCenter, lab)
        elif len(self.fc) == n and n > 1:
            l0, l1 = math.log(self.fc[0]), math.log(self.fc[-1])
            last = -1e9
            for k, lab in enumerate(RTA_LABELS):
                if k % 3 != 2:
                    continue
                fo = 1000 * 10 ** ((k - 17) / 10)
                if not self.fc[0] <= fo <= self.fc[-1]:
                    continue
                x = cx(0) + (math.log(fo) - l0) / (l1 - l0) * (cx(n - 1) - cx(0))
                if x - last < 30:
                    continue
                last = x
                p.drawText(QtCore.QRectF(x - 20, r.bottom() + 2, 40, 14), QtCore.Qt.AlignCenter, lab)


class SpectrogramWidget(QtWidgets.QWidget):
    """Scrolling log-frequency spectrogram (20 Hz - 20 kHz)."""
    W, H = 480, 160

    def __init__(self):
        super().__init__()
        self.img = np.zeros((self.H, self.W), np.uint8)
        self.top, self.range = 100.0, 70.0
        self.fs = None
        self.buf = np.zeros(0)
        self.setMinimumHeight(60)

    def setup(self, fs):
        self.fs = fs
        self.nfft = 8192 if fs <= 50000 else 16384
        self.hop = fs // 25
        self.win = np.hanning(self.nfft)
        self.norm = 2.0 / self.win.sum() ** 2
        f = np.fft.rfftfreq(self.nfft, 1 / fs)
        self.freqs = f
        top = min(20000, fs / 2 * 0.98)
        edges = np.geomspace(20, top, self.H + 1)
        self.lo_i = np.searchsorted(f, edges[:-1])
        self.hi_i = np.searchsorted(f, edges[1:])
        self.centre = np.sqrt(edges[:-1] * edges[1:])
        self.buf = np.zeros(0)

    def feed(self, blocks, offset):
        if not blocks or self.fs is None:
            return
        self.buf = np.concatenate([self.buf] + blocks)[-self.fs * 2:]
        cols = []
        while len(self.buf) >= self.nfft:
            seg = self.buf[:self.nfft]
            self.buf = self.buf[self.hop:]
            pw = np.abs(np.fft.rfft(seg * self.win)) ** 2 * self.norm
            cum = np.concatenate([[0], np.cumsum(pw)])
            cnt = self.hi_i - self.lo_i
            band = np.where(cnt > 0, (cum[self.hi_i] - cum[self.lo_i]) / np.maximum(cnt, 1),
                            np.interp(self.centre, self.freqs, pw))
            db = 10 * np.log10(np.maximum(band, 1e-20)) + offset
            cols.append(np.clip((db - (self.top - self.range)) / self.range * 255, 0, 255)[::-1])
        if cols:
            k = min(len(cols), self.W)
            self.img = np.roll(self.img, -k, axis=1)
            self.img[:, -k:] = np.array(cols[-k:]).T.astype(np.uint8)
            self.update()

    def paintEvent(self, _):
        p = QtGui.QPainter(self)
        r = self.rect().adjusted(32, 4, -6, -4)
        rgb = np.ascontiguousarray(spec_lut()[self.img])
        self._q = QtGui.QImage(rgb.data, self.W, self.H, self.W * 4, QtGui.QImage.Format_RGB32)
        self._keep = rgb
        p.setRenderHint(QtGui.QPainter.SmoothPixmapTransform)
        p.drawImage(QtCore.QRectF(r), self._q)
        p.setPen(QtGui.QColor(T["dim"]))
        f = p.font(); f.setPointSize(8); p.setFont(f)
        top = min(20000, (self.fs or 48000) / 2 * 0.98)
        for fr, lab in ((50, "50"), (100, "100"), (500, "500"), (1000, "1k"), (5000, "5k"), (10000, "10k")):
            yy = r.bottom() - math.log(fr / 20) / math.log(top / 20) * r.height()
            p.drawText(QtCore.QRectF(0, yy - 7, 28, 14), QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter, lab)


# ------------------------------------------------------------- session ----

class Session:
    """Per-second history for the whole session (compact columns), plus markers and events."""
    COLS = ["time", "LAeq1s", "LCeq1s", "LZeq1s", "LAFmax1s", "LCpeak1s", "LAS", "LAeq1m", "LAeqLong",
            "LCeqLong", "doseOSHA", "doseNIOSH", "dosePEL"]
    MAX_ROWS = 7 * 24 * 3600

    def __init__(self):
        self.start = time.time()
        self.cols = {k: array.array("d") for k in self.COLS}
        self.laf = array.array("f")
        self.markers = []     # (time, text)
        self.events = []      # (time, text)
        self.event_kinds = [] # "event" / "alarm", same order as events
        self.items = []       # (start time, title): Planning Center / manual service items
        self.targets = []     # (time, target dict or None): which level target was active from when
        self.cal_info = ""

    def __len__(self):
        return len(self.cols["time"])

    def add(self, rec):
        if len(self) >= self.MAX_ROWS:
            return
        for k in self.COLS:
            self.cols[k].append(float(rec[k]))
        self.laf.extend(rec["LAF10"].tolist())

    def col(self, k):
        return np.frombuffer(self.cols[k], dtype=np.float64) if len(self) else np.zeros(0)

    def summary(self):
        if not len(self):
            return {}
        la, lc = self.col("LAeq1s"), self.col("LCeq1s")
        laf = np.frombuffer(self.laf, dtype=np.float32) if len(self.laf) else np.zeros(0)
        lw = self.col("LAeqLong")
        return dict(dur=self.col("time")[-1] - self.col("time")[0] + 1,
                    LAeq=energy_mean(la), LCeq=energy_mean(lc),
                    LAFmax=float(np.nanmax(self.col("LAFmax1s"))), LCpeak=float(np.nanmax(self.col("LCpeak1s"))),
                    L10=ln_of(laf, 10), L50=ln_of(laf, 50), L90=ln_of(laf, 90),
                    maxLAeq1m=float(np.nanmax(self.col("LAeq1m"))), maxLong=float(np.nanmax(lw)),
                    doseOSHA=self.col("doseOSHA")[-1], doseNIOSH=self.col("doseNIOSH")[-1],
                    dosePEL=self.col("dosePEL")[-1])

    def target_spans(self, t_end=None):
        """[(t0, t1, target)] for every stretch of the session that had a target set."""
        if t_end is None:
            t = self.col("time")
            t_end = t[-1] + 1 if len(t) else time.time()
        out = []
        for i, (t0, tg) in enumerate(self.targets):
            t1 = self.targets[i + 1][0] if i + 1 < len(self.targets) else t_end
            if tg and t1 > t0:
                out.append((t0, t1, tg))
        return out

    def target_stats(self):
        """Per target: seconds with a reading and % of them under / in / over (judged on LAeq 1 min)."""
        t, l1 = self.col("time"), self.col("LAeq1m")
        res = {}
        for t0, t1, tg in self.target_spans():
            sel = (t >= t0) & (t < t1) & np.isfinite(l1)
            v = l1[sel]
            key = target_label(tg)
            r = res.setdefault(key, dict(target=tg, secs=0, under=0, inr=0, over=0))
            r["secs"] += len(v)
            r["under"] += int(np.sum(v < tg["lo"]))
            r["over"] += int(np.sum(v > tg["hi"]))
            r["inr"] += int(np.sum((v >= tg["lo"]) & (v <= tg["hi"])))
        return list(res.values())


def paint_session_graph(p, r, sess, window, alarm, warn, small_font=8, highlight=None, t_end=None, geo=None):
    """Draw the session time history into rect r (used on screen and in the PDF): level, 1-min Leq, the target
    band, service items along the top, markers (labelled), alarms and other events.
    window = seconds shown (0 = whole session), t_end = right edge (None = now). geo (a dict) gets the plot
    area and time range, for zoom / scroll. Returns [(x, y, tooltip)] hit spots for hover tips."""
    hits = []
    r = QtCore.QRectF(r)
    p.save()
    p.setRenderHint(QtGui.QPainter.Antialiasing)
    p.fillRect(r, QtGui.QColor(T["track"]))
    f = p.font(); f.setPointSizeF(small_font); p.setFont(f)
    t = sess.col("time")
    if len(t) < 2:
        p.setPen(QtGui.QColor(T["dim"]))
        p.drawText(r, QtCore.Qt.AlignCenter, "Session history appears here once the meter is running")
        p.restore()
        return hits
    t1 = t[-1] if t_end is None else min(max(t_end, t[0] + min(window or 0, t[-1] - t[0])), t[-1])
    t0 = t[0] if not window else max(t[0], t1 - window)
    sel = (t >= t0) & (t <= t1)
    tt, la, l1 = t[sel], sess.col("LAeq1s")[sel], sess.col("LAeq1m")[sel]
    fin = la[np.isfinite(la)]
    spans = [(max(a, t0), min(b, t1 + 1), tg) for a, b, tg in sess.target_spans(t1 + 1) if b > t0 and a <= t1]
    tlo = min([tg["lo"] for _, _, tg in spans] or [warn])
    lo = max(GRAPH_FLOOR, 10 * math.floor((min(robust_low(fin) if len(fin) else 40, warn, tlo) - 5) / 10))
    hi = 10 * math.ceil((max(fin.max() if len(fin) else 100, alarm) + 3) / 10)
    span = max(t1 - t0, 1)
    fm = QtGui.QFontMetricsF(p.font(), p.device())
    lm = fm.horizontalAdvance("120 ") + 4
    g = r.adjusted(lm, 4, -4, -fm.height() - 4)
    x = lambda v: g.left() + (v - t0) / span * g.width()
    y = lambda v: g.bottom() - (min(max(v, lo), hi) - lo) / (hi - lo) * g.height()
    if geo is not None:
        geo.update(left=g.left(), width=g.width(), t0=t0, t1=t1, first=t[0], last=t[-1])
    for v in range(int(lo), int(hi) + 1, 10):
        p.setPen(QtGui.QPen(QtGui.QColor(T["grid"]), 1))
        p.drawLine(QtCore.QPointF(g.left(), y(v)), QtCore.QPointF(g.right(), y(v)))
        p.setPen(QtGui.QColor(T["dim"]))
        p.drawText(QtCore.QRectF(r.left(), y(v) - fm.height() / 2, lm - 4, fm.height()),
                   QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter, str(v))
    step = next(s for s in (10, 30, 60, 300, 600, 900, 1800, 3600, 7200, 14400, 86400) if span / s <= 8)
    tk = math.ceil(t0 / step) * step
    while tk <= t1:
        p.drawText(QtCore.QRectF(x(tk) - 40, g.bottom() + 2, 80, fm.height()), QtCore.Qt.AlignCenter,
                   datetime.datetime.fromtimestamp(tk).strftime("%H:%M" if step >= 60 else "%H:%M:%S"))
        tk += step
    # target band(s): a soft green stripe between the target's low and high, for as long as it was selected
    bands = [(QtCore.QRectF(QtCore.QPointF(x(a), y(tg["hi"])), QtCore.QPointF(x(b), y(tg["lo"]))), tg)
             for a, b, tg in spans]
    for band, _ in bands:
        c = QtGui.QColor(T["green"]); c.setAlpha(38)
        p.fillRect(band, c)
    # bin to pixels (energy mean) for the area, keep 1-min line as is
    npx = max(int(g.width()), 2)
    bins = np.clip(((tt - t0) / span * (npx - 1)).astype(int), 0, npx - 1)
    e = np.where(np.isfinite(la), 10 ** (la / 10), 0)
    s = np.bincount(bins, e, npx)
    c = np.bincount(bins, None, npx)
    have = c > 0
    lv = np.full(npx, np.nan)
    lv[have] = 10 * np.log10(np.maximum(s[have] / c[have], 1e-20))
    path = QtGui.QPainterPath()
    started = False
    for i in np.nonzero(have)[0]:
        px = g.left() + i
        if not started:
            path.moveTo(px, g.bottom()); started = True
        path.lineTo(px, y(lv[i]))
    if started:
        path.lineTo(g.left() + np.nonzero(have)[0][-1], g.bottom())
        col = QtGui.QColor(T["accent"]); col.setAlpha(140)
        p.fillPath(path, col)
    pts = [QtCore.QPointF(x(a), y(b)) for a, b in zip(tt[::max(1, len(tt) // npx)], l1[::max(1, len(tt) // npx)])
           if np.isfinite(b)]
    if len(pts) > 1:
        p.setPen(QtGui.QPen(QtGui.QColor(T["fg"]), 1.5))
        p.drawPolyline(QtGui.QPolygonF(pts))
    for band, tg in bands:          # target edges + name go on top of the level so they stay readable
        c = QtGui.QColor(T["green"]); c.setAlpha(200)
        p.setPen(QtGui.QPen(c, 1, QtCore.Qt.DashLine))
        p.drawLine(band.topLeft(), band.topRight()); p.drawLine(band.bottomLeft(), band.bottomRight())
        lab = f"🎯 {target_label(tg)}"
        if band.width() > fm.horizontalAdvance(lab) + 12:
            lr_ = QtCore.QRectF(band.right() - fm.horizontalAdvance(lab) - 10, band.top() - fm.height() - 1,
                                fm.horizontalAdvance(lab) + 8, fm.height())
            bg = QtGui.QColor(T["track"]); bg.setAlpha(200)
            p.fillRect(lr_, bg)
            p.setPen(QtGui.QColor(T["green"]))
            p.drawText(lr_, QtCore.Qt.AlignCenter, lab)
    p.setPen(QtGui.QPen(QtGui.QColor(T["red"]), 1, QtCore.Qt.DashLine))
    p.drawLine(QtCore.QPointF(g.left(), y(alarm)), QtCore.QPointF(g.right(), y(alarm)))
    hms_ = lambda v: datetime.datetime.fromtimestamp(v).strftime("%H:%M:%S")
    # service items (Planning Center / by hand): a lane along the top with each item's name
    top = g.top()
    if sess.items:
        lane = fm.height() + 3
        for i, (it0, title) in enumerate(sess.items):
            it1 = sess.items[i + 1][0] if i + 1 < len(sess.items) else t1 + 1
            if it1 <= t0 or it0 > t1:
                continue
            xa, xb = x(max(it0, t0)), x(min(it1, t1 + 1))
            box = QtCore.QRectF(xa, g.top(), max(xb - xa, 1), lane)
            c = QtGui.QColor(T["accent"]); c.setAlpha(70 if i % 2 else 40)
            p.fillRect(box, c)
            p.setPen(QtGui.QPen(QtGui.QColor(T["accent"]), 1))
            p.drawLine(QtCore.QPointF(xa, g.top()), QtCore.QPointF(xa, g.bottom()))
            p.setPen(QtGui.QColor(T["fg"]))
            if box.width() > 24:
                p.drawText(box.adjusted(3, 0, -2, 0), QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter,
                           fm.elidedText(title, QtCore.Qt.ElideRight, box.width() - 5))
            hits.append((xa, g.top() + lane / 2, f"{hms_(it0)}  ▶ {title}"))
        top += lane + 1
    p.setPen(QtGui.QColor(T["dim"]))
    legend = "▮ LAeq 1 s   — LAeq 1 min   ◆ markers   ⚠ alarms   · events" + ("   ▭ target" if spans else "")
    lr = QtCore.QRectF(g.left() + 6, top + 1, g.width() - 12, fm.height())
    p.drawText(lr, QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter, legend)
    # alarms: a bold red line with a red "⚠ text" chip; other events: a grey dashed line with a grey chip.
    # Chips sit near the bottom and stack upwards when they'd overlap. Target changes show as the band itself.
    kinds = sess.event_kinds + ["event"] * (len(sess.events) - len(sess.event_kinds))
    last_x, row = -1e9, 0
    for (et, txt), kind in zip(sess.events, kinds):
        if not t0 <= et <= t1 or txt.startswith("Item: "):      # items have their own lane
            continue
        ex = x(et)
        alarm_ev = kind == "alarm"
        col = QtGui.QColor(T["red"] if alarm_ev else T["fg"])
        if not alarm_ev:
            col.setAlpha(170)
        p.setPen(QtGui.QPen(col, 2 if alarm_ev else 1.2, QtCore.Qt.SolidLine if alarm_ev else QtCore.Qt.DashLine))
        p.drawLine(QtCore.QPointF(ex, top), QtCore.QPointF(ex, g.bottom()))
        hits.append((ex, g.bottom() - fm.height(), f"{hms_(et)}  {'⚠' if alarm_ev else '·'} {txt}"))
        if txt.startswith("Target"):
            continue
        lab = ("⚠ " if alarm_ev else "") + txt[:28]
        row = row + 1 if ex - last_x < 140 else 0
        last_x = ex
        cw = fm.horizontalAdvance(lab) + 8
        chip = QtCore.QRectF(ex, g.bottom() - (row % 3 + 1) * (fm.height() + 3), cw, fm.height() + 1)
        if chip.right() > g.right():
            chip.moveRight(ex)
        bg = QtGui.QColor(T["red"] if alarm_ev else T["panel"]); bg.setAlpha(235)
        p.fillRect(chip, bg)
        p.setBrush(QtCore.Qt.NoBrush)              # the PDF leaves a fill brush set: keep the chip's own color
        p.setPen(QtGui.QPen(col, 1)); p.drawRect(chip)
        p.setPen(QtGui.QColor("#ffffff" if alarm_ev else T["fg"]))
        p.drawText(chip, QtCore.Qt.AlignCenter, lab)
    # markers: a yellow line with a labelled flag
    last_x, row = -1e9, 0
    for mt, txt in sess.markers:
        if t0 <= mt <= t1:
            mx = x(mt)
            row = row + 1 if mx - last_x < 120 else 0     # stagger labels that would overlap
            last_x = mx
            p.setPen(QtGui.QPen(QtGui.QColor(T["yellow"]), 2.5))
            p.drawLine(QtCore.QPointF(mx, top), QtCore.QPointF(mx, g.bottom()))
            lab = "◆ " + txt[:24]
            fy = top + fm.height() + 3 + (row % 4) * (fm.height() + 2)     # first row sits under the legend
            flag = QtCore.QRectF(mx, fy, fm.horizontalAdvance(lab) + 8, fm.height() + 1)
            if flag.right() > g.right():                   # near the right edge: flag points left
                flag.moveRight(mx)
            bg = QtGui.QColor(T["yellow"]); bg.setAlpha(225)
            p.fillRect(flag, bg)
            p.setPen(QtGui.QColor("#1b1e23"))
            p.drawText(flag, QtCore.Qt.AlignCenter, lab)
            hits.append((mx, flag.center().y(), f"{hms_(mt)}  ◆ {txt}"))
    if highlight is not None and t0 <= highlight <= t1:
        hx = x(highlight)
        c = QtGui.QColor(T["fg"]); c.setAlpha(90)
        p.fillRect(QtCore.QRectF(hx - 3, g.top(), 6, g.height()), c)
    p.restore()
    return hits


class SessionGraph(QtWidgets.QWidget):
    """The session panel's graph. Hover a marker, alarm, event or item for its time and text; picking a row in
    the list highlights it here. Zoom: scroll wheel / pinch / ＋－. Scroll: drag, sideways swipe, shift+wheel or
    the scroll bar. Double-click (or Live) goes back to following the live end."""
    MIN_SPAN = 30
    viewChanged = QtCore.Signal()

    def __init__(self, main):
        super().__init__()
        self.main = main
        self.setMinimumHeight(150)
        self.setMouseTracking(True)
        self.hits = []
        self.highlight = None
        self.span = None          # zoomed width in seconds (None = the View menu's choice)
        self.end = None           # right edge time (None = follow live)
        self.geo = {}
        self._drag = None

    # --- view
    def total(self):
        t = self.main.session.col("time")
        return (t[0], t[-1]) if len(t) >= 2 else (None, None)

    def eff_span(self):
        first, last = self.total()
        whole = (last - first) if first is not None else 0
        sp = self.span if self.span is not None else (self.main.cfg["session_view"] or whole)
        return max(self.MIN_SPAN, min(sp, whole)) if whole else sp

    def zoomed(self):
        return self.span is not None or self.end is not None

    def reset_view(self):
        self.span = self.end = None
        self.update(); self.viewChanged.emit()

    def set_view(self, span, end):
        first, last = self.total()
        if first is None:
            return
        whole = last - first
        span = max(self.MIN_SPAN, min(span, whole))
        end = min(max(end, first + span), last)
        self.span = None if span >= whole and not self.main.cfg["session_view"] else span
        self.end = None if end >= last - 0.5 else end       # scrolled to the right edge: follow live again
        self.update(); self.viewChanged.emit()

    def cur_end(self):
        first, last = self.total()
        return last if self.end is None else self.end

    def time_at(self, px):
        g = self.geo
        if not g or g["width"] <= 0:
            return None
        return g["t0"] + (px - g["left"]) / g["width"] * (g["t1"] - g["t0"])

    def zoom(self, factor, px=None):
        """factor < 1 zooms in. Keeps the time under px (default: the middle) where it is."""
        first, _ = self.total()
        if first is None:
            return
        sp, end = self.eff_span(), self.cur_end()
        anchor = self.time_at(px) if px is not None else end - sp / 2
        if anchor is None:
            anchor = end - sp / 2
        new = sp * factor
        frac = (end - anchor) / sp if sp else 0.5
        self.set_view(new, anchor + frac * new)

    def pan(self, secs):
        if self.total()[0] is not None:
            self.set_view(self.eff_span(), self.cur_end() + secs)

    # --- painting / input
    def paintEvent(self, _):
        p = QtGui.QPainter(self)
        c = self.main.cfg
        self.geo = {}
        self.hits = paint_session_graph(p, self.rect().adjusted(2, 2, -2, -2), self.main.session,
                                        self.eff_span() if self.zoomed() else c["session_view"],
                                        c["alarm"], c["alarm"] - c["warn_gap"], highlight=self.highlight,
                                        t_end=self.end, geo=self.geo)

    def tip_at(self, pos):
        near = [(abs(hx - pos.x()) + 0.3 * abs(hy - pos.y()), tip) for hx, hy, tip in self.hits
                if abs(hx - pos.x()) <= 6]
        return min(near)[1] if near else None

    def wheelEvent(self, e):
        d = e.angleDelta()
        if e.modifiers() & QtCore.Qt.ShiftModifier and d.x() == 0:
            d = QtCore.QPoint(d.y(), 0)                  # shift + wheel scrolls sideways
        if abs(d.x()) > abs(d.y()):                      # sideways swipe / tilt: scroll in time
            g = self.geo
            if g and g["width"] > 0:
                self.pan(-d.x() / 120 * 0.1 * (g["t1"] - g["t0"]))
        elif d.y():
            self.zoom(0.85 ** (d.y() / 120), e.position().x())
        e.accept()                                       # don't scroll the panel at the same time

    def event(self, e):
        if e.type() == QtCore.QEvent.NativeGesture and e.gestureType() == QtCore.Qt.ZoomNativeGesture:
            self.zoom(1 / max(0.2, 1 + e.value()), e.position().x())       # macOS trackpad pinch
            return True
        return super().event(e)

    def mousePressEvent(self, e):
        if e.button() == QtCore.Qt.LeftButton and self.geo:
            self._drag = (e.position().x(), self.cur_end(), self.eff_span())
            self.setCursor(QtCore.Qt.ClosedHandCursor)

    def mouseReleaseEvent(self, e):
        self._drag = None
        self.unsetCursor()

    def mouseDoubleClickEvent(self, e):
        self.reset_view()

    def mouseMoveEvent(self, e):
        if self._drag is not None and self.geo.get("width"):
            x0, end0, sp = self._drag
            secs = (e.position().x() - x0) / self.geo["width"] * sp
            if abs(e.position().x() - x0) > 2:
                self.set_view(sp, end0 - secs)
            return
        tip = self.tip_at(e.position())
        if tip:
            QtWidgets.QToolTip.showText(e.globalPosition().toPoint(), tip, self)
        else:
            QtWidgets.QToolTip.hideText()


# -------------------------------------------------------------- panels ----

class MeterPanel(QtWidgets.QWidget):
    """Central widget: big number + thumb, history strip / bar, and the statistics tiles."""
    def __init__(self, main):
        super().__init__()
        self.main = main
        v = QtWidgets.QVBoxLayout(self)
        v.setContentsMargins(8, 6, 8, 6)
        self.banner = QtWidgets.QPushButton("")
        self.banner.setVisible(False)
        self.banner.setToolTip("Click to dismiss")
        self.banner.clicked.connect(lambda: self.banner.setVisible(False))
        v.addWidget(self.banner)
        self.main_tile = Tile("LAS", size=96)
        self.main_tile.big_title = True
        self.main_tile.refresh_theme()
        self.thumb = Thumb(130)
        ml = self.main_tile.layout()
        ml.removeWidget(self.main_tile.v)
        hr = QtWidgets.QHBoxLayout()
        hr.addWidget(self.thumb); hr.addWidget(self.main_tile.v, 1)
        ml.insertLayout(1, hr)
        self.thumb_row = hr
        self.target_note = QtWidgets.QLabel("")
        self.target_note.setAlignment(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
        self.target_note.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred)
        self.target_note.setToolTip("Level target for this part of the service, judged on LAeq 1 min "
                                    "(Settings → Targets). Click to switch, or press T.")
        self.target_note.setCursor(QtCore.Qt.PointingHandCursor)
        self.target_note.mousePressEvent = lambda e: main.cycle_target()
        self.target_note.hide()
        ml.itemAt(0).layout().insertWidget(1, self.target_note, 2)
        self.history = HistoryStrip(main.cfg["history_secs"])
        self.bar = LevelBar()
        ml.addWidget(self.history, 1)
        ml.addWidget(self.bar)
        v.addWidget(self.main_tile, 3)
        # secret retro VU skin (arrow-key combo), same slot as the main tile
        self.vu_box = QtWidgets.QWidget()
        vb = QtWidgets.QHBoxLayout(self.vu_box); vb.setContentsMargins(0, 0, 0, 0); vb.setSpacing(8)
        self.vu = RetroVu()
        self.vu_row = vb
        vb.addWidget(self.vu, 1)
        self.vu_box.hide()
        v.addWidget(self.vu_box, 3)
        self.eggs = EggOverlay(self, lambda: self.vu_box if self.vu_box.isVisible() else self.main_tile)
        grid = QtWidgets.QGridLayout()
        grid.setSpacing(6)
        self.t_1m = Tile("LAeq 1 min", tip="A-weighted equivalent level over the last minute")
        self.t_long = Tile("LAeq 15 min", tip="A-weighted equivalent level over the long window (Settings)")
        self.t_tot = Tile("LAeq since reset")
        self.t_clong = Tile("LCeq 15 min", tip="C-weighted equivalent level over the long window (bass energy)")
        self.t_max = Tile("LAFmax", tip="Highest A-weighted Fast level since reset")
        self.t_pk = Tile("LCpeak", tip="Highest C-weighted true peak since reset (4x oversampled)")
        self.t_l10 = Tile("LA10", tip="Level exceeded 10 % of the time over the long window (LAF)")
        self.t_l90 = Tile("LA90", tip="Level exceeded 90 % of the time over the long window: the background")
        self.grid = grid
        self.cols = 0
        v.addLayout(grid)
        self.banner_until = 0
        self.apply_style()
        self.setMinimumSize(200, 140)
        self.setFocusPolicy(QtCore.Qt.ClickFocus)    # clicking the meter takes focus off the toolbar combos
        self.reflow()

    def reflow(self):
        """Scale the big number, thumb and tiles to the window, and re-grid the tiles when narrow / short."""
        w, h = max(self.width(), 200), max(self.height(), 140)
        cols = 4 if w >= 720 else 2
        small = [self.t_1m, self.t_long, self.t_tot, self.t_clong, self.t_max, self.t_pk, self.t_l10, self.t_l90]
        show = small if h >= 520 or cols == 4 else [self.t_1m, self.t_long, self.t_max, self.t_pk]
        if h < 330:
            show = [self.t_1m, self.t_long] if cols == 2 else small[:4]
        if h < 210:                       # tiny window: just the big number
            show = []
        key = (cols, len(show))
        if key != self.cols:
            self.cols = key
            for t in small:
                self.grid.removeWidget(t)
                t.setVisible(t in show)
            for i, t in enumerate(show):
                self.grid.addWidget(t, i // cols, i % cols)
        rows = math.ceil(len(show) / cols)
        tiles_h = rows * (44 if COMPACT else 70 if h >= 520 else 52)
        self.grid.setSpacing(3 if COMPACT else 6)
        self.layout().setContentsMargins(*((4, 2, 4, 2) if COMPACT else (8, 6, 8, 6)))
        top_h = max(h - tiles_h - 20, 100)
        self.main_tile.set_size(max(20, min(96, top_h * 0.13, w * 0.075)))
        self.thumb.set_size(max(36, min(130, top_h * 0.22, w * 0.12)))
        hist = self.main.cfg["meter_style"] == "history"
        self.history.setVisible(hist and top_h > 200)
        self.bar.setVisible(not hist or top_h <= 200)
        for t in small:
            t.set_size(max(11, min(22, w / cols / 14, h / 30)))
            t.s.setVisible(h >= 420 and not COMPACT)

    def resizeEvent(self, ev):
        super().resizeEvent(ev)
        self.reflow()

    def set_vu(self, on):
        """Swap the big number for the retro VU skin (the thumb comes along)."""
        if on == self.vu_box.isVisible():
            return
        if on:
            self.thumb_row.removeWidget(self.thumb)
            self.vu_row.insertWidget(0, self.thumb, 0, QtCore.Qt.AlignVCenter)
        else:
            self.vu_row.removeWidget(self.thumb)
            self.thumb_row.insertWidget(0, self.thumb)
        self.main_tile.setVisible(not on)
        self.vu_box.setVisible(on)

    def tiles(self):
        return [self.main_tile, self.t_1m, self.t_long, self.t_tot, self.t_clong,
                self.t_max, self.t_pk, self.t_l10, self.t_l90]

    def apply_style(self):
        hist = self.main.cfg["meter_style"] == "history"
        self.history.setVisible(hist)
        self.bar.setVisible(not hist)
        if getattr(self, "grid", None) is not None:
            self.cols = 0
            self.reflow()
        self.banner.setStyleSheet(f"QPushButton {{ background:{T['banner']}; color:{T['red']}; border:1px solid "
                                  f"{T['red']}; font-weight:700; font-size:12pt; padding:8px; }}")

    def set_target_note(self, text, color):
        self.target_note.setVisible(bool(text))
        self.target_note.setText(text)
        self.target_note.setStyleSheet(f"color:{color}; font-size:{9 if COMPACT else 11}pt; font-weight:600; "
                                       "background:transparent;")

    def flash(self, text):
        self.banner.setText("⚠  " + text)
        self.banner.setVisible(True)
        self.banner_until = time.time() + 20

    def tick(self):
        if self.banner.isVisible() and time.time() > self.banner_until:
            self.banner.setVisible(False)


class RtaPanel(QtWidgets.QWidget):
    def __init__(self, main):
        super().__init__()
        self.main = main
        c = main.cfg
        v = QtWidgets.QVBoxLayout(self)
        v.setContentsMargins(6, 6, 6, 6)
        row = QtWidgets.QHBoxLayout()
        self.w = QtWidgets.QComboBox(); self.w.addItems(["Z", "A", "C"]); self.w.setCurrentText(c["rta_weight"])
        self.w.setToolTip("Z = flat (no weighting), A = like the ear at moderate levels, C = nearly flat, keeps the lows")
        self.sp = QtWidgets.QComboBox(); self.sp.addItems(["Fast", "Slow", "Leq"])
        self.sp.setCurrentText({"F": "Fast", "S": "Slow", "Leq": "Leq"}[c["rta_speed"]])
        self.res = QtWidgets.QComboBox(); self.res.addItems(list(RTA_RES))
        self.res.setCurrentText({b: k for k, b in RTA_RES.items()}.get(c.get("rta_res"), "1/3"))
        self.vw = QtWidgets.QComboBox(); self.vw.addItems(["Bars", "Line"])
        self.vw.setCurrentText(c.get("rta_view") if c.get("rta_view") in ("Bars", "Line") else "Bars")
        self.sc = QtWidgets.QComboBox(); self.sc.addItems(RTA_SCALES)
        self.sc.setCurrentText(c.get("rta_scale") if c.get("rta_scale") in RTA_SCALES else "Auto")
        self.frz = QtWidgets.QPushButton("Freeze"); self.frz.setCheckable(True)
        self.frz.setToolTip("Freeze the current trace as a yellow reference line. Click again to clear it.")
        self.frz.toggled.connect(self._freeze)
        rst = QtWidgets.QPushButton("Reset"); rst.setToolTip("Reset peak hold and the Leq average")
        rst.clicked.connect(self.reset)
        self.opt = QtWidgets.QToolButton(); self.opt.setText("Options ▾")
        self.opt.setPopupMode(QtWidgets.QToolButton.InstantPopup)
        self.opt.setStyleSheet("QToolButton::menu-indicator { image: none; width: 0px; }")
        self.opt.setToolTip("Peak hold, target curve and feedback flag")
        self.opt.setMenu(self._options_menu(c))
        for w in (self.w, self.sp, self.res, self.vw, self.sc):
            w.setMinimumWidth(64)
        groups = [h_group(QtWidgets.QLabel(lab), wdg, InfoTip(GLOSSARY[key]))
                  for lab, wdg, key in (("Weighting", self.w, "Weighting"), ("Speed", self.sp, "RTA speed"),
                                        ("Resolution", self.res, "RTA res"), ("View", self.vw, "RTA view"),
                                        ("Scale", self.sc, "RTA scale"))]
        groups.append(h_group(self.frz, InfoTip(GLOSSARY["RTA freeze"])))
        groups.append(h_group(self.opt, InfoTip(GLOSSARY["RTA options"])))
        row.addWidget(flow_row(*groups, rst, spacing=10), 1)
        row.addWidget(InfoTip(GLOSSARY["RTA"]), 0, QtCore.Qt.AlignTop)
        v.addLayout(row)
        self.rta = RtaWidget()
        self.rta.view, self.rta.scale = self.vw.currentText(), self.sc.currentText()
        self.rta.peak_mode, self.rta.target = c.get("rta_peak", "Falling"), c.get("rta_target", "Off")
        self.rta.flag_fb, self.rta.frac = bool(c.get("rta_feedback", True)), RTA_RES[self.res.currentText()]
        ref = c.get("rta_ref")
        if isinstance(ref, dict) and ref.get("res") == self.rta.frac and ref.get("levels"):
            self.rta.ref = np.array(ref["levels"], float)
            self.frz.blockSignals(True); self.frz.setChecked(True); self.frz.blockSignals(False)
        v.addWidget(self.rta, 1)
        # the spectrogram is fed from here but lives in its own dock (SpectroPanel)
        self.spectro = SpectrogramWidget()
        self.spectro.top, self.spectro.range = c["spec_top"], c["spec_range"]
        self._spec_scale = SteadyScale(min_top=50)
        self.w.currentTextChanged.connect(self._save)
        self.sp.currentTextChanged.connect(self._save)
        self.res.currentTextChanged.connect(self._res)
        self.vw.currentTextChanged.connect(self._view)
        self.sc.currentTextChanged.connect(self._view)
        self.fs = None

    def _options_menu(self, c):
        m = QtWidgets.QMenu(self)
        m.addSection("Peak hold")
        self._peak_grp = QtGui.QActionGroup(m)
        for name in ("Falling", "Hold", "Off"):
            a = m.addAction(name); a.setCheckable(True); a.setChecked(c.get("rta_peak", "Falling") == name)
            self._peak_grp.addAction(a)
            a.triggered.connect(lambda _=False, n=name: self._set("rta_peak", n, "peak_mode"))
        m.addSection("Target curve")
        self._tgt_grp = QtGui.QActionGroup(m)
        for name in ["Off"] + list(EQ_TARGETS):
            a = m.addAction(name); a.setCheckable(True); a.setChecked(c.get("rta_target", "Off") == name)
            self._tgt_grp.addAction(a)
            a.triggered.connect(lambda _=False, n=name: self._set("rta_target", n, "target"))
        m.addSeparator()
        a = m.addAction("Flag feedback"); a.setCheckable(True); a.setChecked(bool(c.get("rta_feedback", True)))
        a.toggled.connect(lambda on: self._set("rta_feedback", bool(on), "flag_fb"))
        return m

    def _set(self, key, val, attr):
        self.main.cfg[key] = val
        setattr(self.rta, attr, val)
        if attr == "target":
            self.rta._anchor = None
        if attr == "peak_mode":
            self.rta.reset_peaks()
        self.rta.update()

    def _save(self):
        self.main.cfg["rta_weight"] = self.w.currentText()
        self.main.cfg["rta_speed"] = {"Fast": "F", "Slow": "S", "Leq": "Leq"}[self.sp.currentText()]
        self.rta.reset_peaks()

    def _view(self):
        self.main.cfg["rta_view"] = self.vw.currentText()
        self.main.cfg["rta_scale"] = self.sc.currentText()
        self.rta.set_view(self.vw.currentText())
        self.rta.set_scale(self.sc.currentText())

    def _res(self):
        self.main.cfg["rta_res"] = self.rta.frac = RTA_RES[self.res.currentText()]
        self.frz.setChecked(False)          # a reference from another resolution doesn't line up
        self.rta.reset_peaks()
        self.rta.update()

    def _freeze(self, on):
        if on and len(self.rta.levels):
            self.rta.ref = np.array(self.rta.levels, float)
            self.main.cfg["rta_ref"] = dict(res=self.rta.frac, levels=[round(float(x), 2) for x in self.rta.ref])
        else:
            self.rta.ref = None
            self.main.cfg["rta_ref"] = None
            if on:                           # nothing to freeze yet (meter off)
                self.frz.blockSignals(True); self.frz.setChecked(False); self.frz.blockSignals(False)
        self.rta._anchor = None
        self.rta.update()

    def reset(self):
        self.rta.reset_peaks()
        e = self.main.engine
        if e and e.rta:
            e.rta.reset_leq()

    def active(self):
        return self.isVisible() and self.visibleRegion().isEmpty() is False

    @staticmethod
    def _shown(w):
        return w.isVisible() and not w.visibleRegion().isEmpty()

    def tick(self, e):
        """Called every GUI tick with the running engine (or None). Feeds the RTA and the spectrogram."""
        rta_on, spec_on = self.active(), self._shown(self.spectro)
        web = self.main.web
        web_on = web is not None and web.rta_wanted()      # a browser has the web view's RTA open
        if e is None or not (rta_on or spec_on or web_on):
            if e is not None:
                e.rta, e.tap = None, None
            return
        c = self.main.cfg
        if e.rta is None or e.rta.frac != c["rta_res"]:
            e.rta = OctaveBank(e.fs, c["rta_res"])
            self.rta.reset_peaks()
        want_tap = spec_on
        if want_tap and e.tap is None:
            e.tap = []
            self.spectro.setup(e.fs)
        elif not want_tap:
            e.tap = None
        if self.spectro.fs != e.fs and want_tap:
            self.spectro.setup(e.fs)
        c = self.main.cfg
        ms = e.rta.levels(c["rta_speed"])
        lv = 10 * np.log10(np.maximum(ms, 1e-20)) + e.offset + weighting_db(c["rta_weight"], e.rta.fc)
        if rta_on or web_on:
            self.rta.set_data(e.rta.labels, lv, e.rta.fc)
        if web_on:
            web.rta = self.rta.web_data(f"{self.res.currentText()} oct · {c['rta_weight']} · {self.sp.currentText()}")
        if e.tap:
            blocks, e.tap[:] = list(e.tap), []
            top = float(np.nanmax(lv)) if len(lv) else 100
            top += 10 * math.log10(c["rta_res"] / 3)                 # narrower bands read lower
            self.spectro.top = self._spec_scale.update(top - 3)[1]   # steady: no colour jumps every frame
            self.spectro.feed(blocks, e.offset)


class SpectroPanel(QtWidgets.QWidget):
    """Dock wrapper for the spectrogram (fed by RtaPanel.tick)."""

    def __init__(self, spectro):
        super().__init__()
        v = QtWidgets.QVBoxLayout(self)
        v.setContentsMargins(6, 6, 6, 6)
        row = QtWidgets.QHBoxLayout()
        self.lbl = QtWidgets.QLabel("20 Hz at the bottom to 20 kHz at the top · brighter = louder")
        self.lbl.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred)
        row.addWidget(self.lbl, 1); row.addWidget(InfoTip(GLOSSARY["Spectrogram"]))
        v.addLayout(row)
        self.spectro = spectro
        v.addWidget(spectro, 1)
        self.refresh_theme()

    def refresh_theme(self):
        self.lbl.setStyleSheet(f"color:{T['dim']}; font-size:8pt;")


class DosePanel(QtWidgets.QWidget):
    def __init__(self, main):
        super().__init__()
        self.main = main
        v = QtWidgets.QVBoxLayout(self)
        v.setContentsMargins(6, 6, 6, 6)
        top = QtWidgets.QHBoxLayout()
        self.elapsed = QtWidgets.QLabel("Not running")
        rst = QtWidgets.QPushButton("Reset dose")
        rst.setToolTip("Start a new exposure period (e.g. a new shift or show)")
        rst.clicked.connect(self.reset)
        top.addWidget(self.elapsed); top.addWidget(InfoTip(GLOSSARY["Dose"])); top.addStretch(); top.addWidget(rst)
        v.addLayout(top)
        self.rows = []
        for d in make_dosimeters():
            box = QtWidgets.QFrame(); box.setObjectName("tile")
            g = QtWidgets.QGridLayout(box)
            g.setContentsMargins(10, 6, 10, 6)
            name = QtWidgets.QLabel(f"<b>{d.name}</b>")
            desc = QtWidgets.QLabel(d.desc)
            desc.setWordWrap(True)
            bar = QtWidgets.QProgressBar(); bar.setRange(0, 1000); bar.setFormat("%v")
            bar.setTextVisible(True)
            info = QtWidgets.QLabel("")
            info.setWordWrap(True)
            status = QtWidgets.QLabel("")
            nrow = QtWidgets.QHBoxLayout(); nrow.setSpacing(5)
            nrow.addWidget(name); nrow.addWidget(InfoTip(GLOSSARY.get(d.name, ""))); nrow.addStretch()
            irow = QtWidgets.QHBoxLayout(); irow.setSpacing(5)
            irow.addWidget(info, 1); irow.addWidget(InfoTip(GLOSSARY["Dose line"]), 0, QtCore.Qt.AlignTop)
            g.addLayout(nrow, 0, 0); g.addWidget(status, 0, 1, QtCore.Qt.AlignRight)
            g.addWidget(desc, 1, 0, 1, 2)
            g.addWidget(bar, 2, 0, 1, 2)
            g.addLayout(irow, 3, 0, 1, 2)
            v.addWidget(box)
            self.rows.append((desc, bar, info, status))
        note = QtWidgets.QLabel("For guidance only. Use a certified Type 2 dosimeter for compliance records.")
        note.setWordWrap(True)
        self.note = note
        v.addWidget(note)
        v.addStretch()
        self.refresh_theme()

    def refresh_theme(self):
        for desc, bar, info, status in self.rows:
            desc.setStyleSheet(f"color:{T['dim']}; font-size:8pt; background:transparent;")
            info.setStyleSheet(f"color:{T['fg']}; {MONO} font-size:9pt; background:transparent;")
        self.note.setStyleSheet(f"color:{T['dim']}; font-size:8pt;")

    def reset(self):
        if self.main.engine:
            self.main.engine.reset_dose()
        self.main.dose_flags = set()
        self.main.add_event("Dose reset")

    def tick(self, e):
        if e is None:
            return
        self.elapsed.setText(f"Exposure time  {hms(e.dose[0].elapsed)}")
        for d, (desc, bar, info, status) in zip(e.dose, self.rows):
            pct = d.dose * 100
            bar.setValue(int(min(pct, 100) * 10))
            bar.setFormat(f"{pct:.1f} %")
            col = T["red"] if pct >= 100 else T["yellow"] if pct >= 50 else T["green"]
            bar.setStyleSheet(f"QProgressBar::chunk {{ background:{col}; border-radius:3px; }}")
            proj = d.projected()
            ttf = d.time_to_full()
            info.setText(f"TWA {fmt(d.twa())} dBA   ·   8 h projection {fmt(proj, 0)} %   ·   "
                         f"100 % in {'—' if not np.isfinite(ttf) else 'reached' if ttf == 0 else hms(ttf)}")
            if d.peak_over:
                st, sc = "PEAK ≥ 140 dB", T["red"]
            elif pct >= 100:
                st, sc = "OVER LIMIT", T["red"]
            elif pct >= 50:
                st, sc = "ACTION LEVEL", T["yellow"]
            elif np.isfinite(proj) and proj >= 100:
                st, sc = "ON PACE TO EXCEED", T["yellow"]
            else:
                st, sc = "OK", T["green"]
            status.setText(st)
            status.setStyleSheet(f"color:{sc}; font-weight:700; background:transparent;")


class SessionPanel(QtWidgets.QWidget):
    def __init__(self, main):
        super().__init__()
        self.main = main
        c = main.cfg
        v = QtWidgets.QVBoxLayout(self)
        v.setContentsMargins(6, 6, 6, 6)
        self.info = QtWidgets.QLabel("")
        self.view = QtWidgets.QComboBox()
        self.views = {"Last 10 min": 600, "Last hour": 3600, "Last 4 hours": 14400, "Whole session": 0}
        self.view.addItems(list(self.views))
        self.view.setCurrentText(next((k for k, s in self.views.items() if s == c["session_view"]), "Last 10 min"))
        self.view.currentTextChanged.connect(self._view)
        mk = QtWidgets.QPushButton("◆ Marker"); mk.setToolTip("Drop a marker (shortcut M)")
        mk.clicked.connect(lambda: main.add_marker())
        self.graph = SessionGraph(main)
        self.graph.viewChanged.connect(self.sync_scroll)
        new = QtWidgets.QPushButton("New session"); new.clicked.connect(lambda: main.new_session())
        ecsv = QtWidgets.QPushButton("Export CSV…"); ecsv.clicked.connect(lambda: main.export_csv())
        epdf = QtWidgets.QPushButton("PDF report…"); epdf.clicked.connect(lambda: main.export_pdf())
        sch = QtWidgets.QPushButton("Schedule…"); sch.setToolTip("Start and stop logging by time (e.g. every Sunday)")
        sch.clicked.connect(lambda: main.edit_schedule())
        zin = QtWidgets.QPushButton("＋"); zin.setToolTip("Zoom in (or scroll the wheel / pinch on the graph)")
        zout = QtWidgets.QPushButton("－"); zout.setToolTip("Zoom out")
        self.live = QtWidgets.QPushButton("Live"); self.live.setToolTip("Back to following the live end "
                                                                         "(or double-click the graph)")
        for b_ in (zin, zout):
            b_.setFixedWidth(34)
        zin.clicked.connect(lambda: self.graph.zoom(0.5))
        zout.clicked.connect(lambda: self.graph.zoom(2.0))
        self.live.clicked.connect(lambda: self.graph.reset_view())
        v.addWidget(flow_row(self.info, self.view, zin, zout, self.live, main.log_btn, mk, new,
                             ecsv, epdf, sch))
        meta = QtWidgets.QHBoxLayout()
        self.venue = QtWidgets.QLineEdit(c["venue"]); self.venue.setPlaceholderText("Date / Service")
        self.venue.setToolTip("Name for this session: goes on the PDF report")
        self.oper = QtWidgets.QLineEdit(c["operator"]); self.oper.setPlaceholderText("Operator")
        self.venue.textChanged.connect(lambda s: c.__setitem__("venue", s))
        self.oper.textChanged.connect(lambda s: c.__setitem__("operator", s))
        meta.addWidget(self.venue, 2); meta.addWidget(self.oper, 1)
        v.addLayout(meta)
        split = QtWidgets.QSplitter(QtCore.Qt.Horizontal)   # drag the line between graph and markers/alarms
        split.setChildrenCollapsible(False)
        side_min = 150
        split.setHandleWidth(9)
        gw = QtWidgets.QWidget()
        gl = QtWidgets.QVBoxLayout(gw); gl.setContentsMargins(0, 0, 0, 0); gl.setSpacing(0)
        gl.addWidget(self.graph, 1)
        self.scroll = QtWidgets.QScrollBar(QtCore.Qt.Horizontal)
        self.scroll.setToolTip("Scroll through the session (drag the graph works too)")
        self.scroll.valueChanged.connect(self._scrolled)
        gl.addWidget(self.scroll)
        split.addWidget(gw)
        gw.setMinimumWidth(120)
        side_w = QtWidgets.QWidget(); side_w.setMinimumWidth(side_min)
        side = QtWidgets.QVBoxLayout(side_w); side.setContentsMargins(0, 0, 0, 0)
        side.addWidget(QtWidgets.QLabel("Markers & events"))
        self.events = QtWidgets.QListWidget()
        self.events.setToolTip("Pick a row to highlight it on the graph. Hover the graph for details.")
        self.events.currentItemChanged.connect(self._pick_event)
        side.addWidget(self.events, 1)
        side.addWidget(QtWidgets.QLabel("Alarms"))
        self.rules = QtWidgets.QTableWidget(0, 3)
        self.rules.setHorizontalHeaderLabels(["On", "Metric", "≥ dB / %"])
        self.rules.verticalHeader().setVisible(False)
        hh = self.rules.horizontalHeader()
        hh.setSectionResizeMode(0, QtWidgets.QHeaderView.ResizeToContents)
        hh.setSectionResizeMode(1, QtWidgets.QHeaderView.Stretch)
        hh.setSectionResizeMode(2, QtWidgets.QHeaderView.ResizeToContents)
        hh.setMinimumSectionSize(30)
        side.addWidget(self.rules, 1)
        rb = QtWidgets.QHBoxLayout()
        add = QtWidgets.QPushButton("+"); add.clicked.connect(self.add_rule)
        rem = QtWidgets.QPushButton("−"); rem.clicked.connect(self.remove_rule)
        self.beep = QtWidgets.QCheckBox("Beep"); self.beep.setChecked(c["alarm_beep"])
        self.beep.toggled.connect(lambda on: c.__setitem__("alarm_beep", on))
        rb.addWidget(add); rb.addWidget(rem); rb.addStretch(); rb.addWidget(self.beep)
        side.addLayout(rb)
        split.addWidget(side_w)
        split.setStretchFactor(0, 3); split.setStretchFactor(1, 2)
        sizes = main.cfg.get("session_split")
        if sizes and len(sizes) == 2 and min(sizes) >= 60:
            split.setSizes(sizes)
        split.splitterMoved.connect(lambda *_: main.cfg.__setitem__("session_split", split.sizes())
                                    if min(split.sizes()) >= 60 else None)
        v.addWidget(split, 1)
        self.split = split
        self.load_rules()

    def resizeEvent(self, ev):
        super().resizeEvent(ev)
        # narrow panel: put the markers / alarms under the graph instead of beside it
        o = QtCore.Qt.Vertical if self.width() < 620 else QtCore.Qt.Horizontal
        if self.split.orientation() != o:
            self.split.setOrientation(o)

    def _view(self, t):
        self.main.cfg["session_view"] = self.views[t]
        self.graph.reset_view()

    def sync_scroll(self):
        """Scroll bar in whole seconds: range = session length − visible span, value = left edge."""
        g = self.graph
        first, last = g.total()
        sb = self.scroll
        sb.blockSignals(True)
        if first is None:
            sb.setRange(0, 0)
        else:
            sp = g.eff_span() if (g.zoomed() or self.main.cfg["session_view"]) else last - first
            sb.setRange(0, int(max(0, last - first - sp)))
            sb.setPageStep(int(max(1, sp)))
            sb.setSingleStep(int(max(1, sp / 10)))
            sb.setValue(int(g.cur_end() - sp - first))
        sb.blockSignals(False)
        sb.setVisible(sb.maximum() > 0)
        self.live.setEnabled(g.zoomed())
        self.live.setText("⏵ Back to live" if g.zoomed() else "Live")

    def _scrolled(self, v):
        g = self.graph
        first, _ = g.total()
        if first is not None:
            sp = g.eff_span()
            g.set_view(sp, first + v + sp)

    def _pick_event(self, it, _prev=None):
        self.graph.highlight = it.data(QtCore.Qt.UserRole) if it is not None else None
        self.graph.update()

    def load_rules(self):
        self.rules.blockSignals(True)
        rs = self.main.cfg["alarm_rules"]
        self.rules.setRowCount(len(rs))
        for i, r in enumerate(rs):
            cb = QtWidgets.QCheckBox(); cb.setChecked(r["on"])
            cb.toggled.connect(self.save_rules)
            cell = QtWidgets.QWidget(); h = QtWidgets.QHBoxLayout(cell); h.setContentsMargins(8, 0, 8, 0)
            h.addWidget(cb)
            self.rules.setCellWidget(i, 0, cell)
            m = QtWidgets.QComboBox(); m.addItems(ALARM_METRICS); m.setCurrentText(r["metric"])
            m.currentTextChanged.connect(self.save_rules)
            self.rules.setCellWidget(i, 1, m)
            s = QtWidgets.QDoubleSpinBox(); s.setRange(0, 200); s.setDecimals(1); s.setValue(r["thr"])
            s.valueChanged.connect(self.save_rules)
            self.rules.setCellWidget(i, 2, s)
        self.rules.resizeRowsToContents()
        self.rules.blockSignals(False)

    def save_rules(self, *_):
        rs = []
        for i in range(self.rules.rowCount()):
            cb = self.rules.cellWidget(i, 0).findChild(QtWidgets.QCheckBox)
            rs.append(dict(on=cb.isChecked(), metric=self.rules.cellWidget(i, 1).currentText(),
                           thr=self.rules.cellWidget(i, 2).value()))
        self.main.cfg["alarm_rules"] = rs
        self.main.alarm_armed = {}
        self.main.save_cfg()

    def add_rule(self):
        self.main.cfg["alarm_rules"].append(dict(on=True, metric="LAeq 1 min", thr=self.main.cfg["alarm"]))
        self.load_rules(); self.save_rules()

    def remove_rule(self):
        r = self.rules.currentRow()
        if r < 0:
            r = self.rules.rowCount() - 1
        if r >= 0:
            del self.main.cfg["alarm_rules"][r]
            self.load_rules(); self.save_rules()

    def add_event_row(self, t, text, kind):
        it = QtWidgets.QListWidgetItem(f"{datetime.datetime.fromtimestamp(t):%H:%M:%S}  "
                                       f"{'◆' if kind == 'marker' else '⚠' if kind == 'alarm' else '·'} {text}")
        if kind == "alarm":
            it.setForeground(QtGui.QColor(T["red"]))
        elif kind == "marker":
            it.setForeground(QtGui.QColor(T["yellow"]))
        it.setData(QtCore.Qt.UserRole, t)
        self.events.addItem(it)
        self.events.scrollToBottom()

    def tick(self):
        s = self.main.session
        n = len(s)
        self.info.setText(f"Session {datetime.datetime.fromtimestamp(s.start):%b %d %H:%M}  ·  "
                          f"{hms(n)} recorded  ·  {len(s.markers)} markers")
        if self.graph.isVisible():
            self.graph.update()
            self.sync_scroll()


# ---------------------------------------------------- calibration wizard ----

class CalWizard(QtWidgets.QDialog):
    """Step-by-step calibration into a named mic profile."""
    def __init__(self, main):
        super().__init__(main)
        self.main = main
        self.setWindowTitle("Calibration wizard")
        self.setMinimumSize(600, 520)
        self.result = None        # dict(offset, info, method, points, ...)
        self.readings = collections.deque(maxlen=20)
        v = QtWidgets.QVBoxLayout(self)
        self.title = QtWidgets.QLabel()
        self.title.setStyleSheet("font-size:15pt; font-weight:700;")
        v.addWidget(self.title)
        self.stack = QtWidgets.QStackedWidget()
        v.addWidget(self.stack, 1)
        b = QtWidgets.QHBoxLayout()
        self.back = QtWidgets.QPushButton("◀ Back"); self.back.clicked.connect(self.go_back)
        self.next = QtWidgets.QPushButton("Next ▶"); self.next.clicked.connect(self.go_next)
        self.next.setDefault(True)
        cancel = QtWidgets.QPushButton("Cancel"); cancel.clicked.connect(self.reject)
        b.addWidget(cancel); b.addStretch(); b.addWidget(self.back); b.addWidget(self.next)
        v.addLayout(b)
        self._build_profile_page()
        self._build_method_page()
        self._build_calibrator_page()
        self._build_file_page()
        self._build_manual_page()
        self._build_done_page()
        self._build_ref_page()
        self.history = [0]
        self.show_page(0)
        self.timer = QtCore.QTimer(self)
        self.timer.timeout.connect(self.poll)
        self.timer.start(100)

    # pages ---------------------------------------------------------------
    def _page(self, title):
        w = QtWidgets.QWidget()
        w.setProperty("title", title)
        lay = QtWidgets.QVBoxLayout(w)
        self.stack.addWidget(w)
        return lay

    @staticmethod
    def _note(text):
        l = QtWidgets.QLabel(text)
        l.setWordWrap(True)
        l.setStyleSheet(f"color:{T['dim']};")
        return l

    def _build_profile_page(self):
        lay = self._page("1 · Which microphone?")
        lay.addWidget(self._note("Each mic gets its own profile, so swapping mics never mixes up calibrations."))
        self.p_existing = QtWidgets.QRadioButton("Update an existing profile")
        self.p_combo = QtWidgets.QComboBox(); self.p_combo.addItems(list(self.main.cfg["profiles"]))
        self.p_combo.setCurrentText(self.main.cfg["profile"])
        self.p_new = QtWidgets.QRadioButton("Create a new profile")
        self.p_name = QtWidgets.QLineEdit(); self.p_name.setPlaceholderText("e.g. UMIK-1 #7023270, ECM8000 on Scarlett")
        self.p_existing.setChecked(True)
        self.p_auto = QtWidgets.QCheckBox("Pick this profile automatically when this input device is selected")
        dev = self.main.dev.currentText()
        self.p_auto.setToolTip(dev)
        for w in (self.p_existing, self.p_combo, self.p_new, self.p_name, self.p_auto):
            lay.addWidget(w)
        lay.addWidget(self._note(f"Current input: {dev}"))
        lay.addStretch()

    def _build_method_page(self):
        lay = self._page("2 · How do you want to calibrate?")
        self.m_cal = QtWidgets.QRadioButton("Acoustic calibrator (most accurate)")
        self.m_file = QtWidgets.QRadioButton("Load the mic's calibration file (UMIK, Audix TM1, REW .txt / .cal / .frd)")
        self.m_man = QtWidgets.QRadioButton("Enter numbers by hand (mic sensitivity or known offset)")
        self.m_ref = QtWidgets.QRadioButton("Pink noise from my speakers + a reference SPL meter")
        self.m_cal.setChecked(True)
        lay.addWidget(self.m_cal)
        lay.addWidget(self._note("Put a 94 or 114 dB calibrator on the mic. Takes 5 seconds."))
        lay.addWidget(self.m_ref)
        lay.addWidget(self._note("No calibrator? ServiceSPL (or your soundboard) plays pink noise out of your speakers. Hold a trusted "
                                 "SPL meter next to the mic, pick the same weighting and speed as that meter, and "
                                 "type in what it reads."))
        lay.addWidget(self.m_file)
        lay.addWidget(self._note("Applies the frequency correction. USB mics (UMIK) also get their absolute level "
                                 "from the Sens Factor. Analog mics like the TM1 then need a calibrator or reference "
                                 "meter step to set the level: the wizard takes you there."))
        lay.addWidget(self.m_man)
        lay.addWidget(self._note("Mic mV/Pa plus interface gain, or type an offset you already know."))
        lay.addStretch()

    def _build_calibrator_page(self):
        lay = self._page("3 · Acoustic calibrator")
        f = QtWidgets.QFormLayout()
        self.c_level = QtWidgets.QDoubleSpinBox(); self.c_level.setRange(60, 140); self.c_level.setDecimals(1)
        self.c_level.setValue(94.0); self.c_level.setSuffix(" dB SPL")
        self.c_freq = QtWidgets.QComboBox(); self.c_freq.addItems(["1 kHz", "250 Hz"])
        f.addRow("Calibrator level (dB SPL)", self.c_level)
        f.addRow("Calibrator frequency", self.c_freq)
        lay.addLayout(f)
        lay.addWidget(self._note("1. Set your interface gain where you'll leave it. Don't touch it afterwards.\n"
                                 "2. Seat the calibrator fully on the mic and switch it on.\n"
                                 "3. Wait for 'steady', then press Measure."))
        self.c_live = QtWidgets.QLabel("--.- dB")
        self.c_live.setAlignment(QtCore.Qt.AlignCenter)
        self.c_live.setStyleSheet(f"font-size:30pt; font-weight:700; {MONO}")
        self.c_stab = QtWidgets.QLabel("")
        self.c_stab.setAlignment(QtCore.Qt.AlignCenter)
        lay.addWidget(self.c_live); lay.addWidget(self.c_stab)
        row = QtWidgets.QHBoxLayout()
        self.c_start = QtWidgets.QPushButton("Turn meter ON"); self.c_start.clicked.connect(self.main.run_btn.click)
        self.c_meas = QtWidgets.QPushButton("Measure (5 s)"); self.c_meas.clicked.connect(self.measure)
        self.c_prog = QtWidgets.QProgressBar(); self.c_prog.setRange(0, 100); self.c_prog.setValue(0)
        row.addWidget(self.c_start); row.addWidget(self.c_meas); row.addWidget(self.c_prog, 1)
        lay.addLayout(row)
        self.c_res = QtWidgets.QLabel("")
        lay.addWidget(self.c_res)
        lay.addStretch()

    def _build_file_page(self):
        lay = self._page("3 · Mic calibration file")
        row = QtWidgets.QHBoxLayout()
        self.f_path = QtWidgets.QLineEdit(); self.f_path.setReadOnly(True)
        br = QtWidgets.QPushButton("Choose file…"); br.clicked.connect(self.choose_file)
        row.addWidget(self.f_path, 1); row.addWidget(br)
        lay.addLayout(row)
        lay.addWidget(self._note("UMIK files come in a 0° and a 90° version. Use 0° when the mic points at the "
                                 "source, 90° when it points at the ceiling (typical for a room or theater)."))
        self.f_info = QtWidgets.QLabel("")
        self.f_info.setWordWrap(True)
        lay.addWidget(self.f_info)
        self.f_curve = QtWidgets.QCheckBox("Apply the frequency-response correction"); self.f_curve.setChecked(True)
        self.f_sens = QtWidgets.QCheckBox("Set absolute level from the Sens Factor "
                                          "(macOS input volume for this mic must be at 100 %)")
        self.f_sens.setChecked(True)
        lay.addWidget(self.f_curve); lay.addWidget(self.f_sens)
        self.f_plot = QtWidgets.QLabel()
        self.f_plot.setMinimumHeight(120)
        lay.addWidget(self.f_plot, 1)
        self.file_data = None

    def _build_manual_page(self):
        lay = self._page("3 · Enter numbers")
        self.n_offset = QtWidgets.QRadioButton("I know the offset: a 0 dBFS full-scale sine equals")
        self.n_sens = QtWidgets.QRadioButton("Calculate from mic sensitivity and interface specs")
        self.n_offset.setChecked(True)
        self.n_off = QtWidgets.QDoubleSpinBox(); self.n_off.setRange(60, 200); self.n_off.setDecimals(2)
        self.n_off.setSuffix(" dB SPL")
        prof = self.main.active_profile()
        self.n_off.setValue(prof["offset"] - 3.01)
        lay.addWidget(self.n_offset); lay.addWidget(self.n_off)
        lay.addWidget(self.n_sens)
        f = QtWidgets.QFormLayout()
        self.n_mv = QtWidgets.QDoubleSpinBox(); self.n_mv.setRange(0.01, 1000); self.n_mv.setDecimals(2)
        self.n_mv.setValue(10.0); self.n_mv.setSuffix(" mV/Pa")
        self.n_gain = QtWidgets.QDoubleSpinBox(); self.n_gain.setRange(-20, 80); self.n_gain.setSuffix(" dB")
        self.n_gain.setValue(40)
        self.n_fs = QtWidgets.QDoubleSpinBox(); self.n_fs.setRange(-20, 40); self.n_fs.setValue(9.0)
        self.n_fs.setSuffix(" dBu"); self.n_fs.setDecimals(1)
        f.addRow("Mic sensitivity", self.n_mv)
        f.addRow("Preamp gain", self.n_gain)
        f.addRow("Input level for 0 dBFS", self.n_fs)
        lay.addLayout(f)
        self.n_res = QtWidgets.QLabel("")
        lay.addWidget(self.n_res)
        for w in (self.n_off, self.n_mv, self.n_gain, self.n_fs):
            w.valueChanged.connect(self.update_manual)
        self.n_offset.toggled.connect(self.update_manual)
        lay.addWidget(self._note("Preamp gain is often a guess on analog knobs, so a calibrator check afterwards "
                                 "is a good idea."))
        lay.addStretch()
        self.update_manual()

    def _build_done_page(self):
        lay = self._page("4 · Check and save")
        self.d_sum = QtWidgets.QLabel("")
        self.d_sum.setWordWrap(True)
        lay.addWidget(self.d_sum)
        self.d_live = QtWidgets.QLabel("")
        self.d_live.setAlignment(QtCore.Qt.AlignCenter)
        self.d_live.setStyleSheet(f"font-size:30pt; font-weight:700; {MONO}")
        lay.addWidget(self.d_live)
        self.d_others = QtWidgets.QLabel("")
        self.d_others.setAlignment(QtCore.Qt.AlignCenter)
        self.d_others.setStyleSheet(f"{MONO} font-size:11pt;")
        lay.addWidget(self.d_others)
        self.d_note = self._note("")
        lay.addWidget(self.d_note)
        self.d_warn = QtWidgets.QLabel("")
        self.d_warn.setWordWrap(True)
        self.d_warn.setStyleSheet(f"color:{T['yellow']}; font-weight:600;")
        lay.addWidget(self.d_warn)
        lay.addStretch()

    PINK_SOURCES = ("ServiceSPL plays it (out of my speakers)", "My soundboard / console generator plays it")

    def _build_ref_page(self):
        lay = self._page("3 · Pink noise + reference SPL meter")
        top = QtWidgets.QFormLayout()
        self.r_src = QtWidgets.QComboBox(); self.r_src.addItems(list(self.PINK_SOURCES))
        self.r_src.setToolTip("Where the pink noise comes from. ServiceSPL only listens either way.")
        self.r_target = QtWidgets.QDoubleSpinBox(); self.r_target.setRange(60, 110); self.r_target.setDecimals(1)
        self.r_target.setSingleStep(1); self.r_target.setSuffix(" dB SPL")
        self.r_target.setToolTip("How loud to make the pink noise at the mic. 85 dB is the cinema / broadcast "
                                 "habit; 75-80 dB is kinder to small rooms and ears, 90+ dB rides over HVAC noise.")
        top.addRow("Pink noise comes from", self.r_src)
        top.addRow("Reference SPL (target)", self.r_target)
        lay.addLayout(top)
        steps_box = QtWidgets.QScrollArea(); steps_box.setWidgetResizable(True)
        steps_box.setFrameShape(QtWidgets.QFrame.NoFrame); steps_box.setMinimumHeight(150)
        lay.addWidget(steps_box, 1)
        self.r_steps = self._note("")
        steps_box.setWidget(self.r_steps)
        nb = QtWidgets.QGroupBox("Pink noise from your speakers")
        nbl = QtWidgets.QVBoxLayout(nb)
        self.r_noise = NoiseControls(self.main)
        nbl.addWidget(self.r_noise)
        lay.addWidget(nb)
        self.r_noise_box = nb
        self.r_ext_note = self._note("Using your soundboard's pink noise: start its generator (pink, not white), "
                                     "route it to the mains and bring it up. ServiceSPL just listens.")
        self.r_ext_note.setStyleSheet(f"color:{T['fg']}; font-weight:600;")
        lay.addWidget(self.r_ext_note)
        f = QtWidgets.QFormLayout()
        self.r_w = QtWidgets.QComboBox(); self.r_w.addItems(["Z", "C", "A"])
        self.r_t = QtWidgets.QComboBox(); self.r_t.addItems(["Slow", "Fast"])
        self.r_ref = QtWidgets.QDoubleSpinBox(); self.r_ref.setRange(30, 140); self.r_ref.setDecimals(1)
        self.r_ref.setSuffix(" dB")
        self.r_ref.setToolTip("Type exactly what the handheld meter shows once it settles (it doesn't have to "
                              "hit the target)")
        f.addRow("Reference meter weighting", with_tip(self.r_w, "Weighting"))
        f.addRow("Reference meter speed", with_tip(self.r_t, "Speed"))
        f.addRow("Reference meter reads", self.r_ref)
        lay.addLayout(f)
        self.r_live = QtWidgets.QLabel("--.- dB")
        self.r_live.setAlignment(QtCore.Qt.AlignCenter)
        self.r_live.setStyleSheet(f"font-size:30pt; font-weight:700; {MONO}")
        lay.addWidget(self.r_live)
        row = QtWidgets.QHBoxLayout()
        self.r_start = QtWidgets.QPushButton("Turn meter ON"); self.r_start.clicked.connect(self.main.run_btn.click)
        self.r_meas = QtWidgets.QPushButton("Measure (10 s)"); self.r_meas.clicked.connect(self.measure_ref)
        self.r_prog = QtWidgets.QProgressBar(); self.r_prog.setRange(0, 100); self.r_prog.setValue(0)
        row.addWidget(self.r_start); row.addWidget(self.r_meas); row.addWidget(self.r_prog, 1)
        lay.addLayout(row)
        self.r_res = QtWidgets.QLabel("")
        self.r_res.setWordWrap(True)
        lay.addWidget(self.r_res)
        lay.addStretch()
        self.ref_raw = None
        self.ref_busy = False
        cfg = self.main.cfg
        i = 1 if cfg.get("pink_source") == "external" else 0
        self.r_src.setCurrentIndex(i)
        self.r_target.setValue(float(cfg.get("pink_target", 85.0)))
        self.r_ref.setValue(self.r_target.value())
        self.r_src.currentIndexChanged.connect(self._ref_source_changed)
        self.r_target.valueChanged.connect(self._ref_target_changed)
        self._ref_source_changed(i, save=False)

    def _ref_steps_text(self):
        tgt = f"{self.r_target.value():g}"
        ext = self.r_src.currentIndex() == 1
        play = ("3. Start your soundboard's pink noise generator (pink, not white) and route it to the main "
                "speakers. Start with the fader down, then bring the generator to about -20 dBFS on the console's "
                "meters." if ext else
                "3. Play pink noise through the main speakers with the Play pink noise button below (pick the output "
                "that feeds your console or speakers). Start with the speakers turned down, then play it at about "
                "-20 dBFS.")
        return ("Calibrate with pink noise from the room speakers\n"
                "1. Set the mic preamp gain and phantom power where you'll leave them for the service. If you "
                "change the gain later, calibrate again.\n"
                "2. Put the mic on a stand at the main listening position, pointing at the ceiling. Hold or mount "
                "your handheld meter right next to it, at the same height and pointing the same way.\n"
                f"{play}\n"
                f"4. Bring the {'fader' if ext else 'speakers'} up until the handheld reads about {tgt} dB (your "
                "reference SPL above). Keep the room quiet: no HVAC blasts, talking or walking around.\n"
                "5. Set the handheld and this page to the same weighting and speed. Z (flat) and Slow is the easiest "
                "match, or C on both if the handheld has no Z.\n"
                "6. Press Start meter if it isn't running, and wait until both readings settle.\n"
                "7. Type in exactly what the handheld reads (close to the target is fine), then press Measure (10 s). "
                "Don't move anything while it measures.\n"
                "8. Press Next. The reading in the same weighting should match the handheld. Then Save.")

    def _ref_source_changed(self, i, save=True):
        ext = i == 1
        if ext:
            self.r_noise.stop()
        self.r_noise_box.setVisible(not ext)
        self.r_ext_note.setVisible(ext)
        self.r_steps.setText(self._ref_steps_text())
        if save:
            self.main.cfg["pink_source"] = "external" if ext else "app"
            self.main.save_cfg()

    def _ref_target_changed(self, v):
        if self.ref_raw is None:          # nothing measured yet: the handheld should read about the target
            self.r_ref.setValue(v)
        self.r_steps.setText(self._ref_steps_text())
        self.main.cfg["pink_target"] = float(v)
        self.main.save_cfg()

    # navigation ----------------------------------------------------------
    def show_page(self, i):
        self.stack.setCurrentIndex(i)
        self.title.setText(self.stack.widget(i).property("title"))
        self.back.setEnabled(len(self.history) > 1)
        self.next.setText("Save ✓" if i == 5 else "Next ▶")
        if i in (2, 6):              # measure through the curve this profile will use
            self._use_curve(self.base_profile()[1].get("cal_points")
                            if self.base_profile()[1].get("use_curve", True) else None)
        if i == 5:
            self.fill_summary()
            self._use_curve(self.result.get("cal_points") if self.result else None)

    def go_back(self):
        if len(self.history) > 1:
            self.history.pop()
            self.show_page(self.history[-1])

    def go_next(self):
        i = self.stack.currentIndex()
        if i == 0:
            if self.p_new.isChecked() and not self.p_name.text().strip():
                self.p_name.setFocus(); return
            nxt = 1
        elif i == 1:
            nxt = 2 if self.m_cal.isChecked() else 3 if self.m_file.isChecked() else 6 if self.m_ref.isChecked() else 4
        elif i in (2, 3, 4, 6):
            if not self.make_result(i):
                return
            nxt = 5
        else:
            self.save()
            return
        self.history.append(nxt)
        self.show_page(nxt)

    # actions -------------------------------------------------------------
    def base_profile(self):
        name = self.p_name.text().strip() if self.p_new.isChecked() else self.p_combo.currentText()
        prof = copy.deepcopy(self.main.cfg["profiles"].get(name) or DEFAULTS["profiles"]["Default"])
        return name, prof

    def _use_curve(self, pts):
        """Run the live engine through the frequency correction being set up, so the wizard reads what the
        dashboard will read after Save."""
        e = self.main.engine
        if e is not None:
            key = None if not pts else (len(pts), pts[0][0], pts[-1][0], round(sum(p[1] for p in pts), 4))
            if getattr(e, "_wiz_curve", "unset") != key:
                e.calfilt = CalFilter(pts, e.fs) if pts else None
                e._wiz_curve = key

    def measure_ref(self):
        e = self.main.engine
        if e is None:
            return
        e.begin_cal(10.0, self.r_w.currentText())
        self.ref_busy = True
        self.r_meas.setEnabled(False)
        self.r_res.setText("Measuring… keep the noise steady and don't move the meters")

    def measure(self):
        e = self.main.engine
        if e is None:
            return
        e.begin_cal(5.0, "Z")
        self.c_meas.setEnabled(False)
        self.c_res.setText("Measuring… keep it steady")

    def poll(self):
        e = self.main.engine
        running = e is not None and self.main.running()
        self.c_start.setVisible(not running)
        self.c_meas.setEnabled(running and not (e and e.cal_target))
        self.r_meas.setEnabled(running and not (e and e.cal_target))
        if not running:
            self.c_live.setText("--.- dB")
            self.c_stab.setText("Meter is OFF: press Turn meter ON")
            return
        lz = e.level("Z", "F")
        self.readings.append(lz)
        self.c_live.setText(f"{fmt(lz).strip()} dB")
        spread = max(self.readings) - min(self.readings) if len(self.readings) > 5 else 99
        self.c_stab.setText("● steady" if spread < 0.3 else "○ waiting for a steady tone…")
        self.c_stab.setStyleSheet(f"color:{T['green'] if spread < 0.3 else T['yellow']}; font-weight:600;")
        if e.cal_target:
            self.c_prog.setValue(int(e.cal_progress * 100))
        if e.cal_done and not self.ref_busy:
            raw = e.finish_cal()
            try:
                ref = float(self.c_level.value())
            except ValueError:
                ref = 94.0
            self.cal_raw = (raw, ref)
            off = ref - raw
            self.c_res.setText(f"Done. Offset {off:.2f} dB (was {e.offset:.2f}, change {off - e.offset:+.2f} dB). "
                               "Press Next.")
            self.c_prog.setValue(100)
        page = self.stack.currentIndex()
        if page == 6:
            w, t = self.r_w.currentText(), "S" if self.r_t.currentText() == "Slow" else "F"
            self.r_start.setVisible(not running)
            self.r_live.setText(f"L{w}{t}  {fmt(e.level(w, t)).strip()} dB")
            if self.ref_busy:
                self.r_prog.setValue(int(e.cal_progress * 100))
        if self.ref_busy and e.cal_done:
            raw = e.finish_cal()
            self.ref_busy = False
            ref = self.r_ref.value()
            self.ref_raw = (raw, ref, self.r_w.currentText(), self.r_t.currentText())
            self.r_meas.setEnabled(True)
            self.r_prog.setValue(100)
            off = ref - raw
            self.r_res.setText(f"Done. Offset {off:.2f} dB (was {e.offset:.2f}, change {off - e.offset:+.2f} dB). "
                               "Press Next.")
        if page == 5 and self.result:
            d = self.result["offset"] - e.offset
            mw, mt = self.main.cfg["main_weight"], self.main.cfg["main_time"]
            self.d_live.setText(f"L{mw}{mt}  {fmt(e.level(mw, mt) + d).strip()} dB")
            others = [(k, tt) for k, tt in (("A", "S"), ("C", "S"), ("Z", "F")) if (k, tt) != (mw, mt)]
            self.d_others.setText("   ·   ".join(f"L{k}{tt} {fmt(e.level(k, tt) + d).strip()}" for k, tt in others))

    def choose_file(self):
        path, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Mic calibration file", os.path.expanduser("~"),
                                                        "Calibration files (*.txt *.cal *.frd *.csv);;All files (*)")
        if not path:
            return
        try:
            self.file_data = parse_cal_file(path)
        except Exception as ex:
            self.f_info.setText(f"Couldn't read that file: {ex}")
            self.file_data = None
            return
        d = self.file_data
        self.f_path.setText(path)
        pts = np.array(d["points"])
        self.f_info.setText(f"{len(pts)} points, {pts[0, 0]:.0f} Hz – {pts[-1, 0]:.0f} Hz, "
                            f"correction {pts[:, 1].min():+.1f} to {pts[:, 1].max():+.1f} dB"
                            + (f"<br>Sens Factor {d['sens_factor']:+.3f} dB" if d["sens_factor"] is not None else
                               (f"<br>{d.get('model') or 'Mic'} sensitivity {d['mv_pa']:.2f} mV/Pa. This is an analog mic, so "
                                "the absolute level depends on your preamp gain: finish with the 94 dB calibrator step."
                                if d.get("mv_pa") else
                                "<br>No Sens Factor in this file: absolute level stays as is (use a calibrator)."))
                            + (f" · serial {d['serial']}" if d["serial"] else "")
                            + (f" · AGain {d['again']:g} dB" if d["again"] is not None else ""))
        self.f_sens.setEnabled(d["sens_factor"] is not None)
        self.f_sens.setChecked(d["sens_factor"] is not None)
        if self.p_new.isChecked() and not self.p_name.text().strip() and (d["serial"] or d.get("model")):
            self.p_name.setText(" ".join(x for x in (d.get("model") or "Mic", f"#{d['serial']}" if d["serial"] else "") if x))
        self.draw_curve(pts)

    def draw_curve(self, pts):
        w, h = 500, 120
        pm = QtGui.QPixmap(w, h); pm.fill(QtGui.QColor(T["track"]))
        p = QtGui.QPainter(pm); p.setRenderHint(QtGui.QPainter.Antialiasing)
        lo, hi = min(-6, pts[:, 1].min() - 1), max(6, pts[:, 1].max() + 1)
        x = lambda f: math.log10(f / 10) / math.log10(2400) * w
        y = lambda d: h - (d - lo) / (hi - lo) * h
        p.setPen(QtGui.QPen(QtGui.QColor(T["grid"]), 1))
        p.drawLine(QtCore.QPointF(0, y(0)), QtCore.QPointF(w, y(0)))
        p.setPen(QtGui.QColor(T["dim"]))
        for fr, lab in ((100, "100"), (1000, "1k"), (10000, "10k")):
            p.drawText(QtCore.QPointF(x(fr) + 2, h - 3), lab)
        p.setPen(QtGui.QPen(QtGui.QColor(T["accent"]), 2))
        p.drawPolyline(QtGui.QPolygonF([QtCore.QPointF(x(max(f, 10)), y(d)) for f, d in pts]))
        p.end()
        self.f_plot.setPixmap(pm)

    def update_manual(self, *_):
        off = self.manual_offset()
        self.n_res.setText(f"→ offset {off:.2f} dB  (1 Pa / 94 dB reads {94:.0f} at "
                           f"{94 - off:.1f} dBFS RMS)")

    def manual_offset(self):
        if self.n_offset.isChecked():
            return self.n_off.value() + 3.01      # full-scale sine RMS is -3.01 in engine units
        dbu = 20 * math.log10(self.n_mv.value() / 1000 / 0.7746)
        raw = dbu + self.n_gain.value() - self.n_fs.value() - 3.01
        return 94 - raw

    def make_result(self, page):
        _, prof = self.base_profile()
        now = datetime.datetime.now()
        if page == 2:
            if not getattr(self, "cal_raw", None):
                self.c_res.setText("Press Measure first.")
                return False
            raw, ref = self.cal_raw
            self.result = dict(offset=ref - raw, method="calibrator",
                               info=f"{ref:.1f} dB calibrator · {now:%b %d %H:%M}",
                               cal_points=prof.get("cal_points"), cal_file=prof.get("cal_file", ""),
                               sens_factor=prof.get("sens_factor"), serial=prof.get("serial", ""))
        elif page == 3:
            d = self.file_data
            if not d:
                self.f_info.setText("Choose a calibration file first.")
                return False
            off = prof["offset"]
            what = "level unchanged"
            if self.f_sens.isChecked() and d["sens_factor"] is not None:
                off = 94.0 - d["sens_factor"]
                what = f"Sens {d['sens_factor']:+.2f} dB"
            self.result = dict(offset=off, method="cal file",
                               info=f"{d['name']} ({what}) · {now:%b %d %H:%M}",
                               cal_points=d["points"] if self.f_curve.isChecked() else None,
                               cal_file=d["name"], sens_factor=d["sens_factor"], serial=d["serial"],
                               level_set=what != "level unchanged" or bool(prof.get("calibrated")))
            if not self.f_sens.isChecked() and prof.get("calibrated"):
                self.result["info"] = prof["cal_info"] + f" + {d['name']} curve"
        elif page == 6:
            if not self.ref_raw:
                self.r_res.setText("Press Measure first.")
                return False
            raw, ref, w, t = self.ref_raw
            self.result = dict(offset=ref - raw, method="reference meter",
                               info=f"matched {ref:.1f} dB{w} {t} reference · {now:%b %d %H:%M}",
                               cal_points=prof.get("cal_points"), cal_file=prof.get("cal_file", ""),
                               sens_factor=prof.get("sens_factor"), serial=prof.get("serial", ""))
        else:
            off = self.manual_offset()
            self.result = dict(offset=off, method="manual",
                               info=f"manual offset {off:.2f} dB · {now:%b %d %H:%M}",
                               cal_points=prof.get("cal_points"), cal_file=prof.get("cal_file", ""),
                               sens_factor=prof.get("sens_factor"), serial=prof.get("serial", ""))
        return True

    def fill_summary(self):
        name, prof = self.base_profile()
        r = self.result
        mw, mt = self.main.cfg["main_weight"], self.main.cfg["main_time"]
        how = {"calibrator": "With the calibrator still on, the Z reading should match its level.",
               "reference meter": f"It should match your reference meter when set to the same weighting "
                                  f"({self.ref_raw[2] if self.ref_raw else 'C'}) and speed.",
               }.get(r["method"], "")
        self.d_note.setText(f"Live reading with the new calibration, in the dashboard's weighting (L{mw}{mt}), "
                            "with the other weightings underneath. A-weighting reads lower than C or Z on pink "
                            "noise and on bass-heavy sound, often by 3 to 10 dB, so compare like with like. " + how)
        self.d_warn.setText("" if r.get("level_set", True) else
                            "The frequency correction is loaded, but the absolute level isn't set yet. This file has "
                            "no Sens Factor (normal for analog mics like the TM1). After Save, the wizard takes you "
                            "straight to the level step: use a calibrator or match a reference meter.")
        self.d_sum.setText(f"<b>Profile:</b> {name}<br><b>Method:</b> {r['method']}<br>"
                           f"<b>Offset:</b> {r['offset']:.2f} dB (was {prof['offset']:.2f}, "
                           f"change {r['offset'] - prof['offset']:+.2f} dB)<br>"
                           f"<b>Frequency correction:</b> {r['cal_file'] if r['cal_points'] else 'none'}")

    def save(self):
        name, prof = self.base_profile()
        prof.update(self.result)
        level_set = self.result.pop("level_set", True)
        prof.update(calibrated=bool(level_set), cal_info=self.result["info"], date=datetime.datetime.now().isoformat(),
                    use_curve=bool(self.result["cal_points"]))
        if self.p_auto.isChecked():
            prof.update(auto_select=True, device_hint=self.main.dev.currentText())
        prof.pop("info", None)
        self.main.cfg["profiles"][name] = prof
        self.main.set_profile(name)
        self.main.add_event(f"Calibrated '{name}': offset {prof['offset']:.2f} dB ({prof['method']})")
        if not level_set:            # curve saved; now set the absolute level on the same profile
            self.p_combo.clear(); self.p_combo.addItems(list(self.main.cfg["profiles"]))
            self.p_existing.setChecked(True); self.p_combo.setCurrentText(name); self.p_name.clear()
            self.m_ref.setChecked(True)
            self.result, self.cal_raw, self.ref_raw = None, None, None
            self.history = [0, 1]
            self.show_page(1)
            self.title.setText(f"2 · Now set the level for '{name}'")
            return
        self.accept()

    def done(self, r):
        self.timer.stop()
        self.r_noise.stop()
        e = self.main.engine
        if e is not None:
            e.cal_target = 0
            if hasattr(e, "_wiz_curve"):
                del e._wiz_curve
                prof = self.main.active_profile()
                pts = prof.get("cal_points") if prof.get("use_curve") else None
                e.calfilt = CalFilter(pts, e.fs) if pts else None
        super().done(r)


# ---------------------------------------------------- mini + menu bar ----

class MiniMeter(QtWidgets.QWidget):
    """Small frameless box: thumb + live reading. Drag to move, pin to keep on top, ⤢ to go back."""
    def __init__(self, main):
        super().__init__(None, QtCore.Qt.Window | QtCore.Qt.FramelessWindowHint)
        self.main = main
        self.setWindowTitle(APP_NAME)
        self.setObjectName("mini")
        self.setAttribute(QtCore.Qt.WA_StyledBackground)
        outer = QtWidgets.QVBoxLayout(self)
        outer.setContentsMargins(8, 6, 4, 6); outer.setSpacing(4)
        h = QtWidgets.QHBoxLayout(); h.setContentsMargins(0, 0, 0, 0)
        outer.addLayout(h)
        self.thumb = Thumb(64)
        tcol = QtWidgets.QVBoxLayout(); tcol.setSpacing(2); tcol.setContentsMargins(0, 0, 0, 0)
        tcol.addWidget(self.thumb, 0, QtCore.Qt.AlignHCenter)
        self.rec_slot = tcol
        h.addLayout(tcol)
        col = QtWidgets.QVBoxLayout(); col.setSpacing(0)
        self.val = QtWidgets.QLabel("--.-")
        self.val.setAlignment(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
        self.sub = QtWidgets.QLabel("")
        self.sub.setAlignment(QtCore.Qt.AlignRight)
        self.tgt = QtWidgets.QLabel("")
        self.tgt.setAlignment(QtCore.Qt.AlignRight)
        self.tgt.setToolTip("Level target (right-click to switch, or press T in the main window)")
        self.tgt.hide()
        col.addWidget(self.val); col.addWidget(self.sub); col.addWidget(self.tgt)
        h.addLayout(col, 1)
        btns = QtWidgets.QVBoxLayout(); btns.setSpacing(0)
        self.pin = QtWidgets.QToolButton(); self.pin.setText("📌"); self.pin.setCheckable(True)
        self.pin.setToolTip("Keep on top"); self.pin.setChecked(main.cfg["mini_on_top"])
        self.pin.toggled.connect(self.set_on_top)
        big = QtWidgets.QToolButton(); big.setText("⤢"); big.setToolTip("Back to full view")
        big.clicked.connect(main.exit_mini)
        self.rec = QtWidgets.QLabel("● REC"); self.rec.setToolTip("Logging")
        self.rec.setStyleSheet("color:#ffffff; background:#d42a2a; border-radius:7px; font-size:7pt; "
                               "font-weight:700; padding:1px 4px;")
        self.rec.hide()
        self.rec.setAlignment(QtCore.Qt.AlignCenter)
        self.rec_slot.addWidget(self.rec, 0, QtCore.Qt.AlignHCenter)
        self.graph_btn = QtWidgets.QToolButton(); self.graph_btn.setCheckable(True)
        self.graph_btn.setToolTip("Open / close the level graph")
        self.graph_btn.toggled.connect(self.set_graph)
        btns.addWidget(self.pin); btns.addWidget(big); btns.addWidget(self.graph_btn); btns.addStretch()
        h.addLayout(btns)
        # the same scrolling history as the main meter (shares its data), folded away until you open it
        self.graph = HistoryStrip()
        hs = main.meter.history
        self.graph.pts, self.graph.leq_pts = hs.pts, hs.leq_pts
        self.graph.setMinimumHeight(0)
        self.graph.hide()
        outer.addWidget(self.graph, 1)
        self.setFixedSize(290, 84)
        self._drag = None
        self.refresh_theme()
        self.graph_btn.setChecked(bool(main.cfg.get("mini_graph")))
        self.set_graph(self.graph_btn.isChecked())
        self.set_on_top(self.pin.isChecked(), show=False)

    def refresh_theme(self):
        self.setStyleSheet(f"QWidget#mini {{ background:{T['panel']}; border:1px solid {T['btn_border']}; border-radius:8px; }}"
                           f"QToolButton {{ background:transparent; border:none; color:{T['dim']}; font-size:11pt; padding:0; }}"
                           f"QToolButton:checked, QToolButton:hover {{ color:{T['fg']}; }}")
        self.sub.setStyleSheet(f"color:{T['dim']}; font-size:8pt; background:transparent;")

    GRAPH_H = 120

    def fit(self):
        top = 100 if (self.tgt.isVisible() or self.rec.isVisible()) else 84
        open_ = self.graph_btn.isChecked()
        self.setFixedSize(290 if not open_ else 340, top + (self.GRAPH_H + 4 if open_ else 0))

    def set_graph(self, on):
        self.graph_btn.setText("▴" if on else "▾")
        self.graph.setVisible(on)
        self.sync_graph()
        self.fit()
        if self.main.cfg.get("mini_graph") != on:
            self.main.cfg["mini_graph"] = on
            self.main.save_cfg()

    def sync_graph(self):
        """Copy the main history's settings (red line, history length, target bands) and repaint."""
        if not self.graph.isVisible():
            return
        hs, g = self.main.meter.history, self.graph
        g.secs, g.warn, g.alarm, g.target, g.extra = hs.secs, hs.warn, hs.alarm, hs.target, hs.extra
        g.update()

    def set_target_note(self, text, color):
        if bool(text) != self.tgt.isVisible():
            self.tgt.setVisible(bool(text))
            self.fit()
        self.tgt.setText(text)
        self.tgt.setStyleSheet(f"color:{color}; font-size:9pt; font-weight:600; background:transparent;")

    def contextMenuEvent(self, e):
        m = QtWidgets.QMenu(self)
        cur = self.main.cfg.get("target") or ""
        for tg in self.main.cfg.get("targets", []) + [None]:
            name = tg["name"] if tg else ""
            a = m.addAction(target_label(tg), lambda n=name: self.main.set_target(n))
            a.setCheckable(True); a.setChecked(name == cur)
        m.addSeparator()
        g = m.addAction("Level graph", self.graph_btn.toggle); g.setCheckable(True)
        g.setChecked(self.graph_btn.isChecked())
        m.addAction("Drop marker", lambda: self.main.add_marker())
        m.addAction("Back to full view", self.main.exit_mini)
        m.exec(e.globalPos())

    def set_on_top(self, on, show=True):
        self.main.cfg["mini_on_top"] = on
        self.setWindowFlag(QtCore.Qt.WindowStaysOnTopHint, on)
        if show:
            self.show()
        self.main.save_cfg()

    def set_rec(self, on):
        if on != self.rec.isVisible():
            self.rec.setVisible(on)
            self.fit()                            # room for the REC pill under the thumb

    def update_view(self, value, color, state, sub):
        self.val.setText(fmt(value))
        self.val.setStyleSheet(f"color:{color}; font-size:34pt; font-weight:600; {MONO} background:transparent;")
        self.sub.setText(sub)
        self.thumb.setState(state)
        self.sync_graph()

    def mousePressEvent(self, e):
        if e.button() == QtCore.Qt.LeftButton:
            self._drag = e.globalPosition().toPoint() - self.frameGeometry().topLeft()

    def mouseMoveEvent(self, e):
        if self._drag is not None:
            self.move(e.globalPosition().toPoint() - self._drag)

    def mouseReleaseEvent(self, e):
        self._drag = None
        self.main.cfg["mini_pos"] = [self.x(), self.y()]
        self.main.save_cfg()

    def mouseDoubleClickEvent(self, e):
        self.main.exit_mini()

    def closeEvent(self, e):
        e.ignore()
        if e.spontaneous():          # Quit (⌘Q) while in mini mode: quit the app, don't block it
            self.main.close()
        else:
            self.main.exit_mini()


_status_click = [None]
_NSStatusTarget = None
if sys.platform == "darwin":
    try:
        import objc  # noqa: F401
        from AppKit import (NSStatusBar, NSVariableStatusItemLength, NSColor, NSFont, NSFontAttributeName,
                            NSForegroundColorAttributeName, NSMutableAttributedString, NSAttributedString)
        from Foundation import NSObject

        class _NSStatusTarget(NSObject):
            def clicked_(self, sender):
                if _status_click[0]:
                    _status_click[0]()
    except Exception:
        _NSStatusTarget = None


_awake = [None]


def keep_awake():
    """Mac: opt out of App Nap. macOS slows down the timers of an app whose window is covered or in the background,
    which is just when the web view, mini meter, menu bar, Companion and the schedule are in use. The Mac can still
    go to sleep by itself. True when it took."""
    if sys.platform != "darwin":
        return False
    if _awake[0] is None:
        try:
            from Foundation import NSProcessInfo
            user_initiated_allowing_sleep, latency_critical = 0x00FFFFFF & ~(1 << 20), 0xFF00000000
            _awake[0] = NSProcessInfo.processInfo().beginActivityWithOptions_reason_(   # held until the app quits
                user_initiated_allowing_sleep | latency_critical, "Live sound level metering")
        except Exception:
            return False
    return _awake[0] is not None


class MenuBarMeter:
    """Mac: live '● 87.3' text in the menu bar (green / yellow / red dot). Elsewhere: a tray icon."""
    def __init__(self, main):
        self.main = main
        self.item = None
        self.tray = None
        self.menu = QtWidgets.QMenu()
        self.lines = [self.menu.addAction("") for _ in range(4)]
        for a in self.lines:
            a.setEnabled(False)
        self.menu.addSeparator()
        self.menu.addAction("Show ServiceSPL", main.exit_mini)
        self.menu.addAction("Mini meter", main.enter_mini)
        self.a_run = self.menu.addAction("Meter ON", main.run_btn.click)
        self.menu.addAction("Drop marker", lambda: main.add_marker())
        self.a_log = self.menu.addAction("Start logging", main.log_btn.click)
        self.menu.addSeparator()
        self.menu.addAction("Quit", main.close)
        self.menu.aboutToShow.connect(self.fill_menu)
        self._last = ("", "")
        if _NSStatusTarget is not None:
            try:
                self.item = NSStatusBar.systemStatusBar().statusItemWithLength_(NSVariableStatusItemLength)
                self.target = _NSStatusTarget.alloc().init()
                _status_click[0] = self.popup
                btn = self.item.button()
                btn.setTarget_(self.target)
                btn.setAction_("clicked:")
                self.font = NSFont.monospacedDigitSystemFontOfSize_weight_(13.0, 0.23)
            except Exception:
                self.item = None
        if self.item is None and QtWidgets.QSystemTrayIcon.isSystemTrayAvailable():
            self.tray = QtWidgets.QSystemTrayIcon()
            self.tray.setContextMenu(self.menu)
            self.tray.activated.connect(lambda reason: self.popup()
                                        if reason == QtWidgets.QSystemTrayIcon.Trigger else None)
            self.tray.show()
        self.set(None, None)

    def popup(self):
        self.menu.popup(QtGui.QCursor.pos())

    def fill_menu(self):
        m = self.main
        e = m.engine
        self.a_run.setText("Meter OFF" if m.running() else "Meter ON")
        self.a_log.setText("Stop logging" if m.log_writer else "Start logging")
        vals = ["Not running", "", "", ""]
        if e is not None and m.running():
            w, t = m.cfg["main_weight"], m.cfg["main_time"]
            vals = [f"L{w}{t}  {fmt(e.level(w, t)).strip()} dB",
                    f"LAeq 1 min {fmt(m.last_rec.get('LAeq1m')).strip()}  ·  {m.cfg['long_leq_min']} min "
                    f"{fmt(m.last_rec.get('LAeqLong')).strip()}",
                    f"LCpeak {fmt(e.L(e.max_pk)).strip()}  ·  LAFmax {fmt(e.L(e.max_af)).strip()}",
                    f"Dose OSHA {e.dose[1].dose * 100:.1f} %  ·  NIOSH {e.dose[2].dose * 100:.1f} %"]
        for a, s in zip(self.lines, vals):
            a.setText(s)
            a.setVisible(bool(s))

    def set(self, value, color):
        text = "--.-" if value is None or not np.isfinite(value) else f"{value:.1f}"
        col = color or T["off"]
        if (text, col) == self._last:
            return
        self._last = (text, col)
        if self.item is not None:
            try:
                q = QtGui.QColor(col)
                s = NSMutableAttributedString.alloc().init()
                s.appendAttributedString_(NSAttributedString.alloc().initWithString_attributes_(
                    "● ", {NSFontAttributeName: self.font,
                           NSForegroundColorAttributeName: NSColor.colorWithSRGBRed_green_blue_alpha_(
                               q.redF(), q.greenF(), q.blueF(), 1.0)}))
                s.appendAttributedString_(NSAttributedString.alloc().initWithString_attributes_(
                    text, {NSFontAttributeName: self.font,
                           NSForegroundColorAttributeName: NSColor.labelColor()}))
                self.item.button().setAttributedTitle_(s)
            except Exception:
                pass
        elif self.tray is not None:
            pm = QtGui.QPixmap(64, 64); pm.fill(QtCore.Qt.transparent)
            p = QtGui.QPainter(pm); p.setRenderHint(QtGui.QPainter.Antialiasing)
            p.setBrush(QtGui.QColor(col)); p.setPen(QtCore.Qt.NoPen)
            p.drawEllipse(2, 2, 60, 60)
            p.setPen(QtGui.QColor("white"))
            f = p.font(); f.setPixelSize(30); f.setBold(True); p.setFont(f)
            p.drawText(pm.rect(), QtCore.Qt.AlignCenter, text.split(".")[0])
            p.end()
            self.tray.setIcon(QtGui.QIcon(pm))
            self.tray.setToolTip(f"{APP_NAME}: {text} dB")

    def remove(self):
        if self.item is not None:
            try:
                NSStatusBar.systemStatusBar().removeStatusItem_(self.item)
            except Exception:
                pass
            self.item = None
        if self.tray is not None:
            self.tray.hide()
            self.tray = None


# -------------------------------------------------------- integrations ----

def osc_message(addr, *args):
    """Encode one OSC 1.0 message (int / float / string arguments)."""
    def pad(b):
        return b + b"\0" * (4 - len(b) % 4)
    tags, payload = ",", b""
    for a in args:
        if isinstance(a, bool):
            a = int(a)
        if isinstance(a, int):
            tags += "i"; payload += struct.pack(">i", a)
        elif isinstance(a, float):
            tags += "f"; payload += struct.pack(">f", a)
        else:
            tags += "s"; payload += pad(str(a).encode("utf-8"))
    return pad(addr.encode()) + pad(tags.encode()) + payload


def big_digits(level_text, unit="dBA"):
    """Split a reading over 4 Stream Deck buttons: tens, ones, decimal, unit.
    '87.3' -> ['8', '7', '.3', 'dBA'];  '102.4' -> ['10', '2', '.4', 'dBA'];  '--.-' -> ['-', '-', '.-', 'dBA']"""
    t = (level_text or "").strip()
    if not t:
        return ["", "", "", unit]
    whole, _, dec = t.partition(".")
    return [whole[:-1], whole[-1:], "." + (dec[:1] or "0"), unit]


class CompanionLink:
    """Pushes the live level to Bitfocus Companion over OSC (UDP, default port 12321):
    custom variables spl_level, spl_leq1m, spl_leqlong, spl_peak, spl_dose, spl_state, spl_color, spl_item,
    spl_d1..spl_d4 (the reading split over 4 buttons), and, optionally, paints the text + background colour of
    either one button (level + weighting) or a row of 4 buttons that together show the reading big."""
    def __init__(self):
        self.sock = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
        self.last = 0.0
        self.error = ""

    def send(self, cfg, d):
        now = time.time()
        if now - self.last < 0.25:
            return
        self.last = now
        host, port = cfg["companion_host"] or "127.0.0.1", int(cfg["companion_port"])
        msgs = [osc_message(f"/custom-variable/spl_{k}/value", str(v)) for k, v in (
            ("level", d["level"]), ("leq1m", d["leq1m"]), ("leqlong", d["leqlong"]), ("peak", d["peak"]),
            ("dose", d["dose"]), ("state", d["state"]), ("color", d["color"]), ("item", d.get("item", "")))]
        digits = big_digits(d["level"], "dB" + d["label"][1:2] if d.get("label") else "dBA")
        msgs += [osc_message(f"/custom-variable/spl_d{i + 1}/value", v) for i, v in enumerate(digits)]
        loc = (cfg.get("companion_button") or "").strip()
        four = cfg.get("companion_layout") == "four"
        if four and re.fullmatch(r"\d+/\d+/\d+", loc):
            pg, row, col = map(int, loc.split("/"))
            q = QtGui.QColor(d["color"])
            for i, v in enumerate(digits):
                at = f"/location/{pg}/{row}/{col + i}/style"
                msgs.append(osc_message(f"{at}/text", v))
                msgs.append(osc_message(f"{at}/bgcolor", q.red(), q.green(), q.blue()))
                msgs.append(osc_message(f"{at}/color", 255, 255, 255))
        elif re.fullmatch(r"\d+/\d+/\d+", loc):
            q = QtGui.QColor(d["color"])
            msgs.append(osc_message(f"/location/{loc}/style/text", f"{d['level']}\n{d['label']}"))
            msgs.append(osc_message(f"/location/{loc}/style/bgcolor", q.red(), q.green(), q.blue()))
            msgs.append(osc_message(f"/location/{loc}/style/color", 255, 255, 255))
        try:
            for m in msgs:
                self.sock.sendto(m, (host, port))
            self.error = ""
        except OSError as e:
            self.error = str(e)


def secret_get(account):
    """Read a secret from the macOS Keychain (or the config fallback elsewhere)."""
    if sys.platform == "darwin":
        try:
            for service in ("ServiceSPL", "SPL Monitor"):
                r = subprocess.run(["security", "find-generic-password", "-s", service, "-a", account, "-w"],
                                   capture_output=True, text=True, timeout=5)
                if r.returncode == 0:
                    return r.stdout.strip()
            return ""
        except Exception:
            return ""
    return ""


def secret_set(account, value):
    """Store a secret in the macOS Keychain. Returns False (caller keeps it in the config) when that fails."""
    if sys.platform == "darwin":
        try:
            r = subprocess.run(["security", "add-generic-password", "-U", "-s", "ServiceSPL", "-a", account,
                                "-w", value], capture_output=True, timeout=5)
            return r.returncode == 0 and secret_get(account) == value
        except Exception:
            return False
    return False


def https_context():
    """TLS context with a CA bundle that works inside the packaged app. The python.org Python in the Mac build
    has no system certificates, so without this every HTTPS call fails with CERTIFICATE_VERIFY_FAILED."""
    try:
        import certifi
        return ssl.create_default_context(cafile=certifi.where())
    except Exception:
        pass
    ctx = ssl.create_default_context()
    for path in ("/etc/ssl/cert.pem", "/private/etc/ssl/cert.pem"):     # macOS system bundle
        if os.path.exists(path):
            try:
                ctx.load_verify_locations(cafile=path)
                break
            except Exception:
                pass
    return ctx


def clean_key(text):
    """Planning Center IDs/secrets are hex: drop spaces, line breaks, quotes and labels pasted along with them."""
    t = (text or "").strip().strip('"\'')
    t = re.sub(r"^(application\s*id|app\s*id|client\s*id|secret)\s*[:=]\s*", "", t, flags=re.I)
    return re.sub(r"\s+", "", t)


def pco_error_text(e):
    """Plain-English reason a Planning Center call failed."""
    if isinstance(e, urllib.error.HTTPError):
        if e.code == 401:
            return ("Planning Center rejected the Application ID / Secret (401). Copy both again from the "
                    "Personal Access Token page: the ID goes in the first box, the Secret in the second.")
        if e.code == 403:
            return ("Planning Center accepted the token but this account can't read Services (403). "
                    "Use a login with access to Services.")
        if e.code == 429:
            return "Planning Center is rate-limiting requests (429). Wait a minute and try again."
        return f"Planning Center answered HTTP {e.code} {e.reason}"
    reason = getattr(e, "reason", e)
    if isinstance(reason, ssl.SSLError) or "CERTIFICATE_VERIFY_FAILED" in str(e):
        return ("Couldn't verify Planning Center's security certificate. Check the Mac's date and time, and "
                "that no web filter is intercepting HTTPS.")
    if isinstance(reason, (socket.gaierror, socket.timeout, TimeoutError, ConnectionError, OSError)):
        return f"Couldn't reach Planning Center (no internet or blocked): {reason}"
    return str(e)


class PcoClient:
    """Planning Center Services API (personal access token: application id + secret)."""
    BASE = "https://api.planningcenteronline.com/services/v2"

    def __init__(self, app_id, secret):
        self.auth = "Basic " + base64.b64encode(f"{clean_key(app_id)}:{clean_key(secret)}".encode()).decode()
        self.ctx = https_context()

    def get(self, path, **params):
        url = self.BASE + path + ("?" + urllib.parse.urlencode(params) if params else "")
        req = urllib.request.Request(url, headers={"Authorization": self.auth, "Accept": "application/json",
                                                   "User-Agent": f"ServiceSPL/{APP_VERSION}"})
        with urllib.request.urlopen(req, timeout=10, context=self.ctx) as r:
            return json.load(r)

    def post(self, path, body):
        req = urllib.request.Request(self.BASE + path, data=json.dumps(body).encode(), method="POST",
                                     headers={"Authorization": self.auth, "Accept": "application/json",
                                              "Content-Type": "application/json",
                                              "User-Agent": f"ServiceSPL/{APP_VERSION}"})
        with urllib.request.urlopen(req, timeout=15, context=self.ctx) as r:
            return json.load(r)

    def add_plan_note(self, st, plan, content):
        """Post a note on the plan (Planning Center doesn't let apps attach files to plans, but notes are fine).
        Uses a note category called Sound / Audio / Production if there is one, else the first category."""
        cats = self.get(f"/service_types/{st}/plan_note_categories", per_page=100).get("data", [])
        if not cats:
            raise RuntimeError("this service type has no plan note categories (add one in Planning Center)")
        pick = next((c for w in ("sound", "audio", "production", "tech") for c in cats
                     if w in (c["attributes"].get("name") or "").lower()), cats[0])
        body = {"data": {"type": "PlanNote", "attributes": {"content": content},
                         "relationships": {"plan_note_category": {"data": {"type": "PlanNoteCategory",
                                                                           "id": pick["id"]}}}}}
        self.post(f"/service_types/{st}/plans/{plan}/notes", body)
        return pick["attributes"].get("name") or "notes"

    def service_types(self):
        d = self.get("/service_types", per_page=100)
        return [(x["id"], x["attributes"].get("name") or x["id"]) for x in d.get("data", [])]

    def plans(self, st):
        out = []
        for flt, order, n in (("past", "-sort_date", 5), ("future", "sort_date", 25)):
            d = self.get(f"/service_types/{st}/plans", filter=flt, order=order, per_page=n)
            for x in d.get("data", []):
                a = x["attributes"]
                label = " · ".join(s for s in (a.get("dates") or a.get("short_dates") or "", a.get("title") or "",
                                               a.get("series_title") or "") if s)
                out.append((x["id"], label or x["id"], a.get("sort_date") or ""))
        out.sort(key=lambda p: p[2])
        out = list({p[0]: p for p in out}.values())       # a plan can be in both lists on the day itself
        names = [p[1] for p in out]
        return [(pid, f"{label} · {self.plan_hint(st, pid)}" if names.count(label) > 1 else label, sd_)
                for pid, label, sd_ in out]

    def plan_hint(self, st, plan):
        """Tells apart plans that share a date and title: their service times, plus the plan number
        (the one at the end of the plan's web address)."""
        bits = []
        try:
            for x in self.get(f"/service_types/{st}/plans/{plan}/plan_times", per_page=25).get("data", []):
                a = x["attributes"]
                if a.get("time_type") != "service" or not a.get("starts_at"):
                    continue
                t = datetime.datetime.fromisoformat(a["starts_at"].replace("Z", "+00:00")).astimezone()
                bits.append(" ".join(b for b in (a.get("name"), ampm(t.strftime("%H:%M"))) if b))
        except Exception:
            pass                                          # the number alone still tells them apart
        return " · ".join([", ".join(bits)] * bool(bits) + [f"#{plan}"])

    def live_item(self, st, plan):
        """Current Live item: (item_id, title) or (None, None) when Live isn't running."""
        d = self.get(f"/service_types/{st}/plans/{plan}/live", include="current_item_time,items")
        rel = (d.get("data") or {}).get("relationships", {}).get("current_item_time", {}).get("data")
        if not rel:
            return None, None
        inc = {(x["type"], x["id"]): x for x in d.get("included", [])}
        it = inc.get(("ItemTime", rel["id"]))
        item_ref = (it or {}).get("relationships", {}).get("item", {}).get("data") if it else None
        if not item_ref:
            return rel["id"], "Live item"
        item = inc.get(("Item", item_ref["id"]))
        title = item["attributes"].get("title") if item else None
        if not title:
            try:
                title = self.get(f"/service_types/{st}/plans/{plan}/items/{item_ref['id']}")["data"]["attributes"]["title"]
            except Exception:
                title = "Live item"
        return item_ref["id"], title


def session_summary_text(sess, cfg):
    """A few lines for a Planning Center plan note: overall levels, targets, alarms, markers."""
    s = sess.summary()
    if not s:
        return ""
    t = sess.col("time")
    lines = [f"🔊 {APP_NAME} sound levels · {datetime.datetime.fromtimestamp(t[0]):%H:%M}–"
             f"{datetime.datetime.fromtimestamp(t[-1]):%H:%M} ({hms(s['dur'])})",
             f"LAeq {fmt(s['LAeq']).strip()} · LCeq {fmt(s['LCeq']).strip()} · LAFmax {fmt(s['LAFmax']).strip()} · "
             f"LCpeak {fmt(s['LCpeak']).strip()} · max LAeq 1 min {fmt(s['maxLAeq1m']).strip()}"]
    for ts in sess.target_stats():
        if ts["secs"]:
            n = ts["secs"]
            lines.append(f"🎯 {target_label(ts['target'])}: {100 * ts['inr'] / n:.0f}% in range, "
                         f"{100 * ts['over'] / n:.0f}% over, {100 * ts['under'] / n:.0f}% under")
    kinds = sess.event_kinds + ["event"] * (len(sess.events) - len(sess.event_kinds))
    alarms = [txt for (_, txt), k in zip(sess.events, kinds) if k == "alarm"]
    if alarms:
        lines.append(f"⚠ {len(alarms)} alarm{'s' if len(alarms) != 1 else ''}: " + "; ".join(alarms[:3])
                     + (" …" if len(alarms) > 3 else ""))
    if sess.markers:
        lines.append("◆ " + ", ".join(f"{datetime.datetime.fromtimestamp(mt):%H:%M} {txt}"
                                     for mt, txt in sess.markers[:8]) + (" …" if len(sess.markers) > 8 else ""))
    lines.append(f"Dose OSHA HC {s['doseOSHA']:.0f}% · NIOSH {s['doseNIOSH']:.0f}%. Full PDF report in the "
                 f"{APP_NAME} log / auto-save folder.")
    return "\n".join(lines)


class PcoFollower:
    """Background poller for Services Live. The GUI reads .current and .error."""
    def __init__(self):
        self.client = None
        self.st = self.plan = None
        self.current = (None, None)
        self.error = ""
        self.on = False
        self._stop = threading.Event()
        threading.Thread(target=self._run, daemon=True).start()

    def follow(self, client, st, plan):
        self.client, self.st, self.plan = client, st, plan
        self.current = (None, None)
        self.on = True

    def stop(self):
        self.on = False
        self.current = (None, None)

    def _run(self):
        while not self._stop.wait(3.0):
            if not (self.on and self.client):
                continue
            try:
                self.current = self.client.live_item(self.st, self.plan)
                self.error = ""
            except Exception as e:
                self.error = pco_error_text(e)


def item_stats(sess, t0, t1):
    t = sess.col("time")
    if not len(t):
        return None
    i0, i1 = np.searchsorted(t, t0), np.searchsorted(t, t1)
    if i1 <= i0:
        return None
    return dict(LAeq=energy_mean(sess.col("LAeq1s")[i0:i1]), LCeq=energy_mean(sess.col("LCeq1s")[i0:i1]),
                LAFmax=float(np.nanmax(sess.col("LAFmax1s")[i0:i1])),
                LCpeak=float(np.nanmax(sess.col("LCpeak1s")[i0:i1])), dur=i1 - i0)


def find_onedrive():
    """Best guess at the user's synced OneDrive folder."""
    cands = []
    if sys.platform == "darwin":
        import glob
        cands += sorted(glob.glob(os.path.expanduser("~/Library/CloudStorage/OneDrive*")))
    for k in ("OneDriveCommercial", "OneDriveConsumer", "OneDrive"):
        if os.environ.get(k):
            cands.append(os.environ[k])
    cands.append(os.path.expanduser("~/OneDrive"))
    return next((c for c in cands if os.path.isdir(c)), "")


# ----------------------------------------------------------------- NDI ----

class NDIlib_send_create_t(ctypes.Structure):
    _fields_ = [("p_ndi_name", ctypes.c_char_p), ("p_groups", ctypes.c_char_p),
                ("clock_video", ctypes.c_bool), ("clock_audio", ctypes.c_bool)]


class NDIlib_video_frame_v2_t(ctypes.Structure):
    _fields_ = [("xres", ctypes.c_int), ("yres", ctypes.c_int), ("FourCC", ctypes.c_int),
                ("frame_rate_N", ctypes.c_int), ("frame_rate_D", ctypes.c_int),
                ("picture_aspect_ratio", ctypes.c_float), ("frame_format_type", ctypes.c_int),
                ("timecode", ctypes.c_int64), ("p_data", ctypes.c_void_p),
                ("line_stride_in_bytes", ctypes.c_int), ("p_metadata", ctypes.c_char_p),
                ("timestamp", ctypes.c_int64)]


def ndi_library_candidates(custom=""):
    c = [custom] if custom else []
    for v in ("NDI_RUNTIME_DIR_V6", "NDI_RUNTIME_DIR_V5", "NDI_RUNTIME_DIR_V4"):
        d = os.environ.get(v)
        if d:
            c += [os.path.join(d, n) for n in ("libndi.dylib", "Processing.NDI.Lib.x64.dll", "libndi.so")]
    if sys.platform == "darwin":
        c += ["/usr/local/lib/libndi.dylib", "/opt/homebrew/lib/libndi.dylib",
              "/Library/NDI SDK for Apple/lib/macOS/libndi.dylib",
              "/Library/NDI Advanced SDK for Apple/lib/macOS/libndi_advanced.dylib",
              "/Applications/NDI Video Monitor.app/Contents/Frameworks/libndi.dylib",
              "/Applications/NDI Tools/NDI Video Monitor.app/Contents/Frameworks/libndi.dylib",
              "/Applications/NDI Scan Converter.app/Contents/Frameworks/libndi.dylib"]
    elif sys.platform.startswith("win"):
        for v in ("6", "5"):
            c.append(rf"C:\Program Files\NDI\NDI {v} Runtime\v{v}\Processing.NDI.Lib.x64.dll")
            c.append(rf"C:\Program Files\NDI\NDI {v} Tools\Runtime\Processing.NDI.Lib.x64.dll")
        c.append("Processing.NDI.Lib.x64.dll")
    else:
        c += ["libndi.so.6", "libndi.so.5", "libndi.so"]
    return c


class NdiSender:
    """Sends rendered meter frames as an NDI source, using the installed NDI runtime (no Python package)."""
    FOURCC_BGRA = ord("B") | ord("G") << 8 | ord("R") << 16 | ord("A") << 24

    def __init__(self, name, custom_lib=""):
        self.lib = None
        err = []
        for path in ndi_library_candidates(custom_lib):
            if os.path.isabs(path) and not os.path.exists(path):
                continue
            try:
                self.lib = ctypes.CDLL(path)
                self.path = path
                break
            except OSError as e:
                err.append(f"{path}: {e}")
        if self.lib is None:
            raise RuntimeError("NDI runtime not found. Install the free NDI Tools (ndi.video/tools) "
                               "or point Settings → Integrations → NDI library at libndi.")
        L = self.lib
        L.NDIlib_initialize.restype = ctypes.c_bool
        L.NDIlib_send_create.restype = ctypes.c_void_p
        L.NDIlib_send_create.argtypes = [ctypes.POINTER(NDIlib_send_create_t)]
        L.NDIlib_send_send_video_v2.argtypes = [ctypes.c_void_p, ctypes.POINTER(NDIlib_video_frame_v2_t)]
        L.NDIlib_send_destroy.argtypes = [ctypes.c_void_p]
        if not L.NDIlib_initialize():
            raise RuntimeError("NDI could not start on this computer (CPU not supported?).")
        self._name = name.encode()
        cs = NDIlib_send_create_t(self._name, None, False, False)
        self.inst = L.NDIlib_send_create(ctypes.byref(cs))
        if not self.inst:
            raise RuntimeError("Could not create the NDI sender.")

    def send(self, img, fps=30):
        img = img.convertToFormat(QtGui.QImage.Format_ARGB32)   # BGRA in memory on little-endian CPUs
        w, h = img.width(), img.height()
        ptr = img.constBits()
        buf = (ctypes.c_char * img.sizeInBytes()).from_buffer_copy(bytes(ptr))
        fr = NDIlib_video_frame_v2_t(w, h, self.FOURCC_BGRA, fps * 1000, 1000, w / h, 1, 2 ** 63 - 1,
                                     ctypes.cast(buf, ctypes.c_void_p), img.bytesPerLine(), None, 0)
        self.lib.NDIlib_send_send_video_v2(self.inst, ctypes.byref(fr))

    def close(self):
        if self.lib and getattr(self, "inst", None):
            self.lib.NDIlib_send_destroy(self.inst)
            self.inst = None


_THUMB_RENDER = {}


def paint_meter_card(p, r, d, transparent=False):
    """The 'just the SPL meter' graphic used for NDI: thumb, big number, label line and a level bar."""
    r = QtCore.QRectF(r)
    p.save()
    p.setRenderHint(QtGui.QPainter.Antialiasing)
    p.setCompositionMode(QtGui.QPainter.CompositionMode_Source)
    p.fillRect(r, QtGui.QColor(0, 0, 0, 0) if transparent else QtGui.QColor("#121417"))
    p.setCompositionMode(QtGui.QPainter.CompositionMode_SourceOver)
    if transparent:
        p.setBrush(QtGui.QColor(18, 20, 23, 200)); p.setPen(QtCore.Qt.NoPen)
        p.drawRoundedRect(r.adjusted(r.width() * 0.03, r.height() * 0.08, -r.width() * 0.03, -r.height() * 0.08),
                          r.height() * 0.06, r.height() * 0.06)
    H = r.height()
    pad = H * 0.12
    ts = H * 0.5
    st = d.get("state", "off")
    if st not in _THUMB_RENDER:
        _THUMB_RENDER[st] = QtSvg.QSvgRenderer(QtCore.QByteArray(meter_svg(st).encode()))
    _THUMB_RENDER[st].render(p, QtCore.QRectF(r.left() + pad, r.top() + (H - ts) / 2 - H * 0.05, ts, ts))
    f = QtGui.QFont("Menlo"); f.setStyleHint(QtGui.QFont.Monospace); f.setBold(True); f.setPixelSize(int(H * 0.42))
    p.setFont(f); p.setPen(QtGui.QColor(d.get("color", "#e8e8e8")))
    num = QtCore.QRectF(r.left() + pad + ts, r.top() + H * 0.12, r.width() - 2 * pad - ts, H * 0.5)
    p.drawText(num, QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter, d.get("level", "--.-"))
    f2 = QtGui.QFont("Helvetica"); f2.setPixelSize(int(H * 0.06)); p.setFont(f2)
    p.setPen(QtGui.QColor("#c9ced6"))
    sub_r = QtCore.QRectF(num.left(), num.bottom(), num.width(), H * 0.1)
    sub = QtGui.QFontMetrics(f2).elidedText(d.get("sub", ""), QtCore.Qt.ElideRight, int(sub_r.width()))
    p.drawText(sub_r, QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter, sub)
    br = QtCore.QRectF(num.left(), r.top() + H * 0.76, num.width(), H * 0.06)
    p.setPen(QtCore.Qt.NoPen); p.setBrush(QtGui.QColor("#0c0d0f")); p.drawRoundedRect(br, 4, 4)
    try:
        lv = float(d.get("level"))
    except (TypeError, ValueError):
        lv = 30.0
    frac = min(max((lv - 40) / 80, 0), 1)
    p.setBrush(QtGui.QColor(d.get("color", "#3ddc84")))
    p.drawRoundedRect(QtCore.QRectF(br.left(), br.top(), br.width() * frac, br.height()), 4, 4)
    if d.get("rec"):              # logging: a red "● REC" pill in the top-right corner
        f3 = QtGui.QFont("Helvetica"); f3.setBold(True); f3.setPixelSize(max(10, int(H * 0.07))); p.setFont(f3)
        txt = "● REC"
        tw = QtGui.QFontMetricsF(f3).horizontalAdvance(txt) + H * 0.05
        pill = QtCore.QRectF(r.right() - pad * 0.6 - tw, r.top() + H * 0.04, tw, H * 0.1)
        p.setPen(QtCore.Qt.NoPen); p.setBrush(QtGui.QColor("#d42a2a")); p.drawRoundedRect(pill, pill.height() / 2,
                                                                                         pill.height() / 2)
        p.setPen(QtGui.QColor("#ffffff")); p.drawText(pill, QtCore.Qt.AlignCenter, txt)
    p.restore()


# ---------------------------------------------------- schedule + guide ----

DAYS = ["Mon", "Tue", "Wed", "Thu", "Fri", "Sat", "Sun"]


def schedule_window(entry, now):
    """True when 'now' falls inside this schedule entry."""
    if not entry.get("on", True):
        return False
    try:
        h0, m0 = map(int, entry["start"].split(":"))
        h1, m1 = map(int, entry["stop"].split(":"))
    except (KeyError, ValueError):
        return False
    if entry.get("date"):
        if now.strftime("%Y-%m-%d") != entry["date"]:
            return False
    elif now.weekday() not in entry.get("days", []):
        return False
    a, b, x = h0 * 60 + m0, h1 * 60 + m1, now.hour * 60 + now.minute
    return a <= x < b if a < b else False


def windows_overlap(a, b):
    """True when two schedule entries would both want to log at the same moment."""
    if not (a.get("on", True) and b.get("on", True)):
        return False
    if not (a["start"] < b["stop"] and b["start"] < a["stop"]):
        return False
    if a.get("date") and b.get("date"):
        return a["date"] == b["date"]
    for one, other in ((a, b), (b, a)):
        if one.get("date"):
            try:
                return datetime.date.fromisoformat(one["date"]).weekday() in other.get("days", [])
            except ValueError:
                return False
    return bool(set(a.get("days", [])) & set(b.get("days", [])))


def plan_date(label):
    """'December 24, 2026 · Chapel' -> '2026-12-24'; '' when the plan covers several days or has no date."""
    try:
        return datetime.datetime.strptime(label.split(" · ")[0].strip(), "%B %d, %Y").strftime("%Y-%m-%d")
    except ValueError:
        return ""


class PlanCombo(QtWidgets.QComboBox):
    """Plan drop-down of a schedule row. Asks for the folder's plans the first time it is opened."""
    AUTO = "Upcoming plan (automatic)"

    def __init__(self, load):
        super().__init__()
        self.load = load                 # fills the list
        self.addItem(self.AUTO, None)

    def set_plans(self, plans):
        """Fill with (id, label); keeps the current pick, even if it isn't in the new list."""
        cur, text = self.currentData(), self.currentText()
        self.blockSignals(True)
        self.clear()
        self.addItem(self.AUTO, None)
        for pid, label in plans:
            self.addItem(label, pid)
        if cur and self.findData(cur) < 0:
            self.addItem(text, cur)
        self.setCurrentIndex(max(0, self.findData(cur)))
        self.blockSignals(False)

    def showPopup(self):
        self.load()
        super().showPopup()


class ScheduleDialog(QtWidgets.QDialog):
    """Edit recurring (weekly) or one-off logging windows."""
    DAY_LETTERS = ["M", "T", "W", "T", "F", "S", "S"]

    def __init__(self, cfg, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Logging schedule")
        self.setMinimumWidth(1240)
        self.setMinimumHeight(320)
        self.cfg = cfg
        v = QtWidgets.QVBoxLayout(self)
        intro = QtWidgets.QLabel("Logging starts and stops by itself inside these windows. The meter starts "
                                 "automatically if it isn't running. Leave Date empty to repeat every week.")
        intro.setWordWrap(True)
        v.addWidget(intro)
        self.table = QtWidgets.QTableWidget(0, 9)
        self.table.setHorizontalHeaderLabels(["On", "Service name", "Planning Center folder + plan", "Days",
                                              "Date (one-off)", "Start", "Stop", "New session\n+ report", ""])
        # Planning Center service types (folders), from the Planning Center panel once it's connected
        pco = getattr(parent, "pco_panel", None)
        self.folders = [(pco.st.itemData(i), pco.st.itemText(i)) for i in range(pco.st.count())] if pco else []
        self.client = pco.client if pco else None
        self.plans = {}                  # folder id -> [(plan id, label)], fetched once per opening
        hh = self.table.horizontalHeader()
        hh.setSectionResizeMode(QtWidgets.QHeaderView.ResizeToContents)
        hh.setSectionResizeMode(1, QtWidgets.QHeaderView.Stretch)
        self.table.verticalHeader().setVisible(False)
        self.table.setSelectionMode(QtWidgets.QAbstractItemView.NoSelection)
        v.addWidget(self.table, 1)
        self.note = QtWidgets.QLabel(""); self.note.setWordWrap(True); self.note.hide()
        self.note.setStyleSheet(f"color:{T['yellow']};")
        v.addWidget(self.note)
        b = QtWidgets.QHBoxLayout()
        add = QtWidgets.QPushButton("+ Add window"); add.clicked.connect(lambda: self.add_row({}))
        b.addWidget(add); b.addStretch()
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok | QtWidgets.QDialogButtonBox.Cancel)
        bb.accepted.connect(self.accept); bb.rejected.connect(self.reject)
        b.addWidget(bb)
        v.addLayout(b)
        for e in cfg["schedule"]:
            self.add_row(e)

    @staticmethod
    def _centered(w):
        box = QtWidgets.QWidget()
        h = QtWidgets.QHBoxLayout(box); h.setContentsMargins(6, 0, 6, 0)
        h.addWidget(w, 0, QtCore.Qt.AlignCenter)
        box.inner = w
        return box

    def add_row(self, e):
        r = self.table.rowCount()
        self.table.insertRow(r)
        on = QtWidgets.QCheckBox(); on.setChecked(e.get("on", True))
        self.table.setCellWidget(r, 0, self._centered(on))
        name = QtWidgets.QLineEdit(e.get("name", "")); name.setPlaceholderText("e.g. Classic Service")
        name.setMinimumWidth(140)
        name.setToolTip("Names the session: the Date / Service box becomes \"11.29.2026 Classic Service\" and the "
                        "log CSV, PDF report and session CSV file names end with it")
        self.table.setCellWidget(r, 1, name)
        fold = QtWidgets.QComboBox()
        fold.addItem("—", None)
        for fid, fname in self.folders:
            fold.addItem(fname, fid)
        if e.get("pco_st") and fold.findData(e["pco_st"]) < 0:     # saved, but Planning Center isn't connected now
            fold.addItem(e.get("pco_st_name") or e["pco_st"], e["pco_st"])
        fold.setCurrentIndex(max(0, fold.findData(e.get("pco_st"))))
        fold.setToolTip("When this window starts, follow a plan from this Planning Center folder Live. "
                        + ("" if self.folders else "Connect Planning Center in its panel to list your folders."))
        plan = PlanCombo(lambda: self.load_plans(fold, plan))
        plan.setToolTip("Upcoming plan: today's plan, or the next one, is picked when the window starts.\n"
                        "Or choose one exact plan, e.g. when two services share a day and a folder.")
        plan.setSizeAdjustPolicy(QtWidgets.QComboBox.AdjustToMinimumContentsLengthWithIcon)
        plan.setMinimumContentsLength(22)
        if e.get("pco_st") and e.get("pco_plan"):
            plan.addItem(e.get("pco_plan_label") or f"#{e['pco_plan']}", e["pco_plan"])
            plan.setCurrentIndex(1)
        plan.setEnabled(bool(fold.currentData()))

        def folder_changed():
            plan.setCurrentIndex(0)       # a plan belongs to one folder
            plan.set_plans([])
            plan.setEnabled(bool(fold.currentData()))
        fold.currentIndexChanged.connect(folder_changed)
        cell = QtWidgets.QWidget(); cv = QtWidgets.QVBoxLayout(cell)
        cv.setContentsMargins(4, 4, 4, 4); cv.setSpacing(4)
        cv.addWidget(fold); cv.addWidget(plan)
        cell.fold, cell.plan = fold, plan
        self.table.setCellWidget(r, 2, cell)
        days = QtWidgets.QWidget(); h = QtWidgets.QHBoxLayout(days); h.setContentsMargins(4, 2, 4, 2); h.setSpacing(3)
        sel = e.get("days", [6])
        days.buttons = []
        for i, letter in enumerate(self.DAY_LETTERS):
            btn = QtWidgets.QToolButton(); btn.setText(letter); btn.setCheckable(True); btn.setChecked(i in sel)
            btn.setToolTip(DAYS[i]); btn.setFixedSize(28, 28)
            btn.setStyleSheet(f"QToolButton {{ border:1px solid {T['btn_border']}; border-radius:14px; "
                              f"background:{T['btn']}; color:{T['fg']}; font-weight:600; padding:0; }}"
                              f"QToolButton:checked {{ background:{T['accent']}; border-color:{T['accent']}; "
                              "color:#ffffff; }")
            h.addWidget(btn); days.buttons.append(btn)
        self.table.setCellWidget(r, 3, days)
        date = QtWidgets.QLineEdit(e.get("date", "")); date.setPlaceholderText("YYYY-MM-DD")
        self.table.setCellWidget(r, 4, date)
        plan.currentIndexChanged.connect(lambda _=0: self.plan_picked(plan, date))
        for c, key, dflt in ((5, "start", "09:00"), (6, "stop", "12:30")):
            te = QtWidgets.QTimeEdit(QtCore.QTime.fromString(e.get(key, dflt), "HH:mm"))
            te.setDisplayFormat("h:mm AP")
            te.setMinimumWidth(110)
            self.table.setCellWidget(r, c, te)
        rep = QtWidgets.QCheckBox(); rep.setChecked(e.get("report", True))
        self.table.setCellWidget(r, 7, self._centered(rep))
        trash = QtWidgets.QToolButton(); trash.setText("🗑"); trash.setToolTip("Remove this schedule item")
        trash.setAutoRaise(True); trash.setCursor(QtCore.Qt.PointingHandCursor)
        trash.setStyleSheet("QToolButton { font-size:14pt; padding:2px 6px; }"
                            f"QToolButton:hover {{ background:{T['red']}; border-radius:6px; }}")
        trash.clicked.connect(lambda _=False, w=trash: self.remove_row_of(w))
        self.table.setCellWidget(r, 8, self._centered(trash))
        self.table.resizeRowsToContents()
        self.table.resizeColumnsToContents()

    def say(self, text):
        self.note.setText(text)
        self.note.setVisible(bool(text))

    def load_plans(self, fold, plan):
        """List the folder's plans from yesterday on (called when a plan drop-down is opened)."""
        st = fold.currentData()
        if not st:
            return
        if st not in self.plans:
            if self.client is None:
                self.say("Connect Planning Center in its panel to list this folder's plans.")
                return
            QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.WaitCursor)
            try:
                since = (datetime.date.today() - datetime.timedelta(days=1)).isoformat()
                self.plans[st] = [(pid, label) for pid, label, sd_ in self.client.plans(st) if sd_[:10] >= since]
                self.say("" if self.plans[st] else "That folder has no upcoming plans.")
            except Exception as ex:
                self.say(f"Couldn't load the plans: {pco_error_text(ex)}")
                return
            finally:
                QtWidgets.QApplication.restoreOverrideCursor()
        plan.set_plans(self.plans[st])

    def plan_picked(self, plan, date):
        """One exact plan means one exact day: fill in the one-off date."""
        if not plan.currentData():
            return
        d = plan_date(plan.currentText())
        if d:
            date.setText(d)
        self.say("" if d else "Type the one-off date for that plan (it has no single date in Planning Center).")

    def accept(self):
        rows = self.entries()
        for e in rows:
            if e["on"] and e["pco_plan"] and not e["date"]:
                self.say(f"“{e['pco_plan_label']}” is one exact plan, so it needs a one-off date.")
                return
        for i, a in enumerate(rows):
            for b in rows[i + 1:]:
                if windows_overlap(a, b):
                    na, nb = (x["name"] or x["pco_plan_label"] or x["pco_st_name"] or "Unnamed window" for x in (a, b))
                    if not ask_yes(self, "Two windows overlap",
                                   f"“{na}” and “{nb}” overlap. ServiceSPL logs one service at a time, so only the "
                                   "one higher in the list runs while they overlap.\n\nFor two rooms at once, "
                                   "run ServiceSPL on a computer in each room.\n\nSave anyway?"):
                        return
        super().accept()

    def remove_row_of(self, w):
        for r in range(self.table.rowCount()):
            cell = self.table.cellWidget(r, 8)
            if cell is not None and cell.inner is w:
                self.table.removeRow(r)
                return

    def apply(self):
        self.cfg["schedule"] = self.entries()

    def entries(self):
        out = []
        for r in range(self.table.rowCount()):
            days = [i for i, b in enumerate(self.table.cellWidget(r, 3).buttons) if b.isChecked()]
            fold, plan = self.table.cellWidget(r, 2).fold, self.table.cellWidget(r, 2).plan
            out.append(dict(on=self.table.cellWidget(r, 0).inner.isChecked(), days=days,
                            name=self.table.cellWidget(r, 1).text().strip(),
                            pco_st=fold.currentData(),
                            pco_st_name=fold.currentText() if fold.currentData() else "",
                            pco_plan=plan.currentData(),
                            pco_plan_label=plan.currentText() if plan.currentData() else "",
                            date=self.table.cellWidget(r, 4).text().strip(),
                            start=self.table.cellWidget(r, 5).time().toString("HH:mm"),
                            stop=self.table.cellWidget(r, 6).time().toString("HH:mm"),
                            report=self.table.cellWidget(r, 7).inner.isChecked()))
        return out


def ampm(hhmm):
    """'13:30' -> '1:30 PM' (schedule times are stored as 24-hour strings)."""
    try:
        h, m = map(int, hhmm.split(":"))
    except (ValueError, AttributeError):
        return hhmm
    return f"{(h % 12) or 12}:{m:02d} {'AM' if h < 12 else 'PM'}"


EQ_TARGETS = {
    "Flat": lambda f: np.zeros_like(f),
    "Live / worship house curve": lambda f: 6 * np.clip((np.log10(200) - np.log10(f)) / (np.log10(200) - np.log10(40)), 0, 1)
                                        - np.where(f > 1000, np.log2(np.maximum(f, 1000) / 1000), 0),
    "Cinema X-curve (SMPTE ST 202)": lambda f: -3 * np.log2(np.maximum(f, 2000) / 2000),
    "X-curve, small room (from 4 kHz)": lambda f: -1.5 * np.log2(np.maximum(f, 4000) / 4000),
    "Hi-fi / studio (gentle tilt)": lambda f: 4 * np.clip((np.log10(120) - np.log10(f)) / (np.log10(120) - np.log10(30)), 0, 1)
                                          - 0.5 * np.log2(f / 1000),
}


def eq_suggestions(fc, labels, measured, target, lo_hz=40, hi_hz=16000, tol=2.0, max_boost=3.0):
    """Compare a measured 1/3-octave response with a target curve (aligned on 250 Hz - 4 kHz)
    and return (normalized deviation, [suggestion strings])."""
    fc = np.asarray(fc)
    ref = (fc >= 250) & (fc <= 4000)
    dev = measured - target
    dev = dev - np.mean(dev[ref]) if ref.any() else dev
    tips = []
    for f, lab, dv in zip(fc, labels, dev):
        if f < lo_hz or f > hi_hz or abs(dv) < tol:
            continue
        if dv > 0:
            tips.append(f"Cut {lab} Hz by {dv:.1f} dB (bell, Q ≈ 4.3)")
        elif dv < -6:
            tips.append(f"{lab} Hz is {-dv:.1f} dB low: likely a room null. Move the speaker or sub, don't boost it")
        else:
            tips.append(f"Boost {lab} Hz by {min(-dv, max_boost):.1f} dB (bell, Q ≈ 4.3)"
                        + (" (capped, boosts eat headroom)" if -dv > max_boost else ""))
    return dev, tips


# ======================================================================================================
# Room acoustics maths: impulse response from periodic pink noise, RT60 (T20 / T30), STI, room modes,
# parametric-EQ suggestions, comb-filter / echo check, two-speaker alignment (delay + polarity)
# ======================================================================================================
ROOM_BANDS = [63, 125, 250, 500, 1000, 2000, 4000, 8000]          # octave bands for RT60 / STI
ROOM_BAND_LABELS = ["63", "125", "250", "500", "1k", "2k", "4k", "8k"]
SOUND_SPEED = 343.0                                                  # m/s at about 20 °C
FT_PER_M = 3.28084
ROOM_P_ROOM = 2 ** 18          # noise period for a room capture (5.5 s at 48 kHz: long enough for the reverb tail)
ROOM_P_PHASE = 2 ** 16         # noise period for the A / B / both alignment capture (1.4 s at 48 kHz)

# Rough targets for the mid-frequency (500 Hz - 1 kHz) reverb time, by the way the room is used
RT_STYLES = {
    "Contemporary worship (band, IEMs)": (0.8, 1.4),
    "Blended (band + choir / piano)": (1.1, 1.7),
    "Traditional (choir, organ, hymns)": (1.5, 2.5),
    "Speech / lecture / meeting room": (0.5, 1.0),
    "Theater / cinema": (0.4, 0.9),
}


def octave_sos(fs, fc, frac=1):
    """IEC 61260 style 1/frac-octave band-pass (6th-order Butterworth) around the exact base-10 centre."""
    G = 10 ** 0.3
    x = round(frac * math.log(fc / 1000) / math.log(G))
    f0 = 1000 * G ** (x / frac)
    lo, hi = f0 * G ** (-1 / (2 * frac)), min(f0 * G ** (1 / (2 * frac)), 0.48 * fs)
    return signal.butter(3, [lo, hi], btype="bandpass", fs=fs, output="sos")


def band_filter(x, fs, fc):
    """Octave-band filter run backwards in time, so the filter's own ringing doesn't lengthen the decay."""
    return signal.sosfilt(octave_sos(fs, fc), np.asarray(x, float)[::-1])[::-1]


def decay_fit(curve_db, rate, top, bottom):
    """Least-squares line through a decay curve (dB, 0 at the start) between `top` and `bottom` dB.
    Returns (RT60 seconds, correlation) or None if the curve never got that low."""
    below_top = np.nonzero(curve_db <= top)[0]
    below_bot = np.nonzero(curve_db <= bottom)[0]
    if not len(below_top) or not len(below_bot) or below_bot[0] - below_top[0] < 3:
        return None
    i0, i1 = below_top[0], below_bot[0]
    t = np.arange(i0, i1 + 1) / rate
    y = curve_db[i0:i1 + 1]
    slope, _ = np.polyfit(t, y, 1)
    if slope >= -1e-3:
        return None
    r = abs(np.corrcoef(t, y)[0, 1])
    return -60.0 / slope, r


def schroeder(e, fs, win=0.005):
    """Backward-integrated decay curve of an energy signal (one band of an impulse response), with the
    background noise found and taken out (a simplified Lundeby method, ISO 3382-1 Annex). Returns
    (curve_db at `rate` Hz starting at the impulse peak, rate, INR in dB, noise-free length used in s)."""
    n = max(1, int(fs * win))
    m = len(e) // n
    if m < 20:
        return None
    env = e[:m * n].reshape(m, n).mean(axis=1)
    pk = int(np.argmax(env))
    tail = env[pk:]
    if len(tail) < 20:
        return None
    noise = float(np.mean(tail[-max(4, len(tail) // 10):]))
    peak = float(tail[0])
    inr = 10 * math.log10(max(peak, 1e-30) / max(noise, 1e-30))
    # where the decay meets the noise (5 dB above it): integrate only up to there
    sm = np.convolve(tail, np.ones(4) / 4, mode="same")
    hit = np.nonzero(sm <= noise * 10 ** 0.5)[0]
    tc = int(hit[0]) if len(hit) else len(tail) - 1
    tc = max(tc, 8)
    clean = np.clip(tail[:tc] - noise, 0, None)
    # energy of the tail after the truncation point, assuming it keeps decaying at the same rate
    db = 10 * np.log10(np.maximum(clean, 1e-30) / max(clean[0], 1e-30))
    tail_e = 0.0
    seg = np.nonzero((db <= -5) & (db >= db[-1] + 5))[0] if tc > 8 else []
    if len(seg) > 3:
        k = np.polyfit(seg / (fs / n), db[seg], 1)[0] * math.log(10) / 10     # nepers per second (negative)
        if k < 0:
            tail_e = clean[-1] * (-1 / (k / (fs / n)))
    cum = np.cumsum(clean[::-1])[::-1] + tail_e
    curve = 10 * np.log10(np.maximum(cum, 1e-30) / cum[0])
    return curve, fs / n, inr, tc * n / fs


def rt_from_ir(h, fs, bands=ROOM_BANDS):
    """Reverb time per octave band from an impulse response. Returns {fc: dict(t20, t30, edt, inr, rt, q)}.
    q: 'good' (T30, 45 dB+ range), 'ok' (T20, 35 dB+), 'rough' (T20 with 25-35 dB of range), 'none'."""
    out = {}
    for fc in bands:
        if fc * 1.41 >= fs / 2:
            continue
        y = band_filter(h, fs, fc)
        s = schroeder(y * y, fs)
        if s is None:
            out[fc] = dict(t20=None, t30=None, edt=None, inr=0, rt=None, q="none")
            continue
        curve, rate, inr, _ = s
        t20 = decay_fit(curve, rate, -5, -25)
        t30 = decay_fit(curve, rate, -5, -35)
        edt = decay_fit(curve, rate, 0, -10)
        d = dict(t20=t20[0] if t20 else None, t30=t30[0] if t30 else None, edt=edt[0] if edt else None,
                 inr=inr)
        if d["t30"] and inr >= 45:
            d["rt"], d["q"] = d["t30"], "good"
        elif d["t20"] and inr >= 35:
            d["rt"], d["q"] = d["t20"], "ok"
        elif d["t20"] and inr >= 25:
            d["rt"], d["q"] = d["t20"], "rough"
        else:
            d["rt"], d["q"] = None, "none"
        out[fc] = d
    return out


def combine_rt(results):
    """Average several rt_from_ir() results band by band (only the usable ones)."""
    out = {}
    for fc in ROOM_BANDS:
        vals = [r[fc] for r in results if fc in r and r[fc].get("rt")]
        if not vals:
            out[fc] = dict(rt=None, t20=None, t30=None, q="none", n=0)
            continue
        qs = [v["q"] for v in vals]
        q = "good" if "good" in qs else "ok" if "ok" in qs else "rough"

        def avg(k):
            xs = [v[k] for v in vals if v.get(k)]
            return float(np.mean(xs)) if xs else None
        out[fc] = dict(rt=avg("rt"), t20=avg("t20"), t30=avg("t30"), edt=avg("edt"),
                       inr=float(np.mean([v["inr"] for v in vals])), q=q, n=len(vals))
    return out


def mid_rt(rt):
    vals = [rt[f]["rt"] for f in (500, 1000) if f in rt and rt[f].get("rt")]
    return float(np.mean(vals)) if vals else None


def rt_verdict(rt, style):
    """Plain-language reading of a set of RT60 results. Returns a list of (icon, text)."""
    lines = []
    m = mid_rt(rt)
    if m is None:
        return [("⚠", "Not enough clean decay to measure. Make it louder (or the room quieter) and try again.")]
    lo, hi = RT_STYLES.get(style, (0.8, 1.4))
    if m < 0.5:
        feel = "very dry (like a living room or studio)"
    elif m < 1.0:
        feel = "dry: speech is clear and the band sounds tight"
    elif m < 1.5:
        feel = "moderate: a good all-rounder"
    elif m < 2.2:
        feel = "live: lovely for singing and choirs, harder for speech and drums"
    elif m < 3.5:
        feel = "very live: big traditional-church sound, speech needs care"
    else:
        feel = "cathedral-like"
    lines.append(("ℹ", f"Mid-range reverb time is {m:.2f} s. That's {feel}."))
    if m < lo:
        lines.append(("✓" if m >= lo * 0.8 else "ℹ",
                      f"For {style.split(' (')[0].lower()} the usual range is {lo:.1f}-{hi:.1f} s, so the room is on "
                      "the dry side. Congregational singing may feel thin; that's easy to add with a little "
                      "reverb in the mix, but hard to take away."))
    elif m > hi:
        lines.append(("⚠", f"For {style.split(' (')[0].lower()} the usual range is {lo:.1f}-{hi:.1f} s, so the room is "
                           "livelier than ideal. Expect words to blur and the band to wash out. Absorption (panels, "
                           "curtains, carpet, seat cushions) on the back wall and ceiling helps most; point the "
                           "speakers at the people, not the walls."))
    else:
        lines.append(("✓", f"Right in the usual {lo:.1f}-{hi:.1f} s range for {style.split(' (')[0].lower()}."))
    bass = [rt[f]["rt"] for f in (125, 250) if f in rt and rt[f].get("rt")]
    if bass:
        br = float(np.mean(bass)) / m
        if br > 1.3:
            lines.append(("⚠", f"Bass hangs around {br:.1f}× longer than the mids. Kick and bass guitar will sound "
                               "boomy and smeared. Bass traps in the corners help; in the mix, high-pass "
                               "everything that doesn't need lows and keep the subs in check."))
        elif br < 0.85:
            lines.append(("ℹ", "Bass dies away faster than the mids, so the room may feel a little thin or cold."))
        else:
            lines.append(("✓", "Bass and mids decay at a similar rate. Nicely balanced."))
    hi_rt = rt.get(4000, {}).get("rt")
    if hi_rt and hi_rt < 0.6 * m:
        lines.append(("ℹ", "The top end dies quickly (lots of soft surfaces, or a big room). Normal, but don't "
                           "over-brighten the mix to make up for it."))
    rough = [ROOM_BAND_LABELS[ROOM_BANDS.index(f)] for f, d in rt.items() if d.get("q") in ("rough", "none")]
    if rough:
        lines.append(("⚠", f"Low confidence in {', '.join(rough)} Hz: the decay didn't stand far enough above the "
                           "background noise there. Turn the noise up, turn the HVAC off, and measure again."))
    return lines


# ---------- impulse response from periodic pink noise
def pink_period(fs, n, rms_dbfs, seed=11):
    """One period of full-band pink noise, exactly n samples long (loops seamlessly)."""
    return make_pink(fs, 10, min(21000, fs * 0.46), rms_dbfs, seconds=n / fs, seed=seed)


def periodic_ir(y, ref, starts, fs=48000):
    """Impulse response from a recording of periodic noise: for each window start (one whole period each),
    divide its spectrum by the reference's and average. The result is circularly shifted by the same
    (unknown) latency for every window, so arrival times between windows of one recording compare exactly."""
    P = len(ref)
    X = np.fft.rfft(ref)
    mag = np.abs(X)
    keep = mag > mag.max() * 1e-3
    # smooth 22 Hz - 18 kHz band limits: hard spectral edges would ring for seconds and look like reverb
    f = np.arange(len(X)) / len(X)                # 0 .. 1 = 0 .. fs/2
    fn = 22.0 / (fs / 2), 18000.0 / (fs / 2)
    taper = (f / fn[0]) ** 8 / (1 + (f / fn[0]) ** 8) / (1 + (f / fn[1]) ** 8)
    acc = np.zeros(len(X), complex)
    k = 0
    for s in starts:
        seg = y[s:s + P]
        if len(seg) < P:
            continue
        Y = np.fft.rfft(seg)
        acc += np.where(keep, Y / np.where(keep, X, 1), 0) * taper
        k += 1
    if not k:
        return None
    return np.fft.irfft(acc / k, P)


def find_onset(y, fs, lead_s):
    """Where the noise starts in a recording that begins with `lead_s` seconds of silence (to ~5 ms).
    Only needs to land inside the first (settling) period: any error just rotates the impulse response."""
    n = max(1, int(fs * 0.005))
    m = len(y) // n
    if m < 50:
        return int(lead_s * fs)
    env = 10 * np.log10(np.maximum((y[:m * n] ** 2).reshape(m, n).mean(axis=1), 1e-30))
    quiet = np.percentile(env[: max(4, int(lead_s * 0.8 * fs / n))], 20)
    loud = np.percentile(env, 90)
    thr = quiet + 0.5 * (loud - quiet)
    k = 40                                            # must stay above the threshold for 0.2 s (not a cough)
    above = env > thr
    run = np.convolve(above.astype(int), np.ones(k, int), mode="valid")
    hits = np.nonzero(run == k)[0]
    return int(hits[0] * n) if len(hits) else int(lead_s * fs)


def roll_to_peak(h, fs, pre=0.01, ref_peak=None):
    """Rotate a circular impulse response so its main arrival sits `pre` seconds in."""
    pk = int(np.argmax(np.abs(h))) if ref_peak is None else ref_peak
    return np.roll(h, int(pre * fs) - pk), pk


def band_levels(x, fs, offset, bands=ROOM_BANDS):
    """Octave-band Leq (dB SPL) of a recording."""
    out = {}
    for fc in bands:
        if fc * 1.41 >= fs / 2:
            continue
        y = signal.sosfilt(octave_sos(fs, fc), x)
        out[fc] = 10 * math.log10(max(float(np.mean(y * y)), 1e-20)) + offset
    return out


def weighted_leq(x, fs, offset, kind="A"):
    sos = weighting_sos(kind, fs)
    y = x if sos is None else signal.sosfilt(sos, x)
    return 10 * math.log10(max(float(np.mean(y * y)), 1e-20)) + offset


# ---------- frequency response, smoothing
def log_grid(lo=20.0, hi=20000.0, per_oct=48):
    return lo * 2 ** (np.arange(int(per_oct * math.log2(hi / lo)) + 1) / per_oct)


def smooth_response(h, fs, frac=6, grid=None):
    """Magnitude (dB) of an impulse response on a log grid, 1/frac-octave power smoothing."""
    grid = log_grid() if grid is None else grid
    H = np.fft.rfft(h)
    f = np.fft.rfftfreq(len(h), 1 / fs)
    pw = np.abs(H) ** 2
    cs = np.concatenate([[0], np.cumsum(pw)])
    lo = np.searchsorted(f, grid * 2 ** (-0.5 / frac))
    hi = np.maximum(np.searchsorted(f, grid * 2 ** (0.5 / frac)), lo + 1)
    hi = np.minimum(hi, len(pw))
    lo = np.minimum(lo, hi - 1)
    p = (cs[hi] - cs[lo]) / (hi - lo)
    return 10 * np.log10(np.maximum(p, 1e-30))


def norm_response(db, grid, lo=500, hi=2000):
    sel = (grid >= lo) & (grid <= hi)
    return db - (np.mean(db[sel]) if sel.any() else 0)


# ---------- parametric EQ suggestions
def peq_db(grid, f0, gain, q, fs=48000):
    """Magnitude (dB) of an RBJ peaking (bell) filter on `grid`."""
    A = 10 ** (gain / 40)
    w0 = 2 * math.pi * f0 / fs
    al = math.sin(w0) / (2 * q)
    b = [1 + al * A, -2 * math.cos(w0), 1 - al * A]
    a = [1 + al / A, -2 * math.cos(w0), 1 - al / A]
    _, H = signal.freqz(b, a, worN=np.asarray(grid, float), fs=fs)
    return 20 * np.log10(np.maximum(np.abs(H), 1e-12))


def fit_peq(grid, resp, target, lo=40, hi=16000, max_filters=8, max_boost=3.0, max_cut=12.0, tol=1.5,
            q_range=(0.7, 10.0)):
    """Greedy parametric-EQ fit of `resp` (dB) to `target` (dB) on a log grid. Cuts first: peaks are what EQ
    fixes well; deep narrow dips are usually room cancellations and are left alone (and listed).
    Returns (filters [dict(f, gain, q, why)], corrected response, dips [(f, depth)])."""
    grid = np.asarray(grid, float)
    sel = (grid >= lo) & (grid <= hi)
    ref = (grid >= 500) & (grid <= 2000)
    resid = resp - target
    resid = resid - np.mean(resid[ref])
    filters, eq = [], np.zeros_like(grid)
    per_oct = 1 / math.log2(grid[1] / grid[0])
    for _ in range(max_filters):
        r = resid + eq
        rs = np.where(sel, r, 0)
        i = int(np.argmax(np.abs(rs)))
        v = rs[i]
        if abs(v) < tol:
            break
        # width of the bump: where it falls to half its height
        half = v / 2
        a = i
        while a > 0 and sel[a - 1] and (r[a - 1] > half if v > 0 else r[a - 1] < half):
            a -= 1
        b = i
        while b < len(r) - 1 and sel[b + 1] and (r[b + 1] > half if v > 0 else r[b + 1] < half):
            b += 1
        bw = max((b - a + 1) / per_oct, 1 / 24)
        q = float(np.clip(math.sqrt(2 ** bw) / (2 ** bw - 1), *q_range))
        if v > 0:
            gain = -min(v, max_cut)
        else:
            if bw < 1 / 3 or v < -10 or max_boost <= 0:
                # a narrow or deep dip: don't chase it, mark it handled so the loop moves on
                eq[a:b + 1] -= r[a:b + 1]
                filters.append(dict(f=float(grid[i]), gain=0.0, q=q, why="dip", depth=float(v)))
                continue
            gain = min(-v, max_boost)
        eq = eq + peq_db(grid, grid[i], gain, q)
        filters.append(dict(f=float(grid[i]), gain=float(gain), q=q, why="peak" if v > 0 else "broad dip"))
    dips = [(fl["f"], fl["depth"]) for fl in filters if fl["why"] == "dip" and fl["depth"] <= -6]
    filters = [fl for fl in filters if fl["why"] != "dip"]
    filters.sort(key=lambda fl: fl["f"])
    return filters, resid + _eq_sum(grid, filters), dips


def _eq_sum(grid, filters):
    out = np.zeros_like(np.asarray(grid, float))
    for fl in filters:
        out += peq_db(grid, fl["f"], fl["gain"], fl["q"])
    return out


def fmt_hz(f):
    return f"{f / 1000:.2f}".rstrip("0").rstrip(".") + "k" if f >= 1000 else f"{f:.0f}"


# ---------- room modes
def room_modes(L, W, H, fmax=300.0, n_max=8):
    """Modes of a rectangular room (dimensions in metres). Returns sorted [(f, (nx, ny, nz), kind)]."""
    out = []
    for nx in range(n_max + 1):
        for ny in range(n_max + 1):
            for nz in range(n_max + 1):
                if nx == ny == nz == 0:
                    continue
                f = SOUND_SPEED / 2 * math.sqrt((nx / L) ** 2 + (ny / W) ** 2 + (nz / H) ** 2)
                if f <= fmax:
                    k = sum(1 for v in (nx, ny, nz) if v)
                    out.append((f, (nx, ny, nz), {1: "axial", 2: "tangential", 3: "oblique"}[k]))
    return sorted(out)


def schroeder_freq(rt, volume_m3):
    """Below this frequency the room behaves as separate modes rather than a smooth reverberant field."""
    return 2000 * math.sqrt(rt / volume_m3) if rt and volume_m3 > 0 else None


def find_lf_peaks(grid, resp, lo=20, hi=300, thr=4.0):
    """Peaks and dips in a low-frequency response (dB) compared with a 1-octave smoothed trend."""
    grid = np.asarray(grid, float)
    sel = (grid >= lo) & (grid <= hi)
    per_oct = 1 / math.log2(grid[1] / grid[0])
    k = max(3, int(per_oct))
    trend = np.convolve(np.pad(resp, k, mode="edge"), np.ones(2 * k + 1) / (2 * k + 1), mode="same")[k:-k]
    d = resp - trend
    peaks, dips = [], []
    for i in range(1, len(grid) - 1):
        if not sel[i]:
            continue
        if d[i] >= thr and d[i] >= d[i - 1] and d[i] > d[i + 1]:
            a = b = i
            while a > 0 and d[a - 1] > d[i] - 3:
                a -= 1
            while b < len(d) - 1 and d[b + 1] > d[i] - 3:
                b += 1
            bw = max((b - a + 1) / per_oct, 1 / 24)
            q = float(np.clip(math.sqrt(2 ** bw) / (2 ** bw - 1), 1.0, 16.0))
            peaks.append(dict(f=float(grid[i]), height=float(d[i]), q=q))
        if d[i] <= -thr - 2 and d[i] <= d[i - 1] and d[i] < d[i + 1]:
            dips.append(dict(f=float(grid[i]), depth=float(d[i])))
    return peaks, dips, trend


# ---------- STI (IEC 60268-16, indirect method from an impulse response)
STI_BANDS = [125, 250, 500, 1000, 2000, 4000, 8000]
STI_MOD = [0.63, 0.8, 1.0, 1.25, 1.6, 2.0, 2.5, 3.15, 4.0, 5.0, 6.3, 8.0, 10.0, 12.5]
STI_ALPHA = [0.085, 0.127, 0.230, 0.233, 0.309, 0.224, 0.173]
STI_BETA = [0.085, 0.078, 0.065, 0.011, 0.047, 0.095]
STI_SPEECH = [2.9, 2.9, -0.8, -6.8, -12.8, -18.8, -24.8]        # male speech, octave dB re its A-weighted level
STI_THRESH = [46.0, 27.0, 12.0, 6.5, 7.5, 8.0, 12.0]               # absolute reception threshold, dB SPL
STI_RATINGS = [(0.75, "Excellent"), (0.60, "Good"), (0.45, "Fair"), (0.30, "Poor"), (0.0, "Bad")]


def sti_rating(v):
    for lim, name in STI_RATINGS:
        if v >= lim:
            return name
    return "Bad"


def mtf_from_ir(h, fs, fc):
    """Modulation transfer m(F) of one octave band, from the impulse response (Schroeder's formula)."""
    y = band_filter(h, fs, fc)
    e = y * y
    pk = int(np.argmax(e))
    e = e[max(0, pk - int(0.005 * fs)):]
    s = schroeder(e, fs)
    if s is not None:                       # stop at the noise, so measurement noise isn't counted as reverb
        e = e[:int(min(len(e), (s[3] + 0.005) * fs))]
    t = np.arange(len(e)) / fs
    tot = float(e.sum())
    if tot <= 0:
        return np.zeros(len(STI_MOD))
    return np.array([abs(np.sum(e * np.exp(-2j * math.pi * F * t))) / tot for F in STI_MOD])


def sti_from_mtf(mtf, speech_db, noise_db):
    """STI from per-band MTFs (7 × 14), speech band levels and noise band levels (dB SPL), with the
    auditory masking and reception-threshold corrections of IEC 60268-16 ed. 4."""
    mtf = np.array(mtf, float)
    Is = 10 ** (np.array(speech_db) / 10)
    In = 10 ** (np.array(noise_db) / 10)
    Irt = 10 ** (np.array(STI_THRESH) / 10)
    tot_db = 10 * np.log10(Is + In)
    mti = []
    for k in range(7):
        if k:
            L = tot_db[k - 1]
            am = (0.5 * L - 65 if L < 63 else 1.8 * L - 146.9 if L < 67 else 0.5 * L - 59.8 if L < 100 else -10)
            Iam = (Is[k - 1] + In[k - 1]) * 10 ** (am / 10)
        else:
            Iam = 0.0
        m = mtf[k] * Is[k] / (Is[k] + In[k] + Iam + Irt[k])
        m = np.clip(m, 1e-6, 0.999999)
        snr = np.clip(10 * np.log10(m / (1 - m)), -15, 15)
        mti.append(float(np.mean((snr + 15) / 30)))
    sti = sum(a * v for a, v in zip(STI_ALPHA, mti)) - sum(
        b * math.sqrt(mti[k] * mti[k + 1]) for k, b in enumerate(STI_BETA))
    return float(np.clip(sti, 0, 1)), mti


def speech_bands(laeq):
    """Male speech octave levels (dB SPL) for an A-weighted speech level."""
    return [laeq + s for s in STI_SPEECH]


def sti_from_ir(h, fs, speech_laeq, noise_bands):
    """STI at a seat from its impulse response, the expected speech level there (dBA) and the background
    noise per octave (dict fc -> dB SPL)."""
    mtf = [mtf_from_ir(h, fs, fc) for fc in STI_BANDS]
    noise = [noise_bands.get(fc, -50.0) for fc in STI_BANDS]
    return sti_from_mtf(mtf, speech_bands(speech_laeq), noise)


def sti_tips(sti, rt, mti, snr_low):
    tips = []
    if sti >= 0.60:
        tips.append(("✓", "Speech should be clear here. Sermons and announcements will be easy to follow."))
    elif sti >= 0.45:
        tips.append(("ℹ", "Speech is understandable but takes some effort, especially for older listeners "
                          "or anyone with hearing loss. Aim for 0.60 or more."))
    else:
        tips.append(("⚠", "Speech will be hard to follow here. People will say “I can hear it but I can't "
                          "understand it.”"))
    if snr_low:
        tips.append(("⚠", "Background noise (HVAC, fans, projectors) is eating into the score. Measure with the "
                          "room as it will be during a service, and quiet what you can."))
    if rt and rt > 1.4:
        tips.append(("ℹ", "Reverb is the main thing holding the score down. Aim the speakers at the seats, not "
                          "the walls; more, closer speakers (fills, delays) beat one loud cluster; "
                          "absorption on the back wall helps."))
    if len(mti) == 7 and mti[0] + mti[1] < mti[3] + mti[4] - 0.25:
        tips.append(("ℹ", "Low frequencies are muddying speech: high-pass the speech mics around 100-150 Hz."))
    return tips


# ---------- echo / comb filter check, two-source alignment
def echo_check(h, fs, min_ms=0.3, max_ms=30.0, thr_db=-10.0):
    """Strong copies of the direct sound arriving soon after it: each one combs the response.
    Returns [dict(ms, db, feet, notch_hz)]."""
    a = np.abs(signal.hilbert(h))
    n = max(1, int(fs * 0.0003))
    m = len(a) // n
    env = a[:m * n].reshape(m, n).max(axis=1)
    i0 = int(np.argmax(env))
    pk = env[i0]
    out = []
    lo, hi = i0 + max(1, int(min_ms / 1000 * fs / n)), min(m - 1, i0 + int(max_ms / 1000 * fs / n))
    for i in range(lo, hi):
        if env[i] >= env[i - 1] and env[i] >= env[i + 1]:
            db = 20 * math.log10(max(env[i], 1e-12) / pk)
            if db >= thr_db:
                ms = (i - i0) * n / fs * 1000
                out.append(dict(ms=ms, db=db, feet=ms / 1000 * SOUND_SPEED * FT_PER_M, notch_hz=1000 / ms))
    out.sort(key=lambda d: -d["db"])
    res = []
    for d in out:                       # drop near-duplicates of a stronger arrival
        if all(abs(d["ms"] - r["ms"]) > 0.25 for r in res):
            res.append(d)
    return res[:3]


def align_sources(hA, hB, fs, f_lo=20.0, f_hi=2000.0, max_ms=30.0):
    """Best delay and polarity for two sources measured from one recording (same time base).
    Returns dict(delay_ms (>0: delay A, <0: delay B), flip (bool: flip B), gain_now, gain_best, band)."""
    n = len(hA)
    f = np.fft.rfftfreq(n, 1 / fs)
    A, B = np.fft.rfft(hA), np.fft.rfft(hB)
    # where both are within 10 dB of each other and each well above its own floor: that's where they interact
    sm = lambda X: np.convolve(np.abs(X) ** 2, np.ones(64) / 64, mode="same")
    pa, pb = sm(A), sm(B)
    sel = (f >= f_lo) & (f <= f_hi) & (np.abs(10 * np.log10((pa + 1e-30) / (pb + 1e-30))) < 10)
    sel &= (pa > pa[(f >= f_lo) & (f <= f_hi)].max() * 1e-3) & (pb > pb[(f >= f_lo) & (f <= f_hi)].max() * 1e-3)
    if sel.sum() < 16:
        return None
    fs_ = f[sel]
    w = 1 / np.maximum(fs_, 1)               # equal weight per octave
    Aa, Bb = A[sel], B[sel]
    ideal = np.sum(w * (np.abs(Aa) + np.abs(Bb)) ** 2)

    def score(tau, pol):
        X = Aa * np.exp(-2j * np.pi * fs_ * max(tau, 0)) + pol * Bb * np.exp(-2j * np.pi * fs_ * max(-tau, 0))
        return np.sum(w * np.abs(X) ** 2) / ideal
    now = score(0.0, 1)
    cands = [(score(tau, pol), tau, pol) for tau in np.arange(-max_ms, max_ms + 0.001, 0.05) / 1000
             for pol in (1, -1)]
    top = max(c[0] for c in cands)
    # several settings can sum almost equally well (a delay one cycle longer...): take the smallest delay
    best = min((c for c in cands if c[0] >= top * 10 ** (-0.2 / 10)), key=lambda c: (abs(c[1]), c[2] < 0))
    if now >= best[0] * 10 ** (-0.3 / 10):
        best = (now, 0.0, 1)
    return dict(delay_ms=best[1] * 1000, flip=best[2] < 0, gain_now=10 * math.log10(max(now, 1e-9)),
                gain_best=10 * math.log10(max(best[0], 1e-9)), band=(float(fs_.min()), float(fs_.max())))


def cancel_bands(grid, a_db, b_db, both_db, thr=3.0):
    """Frequency ranges where A and B together are quieter than the louder one alone (they're cancelling)."""
    loss = np.maximum(a_db, b_db) - both_db
    bad = loss > thr
    out, i = [], 0
    while i < len(grid):
        if bad[i]:
            j = i
            while j + 1 < len(grid) and bad[j + 1]:
                j += 1
            if j > i:
                out.append((float(grid[i]), float(grid[j]), float(loss[i:j + 1].max())))
            i = j + 1
        else:
            i += 1
    return out


class EqPlot(QtWidgets.QWidget):
    def __init__(self):
        super().__init__()
        self.fc, self.dev, self.target = [], None, None
        self.setMinimumHeight(170)

    def set_data(self, fc, labels, dev):
        self.fc, self.labels, self.dev = list(fc), labels, dev
        self.update()

    def paintEvent(self, _):
        p = QtGui.QPainter(self)
        p.setRenderHint(QtGui.QPainter.Antialiasing)
        r = QtCore.QRectF(self.rect().adjusted(34, 6, -6, -18))
        p.fillRect(r, QtGui.QColor(T["track"]))
        f = p.font(); f.setPointSize(8); p.setFont(f)
        y = lambda v: r.center().y() - max(min(v, 12), -12) / 12 * r.height() / 2
        for v in (-12, -6, -2, 0, 2, 6, 12):
            p.setPen(QtGui.QPen(QtGui.QColor(T["dim"] if v == 0 else T["grid"]), 1,
                                QtCore.Qt.SolidLine if v in (0, 6, -6, 12, -12) else QtCore.Qt.DotLine))
            p.drawLine(QtCore.QPointF(r.left(), y(v)), QtCore.QPointF(r.right(), y(v)))
            p.setPen(QtGui.QColor(T["dim"]))
            p.drawText(QtCore.QRectF(0, y(v) - 7, 30, 14), QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter, f"{v:+d}")
        if self.dev is None:
            p.drawText(r, QtCore.Qt.AlignCenter, "Measure to see how the room compares with the target")
            return
        n = len(self.dev)
        bw = r.width() / n
        for i, dv in enumerate(self.dev):
            col = T["green"] if abs(dv) < 2 else T["yellow"] if abs(dv) < 4 else T["red"]
            x0 = r.left() + i * bw
            p.fillRect(QtCore.QRectF(x0 + 1, min(y(0), y(dv)), bw - 2, abs(y(dv) - y(0))), QtGui.QColor(col))
            if i % 3 == 2:
                p.setPen(QtGui.QColor(T["dim"]))
                p.drawText(QtCore.QRectF(x0 - 12, r.bottom() + 2, bw + 24, 14), QtCore.Qt.AlignCenter, self.labels[i])
        p.setPen(QtGui.QColor(T["dim"]))
        p.drawText(r.adjusted(6, 2, 0, 0), QtCore.Qt.AlignLeft | QtCore.Qt.AlignTop,
                   "dB above (+) / below (−) the target curve · green within ±2 dB")


GUIDE_PAGES = [
    ("Welcome", """<h2>Welcome to ServiceSPL</h2>
<p>This guide walks you through setting up and using the meter. Pick a topic on the left, or press <b>Next</b>.</p>
<ol><li><b>Pick your mic</b> in Settings → Input (a UMIK or other USB measurement mic is picked automatically).</li>
<li>Press <b>OFF</b> to turn the meter <b>ON</b>. The big number is the live level; the strip under it is the last few minutes.</li>
<li><b>Calibrate</b> once per mic (next page), so the numbers are real dB SPL.</li>
<li>Set <b>Red at</b> to your house limit. Everything turns yellow 5 dB before that and red at it.</li></ol>
<p>Panels around the meter (RTA, spectrogram, dosimeter, session, Planning Center) can be dragged, stacked or
hidden from the <b>View</b> menu. The layout is remembered. Click <b>🔒</b> at the end of the panel buttons to unlock
them, drag the buttons into the order you like, then lock them again.</p>"""),
    ("Calibrate your mic", """<h2>Calibrate your mic</h2>
<p>Each mic gets a <b>profile</b>. Open <b>Settings → Meter → Calibration wizard…</b> (or Tools → Calibration wizard…) and pick one of three ways:</p>
<ul><li><b>Acoustic calibrator</b> (best): put a 94 or 114 dB calibrator on the mic, wait for “steady”, press Measure.</li>
<li><b>Cal file</b>: load the UMIK-1/UMIK-2 file from miniDSP (enter your serial number on their site). This fixes the
frequency response and, with the Mac's input volume for the mic at 100 %, sets the level from the Sens Factor.
Use the <b>90°</b> file when the mic points at the ceiling.</li>
<li><b>Pink noise from my speakers + a reference SPL meter</b>: gain and phantom set first. Put the
mic on a stand at the main listening position, pointing at the ceiling, with your handheld meter right next to it
at the same height. Press <b>Play pink noise</b> on that page (pick the output feeding your speakers, Left + Right) at about -20 dBFS, or
pick <b>My soundboard plays it</b> to use your console's generator instead, and bring the
speakers up until the handheld reads about your <b>Reference SPL</b> (85 dB by default; set any level from 60 to 110 dB on that page). Set the handheld and ServiceSPL to the <b>same weighting and
speed</b> (Z and Slow is easiest, C on both if the handheld has no Z). Wait for the readings to settle, type the
handheld's reading, press Measure (10 s), check, then Save.</li>
<li><b>Manual</b>: type the mic's mV/Pa and your interface gain, or an offset you already know.</li></ul>
<p>Tick “pick automatically” and the profile follows that mic whenever you select it. The status bar shows which profile
is active and warns when a calibration is over 30 days old.</p>"""),
    ("Monitoring a show", """<h2>Monitoring a service or show</h2>
<ul><li><b>LAeq 1 min / 15 min</b> are the averages most venue limits use (e.g. 100 dB LAeq 15 min).</li>
<li><b>LCeq</b> shows the bass energy; LC − LA above ~15 dB means the mix is very bass heavy.</li>
<li><b>LA10</b> is the loud moments, <b>LA90</b> the background (room noise, HVAC).</li>
<li><b>LCpeak</b> is the highest instantaneous peak. Keep it under 135 dB for audiences, never above 140.</li></ul>
<p>Alarms (Session panel) fire once when a value crosses its threshold: a red banner, a beep and an entry in the log.
Press <b>M</b> (or ◆ Marker) to drop markers like “sermon” or “band in”.</p>"""),
    ("Hearing dose", """<h2>Hearing dose (OSHA / NIOSH)</h2>
<p>The dosimeter adds up exposure since its last reset. 100 % is the daily limit:</p>
<ul><li><b>NIOSH</b>: 85 dBA for 8 h, every +3 dB halves the time (88 dBA = 4 h, 100 dBA = 15 min).</li>
<li><b>OSHA HC</b>: 90 dBA for 8 h with a 5 dB exchange; 50 % is the action level for hearing protection programs.</li>
<li><b>OSHA PEL</b>: the legal limit (ignores anything under 90 dBA).</li></ul>
<p>Reset the dose at the start of a shift or call time. It survives Stop/Start. Guidance only, not a certified dosimeter.</p>"""),
    ("Room EQ", "__EQ__"),
    ("Room acoustics", """<h2>Room acoustics: reverb, EQ, bass, speech, phase</h2>
<p>Press <b>Room</b> on the bottom bar (or Tools → Room acoustics…). It's a separate box that measures the room and the PA
and explains the results in plain words. Each tab has its own step-by-step guide on the left.</p>
<ol><li><b>Calibrate the mic</b> first (load the TM1 cal file).</li>
<li>Empty, quiet room. Mic on a stand at seated ear height, pointing at the ceiling.</li>
<li>Pick the output feeding the PA, press <b>Play steady noise</b> and bring the PA up to about 85-90 dBA at the mic.
Wear ear protection.</li>
<li>Name the seat (click its square on the <b>Seat map</b> tab), press <b>Measure this seat</b> and stay quiet for about
20 seconds: 3 s of room noise, then pink noise.</li>
<li>Repeat for 3-6 seats around the room.</li></ol>
<ul><li><b>Reverb (RT60)</b>: how long sound rings on, per octave, against the usual range for your kind of service.
No PA? Pop a balloon instead.</li>
<li><b>Room EQ</b>: the seats' average against a target curve, and a list of PEQ filters (frequency, gain, Q) to copy.</li>
<li><b>Bass &amp; modes</b>: booms and holes in the low end, matched to your room's size.</li>
<li><b>Speech (STI)</b>: a 0-1 clarity score per seat. 0.60 or better is good.</li>
<li><b>Phase &amp; alignment</b>: plays speaker A, B, then both, and suggests the delay and polarity that make them add up
instead of cancel. It also checks for echoes that cause comb filtering.</li>
<li><b>Seat map</b>: coverage, clarity, reverb or bass seat by seat.</li></ul>"""),
    ("Logging & reports", """<h2>Logging, schedules and reports</h2>
<ul><li><b>⏺ Log</b> writes a CSV every 1 s / 10 s / 1 min with Leq, max, peak, LA10/90, dose, markers and the current
Planning Center item.</li>
<li><b>Schedule…</b> (Session panel) starts and stops logging by itself, e.g. every Sunday 8:30 AM – 12:30 PM. Each item has a 🗑 button to remove it.
Under the Planning Center folder, leave <b>Upcoming plan</b> or choose <b>one exact plan</b>; that fills in its date.</li>
<li><b>Two services at once in different rooms</b>: ServiceSPL logs one at a time, so run it on a computer (with a mic) in
each room and choose that room's plan in each schedule.</li>
<li><b>Auto-save folder</b> (Settings → Logging): point it at your OneDrive folder. Logs, the session CSV and the PDF
report are saved there in dated folders (YYYY / YYYY-MM-DD - plan) and OneDrive syncs them.</li>
<li><b>PDF report</b>: summary, time history, markers, alarms and per-item levels for the service.</li></ul>"""),
    ("Stream Deck (Companion)", """<h2>Stream Deck with Bitfocus Companion: setup and test</h2>
<p>ServiceSPL sends the live level to Companion over OSC 4 times a second. About 5 minutes, and you can test it all
without a Stream Deck plugged in.</p>
<h3>1 · Install Companion</h3>
<ol><li>Download and install <b>Bitfocus Companion</b> (free, bitfocus.io/companion).</li>
<li>Start it and press <b>Launch GUI</b>. The Companion admin page opens in your browser.</li></ol>
<h3>2 · Turn on Companion's OSC listener</h3>
<ol><li>In the Companion admin page open <b>Settings</b> and find the <b>OSC</b> section (under Protocols).</li>
<li>Enable the <b>OSC Listener</b> and set its port to <b>12321</b> (Companion's default).</li></ol>
<h3>3 · Create the custom variables</h3>
<p>In Companion open <b>Variables → Custom Variables</b> and add these (any starting value is fine):</p>
<ul><li><code>spl_level</code>: the live reading, e.g. <code>87.3</code></li>
<li><code>spl_leq1m</code> and <code>spl_leqlong</code>: LAeq 1 min and the long average</li>
<li><code>spl_peak</code>: LCpeak · <code>spl_dose</code>: dose %</li>
<li><code>spl_state</code>: <code>good</code> / <code>warn</code> / <code>bad</code>, handy for feedback rules</li>
<li><code>spl_color</code>: the hex colour (green / yellow / red) · <code>spl_item</code>: the Planning Center item</li>
<li>Optional for your own big-number layout: <code>spl_d1</code>, <code>spl_d2</code>, <code>spl_d3</code>,
<code>spl_d4</code> (the reading split over 4 keys).</li></ul>
<h3>4 · Point ServiceSPL at Companion</h3>
<ol><li>ServiceSPL: <b>Settings → Integrations</b>, tick <b>Send levels to Bitfocus Companion (OSC)</b>.</li>
<li><b>Companion computer</b>: <code>127.0.0.1</code> if Companion runs on this computer, otherwise that machine's IP.</li>
<li><b>Companion OSC port</b>: <code>12321</code> (the same port as step 2).</li></ol>
<h3>5 · Make a button</h3>
<ul><li><b>Your own button</b>: set its text to <code>$(custom:spl_level)</code> and the text size to <b>Auto</b>.
Add a feedback on <code>spl_state</code> to colour it.</li>
<li><b>Let ServiceSPL paint it</b> (no variables needed): in Settings → Integrations set <b>Button location</b> to
page/row/column, e.g. <code>1/0/0</code>, and pick <b>Paint button(s)</b>:
<b>One button</b> shows level + weighting and turns green / yellow / red; <b>Four buttons in a row</b> uses that key
and the 3 to its right for <code>8</code> · <code>7</code> · <code>.3</code> · <code>dBA</code>. Set those keys' text
size to Auto.</li></ul>
<h3>6 · Test it without a Stream Deck</h3>
<p>Turn the meter <b>ON</b> in ServiceSPL, then open Companion's <b>Emulator</b> (from the admin page). Your button should
show the level and change colour live. The custom variables page also shows the values updating.</p>
<h3>Good to know</h3>
<ul><li>The port in ServiceSPL and Companion's OSC listener port must match.</li>
<li>Lots of apps can <i>send</i> to Companion's port at once, but only one app per computer can <i>listen</i> on a
port, so don't run another OSC listener on 12321 on the Companion machine.</li>
<li>Companion on another computer? Allow <b>UDP 12321</b> through that computer's firewall.</li></ul>"""),
    ("NDI & web view", """<h2>NDI and web view</h2>
<ul><li><b>NDI</b>: the <b>NDI</b> toolbar button sends just the meter graphic as an NDI source named “ServiceSPL” for your
switcher. Needs the free NDI Tools/runtime installed. Tick “transparent background” for a key-able overlay.</li>
<li><b>Web view</b>: shows the big number in any browser on the network, with the <b>RTA</b> and the <b>level graph</b>
under it. The ▴ / ▾ buttons at the top left close and open each one. The RTA uses the settings from the app's RTA panel, and
works even when that panel is hidden; <code>/api/json</code> and <code>/api/level</code>
give the numbers to other software.</li></ul>"""),
    ("Planning Center", """<h2>Planning Center Services Live: setup</h2>
<p>ServiceSPL follows <b>Services Live</b>: whenever whoever runs Live advances to the next item, ServiceSPL starts a new
item, stamps the log with it and keeps levels per item. One-time setup, about 3 minutes:</p>
<h3>1 · Make a Personal Access Token (in your web browser)</h3>
<ol><li>Sign in to Planning Center with an account that can <b>see the plans</b> you want to follow (Services
<i>Viewer</i> or higher on that service type). The token gets the same access as that account.</li>
<li>Open <b>https://api.planningcenteronline.com/oauth/applications</b> (or press <b>Open token page</b> in the panel).</li>
<li>Scroll to <b>Personal Access Tokens</b> and click <b>New Personal Access Token</b>.</li>
<li>Description: <code>ServiceSPL</code>. For the API version, keep the newest <b>Services</b> version offered. Click
<b>Submit</b>.</li>
<li>You'll see an <b>Application ID</b> and a <b>Secret</b>. Copy both now (keep the page open until step 2 works).</li></ol>
<h3>2 · Connect ServiceSPL</h3>
<ol><li>Show the panel: <b>View → Service · Planning Center Live</b>.</li>
<li>Paste the <b>Application ID</b> into the first box and the <b>Secret</b> into the second, then press <b>Connect</b>.
The status line should say <i>Connected · N service types</i>. On a Mac the secret goes into your Keychain, so you only do
this once.</li>
<li>Pick the <b>service type</b> (e.g. "Sunday Services") in the left drop-down. The right drop-down lists recent and
upcoming plans; today's plan is picked for you.</li>
<li>Set <b>Item target LAeq</b>: an item whose average goes over this turns red and raises an alarm (95 dB is a common
worship target).</li></ol>
<h3>3 · On the day</h3>
<ol><li>Start the meter (and logging, or let the <b>Schedule</b> do it).</li>
<li>Tick <b>Follow Live</b>. The status line says <i>Following Live: …</i>.</li>
<li>Someone opens <b>Services Live</b> for that plan, <b>takes control</b> and advances items as the service goes.
ServiceSPL checks every 3 seconds; <b>Now: …</b> shows the current item and its running LAeq.</li>
<li>Afterwards the panel table and the PDF report list LAeq / LCeq / LAFmax / LCpeak for every item.</li></ol>
<h3>If it doesn't work</h3>
<ul><li><b>401 / Unauthorized</b>: the ID or secret is wrong or the token was revoked. Make a new token.</li>
<li><b>Connected, but no service types or plans</b>: the account behind the token can't see them. Give it Viewer access.</li>
<li><b>Following, but the item never changes</b>: nobody has taken control in Services Live, or a different plan is
selected. Check the date in the plan drop-down.</li>
<li><b>Couldn't connect / timed out</b>: the Mac needs internet access to api.planningcenteronline.com.</li>
<li>No Planning Center at all? <b>Start item manually…</b> does the same with names you type.</li></ul>"""),
]


class GuideWizard(QtWidgets.QDialog):
    """Built-in step-by-step help, with an interactive room EQ page driven by the live RTA."""
    def __init__(self, main, start="Welcome"):
        super().__init__(main)
        self.main = main
        self.setWindowTitle("ServiceSPL guide")
        self.resize(940, 640)
        h = QtWidgets.QHBoxLayout(self)
        self.nav = QtWidgets.QListWidget()
        self.nav.setFixedWidth(190)
        self.nav.addItems([t for t, _ in GUIDE_PAGES])
        h.addWidget(self.nav)
        right = QtWidgets.QVBoxLayout()
        self.stack = QtWidgets.QStackedWidget()
        for title, html in GUIDE_PAGES:
            if html == "__EQ__":
                self.stack.addWidget(self._eq_page())
            else:
                tb = QtWidgets.QTextBrowser(); tb.setOpenExternalLinks(True); tb.setHtml(html)
                tb.setStyleSheet("font-size:11pt;")
                self.stack.addWidget(tb)
        right.addWidget(self.stack, 1)
        b = QtWidgets.QHBoxLayout()
        self.action = QtWidgets.QPushButton(""); self.action.clicked.connect(self.do_action)
        prev = QtWidgets.QPushButton("◀ Back"); prev.clicked.connect(lambda: self.nav.setCurrentRow(max(0, self.nav.currentRow() - 1)))
        nxt = QtWidgets.QPushButton("Next ▶"); nxt.clicked.connect(lambda: self.nav.setCurrentRow(min(self.nav.count() - 1, self.nav.currentRow() + 1)))
        close = QtWidgets.QPushButton("Close"); close.clicked.connect(self.accept)
        b.addWidget(self.action); b.addStretch(); b.addWidget(prev); b.addWidget(nxt); b.addWidget(close)
        right.addLayout(b)
        h.addLayout(right, 1)
        self.nav.currentRowChanged.connect(self._page)
        self.nav.setCurrentRow(max(0, [t for t, _ in GUIDE_PAGES].index(start) if start in [t for t, _ in GUIDE_PAGES] else 0))
        self.timer = QtCore.QTimer(self); self.timer.timeout.connect(self.poll); self.timer.start(200)
        self.capture = None
        self.positions = []

    ACTIONS = {"Welcome": "▶ Start the meter", "Calibrate your mic": "Open the calibration wizard…",
               "Monitoring a show": "Show the Session panel", "Hearing dose": "Show the dosimeter",
               "Logging & reports": "Edit the schedule…",
               "Stream Deck (Companion)": "Open Settings…", "NDI & web view": "Open Settings…",
               "Planning Center": "Show the Planning Center panel", "Room acoustics": "Open the Room box"}

    def _page(self, i):
        self.stack.setCurrentIndex(i)
        title = GUIDE_PAGES[i][0]
        self.action.setText(self.ACTIONS.get(title, ""))
        self.action.setVisible(title in self.ACTIONS)

    def do_action(self):
        t = GUIDE_PAGES[self.nav.currentRow()][0]
        m = self.main
        if t == "Welcome" and not m.running():
            m.run_btn.click()
        elif t == "Calibrate your mic":
            m.calibrate()
        elif t in ("Monitoring a show", "Hearing dose", "Planning Center"):
            key = {"Monitoring a show": "session", "Hearing dose": "dose", "Planning Center": "pco"}[t]
            m.docks[key].show(); m.docks[key].raise_()
        elif t == "Logging & reports":
            m.edit_schedule()
        elif t in ("Stream Deck (Companion)", "NDI & web view"):
            m.settings()
        elif t == "Room acoustics":
            m.show_room()

    def _eq_page(self):
        w = QtWidgets.QWidget()
        v = QtWidgets.QVBoxLayout(w)
        intro = QtWidgets.QLabel(
            "<h2>Room EQ with the RTA</h2>"
            "<ol><li>Pick the output and channels for the speakers you're tuning and press <b>Play pink noise</b> "
            "(full-band, -20 dBFS). Bring it up to a comfortable 80–85 dBC.</li>"
            "<li>Put the mic where people listen. Press <b>Measure position</b> (10 s average). Measure 3–5 seats "
            "and the app averages them, which stops you EQing one seat's quirks.</li>"
            "<li>Make the suggested cuts on your processor/console EQ, then <b>Clear</b> and measure again. "
            "Prefer cuts; big dips are usually room nulls that EQ can't fix.</li></ol>")
        intro.setWordWrap(True)
        v.addWidget(intro)
        self.eq_noise = NoiseControls(self.main)
        v.addWidget(self.eq_noise)
        row = QtWidgets.QHBoxLayout()
        self.eq_target = QtWidgets.QComboBox(); self.eq_target.addItems(list(EQ_TARGETS))
        self.eq_target.currentTextChanged.connect(self.recompute)
        row.addWidget(QtWidgets.QLabel("Target curve")); row.addWidget(self.eq_target, 1)
        v.addLayout(row)
        row2 = QtWidgets.QHBoxLayout()
        self.eq_meas = QtWidgets.QPushButton("Measure position (10 s)"); self.eq_meas.clicked.connect(self.measure)
        clr = QtWidgets.QPushButton("Clear"); clr.clicked.connect(self.clear)
        self.eq_status = QtWidgets.QLabel("No measurements yet")
        self.eq_prog = QtWidgets.QProgressBar(); self.eq_prog.setRange(0, 100); self.eq_prog.setValue(0)
        row2.addWidget(self.eq_meas); row2.addWidget(clr); row2.addWidget(self.eq_prog, 1); row2.addWidget(self.eq_status)
        v.addLayout(row2)
        self.eq_plot = EqPlot()
        v.addWidget(self.eq_plot, 1)
        self.eq_tips = QtWidgets.QListWidget()
        self.eq_tips.setMaximumHeight(130)
        v.addWidget(self.eq_tips)
        self.eq_bank = None
        return w

    def measure(self):
        e = self.main.engine
        if e is None or not self.main.running():
            self.eq_status.setText("Press Start first")
            return
        self.eq_bank = ThirdOctaveBank(e.fs)
        e.extra.append(self.eq_bank)
        self.capture = time.time()
        self.eq_meas.setEnabled(False)

    def clear(self):
        self.positions = []
        self.eq_plot.set_data([], [], None)
        self.eq_tips.clear()
        self.eq_status.setText("Cleared")

    def poll(self):
        e = self.main.engine
        if self.capture is None or e is None:
            return
        el = time.time() - self.capture
        self.eq_prog.setValue(int(min(el / 10, 1) * 100))
        if el >= 10:
            self.capture = None
            if self.eq_bank in e.extra:
                e.extra.remove(self.eq_bank)
            self.eq_meas.setEnabled(True)
            lv = 10 * np.log10(np.maximum(self.eq_bank.levels("Leq"), 1e-20)) + e.offset
            self.positions.append(lv)
            self.eq_status.setText(f"{len(self.positions)} position(s) averaged")
            self.recompute()

    def recompute(self, *_):
        if not self.positions or self.eq_bank is None:
            return
        avg = 10 * np.log10(np.mean([10 ** (p / 10) for p in self.positions], axis=0))
        fc = np.array(self.eq_bank.fc)
        tgt = EQ_TARGETS[self.eq_target.currentText()](fc)
        dev, tips = eq_suggestions(fc, self.eq_bank.labels, avg, tgt)
        self.eq_plot.set_data(fc, self.eq_bank.labels, dev)
        self.eq_tips.clear()
        self.eq_tips.addItems(tips or ["Within ±2 dB of the target everywhere. Nice room! 🎉"])

    def done(self, r):
        self.timer.stop()
        self.eq_noise.stop()
        super().done(r)


GRID_EQ = log_grid(20, 20000, 24)           # 1/24-octave points for the full-range response
GRID_LF = log_grid(15, 300, 48)              # 1/48-octave points for the bass / room-mode view

ROOM_HOWTO = {
    "start": """<h3>Start here</h3>
<p>The Room box measures how your room and speakers sound, then tells you in plain words what's good, what's
not, and what to change. Every tab has its own steps on the left.</p>
<p><b>You need:</b> your measurement mic (the TM1) on a stand, the computer's output feeding the PA
(or the board), 20-30 minutes and an <b>empty, quiet room</b> (HVAC and projector fans off if you can).</p>
<ol>
<li><b>Calibrate the mic first</b> (Tools → Calibration wizard): load the TM1 cal file, then set the level.</li>
<li>Put the mic on its stand at <b>ear height of a seated person</b> (about 4 ft / 1.2 m), pointing at the ceiling.</li>
<li>Above, pick the output that feeds your speakers and press <b>Play steady noise</b>. Bring the PA up until
the meter reads about <b>85-90 dBA</b> at the mic. Loud, but not painful. <b>Wear ear protection.</b></li>
<li>Stop the noise, type a seat name (“Mix position”, “Row 3 left”…) and press <b>Measure this seat</b>.
The room goes quiet for 3 s (background noise), then plays noise for about 17 s. Stay still and quiet.</li>
<li>Move the mic and repeat for <b>3-6 seats</b> spread around the room (front, back, sides, under the balcony).</li>
<li>Look through the tabs: each one turns those same measurements into answers.</li>
</ol>
<p>Tip: click a seat on the <b>Seat map</b> tab before measuring and the result lands on the map.</p>""",
    "rt": """<h3>Reverb time (RT60)</h3>
<p><b>What it is:</b> how long a sound keeps ringing after it stops, measured as the time to fade by 60 dB
(to one-millionth of its energy). Clap once in an empty sanctuary: that tail is the reverb.</p>
<p><b>Why it matters:</b> a little reverb makes singing feel full. Too much blurs words and turns
the band to mush. Bass that rings longer than the mids sounds boomy.</p>
<h4>With your speakers (best)</h4>
<ol><li>Do the steps on <b>Start here</b>: every seat you measure feeds this tab.</li>
<li>Measure at least <b>3 seats</b>, away from walls and not right in front of a speaker. The results are averaged.</li></ol>
<h4>No PA? Pop a balloon</h4>
<ol><li>Blow up a big party balloon as far as it goes (bigger = louder = better).</li>
<li>Stand on the stage, hold it above your head. Mic in the seats, at least 10 ft / 3 m away.</li>
<li>Pick <b>Balloon pops</b> below, press <b>Listen for pops</b>, then pop it with a pin. Stay silent for
5 seconds while the sound dies away.</li>
<li>Do 3-5 pops from different spots. A loud hand clap or a slapstick (two boards) also works, just less well in the bass.</li></ol>
<h4>Reading the result</h4>
<p>Each bar is one octave, from deep bass (63 Hz) to sparkle (8 kHz). The shaded strip is the usual range
for the room style you pick. T30 is the most reliable number; T20 is used when the room is too noisy for T30.
Yellow bars mean the measurement didn't stand far enough above the background noise: make it louder or
quieter and try again.</p>""",
    "eq": """<h3>Room EQ</h3>
<p><b>What it does:</b> averages the seats you measured, compares them with a target curve, and lists
the <b>parametric EQ</b> moves (frequency, gain, Q) to dial into your system processor or the main bus EQ.</p>
<ol><li>Measure 3-6 seats first (<b>Start here</b>). EQing from one seat fixes that seat and breaks the others.</li>
<li>Pick a <b>target</b>. “Live / worship house curve” (a little extra bass, gently rolled-off top) is a safe start.</li>
<li>Copy the filters into your processor, one at a time, <b>cuts first</b>.</li>
<li>Measure the seats again and see the new curve. Then <b>trust your ears</b>: play a song you know well.</li></ol>
<p><b>Rules of thumb:</b> cut peaks, don't fill holes. A deep, narrow dip is usually two sounds
cancelling (see Phase): boosting it just burns amp power. Leave anything under about 3 dB alone.</p>""",
    "bass": """<h3>Bass &amp; room modes</h3>
<p><b>What it is:</b> below about 200-300 Hz, sound bounces between parallel walls and builds up
<b>standing waves</b> (room modes): some notes boom and others vanish, depending on where you sit.</p>
<ol><li>Type the room's <b>length, width and height</b>: the tab lists where modes are expected.</li>
<li>Measure a few seats (<b>Start here</b>). The graph shows the bass of each seat and the average.</li>
<li><b>Peaks</b> (booms) that show up at most seats can be cut with the suggested narrow EQ.</li>
<li><b>Dips</b> can't be fixed with EQ. Move the sub (even 2-3 ft helps), try the sub in a different spot
or in a corner, or check the sub's delay/polarity on the Phase tab.</li></ol>
<p>Kick and bass guitar notes that “jump out” on one note and disappear on another are the classic sign.</p>""",
    "sti": """<h3>Speech clarity (STI)</h3>
<p><b>What it is:</b> the Speech Transmission Index scores how well words survive the trip from the PA to a
seat, from 0 (nothing understood) to 1 (perfect). Reverb, echoes and background noise all lower it.</p>
<p>It's worked out from each seat's measurement (IEC 60268-16, indirect method), so measure seats first.</p>
<ol><li>Set <b>Speech level</b> to how loud the pastor is at the seats (70 dBA is typical; check the meter
during a sermon).</li>
<li>Measure with the room as it will be in a service (HVAC on) to include its noise in the score.</li>
<li>Read the rating: <b>0.60+ good</b>, 0.45-0.60 fair, below 0.45 poor. Aim for 0.60 or better everywhere,
at least 0.50.</li></ol>
<p>This is a solid guide for tuning. For a formal certificate use a dedicated STIPA meter.</p>""",
    "phase": """<h3>Phase &amp; alignment</h3>
<p><b>What it is:</b> when two speakers (or a main and a sub) play the same sound, they add up if their waves
arrive together and <b>cancel</b> if one is late or wired backwards. The result: thin bass, a hole around the
crossover, or a hollow, phasey sound.</p>
<ol><li>Pick output <b>A</b> (e.g. the mains) and <b>B</b> (e.g. the sub, or the other side, or a front fill).
Each needs its own output channel from the computer or board.</li>
<li>Put the mic at the <b>mix position</b> or the seat that matters most.</li>
<li>Press <b>Measure A / B / both</b>: it plays A alone, B alone, then both (about 15 s, stay quiet).</li>
<li>Read the advice: e.g. “Delay the mains by 4.2 ms” or “Flip polarity on B”. Make the change in your
processor or the board's output delay, then measure again to check the graph.</li></ol>
<p><b>What one mic can and can't tell you:</b> it shows arrival times, polarity and where the two cancel
<b>at this seat</b>. Every seat is a different distance from each speaker, so a perfect fix at one seat is a
compromise elsewhere. Check 2-3 seats and favour the middle of the room.</p>
<p><b>Echo / comb check</b> (bottom) looks at the last seat you measured for strong late copies of the sound
(a reflection off the stage lip, a wall or a delayed speaker). Those make the regular, comb-like dips.</p>""",
    "map": """<h3>Seat map</h3>
<p>A bird's-eye view of the room with the stage at the top. Click the pew end or seat where the mic is before
you press <b>Measure this seat</b>; the result lands there and the seat gets its name.</p>
<h4>Make a map of your room (once)</h4>
<ol><li>Press <b>＋ New room…</b> and name it (Sanctuary, Chapel…). Start from the example church or an empty room.</li>
<li>Press <b>🖼 Photo / floor plan…</b> and pick a picture of the room. A fire-exit floor plan or a photo from the
balcony works best; any photo helps you place things. It's kept small, in ServiceSPL's settings folder on this
computer, so the app doesn't grow.</li>
<li>In <b>Edit layout</b>, drag boxes for the <b>Stage</b>, each block of <b>Pews / chairs</b> (it asks how many rows)
and the <b>Mix position</b>; click to drop <b>Speakers</b>, <b>Subs</b> and <b>Fills</b>. <b>Move</b> drags things;
right-click deletes. Set the width and depth (one pace ≈ 2.5 ft).</li>
<li>Press <b>Done editing</b>. Volunteers now just pick the room and click where they're standing.</li></ol>
<h4>Reading it</h4>
<p>Colour by <b>level</b> (coverage: within ±3 dB of the mix position is great), <b>speech clarity (STI)</b>,
<b>reverb</b> or <b>bass</b>. Patterns jump out: a quiet back corner (needs a fill or re-aim), loud front rows
(speakers aimed too low), boomy seats along the walls.</p>""",
}


def _rt_dict(d):
    return {int(k): v for k, v in (d or {}).items()}


class RoomPlot(QtWidgets.QWidget):
    """Log-frequency line plot: several curves, shaded ranges and labelled markers."""
    def __init__(self, xlim=(20, 20000), ylim=(-15, 15), ylabel="dB", empty="Measure a seat to see this graph"):
        super().__init__()
        self.xlim, self.ylim, self.ylabel, self.empty = xlim, ylim, ylabel, empty
        self.series, self.bands, self.markers, self.note = [], [], [], ""
        self.setMinimumHeight(160)

    def set(self, series, bands=(), markers=(), ylim=None, note=""):
        self.series, self.bands, self.markers, self.note = list(series), list(bands), list(markers), note
        if ylim:
            self.ylim = ylim
        self.update()

    def paintEvent(self, _):
        p = QtGui.QPainter(self)
        p.setRenderHint(QtGui.QPainter.Antialiasing)
        r = QtCore.QRectF(self.rect().adjusted(36, 8, -8, -18))
        p.fillRect(r, QtGui.QColor(T["track"]))
        f = p.font(); f.setPointSize(8); p.setFont(f)
        lx0, lx1 = math.log10(self.xlim[0]), math.log10(self.xlim[1])
        X = lambda fr: r.left() + (math.log10(max(fr, 1e-3)) - lx0) / (lx1 - lx0) * r.width()
        y0, y1 = self.ylim
        Y = lambda v: r.bottom() - (min(max(v, y0), y1) - y0) / (y1 - y0) * r.height()
        for lo, hi, col in self.bands:
            c = QtGui.QColor(col); c.setAlpha(45)
            p.fillRect(QtCore.QRectF(X(lo), r.top(), X(hi) - X(lo), r.height()), c)
        step = 5 if y1 - y0 <= 40 else 10
        v = math.ceil(y0 / step) * step
        while v <= y1:
            p.setPen(QtGui.QPen(QtGui.QColor(T["dim"] if v == 0 else T["grid"]), 1))
            p.drawLine(QtCore.QPointF(r.left(), Y(v)), QtCore.QPointF(r.right(), Y(v)))
            p.setPen(QtGui.QColor(T["dim"]))
            p.drawText(QtCore.QRectF(0, Y(v) - 7, 32, 14), QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter, f"{v:g}")
            v += step
        for fr in (20, 30, 50, 100, 200, 300, 500, 1000, 2000, 5000, 10000, 20000):
            if self.xlim[0] <= fr <= self.xlim[1]:
                p.setPen(QtGui.QPen(QtGui.QColor(T["grid"]), 1, QtCore.Qt.DotLine))
                p.drawLine(QtCore.QPointF(X(fr), r.top()), QtCore.QPointF(X(fr), r.bottom()))
                p.setPen(QtGui.QColor(T["dim"]))
                p.drawText(QtCore.QRectF(X(fr) - 20, r.bottom() + 2, 40, 14), QtCore.Qt.AlignCenter, fmt_hz(fr))
        if not self.series:
            p.setPen(QtGui.QColor(T["dim"]))
            p.drawText(r, QtCore.Qt.AlignCenter | QtCore.Qt.TextWordWrap, self.empty)
            return
        p.save(); p.setClipRect(r)
        for fr, lab, col in self.markers:
            p.setPen(QtGui.QPen(QtGui.QColor(col), 1, QtCore.Qt.DashLine))
            p.drawLine(QtCore.QPointF(X(fr), r.top()), QtCore.QPointF(X(fr), r.bottom()))
            p.drawText(QtCore.QPointF(X(fr) + 3, r.top() + 11), lab)
        legend = []
        for s in self.series:
            grid, vals, col, lab = s[:4]
            width = s[4] if len(s) > 4 else 2
            dashed = s[5] if len(s) > 5 else False
            pen = QtGui.QPen(QtGui.QColor(col), width, QtCore.Qt.DashLine if dashed else QtCore.Qt.SolidLine)
            p.setPen(pen)
            path = QtGui.QPainterPath()
            first = True
            for fr, v in zip(grid, vals):
                if not (self.xlim[0] <= fr <= self.xlim[1]) or not np.isfinite(v):
                    first = True
                    continue
                pt = QtCore.QPointF(X(fr), Y(v))
                path.moveTo(pt) if first else path.lineTo(pt)
                first = False
            p.drawPath(path)
            if lab:
                legend.append((lab, col, dashed))
        p.restore()
        x = r.left() + 8
        for lab, col, dashed in legend:
            p.setPen(QtGui.QPen(QtGui.QColor(col), 3, QtCore.Qt.DashLine if dashed else QtCore.Qt.SolidLine))
            p.drawLine(QtCore.QPointF(x, r.top() + 10), QtCore.QPointF(x + 16, r.top() + 10))
            p.setPen(QtGui.QColor(T["fg"]))
            w = p.fontMetrics().horizontalAdvance(lab)
            p.drawText(QtCore.QPointF(x + 20, r.top() + 14), lab)
            x += w + 34
        if self.note:
            p.setPen(QtGui.QColor(T["dim"]))
            p.drawText(r.adjusted(0, 0, -6, -4), QtCore.Qt.AlignRight | QtCore.Qt.AlignBottom, self.note)


class RtBars(QtWidgets.QWidget):
    """Reverb time per octave band as bars, with the target range for the room style shaded."""
    def __init__(self):
        super().__init__()
        self.rt, self.target = {}, None
        self.setMinimumHeight(170)

    def set(self, rt, target):
        self.rt, self.target = rt or {}, target
        self.update()

    def paintEvent(self, _):
        p = QtGui.QPainter(self)
        p.setRenderHint(QtGui.QPainter.Antialiasing)
        r = QtCore.QRectF(self.rect().adjusted(40, 10, -8, -32))
        p.fillRect(r, QtGui.QColor(T["track"]))
        f = p.font(); f.setPointSize(8); p.setFont(f)
        vals = [d.get("rt") or 0 for d in self.rt.values()]
        top = max(2.0, math.ceil(max(vals + [self.target[1] if self.target else 0]) * 1.15 * 2) / 2)
        Y = lambda v: r.bottom() - min(v, top) / top * r.height()
        if self.target:
            c = QtGui.QColor(T["green"]); c.setAlpha(40)
            p.fillRect(QtCore.QRectF(r.left(), Y(self.target[1]), r.width(), Y(self.target[0]) - Y(self.target[1])), c)
            p.setPen(QtGui.QColor(T["green"]))
            p.drawText(QtCore.QRectF(r.left() + 4, Y(self.target[1]) + 1, r.width() - 8, 14),
                       QtCore.Qt.AlignRight | QtCore.Qt.AlignTop, "usual range for this room style")
        st = 0.5 if top <= 4 else 1.0
        v = 0.0
        while v <= top + 1e-6:
            p.setPen(QtGui.QPen(QtGui.QColor(T["grid"]), 1, QtCore.Qt.DotLine))
            p.drawLine(QtCore.QPointF(r.left(), Y(v)), QtCore.QPointF(r.right(), Y(v)))
            p.setPen(QtGui.QColor(T["dim"]))
            p.drawText(QtCore.QRectF(0, Y(v) - 7, 36, 14), QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter, f"{v:g} s")
            v += st
        n = len(ROOM_BANDS)
        bw = r.width() / n
        if not self.rt:
            p.setPen(QtGui.QColor(T["dim"]))
            p.drawText(r, QtCore.Qt.AlignCenter | QtCore.Qt.TextWordWrap,
                       "No reverb measurement yet. Follow the steps on the left.")
        for i, fc in enumerate(ROOM_BANDS):
            x0 = r.left() + i * bw
            p.setPen(QtGui.QColor(T["dim"]))
            p.drawText(QtCore.QRectF(x0, r.bottom() + 2, bw, 14), QtCore.Qt.AlignCenter, ROOM_BAND_LABELS[i])
            d = self.rt.get(fc)
            if not d:
                continue
            if not d.get("rt"):
                p.drawText(QtCore.QRectF(x0, r.bottom() - 18, bw, 16), QtCore.Qt.AlignCenter, "—")
                continue
            col = {"good": T["accent"], "ok": T["accent"], "rough": T["yellow"]}.get(d["q"], T["dim"])
            br = QtCore.QRectF(x0 + bw * 0.18, Y(d["rt"]), bw * 0.64, r.bottom() - Y(d["rt"]))
            p.fillRect(br, QtGui.QColor(col))
            p.setPen(QtGui.QColor(T["fg"]))
            p.drawText(QtCore.QRectF(x0, Y(d["rt"]) - 15, bw, 14), QtCore.Qt.AlignCenter, f"{d['rt']:.2f}")
        p.setPen(QtGui.QColor(T["dim"]))
        p.drawText(QtCore.QRectF(r.left(), r.bottom() + 16, r.width(), 14), QtCore.Qt.AlignCenter,
                   "octave band (Hz) · bass on the left, treble on the right")


class StiScale(QtWidgets.QWidget):
    """0-1 STI scale with the rating bands and a marker for each seat."""
    def __init__(self):
        super().__init__()
        self.marks = []
        self.setMinimumHeight(54)

    def set(self, marks):
        self.marks = marks
        self.update()

    def paintEvent(self, _):
        p = QtGui.QPainter(self)
        p.setRenderHint(QtGui.QPainter.Antialiasing)
        r = QtCore.QRectF(self.rect().adjusted(8, 18, -8, -16))
        f = p.font(); f.setPointSize(8); p.setFont(f)
        bands = [(0, 0.30, T["red"], "Bad"), (0.30, 0.45, "#e8833a", "Poor"), (0.45, 0.60, T["yellow"], "Fair"),
                 (0.60, 0.75, T["green"], "Good"), (0.75, 1.0, "#2fb67c", "Excellent")]
        X = lambda v: r.left() + v * r.width()
        for lo, hi, col, lab in bands:
            c = QtGui.QColor(col); c.setAlpha(170)
            p.fillRect(QtCore.QRectF(X(lo), r.top(), X(hi) - X(lo), r.height()), c)
            p.setPen(QtGui.QColor("#101418"))
            p.drawText(QtCore.QRectF(X(lo), r.top(), X(hi) - X(lo), r.height()), QtCore.Qt.AlignCenter, lab)
        p.setPen(QtGui.QColor(T["dim"]))
        for v in (0, 0.3, 0.45, 0.6, 0.75, 1.0):
            p.drawText(QtCore.QRectF(X(v) - 15, r.bottom() + 1, 30, 14), QtCore.Qt.AlignCenter, f"{v:g}")
        for v, lab in self.marks:
            p.setPen(QtGui.QPen(QtGui.QColor(T["fg"]), 2))
            p.drawLine(QtCore.QPointF(X(v), r.top() - 3), QtCore.QPointF(X(v), r.bottom() + 1))
            p.drawText(QtCore.QRectF(X(v) - 60, 0, 120, 16), QtCore.Qt.AlignCenter, lab)


# Room layouts for the seat map: sizes in feet, x across the room, y from the stage wall to the back.
# Item types: stage, pews (a block of rows; each row split into `parts` clickable spots), seat (one spot),
# speaker / sub / fill (drawn, not clickable), mix (the mix position: clickable), area (a shaded zone),
# label (text only).
ROOM_LAYOUTS = {
    "Example church": {
        "width": 64, "depth": 96,
        "items": [
            {"type": "stage", "x": 8, "y": 0, "w": 48, "h": 18, "label": "Stage"},
            {"type": "speaker", "x": 9, "y": 19, "label": "Main L"},
            {"type": "speaker", "x": 55, "y": 19, "label": "Main R"},
            {"type": "sub", "x": 32, "y": 19, "label": "Sub"},
            {"type": "fill", "x": 22, "y": 19, "label": "Front fill"},
            {"type": "fill", "x": 42, "y": 19, "label": "Front fill"},
            {"type": "pews", "id": "L", "label": "Left", "x": 4, "y": 28, "w": 24, "rows": 12, "pitch": 4.2,
             "parts": 2},
            {"type": "pews", "id": "R", "label": "Right", "x": 36, "y": 28, "w": 24, "rows": 12, "pitch": 4.2,
             "parts": 2},
            {"type": "label", "x": 32, "y": 50, "label": "Aisle"},
            {"type": "mix", "x": 27, "y": 82, "w": 10, "h": 6, "label": "Mix position"},
            {"type": "area", "x": 0, "y": 80, "w": 64, "h": 16, "label": "Under balcony"},
            {"type": "speaker", "x": 10, "y": 79, "label": "Delay L"},
            {"type": "speaker", "x": 54, "y": 79, "label": "Delay R"},
        ],
    },
}
GRID_LAYOUT = "Simple grid"
PART_NAMES = {1: [""], 2: ["left", "right"], 3: ["left", "center", "right"], 4: ["far left", "left", "right", "far right"]}


def layout_spots(lay):
    """Clickable spots of a layout: [(key, label, (x, y, w, h) in feet)]."""
    out = []
    for it in lay.get("items", []):
        t = it.get("type")
        if t == "pews":
            n, parts = int(it.get("rows", 1)), max(1, int(it.get("parts", 1)))
            names = PART_NAMES.get(parts, [str(i + 1) for i in range(parts)])
            ph = it.get("pitch", 3.0)
            for r in range(n):
                y = it["y"] + r * ph
                for j in range(parts):
                    w = it["w"] / parts
                    lab = f"{it.get('label', '')} pew {r + 1}{(' ' + names[j]) if names[j] else ''}".strip()
                    out.append((f"{it.get('id', it.get('label', 'P'))}{r + 1}.{j}", lab,
                                (it["x"] + j * w, y, w, ph * 0.72)))
        elif t in ("seat", "mix"):
            out.append((it.get("id", it.get("label", "seat")), it.get("label", "Seat"),
                        (it["x"], it["y"], it.get("w", 3), it.get("h", 3))))
    return out


class SeatMap(QtWidgets.QWidget):
    """Bird's-eye seating plan: a simple grid, or a drawn room layout (stage, pews, speakers, mix position).
    Click a spot to say where the mic is; measured spots are coloured by the chosen metric."""
    seatClicked = QtCore.Signal(str, str)        # key, label
    itemDrawn = QtCore.Signal(str, float, float, float, float)     # type, x, y, w, h (feet): edit mode
    itemDelete = QtCore.Signal(int)                                 # index into layout["items"]
    itemMoved = QtCore.Signal()
    RECT_TYPES = ("stage", "pews", "area", "mix", "seat")
    POINT_TYPES = ("speaker", "sub", "fill", "label")

    def __init__(self):
        super().__init__()
        self.rows, self.cols = 8, 10
        self.layout_data = None                   # None = simple grid
        self.backdrop = None                      # QImage under the layout (a photo or floor plan)
        self.edit_tool = None                     # None = measure mode; "move" or an item type = edit mode
        self._drag = None
        self.sel = None
        self.values = {}            # key -> (text, colour, name)
        self.setMinimumHeight(260)
        self.setMouseTracking(True)
        self.setCursor(QtCore.Qt.PointingHandCursor)

    # ---- geometry
    def _grid_geom(self):
        r = QtCore.QRectF(self.rect().adjusted(10, 34, -10, -8))
        return r, r.width() / self.cols, r.height() / self.rows

    def _scale(self):
        lay = self.layout_data
        W, D = float(lay.get("width", 60)), float(lay.get("depth", 90))
        area = QtCore.QRectF(self.rect().adjusted(8, 8, -8, -8))
        k = min(area.width() / W, area.height() / D)
        ox = area.left() + (area.width() - W * k) / 2
        oy = area.top() + (area.height() - D * k) / 2
        return k, ox, oy, W, D

    def _rect(self, x, y, w, h):
        k, ox, oy, _, _ = self._scale()
        return QtCore.QRectF(ox + x * k, oy + y * k, w * k, h * k)

    def to_ft(self, pt):
        k, ox, oy, W, D = self._scale()
        return min(max((pt.x() - ox) / k, 0), W), min(max((pt.y() - oy) / k, 0), D)

    @staticmethod
    def item_box(it):
        """Bounding box of a layout item in feet."""
        t = it.get("type")
        if t == "pews":
            return it["x"], it["y"], it["w"], it.get("rows", 1) * it.get("pitch", 3.0)
        if t in SeatMap.POINT_TYPES:
            return it["x"] - 2.5, it["y"] - 2.5, 5, 5
        return it["x"], it["y"], it.get("w", 3), it.get("h", 3)

    def _item_at(self, pt):
        items = (self.layout_data or {}).get("items", [])
        x, y = self.to_ft(pt)
        best = None
        for i, it in enumerate(items):
            bx, by, bw, bh = self.item_box(it)
            if bx <= x <= bx + bw and by <= y <= by + bh:
                if best is None or bw * bh < best[1]:          # the smallest item under the pointer wins
                    best = (i, bw * bh)
        return None if best is None else best[0]

    def spots(self):
        """[(key, label, QRectF)] in widget coordinates."""
        if self.layout_data is None:
            r, cw, ch = self._grid_geom()
            return [(f"g:{rr},{cc}", f"Row {rr + 1} seat {cc + 1}",
                     QtCore.QRectF(r.left() + cc * cw + 2, r.top() + rr * ch + 2, cw - 4, ch - 4))
                    for rr in range(self.rows) for cc in range(self.cols)]
        return [(k, lab, self._rect(*xywh)) for k, lab, xywh in layout_spots(self.layout_data)]

    def _hit(self, pt):
        for key, lab, rect in self.spots():
            if rect.contains(pt):
                return key, lab
        return None

    def mousePressEvent(self, ev):
        pt = ev.position()
        if self.edit_tool and self.layout_data is not None:
            if ev.button() == QtCore.Qt.RightButton:
                i = self._item_at(pt)
                if i is not None:
                    self.itemDelete.emit(i)
                return
            if self.edit_tool == "move":
                i = self._item_at(pt)
                if i is not None:
                    it = self.layout_data["items"][i]
                    x, y = self.to_ft(pt)
                    self._drag = ("move", i, x - it["x"], y - it["y"])
                return
            x, y = self.to_ft(pt)
            if self.edit_tool in self.POINT_TYPES:
                self.itemDrawn.emit(self.edit_tool, x, y, 0, 0)
            else:
                self._drag = ("draw", x, y, x, y)
            return
        h = self._hit(pt)
        if h:
            self.sel = h[0]
            self.seatClicked.emit(*h)
            self.update()

    def mouseReleaseEvent(self, ev):
        d, self._drag = self._drag, None
        if not d:
            return
        if d[0] == "draw":
            x0, y0, x1, y1 = d[1], d[2], *self.to_ft(ev.position())
            x, y, w, h = min(x0, x1), min(y0, y1), abs(x1 - x0), abs(y1 - y0)
            if w < 1.5 or h < 1.5:                       # a click, not a drag: a sensible default size
                w, h = {"stage": (30, 12), "pews": (20, 30), "area": (30, 15), "mix": (8, 5)}.get(self.edit_tool, (4, 4))
                x, y = x0 - w / 2, y0 - h / 2
            self.itemDrawn.emit(self.edit_tool, round(x, 1), round(y, 1), round(w, 1), round(h, 1))
        else:
            self.itemMoved.emit()
        self.update()

    def mouseMoveEvent(self, ev):
        if self._drag:
            if self._drag[0] == "draw":
                self._drag = ("draw", self._drag[1], self._drag[2], *self.to_ft(ev.position()))
            else:
                _, i, dx, dy = self._drag
                x, y = self.to_ft(ev.position())
                it = self.layout_data["items"][i]
                it["x"], it["y"] = round(x - dx, 1), round(y - dy, 1)
            self.update()
            return
        if self.edit_tool:
            self.setToolTip("Drag to move · right-click to delete" if self.edit_tool == "move" else
                            "Click or drag to place · right-click an item to delete it")
            return
        h = self._hit(ev.position())
        v = self.values.get(h[0]) if h else None
        self.setToolTip(f"{h[1]}" + (f"\n{v[2]}: {v[0]}" if v else "") if h else "")

    # ---- painting
    def paintEvent(self, _):
        p = QtGui.QPainter(self)
        p.setRenderHint(QtGui.QPainter.Antialiasing)
        f = p.font(); f.setPointSize(8); p.setFont(f)
        if self.layout_data is None:
            stage = QtCore.QRectF(self.width() * 0.2, 4, self.width() * 0.6, 22)
            p.setBrush(QtGui.QColor(T["btn"])); p.setPen(QtGui.QColor(T["btn_border"]))
            p.drawRoundedRect(stage, 6, 6)
            p.setPen(QtGui.QColor(T["dim"]))
            p.drawText(stage, QtCore.Qt.AlignCenter, "STAGE")
        else:
            self._paint_layout(p)
        for key, lab, cell in self.spots():
            v = self.values.get(key)
            p.setPen(QtCore.Qt.NoPen)
            empty = QtGui.QColor(T["track"])
            if self.backdrop is not None and self.layout_data is not None:
                empty.setAlpha(110)                  # let the photo / floor plan show through
            p.setBrush(QtGui.QColor(v[1]) if v else empty)
            p.drawRoundedRect(cell, 3, 3)
            if self.layout_data is not None and not v:
                p.setPen(QtGui.QPen(QtGui.QColor(T["grid"]), 1)); p.setBrush(QtCore.Qt.NoBrush)
                p.drawRoundedRect(cell, 3, 3)
            if v:
                p.setPen(QtGui.QColor("#101418"))
                fb = p.font(); fb.setBold(True); p.setFont(fb)
                p.drawText(cell, QtCore.Qt.AlignCenter, v[0])
                fb.setBold(False); p.setFont(fb)
            if self.sel == key:
                p.setBrush(QtCore.Qt.NoBrush)
                p.setPen(QtGui.QPen(QtGui.QColor(T["accent"]), 3))
                p.drawRoundedRect(cell.adjusted(-1, -1, 1, 1), 4, 4)
                if not v:
                    p.drawText(cell, QtCore.Qt.AlignCenter, "🎤")

    def _paint_layout(self, p):
        k, ox, oy, W, D = self._scale()
        room = QtCore.QRectF(ox, oy, W * k, D * k)
        p.setPen(QtGui.QPen(QtGui.QColor(T["btn_border"]), 2)); p.setBrush(QtGui.QColor(T["bg"]))
        p.drawRect(room)
        if self.backdrop is not None and not self.backdrop.isNull():
            p.setOpacity(0.55 if self.edit_tool else 0.35)
            p.drawImage(room, self.backdrop)
            p.setOpacity(1.0)
        if self._drag and self._drag[0] == "draw":
            _, x0, y0, x1, y1 = self._drag
            p.setPen(QtGui.QPen(QtGui.QColor(T["accent"]), 2, QtCore.Qt.DashLine)); p.setBrush(QtCore.Qt.NoBrush)
            p.drawRect(self._rect(min(x0, x1), min(y0, y1), abs(x1 - x0), abs(y1 - y0)))
        dim = QtGui.QColor(T["dim"])
        for it in self.layout_data.get("items", []):
            t = it.get("type")
            if t == "area":
                c = QtGui.QColor(T["accent"]); c.setAlpha(22)
                r = self._rect(it["x"], it["y"], it["w"], it["h"])
                p.fillRect(r, c)
                p.setPen(dim)
                p.drawText(r.adjusted(4, 2, -4, -2), QtCore.Qt.AlignLeft | QtCore.Qt.AlignBottom, it.get("label", ""))
            elif t == "stage":
                r = self._rect(it["x"], it["y"], it["w"], it["h"])
                p.setBrush(QtGui.QColor(T["btn"])); p.setPen(QtGui.QColor(T["btn_border"]))
                p.drawRoundedRect(r, 6, 6)
                p.setPen(dim)
                p.drawText(r, QtCore.Qt.AlignCenter, it.get("label", "Stage").upper())
            elif t == "pews":
                p.setPen(dim)
                p.drawText(self._rect(it["x"], it["y"] - 4, it["w"], 4), QtCore.Qt.AlignCenter, it.get("label", ""))
            elif t == "label":
                p.setPen(dim)
                c = self._rect(it["x"], it["y"], 0, 0).topLeft()
                p.drawText(QtCore.QRectF(c.x() - 60, c.y() - 8, 120, 16), QtCore.Qt.AlignCenter, it.get("label", ""))
            elif t in ("speaker", "sub", "fill"):
                c = self._rect(it["x"], it["y"], 0, 0).topLeft()
                s = max(5.0, k * (2.2 if t == "sub" else 1.6))
                col = QtGui.QColor({"speaker": T["accent"], "sub": "#b07cf0", "fill": "#3fc1c9"}[t])
                p.setBrush(col); p.setPen(QtCore.Qt.NoPen)
                if t == "sub":
                    p.drawRoundedRect(QtCore.QRectF(c.x() - s, c.y() - s * 0.6, 2 * s, 1.2 * s), 2, 2)
                else:
                    tri = QtGui.QPolygonF([QtCore.QPointF(c.x() - s, c.y() - s * 0.6),
                                           QtCore.QPointF(c.x() + s, c.y() - s * 0.6),
                                           QtCore.QPointF(c.x(), c.y() + s * 0.8)])
                    p.drawPolygon(tri)
                p.setPen(dim)
                p.drawText(QtCore.QRectF(c.x() - 50, c.y() + s * 0.8, 100, 14), QtCore.Qt.AlignCenter,
                           it.get("label", ""))


class RoomPanel(QtWidgets.QWidget):
    """Room acoustics: reverb time, room EQ, bass modes, speech clarity, phase / alignment and a seat map,
    all from short pink-noise measurements made through your own speakers."""
    LEAD = 3.0             # seconds of silence before the noise: the background-noise measurement

    def __init__(self, main):
        super().__init__()
        self.main = main
        rc = main.cfg.setdefault("room", {})
        self.rc = rc
        self.seats = list(rc.get("seats", []))      # measured seats (summaries; impulse responses only in memory)
        self.irs = {}                                # seat id -> impulse response (this run only)
        self.pops = []                               # balloon-pop RT results
        self.phase = None                            # last A / B / both result
        self.cap = None                              # measurement in progress
        self.listen = None                           # balloon-pop listening state
        v = QtWidgets.QVBoxLayout(self); v.setContentsMargins(4, 2, 4, 4); v.setSpacing(6)
        # ---- measure strip (shared by every tab)
        box = QtWidgets.QFrame(); box.setObjectName("roommeasure")
        box.setStyleSheet(f"QFrame#roommeasure {{ border:1px solid {T['btn_border']}; border-radius:8px; }}")
        hb = QtWidgets.QHBoxLayout(box); hb.setContentsMargins(8, 6, 8, 6)
        self.noise = NoiseControls(main)
        self.noise.noise.setCurrentText("Full-band pink (20 Hz - 20 kHz)")
        self.noise.play_text = "▶  Play steady noise"
        self.noise.play.setText(self.noise.play_text)
        self.noise.play.setToolTip("Play steady pink noise to set the PA level (about 85-90 dBA at the mic)")
        hb.addWidget(self.noise, 3)
        right = QtWidgets.QGridLayout()
        self.seat_name = QtWidgets.QLineEdit(); self.seat_name.setPlaceholderText("Seat name, e.g. Mix position")
        self.seat_pos = QtWidgets.QLabel("Map: not placed")
        self.seat_pos.setStyleSheet(f"color:{T['dim']}; font-weight:400;")
        self.meas_btn = QtWidgets.QPushButton("●  Measure this seat")
        self.meas_btn.setStyleSheet("font-weight:700; padding:6px 14px;")
        self.meas_btn.clicked.connect(self.measure_seat)
        self.prog = QtWidgets.QProgressBar(); self.prog.setRange(0, 100); self.prog.setValue(0)
        self.prog.setTextVisible(False); self.prog.setMaximumHeight(8)
        self.live = QtWidgets.QLabel("Meter off")
        self.live.setStyleSheet(f"{MONO} font-weight:400;")
        right.addWidget(QtWidgets.QLabel("Seat"), 0, 0); right.addWidget(self.seat_name, 0, 1)
        right.addWidget(self.seat_pos, 1, 1)
        right.addWidget(self.meas_btn, 2, 0, 1, 2)
        right.addWidget(self.prog, 3, 0, 1, 2)
        right.addWidget(self.live, 4, 0, 1, 2)
        hb.addLayout(right, 2)
        v.addWidget(box)
        # ---- tabs
        self.tabs = QtWidgets.QTabWidget()
        self.tabs.setDocumentMode(True)
        v.addWidget(self.tabs, 1)
        self._tab_start()
        self._tab_rt()
        self._tab_eq()
        self._tab_bass()
        self._tab_sti()
        self._tab_phase()
        self._tab_map()
        self.tabs.setCurrentIndex(min(rc.get("tab", 0), self.tabs.count() - 1))
        self.tabs.currentChanged.connect(lambda i: rc.__setitem__("tab", i))
        self.timer = QtCore.QTimer(self); self.timer.timeout.connect(self.poll); self.timer.start(100)
        self.refresh_all()

    # ---------- layout helpers
    def _howto_tab(self, title, key):
        """A tab with the how-to steps on the left and a content column on the right."""
        w = QtWidgets.QWidget()
        h = QtWidgets.QHBoxLayout(w); h.setContentsMargins(0, 6, 0, 0)
        sp = QtWidgets.QSplitter(QtCore.Qt.Horizontal)
        how = QtWidgets.QTextBrowser(); how.setHtml(ROOM_HOWTO[key]); how.setOpenExternalLinks(True)
        how.setStyleSheet("font-size:10.5pt;")
        how.setMinimumWidth(170)
        sp.addWidget(how)
        sc = QtWidgets.QScrollArea(); sc.setWidgetResizable(True); sc.setFrameShape(QtWidgets.QFrame.NoFrame)
        content = QtWidgets.QWidget()
        lay = QtWidgets.QVBoxLayout(content); lay.setContentsMargins(6, 0, 2, 0)
        sc.setWidget(content)
        sp.addWidget(sc)
        sp.setStretchFactor(0, 2); sp.setStretchFactor(1, 5)
        sp.setSizes([280, 700])
        h.addWidget(sp)
        self.tabs.addTab(w, title)
        return lay

    @staticmethod
    def _tips_label():
        l = QtWidgets.QLabel(); l.setWordWrap(True); l.setTextFormat(QtCore.Qt.RichText)
        l.setStyleSheet("font-weight:400; font-size:10.5pt;")
        return l

    @staticmethod
    def _tips_html(lines):
        col = {"✓": T["green"], "⚠": T["yellow"], "ℹ": T["accent"], "✗": T["red"]}
        return "".join(f"<p style='margin:3px 0'><span style='color:{col.get(i, T['fg'])}; font-weight:700'>{i}</span>"
                       f"&nbsp; {t}</p>" for i, t in lines)

    def _big(self, text="—"):
        l = QtWidgets.QLabel(text)
        l.setStyleSheet(f"font-size:20pt; font-weight:700; {MONO}")
        return l

    # ---------- tabs
    def _tab_start(self):
        lay = self._howto_tab("Start here", "start")
        lay.addWidget(QtWidgets.QLabel("Seats measured"))
        self.seat_list = QtWidgets.QTreeWidget()
        self.seat_list.setHeaderLabels(["Seat", "When", "Level", "Reverb (mid)", "Speech (STI)", "Noise floor"])
        self.seat_list.setRootIsDecorated(False)
        self.seat_list.setMinimumHeight(150)
        lay.addWidget(self.seat_list, 1)
        row = QtWidgets.QHBoxLayout()
        dl = QtWidgets.QPushButton("Delete selected"); dl.clicked.connect(self.delete_seat)
        clr = QtWidgets.QPushButton("Clear all"); clr.clicked.connect(self.clear_seats)
        ex = QtWidgets.QPushButton("Export CSV…"); ex.clicked.connect(self.export_csv)
        row.addWidget(dl); row.addWidget(clr); row.addStretch(); row.addWidget(ex)
        lay.addLayout(row)
        self.start_tips = self._tips_label()
        lay.addWidget(self.start_tips)

    def _tab_rt(self):
        lay = self._howto_tab("Reverb (RT60)", "rt")
        row = QtWidgets.QHBoxLayout()
        self.rt_src = QtWidgets.QComboBox(); self.rt_src.addItems(["Seat measurements (speakers)", "Balloon pops"])
        self.rt_src.currentIndexChanged.connect(self.refresh_rt)
        self.rt_style = QtWidgets.QComboBox(); self.rt_style.addItems(list(RT_STYLES))
        self.rt_style.setCurrentText(self.rc.get("style", list(RT_STYLES)[0]))
        self.rt_style.currentTextChanged.connect(lambda t: (self.rc.__setitem__("style", t), self.refresh_rt()))
        row.addWidget(QtWidgets.QLabel("From")); row.addWidget(self.rt_src)
        row.addSpacing(12); row.addWidget(QtWidgets.QLabel("Room style")); row.addWidget(self.rt_style, 1)
        lay.addLayout(row)
        prow = QtWidgets.QHBoxLayout()
        self.pop_btn = QtWidgets.QPushButton("🎈  Listen for pops"); self.pop_btn.setCheckable(True)
        self.pop_btn.clicked.connect(self.toggle_listen)
        self.pop_sim = QtWidgets.QPushButton("Simulate a pop"); self.pop_sim.clicked.connect(self.sim_pop)
        self.pop_lbl = QtWidgets.QLabel("")
        self.pop_lbl.setStyleSheet("font-weight:400;")
        pclr = QtWidgets.QPushButton("Clear pops"); pclr.clicked.connect(lambda: (self.pops.clear(), self.refresh_rt()))
        prow.addWidget(self.pop_btn); prow.addWidget(self.pop_sim); prow.addWidget(self.pop_lbl, 1); prow.addWidget(pclr)
        self.pop_row = QtWidgets.QWidget(); self.pop_row.setLayout(prow)
        lay.addWidget(self.pop_row)
        top = QtWidgets.QHBoxLayout()
        self.rt_big = self._big()
        sub = QtWidgets.QLabel("mid-range reverb time\n(500 Hz - 1 kHz)"); sub.setStyleSheet(f"color:{T['dim']}; font-weight:400;")
        top.addWidget(self.rt_big); top.addWidget(sub); top.addStretch()
        lay.addLayout(top)
        self.rt_bars = RtBars()
        lay.addWidget(self.rt_bars, 1)
        self.rt_table = QtWidgets.QLabel(); self.rt_table.setTextFormat(QtCore.Qt.RichText)
        self.rt_table.setStyleSheet("font-weight:400;")
        lay.addWidget(self.rt_table)
        self.rt_tips = self._tips_label()
        lay.addWidget(self.rt_tips)

    def _tab_eq(self):
        lay = self._howto_tab("Room EQ", "eq")
        row = QtWidgets.QHBoxLayout()
        self.eq_target = QtWidgets.QComboBox(); self.eq_target.addItems(list(EQ_TARGETS))
        self.eq_target.setCurrentText(self.rc.get("target", "Live / worship house curve"))
        self.eq_max = QtWidgets.QSpinBox(); self.eq_max.setRange(1, 16); self.eq_max.setValue(self.rc.get("max_filters", 8))
        self.eq_boost = QtWidgets.QDoubleSpinBox(); self.eq_boost.setRange(0, 6); self.eq_boost.setDecimals(1)
        self.eq_boost.setSuffix(" dB"); self.eq_boost.setValue(self.rc.get("max_boost", 3.0))
        row.addWidget(QtWidgets.QLabel("Target")); row.addWidget(self.eq_target, 1)
        row.addWidget(QtWidgets.QLabel("Filters")); row.addWidget(self.eq_max)
        row.addWidget(QtWidgets.QLabel("Max boost")); row.addWidget(self.eq_boost)
        for w in (self.eq_target,):
            w.currentTextChanged.connect(self.refresh_eq)
        self.eq_max.valueChanged.connect(self.refresh_eq); self.eq_boost.valueChanged.connect(self.refresh_eq)
        lay.addLayout(row)
        self.eq_plot = RoomPlot(ylim=(-15, 15), empty="Measure 3-6 seats to see the room's average response here")
        lay.addWidget(self.eq_plot, 1)
        self.eq_table = QtWidgets.QTreeWidget()
        self.eq_table.setHeaderLabels(["#", "Type", "Frequency", "Gain", "Q", "Why"])
        self.eq_table.setRootIsDecorated(False); self.eq_table.setMinimumHeight(120)
        lay.addWidget(self.eq_table)
        r2 = QtWidgets.QHBoxLayout()
        cp = QtWidgets.QPushButton("Copy filters as text"); cp.clicked.connect(self.copy_eq)
        r2.addStretch(); r2.addWidget(cp)
        lay.addLayout(r2)
        self.eq_tips = self._tips_label()
        lay.addWidget(self.eq_tips)

    def _tab_bass(self):
        lay = self._howto_tab("Bass && modes", "bass")
        row = QtWidgets.QHBoxLayout()
        dims = self.rc.get("dims", [80.0, 50.0, 20.0])
        self.dim = []
        for lab, val in zip(("Length", "Width", "Height"), dims):
            sb = QtWidgets.QDoubleSpinBox(); sb.setRange(5, 500); sb.setDecimals(1); sb.setValue(val)
            sb.valueChanged.connect(self.refresh_bass)
            row.addWidget(QtWidgets.QLabel(lab)); row.addWidget(sb)
            self.dim.append(sb)
        self.dim_unit = QtWidgets.QComboBox(); self.dim_unit.addItems(["ft", "m"])
        self.dim_unit.setCurrentText(self.rc.get("units", "ft"))
        self.dim_unit.currentTextChanged.connect(self.refresh_bass)
        row.addWidget(self.dim_unit); row.addStretch()
        lay.addLayout(row)
        self.bass_plot = RoomPlot(xlim=(20, 300), ylim=(-20, 15),
                                  empty="Measure a few seats to see the bass response here")
        lay.addWidget(self.bass_plot, 1)
        self.bass_tips = self._tips_label()
        lay.addWidget(self.bass_tips)
        self.mode_lbl = QtWidgets.QLabel(); self.mode_lbl.setWordWrap(True)
        self.mode_lbl.setStyleSheet(f"color:{T['dim']}; font-weight:400;")
        lay.addWidget(self.mode_lbl)

    def _tab_sti(self):
        lay = self._howto_tab("Speech (STI)", "sti")
        row = QtWidgets.QHBoxLayout()
        self.sti_level = QtWidgets.QDoubleSpinBox(); self.sti_level.setRange(50, 95); self.sti_level.setDecimals(0)
        self.sti_level.setSuffix(" dBA"); self.sti_level.setValue(self.rc.get("speech_level", 70))
        self.sti_level.valueChanged.connect(self.refresh_sti)
        row.addWidget(QtWidgets.QLabel("Speech level at the seats")); row.addWidget(self.sti_level); row.addStretch()
        lay.addLayout(row)
        top = QtWidgets.QHBoxLayout()
        self.sti_big = self._big()
        self.sti_sub = QtWidgets.QLabel("average STI"); self.sti_sub.setStyleSheet(f"color:{T['dim']}; font-weight:400;")
        top.addWidget(self.sti_big); top.addWidget(self.sti_sub); top.addStretch()
        lay.addLayout(top)
        self.sti_scale = StiScale()
        lay.addWidget(self.sti_scale)
        self.sti_table = QtWidgets.QTreeWidget()
        self.sti_table.setHeaderLabels(["Seat", "STI", "Rating", "Weakest band", "Speech vs noise"])
        self.sti_table.setRootIsDecorated(False); self.sti_table.setMinimumHeight(110)
        lay.addWidget(self.sti_table, 1)
        self.sti_tips = self._tips_label()
        lay.addWidget(self.sti_tips)

    def _tab_phase(self):
        lay = self._howto_tab("Phase && alignment", "phase")
        g = QtWidgets.QGridLayout()
        self.ph_a = QtWidgets.QComboBox(); self.ph_a.addItems(SPEAKER_CHANNELS)
        self.ph_b = QtWidgets.QComboBox(); self.ph_b.addItems(SPEAKER_CHANNELS)
        self.ph_a.setCurrentText(self.rc.get("ph_a", "Left only")); self.ph_b.setCurrentText(self.rc.get("ph_b", "Output 3"))
        self.ph_an = QtWidgets.QLineEdit(self.rc.get("ph_an", "Mains")); self.ph_bn = QtWidgets.QLineEdit(self.rc.get("ph_bn", "Sub"))
        g.addWidget(QtWidgets.QLabel("A"), 0, 0); g.addWidget(self.ph_a, 0, 1); g.addWidget(self.ph_an, 0, 2)
        g.addWidget(QtWidgets.QLabel("B"), 1, 0); g.addWidget(self.ph_b, 1, 1); g.addWidget(self.ph_bn, 1, 2)
        self.ph_btn = QtWidgets.QPushButton("●  Measure A / B / both"); self.ph_btn.setStyleSheet("font-weight:700;")
        self.ph_btn.clicked.connect(self.measure_phase)
        g.addWidget(self.ph_btn, 0, 3, 2, 1)
        g.setColumnStretch(2, 1)
        lay.addLayout(g)
        self.ph_plot = RoomPlot(xlim=(20, 2000), ylim=(-30, 10), empty="Measure A / B / both to compare them here")
        lay.addWidget(self.ph_plot, 1)
        self.ph_tips = self._tips_label()
        lay.addWidget(self.ph_tips)
        hdr = QtWidgets.QLabel("Echo / comb check (last seat measured)")
        lay.addWidget(hdr)
        self.echo_tips = self._tips_label()
        lay.addWidget(self.echo_tips)

    def _tab_map(self):
        lay = self._howto_tab("Seat map", "map")
        row = QtWidgets.QHBoxLayout()
        self.map_room = QtWidgets.QComboBox()
        self.map_room.setToolTip("Which room's seating plan to show and measure in")
        self.map_room.currentTextChanged.connect(self.set_layout)
        self.map_metric = QtWidgets.QComboBox()
        self.map_metric.addItems(["Level vs. mix position", "Speech clarity (STI)", "Reverb time (mid)", "Bass vs. mids"])
        self.map_metric.currentIndexChanged.connect(self.refresh_map)
        self.map_rows = QtWidgets.QSpinBox(); self.map_rows.setRange(2, 30); self.map_rows.setValue(self.rc.get("rows", 8))
        self.map_cols = QtWidgets.QSpinBox(); self.map_cols.setRange(2, 30); self.map_cols.setValue(self.rc.get("cols", 10))
        for sb in (self.map_rows, self.map_cols):
            sb.valueChanged.connect(self.refresh_map)
        row.addWidget(QtWidgets.QLabel("Room")); row.addWidget(self.map_room, 2)
        row.addWidget(QtWidgets.QLabel("Colour by")); row.addWidget(self.map_metric, 2)
        self.grid_box = QtWidgets.QWidget()
        gb = QtWidgets.QHBoxLayout(self.grid_box); gb.setContentsMargins(0, 0, 0, 0)
        gb.addWidget(QtWidgets.QLabel("Rows")); gb.addWidget(self.map_rows)
        gb.addWidget(QtWidgets.QLabel("Columns")); gb.addWidget(self.map_cols)
        row.addWidget(self.grid_box)
        lay.addLayout(row)
        # room-layout tools: new room, photo / floor plan backdrop, edit mode with item palette
        r2 = QtWidgets.QHBoxLayout()
        new = QtWidgets.QPushButton("＋ New room…"); new.clicked.connect(self.new_room)
        self.photo_btn = QtWidgets.QPushButton("🖼  Photo / floor plan…"); self.photo_btn.clicked.connect(self.load_backdrop)
        self.edit_btn = QtWidgets.QPushButton("✎  Edit layout"); self.edit_btn.setCheckable(True)
        self.edit_btn.toggled.connect(self.toggle_edit)
        self.del_room_btn = QtWidgets.QPushButton("Delete room"); self.del_room_btn.clicked.connect(self.delete_room)
        for w in (new, self.photo_btn, self.edit_btn, self.del_room_btn):
            r2.addWidget(w)
        r2.addStretch()
        lay.addLayout(r2)
        self.edit_bar = QtWidgets.QWidget()
        eb = FlowLayout(self.edit_bar)          # wraps onto a second line in a narrow window
        self.tool_grp = QtWidgets.QButtonGroup(self)
        for key, text, tip in (("move", "✥ Move", "Drag things around. Right-click deletes."),
                               ("stage", "Stage", "Drag a box where the stage is"),
                               ("pews", "Pews / chairs", "Drag a box over a block of pews or chair rows"),
                               ("mix", "Mix position", "Drag a box where the sound desk is"),
                               ("seat", "Single seat", "Click a spot you want to measure (a balcony seat, a corner)"),
                               ("speaker", "Speaker", "Click where a main or delay speaker hangs"),
                               ("sub", "Sub", "Click where a subwoofer sits"),
                               ("fill", "Fill", "Click where a front fill or side fill is"),
                               ("area", "Zone", "Drag a shaded zone (balcony, overflow, lobby)"),
                               ("label", "Text", "Click to add a label (Aisle, Balcony, Door)")):
            b = QtWidgets.QPushButton(text); b.setCheckable(True); b.setToolTip(tip)
            b.setProperty("tool", key)
            self.tool_grp.addButton(b)
            eb.addWidget(b)
        self.tool_grp.buttonClicked.connect(lambda b: setattr(self.map, "edit_tool", b.property("tool")))
        self.room_w = QtWidgets.QDoubleSpinBox(); self.room_w.setRange(10, 500); self.room_w.setSuffix(" ft wide")
        self.room_d = QtWidgets.QDoubleSpinBox(); self.room_d.setRange(10, 500); self.room_d.setSuffix(" ft deep")
        for sb in (self.room_w, self.room_d):
            sb.setDecimals(0)
            sb.valueChanged.connect(self.room_size_changed)
        eb.addWidget(self.room_w); eb.addWidget(self.room_d)
        lay.addWidget(self.edit_bar)
        self.edit_bar.hide()
        self.map = SeatMap()
        self.map.seatClicked.connect(self.place_seat)
        self.map.itemDrawn.connect(self.add_layout_item)
        self.map.itemDelete.connect(self.delete_layout_item)
        self.map.itemMoved.connect(self.save_layouts)
        lay.addWidget(self.map, 1)
        self.map_tips = self._tips_label()
        lay.addWidget(self.map_tips)
        self.fill_rooms(self.rc.get("layout", "Example church"))

    # ---------- room layouts
    def user_layouts(self):
        return self.rc.setdefault("layouts", {})

    def all_layouts(self):
        d = dict(ROOM_LAYOUTS)
        d.update(self.user_layouts())
        return d

    def fill_rooms(self, want=None):
        self.map_room.blockSignals(True)
        self.map_room.clear()
        self.map_room.addItems(list(self.user_layouts()) + list(ROOM_LAYOUTS) + [GRID_LAYOUT])
        i = self.map_room.findText(want or "")
        self.map_room.setCurrentIndex(i if i >= 0 else 0)
        self.map_room.blockSignals(False)
        self.set_layout(self.map_room.currentText())

    def cur_layout_name(self):
        return self.map_room.currentText() or GRID_LAYOUT

    def set_layout(self, name):
        self.rc["layout"] = name
        lay = self.all_layouts().get(name)
        mine = name in self.user_layouts()
        self.map.layout_data = lay
        self.map.backdrop = None
        if lay and lay.get("backdrop"):
            img = QtGui.QImage(os.path.join(CFG_DIR, "rooms", lay["backdrop"]))
            self.map.backdrop = None if img.isNull() else img
        self.grid_box.setVisible(lay is None)
        for w in (self.photo_btn, self.edit_btn, self.del_room_btn):
            w.setEnabled(mine)
            w.setToolTip("" if mine else "Built-in rooms can't be changed: press ＋ New room… to make your own")
        if not mine and self.edit_btn.isChecked():
            self.edit_btn.setChecked(False)
        if lay:
            for sb, k in ((self.room_w, "width"), (self.room_d, "depth")):
                sb.blockSignals(True); sb.setValue(lay.get(k, 60)); sb.blockSignals(False)
        self.map.sel = None
        self.cur_pos = None
        self.seat_pos.setText("Map: not placed")
        self.refresh_map()

    def save_layouts(self):
        self.rc["layouts"] = self.user_layouts()
        self.main.save_cfg()
        self.refresh_map()

    def new_room(self):
        names = list(self.user_layouts())
        name = get_text(self, "New room", "Room name (e.g. Sanctuary, Chapel, Youth room):",
                        f"Room {len(names) + 1}")
        if not name:
            return
        name = name.strip()[:40]
        if name in self.all_layouts():
            message(self, "warn", APP_NAME, "There's already a room with that name.")
            return
        start = ask_box(self, "New room", "Start from the example church layout (then move things around), "
                                          "or from an empty room?",
                        QtWidgets.QMessageBox.Yes | QtWidgets.QMessageBox.No)
        base = copy.deepcopy(ROOM_LAYOUTS["Example church"]) if start == QtWidgets.QMessageBox.Yes else \
            {"width": 60, "depth": 90, "items": []}
        self.user_layouts()[name] = base
        self.save_layouts()
        self.fill_rooms(name)
        self.edit_btn.setChecked(True)

    def delete_room(self):
        name = self.cur_layout_name()
        if name not in self.user_layouts():
            return
        if not ask_yes(self, APP_NAME, f"Delete the room “{name}”? Its measured seats stay in the list.",
                       default_yes=False):
            return
        lay = self.user_layouts().pop(name)
        if lay.get("backdrop"):
            try:
                os.remove(os.path.join(CFG_DIR, "rooms", lay["backdrop"]))
            except OSError:
                pass
        self.save_layouts()
        self.fill_rooms()

    def load_backdrop(self):
        name = self.cur_layout_name()
        lay = self.user_layouts().get(name)
        if lay is None:
            return
        path, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Photo or floor plan of the room", os.path.expanduser("~"),
                                                        "Images (*.png *.jpg *.jpeg *.heic *.bmp *.gif *.webp)")
        if not path:
            return
        img = QtGui.QImage(path)
        if img.isNull():
            message(self, "warn", APP_NAME, "Couldn't open that picture. Try saving it as a JPEG or PNG first.")
            return
        # keep it small: a 1600 px JPEG in the settings folder, never inside the app
        if max(img.width(), img.height()) > 1600:
            img = img.scaled(1600, 1600, QtCore.Qt.KeepAspectRatio, QtCore.Qt.SmoothTransformation)
        os.makedirs(os.path.join(CFG_DIR, "rooms"), exist_ok=True)
        fn = re.sub(r"[^A-Za-z0-9_-]+", "_", name) + f"_{int(time.time())}.jpg"
        img.save(os.path.join(CFG_DIR, "rooms", fn), "JPG", 85)
        old = lay.get("backdrop")
        if old and old != fn:
            try:
                os.remove(os.path.join(CFG_DIR, "rooms", old))
            except OSError:
                pass
        lay["backdrop"] = fn
        # match the room's shape to the picture so it isn't stretched
        lay["depth"] = round(lay.get("width", 60) * img.height() / max(img.width(), 1))
        self.save_layouts()
        self.set_layout(name)
        self.edit_btn.setChecked(True)

    def toggle_edit(self, on):
        self.edit_bar.setVisible(on)
        if on:
            b = self.tool_grp.buttons()[0]
            b.setChecked(True)
            self.map.edit_tool = "move"
        else:
            self.map.edit_tool = None
            self.save_layouts()
        self.edit_btn.setText("✓  Done editing" if on else "✎  Edit layout")
        self.refresh_map()

    def room_size_changed(self, *_):
        lay = self.user_layouts().get(self.cur_layout_name())
        if lay is not None:
            lay["width"], lay["depth"] = self.room_w.value(), self.room_d.value()
            self.map.update()

    def add_layout_item(self, kind, x, y, w, h):
        lay = self.user_layouts().get(self.cur_layout_name())
        if lay is None:
            return
        it = dict(type=kind, x=x, y=y)
        if kind in SeatMap.RECT_TYPES:
            it.update(w=w, h=h)
        if kind == "pews":
            d = QtWidgets.QDialog(self); d.setWindowTitle("Pews / chairs")
            f = QtWidgets.QFormLayout(d)
            nm = QtWidgets.QLineEdit(["Left", "Center", "Right", "Balcony", "Side"][
                min(4, sum(1 for i in lay["items"] if i["type"] == "pews"))])
            rows = QtWidgets.QSpinBox(); rows.setRange(1, 60); rows.setValue(max(1, round(h / 3.5)))
            parts = QtWidgets.QComboBox(); parts.addItems(["1 (one spot per row)", "2 (left / right end)",
                                                           "3 (left / center / right)", "4"])
            parts.setCurrentIndex(1 if w < 30 else 2)
            f.addRow("Section name", nm); f.addRow("Rows in this block", rows)
            f.addRow("Measuring spots per row", parts)
            bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok | QtWidgets.QDialogButtonBox.Cancel)
            bb.accepted.connect(d.accept); bb.rejected.connect(d.reject)
            f.addRow(bb)
            if not exec_in_window(d):
                return
            n = rows.value()
            ids = {i.get("id") for i in lay["items"]}
            base = re.sub(r"[^A-Za-z]", "", nm.text())[:3] or "P"
            pid, k = base, 2
            while pid in ids:
                pid, k = f"{base}{k}", k + 1
            it.update(id=pid, label=nm.text().strip() or "Pews", rows=n, pitch=round(h / n, 2),
                      parts=parts.currentIndex() + 1)
            it.pop("h", None)
        elif kind in ("speaker", "sub", "fill", "label"):
            default = {"speaker": "Main", "sub": "Sub", "fill": "Fill", "label": "Aisle"}[kind]
            txt = get_text(self, "Label", "Name it (shows on the map):", default)
            if txt is None:
                return
            it["label"] = txt.strip()[:24]
        elif kind == "stage":
            it["label"] = "Stage"
        elif kind == "mix":
            it.update(label="Mix position", id=f"mix{sum(1 for i in lay['items'] if i['type'] == 'mix') + 1}")
        elif kind == "seat":
            txt = get_text(self, "Seat", "Name this spot (e.g. Balcony front, Overflow):", "Seat")
            if txt is None:
                return
            it.update(label=txt.strip()[:30], id=f"seat{int(time.time() * 1000) % 10 ** 8}")
        elif kind == "area":
            txt = get_text(self, "Zone", "Name the zone (e.g. Balcony, Overflow):", "Balcony")
            if txt is None:
                return
            it["label"] = txt.strip()[:30]
        lay["items"].append(it)
        self.save_layouts()

    def delete_layout_item(self, i):
        lay = self.user_layouts().get(self.cur_layout_name())
        if lay is None or not (0 <= i < len(lay["items"])):
            return
        it = lay["items"][i]
        if ask_yes(self, APP_NAME, f"Delete {it.get('label') or it['type']} from the layout?", default_yes=True):
            del lay["items"][i]
            self.save_layouts()

    # ---------- seat placement
    def place_seat(self, key, label):
        self.cur_pos = (self.cur_layout_name(), key)
        self.seat_pos.setText(f"Map: {label} ({self.cur_layout_name()})")
        self.seat_name.setText(label)

    # ---------- measuring
    def _ensure_running(self):
        if not self.main.running():
            self.main.run_btn.click()
        return self.main.running() and self.main.engine is not None

    def _start_capture(self, kind, groups, period_pow):
        """groups: list of channel lists; sections: which groups play in each section."""
        if self.listen is not None:
            self.toggle_listen(False)
        if self.cap is not None:
            return
        if not self._ensure_running():
            message(self, "warn", APP_NAME, "Turn the meter ON (and pick your mic in Settings) first.")
            return
        nc = self.noise
        nc.stop()
        union = sorted({c for g in groups for c in g})
        player = self.main.noise_player
        try:
            fs_out = player.open(nc.out.currentData(), union)
        except Exception as ex:
            message(self, "error", APP_NAME, f"Could not open the output:\n{ex}")
            return
        P = int(period_pow * fs_out / 48000)
        P = 2 ** int(round(math.log2(P)))
        ref = pink_period(fs_out, P, nc.level.value())
        if kind == "seat":
            sections = [[1] * len(union)]
        else:
            ga, gb = set(groups[0]), set(groups[1])
            sections = [[1 if c in ga else 0 for c in union], [1 if c in gb else 0 for c in union],
                        [1 if c in ga | gb else 0 for c in union]]
        per = np.tile(ref, 3)
        lead = np.zeros((int(self.LEAD * fs_out), len(union)), np.float32)
        parts = [lead] + [np.outer(per, np.array(sec, np.float32)) for sec in sections] + \
                [np.zeros((int(0.3 * fs_out), len(union)), np.float32)]
        buf = np.concatenate(parts).astype(np.float32)
        if len(union) == 1:
            buf = buf[:, 0].copy()
        player.owner = nc
        player.set_buffer(buf, once=True)
        if self.main.sim is not None:
            self.main.sim.inject = player if nc.out.currentData() is None else None
            if kind == "seat":                       # simulator: every seat sounds a little different
                self.main.sim.room = SimRoom(self.main.sim.fs, seed=6 + len(self.seats))
            elif self.main.sim.room is not None:
                self.main.sim.room.state = {}        # no leftover tail from the last measurement
        e = self.main.engine
        e.rec = []
        self.cap = dict(kind=kind, ref=ref, P=P, fs_out=fs_out, n_sec=len(sections), engine=e,
                        t0=time.time(), total=len(buf) / fs_out, done_at=None,
                        name=self.seat_name.text().strip() or f"Seat {len(self.seats) + 1}",
                        pos=getattr(self, "cur_pos", None))
        self.meas_btn.setEnabled(False); self.ph_btn.setEnabled(False)

    def measure_seat(self):
        self._start_capture("seat", [self.noise.channels()], ROOM_P_ROOM)

    def measure_phase(self):
        self.rc.update(ph_a=self.ph_a.currentText(), ph_b=self.ph_b.currentText(),
                       ph_an=self.ph_an.text(), ph_bn=self.ph_bn.text())
        a, b = speaker_chs(self.ph_a.currentText()), speaker_chs(self.ph_b.currentText())
        if set(a) & set(b):
            message(self, "warn", APP_NAME, "A and B must be different outputs (e.g. Left only and Output 3).")
            return
        self._start_capture("phase", [a, b], ROOM_P_PHASE)

    def _finish_capture(self):
        c, self.cap = self.cap, None
        e = c["engine"]
        blocks, e.rec = e.rec or [], None
        player = self.main.noise_player
        player.stop()
        if self.main.sim is not None and self.main.sim.inject is player:
            self.main.sim.inject = None
        self.meas_btn.setEnabled(True); self.ph_btn.setEnabled(True)
        self.prog.setValue(0)
        if not blocks:
            return
        y = np.concatenate(blocks)
        fs = c["fs_out"]
        if e.fs != fs:
            g = math.gcd(int(e.fs), int(fs))
            y = signal.resample_poly(y, fs // g, e.fs // g)
        P = c["P"]
        on = find_onset(y, fs, self.LEAD)
        hs = []
        for k in range(c["n_sec"]):
            s0 = on + (3 * k + 1) * P
            h = periodic_ir(y, c["ref"].astype(float), [s0, s0 + P], fs)
            if h is None:
                message(self, "warn", APP_NAME, "The recording was too short. Try again.")
                return
            hs.append(h)
        pk = int(np.argmax(np.max(np.abs(np.array(hs)), axis=0)))
        hs = [roll_to_peak(h, fs, 0.01, pk)[0] for h in hs]
        off = e.offset
        bg = y[int(0.3 * fs):max(int(0.3 * fs) + fs // 4, on - int(0.2 * fs))]
        sig = y[on + P:on + 3 * P]
        if c["kind"] == "phase":
            self.analyze_phase(hs, fs)
        else:
            # drop the end: the band-limit filter's pre-ringing wraps around there and would read as noise
            self.add_seat(c, hs[0][:int(0.9 * P)], fs, bg, sig, off)

    def add_seat(self, c, h, fs, bg, sig, off):
        bg_oct, sig_oct = band_levels(bg, fs, off), band_levels(sig, fs, off)
        rt = rt_from_ir(h, fs)
        resp = smooth_response(h, fs, 6, GRID_EQ)
        lf = smooth_response(h, fs, 24, GRID_LF)
        mtf = [mtf_from_ir(h, fs, fc).tolist() for fc in STI_BANDS]
        sid = f"s{int(time.time() * 1000)}"
        seat = dict(id=sid, name=c["name"], room=c["pos"][0] if c["pos"] else None,
                    pos=c["pos"][1] if c["pos"] else None,
                    time=datetime.datetime.now().strftime("%Y-%m-%d %H:%M"),
                    laeq=weighted_leq(sig, fs, off, "A"), lceq=weighted_leq(sig, fs, off, "C"),
                    bg_a=weighted_leq(bg, fs, off, "A"),
                    bg_oct={str(k): v for k, v in bg_oct.items()}, sig_oct={str(k): v for k, v in sig_oct.items()},
                    rt={str(k): v for k, v in rt.items()}, resp=np.round(resp, 2).tolist(),
                    lf=np.round(lf, 2).tolist(), mtf=mtf, echoes=echo_check(h, fs))
        self.irs[sid] = (h, fs)
        self.seats.append(seat)
        self.rc["seats"] = self.seats
        self.seat_name.clear()
        self.cur_pos = None
        self.seat_pos.setText("Map: not placed")
        self.map.sel = None
        self.main.add_event(f"Room: measured {seat['name']}")
        self.refresh_all()

    # ---------- balloon pops
    def toggle_listen(self, on):
        if on:
            if self.cap is not None or not self._ensure_running():
                self.pop_btn.setChecked(False)
                return
            self.main.engine.rec = []
            if self.main.sim is not None:
                self.main.sim.quiet = True
            self.listen = dict(engine=self.main.engine, buf=np.zeros(0), fs=self.main.engine.fs)
            self.pop_btn.setText("■  Stop listening")
            self.pop_lbl.setText("Listening… pop the balloon now")
        else:
            if self.listen:
                self.listen["engine"].rec = None
            if self.main.sim is not None:
                self.main.sim.quiet = False
            self.listen = None
            self.pop_btn.setText("🎈  Listen for pops")
            self.pop_btn.setChecked(False)

    def sim_pop(self):
        sim = self.main.sim
        if sim is None:
            return
        if sim.room is None:
            sim.room = SimRoom(sim.fs)
        sim.extra = np.concatenate([np.zeros(int(0.2 * sim.fs)), sim.room.ir(0) * 0.6])

    def poll_listen(self):
        L = self.listen
        e = L["engine"]
        if e is not self.main.engine or e.rec is None:
            self.toggle_listen(False)
            return
        if e.rec:
            L["buf"] = np.concatenate([L["buf"]] + e.rec)
            e.rec.clear()
        fs = L["fs"]
        y = L["buf"]
        n = int(fs * 0.005)
        if len(y) < fs:
            return
        m = len(y) // n
        env = 10 * np.log10(np.maximum((y[:m * n] ** 2).reshape(m, n).mean(axis=1), 1e-30))
        floor = np.percentile(env, 20)
        hits = np.nonzero(env > floor + 30)[0]
        if not len(hits):
            L["buf"] = y[-fs:]                      # keep a second of history
            return
        i = int(hits[0]) * n
        if len(y) - i < int(4.5 * fs):
            return                                  # wait for the whole decay
        seg = y[max(0, i - int(0.05 * fs)):i + int(4.5 * fs)]
        rt = rt_from_ir(seg, fs)
        pk = 20 * math.log10(max(np.abs(seg).max(), 1e-12)) + e.offset
        self.pops.append(rt)
        good = sum(1 for d in rt.values() if d.get("q") in ("good", "ok"))
        self.pop_lbl.setText(f"Got pop {len(self.pops)}: peak {pk:.0f} dB, {good}/{len(rt)} bands clean. "
                             "Pop another from a different spot, or stop.")
        L["buf"] = y[i + int(4.5 * fs):]
        self.rt_src.setCurrentIndex(1)
        self.refresh_rt()

    def poll(self):
        if not self.isVisible() and self.cap is None and self.listen is None:
            return
        e = self.main.engine
        if self.main.running() and e is not None:
            la = e.level("A", "S")
            txt = f"At the mic now: {la:5.1f} dBA"
            if self.main.sim is not None:
                txt += "   (simulator)"
            elif self.cap is None and self.listen is None:
                txt += ("   ✓ quiet room" if la < 45 else "   (HVAC on?)" if la < 55 else "   too noisy to measure")
            self.live.setText(txt)
        else:
            self.live.setText("Meter off: it turns on when you measure")
        if self.listen is not None:
            self.poll_listen()
        c = self.cap
        if c is None:
            return
        el = time.time() - c["t0"]
        self.prog.setValue(int(min(el / (c["total"] + 0.6), 1) * 100))
        stage = ("Listening to the room's background noise… stay quiet" if el < self.LEAD else
                 "Playing noise… stay still and quiet")
        self.live.setText(self.live.text().split("   ")[0] + "   " + stage)
        if c["engine"] is not self.main.engine:          # the meter restarted under us
            self.cap = None
            self.main.noise_player.stop()
            self.meas_btn.setEnabled(True); self.ph_btn.setEnabled(True)
            return
        player = self.main.noise_player
        if c["done_at"] is None and (player.finished or el > c["total"] + 3):
            c["done_at"] = time.time()
        if c["done_at"] is not None and time.time() - c["done_at"] > 0.6:
            self.live.setText("Crunching the numbers…")
            QtWidgets.QApplication.processEvents()
            self._finish_capture()

    # ---------- results
    def refresh_all(self):
        self.refresh_start()
        self.refresh_rt()
        self.refresh_eq()
        self.refresh_bass()
        self.refresh_sti()
        self.refresh_echo()
        self.refresh_map()
        sim = self.main.sim is not None or self.main.dev.currentData() in ("sim", "simcal")
        self.pop_sim.setVisible(bool(sim))

    def seat_sti(self, s):
        noise = {int(k): v for k, v in s["bg_oct"].items()}
        nb = [noise.get(fc, -50.0) for fc in STI_BANDS]
        return sti_from_mtf(s["mtf"], speech_bands(self.sti_level.value()), nb)

    def refresh_start(self):
        self.seat_list.clear()
        for s in self.seats:
            m = mid_rt(_rt_dict(s["rt"]))
            sti = self.seat_sti(s)[0]
            QtWidgets.QTreeWidgetItem(self.seat_list, [s["name"], s["time"][-5:], f"{s['laeq']:.0f} dBA",
                                                       f"{m:.2f} s" if m else "—", f"{sti:.2f}",
                                                       f"{s['bg_a']:.0f} dBA"])
        for i in range(6):
            self.seat_list.resizeColumnToContents(i)
        n = len(self.seats)
        tips = []
        if not n:
            tips.append(("ℹ", "No seats yet. Follow the steps on the left, then press <b>Measure this seat</b>."))
        else:
            tips.append(("✓" if n >= 3 else "ℹ", f"{n} seat{'s' if n != 1 else ''} measured."
                         + ("" if n >= 3 else " Measure at least 3 for a fair average.")))
            last = self.seats[-1]
            sn = {k: last["sig_oct"][k] - last["bg_oct"].get(k, 0) for k in last["sig_oct"]}
            low = [ROOM_BAND_LABELS[ROOM_BANDS.index(int(k))] for k, v in sn.items() if v < 35 and int(k) in ROOM_BANDS]
            if low:
                tips.append(("⚠", f"Last seat: the noise was only a little louder than the room in {', '.join(low)} Hz. "
                                  "Turn the PA up a bit (or the HVAC off) for cleaner results there."))
        self.start_tips.setText(self._tips_html(tips))

    def refresh_rt(self, *_):
        style = self.rt_style.currentText()
        pops = self.rt_src.currentIndex() == 1
        self.pop_row.setVisible(pops)
        res = self.pops if pops else [_rt_dict(s["rt"]) for s in self.seats]
        rt = combine_rt(res) if res else {}
        if not any(d.get("rt") for d in rt.values()):
            rt = rt if res else {}
        self.rt_bars.set(rt, RT_STYLES.get(style))
        m = mid_rt(rt) if rt else None
        self.rt_big.setText(f"{m:.2f} s" if m else "—")
        if rt:
            cells = "".join(f"<td align=center style='padding:0 6px'><b>{l}</b></td>" for l in ROOM_BAND_LABELS)
            f = lambda v: f"{v:.2f}" if v else "—"
            row = lambda k: "".join(f"<td align=center>{f(rt.get(fc, {}).get(k))}</td>" for fc in ROOM_BANDS)
            self.rt_table.setText(f"<table style='font-family:Menlo,Consolas,monospace; font-size:9pt'>"
                                  f"<tr><td></td>{cells}</tr><tr><td>T20&nbsp;</td>{row('t20')}</tr>"
                                  f"<tr><td>T30&nbsp;</td>{row('t30')}</tr><tr><td>EDT&nbsp;</td>{row('edt')}</tr></table>"
                                  f"<span style='color:{T['dim']}'>Averaged over {len(res)} "
                                  f"{'pop' if pops else 'seat'}{'s' if len(res) != 1 else ''}. EDT (early decay) is "
                                  "what your ears notice most.</span>")
            self.rt_tips.setText(self._tips_html(rt_verdict(rt, style)))
        else:
            self.rt_table.setText("")
            self.rt_tips.setText(self._tips_html([("ℹ", "Pop a balloon or measure a seat to see the reverb time." if pops
                                                   else "Measure a seat (steps on the left) to see the reverb time.")]))

    def avg_response(self, key="resp"):
        if not self.seats:
            return None
        arr = np.array([norm_response(np.array(s[key]), GRID_EQ if key == "resp" else GRID_LF,
                                      *((500, 2000) if key == "resp" else (100, 250))) for s in self.seats])
        return 10 * np.log10(np.mean(10 ** (arr / 10), axis=0))

    def refresh_eq(self, *_):
        self.rc.update(target=self.eq_target.currentText(), max_filters=self.eq_max.value(),
                       max_boost=self.eq_boost.value())
        avg = self.avg_response()
        self.eq_table.clear()
        self.eq_filters = []
        if avg is None:
            self.eq_plot.set([])
            self.eq_tips.setText(self._tips_html([("ℹ", "Measure 3-6 seats (Start here), then the EQ suggestions appear here.")]))
            return
        tgt = EQ_TARGETS[self.eq_target.currentText()](GRID_EQ)
        tgt = tgt - np.mean(tgt[(GRID_EQ >= 500) & (GRID_EQ <= 2000)])
        filters, after, dips = fit_peq(GRID_EQ, avg, tgt, max_filters=self.eq_max.value(),
                                       max_boost=self.eq_boost.value())
        self.eq_filters = filters
        self.eq_plot.set([(GRID_EQ, tgt, T["dim"], "Target", 2, True),
                          (GRID_EQ, avg, T["yellow"], f"Room now ({len(self.seats)} seat avg)", 2),
                          (GRID_EQ, after + tgt, T["green"], "With suggested EQ", 2)],
                         ylim=(-15, 15), note="0 dB = average of 500 Hz - 2 kHz")
        for i, fl in enumerate(filters, 1):
            why = ("a peak: the room or speakers are too loud here" if fl["why"] == "peak" else
                   "a broad dip: gentle boost only")
            QtWidgets.QTreeWidgetItem(self.eq_table, [str(i), "Bell (PEQ)", f"{fmt_hz(fl['f'])} Hz",
                                                      f"{fl['gain']:+.1f} dB", f"{fl['q']:.1f}", why])
        for i in range(6):
            self.eq_table.resizeColumnToContents(i)
        tips = []
        if not filters:
            tips.append(("✓", "Already within about 1.5 dB of the target. Nice room! Leave the EQ alone."))
        else:
            tips.append(("ℹ", f"{len(filters)} filter{'s' if len(filters) != 1 else ''} suggested. Put them on the "
                              "system processor or the main L/R bus EQ, cuts first, then measure again."))
        if dips:
            tips.append(("⚠", "Left alone (don't boost): " + ", ".join(f"{fmt_hz(f)} Hz ({d:.0f} dB)" for f, d in dips[:4])
                              + ". Deep dips are usually cancellations: see the Phase and Bass tabs."))
        if len(self.seats) < 3:
            tips.append(("ℹ", "Based on fewer than 3 seats: measure more for EQ you can trust."))
        self.eq_tips.setText(self._tips_html(tips))

    def copy_eq(self):
        lines = [f"PEQ {i}: {fmt_hz(f['f'])} Hz  {f['gain']:+.1f} dB  Q {f['q']:.1f}"
                 for i, f in enumerate(getattr(self, "eq_filters", []), 1)]
        QtWidgets.QApplication.clipboard().setText("\n".join(lines) or "No filters suggested")
        self.main.status.showMessage("EQ filters copied", 4000)

    def refresh_bass(self, *_):
        unit = self.dim_unit.currentText()
        dims = [sb.value() for sb in self.dim]
        self.rc.update(dims=dims, units=unit)
        dm = [d / FT_PER_M if unit == "ft" else d for d in dims]
        modes = room_modes(*dm, fmax=300)
        axial = [m for m in modes if m[2] == "axial"]
        vol = dm[0] * dm[1] * dm[2]
        rtm = mid_rt(combine_rt([_rt_dict(s["rt"]) for s in self.seats])) if self.seats else None
        fsch = schroeder_freq(rtm or 1.2, vol)
        axis = {0: "length", 1: "width", 2: "height"}
        names = []
        for f, n, _ in axial[:10]:
            k = [i for i in range(3) if n[i]][0]
            names.append(f"{f:.0f} Hz ({axis[k]}{'' if n[k] == 1 else ' ×' + str(n[k])})")
        self.mode_lbl.setText("Expected axial modes (the strongest): " + ", ".join(names) +
                              (f". Below about {fsch:.0f} Hz this room behaves as separate modes." if fsch else ""))
        markers = [(f, f"{f:.0f}", T["dim"]) for f, _, _ in axial if f >= 20][:8]
        if not self.seats:
            self.bass_plot.set([], markers=markers)
            self.bass_tips.setText(self._tips_html([("ℹ", "Measure a few seats to see the bass response.")]))
            return
        cols = TARGET_EXTRA_COLORS
        series = []
        for i, s in enumerate(self.seats[-5:]):
            series.append((GRID_LF, norm_response(np.array(s["lf"]), GRID_LF, 100, 250), cols[i % len(cols)],
                           s["name"][:14], 1))
        avg = self.avg_response("lf")
        series.append((GRID_LF, avg, T["fg"], "Average", 3))
        peaks, dips, _ = find_lf_peaks(GRID_LF, avg, 25, 250)
        self.bass_plot.set(series, markers=markers, ylim=(-20, 15), note="0 dB = average of 100-250 Hz")
        tips = []
        for pk in sorted(peaks, key=lambda d: -d["height"])[:4]:
            near = min(axial, key=lambda m: abs(m[0] - pk["f"]), default=None)
            why = (f", matches the room's {axis[[i for i in range(3) if near[1][i]][0]]} mode"
                   if near and abs(near[0] - pk["f"]) / pk["f"] < 0.08 else "")
            tips.append(("⚠", f"Boom at <b>{pk['f']:.0f} Hz</b> (+{pk['height']:.0f} dB{why}). Try a bell cut: "
                              f"{pk['f']:.0f} Hz, {-min(pk['height'], 10):.0f} dB, Q {pk['q']:.1f}."))
        for dp in sorted(dips, key=lambda d: d["depth"])[:3]:
            tips.append(("ℹ", f"Hole at <b>{dp['f']:.0f} Hz</b> ({dp['depth']:.0f} dB). Don't boost it: move the sub "
                              "a few feet, or check the sub's delay and polarity on the Phase tab."))
        if not tips:
            tips.append(("✓", "Bass is fairly even here. No big booms or holes."))
        lfb = [np.mean([s["sig_oct"].get("63", 0) - s["sig_oct"].get("1000", 0) for s in self.seats])]
        if lfb[0] > 15:
            tips.append(("ℹ", f"Bass at 63 Hz is {lfb[0]:.0f} dB above 1 kHz: a heavy low end. Fine for a band, "
                              "but watch the sub level."))
        self.bass_tips.setText(self._tips_html(tips))

    def refresh_sti(self, *_):
        self.rc["speech_level"] = self.sti_level.value()
        self.sti_table.clear()
        if not self.seats:
            self.sti_big.setText("—")
            self.sti_scale.set([])
            self.sti_tips.setText(self._tips_html([("ℹ", "Measure seats (Start here) to score speech clarity.")]))
            return
        vals, marks = [], []
        worst = None
        for s in self.seats:
            sti, mti = self.seat_sti(s)
            vals.append(sti)
            wb = STI_BANDS[int(np.argmin(mti))]
            sn = self.sti_level.value() - s["bg_a"]
            QtWidgets.QTreeWidgetItem(self.sti_table, [s["name"], f"{sti:.2f}", sti_rating(sti), f"{fmt_hz(wb)} Hz",
                                                       f"{sn:+.0f} dB"])
            marks.append((sti, s["name"][:12]))
            if worst is None or sti < worst[0]:
                worst = (sti, s, mti)
        for i in range(5):
            self.sti_table.resizeColumnToContents(i)
        avg = float(np.mean(vals))
        self.sti_big.setText(f"{avg:.2f}")
        self.sti_sub.setText(f"average STI · {sti_rating(avg)}")
        self.sti_scale.set(marks[-6:])
        rtm = mid_rt(_rt_dict(worst[1]["rt"]))
        tips = sti_tips(worst[0], rtm, worst[2], self.sti_level.value() - worst[1]["bg_a"] < 15)
        if len(self.seats) > 1:
            tips.insert(0, ("ℹ", f"Worst seat: <b>{worst[1]['name']}</b> ({worst[0]:.2f})."))
        self.sti_tips.setText(self._tips_html(tips))

    def refresh_echo(self):
        if not self.seats:
            self.echo_tips.setText(self._tips_html([("ℹ", "Measure a seat to check it for echoes.")]))
            return
        s = self.seats[-1]
        ech = s.get("echoes") or []
        if not ech:
            self.echo_tips.setText(self._tips_html([("✓", f"{s['name']}: no strong early echoes. Clean arrival.")]))
            return
        lines = []
        for d in ech:
            lines.append(("⚠" if d["db"] > -6 else "ℹ",
                          f"{s['name']}: a copy of the sound arrives <b>{d['ms']:.1f} ms</b> after the first "
                          f"({d['db']:.0f} dB), about {d['feet']:.0f} ft ({d['feet'] / FT_PER_M:.1f} m) of extra path. "
                          f"That makes comb-filter dips every {d['notch_hz']:.0f} Hz. Look for a hard surface that far "
                          "away (stage lip, front wall, a monitor), or a fill speaker that needs more delay."))
        self.echo_tips.setText(self._tips_html(lines))

    def analyze_phase(self, hs, fs):
        hA, hB, hS = hs
        an, bn = self.ph_an.text() or "A", self.ph_bn.text() or "B"
        grid = log_grid(20, 2000, 48)
        a, b, s = [smooth_response(h, fs, 12, grid) for h in hs]
        ref = max(np.max(a), np.max(b))
        al = align_sources(hA, hB, fs)
        series = [(grid, a - ref, TARGET_EXTRA_COLORS[0], an, 2), (grid, b - ref, TARGET_EXTRA_COLORS[2], bn, 2),
                  (grid, s - ref, T["fg"], "Both together", 3)]
        tips = []
        bands = []
        if al:
            d, fl = al["delay_ms"], al["flip"]
            n = len(hA)
            shA = np.roll(hA, int(round(max(d, 0) / 1000 * fs)))
            shB = np.roll(hB, int(round(max(-d, 0) / 1000 * fs))) * (-1 if fl else 1)
            fixed = smooth_response(shA + shB, fs, 12, grid)
            gain = al["gain_best"] - al["gain_now"]
            if gain >= 1.0:
                series.append((grid, fixed - ref, T["green"], "After the fix", 2, True))
                moves = []
                if abs(d) >= 0.1:
                    moves.append(f"<b>delay {an if d > 0 else bn} by {abs(d):.1f} ms</b>")
                if fl:
                    moves.append(f"<b>flip the polarity of {bn}</b>")
                tips.append(("⚠", f"{an} and {bn} are fighting between {al['band'][0]:.0f} and {al['band'][1]:.0f} Hz. "
                                  f"Fix: {' and '.join(moves)}. Together they'd be about {gain:.0f} dB stronger there."))
                tips.append(("ℹ", "Make the change in your processor or the board's output delay / polarity (Ø) "
                                  "button, then measure again. Check another seat or two before you lock it in."))
            else:
                tips.append(("✓", f"{an} and {bn} add up well where they overlap "
                                  f"({al['band'][0]:.0f}-{al['band'][1]:.0f} Hz). No delay or polarity change needed."))
            bands.append((al["band"][0], al["band"][1], T["accent"]))
        else:
            tips.append(("ℹ", f"{an} and {bn} barely overlap in level, so they can't cancel much. If you expected "
                              "them to overlap, check both are actually playing (each output on its own channel)."))
        cb = cancel_bands(grid, a, b, s)
        for lo, hi, loss in cb[:3]:
            tips.append(("⚠", f"Cancelling at {lo:.0f}-{hi:.0f} Hz: together is {loss:.0f} dB quieter than "
                              "the louder one alone."))
        self.ph_plot.set(series, bands=bands, ylim=(-30, 6), note="shaded = where the two overlap")
        self.ph_tips.setText(self._tips_html(tips))
        self.phase = dict(a=an, b=bn, tips=tips)
        self.main.add_event(f"Room: measured {an} vs {bn} alignment")
        self.refresh_echo()

    def refresh_map(self, *_):
        self.rc.update(rows=self.map_rows.value(), cols=self.map_cols.value())
        self.map.rows, self.map.cols = self.map_rows.value(), self.map_cols.value()
        metric = self.map_metric.currentIndex()
        vals = {}
        room = self.cur_layout_name()

        def where(s):                     # (room, key); seats from the first 2.4 builds stored [row, col]
            pos = s.get("pos")
            if isinstance(pos, list) and len(pos) == 2:
                return GRID_LAYOUT, f"g:{pos[0]},{pos[1]}"
            return s.get("room"), pos
        placed = [s for s in self.seats if s.get("pos") and where(s)[0] == room]
        here = placed or self.seats
        ref = next((s for s in here if "mix" in s["name"].lower()), here[0] if here else None)
        for s in placed:
            key = where(s)[1]
            if metric == 0 and ref is not None:
                d = s["laeq"] - ref["laeq"]
                col = T["green"] if abs(d) <= 3 else T["yellow"] if abs(d) <= 6 else T["red"]
                vals[key] = (f"{d:+.0f}", col, s["name"])
            elif metric == 1:
                v = self.seat_sti(s)[0]
                col = "#2fb67c" if v >= .75 else T["green"] if v >= .6 else T["yellow"] if v >= .45 else "#e8833a" if v >= .3 else T["red"]
                vals[key] = (f"{v:.2f}", col, s["name"])
            elif metric == 2:
                v = mid_rt(_rt_dict(s["rt"]))
                lo, hi = RT_STYLES.get(self.rt_style.currentText(), (0.8, 1.4))
                col = T["green"] if v and lo <= v <= hi else T["yellow"] if v else T["dim"]
                vals[key] = (f"{v:.1f}" if v else "—", col, s["name"])
            else:
                d = s["sig_oct"].get("125", 0) - s["sig_oct"].get("1000", 0)
                avg = np.mean([x["sig_oct"].get("125", 0) - x["sig_oct"].get("1000", 0) for x in placed])
                dd = d - avg
                col = T["green"] if abs(dd) <= 3 else T["yellow"] if abs(dd) <= 6 else T["red"]
                vals[key] = (f"{dd:+.0f}", col, s["name"])
        self.map.values = vals
        self.map.update()
        tips = []
        if self.map.edit_tool:
            tips.append(("✎", "Editing: pick what to add above, then click or drag on the map. <b>Move</b> drags "
                              "things around; right-click anything to delete it. Set the room's width and depth "
                              "(paces × 2.5 ≈ feet) so it isn't squashed. Press <b>Done editing</b> when finished."))
        elif not placed:
            tips.append(("ℹ", "Click a pew end or seat, then press Measure this seat. Seats measured without a spot "
                              "still count everywhere else, just not on the map."))
        elif metric == 0:
            tips.append(("ℹ", f"Numbers are dB louder (+) or quieter (−) than <b>{ref['name']}</b>. Green = within "
                              "±3 dB (great coverage), yellow ±6, red more than that."))
        elif metric == 3:
            tips.append(("ℹ", "Numbers are how much more (+) or less (−) bass a seat gets than the room average. "
                              "Red seats along walls or in corners are room modes at work."))
        self.map_tips.setText(self._tips_html(tips))

    # ---------- seat list actions
    def delete_seat(self):
        i = self.seat_list.indexOfTopLevelItem(self.seat_list.currentItem()) if self.seat_list.currentItem() else -1
        if i >= 0:
            self.irs.pop(self.seats[i]["id"], None)
            del self.seats[i]
            self.rc["seats"] = self.seats
            self.refresh_all()

    def clear_seats(self):
        if self.seats and ask_yes(self, APP_NAME, "Delete all measured seats?", default_yes=False):
            self.seats.clear(); self.irs.clear()
            self.rc["seats"] = self.seats
            self.refresh_all()

    def export_csv(self, path=None):
        if not self.seats:
            return
        if path is None:
            path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Export room measurements",
                                                            os.path.join(self.main.out_dir(), "room-acoustics.csv"),
                                                            "CSV (*.csv)")
            if not path:
                return
        with open(path, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["seat", "time", "LAeq", "LCeq", "background dBA", "STI"] +
                       [f"RT60 {l} Hz" for l in ROOM_BAND_LABELS] + [f"T20 {l} Hz" for l in ROOM_BAND_LABELS] +
                       [f"T30 {l} Hz" for l in ROOM_BAND_LABELS])
            for s in self.seats:
                rt = _rt_dict(s["rt"])
                g = lambda fc, k: f"{rt[fc][k]:.2f}" if fc in rt and rt[fc].get(k) else ""
                w.writerow([s["name"], s["time"], f"{s['laeq']:.1f}", f"{s['lceq']:.1f}", f"{s['bg_a']:.1f}",
                            f"{self.seat_sti(s)[0]:.2f}"] + [g(fc, "rt") for fc in ROOM_BANDS] +
                           [g(fc, "t20") for fc in ROOM_BANDS] + [g(fc, "t30") for fc in ROOM_BANDS])
        self.main.status.showMessage(f"Saved {path}", 5000)


class PcoPanel(QtWidgets.QWidget):
    """Planning Center Services Live: follow the current item, per-item levels."""
    def __init__(self, main):
        super().__init__()
        self.main = main
        c = main.cfg
        self.client = None
        v = QtWidgets.QVBoxLayout(self)
        v.setContentsMargins(6, 6, 6, 6)
        self.app_id = QtWidgets.QLineEdit(c["pco_app_id"]); self.app_id.setPlaceholderText("Application ID")
        self.secret = QtWidgets.QLineEdit(); self.secret.setEchoMode(QtWidgets.QLineEdit.Password)
        self.secret.setPlaceholderText("Secret")
        self.secret.setText(secret_get("pco") or c.get("pco_secret", ""))
        self.show_secret = QtWidgets.QCheckBox("Show"); self.show_secret.setToolTip("Show the secret while you check it")
        self.show_secret.toggled.connect(lambda on: self.secret.setEchoMode(
            QtWidgets.QLineEdit.Normal if on else QtWidgets.QLineEdit.Password))
        self.app_id.returnPressed.connect(self.connect_pco)
        self.secret.returnPressed.connect(self.connect_pco)
        con = QtWidgets.QPushButton("Connect"); con.clicked.connect(self.connect_pco)
        tok = QtWidgets.QPushButton("Open token page")
        tok.setToolTip("Create a Personal Access Token in your browser")
        tok.clicked.connect(lambda: QtGui.QDesktopServices.openUrl(
            QtCore.QUrl("https://api.planningcenteronline.com/oauth/applications")))
        hlp = QtWidgets.QPushButton("? Setup help"); hlp.clicked.connect(lambda: main.guide("Planning Center"))
        self.st = QtWidgets.QComboBox(); self.plan = QtWidgets.QComboBox()
        self.st.currentIndexChanged.connect(self.load_plans)
        self.follow = QtWidgets.QCheckBox("Follow Live"); self.follow.toggled.connect(self.toggle_follow)
        self.target = QtWidgets.QDoubleSpinBox(); self.target.setRange(60, 130); self.target.setValue(c["pco_target"])
        self.target.setPrefix("Item target LAeq "); self.target.setSuffix(" dB")
        self.target.valueChanged.connect(lambda x: c.__setitem__("pco_target", x))
        for w in (self.app_id, self.secret):
            w.setMinimumWidth(120)
        self.app_id.sizeHint = lambda: QtCore.QSize(220, QtWidgets.QLineEdit.sizeHint(self.app_id).height())
        self.secret.sizeHint = lambda: QtCore.QSize(220, QtWidgets.QLineEdit.sizeHint(self.secret).height())
        for cb in (self.st, self.plan):
            cb.setSizeAdjustPolicy(QtWidgets.QComboBox.AdjustToMinimumContentsLengthWithIcon)
            cb.setMinimumContentsLength(18)
        v.addWidget(flow_row(self.app_id, self.secret, self.show_secret, con))
        v.addWidget(flow_row(self.st, self.plan, self.follow))
        v.addWidget(flow_row(self.target, tok, hlp))
        self.status = QtWidgets.QLabel("Not connected")
        self.now = QtWidgets.QLabel("—")
        self.now.setWordWrap(True)
        v.addWidget(self.status); v.addWidget(self.now)
        self.table = QtWidgets.QTableWidget(0, 6)
        self.table.setHorizontalHeaderLabels(["Item", "Start", "Time", "LAeq", "LCeq", "LCpeak"])
        self.table.verticalHeader().setVisible(False)
        self.table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeToContents)
        self.table.horizontalHeader().setSectionResizeMode(0, QtWidgets.QHeaderView.Stretch)
        v.addWidget(self.table, 1)
        self.note_cb = QtWidgets.QCheckBox("Post a level summary to the plan when logging stops")
        self.note_cb.setChecked(c.get("pco_note", False))
        self.note_cb.setToolTip("Adds a plan note (LAeq, max, % in target range, alarms, markers) to the plan picked "
                                "above. Planning Center doesn't let apps attach the PDF itself. Your token's account "
                                "needs Editor rights on the service type.")
        self.note_cb.toggled.connect(lambda on: (c.__setitem__("pco_note", on), main.save_cfg()))
        self.note_btn = QtWidgets.QPushButton("Post summary now")
        self.note_btn.setToolTip("Post the current session's level summary to the plan picked above")
        self.note_btn.clicked.connect(lambda: self.post_summary())
        self._note_result = None
        v.addWidget(flow_row(self.note_cb, self.note_btn))
        self.manual = QtWidgets.QPushButton("Start item manually…")
        self.manual.setToolTip("No Planning Center? Name the current segment yourself")
        self.manual.clicked.connect(self.manual_item)
        v.addWidget(self.manual)
        self.follower = PcoFollower()
        self.last_id = None
        self.flagged = set()
        self.refresh_theme()

    def refresh_theme(self):
        self.status.setStyleSheet(f"color:{T['dim']};")
        self.now.setStyleSheet("font-size:15pt; font-weight:700;")

    def connect_pco(self, quiet=False):
        a, s = clean_key(self.app_id.text()), clean_key(self.secret.text())
        if not (a and s):
            if not quiet:
                self.status.setText("Enter the Application ID and Secret of a Personal Access Token")
            return
        if a == s:
            self.status.setText("The Application ID and Secret are the same: paste the Secret into the second box")
            return
        self.app_id.setText(a); self.secret.setText(s)
        self.status.setText("Connecting to Planning Center…")
        QtWidgets.QApplication.processEvents()
        self.client = PcoClient(a, s)
        try:
            sts = self.client.service_types()
        except Exception as e:
            self.client = None
            self.status.setText(f"Couldn't connect: {pco_error_text(e)}")
            self.status.setStyleSheet(f"color:{T['red']};")
            return
        self.status.setStyleSheet(f"color:{T['dim']};")
        self.main.cfg["pco_app_id"] = a          # save only keys that worked
        if secret_set("pco", s):
            self.main.cfg.pop("pco_secret", None)
        else:
            self.main.cfg["pco_secret"] = s
        self.main.save_cfg()
        self.st.blockSignals(True); self.st.clear()
        for i, n in sts:
            self.st.addItem(n, i)
        want = self.st.findData(self.main.cfg.get("pco_service_type"))
        self.st.setCurrentIndex(want if want >= 0 else 0)
        self.st.blockSignals(False)
        self.status.setText(f"Connected · {len(sts)} service types")
        self.load_plans()

    def load_plans(self):
        if not self.client or self.st.currentData() is None:
            return
        self.main.cfg["pco_service_type"] = self.st.currentData()
        try:
            plans = self.client.plans(self.st.currentData())
        except Exception as e:
            self.status.setText(f"Couldn't load plans: {pco_error_text(e)}")
            return
        self.plan.clear()
        today = datetime.date.today().isoformat()
        pick = 0
        for i, (pid, label, sd_) in enumerate(plans):
            self.plan.addItem(label, pid)
            if sd_[:10] <= today:
                pick = i
            if sd_[:10] == today:
                pick = i
        self.plan.setCurrentIndex(pick)

    def use_plan(self, st, plan=None, label=""):
        """Scheduler: switch to this folder (service type), pick the given plan, or today's (or the next upcoming)
        one when plan is None, and follow it Live. Returns the plan label, or raises with the reason."""
        if self.client is None:
            self.connect_pco(quiet=True)
        if self.client is None:
            raise RuntimeError("Planning Center isn't connected")
        i = self.st.findData(st)
        if i < 0:
            raise RuntimeError("that Planning Center folder wasn't found")
        if self.st.currentIndex() != i:
            self.st.setCurrentIndex(i)            # loads its plans
        else:
            self.load_plans()
        if plan is None:
            today = datetime.date.today().isoformat()
            up = [p_ for p_ in self.client.plans(st) if (p_[2] or "")[:10] >= today]
            if not up:
                raise RuntimeError("no plan for today or later in that folder")
            plan, label = up[0][:2]
        j = self.plan.findData(plan)
        if j < 0:
            self.plan.addItem(label or f"#{plan}", plan); j = self.plan.count() - 1
        self.plan.setCurrentIndex(j)
        if self.follow.isChecked():
            self.follow.setChecked(False)
        self.follow.setChecked(True)              # follow Live + sets the plan label used for the folder name
        return self.plan.currentText()

    def toggle_follow(self, on):
        if on and self.client and self.plan.currentData():
            self.follower.follow(self.client, self.st.currentData(), self.plan.currentData())
            self.main.pco_plan_label = self.plan.currentText()
            self.status.setText(f"Following Live: {self.plan.currentText()}")
        else:
            self.follower.stop()
            if on:
                self.follow.setChecked(False)
                self.status.setText("Connect and pick a plan first")

    def manual_item(self):
        txt, ok = get_text(self, "Current item", "Item name (e.g. Worship set, Sermon):")
        if ok and txt.strip():
            self.main.set_item(txt.strip())

    def post_summary(self, auto=False):
        """Send the session summary to the selected plan as a plan note (in the background)."""
        st, plan = self.st.currentData(), self.plan.currentData()
        text = session_summary_text(self.main.session, self.main.cfg)
        why = ("connect Planning Center first" if self.client is None else
               "pick a service type and plan first" if not (st and plan) else
               "nothing recorded yet" if not text else "")
        if why:
            msg = f"Planning Center note not posted: {why}"
            self.main.add_event(msg) if auto else self.status.setText(msg)
            return
        self.note_btn.setEnabled(False)
        self.status.setText("Posting the level summary to the plan…")
        client = self.client

        def work():
            try:
                cat = client.add_plan_note(st, plan, text)
                self._note_result = (True, f"Level summary posted to the plan ({cat})")
            except urllib.error.HTTPError as e:
                self._note_result = (False, "Planning Center refused the note (HTTP %d%s)" % (
                    e.code, ": your token's account needs Editor rights on this service type"
                    if e.code in (401, 403) else ""))
            except Exception as e:
                self._note_result = (False, f"Planning Center note failed: {e}")
        threading.Thread(target=work, daemon=True).start()

    def tick(self):
        if self._note_result is not None:
            ok, msg = self._note_result
            self._note_result = None
            self.note_btn.setEnabled(True)
            self.status.setText(msg)
            self.main.add_event(msg, "event" if ok else "alarm")
        f = self.follower
        if f.on:
            iid, title = f.current
            if f.error:
                self.status.setText(f"Planning Center: {f.error}")
            if iid and iid != self.last_id:
                self.last_id = iid
                self.main.set_item(title)
        self.refresh_table()

    def refresh_table(self):
        s = self.main.session
        items = s.items
        if not items:
            self.now.setText("No item yet")
            return
        self.table.setRowCount(len(items))
        end = time.time()
        tgt = self.main.cfg["pco_target"]
        for i, (t0, title) in enumerate(items):
            t1 = items[i + 1][0] if i + 1 < len(items) else end
            st = item_stats(s, t0, t1)
            vals = [title, f"{datetime.datetime.fromtimestamp(t0):%H:%M}", hms(t1 - t0)]
            vals += [fmt(st[k]).strip() if st else "--.-" for k in ("LAeq", "LCeq", "LCpeak")]
            over = st is not None and np.isfinite(st["LAeq"]) and st["LAeq"] >= tgt
            for c, txt in enumerate(vals):
                it = self.table.item(i, c)
                if it is None:
                    it = QtWidgets.QTableWidgetItem(); self.table.setItem(i, c, it)
                it.setText(txt)
                it.setForeground(QtGui.QColor(T["red"] if over and c == 3 else T["fg"]))
            if over and i not in self.flagged and st["dur"] > 30:
                self.flagged.add(i)
                self.main.raise_alarm(f"'{title}' running LAeq {st['LAeq']:.1f} ≥ item target {tgt:.0f}")
        t0, title = items[-1]
        st = item_stats(s, t0, end)
        lv = st["LAeq"] if st else float("nan")
        col = T["red"] if np.isfinite(lv) and lv >= tgt else T["fg"]
        self.now.setText(f"Now: {title}   <span style='color:{col}; font-family:Menlo,monospace'>"
                         f"LAeq {fmt(lv).strip()}</span>")


# ---------------------------------------------------------- web view -----

WEB_PAGE = """<!DOCTYPE html>
<html><head><meta charset="utf-8"><title>SPL</title>
<meta name="viewport" content="width=device-width,initial-scale=1">
<style>
html,body{margin:0;height:100%;background:#121417;color:#e8e8e8;
  font-family:'Segoe UI','Helvetica Neue',Arial,sans-serif;overflow:hidden}
/* thumb and number sit together in the middle and scale with the window (any width or height) */
#wrap{display:flex;align-items:center;justify-content:center;height:100%;padding:0 2vw;
  gap:min(2vw,3vh);box-sizing:border-box}
/* RTA and level graph under the number (open / close with the ▾ / ▴ buttons, remembered per browser) */
#panels{display:none;height:38vh;padding:0 2vw 1vh;box-sizing:border-box;gap:1.5vw}
#panels>div{display:none;flex:1 1 0;min-width:0;min-height:0}
#panels canvas{width:100%;height:100%;display:block}
body.p #wrap{height:62vh} body.p #panels{display:flex} body.g #graph,body.r #rta{display:block}
body.p #thumb{height:min(44vh,18vw)} body.p #val{font-size:min(36vh,14vw)} body.p #sub{font-size:min(6vh,2.4vw)}
#btns{position:fixed;top:1.5vh;left:1.5vw;display:flex;gap:6px;z-index:2}
#btns button{background:#262a30;color:#8a9099;border:1px solid #3a3f47;
  border-radius:6px;font-size:14px;padding:2px 10px;cursor:pointer;opacity:.7}
#btns button:hover{opacity:1;color:#e8e8e8}
#thumb{height:min(70vh,26vw);flex:none}
#right{flex:0 1 auto;text-align:left;min-width:0}
#val{font-family:Consolas,Menlo,monospace;font-weight:700;font-size:min(55vh,19vw);line-height:1;white-space:nowrap}
#sub{color:#8a9099;font-size:min(9vh,3vw)}
#rec{position:fixed;top:2vh;right:2vw;background:#d42a2a;color:#fff;font:700 min(6vh,3vw) Helvetica,Arial,sans-serif;
  padding:.15em .6em;border-radius:1em;display:none;animation:blink 2s infinite}
@keyframes blink{50%{opacity:.45}}
/* tall and skinny: thumb on top of the number */
@media (max-aspect-ratio:4/5){
 #wrap{flex-direction:column;gap:2vh}
 #thumb{height:min(40vh,45vw)}
 #right{text-align:center}
 #val{font-size:min(30vh,24vw)}
 #sub{font-size:min(5vh,5vw)}
 /* both open: stacked, so each keeps the full width */
 body.r.g #wrap{height:42vh} body.r.g #panels{height:58vh;flex-direction:column;gap:1vh}
 body.r.g #thumb{height:min(16vh,24vw)} body.r.g #val{font-size:min(15vh,22vw)} body.r.g #sub{font-size:min(3vh,3.4vw)}
}
#speed{position:fixed;left:0;bottom:0;background:#000c;color:#ffcc33;font:13px Menlo,Consolas,monospace;
  padding:4px 10px;display:none;z-index:3}
</style></head><body>
<div id="speed"></div>
<div id="rec">● REC</div>
<div id="wrap"><div id="thumb"></div><div id="right"><div id="val">--.-</div><div id="sub">connecting…</div></div></div>
<div id="panels"><div id="rta"><canvas id="rv"></canvas></div><div id="graph"><canvas id="cv"></canvas></div></div>
<div id="btns"><button id="rbtn" title="Show / hide the RTA">▾ RTA</button><button id="gbtn"
 title="Show / hide the level graph">▾ graph</button></div>
<script>
const SVG=__SVG__, NUDGE=__NUDGE__, FADER=__FADER__;
const BG={good:"#2ea866",bad:"#e03b3b",off:"#3a3f47"};
let last="";
function thumb(st){if(st===last)return;last=st;
 const svg=st==="bad"?FADER:SVG.replaceAll("{bg}",BG[st]).replaceAll("{xf}",NUDGE);
 document.getElementById("thumb").innerHTML=svg.replace("<svg ","<svg height='100%' ");}
/* touch the page only when something changed */
function set(id,k,v){const e=document.getElementById(id),o=k==="text"?e:e.style,p=k==="text"?"textContent":k;
 if(e["_"+k]!==v){e["_"+k]=v;o[p]=v;}}
/* The level, plus the RTA while it is open, 20 times a second like the app's own window (10 without the RTA).
   The next request waits for the drawing, so a slow computer gets fewer frames, not a backlog.
   Rests while the tab is hidden. */
let busy=false,pt=0;
/* speed readout: press S, or add ?speed to the address. Shows which part is slow: the app, the network or the page. */
let spOn=location.search.includes("speed"),spN=0,spT=performance.now(),spReq=0,spDraw=0,spApp=null;
addEventListener("keydown",e=>{if(e.key==="s"||e.key==="S"){spOn=!spOn;set("speed","display",spOn?"block":"none")}});
function speed(){const t=performance.now();if(t-spT<1000)return;const a=spApp||{};
 set("speed","display",spOn?"block":"none");
 set("speed","text","v"+(a.version||"?")+" | app "+(a.rate??"?")+"/s, longest wait "+maxApp+" ms | network "+
  Math.round(spReq)+" ms, "+stalls+" stalls | page "+Math.round(spN*1000/(t-spT))+"/s, drawing "+spDraw.toFixed(1)+" ms");
 spN=0;spT=t;spReq=spDraw=0;}
/* A request that hangs (a lost Wi-Fi packet can hold one up for seconds) is dropped and asked again on a new connection. */
const GIVE_UP=700;let okT=performance.now(),stalls=0,maxApp=0;
async function getJ(u){const c=new AbortController(),k=setTimeout(()=>c.abort(),GIVE_UP);
 try{const r=await fetch(u,{cache:"no-store",signal:c.signal});return await r.json()}finally{clearTimeout(k)}}
async function poll(){if(busy)return;busy=true;clearTimeout(pt);const t0=performance.now(),want=rOpen;
 try{const d=await getJ("/data"+(want?"?rta":"?")+(spOn?"&speed":""));okT=performance.now();
  spReq=Math.max(spReq,performance.now()-t0);spApp=d.speed;
  if(d.speed&&d.speed.gap)maxApp=Math.max(maxApp,d.speed.gap);
  set("val","text",d.value==null?"--.-":d.value.toFixed(1));set("val","color",d.color);
  set("sub","text",d.sub);thumb(d.state);set("rec","display",d.rec?"block":"none");
  if(want)R0=d.rta;}
 catch(e){stalls++;                      // one miss: just ask again; 2 s without an answer: say so
  if(performance.now()-okT>2000){set("sub","text","no connection to ServiceSPL");set("val","color","#8a9099");
   thumb("off");R0={wait:"no connection to ServiceSPL"};}}
 if(rOpen&&R0&&!document.hidden){await new Promise(requestAnimationFrame);const t1=performance.now();if(rOpen)drawR(R0);
  spDraw=Math.max(spDraw,performance.now()-t1);}
 spN++;if(spOn)speed();
 busy=false;if(!document.hidden)pt=setTimeout(poll,Math.max(15,(rOpen?50:100)-(performance.now()-t0)));}
document.addEventListener("visibilitychange",()=>{if(!document.hidden){poll();hpoll();}});
let gOpen=false,rOpen=true,H0=null,R0=null;      // the RTA starts open, the graph closed
try{gOpen=localStorage.getItem("spl_graph")==="1";rOpen=localStorage.getItem("spl_rta")!=="0"}catch(e){}
function save(k,on){try{localStorage.setItem(k,on?"1":"0")}catch(e){}}
function layout(){const b=document.body.classList;b.toggle("g",gOpen);b.toggle("r",rOpen);b.toggle("p",gOpen||rOpen);
 document.getElementById("gbtn").textContent=gOpen?"▴ graph":"▾ graph";
 document.getElementById("rbtn").textContent=rOpen?"▴ RTA":"▾ RTA";redraw();}
function redraw(){if(gOpen&&H0)draw(H0);if(rOpen&&R0)drawR(R0);}
document.getElementById("gbtn").onclick=()=>{gOpen=!gOpen;save("spl_graph",gOpen);layout();hpoll();};
document.getElementById("rbtn").onclick=()=>{rOpen=!rOpen;save("spl_rta",rOpen);layout();poll();};
window.addEventListener("resize",redraw);
/* the canvas is only re-made when its size changes: doing that every frame is what bogs a browser down */
function canvas(id){const c=document.getElementById(id),dpr=Math.min(window.devicePixelRatio||1,2);
 const W=c.clientWidth,H=c.clientHeight;if(!W||!H)return null;
 const w=Math.round(W*dpr),h=Math.round(H*dpr);if(c.width!==w||c.height!==h){c.width=w;c.height=h;}
 const x=c.getContext("2d",{alpha:false});x.setTransform(1,0,0,1,0,0);x.fillStyle="#121417";x.fillRect(0,0,w,h);
 x.lineWidth=1;x.setLineDash([]);x.globalAlpha=1;x.setTransform(dpr,0,0,dpr,0,0);return [x,W,H];}
function draw(h){const cv=canvas("cv");if(!cv)return;const [x,W,H]=cv;
 const L=34,R=W-16,T=7,B=H-16,vals=h.pts.map(p=>p[1]).filter(v=>v!=null);
 const sv=[...vals].sort((a,b)=>a-b),low=sv.length>=20?sv[Math.floor(sv.length*.02)]:(sv.length?sv[0]:h.warn);
 let lo=Math.min(h.warn,...h.bands.map(b=>b.lo),low)-5,
     hi=Math.max(h.alarm,...(vals.length?vals:[h.alarm]))+3;
 lo=Math.max(20,Math.floor(lo/10)*10);hi=Math.ceil(hi/10)*10;const span=Math.max(hi-lo,10);
 const y=v=>B-(Math.min(Math.max(v,lo),hi)-lo)/span*(B-T),X=t=>R+t/h.secs*(R-L);
 x.fillStyle="#1b1e23";x.fillRect(L,T,R-L,B-T);x.font="11px Helvetica,Arial";x.textBaseline="middle";
 for(let v=lo;v<=hi;v+=10){x.strokeStyle="#2a2e35";x.beginPath();x.moveTo(L,y(v));x.lineTo(R,y(v));x.stroke();
  x.fillStyle="#8a9099";x.textAlign="right";x.fillText(v,L-4,y(v));}
 x.textAlign="center";x.textBaseline="top";
 for(let m=0;m<=h.secs;m+=60)x.fillText(m?"-"+m/60+"m":"now",X(-m),B+2);
 for(const b of h.bands){x.globalAlpha=.16;x.fillStyle=b.color;x.fillRect(L,y(b.hi),R-L,y(b.lo)-y(b.hi));
  x.globalAlpha=.7;x.strokeStyle=b.color;x.setLineDash([4,3]);x.beginPath();
  x.moveTo(L,y(b.hi));x.lineTo(R,y(b.hi));x.moveTo(L,y(b.lo));x.lineTo(R,y(b.lo));x.stroke();x.setLineDash([]);
  x.globalAlpha=1;x.fillStyle=b.color;x.textAlign="left";x.textBaseline="middle";
  x.fillText("🎯 "+b.name+" "+b.lo+"–"+b.hi,L+6,(y(b.hi)+y(b.lo))/2);}
 x.strokeStyle="#e03b3b";x.setLineDash([5,4]);x.beginPath();x.moveTo(L,y(h.alarm));x.lineTo(R,y(h.alarm));x.stroke();
 x.setLineDash([]);x.strokeStyle="#e8e8e8";x.lineWidth=1.5;x.beginPath();let pen=false;
 for(const [t,v] of h.pts){if(v==null||t<-h.secs){pen=false;continue}
  if(pen)x.lineTo(X(t),y(v));else{x.moveTo(X(t),y(v));pen=true}}
 x.stroke();x.lineWidth=1;}
async function hpoll(){if(!gOpen||document.hidden)return;
 try{H0=await getJ("/hist");draw(H0)}catch(e){}
 clearTimeout(window._ht);window._ht=setTimeout(hpoll,1000);}
/* same picture as the app's RTA panel: bars or line, peaks, frozen trace, target curve, feedback flags */
function drawR(d){const cv=canvas("rv");if(!cv)return;const [x,W,H]=cv,L=34,R=W-6,T=7,B=H-16;
 x.fillStyle="#1b1e23";x.fillRect(L,T,R-L,B-T);x.font="11px Helvetica,Arial";x.textBaseline="middle";
 const n=d.levels?d.levels.length:0;
 if(!n){x.fillStyle="#8a9099";x.textAlign="center";x.fillText(d.wait||"Turn the meter ON to see the RTA",(L+R)/2,(T+B)/2);return;}
 const span=Math.max(d.hi-d.lo,10),bw=(R-L)/n,cx=i=>L+(i+.5)*bw;
 const y=v=>B-(Math.min(Math.max(v,d.lo),d.hi)-d.lo)/span*(B-T);
 const step=(B-T)/(span/10)<13?20:10;
 for(let v=d.lo;v<=d.hi;v+=step){x.strokeStyle="#2a2e35";x.beginPath();x.moveTo(L,y(v));x.lineTo(R,y(v));x.stroke();
  x.fillStyle="#8a9099";x.textAlign="right";x.fillText(v,L-4,y(v));}
 const path=a=>{x.beginPath();a.forEach((v,i)=>i?x.lineTo(cx(i),y(v)):x.moveTo(cx(i),y(v)));};
 const fb=new Set(d.fb),g=x.createLinearGradient(0,B,0,T);
 if(d.view==="Line"){g.addColorStop(0,"rgba(77,163,255,.1)");g.addColorStop(1,"rgba(77,163,255,.45)");
  path(d.levels);x.lineTo(cx(n-1),B);x.lineTo(cx(0),B);x.closePath();x.fillStyle=g;x.fill();
  if(d.peaks){x.strokeStyle="#8a9099";x.setLineDash([4,3]);path(d.peaks);x.stroke();x.setLineDash([]);}
  x.strokeStyle="#6cb4ff";x.lineWidth=2.2;path(d.levels);x.stroke();x.lineWidth=1;
  x.fillStyle="#ff4d4d";for(const i of fb){x.beginPath();x.arc(cx(i),y(d.levels[i]),4,0,7);x.fill();}
 }else{g.addColorStop(0,"#3b7dc4");g.addColorStop(1,"#7dbdff");const gap=bw>=4?1:0;
  const bars=(c,on,a,f)=>{x.fillStyle=c;x.beginPath();        // one fill for all bars of a colour
   a.forEach((v,i)=>{if(on(i))x.rect(L+i*bw+gap,f?B:y(v)-1,bw-2*gap,f?y(v)-B:2);});x.fill();};
  bars(g,i=>!fb.has(i),d.levels,1);if(fb.size)bars("#ff4d4d",i=>fb.has(i),d.levels,1);
  if(d.peaks)bars("#e8e8e8",()=>true,d.peaks,0);}
 if(d.target){x.strokeStyle="#3ddc84";x.lineWidth=2;x.setLineDash([6,4]);path(d.target);x.stroke();x.setLineDash([]);}
 if(d.ref){x.strokeStyle="#ffcc33";x.lineWidth=1.8;path(d.ref);x.stroke();}
 x.lineWidth=1;x.textAlign="left";let lx=L+6;
 for(const [on,c,t] of [[true,"#8a9099","RTA "+d.title],[d.ref,"#ffcc33","— Frozen"],[d.target,"#3ddc84","— Target"]])
  if(on){x.fillStyle=c;x.fillText(t,lx,T+10);lx+=x.measureText(t).width+12;}
 x.font="bold 12px Helvetica,Arial";x.fillStyle="#ff4d4d";x.textAlign="center";
 for(const i of fb){const t="⚠ "+d.labels[i],w=x.measureText(t).width/2;
  x.fillText(t,Math.min(Math.max(cx(i),L+w),R-w),T+25);}
 /* octave frequencies along the bottom, as many as fit */
 x.font="11px Helvetica,Arial";x.fillStyle="#8a9099";x.textBaseline="top";
 const f0=Math.log(d.fc[0]),f1=Math.log(d.fc[n-1]);let last=-99;
 for(const [f,t] of [[31.5,"31"],[63,"63"],[125,"125"],[250,"250"],[500,"500"],[1000,"1k"],[2000,"2k"],[4000,"4k"],[8000,"8k"],[16000,"16k"]]){
  const p=cx(0)+(Math.log(f)-f0)/(f1-f0)*(cx(n-1)-cx(0));if(p-last<28||p<L||p>R)continue;last=p;x.fillText(t,p,B+2);}
}
layout();hpoll();poll();
</script></body></html>"""


class WebView:
    """Tiny read-only HTTP server: '/' = big-number page, '/data' = live JSON."""
    def __init__(self, port):
        self.state = {"value": None, "color": "#e8e8e8", "state": "off", "sub": "stopped"}
        self.api = {}
        self.hist = {"secs": 300, "pts": [], "bands": [], "warn": 95, "alarm": 100}   # for the graph, ~1/s
        self.rta = {}                    # for the RTA; only kept up to date while a browser asks for it
        self._rta_asked = -1e9
        self.closed = False
        self.ticks = collections.deque(maxlen=60)       # when the app's main loop ran (for the speed readout)
        page = (WEB_PAGE.replace("__SVG__", json.dumps(THUMB_SVG)).replace("__NUDGE__", json.dumps(THUMB_NUDGE))
                .replace("__FADER__", json.dumps(FADER_SVG)).encode())
        view = self

        class H(BaseHTTPRequestHandler):
            protocol_version = "HTTP/1.1"        # keep the connection open: the page asks 20 times a second
            timeout = 10                         # drop a connection nobody uses
            wbufsize = -1                        # headers + body leave in one packet (flushed after each request)
            disable_nagle_algorithm = True

            def do_GET(self):
                if view.closed:                  # Web view was switched off: don't keep serving old numbers
                    self.close_connection = True
                    return
                if self.path.startswith("/api/json"):
                    body, ctype = json.dumps(view.api).encode(), "application/json"
                elif self.path.startswith("/api/level"):
                    body, ctype = str(view.api.get("level", "--.-")).encode(), "text/plain; charset=utf-8"
                elif self.path.startswith("/hist"):
                    body, ctype = json.dumps(view.hist).encode(), "application/json"
                elif self.path.startswith("/data"):
                    d = view.state
                    if "rta" in self.path:       # /data?rta: the level and the RTA in one go
                        view._rta_asked = time.monotonic()
                        d = dict(d, rta=view.rta)
                    if "speed" in self.path:
                        d = dict(d, speed=view.speed())
                    body, ctype = json.dumps(d).encode(), "application/json"
                else:
                    body, ctype = page, "text/html; charset=utf-8"
                self.send_response(200)
                self.send_header("Content-Type", ctype)
                self.send_header("Cache-Control", "no-store")
                self.send_header("Access-Control-Allow-Origin", "*")
                self.send_header("Content-Length", str(len(body)))
                self.end_headers()
                self.wfile.write(body)

            def log_message(self, *a):
                pass

        class Server(ThreadingHTTPServer):
            request_queue_size = 64          # the default 5 can turn away a browser that reconnects, for seconds

        self.httpd = Server(("0.0.0.0", port), H)
        self.httpd.daemon_threads = True
        threading.Thread(target=self.httpd.serve_forever, daemon=True).start()
        self.port = port

    def speed(self):
        """How well the app's main loop keeps up: runs per second (20 is normal) and the longest recent wait."""
        now = time.monotonic()
        t = [x for x in list(self.ticks) if now - x < 3.0]
        gaps = [b - a for a, b in zip(t, t[1:] + [now])]
        return {"rate": round(len(t) / max(now - t[0], 0.05)) if t else 0,
                "gap": round(1000 * max(gaps)) if gaps else None, "version": APP_VERSION}

    def rta_wanted(self):
        """True while some browser has the RTA open (it asked in the last few seconds)."""
        return time.monotonic() - self._rta_asked < 3.0

    def urls(self):
        ips = set()
        try:
            s = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
            s.connect(("10.255.255.255", 1))
            ips.add(s.getsockname()[0])
            s.close()
        except Exception:
            pass
        try:
            for info in socket.getaddrinfo(socket.gethostname(), None, socket.AF_INET):
                ips.add(info[4][0])
        except Exception:
            pass
        ips = sorted(i for i in ips if not i.startswith("127."))
        return [f"http://{i}:{self.port}" for i in ips] or [f"http://localhost:{self.port}"]

    def stop(self):
        self.closed = True
        self.httpd.shutdown()
        self.httpd.server_close()


# ------------------------------------------------------------ settings ----

class SettingsDialog(QtWidgets.QDialog):
    def __init__(self, cfg, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Settings")
        self.setMinimumWidth(560)
        outer = QtWidgets.QVBoxLayout(self)
        tabs = QtWidgets.QTabWidget()
        outer.addWidget(tabs)

        def page(name):
            w = QtWidgets.QWidget(); f = QtWidgets.QFormLayout(w); tabs.addTab(w, name); return f

        # --- input: device, channel and mic profile (they rarely change mid-service, so they live here)
        main = parent if hasattr(parent, "dev") else None
        self.in_dev = None
        if main is not None:
            f = page("Input")
            self.in_dev = QtWidgets.QComboBox()
            for i in range(main.dev.count()):
                self.in_dev.addItem(main.dev.itemText(i), main.dev.itemData(i))
            self.in_dev.setCurrentIndex(main.dev.currentIndex())
            self.in_ch = QtWidgets.QComboBox()
            self.in_prof = QtWidgets.QComboBox(); self.in_prof.addItems(list(cfg["profiles"]))
            self.in_prof.setCurrentText(cfg["profile"])
            self._main_ch = main.ch.currentIndex()
            self.in_dev.currentIndexChanged.connect(self._fill_in_ch)
            self._fill_in_ch()
            f.addRow("Input device", self.in_dev)
            f.addRow("Channel", self.in_ch)
            f.addRow("Mic profile", with_tip(self.in_prof, "Mic profile"))
            f.addRow(QtWidgets.QLabel("Changing the input while the meter runs restarts it."))

        # --- meter
        f = page("Meter")
        self.w = QtWidgets.QComboBox(); self.w.addItems(["A", "C", "Z"]); self.w.setCurrentText(cfg["main_weight"])
        self.t = QtWidgets.QComboBox(); self.t.addItems(["Fast", "Slow"])
        self.t.setCurrentText("Fast" if cfg["main_time"] == "F" else "Slow")
        self.warn = QtWidgets.QDoubleSpinBox(); self.warn.setRange(0, 30); self.warn.setValue(cfg["warn_gap"])
        self.warn.setSuffix(" dB below red"); self.warn.setSpecialValueText("off")
        self.alarm = QtWidgets.QDoubleSpinBox(); self.alarm.setRange(40, 140); self.alarm.setValue(cfg["alarm"])
        self.long = QtWidgets.QSpinBox(); self.long.setRange(1, 120); self.long.setValue(cfg["long_leq_min"]); self.long.setSuffix(" min")
        self.src = QtWidgets.QComboBox(); self.src.addItems(["Live meter", "LAeq 1 min"])
        self.src.setCurrentIndex(0 if cfg["thumb_src"] == "live" else 1)
        f.addRow("Meter weighting", with_tip(self.w, "Weighting"))
        f.addRow("Meter speed", with_tip(self.t, "Speed"))
        f.addRow("Yellow warning starts", self.warn)
        f.addRow("Turn red / fader-down at (dB)", self.alarm)
        f.addRow("Thumb / color follows", self.src)
        f.addRow("Long Leq window", with_tip(self.long, "Long window"))
        main = parent if hasattr(parent, "calibrate") else None
        if main is not None:          # calibration lives here (and in the Tools menu), not on the toolbar
            cal = QtWidgets.QPushButton("Calibration wizard…"); cal.clicked.connect(main.calibrate)
            pink = QtWidgets.QPushButton("Pink noise + reference meter…"); pink.clicked.connect(main.calibrate_pink)
            cal.setToolTip("Calibrate a mic profile: acoustic calibrator, cal file, numbers by hand or pink noise")
            f.addRow("Mic calibration", h_group(cal, pink))

        # --- level targets
        tw = QtWidgets.QWidget(); tabs.addTab(tw, "Targets")
        tv = QtWidgets.QVBoxLayout(tw)
        tv.addWidget(QtWidgets.QLabel("Level ranges to aim for, e.g. Worship 80–90 dB or Speaking 65–70 dB.\n"
                                      "The active one shows as a green band and an \"in range\" note on the meter,\n"
                                      "the mini meter and the session graph. Switch with the 🎯 picker or press T.\n"
                                      "Tick Show to keep other ranges on the meter too, each in its own colour."))
        self.tg_table = QtWidgets.QTableWidget(0, 4)
        self.tg_table.setHorizontalHeaderLabels(["Name", "From (dB)", "To (dB)", "Show"])
        self.tg_table.horizontalHeaderItem(3).setToolTip(
            "Ticked ranges are always drawn on the meter (each in its own colour), alongside the active 🎯 target")
        self.tg_table.verticalHeader().setVisible(False)
        th = self.tg_table.horizontalHeader()
        th.setSectionResizeMode(0, QtWidgets.QHeaderView.Stretch)
        th.setSectionResizeMode(1, QtWidgets.QHeaderView.ResizeToContents)
        th.setSectionResizeMode(2, QtWidgets.QHeaderView.ResizeToContents)
        th.setSectionResizeMode(3, QtWidgets.QHeaderView.ResizeToContents)
        for tg in cfg.get("targets", []):
            self._add_target_row(tg)
        tv.addWidget(self.tg_table, 1)
        tb_ = QtWidgets.QHBoxLayout()
        add = QtWidgets.QPushButton("+ Add target")
        add.clicked.connect(lambda: self._add_target_row(dict(name=f"Target {self.tg_table.rowCount() + 1}",
                                                              lo=75.0, hi=85.0), edit=True))
        rem = QtWidgets.QPushButton("− Remove")
        rem.clicked.connect(self._remove_target_row)
        dflt = QtWidgets.QPushButton("Restore Worship + Speaking")
        dflt.setToolTip("Adds the built-in Worship 80–90 dB and Speaking 65–70 dB ranges back "
                        "(any that are missing; your own targets stay)")
        dflt.clicked.connect(self._restore_default_targets)
        all_ = QtWidgets.QPushButton("Show all")
        all_.setToolTip("Tick Show on every range (click again to untick them all)")
        all_.clicked.connect(self._toggle_show_all)
        tb_.addWidget(add); tb_.addWidget(rem); tb_.addWidget(all_); tb_.addStretch(); tb_.addWidget(dflt)
        tv.addLayout(tb_)
        tf = QtWidgets.QFormLayout()
        self.tg_src = QtWidgets.QComboBox()
        for k, label in TARGET_SRCS.items():
            self.tg_src.addItem(label, k)
        self.tg_src.setCurrentIndex(max(0, self.tg_src.findData(cfg.get("target_src", "leq1m"))))
        self.tg_src.setToolTip("What the \"in range / over / under\" note compares against the target")
        tf.addRow("Judge the target on", self.tg_src)
        tv.addLayout(tf)

        # --- display
        f = page("Display")
        self.theme = QtWidgets.QComboBox(); self.theme.addItems(["Follow system", "Dark", "Light"])
        self.theme.setCurrentIndex({"auto": 0, "dark": 1, "light": 2}[cfg["theme"]])
        self.style = QtWidgets.QComboBox(); self.style.addItems(["Big number + history", "Big number + bar"])
        self.style.setCurrentIndex(0 if cfg["meter_style"] == "history" else 1)
        self.hist = QtWidgets.QSpinBox(); self.hist.setRange(1, 30); self.hist.setSuffix(" min")
        self.hist.setValue(max(1, cfg["history_secs"] // 60))
        self.menubar = QtWidgets.QCheckBox("Show the live level in the menu bar (● 87.3)")
        self.menubar.setChecked(cfg["menubar"])
        f.addRow("Theme", self.theme)
        f.addRow("Meter style", self.style)
        f.addRow("History length", self.hist)
        f.addRow("", self.menubar)

        # --- logging
        f = page("Logging && reports")
        self.li = QtWidgets.QComboBox(); self.li.addItems(list(LOG_INTERVALS))
        self.li.setCurrentText(next(k for k, v in LOG_INTERVALS.items() if v == cfg["log_interval"]))
        self.logdir = QtWidgets.QLineEdit(cfg["log_dir"])
        row = QtWidgets.QHBoxLayout(); row.addWidget(self.logdir)
        b = QtWidgets.QPushButton("Browse…"); b.clicked.connect(lambda: self._browse(self.logdir)); row.addWidget(b)
        self.auto = QtWidgets.QLineEdit(cfg["autosave_dir"])
        self.auto.setPlaceholderText("off (e.g. your OneDrive folder)")
        row2 = QtWidgets.QHBoxLayout(); row2.addWidget(self.auto)
        b2 = QtWidgets.QPushButton("Browse…"); b2.clicked.connect(lambda: self._browse(self.auto)); row2.addWidget(b2)
        od = QtWidgets.QPushButton("Find OneDrive"); od.clicked.connect(self._onedrive); row2.addWidget(od)
        self.auto_rep = QtWidgets.QCheckBox("Save the PDF report + session CSV automatically when logging stops")
        self.auto_rep.setChecked(cfg["autosave_reports"])
        f.addRow("Log interval", self.li)
        f.addRow("Log folder", row)
        f.addRow("Auto-save folder", row2)
        f.addRow("", self.auto_rep)
        f.addRow("", QtWidgets.QLabel("With an auto-save folder, logs and reports go to\n"
                                      "<folder>/ServiceSPL/YYYY/YYYY-MM-DD[ - plan]/ instead of the log folder."))

        # --- integrations
        f = page("Integrations")
        self.comp = QtWidgets.QCheckBox("Send levels to Bitfocus Companion (OSC)")
        self.comp.setChecked(cfg["companion_on"])
        self.ch = QtWidgets.QLineEdit(cfg["companion_host"])
        self.cp = QtWidgets.QSpinBox(); self.cp.setRange(1, 65535); self.cp.setValue(int(cfg["companion_port"]))
        self.cb = QtWidgets.QLineEdit(cfg["companion_button"]); self.cb.setPlaceholderText("optional page/row/column, e.g. 1/0/0 (leftmost for 4 buttons)")
        f.addRow(self.comp)
        f.addRow("Companion computer", self.ch)
        f.addRow("Companion OSC port", self.cp)
        self.clay = QtWidgets.QComboBox()
        self.clay.addItem("One button: level + weighting", "one")
        self.clay.addItem("Four buttons in a row: 8 · 7 · .3 · dBA", "four")
        self.clay.setCurrentIndex(max(0, self.clay.findData(cfg.get("companion_layout", "one"))))
        self.clay.setToolTip("Four buttons: the button above and the 3 to its right show tens, ones, decimal and "
                             "the unit, all coloured green / yellow / red. Set their text size to Auto in Companion.")
        f.addRow("Paint button(s)", self.clay)
        f.addRow("Button location", self.cb)
        self.port = QtWidgets.QSpinBox(); self.port.setRange(1024, 65535); self.port.setValue(cfg["web_port"])
        f.addRow("Web view / API port", self.port)
        self.ndi_name = QtWidgets.QLineEdit(cfg["ndi_name"])
        self.ndi_size = QtWidgets.QComboBox(); self.ndi_size.addItems(["1280x720", "1920x1080", "960x540", "1280x360"])
        self.ndi_size.setCurrentText(cfg["ndi_size"])
        self.ndi_tr = QtWidgets.QCheckBox("Transparent background (for keying over video)")
        self.ndi_tr.setChecked(cfg["ndi_transparent"])
        self.ndi_lib = QtWidgets.QLineEdit(cfg["ndi_lib"]); self.ndi_lib.setPlaceholderText("auto-detect")
        row3 = QtWidgets.QHBoxLayout(); row3.addWidget(self.ndi_lib)
        b3 = QtWidgets.QPushButton("Browse…"); b3.clicked.connect(self._ndi_lib); row3.addWidget(b3)
        f.addRow("NDI source name", self.ndi_name)
        f.addRow("NDI size", self.ndi_size)
        f.addRow("", self.ndi_tr)
        f.addRow("NDI library", row3)

        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok | QtWidgets.QDialogButtonBox.Cancel)
        bb.accepted.connect(self.accept); bb.rejected.connect(self.reject)
        outer.addWidget(bb)

    def _add_target_row(self, tg, edit=False):
        r = self.tg_table.rowCount()
        self.tg_table.insertRow(r)
        self.tg_table.setItem(r, 0, QtWidgets.QTableWidgetItem(tg["name"]))
        for c, k in ((1, "lo"), (2, "hi")):
            sp = QtWidgets.QDoubleSpinBox(); sp.setRange(30, 130); sp.setDecimals(1); sp.setSingleStep(1)
            sp.setValue(float(tg[k])); sp.setSuffix(" dB")
            self.tg_table.setCellWidget(r, c, sp)
        show = QtWidgets.QCheckBox(); show.setChecked(bool(tg.get("show")))
        show.setToolTip("Always draw this range on the meter")
        box = QtWidgets.QWidget(); bl = QtWidgets.QHBoxLayout(box); bl.setContentsMargins(6, 0, 6, 0)
        bl.addWidget(show, 0, QtCore.Qt.AlignCenter); box.inner = show
        self.tg_table.setCellWidget(r, 3, box)
        self.tg_table.resizeRowsToContents()
        if edit:
            self.tg_table.setCurrentCell(r, 0)
            self.tg_table.editItem(self.tg_table.item(r, 0))

    def _restore_default_targets(self):
        names = {(self.tg_table.item(r, 0).text().strip() if self.tg_table.item(r, 0) else "").lower()
                 for r in range(self.tg_table.rowCount())}
        for tg in DEFAULTS["targets"]:
            if tg["name"].lower() not in names:
                self._add_target_row(dict(tg))

    def _toggle_show_all(self):
        boxes = [self.tg_table.cellWidget(r, 3).inner for r in range(self.tg_table.rowCount())]
        on = not all(b.isChecked() for b in boxes)
        for b in boxes:
            b.setChecked(on)

    def _remove_target_row(self):
        r = self.tg_table.currentRow()
        if r < 0:
            r = self.tg_table.rowCount() - 1
        if r >= 0:
            self.tg_table.removeRow(r)

    def targets(self):
        """The edited target list: blank names dropped, duplicates renamed, From/To put in order."""
        out, seen = [], set()
        for r in range(self.tg_table.rowCount()):
            it = self.tg_table.item(r, 0)
            name = (it.text() if it else "").strip()
            if not name:
                continue
            base, n = name, 2
            while name in seen:
                name = f"{base} {n}"; n += 1
            seen.add(name)
            lo, hi = sorted((self.tg_table.cellWidget(r, 1).value(), self.tg_table.cellWidget(r, 2).value()))
            out.append(dict(name=name, lo=lo, hi=hi, show=self.tg_table.cellWidget(r, 3).inner.isChecked()))
        return out

    def _browse(self, edit):
        d = QtWidgets.QFileDialog.getExistingDirectory(self, "Choose folder", edit.text() or os.path.expanduser("~"))
        if d:
            edit.setText(d)

    def _onedrive(self):
        d = find_onedrive()
        if d:
            self.auto.setText(d)
        else:
            message(self, "info", APP_NAME, "Couldn't find a OneDrive folder. Install OneDrive, "
                                              "sign in, then press Browse and pick it (Finder → OneDrive).")

    def _ndi_lib(self):
        path, _ = QtWidgets.QFileDialog.getOpenFileName(self, "NDI library", "/", "NDI runtime (libndi*.dylib *.dll *.so*)")
        if path:
            self.ndi_lib.setText(path)

    def _fill_in_ch(self, *_):
        dev = self.in_dev.currentData()
        n = 1
        if dev is not None and dev not in ("sim", "simcal") and sd is not None:
            try:
                n = sd.query_devices(dev)["max_input_channels"]
            except Exception:
                pass
        want = self.in_ch.currentIndex() if self.in_ch.count() else self._main_ch
        self.in_ch.clear()
        self.in_ch.addItems([f"Ch {i}" for i in range(1, max(1, n) + 1)])
        self.in_ch.setCurrentIndex(min(max(want, 0), self.in_ch.count() - 1))

    def apply(self, cfg):
        cfg.update(main_weight=self.w.currentText(), main_time=self.t.currentText()[0],
                   warn_gap=self.warn.value(), alarm=self.alarm.value(), long_leq_min=self.long.value(),
                   log_interval=LOG_INTERVALS[self.li.currentText()], log_dir=self.logdir.text(),
                   thumb_src="live" if self.src.currentIndex() == 0 else "leq1m",
                   web_port=self.port.value(), theme=["auto", "dark", "light"][self.theme.currentIndex()],
                   meter_style="history" if self.style.currentIndex() == 0 else "bar",
                   history_secs=self.hist.value() * 60, menubar=self.menubar.isChecked(),
                   autosave_dir=self.auto.text().strip(), autosave_reports=self.auto_rep.isChecked(),
                   companion_on=self.comp.isChecked(), companion_host=self.ch.text().strip() or "127.0.0.1",
                   companion_port=self.cp.value(), companion_button=self.cb.text().strip(),
                   companion_layout=self.clay.currentData(),
                   ndi_name=self.ndi_name.text().strip() or "ServiceSPL", ndi_size=self.ndi_size.currentText(),
                   ndi_transparent=self.ndi_tr.isChecked(), ndi_lib=self.ndi_lib.text().strip(),
                   targets=self.targets(), target_src=self.tg_src.currentData())


# ---------------------------------------------------------- PDF report ----

def write_pdf_report(path, sess, cfg, profile_name, prof, plan_label=""):
    """One-page (plus overflow) session report: summary, graph, markers and events."""
    saved = dict(T)
    T.update(PALETTES["light"])        # reports are always printed light
    try:
        w = QtGui.QPdfWriter(path)
        w.setPageSize(QtGui.QPageSize(QtGui.QPageSize.Letter))
        w.setResolution(144)
        w.setPageMargins(QtCore.QMarginsF(14, 14, 14, 14), QtGui.QPageLayout.Millimeter)
        w.setTitle("SPL session report")
        w.setCreator(f"{APP_NAME} {APP_VERSION}")
        p = QtGui.QPainter(w)
        W, H = w.width(), w.height()
        y = 0

        def text(s, size=10, bold=False, color="#1b1e23", x=0, width=None, align=QtCore.Qt.AlignLeft):
            nonlocal y
            f = QtGui.QFont("Helvetica", size); f.setBold(bold)
            p.setFont(f); p.setPen(QtGui.QColor(color))
            fm = QtGui.QFontMetricsF(f, w)       # the PDF's own resolution, not the screen's (lines overlapped)
            box = QtCore.QRectF(x, y, width or W - x, 1e6)
            flags = align | QtCore.Qt.AlignTop | QtCore.Qt.TextWordWrap      # long plan names wrap, not clip
            h = max(fm.boundingRect(box, flags, s).height(), fm.height())
            p.drawText(QtCore.QRectF(x, y + fm.height() * 0.1, box.width(), h), flags, s)
            return h + fm.height() * 0.3

        y += text("SPL Session Report", 20, True)
        y += text(" · ".join(x for x in (cfg.get("venue") or ("" if plan_label else "Untitled session"), plan_label,
                                          cfg.get("operator") or "") if x), 12, color="#5f6670")
        t = sess.col("time")
        start = datetime.datetime.fromtimestamp(t[0] if len(t) else sess.start)
        end = datetime.datetime.fromtimestamp(t[-1] if len(t) else time.time())
        y += text(f"{start:%A %B %d, %Y  %H:%M} – {end:%H:%M}   ·   Mic profile: {profile_name}   ·   "
                  f"{prof.get('cal_info') if prof.get('calibrated') else 'NOT CALIBRATED'}", 9, color="#5f6670")
        y += 10
        s = sess.summary()
        if s:
            items = [("Duration", hms(s["dur"])), ("LAeq", fmt(s["LAeq"])), ("LCeq", fmt(s["LCeq"])),
                     ("LC − LA", fmt(s["LCeq"] - s["LAeq"])), ("LAFmax", fmt(s["LAFmax"])),
                     ("LCpeak", fmt(s["LCpeak"])), ("LA10", fmt(s["L10"])), ("LA50", fmt(s["L50"])),
                     ("LA90", fmt(s["L90"])), ("Max LAeq 1 min", fmt(s["maxLAeq1m"])),
                     (f"Max LAeq {cfg['long_leq_min']} min", fmt(s["maxLong"])),
                     ("Dose OSHA HC / NIOSH", f"{s['doseOSHA']:.1f} % / {s['doseNIOSH']:.1f} %")]
            cols = 4
            cw = W / cols
            box_h = 70
            for i, (k, v) in enumerate(items):
                cx, cy = (i % cols) * cw, y + (i // cols) * (box_h + 8)
                p.setPen(QtGui.QPen(QtGui.QColor("#d3d7dd"), 1)); p.setBrush(QtGui.QColor("#f6f7f9"))
                p.drawRoundedRect(QtCore.QRectF(cx + 2, cy, cw - 8, box_h), 6, 6)
                f = QtGui.QFont("Helvetica", 8); p.setFont(f); p.setPen(QtGui.QColor("#5f6670"))
                p.drawText(QtCore.QRectF(cx + 10, cy + 4, cw - 20, 22), QtCore.Qt.AlignLeft, k)
                f = QtGui.QFont("Menlo", 15); f.setBold(True); p.setFont(f); p.setPen(QtGui.QColor("#1b1e23"))
                p.drawText(QtCore.QRectF(cx + 10, cy + 24, cw - 20, 40), QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter,
                           v.strip())
            y += math.ceil(len(items) / cols) * (box_h + 8) + 10
        gh = H * 0.30
        paint_session_graph(p, QtCore.QRectF(0, y, W, gh), sess, 0, cfg["alarm"], cfg["alarm"] - cfg["warn_gap"],
                            small_font=7)
        y += gh + 14
        tstats = [ts for ts in sess.target_stats() if ts["secs"] > 0]
        if tstats:
            y += text("Level targets (LAeq 1 min)", 12, True)
            for ts in tstats:
                n = ts["secs"]
                y += text(f"🎯 {target_label(ts['target'])}   ·   {hms(n)}   ·   in range {100 * ts['inr'] / n:.0f} %   ·   "
                          f"over {100 * ts['over'] / n:.0f} %   ·   under {100 * ts['under'] / n:.0f} %", 9)
            y += 10
        if sess.items:
            y += text("Service items", 12, True)
            cx = [0, W * 0.42, W * 0.52, W * 0.62, W * 0.72, W * 0.82, W * 0.91]
            hdr = ["Item", "Start", "Time", "LAeq", "LCeq", "LAFmax", "LCpeak"]
            f = QtGui.QFont("Helvetica", 8); f.setBold(True); p.setFont(f); p.setPen(QtGui.QColor("#5f6670"))
            for x0, h in zip(cx, hdr):
                p.drawText(QtCore.QRectF(x0, y, W * 0.4, 24), QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter, h)
            y += 26
            tend = t[-1] + 1 if len(t) else time.time()
            for i, (t0, title) in enumerate(sess.items):
                if y > H - 30:
                    w.newPage(); y = 0
                t1 = sess.items[i + 1][0] if i + 1 < len(sess.items) else tend
                st = item_stats(sess, t0, t1)
                vals = [title[:48], f"{datetime.datetime.fromtimestamp(t0):%H:%M}", hms(t1 - t0)]
                vals += [fmt(st[k]).strip() if st else "--.-" for k in ("LAeq", "LCeq", "LAFmax", "LCpeak")]
                over = st is not None and np.isfinite(st["LAeq"]) and st["LAeq"] >= cfg.get("pco_target", 999)
                f = QtGui.QFont("Helvetica", 9); p.setFont(f)
                for j, (x0, v) in enumerate(zip(cx, vals)):
                    p.setPen(QtGui.QColor("#dc3030" if over and j == 3 else "#1b1e23"))
                    p.drawText(QtCore.QRectF(x0, y, W * 0.4, 24), QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter, v)
                y += 24
            y += 10
        kinds = sess.event_kinds + ["event"] * (len(sess.events) - len(sess.event_kinds))
        rows = [(mt, "◆ " + txt) for mt, txt in sess.markers] + [
            (et, ("⚠ " if k == "alarm" else "· ") + txt) for (et, txt), k in zip(sess.events, kinds)]
        rows.sort()
        y += text("Markers and events", 12, True)
        if not rows:
            y += text("None", 9, color="#5f6670")
        for rt, txt in rows:
            if y > H - 30:
                w.newPage(); y = 0
            y += text(f"{datetime.datetime.fromtimestamp(rt):%H:%M:%S}   {txt}", 9)
        y += 8
        if y > H - 60:
            w.newPage(); y = 0
        y += text("Levels in dB re 20 µPa. A/C weighting and Fast/Slow per IEC 61672-1. LCpeak is 4x oversampled. "
                  "Dose figures are for guidance only.", 7, color="#5f6670")
        y += text(f"Generated by {APP_NAME} {APP_VERSION} on {datetime.datetime.now():%Y-%m-%d %H:%M}", 7, color="#5f6670")
        p.end()
    finally:
        T.clear(); T.update(saved)


# ---------------------------------------------------------- main window ---

def merge_cfg(saved):
    """DEFAULTS + a saved / imported config (handles v1 configs)."""
    cfg = copy.deepcopy(DEFAULTS)
    if saved and "profiles" not in saved:      # v1 config: turn the single calibration into a profile
        saved["profiles"] = {"Default": dict(DEFAULTS["profiles"]["Default"],
                                             offset=saved.get("cal_offset", 120.0),
                                             calibrated=saved.get("calibrated", False),
                                             cal_info=saved.get("cal_info", ""),
                                             method="calibrator" if saved.get("calibrated") else "")}
    for k in ("cal_offset", "calibrated", "cal_info"):
        saved.pop(k, None)
    cfg.update(saved)
    cfg.pop("theater", None)                  # Theater calibration was removed in 2.1
    for k in ("noise",):
        merged = copy.deepcopy(DEFAULTS[k]); merged.update(cfg.get(k) or {}); cfg[k] = merged
    if cfg["profile"] not in cfg["profiles"]:
        cfg["profile"] = next(iter(cfg["profiles"]))
    return cfg

BACKUP_KIND = "ServiceSPL settings backup"


class ElideLabel(QtWidgets.QLabel):
    """One-line label that shrinks with "…" instead of pushing its neighbours off the row.
    The full text is in the tooltip."""
    def __init__(self, text=""):
        super().__init__(text)
        self.setSizePolicy(QtWidgets.QSizePolicy.Preferred, QtWidgets.QSizePolicy.Preferred)

    def setText(self, text):
        super().setText(text)
        self.setToolTip(text.strip())
        self.updateGeometry(); self.update()

    def sizeHint(self):
        fm = self.fontMetrics()
        return QtCore.QSize(fm.horizontalAdvance(self.text()) + 4, max(fm.height() + 4, 22))

    def minimumSizeHint(self):
        return QtCore.QSize(0, self.sizeHint().height())

    def paintEvent(self, _):
        p = QtGui.QPainter(self)
        r = self.contentsRect()
        t = self.fontMetrics().elidedText(self.text(), QtCore.Qt.ElideRight, r.width())
        self.style().drawItemText(p, r, int(self.alignment()) | QtCore.Qt.AlignVCenter, self.palette(), self.isEnabled(),
                                  t, QtGui.QPalette.WindowText)


class StatusLine(ElideLabel):
    """The status messages, living on the bottom toolbar row (instead of a separate status bar).
    Same calls as QStatusBar: showMessage(text, timeout_ms), currentMessage(), clearMessage()."""
    def __init__(self):
        super().__init__("")
        self.setSizePolicy(QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Preferred)
        self.setStyleSheet(f"color:{T['dim']}; background:transparent; padding-left:6px;")
        self._timer = QtCore.QTimer(self); self._timer.setSingleShot(True)
        self._timer.timeout.connect(self.clearMessage)

    def sizeHint(self):
        return QtCore.QSize(0, super().sizeHint().height())

    def showMessage(self, text, timeout=0):
        self.setText(text)
        if timeout:
            self._timer.start(timeout)
        else:
            self._timer.stop()

    def currentMessage(self):
        return self.text()

    def clearMessage(self):
        self.setText("")


class CornerGrip(QtWidgets.QWidget):
    """Bottom-right corner handle that resizes the main window (macOS hides Qt's own size grip, and the native
    window edge is only a couple of pixels wide)."""
    def __init__(self, win):
        super().__init__()
        self.win = win
        self.setFixedSize(18, 18)
        self.setCursor(QtCore.Qt.SizeFDiagCursor)
        self.setToolTip("Drag to resize the window")
        self._start = None

    def paintEvent(self, _):
        p = QtGui.QPainter(self)
        p.setRenderHint(QtGui.QPainter.Antialiasing)
        p.setPen(QtCore.Qt.NoPen); p.setBrush(QtGui.QColor(T["dim"]))
        for i in range(3):                     # a little triangle of dots, the classic corner grip
            for j in range(3 - i):
                p.drawEllipse(QtCore.QPointF(15 - j * 5, 15 - i * 5), 1.4, 1.4)

    def mousePressEvent(self, ev):
        if ev.button() == QtCore.Qt.LeftButton:
            self._start = (ev.globalPosition().toPoint(), self.win.size())

    def mouseMoveEvent(self, ev):
        if self._start:
            p0, sz = self._start
            d = ev.globalPosition().toPoint() - p0
            self.win.resize(max(self.win.minimumSizeHint().width(), sz.width() + d.x()),
                            max(self.win.minimumSizeHint().height(), sz.height() + d.y()))

    def mouseReleaseEvent(self, ev):
        self._start = None
        if hasattr(self.win, "refit_later"):
            self.win.refit_later(0, 150)


class PopupPanel(QtWidgets.QFrame):
    """A panel that floats as a card over the dashboard but never leaves the main window.
    Drag its title bar to move it, the corner grip to resize, ✕ to close. Acts enough like a QDockWidget
    (toggleViewAction, windowTitle, show/hide) to sit in MainWindow.docks."""
    def __init__(self, title, widget, host, key, default_size=(460, 420)):
        super().__init__(host)
        self.host, self.key, self.default_size = host, key, default_size
        self.setObjectName("popuppanel")
        self.setWindowTitle(title)
        self.setAttribute(QtCore.Qt.WA_StyledBackground, True)
        shadow = QtWidgets.QGraphicsDropShadowEffect(self)
        shadow.setBlurRadius(36); shadow.setOffset(0, 6); shadow.setColor(QtGui.QColor(0, 0, 0, 150))
        self.setGraphicsEffect(shadow)
        v = QtWidgets.QVBoxLayout(self); v.setContentsMargins(10, 6, 10, 6); v.setSpacing(4)
        head = QtWidgets.QWidget(); head.setObjectName("popuphead"); head.setCursor(QtCore.Qt.SizeAllCursor)
        hl = QtWidgets.QHBoxLayout(head); hl.setContentsMargins(2, 0, 0, 0)
        self.title = QtWidgets.QLabel(title)
        x = QtWidgets.QToolButton(); x.setText("✕"); x.setAutoRaise(True); x.setToolTip("Close")
        x.setCursor(QtCore.Qt.PointingHandCursor); x.clicked.connect(self.hide)
        hl.addWidget(self.title, 1); hl.addWidget(x)
        v.addWidget(head)
        sc = QtWidgets.QScrollArea(); sc.setWidgetResizable(True); sc.setFrameShape(QtWidgets.QFrame.NoFrame)
        sc.setWidget(widget)
        v.addWidget(sc, 1)
        grip_row = QtWidgets.QHBoxLayout(); grip_row.setContentsMargins(0, 0, 0, 0)
        grip_row.addStretch(); grip_row.addWidget(QtWidgets.QSizeGrip(self), 0, QtCore.Qt.AlignRight)
        v.addLayout(grip_row)
        self._head = head
        head.installEventFilter(self)
        self.title.installEventFilter(self)
        self._drag = None
        self._act = QtGui.QAction(title, self); self._act.setCheckable(True)
        self._act.toggled.connect(lambda on: self.setVisible(on) if on != self.isVisible() else None)
        host.installEventFilter(self)
        self.setMinimumSize(220, 140)
        self.refresh_theme()
        self._placed = False
        self.hide()
        g = (host.cfg.get("popups") or {}).get(key)
        if g and g.get("rect"):
            self.setGeometry(*g["rect"])
            self._placed = True

    def refresh_theme(self):
        self.setStyleSheet(f"QFrame#popuppanel {{ background:{T['bg']}; border:1px solid {T['btn_border']}; "
                           "border-radius:10px; }"
                           "QLabel { background:transparent; font-weight:700; }")

    # dock-widget look-alikes
    def toggleViewAction(self):
        return self._act

    def isFloating(self):
        return False

    def setFloating(self, _):
        pass

    def setVisible(self, on):
        if on and not self._placed:
            r = self.host.centralWidget().geometry() if self.host.centralWidget() else self.host.rect()
            w, h = self.default_size
            self.setGeometry(r.right() - w - 16, r.top() + 16, w, h)
            self._placed = True
        super().setVisible(on)
        if on:
            self.keep_inside()
            self.raise_()
        if self._act.isChecked() != on:
            self._act.setChecked(on)
        self.save()

    def keep_inside(self):
        """Stay inside the dashboard area (below the toolbars, above the bottom bar); shrink if it got smaller."""
        r = self.host.rect().adjusted(4, 4, -4, -4)
        try:
            top = max(tb.geometry().bottom() for tb in (self.host.findChild(QtWidgets.QToolBar, "toolbar"),
                                                         self.host.tools_bar) if tb is not None and tb.isVisible())
            bottom = self.host.outputs_bar.geometry().top()
            r = QtCore.QRect(r.left(), top + 4, r.width(), max(120, bottom - top - 8))
        except Exception:
            pass
        g = self.geometry()
        w, h = min(g.width(), r.width()), min(g.height(), r.height())
        x = min(max(g.x(), r.left()), r.right() - w + 1)
        y = min(max(g.y(), r.top()), r.bottom() - h + 1)
        if (x, y, w, h) != (g.x(), g.y(), g.width(), g.height()):
            self.setGeometry(x, y, w, h)

    def save(self):
        if self._placed:
            g = self.geometry()
            self.host.cfg.setdefault("popups", {})[self.key] = dict(rect=[g.x(), g.y(), g.width(), g.height()],
                                                                     visible=self.isVisible())

    def resizeEvent(self, ev):
        super().resizeEvent(ev)
        self.save()

    def moveEvent(self, ev):
        super().moveEvent(ev)
        self.save()

    def eventFilter(self, obj, ev):
        t = ev.type()
        if obj is self.host:
            if t == QtCore.QEvent.Resize and self.isVisible():
                QtCore.QTimer.singleShot(0, self.keep_inside)     # after the toolbars have re-wrapped
            return False
        if t == QtCore.QEvent.MouseButtonPress and ev.button() == QtCore.Qt.LeftButton:
            self._drag = ev.globalPosition().toPoint() - self.pos()
            self.raise_()
            return True
        if t == QtCore.QEvent.MouseMove and self._drag is not None:
            self.move(ev.globalPosition().toPoint() - self._drag)
            self.keep_inside()
            return True
        if t == QtCore.QEvent.MouseButtonRelease and self._drag is not None:
            self._drag = None
            self.save()
            return True
        return False

    def mousePressEvent(self, ev):
        self.raise_()
        super().mousePressEvent(ev)


class MainWindow(QtWidgets.QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle(APP_NAME)
        self.setDockOptions(QtWidgets.QMainWindow.AnimatedDocks | QtWidgets.QMainWindow.AllowTabbedDocks)
        self.cfg = self.load_cfg()
        self.apply_theme()
        self.engine = self.stream = self.sim = None
        self.q = queue.Queue()
        self.xruns = 0
        self.log_file = self.log_writer = None
        self.log_rows = 0
        self.pending = []      # per-second records waiting to be logged
        self.pending_notes = []
        self.session = Session()
        self.session.targets.append((time.time(), self.active_target()))
        self.alarm_armed = {}
        self.dose_flags = set()
        self.last_rec = {}
        self.bad_until = 0.0
        self.last_1m = float("nan")
        self.mini = None
        self.web = None
        self.menubar_meter = None
        self.companion = CompanionLink()
        self.ndi = None
        self.noise_player = NoisePlayer()     # pink noise out of the speakers (calibration, room EQ)
        self.noise_player.owner = None
        self.card = {"level": "--.-", "color": "#8a9099", "state": "off", "sub": "stopped"}
        self.current_item = ""
        self.pco_plan_label = ""
        self.sched_key = None
        self.sched_skip = set()
        self._sched_stopping = False
        self._last_sec = 0
        self._ref_since, self._ref_armed, self._glitch_next = None, True, 0.0
        self._build_ui()
        self.combo = KeyCombo(self, self.toggle_vu_skin)
        if self.cfg.get("vu_skin"):
            self.meter.set_vu(True)
        self.populate_devices()
        self.restore_layout()
        self.refresh_targets()
        self._adopt_shortcuts()
        self.update_compact()
        self.update_menubar_meter()
        self.timer = QtCore.QTimer(self)
        self.timer.timeout.connect(self.tick)
        self.timer.setTimerType(QtCore.Qt.PreciseTimer)
        self.timer.start(50)
        keep_awake()
        self.ndi_timer = QtCore.QTimer(self)
        self.ndi_timer.timeout.connect(self.send_ndi)
        try:
            QtGui.QGuiApplication.styleHints().colorSchemeChanged.connect(lambda *_: self.on_theme_change())
        except Exception:
            pass

    # ---------- config
    def load_cfg(self):
        saved = {}
        for path in (CFG_PATH, OLD_CFG_PATH):      # carry settings + mic profiles over from SPL Monitor
            try:
                with open(path) as f:
                    saved = json.load(f)
                break
            except Exception:
                continue
        return merge_cfg(saved)

    def save_cfg(self):
        try:
            os.makedirs(CFG_DIR, exist_ok=True)
            tmp = CFG_PATH + ".tmp"
            with open(tmp, "w") as f:
                json.dump(self.cfg, f, indent=2)
            os.replace(tmp, CFG_PATH)
        except Exception:
            pass

    def active_profile(self):
        return self.cfg["profiles"][self.cfg["profile"]]

    # ---------- settings backup
    def export_settings(self, path=None, include_secret=None):
        """Write every setting (mic profiles with their cal curves, layout, integrations...) to one file."""
        if path is None:
            stamp = datetime.date.today().isoformat()
            default = os.path.join(os.path.expanduser("~/Desktop"), f"ServiceSPL settings {stamp}.servicespl.json")
            path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Export settings", default,
                                                            "ServiceSPL settings (*.servicespl.json *.json)")
            if not path:
                return None
        secret = secret_get("pco") or self.cfg.get("pco_secret", "")
        if include_secret is None:
            include_secret = False
            if secret:
                r = ask_box(
                    self, "Include the Planning Center secret?",
                    "Include your Planning Center secret in the file?\n\nYes: importing restores the PCO "
                    "connection too, but anyone with the file can read your Planning Center data. Keep it somewhere "
                    "private.\nNo: you'll paste the secret again after importing.",
                    QtWidgets.QMessageBox.Yes | QtWidgets.QMessageBox.No, QtWidgets.QMessageBox.No)
                include_secret = r == QtWidgets.QMessageBox.Yes
        self.cfg["win_geom"] = base64.b64encode(bytes(self.saveGeometry())).decode()
        self.cfg["dock_state"] = base64.b64encode(bytes(self.saveState())).decode()
        settings = copy.deepcopy(self.cfg)
        settings.pop("pco_secret", None)
        data = {"kind": BACKUP_KIND, "app_version": APP_VERSION, "format": 1,
                "exported": datetime.datetime.now().isoformat(timespec="seconds"),
                "settings": settings, "secrets": {"pco": secret} if include_secret and secret else {}}
        try:
            with open(path, "w", encoding="utf-8") as f:
                json.dump(data, f, indent=2)
        except OSError as ex:
            message(self, "warn", "Export settings", f"Couldn't write the file:\n{ex}")
            return None
        n = len(self.cfg["profiles"])
        self.status.showMessage(f"Settings exported ({n} mic profile{'s' if n != 1 else ''}"
                                f"{', with PCO secret' if data['secrets'] else ''}) to {path}", 8000)
        return path

    def import_settings(self, path=None, confirm=True, restart=True):
        if path is None:
            path, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Import settings", os.path.expanduser("~/Desktop"),
                                                            "ServiceSPL settings (*.servicespl.json *.json);;All files (*)")
            if not path:
                return False
        try:
            with open(path, encoding="utf-8") as f:
                data = json.load(f)
            if data.get("kind") == BACKUP_KIND:
                saved, secrets = data.get("settings") or {}, data.get("secrets") or {}
            elif isinstance(data, dict) and ("profiles" in data or "alarm" in data):
                saved, secrets = data, {}          # a raw config.json works too
            else:
                raise ValueError("This isn't a ServiceSPL settings file.")
            cfg = merge_cfg(saved)
        except Exception as ex:
            message(self, "warn", "Import settings", f"Couldn't read that file:\n{ex}")
            return False
        if confirm:
            profs = ", ".join(cfg["profiles"])
            r = ask_box(
                self, "Import settings",
                f"Replace all current settings with the ones in this file?\n\nMic profiles: {profs}\n"
                f"Exported {data.get('exported', 'from a config file')}"
                + (" · includes the Planning Center secret" if secrets.get("pco") else "")
                + "\n\nServiceSPL restarts to load them.",
                QtWidgets.QMessageBox.Yes | QtWidgets.QMessageBox.No, QtWidgets.QMessageBox.Yes)
            if r != QtWidgets.QMessageBox.Yes:
                return False
        if secrets.get("pco"):
            if not secret_set("pco", secrets["pco"]):
                cfg["pco_secret"] = secrets["pco"]
        self.cfg = cfg
        self.save_cfg()
        self._imported = True                     # don't overwrite the imported file on the way out
        if restart:
            self.restart_app()
        return True

    def restart_app(self):
        if getattr(sys, "frozen", False):
            exe = sys.executable
            if sys.platform == "darwin" and ".app/Contents/MacOS/" in exe:
                QtCore.QProcess.startDetached("/bin/sh", ["-c", f'sleep 1; open -n "{exe.split(".app/")[0]}.app"'])
            else:
                QtCore.QProcess.startDetached(exe, sys.argv[1:])
        else:
            QtCore.QProcess.startDetached(sys.executable, [os.path.abspath(sys.argv[0])] + sys.argv[1:])
        self.close()

    # ---------- theme
    def apply_theme(self):
        mode = self.cfg["theme"]
        dark = system_is_dark() if mode == "auto" else mode == "dark"
        T.clear(); T.update(PALETTES["dark" if dark else "light"])
        QtWidgets.QApplication.instance().setStyleSheet(style_sheet())

    def on_theme_change(self):
        self.apply_theme()
        for t in self.meter.tiles():
            t.refresh_theme()
        self.meter.apply_style()
        for w in (self.dose_panel, self.mini, self.pco_panel, self.docks["dose"], self.docks["pco"], self.docks["room"]):
            if w is not None:
                w.refresh_theme()
        self.apply_cfg_to_ui()
        for w in self.findChildren(QtWidgets.QWidget):
            w.update()
        if self.menubar_meter:
            self.menubar_meter._last = ("", "")

    # ---------- UI
    def _build_ui(self):
        tb = QtWidgets.QToolBar("Main"); tb.setObjectName("toolbar"); tb.setMovable(False); self.addToolBar(tb)
        self.dev = QtWidgets.QComboBox(); self.dev.setMinimumWidth(150)
        self.dev.setSizeAdjustPolicy(QtWidgets.QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.dev.setMinimumContentsLength(16)
        self.ch = QtWidgets.QComboBox(); self.ch.setMinimumWidth(80)
        self.dev.currentIndexChanged.connect(self.fill_channels)
        self.dev.currentIndexChanged.connect(self.auto_profile)
        self.run_btn = QtWidgets.QPushButton("OFF"); self.run_btn.setCheckable(True)
        self.run_btn.setToolTip("The meter is OFF: click to turn it ON")
        self.run_btn.clicked.connect(self.toggle_run)
        self.prof_cb = QtWidgets.QComboBox(); self.prof_cb.setMinimumWidth(110)
        self.prof_cb.setSizeAdjustPolicy(QtWidgets.QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.prof_cb.setMinimumContentsLength(10)
        self.prof_cb.setToolTip(GLOSSARY["Mic profile"])
        self.prof_cb.activated.connect(lambda i: self.set_profile(self.prof_cb.itemText(i)))
        rst = QtWidgets.QPushButton("Reset"); rst.setToolTip("Reset Leq / Max / Peak / Ln (not the dose or session)")
        rst.clicked.connect(self.reset_stats)
        self.log_btn = QtWidgets.QPushButton(" Log"); self.log_btn.setObjectName("log")
        self.log_btn.setIcon(rec_icon(False)); self.log_btn.setIconSize(QtCore.QSize(20, 20))
        self.log_btn.setCheckable(True); self.log_btn.clicked.connect(self.toggle_log)
        red = QtWidgets.QWidget()
        rl = QtWidgets.QHBoxLayout(red); rl.setContentsMargins(0, 0, 0, 0); rl.setSpacing(2)
        lbl = QtWidgets.QLabel("  Red at ")
        self.red_lbl = lbl
        self.red_at = QtWidgets.QDoubleSpinBox()
        self.red_at.setRange(50, 130); self.red_at.setDecimals(1); self.red_at.setSingleStep(1)
        self.red_at.setSuffix(" dB"); self.red_at.setValue(self.cfg["alarm"])
        self.red_at.setToolTip("Readings at or above this level turn red and show the fader-down icon")
        self.red_at.valueChanged.connect(self.set_red_at)
        red_tip = InfoTip(GLOSSARY["Red at"]); red_tip.setContentsMargins(4, 0, 4, 0)
        rl.addWidget(lbl); rl.addWidget(self.red_at); rl.addWidget(red_tip)
        tgt = QtWidgets.QWidget()
        tl = QtWidgets.QHBoxLayout(tgt); tl.setContentsMargins(0, 0, 0, 0); tl.setSpacing(2)
        self.target_cb = QtWidgets.QComboBox()
        self.target_cb.setSizeAdjustPolicy(QtWidgets.QComboBox.AdjustToContents)
        self.target_cb.setToolTip("Level target for this part of the service (press T to switch). "
                                  "Edit the targets in Settings → Targets.")
        self.target_cb.activated.connect(lambda i: self.set_target(self.target_cb.itemData(i)))
        tl.addWidget(QtWidgets.QLabel("  🎯 ")); tl.addWidget(self.target_cb)
        st = QtWidgets.QPushButton("Settings…"); st.clicked.connect(self.settings)
        self.top_bar = ReorderBar("top")
        # input device, channel and mic profile live in Settings → Input (kept here, hidden, as the source of truth)
        for w in (self.dev, self.ch, self.prof_cb):
            w.setParent(self); w.hide()
        for key, w in (("start", self.run_btn), ("reset", rst)):   # Log + Marker: Session panel
            self.top_bar.add(key, w)
        self.top_bar.divider("div_top1")
        self.top_bar.add("red_at", red)
        self.top_bar.add("target", tgt)
        self.top_bar.divider("div_top2")
        self.top_bar.add("settings", st)
        top_act = tb.addWidget(self.top_bar)
        # compact mode on Windows / Linux: the menu bar folds into this ☰ button (macOS keeps its own menu bar)
        self.ham_btn = QtWidgets.QToolButton(); self.ham_btn.setText("☰")
        self.ham_btn.setToolTip("Menu: File, View, Tools, Help")
        self.ham_btn.setPopupMode(QtWidgets.QToolButton.InstantPopup)
        self.ham_btn.setStyleSheet("QToolButton { font-size:13pt; padding:1px 8px; } "
                                   "QToolButton::menu-indicator { image:none; width:0; }")
        self.ham_menu = QtWidgets.QMenu(self.ham_btn)
        self.ham_menu.aboutToShow.connect(self._fill_ham_menu)
        self.ham_btn.setMenu(self.ham_menu)
        self.ham_act = tb.insertWidget(top_act, self.ham_btn)
        self.ham_act.setVisible(False)

        # Mini, Web view and NDI: their own bar at the bottom of the window
        self.mini_btn = QtWidgets.QPushButton("Mini ⤡")
        self.mini_btn.setToolTip("Shrink to a small always-on-top box")
        self.mini_btn.clicked.connect(self.enter_mini)
        self.web_btn = QtWidgets.QPushButton("Web view")
        self.web_btn.setCheckable(True)
        self.web_btn.setToolTip("Show the meter in a browser on another computer (e.g. the Proton)")
        self.web_btn.clicked.connect(self.toggle_web)
        self.ndi_btn = QtWidgets.QPushButton("NDI")
        self.ndi_btn.setCheckable(True)
        self.ndi_btn.setToolTip("Send just the meter graphic as an NDI source for your video switcher")
        self.ndi_btn.clicked.connect(self.toggle_ndi)
        bottom = QtWidgets.QToolBar("Outputs"); bottom.setObjectName("outputs_bar"); bottom.setMovable(False)
        self.addToolBar(QtCore.Qt.BottomToolBarArea, bottom)
        out_lbl = QtWidgets.QLabel("  Show the meter on:  ")
        out_lbl.setObjectName("outlbl")
        self.out_lbl_act = bottom.addWidget(out_lbl)
        self.out_bar = ReorderBar("outputs")
        for key, w in (("mini", self.mini_btn), ("web", self.web_btn), ("ndi", self.ndi_btn)):
            self.out_bar.add(key, w)
        bottom.addWidget(self.out_bar)
        self.outputs_bar = bottom
        # status messages + calibration state ride on the bottom toolbar row (no separate status bar line)
        self.cal_lbl = ElideLabel()
        self.status = StatusLine()
        self.corner_grip = CornerGrip(self)      # our own grip works on macOS too
        # a 5 px strip just inside the left / right / bottom edges that resizes the window, so you don't have to
        # find macOS's hairline-thin edge
        self.setContentsMargins(5, 0, 5, 5)
        self.setMouseTracking(True)
        self._edge_drag = None

        self.meter = MeterPanel(self)
        self.setCentralWidget(self.meter)
        self.thumb = self.meter.thumb
        self.rta_panel = RtaPanel(self)
        self.spectro_panel = SpectroPanel(self.rta_panel.spectro)
        self.dose_panel = DosePanel(self)
        self.session_panel = SessionPanel(self)
        self.pco_panel = PcoPanel(self)
        self.docks = {}
        for name, title, w, area in (("rta", "RTA · 1/3 octave", self.rta_panel, QtCore.Qt.RightDockWidgetArea),
                                     ("spectro", "Spectrogram", self.spectro_panel, QtCore.Qt.RightDockWidgetArea),
                                     ("session", "Session · markers · alarms · export", self.session_panel,
                                      QtCore.Qt.BottomDockWidgetArea)):
            d = QtWidgets.QDockWidget(title, self)
            d.setObjectName("dock_" + name)
            sc = TidyScroll()          # panels scroll instead of forcing the window bigger
            sc.setWidgetResizable(True)
            sc.setFrameShape(QtWidgets.QFrame.NoFrame)
            sc.setWidget(w)
            sc.setMinimumSize(120, 16)       # small enough that a quarter-screen window fits every panel
            d.setWidget(sc)
            # no "float": panels always stay inside the main window
            d.setFeatures(QtWidgets.QDockWidget.DockWidgetMovable | QtWidgets.QDockWidget.DockWidgetClosable)
            self.addDockWidget(area, d)
            self.docks[name] = d
        self.splitDockWidget(self.docks["rta"], self.docks["spectro"], QtCore.Qt.Horizontal)   # side by side
        # Dosimeter and Planning Center: pop-up cards that float over the dashboard, inside the window
        self.docks["dose"] = PopupPanel("Dosimeter · OSHA / NIOSH", self.dose_panel, self, "dose", (420, 520))
        self.docks["pco"] = PopupPanel("Service · Planning Center Live", self.pco_panel, self, "pco", (620, 480))
        self.room_panel = RoomPanel(self)
        self.docks["room"] = PopupPanel("Room acoustics · reverb · EQ · bass · speech · phase", self.room_panel,
                                        self, "room", (1000, 700))
        if not self.cfg.get("dock_state"):
            QtCore.QTimer.singleShot(0, self.default_dock_sizes)

        # panel buttons (same as the View menu), on the top row. Unlock 🔒 to drag them into a new order.
        self.addToolBarBreak()
        tools = QtWidgets.QToolBar("Tools"); tools.setObjectName("tools_bar"); tools.setMovable(False)
        self.addToolBar(tools)
        self.tool_actions = {}
        # one top row: the panel / window buttons join the main bar (unlock 🔒 to rearrange them)
        self.tool_bar = self.top_bar
        self.top_bar.divider("div_tools")
        self.pop_bar = ReorderBar("popups")     # pop-up cards: right side of the bottom bar
        for name, short in (("rta", "RTA 1/3 oct"), ("div_rta", None), ("spectro", "Spectrogram"),
                            ("session", "Session"), ("div_view", None), ("dose", "Dosimeter"),
                            ("pco", "Planning Center"), ("room", "Room")):
            if short is None:
                self.tool_bar.divider(name)
                continue
            bar = self.pop_bar if name in ("dose", "pco", "room") else self.tool_bar
            d = self.docks[name]
            btn = QtWidgets.QPushButton(short); btn.setCheckable(True); btn.setObjectName("panelbtn")
            btn.setToolTip(f"Show or hide the {d.windowTitle()} panel")
            tva = d.toggleViewAction()
            btn.setChecked(tva.isChecked())
            tva.toggled.connect(btn.setChecked)
            btn.clicked.connect(lambda on, d=d: (d.show(), d.raise_()) if on else d.hide())
            bar.add(name, btn)
            self.tool_actions[name] = btn
        for key, text, tip, fn in (
                ("show_all", "Show all", "Show every docked panel", lambda: [d.show() for d in self.docked()]),
                ("quarter", "¼ screen", "Shrink the window to a quarter of the screen", self.quarter_size),
                ("fit", "Fit", "Fill the screen without going past its edges",
                 lambda: (self.resize(10_000, 10_000), self.fit_to_screen()))):
            b = QtWidgets.QPushButton(text); b.setToolTip(tip); b.clicked.connect(fn)
            self.tool_bar.add(key, b)
        self.lock_btn = QtWidgets.QPushButton(); self.lock_btn.setCheckable(True)
        self.lock_btn.setObjectName("lockbtn")
        self.lock_btn.setStyleSheet("QPushButton#lockbtn { padding:5px 9px; font-size:12pt; }")
        self.lock_btn.clicked.connect(lambda on: self.set_bars_locked(not on))
        self.tool_bar.set_tail(self.lock_btn)   # rides at the end of the row and wraps with the buttons
        tools.hide()                             # kept (empty) only so older saved window layouts still restore
        tools.toggleViewAction().setVisible(False)
        self.out_lbl = out_lbl
        self.tools_bar = tools
        self.outputs_bar.addWidget(self.status)         # expands into the free space, "…" when tight
        self.cal_lbl_act = self.outputs_bar.addWidget(self.cal_lbl)
        self.outputs_bar.addWidget(self.pop_bar)
        grip_box = QtWidgets.QWidget(); gl = QtWidgets.QVBoxLayout(grip_box)
        gl.setContentsMargins(4, 0, 0, 0); gl.addStretch(); gl.addWidget(self.corner_grip)
        self.outputs_bar.addWidget(grip_box)
        self.bars = (self.top_bar, self.out_bar, self.pop_bar)
        order = dict(self.cfg.get("bar_order") or {})
        if order.get("top") and "rta" not in order["top"]:   # saved by 2.2.3 or older (two rows): join them
            order["top"] = order["top"] + ["div_tools"] + (order.pop("tools", None) or [])
        for bar in self.bars:
            bar.defaults = bar.order()               # for "Reset toolbar button order"
            bar.apply_order(order.get(bar.name))
            bar.changed.connect(lambda keys, bar=bar: self.save_bar_order(bar, keys))
        self.set_bars_locked(True)

        mb = self.menuBar()
        fm = mb.addMenu("&File")
        fm.addAction("Export session CSV…", lambda: self.export_csv(), QtGui.QKeySequence("Ctrl+E"))
        fm.addAction("Export PDF report…", lambda: self.export_pdf(), QtGui.QKeySequence("Ctrl+P"))
        fm.addAction("New session", lambda: self.new_session())
        fm.addSeparator()
        fm.addAction("Export settings…", lambda: self.export_settings())
        fm.addAction("Import settings…", lambda: self.import_settings())
        fm.addSeparator()
        fm.addAction("Settings…", self.settings, QtGui.QKeySequence("Ctrl+,"))
        vm = mb.addMenu("&View")
        for i, k in enumerate(("rta", "spectro", "session", "dose", "pco", "room"), 1):    # ⌘1-⌘6 show / hide panels
            self.docks[k].toggleViewAction().setShortcut(QtGui.QKeySequence(f"Ctrl+{i}"))
        for d in self.docks.values():
            vm.addAction(d.toggleViewAction())
        vm.addSeparator()
        vm.addAction("Show all panels", lambda: [d.show() for d in self.docked()])
        vm.addAction("Hide all panels", lambda: [d.hide() for d in self.docks.values()])
        vm.addSeparator()
        vm.addAction("Mini meter", self.enter_mini, QtGui.QKeySequence("Ctrl+Shift+M"))
        self.web_act = vm.addAction("Web view", lambda: self.web_btn.click())
        self.ndi_act = vm.addAction("NDI output", lambda: self.ndi_btn.click())
        vm.addSeparator()
        self.lock_act = vm.addAction("Lock toolbar buttons", lambda: self.lock_btn.click())
        self.lock_act.setCheckable(True); self.lock_act.setChecked(True)
        vm.addAction("Reset toolbar button order", self.reset_bar_order)
        cm = vm.addMenu("Compact mode")
        grp = QtGui.QActionGroup(self)
        self.compact_acts = {}
        for key, text in (("auto", "Automatic (small windows, ¼ screen)"), ("on", "Always on"), ("off", "Off")):
            a = cm.addAction(text, lambda k=key: self.set_compact_pref(k))
            a.setCheckable(True); a.setChecked(self.cfg.get("compact", "auto") == key); grp.addAction(a)
            self.compact_acts[key] = a
        vm.addSeparator()
        vm.addAction("Quarter-screen size", self.quarter_size)
        vm.addAction("Fit to screen", lambda: (self.resize(10_000, 10_000), self.fit_to_screen()))
        tm = mb.addMenu("&Tools")
        tm.addAction("Meter ON / OFF", lambda: self.run_btn.click(), QtGui.QKeySequence("Ctrl+R"))
        tm.addAction("Log on / off", lambda: self.log_btn.click(), QtGui.QKeySequence("Ctrl+L"))
        tm.addSeparator()
        tm.addAction("Calibration wizard…", self.calibrate)
        tm.addAction("Calibrate with pink noise from my speakers…", self.calibrate_pink)
        tm.addAction("Room acoustics (reverb, EQ, speech, phase)…", lambda: self.show_room())
        tm.addAction("Drop marker", lambda: self.add_marker(), QtGui.QKeySequence("M"))
        tm.addAction("Marker with note…", self.add_marker_note, QtGui.QKeySequence("Shift+M"))
        tm.addAction("Next level target", self.cycle_target, QtGui.QKeySequence("T"))
        tm.addAction("Reset Leq / Max / Peak", self.reset_stats, QtGui.QKeySequence("Ctrl+Shift+R"))
        tm.addAction("Reset dose", self.dose_panel.reset)
        tm.addAction("Logging schedule…", self.edit_schedule)
        tm.addAction("Start service item…", self.pco_panel.manual_item)
        hm = mb.addMenu("&Help")
        hm.addAction("Guide…", lambda: self.guide())
        hm.addAction("Keyboard shortcuts…", self.show_shortcuts, QtGui.QKeySequence("Ctrl+/"))
        hm.addAction("Room EQ helper…", lambda: self.guide("Room EQ"))
        hm.addAction("Room acoustics how-to…", lambda: self.guide("Room acoustics"))
        hm.addAction("Calibrate with pink noise from my speakers…", self.calibrate_pink)
        hm.addSeparator()
        about = hm.addAction(f"About {APP_NAME}", self.about)
        about.setMenuRole(QtGui.QAction.AboutRole)
        self.refresh_profiles()
        self.apply_cfg_to_ui()

    # ---------- resizing: toolbars wrap onto extra rows instead of setting a huge minimum width
    def fit_bars(self):
        w = self.width()
        if getattr(self, "_fit_w", None) == w:
            return
        self._fit_w = w
        st = self.style()          # toolbar margins differ per platform (macOS adds more): leave a little slack
        pad = 20 + 2 * (st.pixelMetric(QtWidgets.QStyle.PM_ToolBarItemMargin)
                        + st.pixelMetric(QtWidgets.QStyle.PM_ToolBarFrameWidth)) \
            + st.pixelMetric(QtWidgets.QStyle.PM_ToolBarItemSpacing)
        self.top_bar.set_avail(w - pad)
        self.tool_bar.set_avail(w - pad)
        # bottom bar stays on one line: first drop the label, then use short names, wrap only as a last resort
        def widths():
            for b in (self.out_bar, self.pop_bar):
                b.lay.invalidate()
            return self.out_bar.lay.sizeHint().width(), self.pop_bar.lay.sizeHint().width()
        lbl_w = self.out_lbl.sizeHint().width()
        cal_w = min(self.cal_lbl.sizeHint().width(), max(48, int(w * 0.22)))   # calibration state: "…" if long
        self.cal_lbl.setFixedWidth(cal_w)
        pad += cal_w + 30                            # + the corner grip
        self.set_bottom_compact(False)
        one_out, one_pop = widths()
        show_lbl = one_out + one_pop + lbl_w <= w - pad - 12 - 160   # keep room for the status text
        if not show_lbl and one_out + one_pop > w - pad - 12:
            self.set_bottom_compact(True)
            one_out, one_pop = widths()
        self.out_lbl_act.setVisible(show_lbl)
        rest = w - pad - (lbl_w if show_lbl else 0) - 12
        if one_out + one_pop <= rest:
            self.out_bar.set_avail(one_out); self.pop_bar.set_avail(one_pop)
        else:                                       # tiny window: share the row so each side wraps evenly
            self.out_bar.set_avail(rest // 2); self.pop_bar.set_avail(rest - rest // 2)

    BOTTOM_SHORT = {"mini": ("Mini ⤡", "Mini"), "web": ("Web view", "Web"), "ndi": ("NDI", "NDI"),
                    "dose": ("Dosimeter", "Dose"), "pco": ("Planning Center", "PCO")}

    def set_bottom_compact(self, on):
        """Short names and tighter padding on the bottom bar so it fits on one line in a narrow window."""
        if getattr(self, "_bottom_compact", None) == on:
            return
        self._bottom_compact = on
        for bar in (self.out_bar, self.pop_bar):
            for key, b in bar.items.items():
                if key in self.BOTTOM_SHORT:
                    b.setText(self.BOTTOM_SHORT[key][1 if on else 0])
                    b.setStyleSheet("QPushButton { padding:5px 7px; }" if on else "")

    def resizeEvent(self, ev):
        self.fit_bars()
        super().resizeEvent(ev)
        self.refit_later()
        if getattr(self, "_compact_done", False) and self.compact_wanted() != COMPACT:
            QtCore.QTimer.singleShot(0, self.update_compact)

    # ---------- easier-to-grab window edges (the 5 px margin around the content)
    def _edges_at(self, pos):
        e = QtCore.Qt.Edges()
        if pos.x() <= 5:
            e |= QtCore.Qt.LeftEdge
        elif pos.x() >= self.width() - 6:
            e |= QtCore.Qt.RightEdge
        if pos.y() >= self.height() - 6:
            e |= QtCore.Qt.BottomEdge
        return e

    def mousePressEvent(self, ev):
        e = self._edges_at(ev.position().toPoint())
        if ev.button() == QtCore.Qt.LeftButton and e:
            self._edge_drag = (e, ev.globalPosition().toPoint(), self.geometry())
            return
        super().mousePressEvent(ev)

    def mouseMoveEvent(self, ev):
        if self._edge_drag:
            e, p0, g = self._edge_drag
            d = ev.globalPosition().toPoint() - p0
            r = QtCore.QRect(g)
            mn = self.minimumSizeHint()
            if e & QtCore.Qt.RightEdge:
                r.setWidth(max(mn.width(), g.width() + d.x()))
            if e & QtCore.Qt.LeftEdge:
                r.setLeft(min(g.left() + d.x(), g.right() - mn.width()))
            if e & QtCore.Qt.BottomEdge:
                r.setHeight(max(mn.height(), g.height() + d.y()))
            self.setGeometry(r)
            return
        e = self._edges_at(ev.position().toPoint())
        if e == (QtCore.Qt.RightEdge | QtCore.Qt.BottomEdge):
            self.setCursor(QtCore.Qt.SizeFDiagCursor)
        elif e == (QtCore.Qt.LeftEdge | QtCore.Qt.BottomEdge):
            self.setCursor(QtCore.Qt.SizeBDiagCursor)
        elif e & (QtCore.Qt.LeftEdge | QtCore.Qt.RightEdge):
            self.setCursor(QtCore.Qt.SizeHorCursor)
        elif e:
            self.setCursor(QtCore.Qt.SizeVerCursor)
        else:
            self.unsetCursor()
        super().mouseMoveEvent(ev)

    def mouseReleaseEvent(self, ev):
        if self._edge_drag:
            self._edge_drag = None
            self.refit_later(0, 150)
            return
        super().mouseReleaseEvent(ev)

    def leaveEvent(self, ev):
        if not self._edge_drag:
            self.unsetCursor()
        super().leaveEvent(ev)

    def refit_later(self, *delays):
        """Re-wrap the toolbars once the window has really settled. On macOS a resize from code (¼ screen, Fit)
        lands in steps, and the toolbars could keep the old layout until the next manual resize."""
        for ms in (delays or (0,)):
            QtCore.QTimer.singleShot(ms, self.refit)

    def _fill_ham_menu(self):
        self.ham_menu.clear()
        for a in self.menuBar().actions():
            if a.menu() is not None:
                self.ham_menu.addMenu(a.menu())

    def _adopt_shortcuts(self):
        """Keep every menu shortcut working while the menu bar is hidden (compact mode)."""
        def walk(menu):
            for a in menu.actions():
                if a.menu() is not None:
                    walk(a.menu())
                elif not a.shortcut().isEmpty() and a not in self.actions():
                    self.addAction(a)
        for a in self.menuBar().actions():
            if a.menu() is not None:
                walk(a.menu())

    def compact_wanted(self):
        pref = self.cfg.get("compact", "auto")
        if pref in ("on", "off"):
            return pref == "on"
        return self.width() < 1100 or self.height() < 650

    def set_compact_pref(self, key):
        self.cfg["compact"] = key
        self.save_cfg()
        self.update_compact()

    def update_compact(self):
        global COMPACT
        on = self.compact_wanted()
        if on == COMPACT and getattr(self, "_compact_done", False):
            return
        self._compact_done = True
        COMPACT = on
        self.on_theme_change()
        mac = sys.platform == "darwin"
        self.menuBar().setVisible(mac or not on)
        self.ham_act.setVisible(on and not mac)
        self.refit_later(0, 150)

    def refit(self):
        self._fit_w = None
        self.fit_bars()
        for bar in self.bars:
            bar.updateGeometry()
        for tb in self.findChildren(QtWidgets.QToolBar):
            tb.updateGeometry()
            if tb.layout() is not None:
                tb.layout().invalidate()
        lay = self.layout()
        if lay is not None:
            lay.invalidate()
            lay.activate()

    def showEvent(self, ev):
        self._fit_w = None
        self.fit_bars()
        self.refit_later(0, 250)
        super().showEvent(ev)

    SHORTCUTS = [
        ("Meter", [("Ctrl+R", "Meter ON / OFF"), ("Ctrl+L", "Logging on / off"),
                   ("Ctrl+Shift+R", "Reset Leq / Max / Peak / Ln")]),
        ("Session", [("M", "Drop a marker"), ("Shift+M", "Marker with a note"), ("T", "Next level target"),
                     ("Ctrl+E", "Export session CSV"), ("Ctrl+P", "PDF report")]),
        ("Panels", [("Ctrl+1", "RTA"), ("Ctrl+2", "Spectrogram"), ("Ctrl+3", "Session"),
                    ("Ctrl+4", "Dosimeter pop-up"), ("Ctrl+5", "Planning Center pop-up"),
                    ("Ctrl+Shift+M", "Mini meter")]),
        ("App", [("Ctrl+,", "Settings"), ("Ctrl+/", "This list"), ("Esc", "Close a pop-up box")]),
    ]

    def show_shortcuts(self):
        d = QtWidgets.QDialog(self)
        d.setWindowTitle("Keyboard shortcuts")
        v = QtWidgets.QVBoxLayout(d)
        grid = QtWidgets.QGridLayout(); grid.setHorizontalSpacing(18); grid.setVerticalSpacing(6)
        row = 0
        for section, items in self.SHORTCUTS:
            h = QtWidgets.QLabel(section)
            h.setStyleSheet(f"color:{T['dim']}; font-weight:700; font-size:9pt; padding-top:6px;")
            grid.addWidget(h, row, 0, 1, 2); row += 1
            for keys, what in items:
                k = QtWidgets.QLabel(QtGui.QKeySequence(keys).toString(QtGui.QKeySequence.NativeText) or keys)
                k.setStyleSheet(f"background:{T['btn']}; border:1px solid {T['btn_border']}; border-radius:5px; "
                                f"padding:2px 8px; {MONO} font-weight:600;")
                k.setAlignment(QtCore.Qt.AlignCenter)
                grid.addWidget(k, row, 0)
                grid.addWidget(QtWidgets.QLabel(what), row, 1)
                row += 1
        grid.setColumnStretch(1, 1)
        v.addLayout(grid)
        note = QtWidgets.QLabel("M and Shift+M work anywhere except while you're typing in a text box.")
        note.setWordWrap(True); note.setStyleSheet(f"color:{T['dim']};")
        v.addWidget(note)
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Close)
        bb.rejected.connect(d.reject)
        v.addWidget(bb)
        exec_in_window(d)

    # ---------- easter eggs
    def easter_eggs(self, main, now):
        eg = self.meter.eggs
        # 1. hold exactly 85.0 dBA for 3 seconds: Reference Level Achieved
        on_ref = self.cfg["main_weight"] == "A" and np.isfinite(main) and f"{main:.1f}" == "85.0"
        if on_ref:
            if self._ref_since is None:
                self._ref_since = now
            if now - self._ref_since >= 3.0 and self._ref_armed and eg.kind is None:
                self._ref_armed = False
                eg.play("ref")
        else:
            self._ref_since = None
            if not np.isfinite(main) or abs(main - 85.0) > 1.0:
                self._ref_armed = True            # wander off and come back to earn it again
        # 4. over 110 dB: the meter 'breaks' for a second (at most once a minute; real alarms carry on)
        if np.isfinite(main) and main > 110.0 and now >= self._glitch_next and eg.kind is None:
            self._glitch_next = now + 60.0
            eg.play("glitch")

    def toggle_vu_skin(self):
        on = not self.meter.vu_box.isVisible()
        self.meter.set_vu(on)
        self.cfg["vu_skin"] = on
        self.save_cfg()
        self.status.showMessage("Retro VU skin on. Same keys again to switch back." if on
                                else "Retro VU skin off.", 5000)

    def docked(self):
        return [d for d in self.docks.values() if isinstance(d, QtWidgets.QDockWidget)]

    def restore_layout(self):
        scr = (self.screen() or QtGui.QGuiApplication.primaryScreen()).availableGeometry()
        try:
            if self.cfg.get("win_geom"):
                self.restoreGeometry(QtCore.QByteArray(base64.b64decode(self.cfg["win_geom"])))
            else:
                self.resize(int(scr.width() * 0.85), int(scr.height() * 0.85))
                self.move(scr.center() - self.rect().center())
            if self.cfg.get("dock_state") and not LAST_LAUNCH_CRASHED:
                self.restoreState(QtCore.QByteArray(base64.b64decode(self.cfg["dock_state"])))
        except Exception:
            self.resize(int(scr.width() * 0.85), int(scr.height() * 0.85))
        if LAST_LAUNCH_CRASHED:      # the saved layout may be what crashed it: start from the default layout
            self.cfg["dock_state"] = None
            QtCore.QTimer.singleShot(0, self.default_dock_sizes)
            QtCore.QTimer.singleShot(1500, lambda: self.status.showMessage(
                "ServiceSPL didn't open cleanly last time, so the panel layout was reset to the default.", 15000))
        # 2.2.5: RTA and Spectrogram sit side by side (left / right). Older saved layouts stacked them: re-split once.
        if self.cfg.get("dock_layout_v", 1) < 2:
            self.cfg["dock_layout_v"] = 2
            if not self.docks["rta"].isFloating() and not self.docks["spectro"].isFloating():
                self.splitDockWidget(self.docks["rta"], self.docks["spectro"], QtCore.Qt.Horizontal)
                QtCore.QTimer.singleShot(0, self.default_dock_sizes)
        # toolbars always on their own rows, whatever an older saved layout says
        # Only move a bar that is actually somewhere else: removing and re-adding a toolbar right after
        # restoreState() left a dangling toolbar entry in Qt 6.12 on macOS (crash on launch in 2.3.1).
        main_tb = self.findChild(QtWidgets.QToolBar, "toolbar")
        for tb, area in ((main_tb, QtCore.Qt.TopToolBarArea), (self.tools_bar, QtCore.Qt.TopToolBarArea),
                         (self.outputs_bar, QtCore.Qt.BottomToolBarArea)):
            if self.toolBarArea(tb) != area:
                self.addToolBar(area, tb)
        self.tools_bar.hide()
        for d in self.docks.values():          # panels that were floating in 2.0 come back inside the window
            if d.isFloating():
                d.setFloating(False)
        pops = self.cfg.get("popups") or {}
        for key in ("dose", "pco", "room"):      # pop-up cards come back the way you left them
            if (pops.get(key) or {}).get("visible"):
                QtCore.QTimer.singleShot(0, self.docks[key].show)
        self.fit_to_screen()

    def default_dock_sizes(self):
        w, h = self.width(), self.height()
        self.resizeDocks([self.docks["rta"], self.docks["spectro"]], [int(w * 0.24), int(w * 0.24)],
                         QtCore.Qt.Horizontal)
        self.resizeDocks([self.docks["session"]], [int(h * 0.28)], QtCore.Qt.Vertical)

    def quarter_size(self):
        """Half the screen's width and height (1/4 of its area), resized where it is (its top-left corner stays
        put, nudged only if that would push it off the screen)."""
        scr = (self.screen() or QtGui.QGuiApplication.primaryScreen()).availableGeometry()
        self.showNormal()
        g0 = self.frameGeometry()
        self.resize(scr.width() // 2, scr.height() // 2)
        g = self.frameGeometry()
        x = min(max(g0.left(), scr.left()), scr.right() - g.width() + 1)
        y = min(max(g0.top(), scr.top()), scr.bottom() - g.height() + 1)
        self.move(x, y)
        self.refit_later(0, 150, 400)

    def fit_to_screen(self):
        """Never open taller or wider than the screen (e.g. after moving from a bigger display)."""
        scr = (self.screen() or QtGui.QGuiApplication.primaryScreen()).availableGeometry()
        g = self.frameGeometry()
        w, h = min(g.width(), scr.width()), min(g.height(), scr.height())
        if (w, h) != (g.width(), g.height()):
            self.resize(w - (g.width() - self.width()), h - (g.height() - self.height()))
        g = self.frameGeometry()
        x = min(max(g.left(), scr.left()), scr.right() - g.width() + 1)
        y = min(max(g.top(), scr.top()), scr.bottom() - g.height() + 1)
        self.move(x, y)
        self.refit_later(0, 150, 400)

    def refresh_profiles(self):
        self.prof_cb.blockSignals(True)
        self.prof_cb.clear()
        self.prof_cb.addItems(list(self.cfg["profiles"]))
        self.prof_cb.setCurrentText(self.cfg["profile"])
        self.prof_cb.blockSignals(False)

    def set_profile(self, name):
        if name not in self.cfg["profiles"]:
            return
        self.cfg["profile"] = name
        self.refresh_profiles()
        prof = self.active_profile()
        if self.engine is not None:
            self.engine.offset = prof["offset"]
            pts = prof.get("cal_points") if prof.get("use_curve") else None
            self.engine.calfilt = CalFilter(pts, self.engine.fs) if pts else None
        self.session.cal_info = prof.get("cal_info", "")
        self.apply_cfg_to_ui()
        self.save_cfg()

    def auto_profile(self):
        dev = self.dev.currentText()
        for name, p in self.cfg["profiles"].items():
            if p.get("auto_select") and p.get("device_hint") and p["device_hint"] == dev:
                if name != self.cfg["profile"]:
                    self.set_profile(name)
                    self.status.showMessage(f"Mic profile '{name}' selected for this input")
                return

    def apply_cfg_to_ui(self):
        c = self.cfg
        m = self.meter
        m.main_tile.set(None, title=f"L{c['main_weight']}{c['main_time']}   "
                                    f"{c['main_weight']}-weighted · {'Fast' if c['main_time'] == 'F' else 'Slow'}")
        m.t_long.set(None, title=f"LAeq {c['long_leq_min']} min")
        m.t_clong.set(None, title=f"LCeq {c['long_leq_min']} min")
        m.bar.warn, m.bar.alarm = c["alarm"] - c["warn_gap"], c["alarm"]
        m.history.warn, m.history.alarm = c["alarm"] - c["warn_gap"], c["alarm"]
        m.history.secs = c["history_secs"]
        m.apply_style()
        self.red_lbl.setStyleSheet(f"color:{T['red']}; font-weight:600;")
        self.red_at.blockSignals(True); self.red_at.setValue(c["alarm"]); self.red_at.blockSignals(False)
        prof = self.active_profile()
        if prof["calibrated"]:
            age = ""
            try:
                days = (datetime.datetime.now() - datetime.datetime.fromisoformat(prof["date"])).days
                age = f" · {days} days old" if days >= 30 else ""
            except Exception:
                pass
            curve = " · freq-corrected" if prof.get("use_curve") and prof.get("cal_points") else ""
            self.cal_lbl.setText(f"  CAL ✓ {self.cfg['profile']}: {prof['cal_info']}{curve}{age}  ")
            self.cal_lbl.setStyleSheet(f"color:{T['yellow'] if age else T['green']};")
        else:
            self.cal_lbl.setText(f"  {self.cfg['profile']}: NOT CALIBRATED  ")
            self.cal_lbl.setStyleSheet(f"color:{T['yellow']}; font-weight:600;")

    def fill_channels(self):
        """Channel list follows the selected device (2 for a Scarlett, up to 128+ for SoundGrid)."""
        dev = self.dev.currentData()
        n = 1
        if dev is not None and sd is not None:
            try:
                n = sd.query_devices(dev)["max_input_channels"]
            except Exception:
                pass
        want = self.ch.currentIndex() + 1 if self.ch.count() else self.cfg["channel"]
        self.ch.blockSignals(True)
        self.ch.clear()
        self.ch.addItems([f"Ch {i}" for i in range(1, n + 1)])
        self.ch.setCurrentIndex(min(max(want, 1), n) - 1)
        self.ch.blockSignals(False)

    def populate_devices(self):
        """List inputs; auto-pick a USB measurement mic, then the Scarlett, if nothing was saved."""
        self.dev.blockSignals(True)
        self.dev.clear()
        best, best_rank = -1, 99
        if sd is not None:
            try:
                apis = sd.query_hostapis()
                for i, d in enumerate(sd.query_devices()):
                    if d["max_input_channels"] < 1:
                        continue
                    api = apis[d["hostapi"]]["name"]
                    self.dev.addItem(f"{d['name']}  [{api}]", i)
                    nm = d["name"].lower()
                    if any(k in nm for k in ("umik", "umm-6", "umm6", "dayton", "emm-6", "xref", "measurement")):
                        rank = 0                     # USB measurement mic
                    elif any(k in nm for k in ("scarlett", "focusrite")):
                        rank = 1 if "WASAPI" in api else 2 if ("MME" in api or "Core Audio" in api) else 3
                    else:
                        rank = 99
                    if rank < best_rank and rank < 99:
                        best, best_rank = self.dev.count() - 1, rank
            except Exception as e:
                self.status.showMessage(f"Audio device scan failed: {e}")
        self.dev.addItem(SIM_NAME, "sim")
        self.dev.addItem(SIM_CAL_NAME, "simcal")
        saved = self.dev.findText(self.cfg["device"]) if self.cfg["device"] else -1
        self.dev.setCurrentIndex(saved if saved >= 0 else max(best, 0))
        self.dev.blockSignals(False)
        self.fill_channels()
        self.auto_profile()

    # ---------- run / stop
    def running(self):
        return self.engine is not None and (self.stream is not None or self.sim is not None)

    def toggle_run(self, on):
        if on:
            try:
                self.start()
                self.run_btn.setText("ON")
                self.run_btn.setToolTip("The meter is ON: click to turn it OFF")
            except Exception as e:
                self.run_btn.setChecked(False)
                message(self, "error", APP_NAME, f"Could not open input:\n{e}")
        else:
            self.stop()
            self.run_btn.setText("OFF")
            self.run_btn.setToolTip("The meter is OFF: click to turn it ON")
            self.thumb.setState("off")
            if self.mini:
                self.mini.update_view(None, T["fg"], "off", "stopped")
            if self.web:
                self.web.state = {"value": None, "color": T["fg"], "state": "off", "sub": "stopped"}
                self.web.rta = {}
            if self.menubar_meter:
                self.menubar_meter.set(None, None)
            self.status.showMessage("Stopped")

    def start(self):
        self.stop()
        dev = self.dev.currentData()
        ch = self.ch.currentIndex() + 1
        self.cfg.update(device=self.dev.currentText(), channel=ch)
        self.save_cfg()
        if dev in ("sim", "simcal"):
            fs = 48000
            self.sim = SimSource(fs, "cal" if dev == "simcal" else "pink")
            if self.noise_player.playing and getattr(self.noise_player, "owner", None) is not None \
                    and self.noise_player.owner.out.currentData() is None:
                self.sim.inject = self.noise_player
        else:
            info = sd.query_devices(dev)
            if ch > info["max_input_channels"]:
                raise RuntimeError(f"That device only has {info['max_input_channels']} input channel(s).")
            fs = int(info["default_samplerate"])
            idx = ch - 1
            self.q = queue.Queue()

            def cb(indata, frames, t, status):
                if status:
                    self.xruns += 1
                self.q.put(indata[:, idx].copy())

            api = sd.query_hostapis(info["hostapi"])["name"]
            if "ASIO" in api:
                # open just the one channel we need from a big ASIO device (e.g. SoundGrid 64 ch)
                idx = 0
                self.stream = sd.InputStream(device=dev, channels=1, samplerate=fs, blocksize=1024,
                                             dtype="float32", callback=cb,
                                             extra_settings=sd.AsioSettings(channel_selectors=[ch - 1]))
            else:
                self.stream = sd.InputStream(device=dev, channels=ch, samplerate=fs, blocksize=1024,
                                             dtype="float32", callback=cb)
            self.stream.start()
        prof = self.active_profile()
        pts = prof.get("cal_points") if prof.get("use_curve") else None
        old = self.engine
        self.engine = Engine(fs, prof["offset"], self.cfg["long_leq_min"], pts)
        if old is not None and old.fs == fs:      # keep the exposure going across stop / start
            self.engine.dose = old.dose
        self.session.cal_info = prof.get("cal_info", "")
        self.pending = []
        self.status.showMessage(f"Running @ {fs} Hz · {self.dev.currentText()} · {self.ch.currentText()}")

    def stop(self):
        if self.stream is not None:
            try:
                self.stream.stop(); self.stream.close()
            except Exception:
                pass
        self.stream = self.sim = None

    # ---------- actions
    def reset_stats(self):
        if self.engine:
            self.engine.reset_stats()
        self.meter.history.clear()
        self.add_event("Meter stats reset")

    def calibrate(self):
        exec_in_window(CalWizard(self))

    def show_room(self, tab=None):
        d = self.docks["room"]
        d.show(); d.raise_()
        if tab is not None:
            self.room_panel.tabs.setCurrentIndex(tab)

    def calibrate_pink(self):
        w = CalWizard(self)
        w.m_ref.setChecked(True)
        exec_in_window(w)

    # ---------- reorderable toolbar buttons
    def set_bars_locked(self, locked):
        for bar in self.bars:
            bar.set_locked(locked)
        self.lock_btn.blockSignals(True); self.lock_btn.setChecked(not locked); self.lock_btn.blockSignals(False)
        self.lock_btn.setText("🔒" if locked else "🔓")
        self.lock_btn.setToolTip("Buttons are locked. Click to unlock, then drag buttons into a new order."
                                 if locked else "Unlocked: drag any button (or divider) to move it. Click to lock again.")
        if not locked:
            self.status.showMessage("Toolbar unlocked: drag buttons and dividers into a new order. Right-click to add "
                                    "or remove a divider (or drag one off the bar). Click 🔓 to lock.", 9000)
        if hasattr(self, "lock_act"):
            self.lock_act.setChecked(locked)
        if hasattr(self, "out_lbl"):          # the lock button changed width: re-wrap the toolbars
            self._fit_w = None
            self.fit_bars()
        if locked:
            self.status.showMessage("Toolbar buttons locked", 2500)
        else:
            self.status.showMessage("Unlocked: drag buttons to reorder them, then click 🔓 to lock", 6000)

    def save_bar_order(self, bar, keys):
        self.cfg.setdefault("bar_order", {})[bar.name] = keys
        self.save_cfg()

    def reset_bar_order(self):
        self.cfg["bar_order"] = {}
        for bar in self.bars:
            bar.apply_order(bar.defaults)
        self.save_cfg()

    def settings(self):
        d = SettingsDialog(self.cfg, self)
        old_tg = self.active_target()
        if exec_in_window(d):
            d.apply(self.cfg)
            names = [tg["name"] for tg in self.cfg["targets"]]
            if self.cfg.get("target") and self.cfg["target"] not in names:
                self.cfg["target"] = names[0] if names else ""
            strip = lambda t: t and {k: t[k] for k in ("name", "lo", "hi")}
            if strip(self.active_target()) != strip(old_tg):   # edited / removed: log it and redraw from now on
                self.set_target(self.cfg["target"], quiet=True)
            else:
                self.refresh_targets()
            self.apply_input(d)
            if self.engine:
                self.engine.long_min = self.cfg["long_leq_min"]
            self.apply_theme()
            self.on_theme_change()
            self.update_menubar_meter()
            self.save_cfg()

    def apply_input(self, d):
        """Settings → Input: switch device / channel / mic profile (restarting the meter if it was running)."""
        if d.in_dev is None:
            return
        changed = (d.in_dev.currentIndex() != self.dev.currentIndex()
                   or d.in_ch.currentIndex() != self.ch.currentIndex())
        was = self.running()
        if changed and was:
            self.run_btn.click()
        if d.in_dev.currentIndex() != self.dev.currentIndex():
            self.dev.setCurrentIndex(d.in_dev.currentIndex())     # fills channels, may auto-pick a profile
        if d.in_ch.currentIndex() < self.ch.count():
            self.ch.setCurrentIndex(d.in_ch.currentIndex())
        self.cfg.update(device=self.dev.currentText(), channel=self.ch.currentIndex() + 1)
        if d.in_prof.currentText() and d.in_prof.currentText() != self.cfg["profile"]:
            self.set_profile(d.in_prof.currentText())
        if changed and was:
            self.run_btn.click()

    def update_menubar_meter(self):
        if self.cfg["menubar"] and self.menubar_meter is None:
            self.menubar_meter = MenuBarMeter(self)
        elif not self.cfg["menubar"] and self.menubar_meter is not None:
            self.menubar_meter.remove()
            self.menubar_meter = None

    def add_event(self, text, kind="event"):
        t = time.time()
        if kind == "marker":
            self.session.markers.append((t, text))
        else:
            self.session.events.append((t, text))
            self.session.event_kinds.append(kind)
        self.pending_notes.append(("◆ " if kind == "marker" else "⚠ " if kind == "alarm" else "") + text)
        self.session_panel.add_event_row(t, text, kind)

    def add_marker(self, note=None):
        n = len(self.session.markers) + 1
        self.add_event(note or f"Marker {n}", "marker")
        self.status.showMessage(f"Marker {n} dropped", 3000)

    def add_marker_note(self):
        txt, ok = get_text(self, "Marker", "Note for this marker:")
        if ok:
            self.add_marker(txt.strip() or None)

    def new_session(self, confirm=True):
        if confirm and len(self.session) > 60:
            r = ask_box(self, APP_NAME, "Start a new session? The current history is cleared "
                                               "(export it first if you need it).")
            if r != QtWidgets.QMessageBox.Yes:
                return
        self.session = Session()
        self.session_dir = None
        self.session.targets.append((time.time(), self.active_target()))
        self.session.cal_info = self.active_profile().get("cal_info", "")
        self.session_panel.events.clear()
        self.session_panel.graph.span = self.session_panel.graph.end = None
        self.alarm_armed = {}
        self.pco_panel.flagged = set()
        self.pco_panel.table.setRowCount(0)
        if self.current_item:
            self.session.items.append((time.time(), self.current_item))
        self.session_panel.graph.update()

    def about(self):
        box = QtWidgets.QMessageBox(self)
        box.setWindowTitle(f"About {APP_NAME}")
        box.setIconPixmap(app_icon().pixmap(96, 96))
        box.setText(
            f"<h2>{APP_NAME} {APP_VERSION}</h2>"
            "<p>Sound level meter for services, shows and theaters: Leq, RTA, dosimetry, pink-noise calibration, "
            "logging and reports, Planning Center, Companion and NDI.</p>"
            "<p>A/C weighting and Fast/Slow per IEC 61672-1 · 1/3 octaves per IEC 61260.</p>"
            "<p>Built with Python, Qt (PySide6), NumPy, SciPy and PortAudio. NDI® is a registered trademark of Vizrt NDI AB.</p>")
        exec_in_window(box)

    def guide(self, page="Welcome"):
        exec_in_window(GuideWizard(self, page))

    def edit_schedule(self):
        if self.pco_panel.client is None and self.cfg.get("pco_app_id"):
            self.pco_panel.connect_pco(quiet=True)     # so the schedule can list your Planning Center folders
        d = ScheduleDialog(self.cfg, self)
        if exec_in_window(d):
            d.apply()
            self.save_cfg()

    def set_item(self, title):
        """Start a new service item (from Planning Center Live or by hand)."""
        self.current_item = title
        self.session.items.append((time.time(), title))
        self.add_event(f"Item: {title}")

    def out_dir(self):
        """Where logs and reports go: the dated auto-save (OneDrive) folder, or the plain log folder."""
        if getattr(self, "session_dir", None):        # once a log has started, everything for the session goes
            return self.session_dir                   # in that same folder (even if a plan is picked later)
        base = self.cfg["autosave_dir"]
        if not base:
            return self.cfg["log_dir"]
        day = datetime.datetime.fromtimestamp(self.session.start)
        name = day.strftime("%Y-%m-%d")
        if self.pco_plan_label:
            name += " - " + re.sub(r'[\\/:*?"<>|]+', "-", self.pco_plan_label)[:60].strip()
        return os.path.join(base, "ServiceSPL", day.strftime("%Y"), name)

    def name_tag(self):
        """' - Classic Service' from the Date / Service box (safe for file names), or '' when it's empty."""
        n = re.sub(r'[\\/:*?"<>|]+', "-", (self.cfg.get("venue") or "").strip())[:60].strip(" .-")
        return f" - {n}" if n else ""

    def export_csv(self, path=None):
        if not len(self.session):
            if path is None:
                message(self, "info", APP_NAME, "Nothing recorded yet: press Start first.")
            return
        os.makedirs(self.out_dir(), exist_ok=True)
        if path is None:
            default = os.path.join(self.out_dir(), datetime.datetime.fromtimestamp(self.session.start)
                                   .strftime("Session_%Y-%m-%d_%H%M") + self.name_tag() + ".csv")
            path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Export session CSV", default, "CSV (*.csv)")
            if not path:
                return
        s = self.session
        notes = collections.defaultdict(list)
        for t, txt in s.markers:
            notes[int(t)].append("◆ " + txt)
        kinds = s.event_kinds + ["event"] * (len(s.events) - len(s.event_kinds))
        for (t, txt), k in zip(s.events, kinds):
            notes[int(t)].append(("⚠ " if k == "alarm" else "") + txt)
        keys = sorted(notes)
        it_t = [t for t, _ in s.items]
        with open(path, "w", newline="", encoding="utf-8-sig") as f:
            w = csv.writer(f)
            w.writerow(["Timestamp", "LAeq 1s", "LCeq 1s", "LZeq 1s", "LAFmax", "LCpeak", "LAS", "LAeq 1 min",
                        f"LAeq {self.cfg['long_leq_min']} min", f"LCeq {self.cfg['long_leq_min']} min",
                        "LA10 1s", "LA90 1s", "Dose OSHA HC %", "Dose NIOSH %", "Item", "Markers / events",
                        "Calibration"])
            cal = s.cal_info or "UNCALIBRATED"
            laf = np.frombuffer(s.laf, dtype=np.float32)
            pos, ki = 0, 0
            for i in range(len(s)):
                row = {k: s.cols[k][i] for k in s.COLS}
                seg = laf[pos:pos + 10]; pos += 10
                tt = int(row["time"])
                txt = []
                while ki < len(keys) and keys[ki] <= tt:
                    txt += notes[keys[ki]]
                    ki += 1
                j = int(np.searchsorted(it_t, row["time"], side="right")) - 1
                item = s.items[j][1] if j >= 0 else ""
                w.writerow([datetime.datetime.fromtimestamp(row["time"]).isoformat(sep=" ", timespec="seconds")]
                           + [f"{row[k]:.1f}" for k in ("LAeq1s", "LCeq1s", "LZeq1s", "LAFmax1s", "LCpeak1s",
                                                        "LAS", "LAeq1m", "LAeqLong", "LCeqLong")]
                           + [f"{ln_of(seg, 10):.1f}", f"{ln_of(seg, 90):.1f}",
                              f"{row['doseOSHA']:.2f}", f"{row['doseNIOSH']:.2f}", item, " | ".join(txt), cal])
        self.status.showMessage(f"Exported {len(s)} rows to {path}")
        return path

    def export_pdf(self, path=None):
        if not len(self.session):
            if path is None:
                message(self, "info", APP_NAME, "Nothing recorded yet: press Start first.")
            return
        os.makedirs(self.out_dir(), exist_ok=True)
        interactive = path is None
        if interactive:
            default = os.path.join(self.out_dir(), datetime.datetime.fromtimestamp(self.session.start)
                                   .strftime("SPL_Report_%Y-%m-%d_%H%M") + self.name_tag() + ".pdf")
            path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Export PDF report", default, "PDF (*.pdf)")
            if not path:
                return
        try:
            write_pdf_report(path, self.session, self.cfg, self.cfg["profile"], self.active_profile(),
                             self.pco_plan_label)
            self.status.showMessage(f"Report saved to {path}")
            if interactive:
                QtGui.QDesktopServices.openUrl(QtCore.QUrl.fromLocalFile(path))
        except Exception as e:
            if interactive:
                message(self, "error", APP_NAME, f"Could not write the report:\n{e}")
            else:
                self.add_event(f"Auto-save of the report failed: {e}")
        return path

    def autosave(self):
        """Report + session CSV into the auto-save (OneDrive) folder."""
        stamp = datetime.datetime.now().strftime("%H%M")
        d = self.out_dir()
        try:
            os.makedirs(d, exist_ok=True)
            tag = self.name_tag()
            self.export_pdf(os.path.join(d, f"SPL_Report_{stamp}{tag}.pdf"))
            self.export_csv(os.path.join(d, f"Session_{stamp}{tag}.csv"))
            self.status.showMessage(f"Report and session CSV saved to {d}")
        except Exception as e:
            self.add_event(f"Auto-save failed: {e}")

    def toggle_log(self, on):
        if on:
            try:
                d = self.out_dir()
                os.makedirs(d, exist_ok=True)
                self.session_dir = d
                path = os.path.join(d, datetime.datetime.now().strftime("SPL_%Y-%m-%d_%H%M%S") + self.name_tag() + ".csv")
                self.log_file = open(path, "w", newline="", encoding="utf-8-sig")
                self.log_writer = csv.writer(self.log_file)
                self.log_writer.writerow(["Timestamp", "LAeq", "LCeq", "LAFmax", "LCpeak", "LAS",
                                          f"LAeq {self.cfg['long_leq_min']} min", "LA10", "LA90",
                                          "Dose OSHA HC %", "Dose NIOSH %", "Item", "Markers / events",
                                          "Calibration"])
                self.log_rows = 0
                self.pending = []
                self.pending_notes = []
                self.log_path = path
                self.log_started = time.time()
                self.log_btn.setText(" Logging"); self.log_btn.setIcon(rec_icon(True))
            except Exception as e:
                self.log_btn.setChecked(False)
                message(self, "error", APP_NAME, f"Could not start log:\n{e}")
        else:
            if self.log_file:
                self.log_file.close()
                self.status.showMessage(f"Saved {self.log_rows} rows to {self.log_path}")
            was = self.log_writer is not None
            self.log_file = self.log_writer = None
            self.log_btn.setText(" Log"); self.log_btn.setIcon(rec_icon(False))
            if self.sched_key and not self._sched_stopping:      # stopped by hand inside a schedule window
                self.sched_skip.add(self.sched_key)
                self.sched_key = None
            if was and self.cfg["autosave_dir"] and self.cfg["autosave_reports"]:
                self.autosave()
            if was and self.cfg.get("pco_note"):
                self.pco_panel.post_summary(auto=True)

    def check_schedule(self):
        now = datetime.datetime.now()
        active, entry = None, None
        for i, e in enumerate(self.cfg["schedule"]):
            if schedule_window(e, now):
                active, entry = (i, now.strftime("%Y-%m-%d")), e
                break
        if active and active != self.sched_key and active not in self.sched_skip and not self.log_writer:
            if not self.running():
                self.run_btn.click()
                if not self.running():
                    return
            if entry.get("report", True):
                self.new_session(confirm=False)
            self.sched_key = active
            if entry.get("pco_st"):         # Planning Center: the chosen plan (or today's / the next), followed Live
                try:
                    label = self.pco_panel.use_plan(entry["pco_st"], entry.get("pco_plan"),
                                                    entry.get("pco_plan_label", ""))
                    self.add_event(f"Planning Center plan: {label}")
                except Exception as ex:
                    self.add_event(f"Planning Center plan not picked: {pco_error_text(ex)}", "alarm")
            if entry.get("name"):          # name the session: "11.29.2026 Classic Service"
                self.session_panel.venue.setText(f"{now:%m.%d.%Y} {entry['name']}")
            self.add_event(f"Scheduled logging started ({ampm(entry['start'])} – {ampm(entry['stop'])})")
            self.log_btn.click()
        elif self.sched_key and active != self.sched_key:
            self.add_event("Scheduled logging stopped")
            self._sched_stopping = True
            had_log = self.log_writer is not None
            rows, path = self.log_rows, getattr(self, "log_path", "")
            started = getattr(self, "log_started", None)
            if self.log_writer:
                self.log_btn.click()
            self._sched_stopping = False
            self.sched_key = None
            if had_log:
                self.show_logging_complete(rows, path, started)

    def show_logging_complete(self, rows=0, path="", started=None):
        """The 'Logging Complete' animation (end of a scheduled logging window)."""
        lines = []
        if started:
            lines.append(f"Logged {hms(time.time() - started)}  ·  {rows} rows")
            e = self.engine
            if e is not None:
                lv = e.leq_total("A")
                if np.isfinite(lv):
                    lines.append(f"LAeq since reset {lv:.1f} dB")
        if path:
            lines.append(f"Saved to {os.path.basename(path)}")
        if self.cfg["autosave_dir"] and self.cfg["autosave_reports"]:
            lines.append("Report auto-saved")
        night = datetime.datetime.now().hour < 4      # wrapped between midnight and 4 AM
        if night:
            lines.insert(0, "Logging complete. Go home, the room will still be here tomorrow.")
        self._done_anim = LoggingComplete(self, lines, night=night)

    def write_log(self):
        """Every N seconds write one row: Leq / max / peak / Ln over that interval, plus markers."""
        n = self.cfg["log_interval"]
        while len(self.pending) >= n:
            chunk, self.pending = self.pending[:n], self.pending[n:]
            en = lambda key: 10 * math.log10(sum(10 ** (r[key] / 10) for r in chunk) / n)
            last = chunk[-1]
            laf = np.concatenate([r["LAF10"] for r in chunk])
            ts = datetime.datetime.fromtimestamp(last["time"]).isoformat(sep=" ", timespec="seconds")
            prof = self.active_profile()
            cal = f"{self.cfg['profile']}: {prof['cal_info']}" if prof["calibrated"] else "UNCALIBRATED"
            notes, self.pending_notes = " | ".join(self.pending_notes), []
            self.log_writer.writerow([ts, f"{en('LAeq1s'):.1f}", f"{en('LCeq1s'):.1f}",
                                      f"{max(r['LAFmax1s'] for r in chunk):.1f}",
                                      f"{max(r['LCpeak1s'] for r in chunk):.1f}",
                                      f"{last['LAS']:.1f}", f"{last['LAeqLong']:.1f}",
                                      f"{ln_of(laf, 10):.1f}", f"{ln_of(laf, 90):.1f}",
                                      f"{last['doseOSHA']:.2f}", f"{last['doseNIOSH']:.2f}",
                                      self.current_item, notes, cal])
            self.log_file.flush()
            self.log_rows += 1

    # ---------- NDI
    def toggle_ndi(self, on):
        if on:
            try:
                self.ndi = NdiSender(self.cfg["ndi_name"], self.cfg["ndi_lib"])
            except Exception as e:
                self.ndi = None
                self.ndi_btn.setChecked(False)
                message(self, "warn", APP_NAME, str(e))
                return
            self.ndi_btn.setText("NDI ✓")
            self.ndi_timer.start(33)
            self.status.showMessage(f"NDI source '{self.cfg['ndi_name']}' is live")
        else:
            self.ndi_timer.stop()
            if self.ndi:
                self.ndi.close()
            self.ndi = None
            self.ndi_btn.setText("NDI")

    def render_card(self):
        w, h = (int(x) for x in self.cfg["ndi_size"].split("x"))
        img = QtGui.QImage(w, h, QtGui.QImage.Format_ARGB32)
        img.fill(QtCore.Qt.transparent)
        p = QtGui.QPainter(img)
        paint_meter_card(p, QtCore.QRectF(0, 0, w, h), self.card, self.cfg["ndi_transparent"])
        p.end()
        return img

    def send_ndi(self):
        if self.ndi is None:
            return
        try:
            self.ndi.send(self.render_card(), 30)
        except Exception as e:
            self.ndi_btn.setChecked(False)
            self.toggle_ndi(False)
            self.status.showMessage(f"NDI stopped: {e}")

    # ---------- alarms
    def check_alarms(self, rec):
        e = self.engine
        vals = {"LAS (live)": rec["LAS"], "LAeq 1 min": rec["LAeq1m"], "LAeq long": rec["LAeqLong"],
                "LCeq long": rec["LCeqLong"], "LCpeak": rec["LCpeak1s"], "LAFmax": rec["LAFmax1s"],
                "OSHA HC dose %": rec["doseOSHA"], "NIOSH dose %": rec["doseNIOSH"]}
        for i, r in enumerate(self.cfg["alarm_rules"]):
            if not r["on"]:
                continue
            v = vals.get(r["metric"], float("nan"))
            armed = self.alarm_armed.get(i, True)
            if armed and np.isfinite(v) and v >= r["thr"]:
                self.alarm_armed[i] = False
                name = r["metric"].replace("long", f"{self.cfg['long_leq_min']} min")
                self.raise_alarm(f"{name} {v:.1f} ≥ {r['thr']:.1f}")
            elif not armed and np.isfinite(v) and v < r["thr"] - 1.0:
                self.alarm_armed[i] = True
        for d in e.dose[1:]:
            for lim in (50, 100):
                key = (d.name, lim)
                if d.dose * 100 >= lim and key not in self.dose_flags:
                    self.dose_flags.add(key)
                    self.raise_alarm(f"{d.name} noise dose reached {lim} %"
                                     + (" (action level)" if lim == 50 else " (limit)"))
            proj = d.projected()
            key = (d.name, "proj")
            if np.isfinite(proj) and proj >= 100 and d.elapsed > 600 and key not in self.dose_flags:
                self.dose_flags.add(key)
                self.add_event(f"{d.name}: on pace for {proj:.0f} % over 8 h")

    def raise_alarm(self, text):
        self.add_event(text, "alarm")
        self.meter.flash(text)
        if self.cfg["alarm_beep"]:
            QtWidgets.QApplication.beep()

    # ---------- web / mini
    def toggle_web(self, on):
        if on:
            try:
                self.web = WebView(self.cfg["web_port"])
            except OSError as e:
                self.web_btn.setChecked(False)
                message(self, "error", APP_NAME,
                    f"Could not start web view on port {self.cfg['web_port']}:\n{e}\n\nTry another port in Settings.")
                return
            urls = self.web.urls()
            self.web_btn.setText("Web view ✓")
            self.web_btn.setToolTip("Open in a browser: " + "  or  ".join(urls))
            box = QtWidgets.QMessageBox(self)
            box.setWindowTitle("Web view is on")
            box.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse)
            box.setText("On the other computer (e.g. the Proton), open a browser to:\n\n" + "\n".join(urls) +
                        "\n\nIf there's more than one address, use the one on the same network as that computer.")
            exec_in_window(box)
        else:
            if self.web:
                self.web.stop()
            self.web = None
            self.web_btn.setText("Web view")

    def enter_mini(self):
        if self.mini is None:
            self.mini = MiniMeter(self)
        pos = self.cfg.get("mini_pos")
        if pos:
            self.mini.move(*pos)
        else:
            g = self.geometry()
            self.mini.move(g.right() - 300, g.top() + 10)
        self.mini.thumb.setState(self.thumb.state)
        self.update_target_note(force=True)
        self.mini.show()
        self.hide()

    def exit_mini(self):
        if self.mini:
            self.mini.hide()
        self.show(); self.raise_(); self.activateWindow()

    def set_red_at(self, v):
        self.cfg["alarm"] = v
        self.apply_cfg_to_ui()
        self.meter.bar.update(); self.meter.history.update()
        self.save_cfg()

    # ---------- level targets (Worship 80–90, Speaking 65–70...)
    def active_target(self):
        name = self.cfg.get("target") or ""
        return next((dict(tg) for tg in self.cfg.get("targets", []) if tg["name"] == name), None)

    def set_target(self, name, quiet=False):
        """Switch the level target (None / "" = off). Logged as an event and drawn on the session graph."""
        name = name or ""
        if name == (self.cfg.get("target") or "") and not quiet:
            self.refresh_targets()
            return
        self.cfg["target"] = name
        tg = self.active_target()
        self.session.targets.append((time.time(), tg))
        if not quiet:
            self.add_event(f"Target: {target_label(tg)}" if tg else "Target off")
            self.status.showMessage(f"Target: {target_label(tg)}" if tg else "Target off", 3000)
        self.refresh_targets()
        self.save_cfg()

    def cycle_target(self):
        names = [tg["name"] for tg in self.cfg.get("targets", [])] + [""]
        cur = self.cfg.get("target") or ""
        self.set_target(names[(names.index(cur) + 1) % len(names)] if cur in names else names[0])

    def refresh_targets(self):
        """Fill the toolbar picker and hand the band to the history strip / bar."""
        cb = self.target_cb
        cb.blockSignals(True)
        cb.clear()
        for tg in self.cfg.get("targets", []):
            cb.addItem(target_label(tg), tg["name"])
        cb.addItem("No target", "")
        cb.setCurrentIndex(max(0, cb.findData(self.cfg.get("target") or "")))
        cb.blockSignals(False)
        tg = self.active_target()
        self.meter.history.target = tg
        self.meter.bar.target = tg
        shown = [t for t in self.cfg.get("targets", []) if t.get("show") and (tg is None or t["name"] != tg["name"])]
        extra = [(t, TARGET_EXTRA_COLORS[i % len(TARGET_EXTRA_COLORS)]) for i, t in enumerate(shown)]
        self.meter.history.extra = extra
        self.meter.bar.extra = extra
        self.meter.history.update(); self.meter.bar.update()
        self.update_target_note(force=True)

    def web_history(self):
        """The main meter's history strip as plain numbers for the web view's graph (≤ 600 points)."""
        hs = self.meter.history
        pts = list(hs.pts)
        step = max(1, len(pts) // 600)
        t_now = time.time()
        out = [[round(t - t_now, 1), round(v, 1) if np.isfinite(v) else None] for t, v in pts[::step]]
        bands = [dict(name=tg["name"], lo=tg["lo"], hi=tg["hi"], color=col) for tg, col in hs.extra]
        if hs.target:
            bands.append(dict(name=hs.target["name"], lo=hs.target["lo"], hi=hs.target["hi"], color=T["green"]))
        return {"secs": hs.secs, "pts": out, "bands": bands, "warn": hs.warn, "alarm": hs.alarm}

    def target_reading(self):
        if self.cfg.get("target_src") == "live" and self.engine is not None and self.running():
            return self.engine.level(self.cfg["main_weight"], self.cfg["main_time"])
        return self.last_1m if self.running() else float("nan")

    def target_note(self):
        """(text, short text, color, state) for the target note on the meter / mini meter."""
        tg = self.active_target()
        if tg is None:
            return "", "", T["dim"], None
        v = self.target_reading()
        st = target_state(v, tg)
        how = {"in": "✓ in range", "under": f"▼ {tg['lo'] - v:.0f} dB under",
               "over": f"▲ {v - tg['hi']:.0f} dB over"}.get(st, "waiting for 1 min of level"
                                                           if self.running() else "meter stopped")
        col = {"in": T["green"], "under": T["accent"], "over": T["yellow"]}.get(st, T["dim"])
        return (f"🎯 {target_label(tg)}  ·  {how}", f"🎯 {tg['name']} {tg['lo']:g}–{tg['hi']:g} · {how}", col, st)

    def update_target_note(self, force=False):
        text, short, col, st = self.target_note()
        key = (text, col)
        if not force and key == getattr(self, "_tgt_key", None):
            return
        self._tgt_key = key
        self.meter.set_target_note(text, col)
        if self.mini is not None:
            self.mini.set_target_note(short, col)

    def color_for(self, v):
        if v is None or not np.isfinite(v):
            return T["fg"]
        return (T["red"] if v >= self.cfg["alarm"] else T["yellow"]
                if v >= self.cfg["alarm"] - self.cfg["warn_gap"] else T["green"])

    # ---------- main loop
    def tick(self):
        if self.web:
            self.web.ticks.append(time.monotonic())
        e = self.engine
        self.meter.tick()
        now_s = int(time.time())
        if now_s != self._last_sec:
            self._last_sec = now_s
            self.check_schedule()
            self.pco_panel.tick()
            self.update_target_note()
        e = self.engine
        if not self.running():
            return
        blocks = self.sim.read() if self.sim else []
        if self.stream is not None:
            for _ in range(200):
                try:
                    blocks.append(self.q.get_nowait())
                except queue.Empty:
                    break
        for b in blocks:
            e.process(b)

        new, e.records = e.records, []
        for r in new:
            self.session.add(r)
            self.check_alarms(r)
        if new:
            self.last_rec = new[-1]
        if self.log_writer and new:
            self.pending.extend(new)
            self.write_log()

        m = self.meter
        main = e.level(self.cfg["main_weight"], self.cfg["main_time"])
        if new:
            self.last_1m = new[-1]["LAeq1m"]
        judged = main if self.cfg["thumb_src"] == "live" else self.last_1m
        now = time.time()
        if np.isfinite(judged) and judged >= self.cfg["alarm"]:
            self.bad_until = now + 3.0          # hold the fader-down icon 3 s so it doesn't flicker
        self.thumb.setState("bad" if now < self.bad_until else "good")
        col = T["red"] if now < self.bad_until else self.color_for(main)
        m.main_tile.set(main, col)
        if m.vu_box.isVisible():
            m.vu.set_level(main, col, self.cfg["alarm"] - self.cfg["warn_gap"], self.cfg["alarm"])
        self.easter_eggs(main, now)
        w, t = self.cfg["main_weight"], self.cfg["main_time"]
        sub = (f"L{w}{t}  ·  1 min {fmt(self.last_1m).strip()}  ·  red at {self.cfg['alarm']:.0f}"
               )
        self.update_target_note()
        tg = self.active_target()
        if self.mini is not None and self.mini.isVisible():
            self.mini.update_view(main, col, self.thumb.state, sub)
            self.mini.set_rec(bool(self.log_writer))
        if self.web and now - getattr(self, "_web_hist_t", 0) >= 1.0:
            self._web_hist_t = now
            self.web.hist = self.web_history()
        if self.web:
            self.web.state = {"value": round(main, 1) if np.isfinite(main) else None,
                              "color": col, "state": self.thumb.state, "rec": bool(self.log_writer),
                              "sub": sub + (f"  ·  {self.target_note()[1]}" if tg else "")}
        if self.menubar_meter:
            self.menubar_meter.set(main, col)
        lr = self.last_rec
        lvl = fmt(main).strip()
        state = "bad" if now < self.bad_until else ("warn" if col == T["yellow"] else "good")
        self.card = {"level": lvl, "color": col if col != T["fg"] else "#e8e8e8", "state": self.thumb.state,
                     "rec": bool(self.log_writer),
                     "sub": f"L{w}{t}  ·  LAeq 1 min {fmt(self.last_1m).strip()}"
                            + (f"  ·  {self.current_item}" if self.current_item else "")}
        if self.cfg["companion_on"] or self.web:
            api = {"level": lvl, "leq1m": fmt(lr.get("LAeq1m")).strip(), "leqlong": fmt(lr.get("LAeqLong")).strip(),
                   "lceqlong": fmt(lr.get("LCeqLong")).strip(), "peak": fmt(e.L(e.max_pk)).strip(),
                   "dose": f"{e.dose[2].dose * 100:.0f}%", "state": state,
                   "color": QtGui.QColor(PALETTES["dark"][{"bad": "red", "warn": "yellow", "good": "green"}[state]]).name(),
                   "label": f"L{w}{t}", "item": self.current_item, "red_at": self.cfg["alarm"],
                   "recording": bool(self.log_writer), "profile": self.cfg["profile"],
                   "target": target_label(tg) if tg else "", "target_lo": tg["lo"] if tg else None,
                   "target_hi": tg["hi"] if tg else None,
                   "target_state": target_state(self.target_reading(), tg) or ""}
            if self.web:
                self.web.api = api
            if self.cfg["companion_on"]:
                self.companion.send(self.cfg, api)
        m.bar.setLevel(main)
        m.history.add(main, self.last_1m)
        self.rta_panel.tick(e)
        if new:
            r = new[-1]
            n_s, lw = len(e.hist_n), self.cfg["long_leq_min"]
            filling = "" if n_s >= lw * 60 else f"filling {n_s / 60:.1f}/{lw} min"
            m.t_1m.set(r["LAeq1m"], self.color_for(r["LAeq1m"]))
            m.t_long.set(r["LAeqLong"], self.color_for(r["LAeqLong"]), sub=filling)
            m.t_clong.set(r["LCeqLong"], sub=f"LC − LA {fmt(r['LCeqLong'] - r['LAeqLong']).strip()}")
            m.t_tot.set(e.leq_total("A"), sub=hms(time.time() - e.reset_time))
            m.t_max.set(e.L(e.max_af))
            pk = e.L(e.max_pk)
            m.t_pk.set(pk, T["red"] if pk >= 135 else None)
            m.t_l10.set(r["L10"], sub=f"LA50 {fmt(r['L50']).strip()}")
            m.t_l90.set(r["L90"], sub=f"since reset {fmt(e.stat.ln(90)).strip()}")
            if self.docks["dose"].isVisible():
                self.dose_panel.tick(e)
            self.session_panel.tick()
            msg = f"Running @ {e.fs} Hz · {self.dev.currentText()} · {self.ch.currentText()}"
            if self.log_writer:
                msg += f"   ·   Logging every {self.cfg['log_interval']} s → {self.log_rows} rows"
            if self.xruns:
                msg += f"   ·   dropouts: {self.xruns}"
            if not self.status.currentMessage().startswith(("Marker", "Exported", "Report", "Mic profile")):
                self.status.showMessage(msg)

    def closeEvent(self, ev):
        self.stop()
        self.noise_player.stop()
        self.toggle_ndi(False)
        if self.web:
            self.web.stop()
        if self.mini:
            self.mini.hide()
        if self.menubar_meter:
            self.menubar_meter.remove()
        if self.log_file:
            self.log_file.close()
        if not getattr(self, "_imported", False):
            self.cfg["win_geom"] = base64.b64encode(bytes(self.saveGeometry())).decode()
            self.cfg["dock_state"] = base64.b64encode(bytes(self.saveState())).decode()
            self.save_cfg()
        super().closeEvent(ev)
        # Everything is stopped and saved: leave now. Letting Qt/macOS tear the app down (quit() ->
        # NSApplication terminate: -> exit()) ran deleteLater'd widgets after Qt's thread storage was
        # gone and crashed on quit in 2.3.3. (Only in the real app: tests build windows and carry on.)
        if EXIT_ON_CLOSE:
            hard_exit(0)
        QtWidgets.QApplication.quit()


# App icon (256 px PNG, waveform + level meter). Source art: assets/make_icon.py.
APP_ICON_PNG = (
    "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"
)


def app_icon():
    pm = QtGui.QPixmap()
    pm.loadFromData(QtCore.QByteArray.fromBase64(APP_ICON_PNG.encode()), "PNG")
    return QtGui.QIcon(pm)


def check_https():
    """Build check: can the packaged app open an HTTPS connection to Planning Center? (401 = TLS works)."""
    try:
        urllib.request.urlopen(PcoClient.BASE, timeout=15, context=https_context())
        print("HTTPS OK")
        return 0
    except urllib.error.HTTPError as e:
        print(f"HTTPS OK (HTTP {e.code})")
        return 0
    except Exception as e:
        print(f"HTTPS FAILED: {e}")
        return 1


LAUNCH_FLAG = os.path.join(CFG_DIR, "launching.flag")   # exists from start-up until the window is up and running
LAST_LAUNCH_CRASHED = False


def launch_guard_begin():
    """If the flag from the previous start is still there, that start crashed before the window came up."""
    global LAST_LAUNCH_CRASHED
    LAST_LAUNCH_CRASHED = os.path.exists(LAUNCH_FLAG)
    try:
        os.makedirs(CFG_DIR, exist_ok=True)
        with open(LAUNCH_FLAG, "w") as f:
            f.write(APP_VERSION)
    except Exception:
        pass


def launch_guard_end():
    try:
        os.remove(LAUNCH_FLAG)
    except Exception:
        pass


CRASH_LOG = (os.path.expanduser("~/Library/Logs/ServiceSPL/crash.log") if sys.platform == "darwin"
             else os.path.join(CFG_DIR, "crash.log"))
_crash_fh = None


def install_crash_log():
    """Write Python errors and hard crashes (segfaults) to a log file. A double-clicked app has no
    terminal, so without this a startup crash just looks like the app vanishing."""
    global _crash_fh
    try:
        import faulthandler
        os.makedirs(os.path.dirname(CRASH_LOG), exist_ok=True)
        _crash_fh = open(CRASH_LOG, "a", buffering=1)
        _crash_fh.write(f"\n=== {APP_NAME} {APP_VERSION} started {datetime.datetime.now():%Y-%m-%d %H:%M:%S} "
                        f"({sys.platform}, Python {sys.version.split()[0]}) ===\n")
        faulthandler.enable(_crash_fh)
    except Exception:
        return
    import traceback
    prev = sys.excepthook

    def hook(t, v, tb):
        try:
            _crash_fh.write(f"--- {datetime.datetime.now():%H:%M:%S} unhandled error ---\n")
            traceback.print_exception(t, v, tb, file=_crash_fh)
        except Exception:
            pass
        prev(t, v, tb)
    sys.excepthook = hook


EXIT_ON_CLOSE = False     # set by main(): closing the main window ends the process


def hard_exit(code=0):
    """Leave the process right away (after the caller has stopped audio and saved everything)."""
    for f in (sys.stdout, sys.stderr, _crash_fh):
        try:
            if f:
                f.flush()
        except Exception:
            pass
    os._exit(code)


def smoke_test(secs=6.0):
    """Build check: open the real main window, let timers run for a few seconds, close it.
    Exit code 0 = the app launches; anything else = it would crash on the user's machine."""
    errors = []
    prev = sys.excepthook

    def hook(t, v, tb):
        errors.append(t.__name__)
        prev(t, v, tb)
    sys.excepthook = hook
    app = QtWidgets.QApplication.instance()

    def done():
        if errors:
            print("SMOKE TEST FAILED: " + ", ".join(errors), flush=True)
            os._exit(1)
        print("SMOKE TEST OK, quitting the normal way", flush=True)
        HOST.close()                     # the real quit path: saves settings, then exits with code 0
        print("SMOKE TEST FAILED: closing the window did not quit the app", flush=True)
        os._exit(2)
    QtCore.QTimer.singleShot(int(secs * 1000), done)
    return app


def main():
    if "--check-https" in sys.argv:
        sys.exit(check_https())
    global EXIT_ON_CLOSE
    EXIT_ON_CLOSE = True
    install_crash_log()
    launch_guard_begin()
    if LAST_LAUNCH_CRASHED and _crash_fh:
        _crash_fh.write("previous launch did not finish starting up: saved panel layout skipped\n")
    QtWidgets.QApplication.setHighDpiScaleFactorRoundingPolicy(
        QtCore.Qt.HighDpiScaleFactorRoundingPolicy.PassThrough)
    app = QtWidgets.QApplication(sys.argv)
    app.setApplicationName(APP_NAME)
    app.setApplicationVersion(APP_VERSION)
    app.setWindowIcon(app_icon())
    install_combo_fixer(app)
    app.setQuitOnLastWindowClosed(False)    # mini meter / menu bar keep running while the window is hidden
    global HOST
    w = MainWindow()
    HOST = w
    w.show()
    QtCore.QTimer.singleShot(3000, launch_guard_end)     # survived show() + first layouts and timers
    if "--smoke-test" in sys.argv:
        smoke_test()
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
