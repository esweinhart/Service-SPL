"""Room acoustics checks: RT60, STI, impulse response capture, alignment, EQ fit, modes (run: python tests/test_room.py)."""
import math, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
import spl_monitor as sm
from scipy import signal

FS = 48000
RNG = np.random.default_rng(3)


def ok(name, cond, detail=""):
    print(f"  {'PASS' if cond else 'FAIL'}  {name}  {detail}")
    assert cond, name


def synth_ir(rts, secs=3.0, noise_db=-75):
    n = int(FS * secs)
    t = np.arange(n) / FS
    h = np.zeros(n)
    for fc, rt in rts.items():
        h += sm.band_filter(RNG.standard_normal(n) * np.exp(-6.91 * t / rt), FS, fc)
    h[0] += 0.5
    return h + 10 ** (noise_db / 20) * RNG.standard_normal(n) * np.abs(h).max()


RTS = {63: 1.9, 125: 1.8, 250: 1.6, 500: 1.4, 1000: 1.3, 2000: 1.2, 4000: 1.0, 8000: 0.8}


def test_rt60_from_ir():
    r = sm.rt_from_ir(synth_ir(RTS), FS)
    worst = max(abs(r[fc]["rt"] / RTS[fc] - 1) for fc in RTS)
    ok("RT60 per octave within 8 % of the true decay", worst < 0.08, f"worst {worst * 100:.1f} %")
    ok("clean decays rated good (T30)", all(r[fc]["q"] == "good" for fc in RTS))
    noisy = sm.rt_from_ir(synth_ir(RTS, noise_db=-32), FS)
    ok("noisy decay falls back to T20 / flags it", all(noisy[fc]["q"] != "good" for fc in RTS))
    v = sm.rt_verdict(r, "Contemporary worship (band, IEMs)")
    ok("verdict in plain words", "1.3" in v[0][1] or "1.4" in v[0][1], v[0][1])


def test_mtf_and_sti():
    T = 1.3
    m = sm.mtf_from_ir(synth_ir({1000: T}, noise_db=-95), FS, 1000)
    theory = 1 / np.sqrt(1 + (2 * np.pi * np.array(sm.STI_MOD) * T / 13.8) ** 2)
    err = np.max(np.abs(m - theory))
    ok("MTF of an exponential decay matches theory", err < 0.1, f"max error {err:.3f}")
    dry = np.zeros(4800); dry[0] = 1
    s_dry = sm.sti_from_ir(dry, FS, 70, {f: 20 for f in sm.STI_BANDS})[0]
    s_wet = sm.sti_from_ir(synth_ir(RTS), FS, 70, {f: 30 for f in sm.STI_BANDS})[0]
    s_noisy = sm.sti_from_ir(dry, FS, 70, {f: 70 for f in sm.STI_BANDS})[0]
    ok("dry, quiet room scores excellent", s_dry > 0.9, f"{s_dry:.2f}")
    ok("1.3 s reverb scores fair", 0.45 <= s_wet < 0.65, f"{s_wet:.2f}")
    ok("noise as loud as speech scores poor/bad", s_noisy < 0.45, f"{s_noisy:.2f}")


def capture(irs, sections, P, lead=1.0):
    """Fake recording: periodic noise through each source's IR, per section."""
    ref = sm.pink_period(FS, P, -20).astype(float)
    per = np.tile(ref, 3)
    parts = [np.zeros(int(lead * FS) + 777)]
    for sec in sections:
        y = np.zeros(3 * P + max(len(h) for h in irs))
        for h, on in zip(irs, sec):
            if on:
                c = signal.fftconvolve(per, h)
                y[:len(c)] += c
        parts.append(y[:3 * P])
    y = np.concatenate(parts + [np.zeros(FS)])
    return y + 1e-6 * RNG.standard_normal(len(y)), ref


def test_periodic_capture_and_alignment():
    P = sm.ROOM_P_PHASE
    hA = np.zeros(4000); hA[100] = 1; hA[100 + int(0.0029 * FS)] = 0.6
    hB = np.zeros(4000); hB[100 + int(0.004 * FS)] = -1
    hB = signal.lfilter(*signal.butter(4, 100, fs=FS), hB) * 2
    y, ref = capture([hA, hB], [(1, 0), (0, 1), (1, 1)], P)
    on = sm.find_onset(y, FS, 1.0)
    ok("onset found inside the settling period", abs(on - (FS + 777)) < P // 2, f"{on - FS - 777} samples")
    hs = [sm.periodic_ir(y, ref, [on + (3 * k + 1) * P, on + (3 * k + 2) * P], FS) for k in range(3)]
    pk = int(np.argmax(np.max(np.abs(np.array(hs)), axis=0)))
    hs = [sm.roll_to_peak(h, FS, 0.01, pk)[0] for h in hs]
    e = sm.echo_check(hs[0], FS)
    ok("echo 2.9 ms after the direct sound found", e and abs(e[0]["ms"] - 2.9) < 0.15, f"{e[:1]}")
    al = sm.align_sources(hs[0], hs[1], FS)
    ok("late, inverted sub: flip polarity suggested", al and al["flip"], f"{al}")
    ok("and the fix makes them sum better", al["gain_best"] > al["gain_now"] + 1)
    g = sm.log_grid(20, 2000, 24)
    a, b, s = [sm.smooth_response(h, FS, 12, g) for h in hs]
    ok("cancellation band reported", len(sm.cancel_bands(g, a, b, s)) > 0)


def test_room_capture_rt():
    P = sm.ROOM_P_ROOM
    h = synth_ir({500: 1.4, 1000: 1.3, 2000: 1.2}, secs=2.5, noise_db=-120)
    y, ref = capture([h], [(1,)], P, lead=3.0)
    on = sm.find_onset(y, FS, 3.0)
    hh = sm.periodic_ir(y, ref, [on + P, on + 2 * P], FS)
    hh = sm.roll_to_peak(hh, FS)[0][:int(0.9 * P)]
    r = sm.rt_from_ir(hh, FS, bands=[500, 1000, 2000])
    errs = [abs(r[f]["rt"] / t - 1) for f, t in ((500, 1.4), (1000, 1.3), (2000, 1.2))]
    ok("RT60 through the full pink-noise capture within 8 %", max(errs) < 0.08, f"{[round(r[f]['rt'], 2) for f in r]}")


def test_peq_fit():
    g = sm.GRID_EQ
    resp = sm.peq_db(g, 63, 8, 5) + sm.peq_db(g, 2500, 4, 2) + sm.peq_db(g, 180, -14, 8)
    flt, after, dips = sm.fit_peq(g, resp, np.zeros_like(g))
    fs_ = [f["f"] for f in flt if f["gain"] < 0]
    ok("cuts found for the 63 Hz and 2.5 kHz peaks",
       any(abs(math.log2(f / 63)) < 0.15 for f in fs_) and any(abs(math.log2(f / 2500)) < 0.2 for f in fs_), f"{flt}")
    ok("deep narrow 180 Hz dip left alone, not boosted",
       not any(abs(math.log2(f["f"] / 180)) < 0.2 and f["gain"] > 0 for f in flt) and dips)
    sel = (g > 300) & (g < 16000)
    ok("after EQ within 2 dB above 300 Hz", np.max(np.abs(after[sel])) < 2.0, f"{np.max(np.abs(after[sel])):.2f}")


def test_modes():
    m = sm.room_modes(10.0, 7.0, 3.0, fmax=60)
    ok("first axial mode of a 10 m room at 17.2 Hz", abs(m[0][0] - 17.15) < 0.1 and m[0][2] == "axial")
    g = sm.GRID_LF
    resp = sm.peq_db(g, 56, 9, 6)
    peaks, dips, _ = sm.find_lf_peaks(g, resp)
    ok("56 Hz boom found", any(abs(p["f"] - 56) < 3 for p in peaks), f"{peaks}")


def test_sim_room_and_player():
    p = sm.NoisePlayer()
    p.chs = [0, 2]
    buf = np.ones((1000, 2), np.float32)
    p.set_buffer(buf, once=True)
    a = p.read(800); b = p.read(800)
    ok("play-once buffer ends in silence", a.shape == (800, 2) and b[200:].max() == 0 and p.finished)
    r = sm.SimRoom(FS)
    x = RNG.standard_normal(30000)
    y = np.concatenate([r.process(0, x[i:i + 3000]) for i in range(0, len(x), 3000)])
    ref = signal.fftconvolve(x, r.ir(0))[:len(x)]
    err = np.max(np.abs(y[8192:] - ref[:len(x) - 8192]))
    ok("simulated room streams the same as one big convolution", err < 1e-6, f"{err:.2e}")


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            print(name)
            fn()
    print("ALL ROOM TESTS PASSED")
