"""KTG1 red team (after the fact): (a) NCM1's streaming terms as coded in ktg1_after.py on a disc with a known answer, a steady turning two-armed pattern from linear theory (Binney and Tremaine 2008, eq. 6.54, potential amplitude constant in R, so the radial pull stays the round one);
(b) h277's false step from bare mean speeds, from halves of the data and with SB1's fixed 3 kpc density length; (c) mean motions.    python3 -B ktg1_redteam.py DATA"""
import json, re, sys, warnings
import numpy as np
import ktg1_core as C
warnings.simplefilter("ignore"); D = sys.argv[1]; LOG, O = [], {}; rms = lambda x: float(np.sqrt(np.mean(np.square(x)))); T12 = range(0, 360, 30)
def say(s=""): print(s, flush=True); LOG.append(s)
src = open("ktg1_after.py").read(); i = src.index("def streaming("); j = src.index('for g in ("h277", "m12i"):'); exec(src[i:j])     # the very function under test
def pattern(op, A, n=600_000, vc=230., m=2, seed=2, sg=5.):
    g = np.random.default_rng(seed); R = np.sqrt(g.uniform(6.5 ** 2, 18.5 ** 2, n)); th = g.uniform(0, 360, n); om, w = vc / R, m * op; De = 2 * om ** 2 - (m * om - w) ** 2; ph = m * np.radians(th); u = 2 * m * om * A / (R * De) * np.sin(ph); v = -m * (w - m * om) * A / (R * De) * np.cos(ph)
    return dict(R=R, th=th, z=0 * R, vz=0 * R, vR=u + sg * g.standard_normal(n), vp=vc + v + sg * g.standard_normal(n)), float(np.min(np.abs(De)[(R > 7) & (R < 18)] / (2 * om ** 2)[(R > 7) & (R < 18)]))
say("KTG1 red team. Information; no frozen word.\n\n(a) steady turning patterns with a flat round curve of 230 km/s: rms of the twelve steps, plain and with the streaming terms at the pattern's own speed")
for m_, op, A in ((2, 16., 700.), (1, 5., 1500.), (2, -20., 1500.)):          # chosen away from resonances and with a plain step worth correcting; a first choice (0, 5, 60) was useless: no step, or on a resonance
    P, near_res = pattern(op, A, m=m_); f = lambda R: 230. + 0 * R; w = [C.take(P, C.near(P, t, 30)) for t in T12]; a = np.array([C.step(x, f) for x in w]); b = a + np.array([streaming(x, t, op) for x, t in zip(w, T12)]); c = a + np.array([streaming(x, t, op + 20) for x, t in zip(w, T12)]); O[f"pattern m {m_} speed {op}"] = [rms(a), rms(b), rms(c)]
    say(f"  {m_} arm(s), pattern speed {op:4.0f}: in-and-out rms {C.restless(P):.1f} km/s; plain {rms(a):.1f}, corrected {rms(b):.1f}, with a pattern speed wrong by 20 {rms(c):.1f}   (closest to a resonance {near_res:.2f})")
say("\n(b) h277, step by direction (0, 30, ... 330 deg), other ways")
fs = C.glob.glob(D + "/h277_*.npz"); S = C.load(D, "h277"); ref = json.load(open("ktg1_test1.json"))["h277 young"]["steps"]; say("  as frozen, young           " + " ".join(f"{x:+4.0f}" for x in ref))
for kind in ("young", "red"):
    P = C.pick(S, kind); ring = np.floor(P["R"]).astype(int); mean = lambda q, r: np.mean(q["vp"][np.floor(q["R"]) == r]); al = {r: mean(P, r) for r in range(7, 18)}; w = [C.take(P, C.near(P, t, 30)) for t in T12]; a = [np.mean([mean(x, r) - al[r] for r in C.ROUT]) - np.mean([mean(x, r) - al[r] for r in C.RIN]) for x in w]; O[f"bare {kind}"] = a; say(f"  bare mean speeds, {'old' if kind == 'red' else kind:<9}" + " ".join(f"{x:+4.0f}" for x in a) + f"   rms {rms(a):.1f}")
    def fixed(q):
        r2, vp, Rm = (np.array([f(np.floor(q["R"]) == r) for r in range(7, 18)]) for f in (lambda k: np.mean(q["vR"][k] ** 2), lambda k: np.mean(q["vp"][k] ** 2), lambda k: np.mean(q["R"][k]))); s = np.polyfit(Rm, np.log(r2), 1)[0]; return np.sqrt(vp - r2 * (1 - Rm / 3. + Rm * s))
    v0 = fixed(P); a = [np.mean((fixed(x) - v0)[5:10]) - np.mean((fixed(x) - v0)[1:4]) for x in w]; O[f"fixed {kind}"] = a; say(f"  SB1's 3 kpc length, {'old' if kind == 'red' else kind:<7}" + " ".join(f"{x:+4.0f}" for x in a) + f"   rms {rms(a):.1f}")
P = C.pick(S, "young"); h = np.random.default_rng(0).random(len(P["R"])) < .5
for n, k in (("one half", h), ("the other", ~h)): q = C.take(P, k); Rm, V = C.speeds(q); f = lambda R: np.interp(R, Rm, V); a = [C.step(C.take(q, C.near(q, t, 30)), f) for t in T12]; O[n] = a; say(f"  young, {n:<20}" + " ".join(f"{x:+4.0f}" for x in a))
say("\n(c) mean motion of h277's young stars at 12 to 17 kpc by direction: forward minus ring mean | in-and-out (km/s)"); k = (P["R"] > 12) & (P["R"] < 17); al = np.mean(P["vp"][k]); say("  " + " ".join(f"{np.mean(P['vp'][k & C.near(P, t, 15)]) - al:+.0f}|{np.mean(P['vR'][k & C.near(P, t, 15)]):+.0f}" for t in T12))
say("\n(d) error of one viewing direction, by ring: rms over twelve 60-degree windows of V minus the galaxy's own ring average, noise off (km/s), rings 8 to 17 kpc"); P0 = C.Pull(D + "/m12i_pull"); T = dict(h277=S, m12i=C.load(D, "m12i"))
for g in T:
    c = {}
    for kind in ("young", "red"):
        P = C.pick(T[g], kind); Rm, V = C.speeds(P); c[kind] = V; w = [C.take(P, C.near(P, t, 30)) for t in T12]; X = np.array([C.speeds(x)[1] - V for x in w]); b = np.random.default_rng(1); N = np.array([np.nanstd([C.speeds(x, b.poisson(1., len(x["R"])).astype(float))[1] for _ in range(8)], 0, ddof=1) for x in w]); r = np.sqrt(np.maximum(np.nanmean(X ** 2, 0) - np.nanmean(N ** 2, 0), 0)); O[f"ring floor {g} {kind}"] = r.tolist(); say(f"  {g} {'old' if kind == 'red' else kind:<6}" + " ".join(f"{x:5.1f}" for x in r[1:]) + f"   = {np.nanmedian(r[5:] / V[5:]):.1%} of V beyond 12 kpc")
    q = c["young"] - c["red"]; st = np.mean(q[5:10]) - np.mean(q[1:4]); O[f"all round {g}"] = float(st); say(f"  {g}: the whole ring read with young stars and with old stars differs in the step by {st:+.1f} km/s (both should give the same pull, so this part is an all-round error that the twelve directions do not see)")
json.dump(O, open("ktg1_redteam.json", "w"), indent=1); open("ktg1_redteam.out", "w").write("\n".join(LOG) + "\n")
