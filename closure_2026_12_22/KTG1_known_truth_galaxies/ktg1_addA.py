"""KTG1 addendum A, tests A1 to A3 and KB4: h277 against its true pull. Same stars, same code as ktg1.py and ktg1_after.py; only the truth changes.   python3 -B ktg1_addA.py DATA        kappa = 1/2, 5.41, L* FITTED; footings never pooled; adopts nothing."""
import json, math, sys, warnings
import numpy as np
import ktg1_core as C
warnings.simplefilter("ignore"); D = sys.argv[1]; O, LOG = {}, []; TH = list(range(0, 360, 30)); T36 = np.arange(0, 360, 10); rms = lambda x: float(np.sqrt(np.mean(np.square(x)))); FT = ("canonical", "alt"); T = json.load(open("ktg1_truth.json")); true = lambda R: np.interp(R, T["R"], T["V"]); OLD1, OLD2 = json.load(open("ktg1_test1.json")), json.load(open("ktg1_test2.json"))
def say(s=""): print(s, flush=True); LOG.append(s)
from scipy.stats import ncx2
src = open("ktg1_after.py").read(); P0 = None; G = json.load(open("../../closure_2026_12_21/GAX1_giant_distances/gax1_azimuth.json"))["canonical Cepheids 12-18"]; SG = np.array(G["slices"])[:, 1]; CHI = G["chi2"]; SL = np.arange(-50, 51, 20); exec(src[src.index("def excess("):src.index("def streaming(")])      # the function of the first run, unchanged
MWS = dict(young=dict(canonical=(11.1, 1.5), alt=(10.2, 1.5), u=9.0), red=dict(canonical=(10.8, 2.7), alt=(10.4, 2.7), u=4.4)); S = C.load(D, "h277"); assert all(T[k] for k in ("KB0", "KB1", "KB2", "KB3"))
say("KTG1 addendum A: h277 against its true pull. Information only; adopts nothing; no gate word moves."); Q = np.load(D + "/h277_snapshot/stars.npz"); x, v = Q["x"].T.astype(float), Q["v"].T.astype(float); s_ = C.cyl(x, v, {}); s_["age"], s_["m"] = Q["age"], Q["m"]
A = C.pick(S, "red"); f = lambda R, w: np.polyfit(np.arange(7.5, 18), np.log(np.histogram(R, np.arange(7, 18.1), weights=w)[0] / np.diff(np.arange(7, 18.1) ** 2)), 1)[0]; k = (np.abs(s_["z"]) < np.maximum(1, .105 * s_["R"])) & (np.abs(s_["vz"]) < 100) & (s_["vp"] > 0); b1, b2 = f(A["R"], None), f(s_["R"][k], s_["m"][k]); O["KB4"] = bool(abs(b1 / b2 - 1) < .1); say(f"KB4 stars thin out by {b1:.3f} per kpc in the mock, {b2:.3f} in the snapshot: {'PASS' if O['KB4'] else 'FAIL'}")
say("\n== A1, the step beyond 12 kpc against the truth ==")
for kind in ("young", "red"):
    P = C.pick(S, kind); Rm, V = C.speeds(P); w = [C.take(P, C.near(P, t, 30)) for t in TH]; st = np.array([C.step(q, true) for q in w]); e = np.array(OLD1[f"h277 {kind}"]["e"]); s = float(C.spread(st, e)); sc = s * MWS[kind]["u"] / OLD1[f"h277 {kind}"]["u"]; a = float(C.step(P, true)); O[kind] = dict(steps=st.tolist(), s=s, s_scaled=sc, all_round=a, ring_minus_true=(V - true(Rm)).tolist())
    say(f"  {'old' if kind == 'red' else kind}: whole ring minus true, 7..17 kpc " + " ".join(f"{q:+.1f}" for q in V - true(Rm)) + f"; ALL-ROUND error of the step {a:+.1f} km/s\n     twelve steps " + " ".join(f"{q:+.0f}" for q in st) + f"; s = {s:.1f} (against its own average {OLD1[f'h277 {kind}']['s']:.1f}), scaled {sc:.1f}")
    for f_ in FT: d, sg = MWS[kind][f_]; z = [d / math.hypot(sg, q) for q in (s, sc)]; O[kind][f_] = z; say(f"     [{f_}] {d} +- {sg}: {z[0]:.1f} and {z[1]:.1f} errors")
for f_ in FT:
    z = O["young"][f_] + OLD1["m12i young"][f_]["Z"]; O[f"A1 {f_}"] = "STRUCTURE DOES NOT MAKE THE STEP" if min(z) >= 3 else ("STRUCTURE CAN MAKE THE STEP" if max(z) < 2 else "DEPENDS ON THE GALAXY"); say(f"  WORD A1 [{f_}]: {O[f'A1 {f_}']}   (" + ", ".join(f"{q:.1f}" for q in z) + ")")
say("\n== A2, can a false step be as even as the Cepheids'? ==")
for kind in ("young", "red"):
    P = C.pick(S, kind); E = np.array([excess(P, t, true) for t in T36]); st = np.array([C.step(C.take(P, C.near(P, t, 30)), true) for t in T36]); wd = np.array([C.step(C.take(P, C.near(P, t, 60)), true) for t in T36]); mu = (E / SG ** 2).sum(1) / (1 / SG ** 2).sum(); lam = (((E - mu[:, None]) / SG) ** 2).sum(1); pe = ncx2.cdf(CHI, 5, np.maximum(lam, 1e-9)); big = (st > 8.2) & (wd > 8.); hit = big & (pe > .05); O[f"A2 {kind}"] = dict(step60=st.tolist(), step120=wd.tolist(), slices=E.tolist(), p=pe.tolist(), hits=int(hit.sum()), big=int(big.sum()))
    say(f"  {'old' if kind == 'red' else kind}: large enough over 60 and 120 degrees in {big.sum()} of 36 directions, even enough in {(pe > .05).sum()}, both in {hit.sum()}")
    for i in np.where(big)[0]: say(f"      at {T36[i]:3d} deg: steps {st[i]:+.0f} / {wd[i]:+.0f}; slices " + " ".join(f"{q:+.0f}" for q in E[i]) + f"; chance {pe[i]:.1e}")
O["A2"] = "AN EVEN FAKE EXISTS" if O["A2 young"]["hits"] else "NO EVEN FAKE IN h277"; say(f"  WORD A2: {O['A2']}")
say("\n== A3, the pull toward the disc against the truth =="); K0 = T["K"]; r = OLD2["h277 kz main"]; K, e = np.array(r["places"]), np.array(r["e"]); sK = float(C.spread(K / K0 - 1, e / K0)); O["sK"] = sK; say(f"  true {K0:.1f}; the whole ring reads {r['ring']:.1f} ({r['ring'] / K0 - 1:+.0%}); twelve places " + " ".join(f"{q:.0f}" for q in K) + f"; s_K = {sK:.1%} (against its own average {r['s']:.1%})"); O["A3"] = {}
for n, q in {"SYN18's action": (80.8, 86.4), "BLW's plain windows": (85.1, 91.4), "form B, exact field": (70.8, 75.0)}.items():
    for i, f_ in enumerate(FT): d = [(q[i] - 66.4) / math.hypot(2.2, 66.4 * z) for z in (sK, OLD2["m12i kz main"]["s"])]; o = (q[i] - 66.4) / 2.2; w = "DID NOT FAIL BEFORE" if o < 3 else ("STILL FAILS" if min(d) >= 3 else ("NO LONGER FAILS" if max(d) < 3 else "DEPENDS ON THE GALAXY")); O["A3"][f"{n} {f_}"] = [o, *d, w]; say(f"  {n:<20} [{f_}] {q[i]}: {o:.1f} errors before, {d[0]:.1f} (h277) / {d[1]:.1f} (m12i): {w}")
json.dump(O, open("ktg1_addA.json", "w"), indent=1); open("ktg1_addA.out", "w").write("\n".join(LOG) + "\n")
