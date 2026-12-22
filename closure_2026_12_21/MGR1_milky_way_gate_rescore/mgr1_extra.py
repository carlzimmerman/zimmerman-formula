#!/usr/bin/env python3
"""MGR1 extra (information, written after the results were read; no frozen word): how much power T3 has, what makes form B pass here although GAX1 finds it too low, why one bracket fails, what is left over, and how the repaired SB1 curve compares with the other two tracers.
  python3 -B mgr1_extra.py MGR1_SB1_STARS.npz        kappa = 1/2, 5.41, L* FITTED; footings never pooled; adopts nothing."""
import json, math, os, sys, time
import numpy as np
import mgr1 as G, mgr1_core as C
from scipy.stats import norm, chi2 as X2
A, S, H, LF, MW, FT = G.A_, C.S, C.H, C.LF, C.MW, C.FT; LOG, O = [], {}
def say(s=""): print(s, flush=True); LOG.append(s)
t0 = time.time(); d = G.rings(); out = d["ring"] >= 12; R, V, Cv, rg = d["R"], d["V"], d["C"], d["ring"]; fl0 = S.floors["P2"]
say("MGR1 extra. Information, after the results were read; no word; adopts nothing. Footings never pooled.\n\n(a) power of T3: each predicted halo put in place of the ring speeds, T3's own errors, no noise")
def at(k, f, src, s): return src.curve(k, f, R)[int(np.argmin(np.abs(src.sg - s)))]
O["power T3"] = {}
for f in FT:
    x = [C.compare(f, R, at(str(i), f, H, 1.), Cv, rg)["delta"] for i in range(4)]; p = [float(norm.cdf((abs(q) - 9) / (2 * math.sqrt(abs(q))))) for q in x]; y = [C.compare(f, R, at("RMv", f, S, 1.), Cv, rg)["delta"]]; O["power T3"][f] = dict(delta=x, chance=p, formB_truth=y[0]); say(f"  [{f}] truth = halo 0.85 / 1.01 / 1.17 / 1.38e12: Delta " + " / ".join(f"{q:+.1f}" for q in x) + "; chance of WOULD FAIL by LFL1 " + " / ".join(f"{100 * q:.0f} %" for q in p) + f"; truth = form B: {y[0]:+.1f}")
say("\n(b) what lets form B pass: T3 with the gate's allowances taken away one after another (chi2 and p of form B | of the best halo; N 17)"); O["ladder"] = {}
def lad(f, fl, fix, Cx):
    S.floors["P2"] = fl; keep = S.sg, H.sg
    if fix: S.sg = H.sg = np.array([1.])
    q = C.compare(f, R, V, Cx, rg); S.floors["P2"] = fl0; S.sg, H.sg = keep; return q
NS = np.diag(d["e"] ** 2) + d["D"][:, 2:] @ d["D"][:, 2:].T
for n, a in (("as T3", (fl0, False, Cv)), ("model floor 1 %", (.01, False, Cv)), ("no model floor", (0., False, Cv)), ("baryons fixed at s = 1", (fl0, True, Cv)), ("no floor, s = 1", (0., True, Cv)), ("no floor, s = 1, Sun's speed exact", (0., True, NS))):
    q = {f: lad(f, *a) for f in FT}; O["ladder"][n] = {f: [q[f]["F"][0], q[f]["pF"], q[f]["L"][q[f]["best"]][0], q[f]["pL"], q[f]["delta"], q[f]["label"]] for f in FT}; say(f"  {n:<36}" + "   ".join(f"[{f}] {q[f]['F'][0]:5.1f} (p {q[f]['pF']:.2g}) | {q[f]['L'][q[f]['best']][0]:5.1f} (p {q[f]['pL']:.2g}), Delta {q[f]['delta']:+.1f} {q[f]['label']}" for f in FT))
say("\n(c) left over at each model's best fit, speeds minus model before any shared error is used up (km/s): mean of the rings inside | beyond 12 kpc, step between them"); O["left"] = {}
for f in FT:
    q = C.compare(f, R, V, Cv, rg)
    for n, m, s in (("form B", at("RMv", f, S, q["F"][1]), q["F"][1]), ("form B, s = 1", at("RMv", f, S, 1.), 1.), ("best halo", at(str(q["best"]), f, H, q["L"][q["best"]][1]), q["L"][q["best"]][1])):
        r = V - m; w = 1 / d["e"] ** 2; i, o = float(np.average(r[~out], weights=w[~out])), float(np.average(r[out], weights=w[out])); O["left"][f"{f} {n}"] = [s, i, o]; say(f"  [{f}] {n:<14}(s {s:.3f}): {i:+5.1f} | {o:+5.1f}, step {o - i:+5.1f}")
Z = dict(np.load(sys.argv[1])); G.Z, G.PUB = Z, G.published(); n, t = G.t1(("x", dict(o=G.IO, end=18.), 34.5, None, 0)); say("\n(d) the bracket that fails, 1/h back to 1/3 at 18 kpc: speeds at 17.2, 17.8, 18.3, 18.8, 19.7, 20.7 kpc " + " ".join(f"{np.interp(x, t['curve']['R'], t['curve']['vc']):.0f}" for x in (17.2, 17.8, 18.3, 18.8, 19.7, 20.7))); O["cliff"] = {}
for f in FT: r = t["res"][f]; bad = {k: v for k, v in r["common_MWB1"].items() if "EXCLUDED" in v}; sl = r["curve"]["P2_slope_15_22"]; O["cliff"][f] = dict(rows=bad, slope=sl, delta=r["delta"]); say(f"  [{f}] rows that read EXCLUDED: {bad}; slope 15-22 kpc {sl['value']:+.3f} +- {sl['sigma']:.3f}, form B {S.band('RMv', f, 'P2_slope_15_22')[0]:+.3f} to {S.band('RMv', f, 'P2_slope_15_22')[1]:+.3f}, fitted halo {S.band('NFW', f, 'P2_slope_15_22')[0]:+.3f} to {S.band('NFW', f, 'P2_slope_15_22')[1]:+.3f}")
say("\n(e) the repaired SB1 curve against the two tracers of T3, ring by ring (km/s; SB1 minus tracer)"); O["SB1 minus"] = {}
for nm, io in (("1/h 0.851", G.IO), ("1/h 0.670", G.X.IOLD), ("1/h 0.627", G.EX["counts"]["all"]["inv"])):
    c, _ = C.sb1(Z, C.step(io)); f_ = np.interp(R, A(c["R"]) * 8.122 / 8.178, c["vc"]) - V; O["SB1 minus"][nm] = dict(ceph=f_[d["ceph"]].tolist(), giants=f_[~d["ceph"]].tolist()); say(f"  {nm}: Cepheids " + " ".join(f"{int(r)}:{x:+.0f}" for r, x in zip(rg[d["ceph"]], f_[d["ceph"]])) + "   giants " + " ".join(f"{int(r)}:{x:+.0f}" for r, x in zip(rg[~d["ceph"]], f_[~d["ceph"]])) + f"   mean 12-16: {np.mean(f_[d['ceph'] & out & (rg < 17)]):+.1f}, {np.mean(f_[~d['ceph'] & out & (rg < 17)]):+.1f}")
say("\n(f) the step at 12 kpc: speeds minus model, mean beyond 12 kpc minus mean inside 11 kpc, all shared errors in, no model floor (km/s); s over its whole band"); O["step"] = {}
Y = np.column_stack([~out * 1., out * 1.]); W = np.linalg.inv(Cv); F_ = np.linalg.inv(Y.T @ W @ Y); es = float(math.sqrt(F_[0, 0] + F_[1, 1] - 2 * F_[0, 1])); st = lambda m: float(np.array([-1, 1]) @ F_ @ Y.T @ W @ (V - m)); r0 = Y @ (F_ @ Y.T @ W @ V)
for n, src, k, f in [("form B canonical", S, "RMv", "canonical"), ("form B alt", S, "RMv", "alt")] + [(f"halo {m / 1e12:.2f}e12", H, str(i), "canonical") for i, m in enumerate(LF.MASSES)] + [("halo fitted to DR3", S, "NFW", "canonical")]: x = [st(at(k, f, src, s_)) for s_ in (.895, 1., 1.105)]; O["step"][n] = x; say(f"  {n:<20} {x[0]:+5.1f} / {x[1]:+5.1f} / {x[2]:+5.1f}  +- {es:.1f}  at s 0.895 / 1 / 1.105")
O["step error"] = es; al = [x for v in O["step"].values() for x in v]; say(f"  over all of them {min(al):+.1f} to {max(al):+.1f}, {min(al) / es:.1f} to {max(al) / es:.1f} sigma")
O["step by tracer"] = {}
for nm, kw in (("Cepheids, within 30 degrees", dict(only=True)), ("giants, within 30 degrees", dict(only=False)), ("Cepheids, all directions", dict(only=True, hw=180.)), ("giants, all directions", dict(only=False, hw=180.))):
    g = G.rings(**kw); o_ = g["ring"] >= 12; Yg = np.column_stack([~o_ * 1., o_ * 1.]); Wg = np.linalg.inv(g["C"]); Fg = np.linalg.inv(Yg.T @ Wg @ Yg); q = {}
    for f in FT: b_ = Fg @ Yg.T @ Wg @ (g["V"] - S.curve("RMv", f, g["R"])[100]); q[f] = [float(b_[0]), float(b_[1]), float(b_[1] - b_[0]), float(math.sqrt(Fg[0, 0] + Fg[1, 1] - 2 * Fg[0, 1]))]
    O["step by tracer"][nm] = dict(q, inner=[float(x) for x in (g["V"] - S.curve("RMv", "canonical", g["R"])[100])[~o_]]); say(f"  {nm:<28} " + "   ".join(f"[{f}] inside {q[f][0]:+5.1f}, beyond {q[f][1]:+5.1f}, step {q[f][2]:+5.1f} +- {q[f][3]:.1f}" for f in FT) + "   rings 8, 9, 10 canonical " + " ".join(f"{x:+.1f}" for x in O["step by tracer"][nm]["inner"]))
oc = json.load(open(C.P("closure_2026_12_21", "OCR1C_corrected_parallax_gate", "ocr1c_clean5_file.json"))); say("  OCR1C's stored Cepheid curve minus form B canonical at 8.5, 9.5, 10.5 kpc (all directions, other code): " + " ".join(f"{x:+.1f}" for x in (A(oc["curve"]["V"]) - S.curve("RMv", "canonical", A(oc["curve"]["R"]))[100])[4:7]))
say("\n(g) published DR4 speeds against form B's range and the predicted halos' range (sigma outside)"); O["published distance"] = {}
for n, v in G.PUB.items():
    for f in FT:
        for q, x in v[f]["value"].items(): sg = math.hypot(x["sigma_stat"], x.get("sigma_sys", 0.)); a_, b_ = MW.dist(x["value"], sg, *S.band("RMv", f, q)[:2]), MW.dist(x["value"], sg, *H.band(dict(LF.SCAL)[q])); O["published distance"][f"{n} {q} {f}"] = [x["value"], sg, a_, b_]; say(f"  {n:<11}{q:<9} {x['value']:.1f} +- {sg:.1f}  [{f}] form B {S.band('RMv', f, q)[0]:.1f} to {S.band('RMv', f, q)[1]:.1f}: {a_:.1f}; halos {H.band(dict(LF.SCAL)[q])[0]:.1f} to {H.band(dict(LF.SCAL)[q])[1]:.1f}: {b_:.1f}")
say("\n(h) does the way of averaging decide T3? Same code, other weights for the cells of a ring (frozen: 1 / (variance + 9))"); import inspect; src_ = inspect.getsource(G.rings); assert src_.count("(v[q] + 9)") == 1; O["weights"] = {}
for nm, w_ in (("1 / variance (crowded directions count most)", "0"), ("1 / (variance + 9), frozen", "9"), ("1 / (variance + 100), nearly equal weights", "100")):
    ns = dict(vars(G)); exec(src_.replace("(v[q] + 9)", f"(v[q] + {w_})"), ns); g = ns["rings"](); u = G.t3(g); O["weights"][nm] = {f: [u[f]["delta"], u[f]["label"], u[f]["mwb1"], u[f]["pF"], u[f]["pL"], u[f]["word"]] for f in FT}; i_ = g["ceph"] & (g["ring"] < 12); say(f"  {nm:<46} Cepheids at 8, 9, 10 minus form B canonical " + " ".join(f"{x:+.1f}" for x in (g["V"] - S.curve("RMv", "canonical", g["R"])[100])[i_]) + "   " + "   ".join(f"[{f}] Delta {u[f]['delta']:+.1f} (p {u[f]['pF']:.2g} / {u[f]['pL']:.2g}) {u[f]['word']}" for f in FT))
g = {k: (np.array(v) if isinstance(v, (list, np.ndarray)) else v) for k, v in d.items()}; i_ = np.where(g["ceph"] & (rg < 12))[0]; g["V"] = g["V"].copy(); g["V"][i_] = S.curve("RMv", "canonical", g["R"][i_])[100] + (A(oc["curve"]["V"]) - S.curve("RMv", "canonical", A(oc["curve"]["R"]))[100])[4:7]; u = G.t3(g); O["weights"]["OCR1C inner rings"] = {f: [u[f]["delta"], u[f]["label"], u[f]["mwb1"], u[f]["pF"], u[f]["pL"], u[f]["word"]] for f in FT}
say("  OCR1C's own Cepheid speeds put in at 8, 9, 10 kpc:                                                       " + "   ".join(f"[{f}] Delta {u[f]['delta']:+.1f} (p {u[f]['pF']:.2g} / {u[f]['pL']:.2g}) {u[f]['word']}" for f in FT))
say(f"\n{time.time() - t0:.0f} s"); json.dump(O, open(os.path.join(C.HERE, "mgr1_extra.json"), "w"), indent=1, default=float); open(os.path.join(C.HERE, "mgr1_extra.out"), "w").write("\n".join(LOG) + "\n")
