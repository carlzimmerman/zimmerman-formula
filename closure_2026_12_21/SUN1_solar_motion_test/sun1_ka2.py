#!/usr/bin/env python3
"""SUN1, KA2 (POST HOC): what makes the mock Sun come back low, a repaired weight, and what the repair does to the real numbers.
The frozen fit (as OCR1, CEH1, GDL1) sets a star's distance-error term from its OBSERVED tangential speed, so the weight follows the noise. Repair: use the speed expected for circular motion at 225 km/s.
  python3 -B sun1_ka2.py CEP.csv BIAS.csv CEH1_GIANTS.npz"""
import json, math, os, sys
from multiprocessing import get_context
_h = os.path.dirname(os.path.abspath(__file__)); _s = open(os.path.join(_h, "sun1.py")).read().split("# ------------------------------------------------ jobs")[0]
o_ = "f = 1 + .06 * g_.standard_normal()"; assert _s.count(o_) == 1; _s = _s.replace(o_, "f = 1 + DE * g_.standard_normal()"); DE, RW, CLIP = .06, False, True; exec(compile(_s, os.path.join(_h, "sun1.py"), "exec")); HERE_ = _h
_sf, _fb = sunfit, fitbin
def fitbin(T, idx, clip=True): return _fb(T, idx, clip and CLIP)
def reweight(T, V0=225.):
    ph, _ = O.phihat(T["pos"]); ob = []
    for i, (P, o_, E_) in enumerate(T["obs"]):
        vo = o_[-2:] - P[-2:] @ O.VSUN; vm = P[-2:] @ (V0 * ph[i] - O.VSUN); E2 = E_.copy(); E2[-2:, -2:] += np.diag((.06 * vm) ** 2 - (.06 * vo) ** 2); ob.append((P, o_, E2))
    return dict(T, obs=ob)
def sunfit(T, sel=None, jk=True, it=3): return _sf(reweight(T) if RW else T, sel, jk, it)
def spd(T, sel=None): return [(x["R"], cvc(x, x["R"])) for x in curve(T, sel)]
def job(x):
    global DE, RW, CLIP; kind, nm, kw = x; setf(*kw.get("f", BASE)); RW, CLIP, DE = kw.get("rw", False), kw.get("clip", True), kw.get("de", .06); t = cep_table(k=kw.get("k", 1.))
    if kind == "mock": return kind, nm, [mock(t, kw["V"], 100 * int(kw["V"]) + i) for i in kw["seeds"]]
    if kind == "sun": s = (np.abs(t["phi"]) < kw.get("az", 999)) & (t["R"] >= kw.get("lo", 0)) & (t["R"] < kw.get("hi", 99)); return kind, nm, sunfit(t, s)
    if kind == "ceph":
        u = reweight(t) if RW else t; L = np.degrees(np.arctan2(-(t["pos"][:, 1] - O.P0[1]), 0 * t["pos"][:, 1] + 1)); o = {"all": spd(u), "neg": spd(u, t["phi"] < 0), "pos": spd(u, t["phi"] >= 0)}
        m = (t["R"] >= 12) & (t["R"] < 18); o["y"] = [float(np.median(t["pos"][m & (t["phi"] < 0), 1])), float(np.median(t["pos"][m & (t["phi"] >= 0), 1]))]; o["n"] = [[int(((t["R"] >= a_) & (t["R"] < b_) & s).sum()) for a_, b_ in ((8, 11), (12, 18))] for s in (t["phi"] < 0, t["phi"] >= 0)]; return kind, nm, o
VR = {"as frozen, no clipping": dict(clip=False, de=0.), "repaired weight": dict(rw=True, de=0.), "repaired weight, 6 % distance errors": dict(rw=True, de=.06)}
J = [("mock", (n, v, i), dict(V=v, seeds=range(5 * i, 5 * i + 5), **kw)) for n, kw in VR.items() for v in (230., 255.) for i in range(4 if "6 %" in n else 2)]
J += [("sun", n, dict(rw=True, **kw)) for n, kw in {"base": {}, "distances x 0.96": dict(k=.96), "distances x 1.04": dict(k=1.04), "R0 7.946": dict(f=(7.946, vs(7.946))), "R0 8.275": dict(f=(8.275, vs(8.275))), "azimuth < 45": dict(az=45), "R 6-11": dict(hi=11), "R 11-18": dict(lo=11)}.items()]
J += [("ceph", "frozen", {}), ("ceph", "repaired", dict(rw=True))]
with get_context("fork").Pool(5) as p: RES = {(k, n): v for k, n, v in p.imap_unordered(job, J, chunksize=1)}
P_ = {}; MJ = json.load(open(os.path.join(HERE_, "sun1.json"))); say("SUN1 KA2 DIAGNOSIS (POST HOC). kappa = 1/2, 5.41, L* FITTED; footings never pooled.\n\n== mocks: returned minus planted solar speed (km/s) ==")
for n in VR:
    for v in (230., 255.): m = np.concatenate([RES[k] for k in RES if k[0] == "mock" and k[1][0] == n and k[1][1] == v]); e = m.std() / math.sqrt(len(m)); P_[f"{n} {v:.0f}"] = (m.mean() - v, e, len(m)); say(f"  {n:<38} planted {v:.0f}: {m.mean() - v:+.2f} +- {e:.2f} ({len(m)} mocks){'  within 2 sigma' if abs(m.mean() - v) < 2 * e else '  NOT within 2 sigma'}")
say("\n== the real Cepheids with the repaired weight =="); s0 = RES["sun", "base"]; br = [n for k, n in RES if k == "sun" and n != "base"]; sy = max(abs(RES["sun", n]["V"] - s0["V"]) for n in br); st = math.hypot(s0["jk"], sy); P_["S2 repaired"] = dict(V=s0["V"], jk=s0["jk"], sy=sy, all={n: RES["sun", n]["V"] for n in br})
say(f"  Sun {s0['V']:.1f} +- {s0['jk']:.1f} (stat) +- {sy:.1f} (syst), inward {s0['U']:.1f}; frozen fit {MJ['S2']['V']:.1f} +- {MJ['S2']['jk']:.1f} +- {MJ['S2']['sy']:.1f}. Brackets: " + ", ".join(f"{n} {RES['sun', n]['V']:.1f}" for n in br))
for f in FT: pu = (s0["V"] - MJ[f"S1 {f} 2"]["need"]) / st; P_[f"own {f}"] = pu; say(f"  [{f}] needed {MJ[f'S1 {f} 2']['need']:.1f}: {pu:+.1f} sigma, " + ("AGAINST" if abs(pu) >= 3 else ("ALLOWED" if abs(pu) <= 2 else "WEAK")))
a_, b_ = RES["ceph", "frozen"], RES["ceph", "repaired"]
for f in FT:
    x = [exc(o["all"], 8.122, f, 2, z) for o in (a_, b_) for z in ("OUT", "IN")]; P_[f"curve {f}"] = x; say(f"  [{f}] excess outside / inside: frozen {x[0]:+.2f} / {x[1]:+.2f}, repaired {x[2]:+.2f} / {x[3]:+.2f}; D {x[0] - x[1]:+.2f} -> {x[2] - x[3]:+.2f}")
say("  speeds, repaired minus frozen, by radius: " + " ".join(f"{q[1] - r[1]:+.2f}" for q, r in zip(b_["all"], a_["all"])))
say("\n== the two sides of the anticentre (frozen weights) ==")
for k, nm in ((0, "neg"), (1, "pos")):
    say(f"  azimuth {'below' if k == 0 else 'above'} zero (median y {a_['y'][k]:+.1f} kpc, {'l < 180' if a_['y'][k] > 0 else 'l > 180'}), N inside / outside {a_['n'][k][0]} / {a_['n'][k][1]}: " + "; ".join(f"{f} inside {exc(a_[nm], 8.122, f, 2, 'IN'):+.1f}, outside {exc(a_[nm], 8.122, f):+.1f}" for f in FT)); P_[f"side {nm}"] = {f: [exc(a_[nm], 8.122, f, 2, z) for z in ("IN", "OUT")] for f in FT}
say(f"\n{time.time() - t0:.0f} s"); json.dump(P_, open(os.path.join(HERE_, "sun1_ka2.json"), "w"), indent=1, default=float); open(os.path.join(HERE_, "sun1_ka2.out"), "w").write("\n".join(LOG) + "\n")
