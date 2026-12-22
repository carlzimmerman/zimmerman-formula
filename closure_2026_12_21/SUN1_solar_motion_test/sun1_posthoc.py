#!/usr/bin/env python3
"""SUN1, after the frozen run (POST HOC, grades nothing): why KA2 fails; honest errors for the shape and for the needed speed; the best-case fit without the giants.
  python3 -B sun1_posthoc.py CEP.csv BIAS.csv CEH1_GIANTS.npz"""
import json, math, os, sys
from multiprocessing import get_context
_h = os.path.dirname(os.path.abspath(__file__)); _s = open(os.path.join(_h, "sun1.py")).read().split("# ------------------------------------------------ jobs")[0]
for o_, n_ in (("f = 1 + .06 * g_.standard_normal()", "f = 1 + DE * g_.standard_normal()"), ("range(-60, 60, 5)", "range(-AZ, AZ, 5)"), ("np.arange(6, 18, .5)", "np.arange(RL, RH, .5)"), ("(x[1] + 60) // 12 != k", "int((x[1] + AZ) // (AZ / 5)) != k")): assert _s.count(o_) == 1, o_; _s = _s.replace(o_, n_)
DE, AZ, RL, RH = .06, 60, 6, 18; exec(compile(_s, os.path.join(_h, "sun1.py"), "exec")); HERE_ = _h
def spd(T, sel=None): return [(x["R"], cvc(x, x["R"])) for x in curve(T, sel)]
def DD(rows, f, k=2): return exc(rows, 8.122, f, k) - exc(rows, 8.122, f, k, "IN")
def job(x):
    global DE, AZ, RL, RH; kind, nm, kw = x; setf(*kw.get("f", BASE)); np.random.seed(1)
    if kind == "mock": DE = kw["de"]; t = cep_table(); return kind, nm, [mock(t, kw["V"], 7000 + 100 * int(kw["V"]) + i) for i in kw["seeds"]]
    if kind == "gsun": AZ, RL, RH = kw["az"], kw["r"][0], kw["r"][1]; return kind, nm, giant_sun()
    if kind == "ceph": return kind, nm, spd(cep_table(k=kw.get("k", 1.)))
    if kind == "jk":
        t = cep_table(); m = (t["R"] >= 8) & (t["R"] < 18); q = np.quantile(t["phi"][m], np.linspace(0, 1, 11)); c = np.clip(np.searchsorted(q, t["phi"], "right") - 1, 0, 9)
        o = {f"drop {k}": spd(t, c != k) for k in range(10)}; o.update({"one side": spd(t, t["phi"] < 0), "other side": spd(t, t["phi"] >= 0), "within 45": spd(t, abs(t["phi"]) < 45), "within 30": spd(t, abs(t["phi"]) < 30)}); return kind, nm, o
    if kind == "giants":
        gg = giants(); Q_ = [mom(gg, W(gg, *e)) for e in EDG]; gi = lambda io=IO, ii=II: [(q["R"], gv(q, ii if q["R"] < 12 else io)) for q in Q_]; o = dict(base=gi(), out=gi(io=IO + SO), inn=gi(ii=II + SI)); return kind, nm, o
BO = KC["b_out"]; J = [("mock", (v, de, i), dict(V=v, de=de, seeds=range(10 * i, 10 * i + 10))) for v in (230., 255.) for de in (0., .03) for i in range(2)]
J += [("gsun", n, dict(az=a, r=r)) for n, a, r in (("within 60", 60, (6, 18)), ("within 45", 45, (6, 18)), ("within 30", 30, (6, 18)), ("6-12 kpc", 60, (6, 12)), ("12-18 kpc", 60, (12, 18)))]
J += [("ceph", "base", {}), ("ceph", "zp+", dict(k=1 / (BO[0] + BO[2]))), ("ceph", "zp-", dict(k=1 / (BO[0] - BO[2]))), ("ceph", "k1.02", dict(k=1.02)), ("ceph", "230", dict(f=(8.122, 230.))), ("jk", "jk", {}), ("giants", "base", {}), ("giants", "230", dict(f=(8.122, 230.)))]
with get_context("fork").Pool(5) as p: RES = {(k, n): v for k, n, v in p.imap_unordered(job, J, chunksize=1)}
P_ = {}; MJ = json.load(open(os.path.join(HERE_, "sun1.json"))); say("SUN1 POST HOC. Grades nothing. kappa = 1/2, 5.41, L* FITTED; footings never pooled.")
say("\n== P1 KA2: the offset stays with smaller distance errors, so distance scatter is not its cause (cause: sun1_ka2.py) ==")
for v in (230., 255.):
    for de in (0., .03): m = np.array(RES["mock", (v, de, 0)] + RES["mock", (v, de, 1)]); P_[f"P1 {v} {de}"] = (m.mean(), m.std() / math.sqrt(20)); say(f"  Sun planted at {v:.0f}, distance errors {de:.0%}: returned {m.mean() - v:+.2f} +- {m.std() / math.sqrt(20):.2f}")
    say(f"  Sun planted at {v:.0f}, distance errors 6%: returned {MJ[f'KA2 {v}'][0] - v:+.2f} +- {MJ[f'KA2 {v}'][1] / math.sqrt(20):.2f} (frozen run)")
say("\n== P2 the shape with an honest error: ten azimuth sectors left out in turn =="); jk, b0 = RES["jk", "jk"], RES["ceph", "base"]
for f in FT:
    d = np.array([DD(jk[f"drop {k}"], f) for k in range(10)]); e = math.sqrt(.9 * np.sum((d - d.mean()) ** 2)); z_ = .5 * abs(DD(RES["ceph", "zp+"], f) - DD(RES["ceph", "zp-"], f)); et = math.hypot(e, z_); D0 = DD(b0, f); P_[f"P2 {f}"] = dict(D=D0, jk=e, zp=z_, sig=D0 / et, sub={n: DD(jk[n], f) for n in ("one side", "other side", "within 45", "within 30")})
    say(f"  [{f}] Cepheids D = {D0:+.1f} +- {e:.1f} (sectors) +- {z_:.1f} (zero point): {D0 / et:.1f} sigma. By part: " + ", ".join(f"{n} {DD(jk[n], f):+.1f}" for n in ("one side", "other side", "within 45", "within 30")))
    say(f"      with the baryon scale from 0.895 to 1.105: Cepheids " + " ".join(f"{DD(b0, f, k):+.1f}" for k in range(5)) + "; giants " + " ".join(f"{DD(RES['giants', 'base']['base'], f, k):+.1f}" for k in range(5)))
say("  zero point pair, canonical, inside / outside: " + "; ".join(f"{n} {exc(RES['ceph', n], 8.122, 'canonical', 2, 'IN'):+.1f} / {exc(RES['ceph', n], 8.122, 'canonical'):+.1f}" for n in ("zp+", "zp-")))
say("\n== P3 the needed speed with the error on the excess itself folded in =="); w = {k: 1 / v ** 2 for k, v in SG.items()}; g0, g3 = RES["giants", "base"], RES["giants", "230"]; rs = {"ceph": np.mean([(a_[1] - b_[1]) / 15.6 for a_, b_ in zip(b0[4:], RES["ceph", "230"][4:])]), "giants": np.mean([(a_[1] - b_[1]) / 15.6 for a_, b_ in zip(g0["base"][4:], g3["base"][4:])])}; ra = sum(w[t] * rs[t] for t in w) / sum(w.values()); en = 1 / math.sqrt(sum(w.values())) / ra
SRC = {"GRAVITY 2021": (vs(8.275), math.hypot(K4 * MU * math.hypot(.009, .033), K4 * .008 * 8.275)), "GRAVITY 2019": (vs(8.178), math.hypot(K4 * MU * math.hypot(.013, .022), K4 * .008 * 8.178)), "Keck": (vs(7.946), math.hypot(K4 * MU * math.hypot(.050, .032), K4 * .008 * 7.946)), "masers": (247., 4.)}
for f in FT: vn = MJ[f"S1 {f} 2"]["need"]; q = {n: (v - vn) / math.hypot(s, en) for n, (v, s) in SRC.items()}; P_[f"P3 {f}"] = dict(need=vn, err=en, pulls=q); say(f"  [{f}] s = 1: needs {vn:.1f} +- {en:.1f} km/s. Pulls: " + ", ".join(f"{n} {v:+.1f}" for n, v in q.items()))
say("\n== P4 best case for form B again: Cepheids alone, and with the giants' density length free inside its error =="); sg = S.sg; ce = b0; gi = g0["base"]; se = [x["e"] for x in curve(cep_table(), nb=100)]
for nm, ng in (("Cepheids alone", 0), ("both, giants' lengths free", 9)):
    Rs = np.array([x[0] for x in ce] + [x[0] for x in gi][:ng]); Vv = np.array([x[1] for x in ce] + [x[1] for x in gi][:ng]); n = len(Rs); col = lambda a, b, s: [(x[1] - y[1]) / s for x, y in zip(a, b)]; zg = [0.] * ng; er = np.hypot(3., np.array(se + [.5] * ng)); C_ = [np.array(col(ce, RES["ceph", "230"], 15.6) + col(gi, g3["base"], 15.6)[:ng]), np.array(col(RES["ceph", "k1.02"], ce, .02) + zg), np.array([0.] * 9 + col(g0["out"], gi, 1.)[:ng]), np.array([0.] * 9 + col(g0["inn"], gi, 1.)[:ng])]
    for f in FT:
        Mo = S.curve("RMv", f, Rs)
        for free in (True, False):
            best = None
            for i, s_ in enumerate(sg):
                A = np.stack([C_[0] / er if free else 0 * er] + [c / er for c in C_[1:]], 1); A = np.vstack([A, np.diag([1e-9, 1 / .07, 1., 1.])]); y = np.append((Mo[i] - Vv) / er, [0] * 4); p_, *_ = np.linalg.lstsq(A, y, rcond=None); c2 = float(np.sum((y - A @ p_) ** 2)); best = (c2, s_, p_) if best is None or c2 < best[0] else best
            c2, s_, p_ = best; P_[f"P4 {nm} {f} {'free' if free else 'fixed'}"] = (c2, n, s_, 245.6 + p_[0], 1 + p_[1]); say(f"  {nm} [{f}] Sun {'free' if free else 'held'}: chi2 {c2:.1f} for {n} bins, s {s_:.3f}, Sun {245.6 + p_[0]:.1f}, Cepheid distances x {1 + p_[1]:.3f}")
for f in FT:
    Rs = np.array([x[0] for x in ce]); Vv = np.array([x[1] for x in ce]); a1, a2 = np.array(col(ce, RES["ceph", "230"], 15.6)), np.array(col(RES["ceph", "k1.02"], ce, .02)); Mo = S.curve("RMv", f, Rs)
    def cmin(fl):
        er = np.hypot(fl, np.array(se)); A = np.vstack([np.stack([a1 / er, a2 / er], 1), [0, 1 / .07]]); return min(float(np.sum((lambda y: y - A @ np.linalg.lstsq(A, y, rcond=None)[0])(np.append((Mo[i] - Vv) / er, 0)) ** 2)) for i in range(0, len(sg), 5))
    fl = next(x for x in np.arange(3, 20, .25) if cmin(x) <= 6); P_[f"P4 floor {f}"] = float(fl); say(f"  [{f}] Cepheids alone, everything free: an acceptable fit (chi2 of 6 for 6) needs {fl:.1f} km/s of streaming in every bin")
say("\n== P5 the giants' own solar speed, by part of the sky (information) ==")
for n in ("within 60", "within 45", "within 30", "6-12 kpc", "12-18 kpc"): x = RES["gsun", n]; P_[f"P5 {n}"] = x; say(f"  {n:<10} {x['V']:.1f} +- {x['jk']:.1f}, inward {x['U']:.1f}  ({x['cells']} cells)")
say("\n== P6 what a slower Sun does inside (excess at 8-11 kpc, Cepheids / giants) ==")
for f in FT: a_ = [exc(o, 8.122, f, 2, "IN") for o in (b0, gi, RES["ceph", "230"], g3["base"])]; t_ = (245.6 - MJ[f"S1 {f} 2"]["need"]) / 15.6; P_[f"P6 {f}"] = [a_[0] + t_ * (a_[2] - a_[0]), a_[1] + t_ * (a_[3] - a_[1])]; say(f"  [{f}] now {a_[0]:+.1f} / {a_[1]:+.1f}; with the Sun at the needed {MJ[f'S1 {f} 2']['need']:.0f} km/s: {P_[f'P6 {f}'][0]:+.1f} / {P_[f'P6 {f}'][1]:+.1f}")
say("\n== P7 form B's own kernel, g^2/(a0 + g) = g_N, in place of the sealed curve's 1/(1 - exp(-sqrt y)) (Newtonian field read back from the sealed curve; approximate) ==")
from scipy.optimize import brentq
U_, A0, GN = 3.2407793e-14, dict(canonical=9.360324825027975e-11, alt=1.1312035414413022e-10), 4.30091e-6
def gn(g, a0): return brentq(lambda x: x / (1 - math.exp(-math.sqrt(x / a0))) - g, 1e-14, g)
def own(R, f):
    v = fb(f, R, 2); g = v * v / R * U_; x = gn(g, A0[f]); return math.sqrt(v * v + R * (x / 2 + math.sqrt(x * x / 4 + A0[f] * x) - g) / U_)
for f in FT:
    z = {t: [v - own(R, f) for R, v in o] for t, o in (("Cepheids", b0), ("giants", gi))}; P_[f"P7 {f}"] = {t: (float(np.mean(v[4:])), float(np.mean(v[:3]))) for t, v in z.items()}
    say(f"  [{f}] curve rises by {np.mean([own(R, f) - fb(f, R, 2) for R, _ in b0[:3]]):.1f} inside and {np.mean([own(R, f) - fb(f, R, 2) for R, _ in b0[4:]]):.1f} outside; " + "; ".join(f"{t} outside {np.mean(v[4:]):+.1f}, inside {np.mean(v[:3]):+.1f}, D {np.mean(v[4:]) - np.mean(v[:3]):+.1f}" for t, v in z.items()))
say("\n== P8 the extra mass that would do it (sphere-equivalent, rough; mean of the two tracers) ==")
S0H = 10.0 / math.exp(-4 / 8.122 - 8.122 / 7); hi = lambda R: S0H * math.exp(-4 / R - R / 7); st_ = lambda R: 896 * math.exp(-R / 2.5) + 183 * math.exp(-R / 3.02); say("  sealed model, surface density at 12 / 15 / 17 kpc: gas " + " / ".join(f"{hi(R):.1f}" for R in (12, 15, 17)) + ", stars " + " / ".join(f"{st_(R):.1f}" for R in (12, 15, 17)) + " Msun/pc2")
for f in FT:
    R_m = np.array([x[0] for x in b0]); vm = np.array([(w["ceph"] * c[1] + w["giants"] * g[1]) / sum(w.values()) for c, g in zip(b0, gi)]); dM = np.array([(gn(v * v / R * U_, A0[f]) - gn(fb(f, R, 2) ** 2 / R * U_, A0[f])) / U_ * R * R / GN / 1e10 for R, v in zip(R_m, vm)]); sg_ = (dM[-1] - dM[:3].mean()) * 1e10 / (math.pi * (R_m[-1] ** 2 - 11 ** 2) * 1e6); P_[f"P8 {f}"] = dict(R=R_m.tolist(), dM=dM.tolist(), sigma=sg_)
    say(f"  [{f}] extra mass inside R (1e10 Msun): " + ", ".join(f"{R:.1f} kpc {m:+.2f}" for R, m in zip(R_m, dM)) + f"; spread over 11 to {R_m[-1]:.0f} kpc that is {sg_:.0f} Msun/pc2 on top of the model")
say(f"\n{time.time() - t0:.0f} s"); json.dump(P_, open(os.path.join(HERE_, "sun1_posthoc.json"), "w"), indent=1, default=float); open(os.path.join(HERE_, "sun1_posthoc.out"), "w").write("\n".join(LOG) + "\n")
