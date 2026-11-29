"""HSD2 known answers KA1-KA6 (FROZEN_CRITERIA.md section 5). kappa = 1/2 FITTED; not theory closed. Adopts nothing."""
import json, math, time
import numpy as np
import hsd2_lib as L

log = L.Log(L.HERE / "hsd2_ka.out")
log(L.NOTE); log("HSD2 known answers")
out = {"header": L.NOTE, "ka": {}}

# KA1
cs = math.sqrt(L.KB * 8000.0 / (L.MU_N * L.MP)); mdot = cs ** 3 / L.G / L.MSUN * L.YR
ok1 = 0.08 <= mdot <= 0.11
log(f"KA1 c_s(8000 K, mu 1.22) = {cs/1e5:.3f} km/s; c_s^3/G = {mdot:.4f} Msun/yr (IVH20 Eq 4: 0.0905) -> {'PASS' if ok1 else 'FAIL'}")
out["ka"]["KA1"] = dict(cs_kms=cs / 1e5, mdot=mdot, ok=ok1)

# KA2
ok2 = abs(L.Q.T_E - 50.054) < 0.01
log(f"KA2 QSG2 t_E = {L.Q.T_E:.4f} Myr (target 50.054) -> {'PASS' if ok2 else 'FAIL'}")
out["ka"]["KA2"] = dict(t_E=L.Q.T_E, ok=ok2)

# KA3
l1000 = L.lam_h2_low(1000.0); r = l1000 / 4.9e-25; ok3 = 1 / 1.5 <= r <= 1.5
n, T, x = 100.0, 1000.0, 1e-3
Lam = L.cool_h2(T, n, 1 - 2 * x, x)
tc = 1.5 * n * (1 + L.Y_HE) * L.KB * T / Lam / (1e6 * L.YR)
log(f"KA3 GP98 low-density H2 cooling at 1000 K = {l1000:.3e} erg cm^3/s; / WF07 4.9e-25 = {r:.3f} -> {'PASS' if ok3 else 'FAIL'}")
log(f"    H2 cooling time at n_H 100, T 1000 K, x_H2 1e-3: {tc:.3f} Myr (Lambda {Lam:.3e} erg/cm^3/s; LTE/low n_cr at 1000 K = "
    f"{L.lam_h2_lte(1000.0)/L.lam_h2_low(1000.0):.3e} cm^-3)")
out["ka"]["KA3"] = dict(lam_low_1000=l1000, ratio_WF07=r, t_cool_Myr=tc, ok=ok3)

# KA4 and KA5 on M 1e8, z 15
for foot in L.FOOTS:
    cz = L.Cos(foot); hp = cz.halo(1e8, 15.0)
    t0 = time.time()
    h = L.Halo1Z(hp); rr = h.run(0.0, stop_on_floor=False)
    Tmin = float(np.min(rr["y"][1])); ok4 = Tmin < 1000.0 and rr["reached"]
    i = int(np.argmin(rr["y"][1]))
    log(f"KA4 {foot}: M 1e8 z 15 (T_vir {hp['Tvir']:.0f} K, n_H0 {hp['nH0']:.3e}) no heat, no LW: T_min {Tmin:.0f} K at n "
        f"{math.exp(rr['y'][0][i]):.3e}, x_H2 there {rr['y'][3][i]:.2e}; reached n_end {rr['reached']} -> {'PASS' if ok4 else 'FAIL'}"
        f" ({time.time()-t0:.2f} s)")
    out["ka"][f"KA4_{foot}"] = dict(Tmin=Tmin, n_at_Tmin=math.exp(rr["y"][0][i]), ok=ok4)
    # KA5: J_crit
    def holds(J):
        return L.Halo1Z(hp, kLW=1.38e-12 * J).run(0.0, T_floor=6000.0)["ok"]
    lo, hi = -2.0, 7.0
    if holds(10 ** lo) or not holds(10 ** hi):
        Jc = None
    else:
        while hi - lo > 0.01:
            mid = 0.5 * (lo + hi)
            if holds(10 ** mid): hi = mid
            else: lo = mid
        Jc = 10 ** hi
    ok5 = Jc is not None and 30 <= Jc <= 1e5
    log(f"KA5 {foot}: J_crit (T >= 6000 K to n_end, LW only, no shielding) = {Jc if Jc is None else f'{Jc:.3e}'} J21 "
        f"(lit 30-1e5) -> {'PASS' if ok5 else 'FAIL'}")
    out["ka"][f"KA5_{foot}"] = dict(J_crit=Jc, ok=ok5)

# KA6
cz = L.Cos("canonical"); m = L.Q.M_of_T(1e4, 10.0, cz.h, cz.Om, cz.OL); ok6 = abs(m / 2.83e7 - 1) < 0.01
log(f"KA6 M(1e4 K, z 10) canonical = {m:.4e} Msun (QSG2 2.83e7) -> {'PASS' if ok6 else 'FAIL'}")
out["ka"]["KA6"] = dict(M=m, ok=ok6)
out["all_pass"] = all(v["ok"] for v in out["ka"].values())
log("ALL KA PASS" if out["all_pass"] else "KA FAILURE: lane stops for an amendment")
json.dump(out, open(L.HERE / "hsd2_ka.json", "w"), indent=1)
log.close()
