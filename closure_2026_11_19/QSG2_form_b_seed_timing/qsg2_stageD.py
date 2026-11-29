#!/usr/bin/env python3
"""QSG2 stage D (reported bracket, never a gate): does the law change feeding? Bondi radius vs r_M = sqrt(G M/a0);
the law's boost of gravity against radiation (Eddington) by radius; Shu inflow of the law's isothermal arrangement
(sigma^2 = (1/2) sqrt(G M_b a0), PD1's P7) vs an NFW halo of the same total mass at z 7-15.
kappa = 1/2 FITTED; not theory closed. Adopts nothing.  Usage: nice -n 15 python3 qsg2_stageD.py"""
import json, math
import qsg2_lib as L
import a0kit

log = L.Log(L.HERE / "qsg2_stageD.out"); log(f"QSG2 stage D (reported, not graded). {L.NOTE}")
YR = 3.15576e7; KMS = 1e3
res = {"note": L.NOTE}
for foot in ("canonical", "alt"):
    a0 = L.A0[foot]; c = L.cosmo(foot); R = c["oc"] / c["ob"]; h = c["h"]; Om = (c["ob"] + c["oc"]) / h ** 2; OL = 1 - Om
    out = {"a0": a0, "R": R, "bondi": [], "eddington_boost": {}, "inflow": []}
    log(f"-- {foot}: a0 {a0:.4e} m/s^2, R = omega_d/omega_b {R:.3f}")
    for M in (1e2, 1e4, 1e5, 10 ** 7.3):
        GM = L.G * M * L.MSUN; rM = math.sqrt(GM / a0)
        for T in (2e3, 1e4):
            cs2 = L.KB * T / (L.MU_GAS * L.MP); rB = GM / cs2
            row = dict(M_BH=M, T=T, c_s_kms=math.sqrt(cs2) / KMS, r_B_pc=rB / L.MPC * 1e6, r_M_pc=rM / L.MPC * 1e6,
                       rB_over_rM=rB / rM, gN_at_rB_over_a0=(rM / rB) ** 2, nu_at_rB=float(a0kit.nu((rM / rB) ** 2)))
            out["bondi"].append(row)
            log(f"  Bondi M_BH {M:.2e} T {T:.0e} K: r_B {row['r_B_pc']:.3g} pc, r_M {row['r_M_pc']:.3g} pc, r_B/r_M {row['rB_over_rM']:.3g}, "
                f"g_N(r_B)/a0 {row['gN_at_rB_over_a0']:.3g}, nu(r_B) {row['nu_at_rB']:.3f}")
    for x in (0.1, 1.0, 10.0):
        out["eddington_boost"][str(x)] = float(a0kit.nu(1 / x ** 2))
    log(f"  law boost nu (a0kit kernel) at r = 0.1 / 1 / 10 r_M: " + " / ".join(f"{v:.3f}" for v in out["eddington_boost"].values())
        + "  (gas there can be held against nu x L_Edd; inside r_M the limit is Newtonian to within nu)")
    for z in (7.0, 10.0, 15.0):
        for Mt in (1e8, 1e9, 1e10, 1e11):
            Mb = Mt / (1 + R)
            s_law = math.sqrt(0.5 * math.sqrt(L.G * Mb * L.MSUN * a0))
            r = L.r_vir_phys_kpc(Mt, z, h, Om, OL) * L.MPC / 1e3
            Vv = math.sqrt(L.G * Mt * L.MSUN / r); cc = 4.0
            Vmax = Vv * math.sqrt(0.2162 * cc / (math.log(1 + cc) - cc / (1 + cc)))
            s_nfw = Vmax / math.sqrt(2)
            md_law = 0.975 * s_law ** 3 / L.G / L.MSUN * YR; md_nfw = 0.975 * s_nfw ** 3 / L.G / L.MSUN * YR
            row = dict(z=z, M_tot=Mt, M_b=Mb, sigma_law_kms=s_law / KMS, sigma_nfw_kms=s_nfw / KMS,
                       Mdot_law_Msun_yr=md_law, Mdot_nfw_Msun_yr=md_nfw, ratio=md_law / md_nfw)
            out["inflow"].append(row)
            log(f"  inflow z {z:g} M_tot {Mt:.0e}: sigma law {row['sigma_law_kms']:.1f} km/s vs NFW {row['sigma_nfw_kms']:.1f}; "
                f"Mdot law {md_law:.3g} vs NFW {md_nfw:.3g} Msun/yr, ratio {md_law / md_nfw:.3f}")
    out["Mdot_Edd_Msun_yr"] = {f"{M:.2e}": M / (L.T_E * 1e6) for M in (1e5, 10 ** 7.3)}
    log(f"  Eddington growth rate M/t_E: 1e5 -> {1e5 / (L.T_E * 1e6):.2e}, 10^7.3 -> {10 ** 7.3 / (L.T_E * 1e6):.2e} Msun/yr")
    res[foot] = out
json.dump(res, open(L.HERE / "qsg2_stageD.json", "w"), indent=1)
log.close()
