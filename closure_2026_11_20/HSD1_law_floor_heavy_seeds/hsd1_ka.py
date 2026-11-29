"""HSD1 known answers KA1-KA5 (FROZEN_CRITERIA.md). kappa = 1/2 FITTED; not theory closed. Adopts nothing.
Usage: nice -n 15 python3 -B hsd1_ka.py"""
import json, math
import numpy as np
import hsd1_lib as L

log = L.Log(L.HERE / f"hsd1_ka{L.SUF}.out")
log(f"HSD1 known answers. {L.NOTE}")
out = {"note": L.NOTE}

# KA1: CFG878's isothermal sphere (its own constants and nu_e), sigma 7.53, rho0 0.01 / 0.1 Msun/pc^3
G8, Ms8, PC8 = 6.674e-11, 1.989e30, 3.0857e16
A08 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
nue = lambda y: 1.0 / (-math.expm1(-math.sqrt(max(y, 1e-30))))
deep8 = lambda s, a0: 81 * (s * 1e3) ** 4 / (4 * G8 * a0) / Ms8


def sphere(sig, rho0, a0, rmax_pc=3e5):
    s2 = (sig * 1e3) ** 2; rho = rho0 * Ms8 / PC8 ** 3; lnr, dl = math.log(1e-3 * PC8), 1e-3; r = math.exp(lnr)
    M = 4 / 3 * math.pi * r ** 3 * rho
    def d(lr, rho_, M_):
        rr = math.exp(lr); gN = G8 * M_ / rr ** 2; g = gN * nue(gN / a0); return (-rho_ * g * rr / s2, 4 * math.pi * rr ** 3 * rho_)
    while r < rmax_pc * PC8 and rho > 1e-14 * rho0 * Ms8 / PC8 ** 3:
        k1 = d(lnr, rho, M); k2 = d(lnr + dl / 2, rho + dl / 2 * k1[0], M + dl / 2 * k1[1])
        rho += dl * k2[0]; M += dl * k2[1]; lnr += dl; r = math.exp(lnr)
    return M / Ms8


ref = json.load(open(L.REPO / "campaign_fresh_gravity" / "CFG878_fragment_mass" / "cfg878_results.json"))["A"]
ka1 = {}
for foot in ("canonical", "alt"):
    for rho0 in (0.01, 0.1):
        f = sphere(7.53, rho0, A08[foot]) / deep8(7.53, A08[foot])
        fr = ref[f"{foot}|7.53"][str(rho0)]
        ka1[f"{foot}|{rho0}"] = dict(f=f, f_cfg878=fr, rel=abs(f / fr - 1))
dm = deep8(7.53, A08["canonical"])
ka1_pass = all(v["rel"] <= 2e-3 for v in ka1.values()) and abs(dm / 5.240e6 - 1) < 1e-3
out["KA1"] = dict(rows=ka1, deep_M_canonical=dm, pass_=ka1_pass)
log(f"KA1 CFG878 sphere sigma 7.53: " + "; ".join(f"{k} f {v['f']:.4f} vs {v['f_cfg878']:.4f}" for k, v in ka1.items())
    + f"; deep M {dm:.4e} (5.240e6) -> {'PASS' if ka1_pass else 'FAIL'}")
for foot in ("canonical", "alt"):
    a0 = L.A0F[foot]
    log(f"  a0kit {foot} a0 {a0:.5e}: M_L(sigma 7.53) = {81 * (7.53e3) ** 4 / (4 * L.G * a0) / L.MSUN:.4e} Msun")

# KA2: Newtonian limit and deep limit of the virial fragment scale
ka2 = {}
for T in (8000.0, 1e4, 300.0):
    for n in (1.0, 100.0, 1e4):
        rho = n * 1e6 * L.MH / L.XH
        mN = L.M_min(rho, T, "a", 1e-30, "a0kit"); mJ = L.M_jeans_vir(rho, T)
        ka2[f"newton|T{T:.0f}|n{n:g}"] = abs(mN / mJ - 1)
for foot in ("canonical", "alt"):
    a0 = L.A0F[foot]
    for T in (8000.0, 300.0):
        ML = L.M_L(T, a0); rc = L.rho_cross(ML, a0)
        md = L.M_min(1e-8 * rc, T, "a", a0, "a0kit")
        ka2[f"deep|{foot}|T{T:.0f}"] = abs(md / ML - 1)
        mjx = L.M_jeans_vir(rc, T) / ML
        out.setdefault("identity_MJvir_at_rho_cross_over_ML", {})[f"{foot}|T{T:.0f}"] = mjx
ka2_pass = all(v <= (1e-4 if k.startswith("newton") else 2e-2) for k, v in ka2.items())
out["KA2"] = dict(rel=ka2, pass_=ka2_pass)
log(f"KA2 Newtonian limit max rel {max(v for k, v in ka2.items() if k.startswith('newton')):.2e}; deep limit max rel "
    f"{max(v for k, v in ka2.items() if k.startswith('deep')):.2e} -> {'PASS' if ka2_pass else 'FAIL'}")
log(f"  identity (reported): M_J,vir(rho_cross(M_L)) / M_L = {list(out['identity_MJvir_at_rho_cross_over_ML'].values())[0]:.4f} "
    f"(analytic 5^1.5 x 3/sqrt2 / 20.25 = {5**1.5*3/math.sqrt(2)/20.25:.4f}); the self-consistent M = M_J,vir(rho_cross(M)) "
    f"= 25 sigma^4/(G a0) = {25/20.25:.4f} M_L (the pre-seal hand number)")

# KA3: QSG2's Salpeter e-fold time
ka3_pass = abs(L.Q.T_E / 50.05 - 1) <= 5e-4
out["KA3"] = dict(t_E_Myr=L.Q.T_E, pass_=ka3_pass)
log(f"KA3 t_E = {L.Q.T_E:.3f} Myr (50.05) -> {'PASS' if ka3_pass else 'FAIL'}")

# KA4: NFW normalisation, chi_N, T_vir at the Newtonian threshold
ka4 = {}
for cosmo in ("canonical", "lcdm"):
    for z in (10.0, 20.0):
        M = L.M_atom(z, cosmo, "N", 1.0, "a0kit")
        h = L.Halo(M, z, cosmo)
        ka4[f"{cosmo}|z{z:g}"] = dict(Md_rel=abs(float(h.Md_enc(np.array([h.rvir]))[0]) / h.Md - 1),
                                     chiN=L.chi(h, "N", L.A0F["canonical"], "a0kit"), Tvir_rel=abs(h.Tvir_N / 1e4 - 1),
                                     M_atom=M)
ka4_pass = all(v["Md_rel"] <= 1e-6 and abs(v["chiN"] - 1) <= 1e-12 and v["Tvir_rel"] <= 1e-6 for v in ka4.values())
out["KA4"] = dict(rows=ka4, pass_=ka4_pass)
log(f"KA4 NFW / chi_N / T_vir: " + "; ".join(f"{k} M_atom {v['M_atom']:.3e}" for k, v in ka4.items()) + f" -> {'PASS' if ka4_pass else 'FAIL'}")

# KA5: chemistry, x_e frozen, no cooling: x_H2 linear at the analytic rate
nH, xe, T, t = 100.0, 1e-3, 8000.0, 3.15576e13
r = L.chem(nH, 15.0, xe, t, T0=T, xh20=0.0, freeze=True, thresholds=(1.0,))
k1, k2, kmn, aB, kci = L.rates(T)
ana = k1 * xe * nH * k2 / (k2 + kmn * xe) * t
ka5_rel = abs(r["xh2_end"] / ana - 1)
ka5_pass = ka5_rel <= 1e-2
out["KA5"] = dict(xh2=r["xh2_end"], analytic=ana, rel=ka5_rel, pass_=ka5_pass)
log(f"KA5 x_H2(1 Myr, n 100, x_e 1e-3 frozen) {r['xh2_end']:.4e} vs {ana:.4e} (rel {ka5_rel:.1e}) -> {'PASS' if ka5_pass else 'FAIL'}")

out["all_pass"] = bool(ka1_pass and ka2_pass and ka3_pass and ka4_pass and ka5_pass)
log(f"ALL KA: {'PASS' if out['all_pass'] else 'FAIL'}")
json.dump(out, open(L.HERE / f"hsd1_ka{L.SUF}.json", "w"), indent=1, default=float)
log.close()
