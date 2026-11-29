#!/usr/bin/env python3
"""QSG2 known answers KA2-KA4 (+ reported age check). KA1 lives in stage A (ratio) and stage BC (z_first).
kappa = 1/2 FITTED; not theory closed. Adopts nothing.  Usage: nice -n 15 python3 qsg2_ka.py"""
import json, math
import numpy as np
from scipy.integrate import quad
import qsg2_lib as L

log = L.Log(L.HERE / "qsg2_ka.out"); log(f"QSG2 KA. {L.NOTE}")
res = {"note": L.NOTE}

# ---- KA2: Sheth-Tormen vs colossus at z = 10
from colossus.cosmology import cosmology
from colossus.lss import mass_function, peaks
cc = cosmology.setCosmology("planck18")
z = 10.0
Mh = np.logspace(6, 11, 11)                                   # Msun/h
lnk = np.linspace(math.log(1e-5), math.log(1e4), 6000); kh = np.exp(lnk)
Pk = cc.matterPowerSpectrum(kh, z)
rho = cc.rho_m(0.0) * 1e9                                      # (Msun/h) / (Mpc/h)^3
Mf = np.exp(np.linspace(math.log(Mh[0]) - 0.5, math.log(Mh[-1]) + 0.5, 400))
R = (3 * Mf / (4 * math.pi * rho)) ** (1 / 3)
dl = np.gradient(lnk)
s_my = np.sqrt(((Pk * kh ** 3 / (2 * math.pi ** 2) * dl)[None, :] * L.W_th(np.outer(R, kh)) ** 2).sum(axis=1))
dls = np.gradient(np.log(s_my), np.log(Mf))
dn_my_f = rho / Mf * L.st_f(s_my) * np.abs(dls)
s_my_at = np.exp(np.interp(np.log(Mh), np.log(Mf), np.log(s_my)))
dn_my = np.exp(np.interp(np.log(Mh), np.log(Mf), np.log(dn_my_f)))
s_col = cc.sigma(peaks.lagrangianR(Mh), z)
dn_col = mass_function.massFunction(Mh, z, mdef="fof", model="sheth99", q_out="dndlnM")
ds = np.max(np.abs(s_my_at / s_col - 1)); dd = np.max(np.abs(dn_my / dn_col - 1))
res["KA2"] = dict(M_Msun_h=Mh.tolist(), sigma_rel_max=float(ds), dndlnM_rel_max=float(dd), pass_=bool(ds <= 0.01 and dd <= 0.01))
log(f"KA2 ST vs colossus z 10: max |sigma ratio - 1| {ds:.2e}, max |dn/dlnM ratio - 1| {dd:.2e} -> {'PASS' if res['KA2']['pass_'] else 'FAIL'}")

# ---- KA3: Salpeter time
res["KA3"] = dict(T_sal_Myr=L.T_SAL, t_E_Myr=L.T_E, target=50.08, rel=abs(L.T_E / 50.08 - 1), pass_=abs(L.T_E / 50.08 - 1) <= 1e-3)
log(f"KA3 t_E(eps 0.1) = {L.T_E:.3f} Myr (T_sal {L.T_SAL:.2f}); vs 50.08: rel {res['KA3']['rel']:.1e} -> {'PASS' if res['KA3']['pass_'] else 'FAIL'}")

# ---- KA4: T_vir-mass
c = L.cosmo("canonical"); h = c["h"]; Om = (c["ob"] + c["oc"]) / h ** 2; OL = 1 - Om
inv, vir = [], []
for zz in (7.0, 10.0, 20.0, 30.0):
    for T in (2e3, 1e4):
        M = L.M_of_T(T, zz, h, Om, OL); inv.append(abs(L.T_vir(M, zz, h, Om, OL) / T - 1))
    for M in (1e6, 1e8):
        r = L.r_vir_phys_kpc(M, zz, h, Om, OL) * L.MPC / 1e3
        Td = L.MU_GAS * L.MP * L.G * M * L.MSUN / (2 * L.KB * r)
        vir.append(abs(L.T_vir(M, zz, h, Om, OL) / Td - 1))
res["KA4"] = dict(inversion_max=max(inv), bl01_vs_direct_max=max(vir), pass_=bool(max(inv) <= 1e-8 and max(vir) <= 0.01),
                  M_1e4K_z10=L.M_of_T(1e4, 10.0, h, Om, OL), M_2e3K_z20=L.M_of_T(2e3, 20.0, h, Om, OL),
                  M_2e3K_z30=L.M_of_T(2e3, 30.0, h, Om, OL), M_1e4K_z20=L.M_of_T(1e4, 20.0, h, Om, OL))
log(f"KA4 T_vir: inversion {max(inv):.1e}, BL01 vs direct virial {max(vir):.2e} -> {'PASS' if res['KA4']['pass_'] else 'FAIL'}; "
    f"M(1e4 K, z 10) {res['KA4']['M_1e4K_z10']:.3e}, M(2e3 K, z 20) {res['KA4']['M_2e3K_z20']:.3e}, M(2e3 K, z 30) {res['KA4']['M_2e3K_z30']:.3e} Msun")

# ---- reported: age at z_obs, CAMB vs direct integral
s = L.camb_spectra("canonical"); bg = L.BG("canonical")
H0 = 100e3 * h / L.MPC
t_dir = quad(lambda a: 1 / (a * H0 * math.sqrt(bg.E2(a))), 0, 1 / (1 + L.Z_OBS), epsrel=1e-10, limit=400)[0] / L.MYR
res["age_check"] = dict(t_camb=float(s["t_obs"]), t_direct=t_dir, rel=abs(float(s["t_obs"]) / t_dir - 1))
log(f"reported: t(z_obs) CAMB {float(s['t_obs']):.2f} Myr vs direct {t_dir:.2f} Myr, rel {res['age_check']['rel']:.1e}")
res["all_gates_pass"] = bool(res["KA2"]["pass_"] and res["KA3"]["pass_"] and res["KA4"]["pass_"])
json.dump(res, open(L.HERE / "qsg2_ka.json", "w"), indent=1, default=float)
log.close()
