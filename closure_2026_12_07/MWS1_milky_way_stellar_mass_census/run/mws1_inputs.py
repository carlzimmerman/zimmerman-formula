#!/usr/bin/env python3
"""MWS1 inputs (no grade): McMillan 2017's local stellar surface density in the record's own density functions, and the
s value of each frozen census. Writes run/mws1_inputs.json."""
import os, io, contextlib, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
SRC = os.path.join(ROOT, "campaign_fresh_gravity", "CFG532_mw_gaia_rotation_curves", "cfg532_mw_curves.py")
src = open(SRC).read(); head = src.split("\n# ------------------------------------------------------------------ controls\n")[0]
L = "CR, CV, CE = parse_compilation(REVIEW_TEX)"; assert head.count(L) == 1
head = head.replace(L, "CR, CV, CE = np.array([10.0, 20.0]), np.array([220.0, 200.0]), np.array([5.0, 5.0])")
N5 = {"__file__": SRC}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(head, "cfg532_head", "exec"), N5)
N4 = N5["ns"]["ns"]; rho_st = N4["rho_stars_only"]; R0 = N5["ns"]["R0"]
z = np.linspace(0, 5.0, 50001)
def sig(R): return 2 * np.trapz(rho_st(np.full_like(z, R), z), z) / 1e6     # Msun/kpc^3 * kpc -> Msun/pc^2
Rg = np.linspace(0.0, 60.0, 6001)[1:]
Mst = float(np.trapz(2 * math.pi * Rg * np.array([sig(r) * 1e6 for r in Rg]), Rg))
S0 = sig(R0)
MCM = 5.43e10
out = dict(R0_model=R0, Sigma_star_R0_McMillan_in_record=S0, M_star_grid_McMillan=Mst)
# census N1: Lian+2025 total (2508.13665), syst and stoch in quadrature
m1 = 2.607e10; e1 = math.hypot(0.353e10, 0.148e10)
# census N2: components, all star counts: McKee+2015 Sigma*(R0) 33.4 +- 3; Licquia & Newman 2016 R_d 2.64 +- 0.13; Valenti+2016 bulge 2.0 +- 0.3
S_, eS, Rd, eRd, Rsun = 33.4, 3.0, 2.64, 0.13, 8.2
Md = 2 * math.pi * S_ * 1e6 * math.exp(Rsun / Rd) * Rd ** 2
eMd = Md * math.hypot(eS / S_, (2 - Rsun / Rd) * eRd / Rd)
m2 = Md + 2.0e10; e2 = math.hypot(eMd, 0.3e10)
# census N3: local anchor: s = Sigma*(R0) counted / McMillan's Sigma*(R0) in the record's model; McKee+2015
s3 = 33.4 / S0; es3 = 3.0 / S0
out["census"] = {
 "N1_Lian2025_total": dict(M=m1, err=e1, s=m1 / MCM, s_err=e1 / MCM, source="arXiv:2508.13665, Kroupa, R0 8.2"),
 "N2_components": dict(M=m2, err=e2, s=m2 / MCM, s_err=e2 / MCM, disc=Md, disc_err=eMd, bulge=2.0e10,
                       source="McKee+2015 1509.05334 Sigma* 33.4+-3; Licquia&Newman 2016 1607.05281 R_d 2.64+-0.13; Valenti+2016 1510.07425 bulge 2.0+-0.3; single exponential, R0 8.2"),
 "N3_local_anchor": dict(M=s3 * MCM, err=es3 * MCM, s=s3, s_err=es3, source="McKee+2015 Sigma* 33.4+-3 over McMillan's Sigma*(R0) in the record's density"),
}
json.dump(out, open(os.path.join(HERE, "mws1_inputs.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
