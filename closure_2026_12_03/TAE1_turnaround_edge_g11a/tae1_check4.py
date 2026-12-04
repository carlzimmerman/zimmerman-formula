#!/usr/bin/env python3
"""TAE1 DEPARTURES D1 (after check 4 failed as frozen): arbitrate the two-halo projection with an exclusion hole.
Route A = KRR1's esd_2h (as CRL1 uses it); route B = TAE1's density route (cumulative mass -> cyl_from_M3 -> esd_at);
route C = a direct high-resolution projection: Sigma(R) = 2 int rho(sqrt(R^2 + l^2)) dl from the hole's edge
l0 = sqrt(max(r_ex^2 - R^2, 0)), Sigma-bar(<R) by a cumulative integral on a radial grid dense around r_ex, and
Delta Sigma = Sigma-bar - Sigma. Route C is run at two resolutions (convergence). Same xi table, bias, s_P9 and f_cnt
in all routes, so only the projection differs. Information for D1; it changes no frozen number.
  nice -n 17 python3 -I -B tae1_check4.py   -> tae1_check4.json / tae1_check4.out
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
ISOD = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection"); ISO = os.path.join(ISOD, "iso1_g11a.py")
CRLD = os.path.join(REPO, "closure_2026_12_03", "CRL1_correlated_component_g11a")
T0 = time.time(); OUT = []
def P(s=""): OUT.append(s); print(s, flush=True)
src = open(ISO).read(); cut = src.index("OLD_NB = os.path.join(")
G = {"__file__": ISO, "__name__": "iso1_lib"}; _a = sys.argv; sys.argv = [ISO]
exec(compile(src[:cut], ISO, "exec"), G); sys.argv = _a
NS = G["build"](os.path.join(ISOD, "iso1_nb_iso.npz"), np.ones(181477, bool))
FOOTS, BINS, RR = NS["FOOTS"], NS["BINS"], NS["RR"]
S8P9 = 0.8271; sP9 = {f: (S8P9 / NS["SIG8"][f]) ** 2 for f in FOOTS}
CJ = json.load(open(os.path.join(CRLD, "crl1.json"))); FC = {f: [x["f_cnt"] for x in CJ["budget"][f]] for f in FOOTS}
RF = np.geomspace(1e-5, 100.0, 8001); RFM = np.sqrt(RF[1:] * RF[:-1]); DV = 4.0 / 3.0 * math.pi * (RF[1:] ** 3 - RF[:-1] ** 3); LRF = np.log(RF)
def rho2h(f, ib, z, bias, r):
    key = (f, round(z, 3))
    if key not in NS["XI"]: NS["XI"][key] = NS["xi_tab"](f, z)
    r_c, xi = NS["XI"][key]; rho_m = NS["OM"] * NS["rhoc"](0.0) * (1 + z) ** 3
    return sP9[f] * (1 - FC[f][ib]) * bias * rho_m * np.interp(np.log(np.asarray(r, float) * (1 + z)), np.log(r_c), xi, left=xi[0], right=0.0)
def routeC(rho, rex, R_out, nl, nr):
    """direct projection; rho(r) physical Msun/Mpc^3; returns Delta Sigma in Msun/pc^2 at R_out."""
    Rg = np.unique(np.concatenate([np.geomspace(1e-4, R_out.max() * 1.001, nr),
                                   rex * np.linspace(0.9, 1.1, nr // 2), rex * (1 - np.geomspace(1e-6, 0.1, nr // 4)), R_out]))
    Rg = Rg[Rg <= R_out.max() * 1.001]; Sig = np.empty(len(Rg)); u = np.geomspace(1e-7, 1.0, nl)
    for i, R in enumerate(Rg):
        l0 = math.sqrt(max(rex * rex - R * R, 0.0)); l = np.concatenate([[l0], l0 + u * (100.0 - l0)])
        Sig[i] = 2.0 * np.trapz(rho(np.sqrt(R * R + l * l)), l)
    cumM = np.concatenate([[math.pi * Rg[0] ** 2 * Sig[0]], math.pi * Rg[0] ** 2 * Sig[0] + np.cumsum(np.pi * (Sig[1:] * Rg[1:] + Sig[:-1] * Rg[:-1]) * np.diff(Rg))])
    sbar = cumM / (math.pi * Rg ** 2); ds = (sbar - Sig) / 1e12
    return np.interp(R_out, Rg, ds)
RES = dict(lane="TAE1", part="DEPARTURES D1 arbitration of check 4", rows={})
sel = (RR >= 0.5) & (RR <= 2.7); Ro = RR[sel]
for f in FOOTS:
    comp = NS["components"]("B", f, 3, "central", "R6cX"); RES["rows"][f] = []
    for ib, (b, c) in enumerate(zip(BINS, comp)):
        rho = lambda r, f=f, ib=ib, b=b, c=c: rho2h(f, ib, b["z"], c["bias"], r)
        for rex, tag in ((c["rex"], "r_ex"), (1e-4, "none")):
            A = (sP9[f] * (1 - FC[f][ib]) * NS["esd_2h"](f, b["z"], c["bias"], rex))[sel]
            r2 = rho(RFM); cm = np.concatenate([[0.0], np.cumsum(np.where(RFM > rex, r2, 0.0) * DV)])
            B = NS["esd_at"](lambda r, cm=cm: np.interp(np.log(np.asarray(r, float)), LRF, cm, left=0.0, right=cm[-1]))[sel]
            C1 = routeC(rho, rex, Ro, 20000, 3000); C2 = routeC(rho, rex, Ro, 40000, 6000)
            pk = float(np.max(np.abs(C2))); conv = float(np.max(np.abs(C1 - C2)) / pk)
            row = dict(bin=ib + 1, exclusion=tag, r_ex=rex, R=Ro.tolist(), A_esd2h=A.tolist(), B_density=B.tolist(), C_direct=C2.tolist(), C_convergence_over_peak=conv,
                       A_vs_C_over_peak=float(np.max(np.abs(A - C2)) / pk), B_vs_C_over_peak=float(np.max(np.abs(B - C2)) / pk),
                       A_vs_C_rel=float(np.max(np.abs(A / C2 - 1))), B_vs_C_rel=float(np.max(np.abs(B / C2 - 1))))
            RES["rows"][f].append(row)
            P(f"[{f}] bin {ib + 1} exclusion {tag} ({rex:.3f} Mpc): C converged to {conv:.1e} of peak; |A - C| / peak {row['A_vs_C_over_peak']:.1e}, |B - C| / peak {row['B_vs_C_over_peak']:.1e};"
              f" per-R rel A {row['A_vs_C_rel']:.1e}, B {row['B_vs_C_rel']:.1e}  [{time.time() - T0:.0f} s]")
            P("    R " + " ".join(f"{x:.2f}" for x in Ro) + " | A " + " ".join(f"{x:+.3f}" for x in A) + " | B " + " ".join(f"{x:+.3f}" for x in B) + " | C " + " ".join(f"{x:+.3f}" for x in C2))
json.dump(RES, open(os.path.join(HERE, "tae1_check4.json"), "w"), indent=1)
open(os.path.join(HERE, "tae1_check4.out"), "w").write("\n".join(OUT) + "\n")
P(f"done [{time.time() - T0:.0f} s]")
