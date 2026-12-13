#!/usr/bin/env python3
"""QW5_CLUSTER_U_DYN held-state test (FROZEN_CRITERIA.md bd27f3caa5, mechanism search; FDP1 A1's named next step).
FDP1 A1 item 4: a held state of the record's own equations (v = 0, a_c = 0) has
    rho(r) = rho_0 - (m/K)(Phi(r) - Phi_0),   K = 4 pi G, m = mu^2,
so its charge density is a constant plus a term proportional to the baryon potential.  The NORMALISED shape
C(<r)/C(<r_ta) is independent of mu (mu only rescales the amplitude).  This script computes, per cluster:
the held-state shape from the chain's own baryon potential, its C(<r_s)/C(<r_s..r_ta) against the U-shape
requirement (>= 0.95 inside r_s), and the amplitude ratio M_held(<r_ta)/C_rec at the record's mu = 198/Mpc
(with the mu that would match the amplitude, for information).
  python3 -I -B u_dyn_held.py
Writes u_dyn_held.json / u_dyn_held.out.  Read-only on the record; no other lane's file is written.
Information only; adopts nothing; changes no gate word.  kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json, math, os, resource, sys, time
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
A5 = os.path.join(REPO, "closure_2026_12_10", "FXG13_g13a_fix", "A5")
T0 = time.time(); LOG = []
RES = dict(lane="QW5_CLUSTER_U_DYN", criteria="bd27f3caa5", clusters=[], checks={})
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
def save():
    RES["seconds"] = round(time.time() - T0, 1); RES["peak_rss_gb"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9
    json.dump(RES, open(os.path.join(HERE, "u_dyn_held.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "u_dyn_held.out"), "w").write("\n".join(LOG) + "\n")
P("QW5_CLUSTER_U_DYN held-state test: FDP1 A1 item 4 (rho = rho_0 - (m/K)(Phi-Phi_0)), read-only.  Adopts nothing; changes no gate word.")
TXT = open(os.path.join(A5, "fxg13a5.py")).read(); CUT = TXT.index("MUS = (3.0, 1.0, 0.3)")
NS = {"__file__": os.path.join(A5, "fxg13a5.py"), "__name__": "fxg13_a5_lib"}
exec(compile(TXT[:CUT], os.path.join(A5, "fxg13a5.py"), "exec"), NS)
chain_profiles = NS["chain_profiles"]; FEET = tuple(NS["FEET"])
G = 4.302e-9           # Mpc (km/s)^2 / Msun  (4.302e-3 pc)
MU = 198.0             # 1/Mpc, MKV1 benchmark
PR, k0 = chain_profiles()
P(f"chain profiles: {sum(len(PR[ft][g]) for ft in FEET for g in ('kids','xcop'))} clusters; K0 {k0}")
RES["checks"]["K0_chain_base"] = dict(pass_=abs(k0["canonical"] - 0.0129) <= 1e-4 and abs(k0["alt"] - 0.0129) <= 1e-4, **k0)

def phi_of(r, Mb):
    """spherical baryon potential (km/s)^2 on the grid, relative to the outermost node."""
    r = np.asarray(r, float); Mb = np.asarray(Mb, float)
    dM = np.diff(Mb)
    integrand = dM / r[1:]
    tail = np.concatenate([[0.0], np.cumsum(integrand[::-1])[::-1]])   # int_r^{rmax} dM/r'
    return -G * (Mb / r + tail)

for ft in FEET:
    for grp in ("kids", "xcop"):
        for j, p in enumerate(PR[ft][grp]):
            r = np.asarray(p["r"], float); Mb = np.asarray(p["Mb"], float)
            rta = p["rta"]; Ct = p["Ct"]; Mbt = p["Mbt"]; rM = p["rM"]; rs = min(p["rs"], rta)
            # potential on the grid and at r_s by interpolation of the mass profile
            Phi = phi_of(r, Mb)
            Phs = float(np.interp(math.log(rs), np.log(r), Phi)) if rs >= r[0] else Phi[0]
            Ph_ta = float(np.interp(math.log(rta), np.log(r), Phi))
            # held density with rho(r_ta) = 0: rho = alpha (Phi(r_ta) - Phi(r)); alpha = mu^2/(4 pi G)
            alpha = MU ** 2 / (4 * math.pi * G)
            rho = alpha * (Ph_ta - Phi)
            ins = r <= rta
            # enclosed held mass by trapezoid over the grid (4 pi r^2 rho), only inside r_ta
            rr = r[ins]; rh = rho[ins]
            Mh = np.concatenate([[0.0], np.cumsum(4 * math.pi * 0.5 * (rr[1:] ** 2 * rh[1:] + rr[:-1] ** 2 * rh[:-1]) * np.diff(rr))])
            Mt = float(Mh[-1]); Mh_s = float(np.interp(math.log(rs), np.log(rr), Mh)) if rs <= rr[-1] else Mt
            mu_fit = MU * math.sqrt(Ct / Mt) if Mt > 0 else float("nan")
            row = dict(foot=ft, grp=grp, j=j, rta_mpc=rta, rs_mpc=rs, share=Ct / Mbt,
                       C_inside_frac=(Mh_s / Mt if Mt > 0 else float("nan")), Mheld_over_Crec=(Mt / Ct if Ct > 0 else float("nan")),
                       mu_fit_per_Mpc=mu_fit, rho0_units=alpha, phi_contrast=float(Ph_ta - Phs))
            RES["clusters"].append(row)
            P(f"  {ft}|{grp}{j}: held shape C(<r_s)/C(<r_ta) = {row['C_inside_frac']:.3f} (U needs >= 0.95); "
              f"M_held(<r_ta)/C_rec at mu = 198/Mpc = {row['Mheld_over_Crec']:.3e}; mu that matches the amount = {mu_fit:.1f}/Mpc")
    save()

def med(v): v = [x for x in v if x == x]; return float(np.median(v)) if v else float("nan")
SUM = {}
for ft in FEET:
    for grp in ("kids", "xcop"):
        v = [c for c in RES["clusters"] if c["foot"] == ft and c["grp"] == grp]
        if not v: continue
        SUM[f"{grp}|{ft}"] = dict(n=len(v), C_inside_frac_med=med([c["C_inside_frac"] for c in v]), C_inside_frac_max=max([c["C_inside_frac"] for c in v]),
                                  Mheld_over_Crec_med=med([c["Mheld_over_Crec"] for c in v]), mu_fit_med=med([c["mu_fit_per_Mpc"] for c in v]))
        P(f"SUMMARY {grp}|{ft}: n {len(v)}; held shape C(<r_s)/C(<r_ta) median {SUM[f'{grp}|{ft}']['C_inside_frac_med']:.3f} (max {SUM[f'{grp}|{ft}']['C_inside_frac_max']:.3f}); "
          f"M_held/C_rec median {SUM[f'{grp}|{ft}']['Mheld_over_Crec_med']:.3e}; mu to match amount {SUM[f'{grp}|{ft}']['mu_fit_med']:.1f}/Mpc")
RES["summary"] = SUM
RES["checks"]["K7_held_shape_fails"] = dict(pass_=all(SUM[f"kids|{ft}"]["C_inside_frac_max"] < 0.95 for ft in FEET),
                                              **{ft: dict(median=SUM[f"kids|{ft}"]["C_inside_frac_med"], max=SUM[f"kids|{ft}"]["C_inside_frac_max"]) for ft in FEET},
                                              note="the held-state shape puts this fraction of its charge inside r_s; U needs >= 0.95")
RES["checks"]["K7_held_amplitude_mismatch"] = dict(pass_=all(abs(SUM[f"kids|{ft}"]["Mheld_over_Crec_med"] - 1) > 1e-3 for ft in FEET),
                                                    **{ft: SUM[f"kids|{ft}"]["Mheld_over_Crec_med"] for ft in FEET},
                                                    note="at the record's mu = 198/Mpc the held state's amount does not equal C_rec; the mu that matches it is reported")
save()
nf = sum(1 for c in RES["checks"].values() if not c["pass_"])
P(f"checks: {len(RES['checks']) - nf} pass, {nf} fail.  done [{time.time()-T0:.0f} s]")
P("Information only; adopts nothing; changes no gate word.  kappa = 1/2, 5.41 and L* FITTED.")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
save()
