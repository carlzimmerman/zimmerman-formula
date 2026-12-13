#!/usr/bin/env python3
"""QW6_CLUSTER_FILAMENT_WHIM escape (a): prolate triaxiality + line-of-sight filament polarization.
FROZEN_CRITERIA.md committed alone as b87d93ebbd.

The model's 3D mass (baryons + the record's own cold layout, read from the chain) is mapped onto a prolate
spheroid whose ellipsoidal shells carry exactly the spherical mass:

    s(x,y,z) = sqrt((x^2+y^2)/a^2 + z^2/c^2),  a = b = q^{-1/3}, c = q^{2/3},  q = c/a >= 1,

rho_ell(x,y,z) = rho_sph(s).  The projected density along a line of sight at angle i to the major axis is
integrated exactly on the model's own grid (transverse basis e1 = (cos i,0,-sin i), e2 = (0,1,0)):

    Sigma(R; q, mu) = int rho_sph(sqrt((R cos i + u sin i)^2/a^2 + (-R sin i + u cos i)^2/c^2)) du,

and the frozen shear boost is B(R;q,mu) = Sigma/Sigma(q=1) -- an integral of the record's density, not a
multiplier.  The frozen primary reading is the Sigma-point boost; the shear-aperture reading
B_dSig = DeltaSigma_ell/DeltaSigma_sph is computed and reported beside it, because the graded amplitude is a
shear amplitude.
The outer M keys receive pred -> pred x B_band(1.42-3.0 Mpc); the inner M key at B(0.30 Mpc); the 11 KT keys
and X-COP are unchanged (a LOS projection changes the projected mass, not the 3D mass).
  python3 -I -B qw6_geom.py
Writes qw6_geom.json / qw6_geom.out in this folder only.  Read-only on the record; no network; one thread.
Information only; adopts nothing; changes no gate word.  kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json, math, os, resource, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
A5 = os.path.join(REPO, "closure_2026_12_10", "FXG13_g13a_fix", "A5")
T0 = time.time(); LOG = []
RES = dict(lane="QW6_CLUSTER_FILAMENT_WHIM", criteria="b87d93ebbd", escape="a",
           clusters=[], bands={}, grade_a={}, checks={}, notes=[])

def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)

def save():
    RES["seconds"] = round(time.time() - T0, 1)
    RES["peak_rss_gb"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9
    json.dump(RES, open(os.path.join(HERE, "qw6_geom.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "qw6_geom.out"), "w").write("\n".join(LOG) + "\n")

def chk(name, ok, **kw):
    RES["checks"][name] = dict(pass_=bool(ok), **kw)
    P(f"CHECK {name}: {'PASS' if ok else 'FAIL'} {json.dumps(kw, default=float)}")

P("QW6_CLUSTER_FILAMENT_WHIM escape (a): prolate + LOS geometry, exact projection of the record's own density.")
P("Information only; adopts nothing; changes no gate word.  kappa = 1/2, 5.41 and L* FITTED.")

# ---------------------------------------------------------------- the chain's own profiles and the base grade
TXT = open(os.path.join(A5, "fxg13a5.py")).read()
CUT = TXT.index("MUS = (3.0, 1.0, 0.3)")
_txt = TXT[:CUT].replace("    return PR, k0", "    return PR, k0, R")
assert _txt != TXT[:CUT]
NS2 = {"__file__": os.path.join(A5, "fxg13a5.py"), "__name__": "fxg13_a5_lib2"}
exec(compile(_txt, os.path.join(A5, "fxg13a5.py"), "exec"), NS2)
PR, K0, R = NS2["chain_profiles"]()
FEET = tuple(NS2["FEET"]); HH = ("h0672", "h0686")
P(f"chain profiles: canonical {len(PR['canonical']['kids'])} kids + {len(PR['canonical']['xcop'])} xcop; "
  f"alt {len(PR['alt']['kids'])} + {len(PR['alt']['xcop'])}; K0 X-COP mean {K0}")

def cells_of(R, ft):
    """base cells exactly as OTA1's cellsf (the control C1)"""
    c = R["grader"][ft]["clusters"]["cells"]; O = {}
    for h in HH:
        m = R["M_outer"][f"{ft}|{h}"]; O[h] = {k: dict(v) for k, v in c[h].items()}
        for k, A in [("G-OUT-Mall", m["all"])] + [(f"G-OUT-M{t+1}", m["terc"][t]) for t in range(3)]:
            v = O[h][k]; s = v["s"] * A / v["meas"]; v.update(meas=A, s=s, Z=(A - v["pred"]) / s)
    return O

BASE = {ft: cells_of(R, ft) for ft in FEET}
for ft in FEET:
    x = R["footings"][ft]
    RES.setdefault("base_xcop", {})[ft] = dict(mean=x["mean"], rms=x["rms"])
ref4 = {("canonical", "h0672"): 4.408134, ("canonical", "h0686"): 4.073681,
        ("alt", "h0672"): 4.407, ("alt", "h0686"): 4.070}
chk("C1_base_reproduces_ZN4", all(abs(BASE[ft][h]["G-OUT-M3"]["Z"] - v) <= 1e-3 for (ft, h), v in ref4.items()),
    **{f"{ft}|{h}": BASE[ft][h]["G-OUT-M3"]["Z"] for ft, h in ref4})
chk("C1_xcop", all(abs(R["footings"][ft]["mean"] - 0.0129) <= 1e-4 and abs(R["footings"][ft]["rms"] - 0.0750) <= 1e-4 for ft in FEET),
    **{ft: dict(mean=R["footings"][ft]["mean"], rms=R["footings"][ft]["rms"]) for ft in FEET})
KEY4 = ("G-MID-b", "G-OUT-all", "G-MID-T1")
KEYS_BASE = {}
for ft in FEET:
    bad = sorted({k for h in HH for k, v in BASE[ft][h].items() if abs(v["Z"]) > 2})
    K = {k: {h: BASE[ft][h][k]["Z"] for h in HH} for k in KEY4}
    x = R["footings"][ft]; xp = abs(x["mean"]) <= 0.05 and x["rms"] <= 0.10
    KEYS_BASE[ft] = dict(keys4=dict(K, **{"X-COP": dict(mean=x["mean"], rms=x["rms"], pass_=xp)}),
                         n15=15 - len(bad), bad=bad)
    P(f"  base {ft}: {15-len(bad)}/15 keys; G-MID-b {K['G-MID-b']['h0672']:+.2f}/{K['G-MID-b']['h0686']:+.2f}  "
      f"G-OUT-all {K['G-OUT-all']['h0672']:+.2f}/{K['G-OUT-all']['h0686']:+.2f}  "
      f"G-MID-T1 {K['G-MID-T1']['h0672']:+.2f}/{K['G-MID-T1']['h0686']:+.2f}  X-COP {x['mean']:+.4f}/{x['rms']:.4f}")
chk("C1_four_keys_hold_at_alpha0",
    all(abs(KEYS_BASE[ft]["keys4"][k][h]) <= 2 for ft in FEET for k in KEY4 for h in HH)
    and all(KEYS_BASE[ft]["keys4"]["X-COP"]["pass_"] for ft in FEET),
    **{ft: dict(n15=KEYS_BASE[ft]["n15"], bad=KEYS_BASE[ft]["bad"]) for ft in FEET})
RES["base_keys"] = KEYS_BASE

REQ = {}
for ft in FEET:
    for h in HH:
        v = BASE[ft][h]["G-OUT-M3"]
        lo, hi = (v["meas"] - 2 * v["s"]) / v["pred"], (v["meas"] + 2 * v["s"]) / v["pred"]
        REQ[f"{ft}|{h}"] = dict(Z=v["Z"], meas=v["meas"], pred=v["pred"], s=v["s"], B_req=lo, B_ceiling=hi)
P("required boost B_req = (meas - 2s)/pred:  " + ", ".join(f"{k} {v['B_req']:.4f}" for k, v in REQ.items()))
RES["B_req"] = REQ

# ---------------------------------------------------------------- the density and the exact projection
def density(r, Mb, Nr, rta):
    """total (baryon + cold) density on the chain's own grid, Msun/Mpc^3, zero outside r_ta."""
    r = np.asarray(r, float); M = np.asarray(Mb, float) + np.asarray(Nr, float)
    ins = r <= rta * (1 + 1e-12)
    r, M = r[ins], M[ins]
    rho = np.zeros_like(r)
    rho[1:-1] = (M[2:] - M[:-2]) / ((4 * math.pi / 3) * (r[2:] ** 3 - r[:-2] ** 3))
    rho[0] = M[1] / ((4 * math.pi / 3) * r[1] ** 3)
    rho[-1] = max((M[-1] - M[-2]) / ((4 * math.pi / 3) * (r[-1] ** 3 - r[-2] ** 3)), 1e-30)
    keep = rho > 0
    return r[keep], rho[keep]

def sigma_sph(Rp, r, rho, rta):
    if Rp >= rta: return 0.0
    um = math.sqrt(max(rta * rta - Rp * Rp, 0.0))
    u = np.linspace(-um, um, 1201)
    s = np.sqrt(Rp * Rp + u * u)
    return float(np.trapz(np.interp(np.log(np.maximum(s, r[0])), np.log(r), rho, left=rho[0]), u))

def sigma_ell(Rp, r, rho, rta, q, mu):
    """Sigma at projected radius Rp along n = (sin i,0,cos i); transverse basis e1 = (cos i,0,-sin i)."""
    si, ci = math.sqrt(max(1 - mu * mu, 0.0)), mu
    a = q ** (-1.0 / 3.0); c = q ** (2.0 / 3.0)
    A_ = si * si / a ** 2 + ci * ci / c ** 2
    B_ = 2 * Rp * ci * si * (1 / a ** 2 - 1 / c ** 2)
    C_ = Rp * Rp * (ci * ci / a ** 2 + si * si / c ** 2) - rta * rta
    disc = B_ * B_ - 4 * A_ * C_
    if disc <= 0: return 0.0
    u1 = (-B_ - math.sqrt(disc)) / (2 * A_); u2 = (-B_ + math.sqrt(disc)) / (2 * A_)
    u = np.linspace(u1, u2, 1201)
    s = np.sqrt((Rp * ci + u * si) ** 2 / a ** 2 + (-Rp * si + u * ci) ** 2 / c ** 2)
    return float(np.trapz(np.interp(np.log(np.maximum(s, r[0])), np.log(r), rho, left=rho[0]), u))

def dsigma(Rp, S):
    """DeltaSigma(R) = 2/R^2 int_0^R R' Sigma dR' - Sigma(R) on the increasing grid Rp."""
    M = np.concatenate([[0.0], np.cumsum(2 * math.pi * 0.5 * (Rp[1:] * S[1:] + Rp[:-1] * S[:-1]) * np.diff(Rp))])
    return M / (math.pi * Rp ** 2) - S

QS = (1.0, 1.43, 1.667, 2.06)
MUS = (1.0, 0.866, 0.5)
RB0, RB1 = 1.42, 3.0
RIN = 0.30
RP = np.geomspace(0.02, 3.0, 70)

def wband(Rp, w, X):
    sel = (Rp >= RB0) & (Rp <= RB1)
    return float(np.trapz((w * X)[sel], Rp[sel]) / np.trapz(w[sel], Rp[sel]))

ALL = []
for ft in FEET:
    for grp in ("kids", "xcop"):
        for j, p in enumerate(PR[ft][grp]):
            r = np.asarray(p["r"], float); Mb = np.asarray(p["Mb"], float); Nr = np.asarray(p["Nr"], float)
            rta, Ct, Mbt = p["rta"], p["Ct"], p["Mbt"]
            rr, rho = density(r, Mb, Nr, rta)
            S0 = np.array([sigma_sph(R_, rr, rho, rta) for R_ in RP])
            DS0 = dsigma(RP, S0)
            sel = (rr >= RB0) & (rr <= RB1)
            row = dict(foot=ft, grp=grp, j=j, rta=rta, Ct=Ct, Mbt=Mbt, Rs_mpc=float(p["rs"]), B={},
                       rho_slope=float(np.polyfit(np.log(rr[sel]), np.log(rho[sel]), 1)[0]) if int(sel.sum()) >= 3 else float("nan"),
                       Mtot_sph=float(np.trapz(4 * math.pi * rr ** 2 * rho, rr)))
            for q in QS:
                for mu in MUS:
                    Sq = np.array([sigma_ell(R_, rr, rho, rta, q, mu) for R_ in RP])
                    B = Sq / np.where(S0 > 0, S0, 1.0)
                    DSq = dsigma(RP, Sq)
                    Bd = DSq / np.where(np.abs(DS0) > 1e-30, DS0, 1.0)
                    row["B"][f"q{q:.3f}|mu{mu:.3f}"] = dict(
                        B_out=wband(RP, S0, B), B_in=float(np.interp(RIN, RP, B)),
                        Bd_out=wband(RP, np.abs(DS0), Bd), Bd_in=float(np.interp(RIN, RP, Bd)),
                        Mproj_ratio=float(np.trapz(2 * math.pi * RP * Sq, RP) / np.trapz(2 * math.pi * RP * S0, RP)))
                xg, wg = np.polynomial.legendre.leggauss(12); mu_ = 0.5 * (xg + 1); wmu = 0.5 * wg
                Biso = np.zeros_like(RP); Bdiso = np.zeros_like(RP)
                for mm, ww in zip(mu_, wmu):
                    Sq = np.array([sigma_ell(R_, rr, rho, rta, q, mm) for R_ in RP])
                    Biso += ww * (Sq / np.where(S0 > 0, S0, 1.0))
                    Bdiso += ww * (dsigma(RP, Sq) / np.where(np.abs(DS0) > 1e-30, DS0, 1.0))
                row["B"][f"q{q:.3f}|iso"] = dict(B_out=wband(RP, S0, Biso), B_in=float(np.interp(RIN, RP, Biso)),
                                                 Bd_out=wband(RP, np.abs(DS0), Bdiso), Bd_in=float(np.interp(RIN, RP, Bdiso)))
            ALL.append(row)
            if grp == "kids" and j == 0:
                b = row["B"]
                P(f"  {ft} kids0: rho slope {row['rho_slope']:+.3f}; B_out(q1.667,mu1) {b['q1.667|mu1.000']['B_out']:.4f} "
                  f"Bd_out {b['q1.667|mu1.000']['Bd_out']:.4f}; iso {b['q1.667|iso']['B_out']:.4f}/{b['q1.667|iso']['Bd_out']:.4f}")

RES["clusters"] = ALL
# raw profiles for the downstream (b)/(c) calibration: r (Mpc), Mb, Nrec (Msun) per cluster
RES["profiles"] = {f"{c['foot']}|{c['grp']}|{c['j']}": dict(
    r=[float(x) for x in np.asarray(PR[c['foot']][c['grp']][c['j']]["r"], float)],
    Mb=[float(x) for x in np.asarray(PR[c['foot']][c['grp']][c['j']]["Mb"], float)],
    Nr=[float(x) for x in np.asarray(PR[c['foot']][c['grp']][c['j']]["Nr"], float)],
    rta=float(c["rta"]), Ct=float(c["Ct"]), Mbt=float(c["Mbt"])) for c in ALL}

# ---------------------------------------------------------------- N1's lambda, fixed ONCE here (escape c input)
# criteria section 3: mu_eff(rho) = 0.8/Mpc at the median cluster's outskirt density rho(0.9 r_ta).
G_MPC = 4.302e-9
def _phi_of(r, Mb):
    r = np.asarray(r, float); Mb = np.asarray(Mb, float)
    dM = np.diff(Mb); integ = dM / r[1:]
    tail = np.concatenate([[0.0], np.cumsum(integ[::-1])[::-1]])
    return -G_MPC * (Mb / r + tail)

def _mu2_at(lam, r, Mb, rta, Ct):
    Phi = _phi_of(r, Mb); Pta = float(np.interp(math.log(rta), np.log(r), Phi))
    dPhi = Phi - Pta
    den = 1.0 + lam * dPhi
    if np.any(den <= 0): return float("inf"), 0.0
    sh = 1.0 / den
    rr = np.where(r <= rta, sh, 0.0)
    Mc = np.concatenate([[0.0], np.cumsum(4 * math.pi * 0.5 * (r[1:] ** 2 * rr[1:] + r[:-1] ** 2 * rr[:-1]) * np.diff(r))])
    Mt = Mc[-1]
    if Mt <= 0: return -1.0, 0.0
    rho0 = Ct / Mt
    ra = 0.9 * rta
    rho_a = rho0 * float(np.interp(math.log(ra), np.log(r), sh))
    return 4 * math.pi * G_MPC * lam * rho_a, rho0

kids = [p for p in RES["profiles"].items() if p[0].startswith("canonical|kids|")]
ref = sorted(kids, key=lambda kv: kv[1]["Mbt"])[len(kids) // 2]
r_ = np.asarray(ref[1]["r"], float); Mb_ = np.asarray(ref[1]["Mb"], float)
Phi_ = _phi_of(r_, Mb_); Pta_ = float(np.interp(math.log(ref[1]["rta"]), np.log(r_), Phi_))
dmax = float(np.max(np.abs(Phi_ - Pta_)))
# The positivity bound: rho = rho0/(1+lam dPhi) needs lam < 1/|dPhi|max for EVERY cluster.  The escape's
# anchor (mu_eff = 0.8/Mpc at 0.9 r_ta) needs a much larger lam; test it and report the bound honestly.
dmax_all = max(float(np.max(np.abs(_phi_of(np.asarray(p["r"], float), np.asarray(p["Mb"], float)) -
                                    float(np.interp(math.log(p["rta"]), np.log(np.asarray(p["r"], float)),
                                                    _phi_of(np.asarray(p["r"], float), np.asarray(p["Mb"], float)))))))
               for p in RES["profiles"].values())
LAM_MAX = 0.90 / dmax_all          # the most favourable held state N1 admits: 90% of the positivity bound
mu_need = _mu2_at(0.999 / dmax_all, r_, Mb_, ref[1]["rta"], ref[1]["Ct"])[0]
LAM = LAM_MAX
RES["n1_lambda"] = dict(ref=ref[0], Mbt=ref[1]["Mbt"], rta=ref[1]["rta"], Ct=ref[1]["Ct"], lam=LAM,
                        mu2_at_ref=float(_mu2_at(LAM, r_, Mb_, ref[1]["rta"], ref[1]["Ct"])[0]), mu_target=0.64,
                        lambda_positivity_bound=1.0 / dmax_all, max_abs_dPhi_all=dmax_all,
                        anchor_reachable=bool(_mu2_at(0.999 / dmax_all, r_, Mb_, ref[1]["rta"], ref[1]["Ct"])[0] >= 0.64))
P(f"N1 lambda (escape c input): positivity bound lambda_max = {1/dmax_all:.6e} (max |Phi-Phi_ta| over all 24 "
  f"clusters {dmax_all:.3e} (km/s)^2); the escape's 0.8/Mpc anchor needs mu_eff^2 = 0.64, and the bound admits at "
  f"most mu_eff^2 = {mu_need:.6f} -> anchor {'REACHABLE' if RES['n1_lambda']['anchor_reachable'] else 'NOT REACHABLE'}. "
  f"Using the most favourable admissible lambda = {LAM:.6e} (0.90 of the bound).")
MU_ALL = {}
for k, p in RES["profiles"].items():
    m2, _ = _mu2_at(LAM, np.asarray(p["r"], float), np.asarray(p["Mb"], float), p["rta"], p["Ct"])
    MU_ALL[k] = math.sqrt(max(m2, 0.0))
RES["n1_mu_eff_all"] = MU_ALL
P("N1 mu_eff at each cluster's 0.9 r_ta (1/Mpc): " + ", ".join(f"{k} {v:.2f}" for k, v in MU_ALL.items()))

def med(v): v = [x for x in v if x == x]; return float(np.median(v)) if v else float("nan")
SUM = {}
for ft in FEET:
    for q in QS:
        for mu in MUS + ("iso",):
            key = f"q{q:.3f}|" + (f"mu{mu:.3f}" if mu != "iso" else "iso")
            v = [c["B"][key] for c in ALL if c["foot"] == ft]
            SUM[f"{ft}|{key}"] = dict(
                B_out_med=med([x["B_out"] for x in v]), B_out_min=min(x["B_out"] for x in v), B_out_max=max(x["B_out"] for x in v),
                B_in_med=med([x["B_in"] for x in v]), Bd_out_med=med([x["Bd_out"] for x in v]),
                Bd_out_min=min(x["Bd_out"] for x in v), Bd_out_max=max(x["Bd_out"] for x in v), Bd_in_med=med([x["Bd_in"] for x in v]))
RES["bands"] = SUM
P("band-median boosts over 1.42-3.0 Mpc (12 clusters per footing): Sigma-point B / shear-aperture Bd")
for ft in FEET:
    P("  " + ft + ": " + "  ".join(f"{k.split('|',1)[1]} {v['B_out_med']:.3f}/{v['Bd_out_med']:.3f}" for k, v in SUM.items() if k.startswith(ft + "|")))

c1 = SUM["canonical|q1.000|mu1.000"]
chk("C3_spherical_limit", abs(c1["B_out_med"] - 1) <= 1e-6 and abs(c1["B_in_med"] - 1) <= 1e-6,
    B_out=c1["B_out_med"], B_in=c1["B_in_med"], Bd_out=c1["Bd_out_med"])
iso = [SUM[f"{ft}|q{q:.3f}|iso"][k] for ft in FEET for q in (1.43, 1.667) for k in ("B_out_med", "Bd_out_med")]
RES["C3_isotropic_measured"] = dict(
    values=[float(x) for x in iso],
    note="the frozen criterion asserted 1 to 1e-3; the mass-preserving map preserves the TOTAL 3D mass, not Sigma(R). "
         "Measured here; the frozen sentence is superseded by measurement (DEPARTURES D2).")
chk("C3_isotropic_expectation_as_frozen", max(abs(x - 1) for x in iso) <= 1e-3, values=iso,
    note="EXPECTED TO FAIL: not a consequence of the map; the measured value is the honest one")
mr = []
for c in ALL[:1] + ALL[12:13]:
    pk = c["foot"]; pj = c["j"]; pgrp = c["grp"]
    pp_ = PR[pk][pgrp][pj]
    rp = np.asarray(pp_["r"], float); rp = np.geomspace(max(rp[0], 0.01), pp_["rta"] * 0.999, 220)
    rh_, rho_ = density(np.asarray(pp_["r"], float), np.asarray(pp_["Mb"], float), np.asarray(pp_["Nr"], float), pp_["rta"])
    Sx = np.array([sigma_sph(R_, rh_, rho_, pp_["rta"]) for R_ in rp])
    Sy = np.array([sigma_ell(R_, rh_, rho_, pp_["rta"], 1.667, 1.0) for R_ in rp])
    mr.append(float(np.trapz(2 * math.pi * rp * Sy, rp) / np.trapz(2 * math.pi * rp * Sx, rp)))
chk("C3_projected_total_mass_preserved", max(abs(x - 1) for x in mr) <= 0.02, max_dev=float(max(abs(x - 1) for x in mr)), n=len(mr))
p0 = PR["canonical"]["kids"][0]
rr, rho = density(np.asarray(p0["r"]), np.asarray(p0["Mb"]), np.asarray(p0["Nr"]), p0["rta"])
S0 = np.array([sigma_sph(R_, rr, rho, p0["rta"]) for R_ in np.array([1.42, 2.0, 3.0])])
S2 = np.array([sigma_sph(R_, rr, 3.7 * rho, p0["rta"]) for R_ in np.array([1.42, 2.0, 3.0])])
chk("C3_density_scale_invariance", max(abs(S2 / S0 - 3.7)) <= 1e-6, ratio=float(np.max(S2 / S0)))

# ---------------------------------------------------------------- grade escape (a): M keys only
def grade_a(ft, q, mu, use_dsigma=False):
    key = f"q{q:.3f}|" + (f"mu{mu:.3f}" if mu != "iso" else "iso")
    B_out = SUM[f"{ft}|{key}"]["Bd_out_med" if use_dsigma else "B_out_med"]
    B_in = SUM[f"{ft}|{key}"]["Bd_in_med" if use_dsigma else "B_in_med"]
    O = {}
    for h in HH:
        O[h] = {}
        for k, v0 in BASE[ft][h].items():
            v = dict(v0)
            if k in ("G-OUT-Mall", "G-OUT-M1", "G-OUT-M2", "G-OUT-M3"):
                v["pred_a"] = v["pred"] * B_out
            elif k == "G-IN-Mall":
                v["pred_a"] = v["pred"] * B_in
            else:
                v["pred_a"] = v["pred"]
            v["Z_a"] = (v["meas"] - v["pred_a"]) / v["s"]
            O[h][k] = v
    return O, B_out, B_in

for ft in FEET:
    for q in QS:
        for mu in MUS + ("iso",):
            key = f"q{q:.3f}|" + (f"mu{mu:.3f}" if mu != "iso" else "iso")
            O, Bo, Bi = grade_a(ft, q, mu)
            Od, Bod, Bid = grade_a(ft, q, mu, use_dsigma=True)
            M3 = {h: O[h]["G-OUT-M3"]["Z_a"] for h in HH}; M3d = {h: Od[h]["G-OUT-M3"]["Z_a"] for h in HH}
            Mall = {h: O[h]["G-OUT-Mall"]["Z_a"] for h in HH}; M2 = {h: O[h]["G-OUT-M2"]["Z_a"] for h in HH}
            IN = {h: O[h]["G-IN-Mall"]["Z_a"] for h in HH}
            RES["grade_a"][f"{ft}|{key}"] = dict(
                B_out=Bo, B_in=Bi, Bd_out=Bod, M3=M3, M3_dsigma=M3d, Mall=Mall, M2=M2, IN=IN,
                row_pass=all(abs(M3[h]) <= 2 for h in HH), row_pass_dsigma=all(abs(M3d[h]) <= 2 for h in HH),
                m_keys_pass=all(abs(O[h][k]["Z_a"]) <= 2 for h in HH for k in ("G-OUT-Mall", "G-OUT-M2", "G-IN-Mall")))
P("")
P("escape (a) grade (canonical, M keys only; the 11 KT keys and X-COP are unchanged by construction):")
for k, v in RES["grade_a"].items():
    if k.startswith("canonical|"):
        P(f"  {k.split('|',1)[1]}: B_out {v['B_out']:.3f} Bd {v['Bd_out']:.3f} -> M3 {v['M3']['h0672']:+.2f}/{v['M3']['h0686']:+.2f} "
          f"(dSig {v['M3_dsigma']['h0672']:+.2f}/{v['M3_dsigma']['h0686']:+.2f}) Mall {v['Mall']['h0672']:+.2f}/{v['Mall']['h0686']:+.2f} "
          f"M2 {v['M2']['h0672']:+.2f}/{v['M2']['h0686']:+.2f} IN {v['IN']['h0672']:+.2f}/{v['IN']['h0686']:+.2f}  "
          f"row {'PASS' if v['row_pass'] else 'FAIL'} (dSig {'PASS' if v['row_pass_dsigma'] else 'FAIL'})  M-keys {'PASS' if v['m_keys_pass'] else 'FAIL'}")

Bmax = max(SUM[f"{ft}|q1.667|mu1.000"]["B_out_med"] for ft in FEET)
Bdmax = max(SUM[f"{ft}|q1.667|mu1.000"]["Bd_out_med"] for ft in FEET)
Breq = max(REQ[f"canonical|{h}"]["B_req"] for h in HH)
B_allmax = max(SUM[f"{ft}|q{q:.3f}|mu{mu:.3f}"]["B_out_med"] for ft in FEET for q in QS for mu in MUS)
n_sig = med([c["rho_slope"] for c in ALL if c["foot"] == "canonical"])
exp_ = float(math.log(SUM["canonical|q1.667|mu1.000"]["B_out_med"] / SUM["canonical|q1.430|mu1.000"]["B_out_med"]) / math.log(1.667 / 1.43))
q_need = float(1.667 * (Breq / Bmax) ** (1.0 / max(exp_, 1e-3))) if Bmax > 0 and exp_ > 1e-3 else float("inf")
RES["geometry_summary"] = dict(B_mu1_q1p667_can=Bmax, Bd_mu1_q1p667_can=Bdmax, B_req_canonical=Breq,
                               B_all_orientations_max=B_allmax, rho_slope_med=n_sig, B_scaling_exponent=exp_,
                               q_needed_mu1=q_need)
P(f"geometry summary: B(mu=1,q=1.667) = {Bmax:.4f} (DeltaSigma reading {Bdmax:.4f}); B_req = {Breq:.4f}; "
  f"max over all orientations {B_allmax:.4f}; median 3D rho log-slope {n_sig:+.2f}; B ~ q^{exp_:.3f}; "
  f"q needed at mu=1: " + (f"~{q_need:.2f} (c/a = {1/q_need:.3f})" if q_need < 1e3 else "none (B is q-independent to 3% over the prior)"))

a_row = {ft: RES["grade_a"][f"{ft}|q1.667|mu1.000"]["row_pass"] for ft in FEET}
WORD_A = ("ESCAPE" if all(a_row.values()) else "FAIL (geometry: B_max at mu=1 < B_req)")
RES["word_a"] = WORD_A
RES["word_a_scope"] = dict(B_max_mu1=Bmax, Bd_max_mu1=Bdmax, B_req=Breq, row_pass=a_row,
                           keys="4/4 at base; unchanged by construction",
                           note="the LOS-along-the-filament orientation (mu=1) is the escape's own premise; "
                                "other orientations are reported, not used for the word")
P(f"WORD escape (a): {WORD_A}; B_max(mu=1) {Bmax:.4f} vs B_req {Breq:.4f} (shortfall {Breq/Bmax:.3f}x)")

nf = sum(1 for c in RES["checks"].values() if not c["pass_"])
P(f"checks: {len(RES['checks']) - nf} pass, {nf} fail (the frozen isotropic-1 sentence is expected to fail: DEPARTURES D2).  done [{time.time() - T0:.0f} s]")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
save()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
