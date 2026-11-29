#!/usr/bin/env python3
"""SLR2b screen (FROZEN_CRITERIA.md sha256 eda1a6cb..., AMENDMENT_A1.md): key-level second-law candidates K2 (T, N),
K3 (delta_b) and K4 (rho_b) against the SLR1 sheet. Record inputs are read read-only (FLD1 runs, PD1 json, SPARC files).
kappa = 1/2 FITTED; not theory closed. Adopts nothing. Screen, not a construction.
Usage (from this folder): OMP_NUM_THREADS=1 nice -n 15 python3 slr2b_screen.py
Twins: SLR2B_MUTATE=M1|M2|M3|M4 (same command) -> slr2b_screen_MUTATE_<id>.out / .json"""
import os, sys, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
sys.dont_write_bytecode = True
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
REPO = Path(__file__).resolve().parents[2]
MUT = os.environ.get("SLR2B_MUTATE", "").strip()
TAG = f"_MUTATE_{MUT}" if MUT else ""
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
T0 = time.time(); STAGES = {}
def stage(name):
    STAGES[name] = round(time.time() - T0, 2); P(f"[stage {name} done at {STAGES[name]} s]")

P(f"SLR2b screen{(' MUTATE ' + MUT) if MUT else ''}. kappa = 1/2 FITTED; not theory closed. Adopts nothing.")
sys.path.insert(0, str(REPO / "a0kit")); import a0kit
P("a0kit.footings():", a0kit.footings(), "(record runs used 9.3603e-11 / 1.1312e-10; A1 item 3)")

FOOTS = ("canonical", "alt")
# ------------------------------------------------------------------ record lines (section 2)
E1 = {"canonical": 0.722, "alt": 0.725}            # SRH1 G1 edge (forest), f <= E1 at z 2.2-2.8
E4 = {"canonical": 1.004, "alt": 1.050}            # SRH1 G4 edge (KiDS), f >= E4 at z ~0.3
if MUT == "M4":
    E1, E4 = E4, E1
FSOFT = {"canonical": 1.00, "alt": 0.765}           # MK1 KiDS ceiling = top of the shared galaxy window
if MUT == "M2":
    FSOFT = {k: v * 1e7 for k, v in FSOFT.items()}
GROUPS = {"canonical": (0.912, 1.514), "alt": (0.759, 1.380)}
SPARC_CEIL = {"canonical": 7.08, "alt": 5.62}; SATURN = 6.22e3; CP02 = 450.0; EARLY = 198.25; BBN = 8.89e6
QSG2_LO, QSG2_HI = 5.6e3, 1.78e6; G2RC, ZRC = 0.391, 2.29
SIG_A3 = 0.072; H6_LINE = 0.835; H7_LINE = 0.5
Z_KIDS = 0.3; Z_FOREST = (2.2, 2.5, 2.8); LM_KIDS = (10.75, 10.9, 11.0)
LM_FOREST_LEN = (10.0,); LM_FOREST_STR = tuple(np.round(np.arange(8.0, 11.01, 0.5), 2))

# ------------------------------------------------------------------ cosmology (CFG556)
h = 0.6736; omb, omc = 0.02237, 0.1200
Om = (omb + omc) / h ** 2; FB = omb / (omb + omc); FC = 1 - FB
RHO_M = Om * 2.77536627e11                          # (Msun/h) / (Mpc/h)^3, comoving
RHOB0 = omb * 2.77536627e11 / 1e18                  # Msun / pc^3, physical, z 0
def zeq(rho): return (rho / RHOB0) ** (1 / 3) - 1
def rhob(z): return RHOB0 * (1 + z) ** 3
P(f"cosmology: Om {Om:.5f}, FB {FB:.5f}, rhobar_b0 {RHOB0:.4e} Msun/pc^3")
P(f"KA5 z_eq(rhobar_b0) = {zeq(RHOB0):.2e}; z_eq(rhobar_b0 x 1001^3) = {zeq(RHOB0 * 1001 ** 3):.6f}")
KA = {"KA5": abs(zeq(RHOB0)) < 1e-12 and abs(zeq(RHOB0 * 1001 ** 3) - 1000) < 1e-6}

# ------------------------------------------------------------------ FLD1 runs (read-only), SRH1's interpolation
FLD = REPO / "fable52_push" / "FLD1_fold_reach" / "runs"
MASSES = [6.5, 7, 8, 9, 9.4, 10, 10.45, 10.7, 10.9, 11.2, 11.5, 12]
def load(f, M, zi=10):
    return np.array(json.load(open(FLD / f"hubble_{f}_M{M:g}_zi{zi}_N2400.json"))["series"])
SER = {f: {M: load(f, M) for M in MASSES} for f in FOOTS}       # cols: t_since_start_gyr, z, R_fold, R_ta, frac
def at_z(S, z, col):
    o = np.argsort(S[:, 1]); return float(np.interp(z, S[o, 1], S[o, col]))
_C = {}
def rmass(f, z, lM, col):
    key = (f, round(z, 6), col)
    if key not in _C: _C[key] = np.array([at_z(SER[f][M], z, col) for M in MASSES])
    R = _C[key]
    if lM < MASSES[0]: return float(R[0] * 10 ** ((lM - MASSES[0]) / 3))
    if lM > MASSES[-1]: return float(R[-1] * 10 ** ((lM - MASSES[-1]) / 3))
    if np.any(R <= 0): return float(np.interp(lM, MASSES, R))
    return float(10 ** np.interp(lM, MASSES, np.log10(R)))
def rfold(f, z, lM):
    return rmass(f, (3.1 - z) if MUT == "M1" else z, lM, 2)
def rta(f, z, lM): return rmass(f, z, lM, 3)

got = {M: [round(rmass("canonical", z, M, 2), 2) for z in (0, 2, 4)] for M in (9.4, 10.9)}
ka1 = all(abs(a - b) <= 0.01 for a, b in zip(got[9.4], (62.17, 21.26, 7.59))) and \
      all(abs(a - b) <= 0.01 for a, b in zip(got[10.9], (196.86, 67.56, 24.51)))
r7 = rmass("canonical", 0.0, 10.9, 3) / rmass("canonical", 0.0, 10.9, 2)
KA["KA1"] = ka1; KA["KA7"] = abs(r7 - 378.443 / 196.863) < 1e-3
P(f"KA1 R_fold canonical z 0/2/4: 9.4 {got[9.4]}, 10.9 {got[10.9]} -> {'PASS' if ka1 else 'FAIL'}")
P(f"KA7 R_ta/R_fold z 0, 10.9 canonical = {r7:.5f} vs {378.443 / 196.863:.5f} -> {'PASS' if KA['KA7'] else 'FAIL'}")
stage("fld1")

RES = {"footings_a0kit": a0kit.footings(), "mutate": MUT, "KA": KA, "K2N": {}, "K2T": {}, "K3": {}, "K4": {}, "regime": {}}

# ------------------------------------------------------------------ K2-N: self-similar settled surface R_set = q R_ta
P("\n=== K2-N (orbits since the latch; self-similar: R_set = q R_ta) ===")
for f in FOOTS:
    kq = {lM: rta(f, Z_KIDS, lM) / rfold(f, Z_KIDS, lM) for lM in LM_KIDS}
    fl = {(z, lM): rta(f, z, lM) / rfold(f, z, lM) for z in Z_FOREST for lM in LM_FOREST_LEN}
    fs = {(z, lM): rta(f, z, lM) / rfold(f, z, lM) for z in Z_FOREST for lM in LM_FOREST_STR}
    kmin = min(kq.values()); need = E4[f] / E1[f]
    rl, rs = kmin / max(fl.values()), kmin / max(fs.values())
    win = rl >= need
    # sensitivity (A1 item 2): z_i 20 / 30 for log M_b 10.45
    sens = {}
    for zi in (10, 20, 30):
        S = load(f, 10.45, zi)
        rr = (at_z(S, Z_KIDS, 3) / at_z(S, (3.1 - Z_KIDS) if MUT == "M1" else Z_KIDS, 2)) / \
             max(at_z(S, z, 3) / at_z(S, (3.1 - z) if MUT == "M1" else z, 2) for z in Z_FOREST)
        sens[zi] = rr
    P(f"{f}: R_ta/R_fold at z 0.3 (KiDS {LM_KIDS}): {[round(v, 4) for v in kq.values()]}; forest lenient max "
      f"{max(fl.values()):.4f}, strict max {max(fs.values()):.4f}")
    P(f"  ratio min_KiDS / max_forest = {rl:.4f} (lenient), {rs:.4f} (strict); needed E4/E1 = {need:.4f} -> "
      f"{'WINDOW' if win else 'NO WINDOW'}; z_i 10/20/30 sensitivity (10.45): " +
      ", ".join(f"{k} {v:.4f}" for k, v in sens.items()))
    RES["K2N"][f] = dict(kids=kq, forest_len_max=max(fl.values()), forest_str_max=max(fs.values()), ratio_len=rl,
                         ratio_str=rs, needed=need, window=bool(win), zi_sensitivity=sens,
                         label=("PARTIAL (W1 ONLY)" if win else "FAILS AT H7 / H9"))
# Lambda-era correction sign for an orbit clock (closed form): rho_m G t^2 at z 0.3 against EdS
zz = 0.3; Ez = math.sqrt(Om * (1 + zz) ** 3 + 1 - Om)
tz = quad(lambda a: 1 / (a * math.sqrt(Om / a ** 3 + 1 - Om)), 0, 1 / (1 + zz))[0]   # in 1/H0
HT2Om = (Ez * tz) ** 2 * Om * (1 + zz) ** 3 / Ez ** 2
P(f"  orbit-clock rate at z 0.3: (H t)^2 Om(z) = {HT2Om:.4f} vs EdS 4/9 = {4 / 9:.4f} -> orbits accrue "
  f"{math.sqrt(HT2Om / (4 / 9)):.3f} x the self-similar rate late, so a fixed N* sits at a SMALLER r / R_ta at z 0.3")
RES["K2N"]["lambda_rate_factor_z0.3"] = math.sqrt(HT2Om / (4 / 9))
stage("k2n")

# ------------------------------------------------------------------ K2-T: bound R_set <= R_ta(t - Dt*) (A1 item 1)
P("\n=== K2-T (proper time since the latch, threshold Dt*): upper bound f_ub = R_ta(t - Dt*) / R_fold(t), FLD1 z_i 30, 10.45 ===")
DTS = np.round(np.arange(0.25, 6.001, 0.25), 2)
for f in FOOTS:
    S = load(f, 10.45, 30); o_t = np.argsort(S[:, 0])
    def t_of_z(z): o = np.argsort(S[:, 1]); return float(np.interp(z, S[o, 1], S[o, 0]))
    t20 = t_of_z(20.0); rta20 = at_z(S, 20.0, 3)
    def rta_t(t): return rta20 if t < t20 else float(np.interp(t, S[o_t, 0], S[o_t, 3]))
    def fub(z, dt):
        zf = (3.1 - z) if MUT == "M1" else z
        return rta_t(t_of_z(z) - dt) / at_z(S, zf, 2)
    rows = []
    for dt in DTS:
        k = fub(Z_KIDS, dt); g2 = fub(ZRC, dt); fo = max(fub(z, dt) for z in Z_FOREST)
        rows.append(dict(dt=float(dt), f_kids=k, f_rc100=g2, f_forest_max=fo, nec_H9=k >= E4[f], nec_H8=g2 >= G2RC,
                         suff_H7=fo <= E1[f]))
    s8 = [r["dt"] for r in rows if r["nec_H8"]]; s9 = [r["dt"] for r in rows if r["nec_H9"]]
    both = [r["dt"] for r in rows if r["nec_H8"] and r["nec_H9"]]
    all3 = [r["dt"] for r in rows if r["nec_H8"] and r["nec_H9"] and r["suff_H7"]]
    if not s8: lab = "FAILS AT H8 (RC100)"
    elif not s9: lab = "FAILS AT H9"
    elif not both: lab = "FAILS AT H8 / H9"
    else: lab = "PARTIAL (W1 ONLY); H7, H8 (RC100), H9 NOT DECIDED"
    P(f"{f}: Dt* | f_ub(z 0.3) | f_ub(z 2.29) | max f_ub(z 2.2-2.8)")
    for r in rows:
        if r["dt"] in (0.25, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0):
            P(f"  {r['dt']:4.2f} | {r['f_kids']:.3f} | {r['f_rc100']:.3f} | {r['f_forest_max']:.3f}")
    P(f"  necessary H8 (f_ub(2.29) >= {G2RC}) at Dt* {s8[:1] + s8[-1:] if s8 else 'none'}; necessary H9 (f_ub(0.3) >= {E4[f]}) at "
      f"{s9[:1] + s9[-1:] if s9 else 'none'}; both {both[:1] + both[-1:] if both else 'none'}; with the forest edge met at the "
      f"bound too: {all3[:1] + all3[-1:] if all3 else 'none'} -> {lab}")
    RES["K2T"][f] = dict(rows=rows, nec_H8=s8, nec_H9=s9, both=both, all3=all3, label=lab)
stage("k2t")

# ------------------------------------------------------------------ halo model (FRZ1 / CFG556 formulas, replicated)
pd1 = json.load(open(REPO / "closure_2026_11_09" / "PD1_phantom_is_dust" / "pd1.json"))
XTAB = {f: {zk: float(np.median([r["share_over_Mb"] for r in pd1[f]["share_tables"][zk]])) for zk in ("z0.0", "z1.0")}
        for f in FOOTS}
P("\nX_sh (PD1 medians):", {f: {k: round(v, 3) for k, v in d.items()} for f, d in XTAB.items()})
def Xsh(f, z): return XTAB[f]["z0.0"] if z < 1 else XTAB[f]["z1.0"]
def mnfw(x): return np.log1p(x) - x / (1 + x)
def Omz(z): return Om * (1 + z) ** 3 / (Om * (1 + z) ** 3 + 1 - Om)
def dta(z): return 5.55 + (11.81 - 5.55) * (1 - Omz(z)) / (1 - Om)
def conc(M, z): return 10.14 * (M / 2e12) ** -0.081 * ((1 + (0.0 if MUT == "M3" else z)) ** -1.01)
GKM = 4.30091e-9; VST = {"canonical": 265.8, "alt": 288.1}
_H = {}
def halo(M, z):
    key = (round(math.log10(M), 8), round(z, 6))
    if key in _H: return _H[key]
    c = conc(M, z); r2 = (3 * M / (4 * math.pi * 200 * RHO_M)) ** (1 / 3); mc = mnfw(c); d = dta(z)
    xta = brentq(lambda x: mnfw(c * x) / mc / x ** 3 - d / 200.0, 1.0, 80.0, xtol=1e-14)
    xc = brentq(lambda x: mnfw(c * x) / mc / x ** 3 - 1.0 / Omz(z), 0.05, 1.0, xtol=1e-14)
    hb = dict(M=M, c=c, r200=r2, rs=r2 / c, mc=mc, rta=xta * r2, Mta=M * mnfw(c * xta) / mc, r200c=xc * r2,
              M200c=M * mnfw(c * xc) / mc, res_ta=float(mnfw(c * xta) / mc / xta ** 3 - d / 200.0))
    _H[key] = hb; return hb
def vvir(hb, z): return math.sqrt(GKM * hb["M200c"] * (1 + z) / hb["r200c"])
LMG = np.linspace(8.0, 15.5, 1501)
_INV = {}
def halo_for_Mb(f, z, lMb):
    """halo (M in Msun/h) whose galaxy-regime M_b = (1 - FB) M_ta / X_sh equals 10^lMb Msun; regime flagged."""
    key = (f, round(z, 6))
    if key not in _INV:
        mb = np.array([math.log10((1 - FB) * halo(10 ** lm, z)["Mta"] / Xsh(f, z) / h) for lm in LMG])
        _INV[key] = mb
    lm = float(np.interp(lMb, _INV[key], LMG)); hb = halo(10 ** lm, z)
    return hb, (vvir(hb, z) > VST[f])
def rho_out(hb, Mb_h, r):
    """outer baryon density (Msun/h)/(Mpc/h)^3 comoving, FRZ1 Bar galaxy regime (lag scope), r < r_ta."""
    x = r / hb["rs"]
    return (FB * hb["Mta"] - Mb_h) / hb["Mta"] * hb["M"] / hb["mc"] / (4 * math.pi * hb["rs"] ** 3) / (x * (1 + x) ** 2)
def delta_b(hb, Mb_h, r): return rho_out(hb, Mb_h, r) / (FB * RHO_M)
def rset_com(hb, Mb_h, dth):
    rmin = 1e-4 * hb["rs"]; rmax = hb["rta"]
    if delta_b(hb, Mb_h, rmax) >= dth: return rmax
    if delta_b(hb, Mb_h, rmin) < dth: return 0.0
    return math.exp(brentq(lambda u: math.log(delta_b(hb, Mb_h, math.exp(u)) / dth), math.log(rmin), math.log(rmax),
                           xtol=1e-12))
def f_surface(f, z, lMb, dth):
    hb, clu = halo_for_Mb(f, z, lMb); Mb_h = 10 ** lMb * h
    R = rset_com(hb, Mb_h, dth) * 1e3 / (h * (1 + z))              # physical kpc
    return R / rfold(f, z, lMb), clu

# KA4
hb0 = halo(1e12, 0.3); Mb0 = (1 - FB) * hb0["Mta"] / Xsh("canonical", 0.3)
ka4 = abs(hb0["res_ta"]) < 1e-10 and abs(rset_com(hb0, Mb0, 1e-12) - hb0["rta"]) < 1e-12
KA["KA4"] = ka4
P(f"KA4 halo model: x_ta residual {hb0['res_ta']:.2e}; delta_th -> 0 gives R_set = r_ta: "
  f"{rset_com(hb0, Mb0, 1e-12) == hb0['rta']} -> {'PASS' if ka4 else 'FAIL'}")
# KA2: window test on SRH1's own family (constant f; tilt 1.5 (1+z)^-1)
def win_const(fv, f): return fv >= E4[f] and fv <= E1[f]
tilt = lambda z: 1.5 * (1 + z) ** -1
ka2 = (not any(win_const(fv, "canonical") for fv in np.linspace(0.05, 3, 600))) and \
      (tilt(Z_KIDS) >= E4["canonical"] and max(tilt(z) for z in Z_FOREST) <= E1["canonical"])
KA["KA2"] = ka2 if MUT != "M4" else KA.get("KA2", None)
P(f"KA2 window test on SRH1's family: constant f no window; tilt 1.5(1+z)^-1 f(0.3) {tilt(Z_KIDS):.3f}, "
  f"max f(2.2-2.8) {max(tilt(z) for z in Z_FOREST):.3f} -> {'PASS' if ka2 else 'FAIL (expected under M4)'}")
stage("halo_model")

# ------------------------------------------------------------------ K3 and K4 settled surfaces
def scan(f, key):
    thr = np.logspace(-1, 5, 241) if key == "K3" else np.logspace(-9, -1, 241)
    best_len = (-1, None, None, None); best_str = (-1, None, None, None); flags = set()
    nlen = nstr = 0
    for t in thr:
        def dth(z): return t if key == "K3" else t / rhob(z)          # K4: delta_th(z) = rho_th / rhobar_b(z)
        ks = []
        for lM in LM_KIDS:
            v, clu = f_surface(f, Z_KIDS, lM, dth(Z_KIDS)); ks.append(v)
            if clu: flags.add(f"KiDS {lM} cluster regime")
        kmin = min(ks)
        fl = max(f_surface(f, z, lM, dth(z))[0] for z in Z_FOREST for lM in LM_FOREST_LEN)
        fs = max(f_surface(f, z, lM, dth(z))[0] for z in Z_FOREST for lM in LM_FOREST_STR)
        ml = min(kmin / E4[f], E1[f] / fl) if fl > 0 else kmin / E4[f]
        ms = min(kmin / E4[f], E1[f] / fs) if fs > 0 else kmin / E4[f]
        nlen += ml >= 1; nstr += ms >= 1
        if ml > best_len[0]: best_len = (ml, float(t), kmin, fl)
        if ms > best_str[0]: best_str = (ms, float(t), kmin, fs)
    return dict(best_len=best_len, best_str=best_str, n_window_len=int(nlen), n_window_str=int(nstr), flags=sorted(flags))
for key in ("K3", "K4"):
    P(f"\n=== {key} settled surface ({'delta_b = delta_th' if key == 'K3' else 'rho_b = rho_th'}) in the halo model; "
      f"window needs min_KiDS f(0.3) >= E4 and max_forest f(2.2-2.8) <= E1 ===")
    for f in FOOTS:
        s = scan(f, key)
        bl, bs = s["best_len"], s["best_str"]
        unit = "" if key == "K3" else " Msun/pc^3"
        P(f"{f}: lenient best margin {bl[0]:.4f} at threshold {bl[1]:.4g}{unit} (KiDS min f {bl[2]:.4f}, forest max f "
          f"{bl[3]:.4f}); thresholds in window {s['n_window_len']} of 241")
        P(f"  strict best margin {bs[0]:.4f} at {bs[1]:.4g}{unit} (KiDS {bs[2]:.4f}, forest {bs[3]:.4f}); in window "
          f"{s['n_window_str']}; regime flags {s['flags'] or 'none'}")
        # profile of f with z at the lenient best threshold (reported)
        t = bl[1]; dz = (lambda z: t) if key == "K3" else (lambda z: t / rhob(z))
        prof = {z: round(f_surface(f, z, 10.0, dz(z))[0], 4) for z in (0.0, 0.3, 1.0, 2.2, 2.5, 2.8)}
        P(f"  f(z) at log M_b 10.0, that threshold: {prof}")
        s["f_profile_lM10"] = prof
        s["label_pair"] = "FAILS AT H7 / H9" if s["n_window_len"] == 0 else "window exists (lenient)"
        RES[key][f] = s
stage("surfaces")

# ------------------------------------------------------------------ K4 background track: the KiDS soft region's densities
P("\n=== K4 background track: rho_b in the KiDS soft region (30 kpc to E4 x R_fold(0.3)) = rhobar_b(z) at z_eq ===")
BETA, RC = 0.43, 5.0
def beta_rho0(Mst):
    I = quad(lambda r: 4 * math.pi * r * r * (1 + (r / RC) ** 2) ** (-1.5 * BETA), 0, 200.0, epsabs=0, epsrel=1e-12)[0]
    return Mst / I                                                    # Msun / kpc^3
def beta_rho(Mst, r): return beta_rho0(Mst) * (1 + (r / RC) ** 2) ** (-1.5 * BETA) / 1e9   # Msun / pc^3
# KA6: normalisation and the beta = 2/3 closed form
r0 = beta_rho0(1.0e11); Mnum = quad(lambda r: 4 * math.pi * r * r * r0 * (1 + (r / RC) ** 2) ** (-0.645), 0, 200)[0]
x = 200 / RC; Ib = quad(lambda r: 4 * math.pi * r * r * (1 + (r / RC) ** 2) ** (-1.0), 0, 200, epsrel=1e-13)[0]
ka6 = abs(Mnum / 1e11 - 1) < 1e-6 and abs(Ib / (4 * math.pi * RC ** 3 * (x - math.atan(x))) - 1) < 1e-8
KA["KA6"] = ka6; P(f"KA6 beta model: M(<200)/norm - 1 = {Mnum / 1e11 - 1:.2e}; beta 2/3 closed form "
                   f"{Ib / (4 * math.pi * RC ** 3 * (x - math.atan(x))) - 1:.2e} -> {'PASS' if ka6 else 'FAIL'}")
BANDS = {}
for f in FOOTS:
    BANDS[f] = {}
    edges = {lM: E4[f] * rfold(f, Z_KIDS, lM) for lM in (10.75, 11.0)}
    for nm, Mst in (("B1_low_2.3e10", 2.3e10), ("B1_central_1.0e11", 1.0e11), ("B1_high_1.8e11", 1.8e11)):
        lo = min(beta_rho(Mst, e) for e in edges.values()); hi = beta_rho(Mst, 30.0)
        BANDS[f][nm] = (lo, hi)
    lo, hi = [], []
    for lM in (10.75, 11.0):
        hb, _ = halo_for_Mb(f, Z_KIDS, lM); Mb_h = 10 ** lM * h
        for rk in (30.0, edges[lM]):
            rc_ = rk * 1e-3 * h * (1 + Z_KIDS)
            rho = delta_b(hb, Mb_h, rc_) * rhob(Z_KIDS)
            (hi if rk == 30.0 else lo).append(rho)
    BANDS[f]["B2_halo_model"] = (min(lo), max(hi))
    for nm, (lo, hi) in BANDS[f].items():
        P(f"{f} {nm}: rho_b {lo:.3e} .. {hi:.3e} Msun/pc^3 -> background z_eq {zeq(lo):.2f} .. {zeq(hi):.2f}; "
          f"edges {', '.join(f'{k}: {v:.1f} kpc' for k, v in edges.items())}")
stage("bands")

# growth ODE (QSG2's TPA1 equations without gas pressure; flat background; z_i 100)
KS = (0.02, 0.05, 0.1, 0.3, 1.0, 3.0, 15.0); ZOUT = (3.0, 2.5, 2.0, 1.0, 0.5, 0.0)
def grow(k, F, zlo, zhi, om=Om, ai=1 / 101.0, zout=ZOUT, soft_all=False):
    xo = np.sort(np.log(1 / (1 + np.asarray(zout))))
    def rhs(xx, y):
        a = math.exp(xx); E2 = om / a ** 3 + (1 - om); oma = om / a ** 3 / E2
        A = 2 - 1.5 * oma; z = 1 / a - 1
        if soft_all: S = 0.0
        elif F is not None and zlo <= z <= zhi: S = 1 / (1 + (k * h * (1 + z) / F) ** 2)
        else: S = 1.0
        dc, dcp, db, dbp = y
        return [dcp, -A * dcp + 1.5 * (FC * oma * S * dc + FB * oma * db), dbp, -A * dbp + 1.5 * (FC * oma * dc + FB * oma * db)]
    sol = solve_ivp(rhs, (math.log(ai), float(xo.max())), [ai, ai, ai, ai], t_eval=xo, method="DOP853", rtol=1e-10,
                    atol=1e-14, max_step=0.01)
    dm = FC * sol.y[0] + FB * sol.y[2]
    return dict(zip([round(1 / math.exp(v) - 1, 6) for v in xo], dm))
# KA3
r1 = grow(0.1, None, 0, 0); r2_ = grow(0.1, 1.0, -1, -2)
ka3a = all(abs(r2_[z] / r1[z] - 1) < 1e-6 for z in r1)
zz10 = np.linspace(10, 1, 10); eds = grow(0.1, None, 0, 0, om=1.0, zout=tuple(zz10))
zs = sorted(eds.keys(), reverse=True); sl = [math.log(eds[zs[i + 1]] / eds[zs[i]]) / math.log((1 + zs[i]) / (1 + zs[i + 1])) for i in range(len(zs) - 1)]
ka3b = max(abs(s - 1) for s in sl) < 1e-3
Pq = (1.5 * FB + math.sqrt(2.25 * FB ** 2 + 9 * FB * FC)) / 2; p_an = (-0.5 + math.sqrt(0.25 + 4 * Pq)) / 2
zl = (1 / (1e-6 * math.exp(11)) - 1, 1 / (1e-6 * math.exp(12)) - 1)          # last e-fold of a 12 e-fold run
s0 = grow(0.1, None, 0, 0, om=1.0, ai=1e-6, zout=zl, soft_all=True)
k0 = sorted(s0.keys()); p_num = math.log(s0[k0[0]] / s0[k0[1]]) / math.log((1 + k0[1]) / (1 + k0[0]))
ka3c = abs(p_num - p_an) < 2e-3
KA["KA3"] = ka3a and ka3b and ka3c
P(f"\nKA3 growth ODE: empty window ratio dev {max(abs(r2_[z] / r1[z] - 1) for z in r1):.1e}; EdS slope max |d-1| "
  f"{max(abs(s - 1) for s in sl):.1e}; soft-everywhere EdS exponent {p_num:.4f} vs analytic {p_an:.4f} -> "
  f"{'PASS' if KA['KA3'] else 'FAIL'}")
RES["K4"]["bands"] = {f: {k: [v[0], v[1], zeq(v[0]), zeq(v[1])] for k, v in BANDS[f].items()} for f in FOOTS}
for f in FOOTS:
    stats = {}
    for nm, (lo, hi) in BANDS[f].items():
        zlo, zhi = zeq(lo), zeq(hi)
        tab = {}
        for k in KS:
            ref = grow(k, None, 0, 0); g = grow(k, FSOFT[f], zlo, zhi)
            tab[k] = {z: (g[z] / ref[z]) ** 2 for z in ref}
        h5 = float(np.mean([tab[0.05][z] for z in (0.5, 1.0, 2.0, 3.0)]))
        h5b = float(np.mean([tab[0.1][z] for z in (0.5, 1.0, 2.0, 3.0)]))
        stats[nm] = dict(zlo=zlo, zhi=zhi, H5_k005=h5, H5_k01=h5b, H6=tab[1.0][0.0], H7=tab[15.0][2.5],
                         table={str(k): {str(z): v for z, v in d.items()} for k, d in tab.items()})
        P(f"{f} {nm}: soft window z {zlo:.2f}-{zhi:.2f}, lambda_J = 2 pi / F = {2 * math.pi / FSOFT[f]:.3g} Mpc: "
          f"H5 mean (D/Dref)^2 k 0.05 {h5:.4f} (k 0.1 {h5b:.4f}); H6 T^2(k 1, z 0) {tab[1.0][0.0]:.4f}; "
          f"H7 k 15 z 2.5 {tab[15.0][2.5]:.4f}")
    lenient = {row: max(s[row] for s in stats.values()) for row in ("H5_k005", "H6", "H7")}
    fails = []
    if lenient["H5_k005"] < 1 - SIG_A3: fails.append("H5")
    if lenient["H6"] < H6_LINE: fails.append("H6")
    h7f = lenient["H7"] < H7_LINE
    lab = f"FAILS AT {fails[0]}" if fails else "background track met"
    P(f"{f} most lenient bracket per row: H5 {lenient['H5_k005']:.4f} (line {1 - SIG_A3:.3f}), H6 {lenient['H6']:.4f} "
      f"(line {H6_LINE}), H7 {lenient['H7']:.4f} (line {H7_LINE}, reported) -> {lab}; failing rows {fails or 'none'}"
      f"{' + H7 (reported)' if h7f else ''}")
    P(f"  T0.2 (SV5): lambda_s >= 3 Mpc is tolerated only for z_s <= 0.25; the soft window starts at z >= "
      f"{min(s['zlo'] for s in stats.values()):.2f}")
    RES["K4"][f] = dict(stats=stats, lenient=lenient, fails=fails, H7_fail_reported=bool(h7f), label=lab)
stage("k4_growth")

# ------------------------------------------------------------------ regime table (closed form; PROVISIONAL rows marked)
P("\n=== regime table: key values and the F each regime needs (per Mpc) ===")
MP = 1.6726e-24; MSPC3 = 6.770e-23                      # g, g/cm^3 per Msun/pc^3
def ne2rho(ne): return 1.14 * MP * ne / MSPC3
reg = []
def row(name, z, rho, need, k2, src):
    d = dict(regime=name, z=z, rho_b=rho, delta_b=(rho / rhob(z) if z is not None else None),
             z_eq=zeq(rho), need=need, K2_sigma=k2, source=src); reg.append(d)
for nm, z, need in (("BBN (T ~0.1 MeV, z ~4e8, FROM MEMORY)", 4e8, f">= {BBN:.3g}"), ("z_on 5e4 (H2)", 5e4, ">= 198 (cold)"),
                    ("z 3400 (H2 w line)", 3400.0, f">= {EARLY}"), ("CMB z 1090 (H1)", 1090.0, "cold"),
                    ("dark-ages gas z 1000 (H13)", 1000.0, "cold, no switch"), ("seeds z 52 / 36 linear (H4)", 52.0, f">= {QSG2_LO:.2g}-{QSG2_HI:.3g}"),
                    ("seeds z 36", 36.0, f">= {QSG2_LO:.2g}"), ("linear web z 3 / 1 / 0 (H5, H6)", 1.0, "cold (T0.2)")):
    row(nm, z, rhob(z), need, "0", "FRW mean")
for d_ in (0.1, 1.0, 10.0):
    row(f"forest z 2.5, delta {d_} (H7; delta range FROM MEMORY)", 2.5, d_ * rhob(2.5), ">= ~k_hm,phys ~37", "0 (unlatched IGM)", "PROVISIONAL")
for f in FOOTS:
    for nm, (lo, hi) in BANDS[f].items():
        row(f"KiDS soft region z 0.3 {nm} [{f}] low end", Z_KIDS, lo, f"<= {FSOFT[f]}", "> Dt* inside R_set", "computed")
        row(f"KiDS soft region z 0.3 {nm} [{f}] high end", Z_KIDS, hi, f"<= {FSOFT[f]}", "> Dt* inside R_set", "computed")
for nm, ne in (("X-COP 0.1 R500 (n_e ~5e-3, FROM MEMORY)", 5e-3), ("X-COP R500 (n_e ~1.5e-4)", 1.5e-4),
               ("groups core (n_e ~1e-3)", 1e-3), ("groups R500 (n_e ~5e-5)", 5e-5)):
    row(nm, 0.05, ne2rho(ne), "T1 (no gate)" if "X-COP" in nm else "0.912-1.514 / 0.759-1.380", "old (soft)", "PROVISIONAL")
row("Saturn's orbit, solar wind ~0.055 cm^-3 (FROM MEMORY)", 0.0, 1.1e-25 / MSPC3, f"<= {SATURN:.3g}", "old (soft)", "PROVISIONAL")
# SPARC mean baryon density inside R_last (FLD1's loader logic; M_b = 0.5 L36 + 1.33 MHI as SRH1)
try:
    d = REPO / "real_research" / "data"; tab = {}
    for line in open(d / "SPARC_Lelli2016c.mrt"):
        tok = line.split()
        if len(tok) != 19: continue
        try: tab[tok[0]] = [float(t) for t in tok[1:18]]
        except ValueError: continue
    rhos = []
    for fn in sorted(os.listdir(d / "sparc_data")):
        if not fn.endswith("_rotmod.dat"): continue
        nm = fn.replace("_rotmod.dat", "")
        if nm not in tab: continue
        a = np.genfromtxt(d / "sparc_data" / fn, comments="#")
        if a.ndim != 2: continue
        Rl = float(a[:, 0].max()) * 1e3; Mb = 0.5 * tab[nm][6] * 1e9 + 1.33 * tab[nm][12] * 1e9
        rhos.append(Mb / (4 / 3 * math.pi * Rl ** 3))
    q = np.percentile(rhos, [16, 50, 84])
    for lab_, v in zip(("16", "50", "84"), q):
        row(f"SPARC mean rho_b inside R_last, {lab_}th pct (N {len(rhos)}) (H8)", 0.0, float(v), "<= 7.08 / 5.62", "old (soft)", "computed")
except Exception as e:
    P(f"SPARC loader skipped: {e!r}")
for r in reg:
    P(f"  {r['regime']}: rho_b {r['rho_b']:.3e} Msun/pc^3, delta_b {('%.3g' % r['delta_b']) if r['delta_b'] is not None else '-'}, "
      f"z_eq {r['z_eq']:.3g}; needs F {r['need']}; K2 sigma {r['K2_sigma']} [{r['source']}]")
RES["regime"] = reg
# K3 shift-charge sourcing (VCC1), closed form
dF2 = 2 * math.log(BBN / FSOFT["canonical"]); width = math.log(3.0); Qm1 = 1e-6
P(f"\nK3 shift-charge sourcing per Hubble time <= 3 (Q-1) |dlnF^2/dln delta| = 3 x {Qm1:g} x {dF2 / width:.1f} = "
  f"{3 * Qm1 * dF2 / width:.2e} (F 8.89e6 -> 1.00 over a factor 3 in delta_b; Q-1 ~ 1e-6 in a galaxy well, B.R8)")
RES["K3"]["shift_sourcing_per_hubble_time"] = 3 * Qm1 * dF2 / width
stage("regime")

# ------------------------------------------------------------------ labels
P("\n=== labels (canonical / alt) ===")
LAB = {}
for f in FOOTS:
    LAB[f] = {"K2-T": RES["K2T"][f]["label"], "K2-N": RES["K2N"][f]["label"],
              "K3": RES["K3"][f]["label_pair"] if RES["K3"][f]["n_window_len"] == 0 else "PARTIAL (W1 ONLY)",
              "K4": RES["K4"][f]["label"]}
for c in ("K2-T", "K2-N", "K3", "K4"):
    P(f"  {c}: {LAB['canonical'][c]} / {LAB['alt'][c]}")
P(f"KA: {KA} -> {'ALL PASS' if all(v for v in KA.values() if v is not None) else 'SOME FAIL'}")
RES["labels"] = LAB; RES["stages_s"] = STAGES; RES["wall_s"] = round(time.time() - T0, 2)
P(f"wall {RES['wall_s']} s; stages {STAGES}")
P("kappa = 1/2 FITTED; not theory closed. Adopts nothing.")
json.dump(RES, open(HERE / f"slr2b_screen{TAG}.json", "w"), indent=1, default=float)
open(HERE / f"slr2b_screen{TAG}.out", "w").write("\n".join(OUT) + "\n")
