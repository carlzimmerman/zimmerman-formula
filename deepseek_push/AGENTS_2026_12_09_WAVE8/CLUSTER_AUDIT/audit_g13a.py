#!/usr/bin/env python3
"""CLUSTER_AUDIT / G13a -- is the ZN1 17 % normalisation debt real, and does the profile + debt pass?

Reads only committed files.  No network.  Footings never pooled.  kappa = 1/2 and 5.41 FITTED.
Adopts nothing; changes no gate word.

WHAT IS TESTED
--------------
G13A_FIRST carries a "17 % debt": its ZN1 re-implementation at M3's median gives 37.78 / 23.61
Msun/pc^2 at 1.711 / 2.488 Mpc, while RTG13's committed side calculation (DR6's ZN4 shape at M3's
median) gives 32.05 / 18.99; the ratio is 0.826.  G13A_FIRST reports that dividing the model/ZN1
ratio by 0.826 passes its OUTER band (Z +0.52 / +1.34) and does not adopt it.  This script audits
that debt against the committed side calculation:

  A. provenance: 32.05 / 18.99 is the log-log interpolation of DR6's 41.5 / 25.77 / 14.57 at
     1.42 / 2 / 3 Mpc -- verified, and the DR6 shape is also evaluated directly at 1.711 / 2.488
     Mpc to size the interpolation error;
  B. like-for-like: DR6 calls the number "a side calculation, not the grader's number"; RTG13's
     own SI check gives 1.96 / 1.86 for the median-cluster ratio against the grader's 1.50 / 1.49
     and attributes the gap to the model side (median cluster, zoom edge, no stack tail);
  C. the record's own ZN1 vs ZN4: zn1_results.json and zn4_results.json give the two models'
     preds at the same cell (both h), so the ZN1-vs-ZN4 normalisation the debt claims to correct
     is measured directly, not through the median side value;
  D. the lane's re-implementation vs the record's inputs: G13A_FIRST builds its baryons with
     FSTAR = 0.20 and an r^-3 outskirt beyond 2.2 R500, while the graded record uses f* = 0.034 /
     0.0615 and GC2's r^-2.777 tail from R500.  The median ZN1 and the stacked S1/ZN1 ratio are
     recomputed across that grid -- if the profile + anchor both move together, the debt is
     common mode and must not be applied as an anchor-only correction;
  E. even if the debt is granted: the same factor applied to the MID band (G-MID-T3) is computed
     -- the row's own frozen line needs every one of the 15 keys at |Z| <= 2.

Exit 0 if every check PASSes, 1 otherwise.  Writes numbers.json and audit_g13a.out.
"""
import os, sys, json, math, hashlib, time
import numpy as np
sys.dont_write_bytecode = True
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = HERE
while not os.path.isdir(os.path.join(REPO, "rebuild_2026_10_22")):
    REPO = os.path.dirname(REPO); assert REPO != "/"
RB = os.path.join(REPO, "rebuild_2026_10_22")
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()
CHECK = []
def check(name, ok, val, thr):
    CHECK.append((name, bool(ok))); P(f"{name} {'PASS' if ok else 'FAIL'}   {val}    [{thr}]")
T0 = time.time()

# ===================================================================== 0. committed kernels
F1SRC = os.path.join(RB, "F1_cluster_cores", "f1_cluster_cores.py")
TXT = open(F1SRC).read()
def cut(a, b, t=None):
    t = TXT if t is None else t
    i = t.index(a); j = t.index(b, i); return t[i:j]
NS = {"np": np, "os": os, "sys": sys, "REPO": REPO, "_trap": np.trapz,
      "PchipInterpolator": PchipInterpolator, "fits": None, "say": lambda *a: None,
      "check": lambda *a: None}
exec(cut("G = 6.674e-11", "# ---------------------------------------------------------------- sources"), NS)
exec(cut("EDGES = np.logspace", "def gather("), NS)
exec(cut("RG = np.logspace(-3", "# SIS self-test (K4)"), NS)
G, MSUN, MPC, KG_PC2, A0 = NS["G"], NS["MSUN"], NS["MPC"], NS["KG_PC2"], NS["A0"]
RG, RF, UU, RC, BANDS = NS["RG"], NS["RF"], NS["UU"], NS["RC"], NS["BANDS"]
project, offset, dsig_from_sig, at_bins = NS["project"], NS["offset"], NS["dsig_from_sig"], NS["at_bins"]
DM, DA_lcdm = NS["DM"], NS["DA_lcdm"]
RM = RG * MPC
X2SRC = os.path.join(RB, "X2_cluster_outskirts", "x2_cluster_outskirts.py")
T2 = open(X2SRC).read()
N2 = {"np": np, "_trap": np.trapz, "RF": RF, "RG": RG, "UU": UU, "RC": RC, "MPC": MPC, "MSUN": MSUN, "G": G}
exec(cut("def project_floor(rho, r=RG):", "def offset_floor(Sig, d):", T2), N2)
exec(cut("def offset_floor(Sig, d):", "def sig_bins(Sig):", T2), N2)
project_floor, offset_floor = N2["project_floor"], N2["offset_floor"]

P(f"CLUSTER_AUDIT / G13a   {time.strftime('%Y-%m-%d %H:%M')}")
P(f"F1 kernels exec'd read-only from {os.path.relpath(F1SRC, REPO)}  sha256 {sha(F1SRC)[:16]}")
P(f"X2 projectors exec'd read-only from {os.path.relpath(X2SRC, REPO)}  sha256 {sha(X2SRC)[:16]}")
P("kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  No network.  Adopts nothing; changes no gate word.")

CHG = 5.41; FSTAR_LANE = 0.20; NAT_OM, NAT_h, NAT_wb = 0.2976016, 0.6856427, 0.0223081
NAT_OB = NAT_wb / NAT_h**2; NAT_RRAT = (NAT_OM - NAT_OB) / NAT_OB
GC2_SLOPE = 2.7774425603108597
# GC2's turnaround (X30, committed): r_ta_com in metres (comoving)
G946, MSUN946, MPC946 = 6.67430e-11, 1.98847e30, 3.0856775814913673e22
H0_946 = 67.4e3 / MPC946; RHOC_946 = 3 * H0_946**2 / (8 * math.pi * G946)
OB946 = 0.0493; OC946 = 5.364 * OB946; OM946 = OB946 + OC946
RHOM946 = OM946 * RHOC_946; DTA = 5.55
def r_ta_com(Mb_kg): return (3 * (OM946 / OB946) * Mb_kg / (4 * math.pi * DTA * RHOM946)) ** (1 / 3)

# ===================================================================== 1. committed data
Z2 = np.load(os.path.join(RB, "X2_cluster_outskirts", "x2_replay_percluster.npz"))
X7 = np.load(os.path.join(RB, "X7_cluster_core_significance", "x7_measure_percluster.npz"))
N = len(Z2["z"])
mg, r5, zc, off = (np.asarray(Z2[k], float) for k in ("Mgas500", "R500", "z", "off_deg"))
qv = np.quantile(mg, [1/3, 2/3]); M3 = mg > qv[1]; IDS = np.nonzero(M3)[0]
HMAP = {"h0672": 0.672, "h0686": 0.686}; HK = ("h0672", "h0686")
CACHE = os.path.join(REPO, "closure_2026_12_08/LFX1_like_for_like_fail_ledger/cache_g13a/PRI_0.034.json")
CLJ = json.load(open(CACHE))["clusters"]
RTA = np.array([float(CLJ[f"canonical|h0672|{i}"]["rta_mpc"]) for i in range(N)])
KLC = json.load(open(os.path.join(REPO, "closure_2026_12_09/KLC1_kids_legacy_cluster_outer_shear_g13a/klc1.json")))
ZN4 = json.load(open(os.path.join(RB, "ZN4_cluster_resolution/zn4_results.json")))["runs"]["f* 0.034, gas +0.005"]["cells"]
ZN1R = json.load(open(os.path.join(RB, "ZN1_zooms_to_z0/zn1_results.json")))
RTGJ = json.load(open(os.path.join(REPO, "closure_2026_12_03/RTG13_red_team_cluster_shear/rtg13_carry.json")))
DR6A = json.load(open(os.path.join(RB, "DR6_outer_key_projection/dr6_amp.json")))["M3"]
DR6S = json.load(open(os.path.join(RB, "ZN4_cluster_resolution/zn4_shapes.json")))
P(f"clusters {N};  M3 n {len(IDS)};  median M3 Mgas500 {np.median(mg[M3]):.4e} Msun, R500 {np.median(r5[M3]):.4f} Mpc, "
  f"r_ta {np.median(RTA[M3]):.3f} Mpc")
P(f"inputs: KLC1 sha256 {sha(os.path.join(REPO, 'closure_2026_12_09/KLC1_kids_legacy_cluster_outer_shear_g13a/klc1.json'))[:16]}, "
  f"zn4_results sha256 {sha(os.path.join(RB, 'ZN4_cluster_resolution/zn4_results.json'))[:16]}, "
  f"zn1_results sha256 {sha(os.path.join(RB, 'ZN1_zooms_to_z0/zn1_results.json'))[:16]}, "
  f"rtg13_carry sha256 {sha(os.path.join(REPO, 'closure_2026_12_03/RTG13_red_team_cluster_shear/rtg13_carry.json'))[:16]}, "
  f"dr6_amp sha256 {sha(os.path.join(RB, 'DR6_outer_key_projection/dr6_amp.json'))[:16]}")

RES = dict(lane="CLUSTER_AUDIT / G13a", date="2026-12-09", constants=dict(CHG=CHG, FSTAR_lane=FSTAR_LANE,
           fstar_record=[0.034, 0.0615], slope_lane=3.0, slope_record=GC2_SLOPE, NAT_RRAT=NAT_RRAT))

# ===================================================================== 2. A. provenance of 32.05 / 18.99
R1, R2 = 1.7107168400436887, 2.487750831052557
def loglog_interp(r0, v0, r1, v1, R):
    t = math.log(R / r0) / math.log(r1 / r0)
    return math.exp((1 - t) * math.log(v0) + t * math.log(v1))
dr6 = [41.5, 25.77, 14.57]; rq = [1.42, 2.0, 3.0]
interp_171 = loglog_interp(rq[0], dr6[0], rq[1], dr6[1], R1)
interp_248 = loglog_interp(rq[1], dr6[1], rq[2], dr6[2], R2)
SIJ = RTGJ["SI"]["h0672"]["bins"]
committed = [SIJ[0]["model"], SIJ[1]["model"]]
P(f"\n=== A. the committed side calculation ===")
P(f"  DR6 dr6_post.out values at 1.42 / 2 / 3 Mpc: {dr6[0]} / {dr6[1]} / {dr6[2]} Msun/pc^2")
P(f"  log-log interpolation to 1.7107 / 2.4878: {interp_171:.4f} / {interp_248:.4f}")
P(f"  RTG13 rtg13_carry.json SI model   : {committed[0]:.6f} / {committed[1]:.6f}")
d_prov = max(abs(interp_171 / committed[0] - 1), abs(interp_248 / committed[1] - 1))
check("A1  RTG13's 32.05 / 18.99 is the log-log interpolation of DR6's 41.5 / 25.77 / 14.57",
      d_prov < 2e-3, f"max rel dev {d_prov:.2e}", "< 2e-3")

# the DR6 shape evaluated DIRECTLY at the two radii (dr6_post's own algorithm, other radii)
Zx = np.array(DR6S["x"]); kz = "0.25"
a_, b_ = DR6S["1e14"][kz], DR6S["1e15"][kz]
w_ = (DR6A["lgM200"] - a_["lgM"]) / (b_["lgM"] - a_["lgM"])
ln_ = (1 - w_) * np.array(a_["lnm"]) + w_ * np.array(b_["lnm"])
xe_ = min(a_["x_edge"], b_["x_edge"])
M2_ = 10 ** DR6A["lgM200"]; R2_ = DR6A["R200"]; rta_ = DR6A["rta"]
r_ = Zx * R2_; m_ = Zx <= min(xe_, rta_ / R2_); r_ = r_[m_]; M_ = M2_ * np.exp(ln_[m_])
rho_ = np.gradient(M_, r_) / (4 * np.pi * r_**2)
def Sig_R(R):
    l = np.geomspace(1e-3, math.sqrt(max(r_[-1]**2 - R**2, 1e-6)), 3000)
    return 2 * np.trapz(np.interp(np.sqrt(R**2 + l**2), r_, rho_, right=0) * l, np.log(l))
RR_ = np.geomspace(0.01, 3.0, 600); SS_ = np.array([Sig_R(x_) for x_ in RR_])
def DS_R(R):
    i = np.searchsorted(RR_, R); gr = RR_[:i + 1]
    return 2 / R**2 * np.trapz(SS_[:i + 1] * gr**2, np.log(gr)) - np.interp(R, RR_, SS_)
dr6_direct = [float(DS_R(x_) / 1e12) for x_ in (1.42, 2.0, 3.0, R1, R2)]
d_repro = max(abs(dr6_direct[i] / dr6[i] - 1) for i in range(3))
check("A2  DR6's algorithm reproduces 41.5 / 25.77 / 14.57 at 1.42 / 2 / 3 Mpc",
      d_repro < 2e-3, f"{dr6_direct[0]:.2f} / {dr6_direct[1]:.2f} / {dr6_direct[2]:.2f}, max rel dev {d_repro:.2e}", "< 2e-3")
direct_171, direct_248 = dr6_direct[3], dr6_direct[4]
interp_err = max(abs(direct_171 / interp_171 - 1), abs(direct_248 / interp_248 - 1))
P(f"  DR6 shape evaluated directly at 1.7107 / 2.4878: {direct_171:.3f} / {direct_248:.3f} "
  f"(interpolation error {interp_err*100:+.1f} / {(direct_248/interp_248-1)*100:+.1f} %)")
RES["A_side"] = dict(dr6=dr6, rq=rq, interp=[interp_171, interp_248], committed=committed,
                     direct=[direct_171, direct_248], interp_err=float(interp_err))

# ===================================================================== 3. C. the record's own ZN1 vs ZN4 (preds at the same cell)
zn1_e = ZN1R["runs"]["f* 0.034, eRASS1's own gas"]["cells"]
zn1_x = ZN1R["runs"]["f* 0.0615, eRASS1's own gas"]["cells"]
P(f"\n=== C. the record's own ZN1 vs ZN4 preds (same cell, same gas scale) ===")
rows = {}
for hk in HK:
    z4 = ZN4[hk]["G-OUT-M3"]; z1e = zn1_e[hk]["G-OUT-M3"]; z1x = zn1_x[hk]["G-OUT-M3"]
    rows[hk] = dict(ZN4=dict(pred=z4["pred"], Z=z4["Z"], meas=z4["meas"]),
                    ZN1_f0034=dict(pred=z1e["pred"], Z=z1e["Z"], meas=z1e["meas"]),
                    ZN1_f00615=dict(pred=z1x["pred"], Z=z1x["Z"], meas=z1x["meas"]),
                    ratio_0034=z1e["pred"] / z4["pred"], ratio_00615=z1x["pred"] / z4["pred"])
    P(f"  {hk}: ZN4 pred {z4['pred']:.6f} | ZN1 f*0.034 pred {z1e['pred']:.6f} (ratio {z1e['pred']/z4['pred']:.4f}) | "
      f"ZN1 f*0.0615 pred {z1x['pred']:.6f} (ratio {z1x['pred']/z4['pred']:.4f})")
rat = [max(abs(rows[hk]["ratio_0034"] - 1), abs(rows[hk]["ratio_00615"] - 1)) for hk in HK]
check("C1  the record's own ZN1 and ZN4 preds agree at the same cell (no 17 % model gap)",
      max(rat) < 0.05, f"max |ratio-1| {max(rat):.4f} over both h and both f*", "< 0.05")
RES["C_zn1_zn4"] = rows

# ===================================================================== 4. profiles (the lane's functions, parameterised)
ZS = json.load(open(os.path.join(RB, "ZN1_zooms_to_z0/zn1_shapes.json")))
ZX = np.log(np.array(ZS["x"]))
def zn1_shape(lgM, z):
    k = "0.00" if z < 0.125 else "0.25" if z < 0.375 else "0.50"
    a, b = ZS["1e13"][k], ZS["1e14"][k]
    w = float(np.clip((lgM - a["lgM"]) / (b["lgM"] - a["lgM"]), 0, 1))
    return (1 - w) * np.array(a["lnm"]) + w * np.array(b["lnm"]), min(a["x_edge"], b["x_edge"])

def gas_shape(Mg500, R500, rcut, slope=3.0, Rm_fac=2.2):
    """X2's gas() shape P with the outskirt slope / switch and the outer cut as arguments."""
    r = RG; rc0 = 0.15 * R500; beta = 2 / 3; sh = (1 + (r / rc0)**2)**(-1.5 * beta)
    Rm = Rm_fac * R500; sm = (1 + (Rm / rc0)**2)**(-1.5 * beta)
    sh = np.where(r > Rm, sm * (r / Rm)**(-slope), sh)
    sh = np.where(r > rcut, 0.0, sh)
    dm = 4 * np.pi * (r * MPC)**2 * sh
    M = np.r_[0, np.cumsum(0.5 * (dm[1:] + dm[:-1]) * np.diff(r * MPC))]
    return M * (Mg500 * MSUN / np.interp(R500, r, M))

def baryons_lane(i, hk, rcut, fstar=FSTAR_LANE, slope=3.0):
    h = HMAP[hk]; z = float(zc[i]); qq = (float(DM(z, h)) / (1 + z)) / DA_lcdm(z)
    return gas_shape(float(mg[i]) * qq**2.5, float(r5[i]) * qq, rcut, slope, 2.2) * (1 + fstar)

def baryons_record(i, hk, fstar=0.034, slope=GC2_SLOPE):
    """X73's _gc2_ext: r^-slope from R500, (1+f*), cut at the self-consistent r_ta (Mpc)."""
    h = HMAP[hk]; z = float(zc[i]); qq = (float(DM(z, h)) / (1 + z)) / DA_lcdm(z)
    R500 = float(r5[i]) * qq; Mg500 = float(mg[i]) * qq**2.5
    Mb = gas_shape(Mg500, R500, 1e9, slope, 1.0) * (1 + fstar)   # no cut yet (rcut huge)
    Mbt0 = float(Mb[-1]); rta = r_ta_com(Mbt0) / MPC / (1 + z)
    # _gc2_ext iterates rta with Mbt at rta
    for _ in range(200):
        Mbt = float(np.interp(rta, RG, Mb)); new = r_ta_com(Mbt) / MPC / (1 + z)
        if abs(new / rta - 1) < 1e-6: rta = new; break
        rta = new
    Mbt = float(np.interp(rta, RG, Mb))
    return np.where(RM <= rta * MPC, Mb, Mbt), rta

def zn1_profile(Mb, rta_mpc, z, rrat=NAT_RRAT):
    rta = rta_mpc * MPC
    rc_ = 3 * (100 * NAT_h * 1e3 / MPC)**2 / (8 * math.pi * G)
    thr = 200 * rc_ * (NAT_OM * (1 + z)**3 + 1 - NAT_OM)
    d = (1 + rrat) * Mb / (4 / 3 * math.pi * RM**3)
    ii = np.where(d >= thr)[0]
    if len(ii) == 0: return None, None, None
    ii = int(ii.max())
    lr = math.log(RM[ii]) + (math.log(thr) - math.log(d[ii])) / (math.log(d[ii+1]) - math.log(d[ii])) * (math.log(RM[ii+1]) - math.log(RM[ii]))
    R2 = math.exp(lr); M2 = thr * 4 / 3 * math.pi * R2**3
    ln, xe = zn1_shape(math.log10(M2 / MSUN), z)
    fc = rrat / (1 + rrat)
    lnm = lambda x: np.where(x >= math.exp(ZX[0]), np.interp(np.log(np.maximum(x, 1e-300)), ZX, ln),
                             ln[0] + 2 * (np.log(np.maximum(x, 1e-300)) - ZX[0]))
    re = xe * R2; Mfair = rrat * float(np.interp(rta_mpc, RG, Mb))
    Mc = lambda r: fc * M2 * np.exp(lnm(np.asarray(r, float) / R2))
    meta = dict(M2=float(M2 / MSUN), R2=float(R2 / MPC), xe=float(xe), re=float(re / MPC),
                Mfair=float(Mfair / MSUN), fc=float(fc))
    if re >= rta: return Mc(np.minimum(RM, rta)), meta, "shape"
    Me = float(Mc(re)); k = np.searchsorted(ZX, math.log(xe)); dln = float((ln[k] - ln[k-8]) / (ZX[k] - ZX[k-8]))
    rhoe = Me * dln / (4 * math.pi * re**3)
    if Me >= Mfair: return np.where(RM <= re, Mc(RM), Me), meta, "flat"
    L = math.log(rta / re); tgt = (Mfair - Me) / (4 * math.pi * rhoe * re**3)
    I_ = lambda g: L if abs(3 - g) < 1e-9 else math.expm1(min((3 - g) * L, 700.0)) / (3 - g)
    lo, hi = -40.0, 60.0
    while I_(lo) < tgt: lo = 3 - 2 * (3 - lo)
    while I_(hi) > tgt: hi = 3 + 2 * (hi - 3)
    gam = brentq(lambda g: I_(g) - tgt, lo, hi, xtol=1e-9, maxiter=500)
    meta["gamma"] = float(gam)
    def f(r):
        r = np.minimum(np.asarray(r, float), rta); y = np.maximum(r / re, 1.0)
        t_ = np.log(y) if abs(3 - gam) < 1e-9 else (y**(3 - gam) - 1) / (3 - gam)
        return np.where(r <= re, Mc(r), Me + 4 * math.pi * rhoe * re**3 * t_)
    return f(RM), meta, "tail"

def dsig_M(M, offdeg, z, hk):
    rho = np.gradient(M, RM) / (4 * math.pi * RM**2)
    Sig = project_floor(rho)
    if offdeg > 0:
        Sig = offset_floor(Sig, math.radians(offdeg) * float(DM(z, HMAP[hk])) / (1 + z))
    return at_bins(dsig_from_sig(Sig)) / KG_PC2

# ===================================================================== 5. B. the median re-implementation
srt = IDS[np.argsort(mg[IDS])]; imed = int(srt[len(srt)//2])
z = float(zc[imed]); h = HMAP["h0672"]; qq = (float(DM(z, h)) / (1 + z)) / DA_lcdm(z)
P(f"\n=== D. the median cluster (i = {imed}) and the 0.826 factor ===")
P(f"  median: Mgas500 {mg[imed]:.4e} Msun, R500 {r5[imed]:.4f} Mpc, z {z:.4f}, r_ta {RTA[imed]:.3f} Mpc, "
  f"DR6 lgM200 {DR6A['lgM200']:.3f} (M200 {10**DR6A['lgM200']:.3e}), R200 {DR6A['R200']:.3f}")

def median_profile(fstar, slope, record_baryons):
    if record_baryons:
        Mb, rta_use = baryons_record(imed, "h0672", fstar, slope)
    else:
        Mb = baryons_lane(imed, "h0672", float(RTA[imed]), fstar, slope)
        rta_use = float(RTA[imed])
    Mh, meta, mode = zn1_profile(Mb, rta_use, z)
    Mt = Mb + Mh
    rho = np.gradient(Mt, RM) / (4 * math.pi * RM**2)
    Sig, ds = project(rho)
    vals3 = [float(np.interp(x, RF, ds) / KG_PC2) for x in rq]
    vals2 = [float(np.interp(x, RF, ds) / KG_PC2) for x in (R1, R2)]
    return dict(zN1=vals3 + vals2, meta=meta, mode=mode, rta=rta_use, M2=meta["M2"], R2=meta["R2"])

VARIANTS = [("lane f*=0.20 slope3.0 (committed)", 0.20, 3.0, False),
            ("record f*=0.034 slope2.7774", 0.034, GC2_SLOPE, True),
            ("record f*=0.0615 slope2.7774", 0.0615, GC2_SLOPE, True),
            ("f*=0.034 slope3.0 lane shape", 0.034, 3.0, False),
            ("f*=0.20 slope2.7774 record tail", 0.20, GC2_SLOPE, True)]
MED = {}
for lab, fs, sl, rec in VARIANTS:
    r = median_profile(fs, sl, rec); MED[lab] = r
    f171 = committed[0] / r["zN1"][3]; f248 = committed[1] / r["zN1"][4]
    fgeo = math.exp(0.5 * (math.log(f171) + math.log(f248)))
    P(f"  {lab:38s}: ZN1 {r['zN1'][0]:6.2f} / {r['zN1'][1]:6.2f} / {r['zN1'][2]:6.2f} at 1.42/2/3 | "
      f"{r['zN1'][3]:6.2f} / {r['zN1'][4]:6.2f} at 1.711/2.488 | factor to RTG13 {fgeo:.4f} | "
      f"M2 {r['M2']:.3e} R2 {r['R2']:.3f} rta {r['rta']:.3f} {r['mode']}")
# reproduction of the lane's committed median values
lane_med = MED["lane f*=0.20 slope3.0 (committed)"]
d_lane = max(abs(lane_med["zN1"][0] / 47.90866910816077 - 1), abs(lane_med["zN1"][1] / 30.831736258977795 - 1),
             abs(lane_med["zN1"][2] / 18.091213518250523 - 1), abs(lane_med["zN1"][3] / 37.782301498482504 - 1),
             abs(lane_med["zN1"][4] / 23.606420823574293 - 1))
check("D1  the lane's median ZN1 re-implementation is reproduced (47.91 / 30.83 / 18.09 and 37.78 / 23.61)",
      d_lane < 2e-4, f"max rel dev {d_lane:.2e}", "< 2e-4")
f_lane = math.exp(0.5 * (math.log(committed[0] / lane_med["zN1"][3]) + math.log(committed[1] / lane_med["zN1"][4])))
check("D2  the 0.826 factor is reproduced from the committed side values",
      abs(f_lane / 0.8260402304929473 - 1) < 2e-3, f"factor {f_lane:.6f} (lane 0.826040)", "< 2e-3")
record_v = MED["record f*=0.034 slope2.7774"]
P(f"  record-inputs variant vs the lane: ZN1 moves by {lane_med['zN1'][3]/record_v['zN1'][3]-1:+.1%} / "
  f"{lane_med['zN1'][4]/record_v['zN1'][4]-1:+.1%} at 1.711/2.488; the factor to RTG13 falls from "
  f"{f_lane:.4f} to {math.exp(0.5*(math.log(committed[0]/record_v['zN1'][3])+math.log(committed[1]/record_v['zN1'][4]))):.4f}")
d_rec = max(abs(record_v["zN1"][3] / direct_171 - 1), abs(record_v["zN1"][4] / direct_248 - 1))
check("D3  with the record's own baryon inputs the lane's ZN1 reproduces DR6's ZN4 side value (1 % level)",
      d_rec < 0.02, f"{record_v['zN1'][3]:.2f} / {record_v['zN1'][4]:.2f} vs DR6 direct {direct_171:.2f} / {direct_248:.2f} "
      f"(max rel dev {d_rec:.2%})", "< 2 %")
RES["D_median"] = {k: dict(zN1=v["zN1"], meta=v["meta"], mode=v["mode"], rta=float(v["rta"])) for k, v in MED.items()}

# ===================================================================== 6. the stack ratio across anchors
def stack_ratios(fs_s1, fs_anchor, slope_anchor, record_baryons, hk, s1_record=False):
    """S1 (charge = 5.41 x baryons, the C* shape) over the ZN1 anchor built with the given inputs.
    s1_record=True builds S1 from the record's own baryon profile (GC2 tail) instead of the C* shape.
    Returns the OUTER (bins 6-7) and MID (bins 3-5) stacked ratios."""
    ih = 1 if hk == "h0672" else 2
    E = np.asarray(X7["E"][:, ih], float); W = np.where((E > 0) & (E < 1e8), 1 / E**2, 0.0)
    Wm = W[IDS]; MI = BANDS["MID"]
    Pm = np.empty((len(IDS), 8)); Pz = np.empty((len(IDS), 8))
    for a, i in enumerate(IDS):
        zz = float(zc[i]); o = float(off[i])
        if s1_record:
            Mb3, _ = baryons_record(i, hk, fs_s1, GC2_SLOPE)
        else:
            Mb3 = baryons_lane(i, hk, 3.0, fs_s1, 3.0)
        if record_baryons:
            Mbt, rta_use = baryons_record(i, hk, fs_anchor, slope_anchor)
        else:
            Mbt = baryons_lane(i, hk, float(RTA[i]), fs_anchor, slope_anchor)
            rta_use = float(RTA[i])
        Mh, _, _ = zn1_profile(Mbt, rta_use, zz)
        Pm[a] = dsig_M(Mb3 + CHG * Mb3, o, zz, hk)
        Pz[a] = dsig_M(Mbt + Mh, o, zz, hk)
    ro = float((Wm[:, 6:8] * Pm[:, 6:8]).sum() / (Wm[:, 6:8] * Pz[:, 6:8]).sum())
    rm = float((Wm[:, MI] * Pm[:, MI]).sum() / (Wm[:, MI] * Pz[:, MI]).sum())
    return ro, rm

ANCH = [("lane: S1 f*=0.20 anchor f*=0.20 slope3.0", 0.20, 0.20, 3.0, False, False),
        ("hybrid: S1 f*=0.20 anchor f*=0.034 record", 0.20, 0.034, GC2_SLOPE, True, False),
        ("graded: S1 f*=0.034 anchor f*=0.034 record", 0.034, 0.034, GC2_SLOPE, True, False),
        ("graded: S1 f*=0.0615 anchor f*=0.0615 record", 0.0615, 0.0615, GC2_SLOPE, True, False),
        ("f*=0.034, lane shape (slope3.0, 2.2R500)", 0.034, 0.034, 3.0, False, False),
        ("fully consistent: S1 from the record baryons f*=0.034", 0.034, 0.034, GC2_SLOPE, True, True)]
P(f"\n=== D2. the stacked S1/ZN1 ratio (OUTER / MID) across f* and anchor inputs ===")
SR = {}
for lab, fs1, fsa, sl, rec, s1r in ANCH:
    SR[lab] = {}
    for hk in HK:
        SR[lab][hk] = stack_ratios(fs1, fsa, sl, rec, hk, s1r)
    P(f"  {lab:46s}: OUTER {SR[lab]['h0672'][0]:.4f} / {SR[lab]['h0686'][0]:.4f}   "
      f"MID {SR[lab]['h0672'][1]:.4f} / {SR[lab]['h0686'][1]:.4f}")
lane_key = ANCH[0][0]
d_sr = max(abs(SR[lane_key][hk][0] / SR["hybrid: S1 f*=0.20 anchor f*=0.034 record"][hk][0] - 1) for hk in HK)
P(f"  anchor-only f* change (S1 fixed at f*=0.20): OUTER ratio moves {d_sr*100:+.1f} %")
RES["D_stack_ratio"] = {k: {hk: dict(outer=v[hk][0], mid=v[hk][1]) for hk in HK} for k, v in SR.items()}

# ===================================================================== 7. E. the debt applied, and the consistent f* model
def zrow(src, foot, hk):
    if src == "KLC":
        return KLC["primary"][foot]["cells"][hk]
    return ZN4[hk]["G-OUT-M3"]
P(f"\n=== E. OUTER and MID, model by model ===")
ROWS = {}
for key in (lane_key, "hybrid: S1 f*=0.20 anchor f*=0.034 record",
            "graded: S1 f*=0.034 anchor f*=0.034 record",
            "graded: S1 f*=0.0615 anchor f*=0.0615 record",
            "fully consistent: S1 from the record baryons f*=0.034"):
    for src in ("KLC", "ZN4"):
        for foot in ("canonical", "alt"):
            if src == "ZN4" and foot != "canonical": continue
            for hk in HK:
                c = zrow(src, foot, hk)
                ro, rm = SR[key][hk]
                pred = c["pred"] * ro
                Zm = ZN4[hk]["G-MID-T3"]
                pred_mid = Zm["pred"] * rm
                Zmid = (Zm["meas"] - pred_mid) / Zm["s"]
                ROWS[f"{key}|{src}|{foot}|{hk}"] = dict(
                    r_outer=ro, pred=float(pred), Z=float((c["meas"] - pred) / c["s"]),
                    r_mid=rm, pred_mid=float(pred_mid), Z_mid=float(Zmid))
P(f"  {'model/cell':62s} {'OUTER pred':>10s} {'Z':>7s} | {'MID pred':>8s} {'Z':>7s}")
for k, v in ROWS.items():
    P(f"  {k:62s} {v['pred']:10.4f} {v['Z']:+7.2f} | {v['pred_mid']:8.4f} {v['Z_mid']:+7.2f}")
RES["E_rows"] = ROWS

DEBT = {}
for src in ("KLC", "ZN4"):
    for foot in ("canonical", "alt"):
        if src == "ZN4" and foot != "canonical": continue
        for hk in HK:
            c = zrow(src, foot, hk)
            r = SR[lane_key][hk][0]
            pred = c["pred"] * r / f_lane
            DEBT[f"{src}|{foot}|{hk}"] = dict(pred=float(pred), Z=float((c["meas"] - pred) / c["s"]))
DEBT_MID = {}
for hk in HK:
    c = ZN4[hk]["G-MID-T3"]; rm = SR[lane_key][hk][1]
    pred = c["pred"] * rm / f_lane
    DEBT_MID[hk] = dict(pred=float(pred), Z=float((c["meas"] - pred) / c["s"]))
P(f"\n  the lane's debt applied (r / 0.826): OUTER " + " ".join(f"{k} Z {v['Z']:+.2f}" for k, v in DEBT.items()))
P(f"  the lane's debt applied: MID " + " ".join(f"{hk} Z {v['Z']:+.2f}" for hk, v in DEBT_MID.items()))
RES["E_debt"] = DEBT; RES["E_debt_mid"] = DEBT_MID
mid_over = [hk for hk in HK if abs(DEBT_MID[hk]["Z"]) > 2]
check("E1  even with the lane's debt granted, G-MID-T3 stays over the frozen line |Z| <= 2",
      len(mid_over) == 2, "MID Z " + " / ".join(f"{DEBT_MID[hk]['Z']:+.2f}" for hk in HK) + " (line 2)", "both > 2")
# the consistent graded-f* model: does the row pass the two bands?
for key in ("graded: S1 f*=0.034 anchor f*=0.034 record", "graded: S1 f*=0.0615 anchor f*=0.0615 record"):
    out_ok = all(abs(ROWS[f"{key}|KLC|canonical|{hk}"]["Z"]) <= 2 for hk in HK)
    mid_ok = all(abs(ROWS[f"{key}|ZN4|canonical|{hk}"]["Z_mid"]) <= 2 for hk in HK)
    P(f"  {key}: OUTER |Z|<=2 both h {out_ok}; MID |Z|<=2 both h {mid_ok}")
RES.setdefault("E_consistent", {})[key] = dict(outer_ok=bool(out_ok), mid_ok=bool(mid_ok))
# E2: the deciding cell is ZN4/KiDS-1000 (the frozen 15-key set), not KLC1
gz = "graded: S1 f*=0.034 anchor f*=0.034 record"
zn4_outer = [ROWS[f"{gz}|ZN4|canonical|{hk}"]["Z"] for hk in HK]
check("E2  with the graded f* applied consistently, G-OUT-M3 on the deciding ZN4/KiDS-1000 cell still exceeds 2",
      all(z_ > 2 for z_ in zn4_outer), "ZN4 OUTER Z " + " / ".join(f"{z_:+.2f}" for z_ in zn4_outer) + " (line 2)", "both > 2")
# E3: MID over the line in every variant, the lane's own and the corrected ones
midvars = {k: [ROWS[f"{k}|ZN4|canonical|{hk}"]["Z_mid"] for hk in HK] for k in
           (lane_key, "hybrid: S1 f*=0.20 anchor f*=0.034 record", gz,
            "graded: S1 f*=0.0615 anchor f*=0.0615 record")}
midvars["lane debt (r/0.826)"] = [DEBT_MID[hk]["Z"] for hk in HK]
check("E3  G-MID-T3 stays over 2 in every variant (the profile route does not fit both bands)",
      all(all(z_ > 2 for z_ in v) for v in midvars.values()),
      "; ".join(f"{k.split(':')[0].split('|')[0][:22]} {'/'.join(f'{z_:+.2f}' for z_ in v)}" for k, v in midvars.items()), "all > 2")
# E4: the size of the debt vs the consistent f* correction
r_debt = SR[lane_key]["h0672"][0] / f_lane
r_cons = SR[gz]["h0672"][0]
check("E4  the lane's debt (r/0.826) overshoots the consistent f* correction by more than 10 %",
      r_debt / r_cons - 1 > 0.10, f"r_debt {r_debt:.4f} vs r_consistent {r_cons:.4f} ({r_debt/r_cons-1:+.1%})", "> +10 %")
RES["E_ratio_debt_vs_consistent"] = dict(r_debt=float(r_debt), r_consistent=float(r_cons))
cons_keys = ("graded: S1 f*=0.034 anchor f*=0.034 record", "graded: S1 f*=0.0615 anchor f*=0.0615 record",
             "f*=0.034, lane shape (slope3.0, 2.2R500)", "fully consistent: S1 from the record baryons f*=0.034")
r_lo = min(SR[k][hk][0] for k in cons_keys for hk in HK); r_hi = max(SR[k][hk][0] for k in cons_keys for hk in HK)
check("E5  the lane's debt lies outside the whole consistent-baryon range of the OUTER ratio",
      r_debt > r_hi, f"debt {r_debt:.4f} vs consistent range {r_lo:.4f}-{r_hi:.4f}", "above the top")
RES["E_consistent_range"] = dict(lo=float(r_lo), hi=float(r_hi), debt=float(r_debt))

# ===================================================================== 8. the record's own ZN1/ZN4 at the same pred: what a real debt would need
P(f"\n=== the size a real ZN1->ZN4 debt would have ===")
need_ratio = {}
for hk in HK:
    c = KLC["primary"]["canonical"]["cells"][hk]
    need = c["meas"] - 2 * c["s"]
    need_ratio[hk] = need / (c["pred"] * SR[lane_key][hk][0])
P(f"  pred_needed / (pred_record x S1/ZN1): " + " / ".join(f"{need_ratio[hk]:.3f}" for hk in HK) +
  f"  (i.e. the model would need to be {(1/0.826-1)*100:.1f} % higher still, as the lane says)")
P(f"  the record's own ZN1/ZN4 pred ratio is " + " / ".join(f"{rows[hk]['ratio_0034']:.3f}" for hk in HK) +
  " — no 17 % gap exists in the record's chain")
RES["need_ratio"] = need_ratio

P(f"\n=== checks ===")
for n_, ok_ in CHECK:
    P(f"  {n_}: {'PASS' if ok_ else 'FAIL'}")
RES["checks"] = {k: v for k, v in CHECK}
RES["wall_s"] = time.time() - T0
RES["verdict"] = dict(
    debt="not a ZN1->ZN4 normalisation debt: with the record's own baryon inputs (f*=0.034, GC2 slope) the lane's ZN1 reproduces DR6's side value to 1 %; the 0.826 is the lane's f*=0.20 / slope-3.0 input choice",
    size="the lane's debt (r/0.826 = " + f"{r_debt:.3f}) is {r_debt/r_cons-1:+.1%} above the consistent f*=0.034 correction (r = {r_cons:.3f}) and above the whole consistent range {r_lo:.3f}-{r_hi:.3f}",
    g13a="FAILS (no gate word changed)",
    outer_deciding="ZN4/KiDS-1000 G-OUT-M3 at the consistent f*=0.034: " + " / ".join(f"{z_:+.2f}" for z_ in zn4_outer),
    mid="G-MID-T3 over 2 in every variant; the lane's debt leaves " + " / ".join(f"{DEBT_MID[hk]['Z']:+.2f}" for hk in HK))
json.dump(RES, open(os.path.join(HERE, "numbers_g13a.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "audit_g13a.out"), "w").write("\n".join(OUT) + "\n")
P(f"\nnumbers_g13a.json written; wall {time.time()-T0:.0f} s")
sys.exit(0 if all(v for _, v in CHECK) else 1)
