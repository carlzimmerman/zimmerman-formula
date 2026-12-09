#!/usr/bin/env python3
"""G13A_FIRST -- the cluster outer shear from the cold sector's charge profile + the self-gravity
band-pass, not from the OSK1/CRL1 multiplier.

Lane 2 of Wave 7 (deepseek_push/AGENTS_2026_12_09_WAVE7/WAVE7_BRIEF.md).
No network.  Reads only committed files.  kappa = 1/2 and 5.41 are FITTED; footings are never
pooled; no gate word changes.

WHAT IS COMPUTED
----------------
Form B's charge is locked to the baryon current (J^mu = |q| u^mu, conservation exact), so its
density profile is the cluster's baryon profile at 5.41 charge per baryon.  The lane carries

  ZN1  the record's own native z = 0 charge profile (zn1_def.py: fair-share M200 from the baryon
       profile, the simulated ln M(x) shape from zn1_shapes.json, fc = R/(1+R), a power-law tail to
       r_ta), re-implemented here read-only and checked against ZN4's committed pred;
  S1   charge = 5.41 x baryons in the C* gas shape (r^-3 beyond 2.2 R500), cut at 3 Mpc;
  S1t  the same, carried to the cluster's own turnaround radius (LFX1's committed rta_mpc);
  S2   the record's settled component (F1's cold_mass: NFW c* = 0.40 against the self-consistent
       R200c of Mb(1 + 5.364)), rescaled to 5.41;
  G0   charge = 5.41 x baryons without the r^-3 outskirt (a shape bracket).

Gravity is Newton on baryons + charge (the fully screened limit), AQUAL on the same (the unscreened
limit), or the band-pass  g = gN,tot + S(q)(AQUAL(gN,tot) - gN,tot)  and its two variants, with
q = g_self(R)/g_ext and S(q) = q^n/(q1^n+q^n) * q2^n/(q2^n+q^n), n = 8, q1 = 0.16, q2 = 4.

THE COMPARISON IS ANCHORED, NOT ABSOLUTE
----------------------------------------
Every model's predicted amplitude is read against the record's OWN charge profile:
      pred_X = pred_record x [sum w P_X / sum w P_ZN1],
so the grader's template normalisation cancels exactly and the only quantity is the profile change.
pred_record is ZN4's committed 1.040287 / 1.021575 (KiDS-1000) and KLC1's 1.037557 / 1.019302
(KiDS-Legacy).  K0 reports how well this lane's ZN1 re-implementation reproduces pred_record.

Outputs: g13a_first.out (log), numbers.json.  Exit 0 if every check passes, 1 otherwise.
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
T0 = time.time()

# ===================================================================== 0. committed kernels
F1SRC = os.path.join(RB, "F1_cluster_cores", "f1_cluster_cores.py")
TXT = open(F1SRC).read()
def cut(a, b, t=None):
    t = TXT if t is None else t
    i = t.index(a); j = t.index(b, i); return t[i:j]
CHECK = []
def check(name, ok, val, thr):
    CHECK.append((name, bool(ok))); P(f"{name} {'PASS' if ok else 'FAIL'}   {val}    [{thr}]")
def say(*a): pass
NS = {"np": np, "os": os, "sys": sys, "REPO": REPO, "_trap": np.trapz, "check": check, "say": say,
      "PchipInterpolator": PchipInterpolator, "fits": None}
exec(cut("G = 6.674e-11", "# ---------------------------------------------------------------- sources"), NS)
exec(cut("EDGES = np.logspace", "def gather("), NS)
exec(cut("RG = np.logspace(-3", "# SIS self-test (K4)"), NS)
G, MSUN, MPC, KG_PC2, A0 = NS["G"], NS["MSUN"], NS["MPC"], NS["KG_PC2"], NS["A0"]
RG, RF, UU, RC, BANDS = NS["RG"], NS["RF"], NS["UU"], NS["RC"], NS["BANDS"]
project, offset, dsig_from_sig, at_bins = NS["project"], NS["offset"], NS["dsig_from_sig"], NS["at_bins"]
g_aqual_sph, DM, DA_lcdm = NS["g_aqual_sph"], NS["DM"], NS["DA_lcdm"]
RM = RG * MPC
P(f"G13A_FIRST   {time.strftime('%Y-%m-%d %H:%M')}")
P(f"F1 kernels exec'd read-only from {os.path.relpath(F1SRC, REPO)}  sha256 {sha(F1SRC)[:16]}")
P("kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  No network.  Adopts nothing; changes no gate word.")
X2SRC = os.path.join(RB, "X2_cluster_outskirts", "x2_cluster_outskirts.py")
T2 = open(X2SRC).read()
N2 = {"np": np, "_trap": np.trapz, "RF": RF, "RG": RG, "UU": UU, "RC": RC, "MPC": MPC, "MSUN": MSUN, "G": G}
exec(cut("def project_floor(rho, r=RG):", "def offset_floor(Sig, d):", T2), N2)
exec(cut("def offset_floor(Sig, d):", "def sig_bins(Sig):", T2), N2)
project_floor, offset_floor = N2["project_floor"], N2["offset_floor"]
P(f"X2 projector exec'd read-only from {os.path.relpath(X2SRC, REPO)}  sha256 {sha(X2SRC)[:16]}")

CHG = 5.41; FSTAR = 0.20; Q1, Q2, NE = 0.16, 4.0, 8.0
NAT_OM, NAT_h, NAT_wb = 0.2976016, 0.6856427, 0.0223081     # GC2/X74's native cosmology
NAT_OB = NAT_wb / NAT_h**2; NAT_RRAT = (NAT_OM - NAT_OB) / NAT_OB
def Sbp(q, q1=Q1, q2=Q2, n=NE):
    q = np.maximum(np.asarray(q, float), 0.0)
    return q**n / (q1**n + q**n) * q2**n / (q2**n + q**n)

# ===================================================================== 1. committed data
Z2 = np.load(os.path.join(RB, "X2_cluster_outskirts", "x2_replay_percluster.npz"))
X7 = np.load(os.path.join(RB, "X7_cluster_core_significance", "x7_measure_percluster.npz"))
X7J = json.load(open(os.path.join(RB, "X7_cluster_core_significance", "x7_analysis_results.json")))
N = len(Z2["z"])
mg, r5, zc, off = (np.asarray(Z2[k], float) for k in ("Mgas500", "R500", "z", "off_deg"))
qv = np.quantile(mg, [1/3, 2/3]); M3 = mg > qv[1]; IDS = np.nonzero(M3)[0]
HMAP = {"h0672": 0.672, "h0686": 0.686}; HK = ("h0672", "h0686")
P(f"clusters {N};  M3 n {len(IDS)};  edges {qv[0]:.4e} / {qv[1]:.4e} Msun;  median Mgas500 "
  f"{np.median(mg[M3]):.3e} Msun, R500 {np.median(r5[M3]):.4f} Mpc")
CACHE = os.path.join(REPO, "closure_2026_12_08/LFX1_like_for_like_fail_ledger/cache_g13a/PRI_0.034.json")
CLJ = json.load(open(CACHE))["clusters"]
RTA = np.array([float(CLJ[f"canonical|h0672|{i}"]["rta_mpc"]) for i in range(N)])
P(f"r_ta from {os.path.relpath(CACHE, REPO)} (sha256 {sha(CACHE)[:16]}): M3 median {np.median(RTA[M3]):.3f} Mpc "
  f"(16-84 {np.percentile(RTA[M3],16):.2f}-{np.percentile(RTA[M3],84):.2f})")
KLCP = os.path.join(REPO, "closure_2026_12_09/KLC1_kids_legacy_cluster_outer_shear_g13a/klc1.json")
ZN4P = os.path.join(RB, "ZN4_cluster_resolution/zn4_results.json")
KLC = json.load(open(KLCP)); ZN4 = json.load(open(ZN4P))["runs"]["f* 0.034, gas +0.005"]["cells"]
P(f"KLC1 json sha256 {sha(KLCP)[:16]}  |  ZN4 json sha256 {sha(ZN4P)[:16]}")
for hk in HK:
    c, z = KLC["primary"]["canonical"]["cells"][hk], ZN4[hk]["G-OUT-M3"]
    P(f"  {hk}: KLC1 (Legacy) A {c['meas']:.6f} s {c['s']:.6f} pred {c['pred']:.6f} Z {c['Z']:+.4f} | "
      f"ZN4 (KiDS-1000) A {z['meas']:.6f} s {z['s']:.6f} pred {z['pred']:.6f} Z {z['Z']:+.4f}")

# ===================================================================== 2. profiles
ZS = json.load(open(os.path.join(RB, "ZN1_zooms_to_z0", "zn1_shapes.json")))
ZX = np.log(np.array(ZS["x"]))
def zn1_shape(lgM, z):
    k = "0.00" if z < 0.125 else "0.25" if z < 0.375 else "0.50"
    a, b = ZS["1e13"][k], ZS["1e14"][k]
    w = float(np.clip((lgM - a["lgM"]) / (b["lgM"] - a["lgM"]), 0, 1))
    return (1 - w) * np.array(a["lnm"]) + w * np.array(b["lnm"]), min(a["x_edge"], b["x_edge"])

def gas_cut(Mg500, R500, rcut):
    """X2's gas(), shape P, with the outer cut as an argument (3 Mpc committed; r_ta here)."""
    r = RG; rc0 = 0.15 * R500; beta = 2 / 3; sh = (1 + (r / rc0)**2)**(-1.5 * beta)
    Rm = 2.2 * R500; sm = (1 + (Rm / rc0)**2)**(-1.5 * beta)
    sh = np.where(r > Rm, sm * (r / Rm)**-3.0, sh)
    sh = np.where(r > rcut, 0.0, sh)
    dm = 4 * np.pi * (r * MPC)**2 * sh
    M = np.r_[0, np.cumsum(0.5 * (dm[1:] + dm[:-1]) * np.diff(r * MPC))]
    return M * (Mg500 * MSUN / np.interp(R500, r, M))

def baryons(i, hk, shape, rcut):
    h = HMAP[hk]; z = float(zc[i]); qq = (float(DM(z, h)) / (1 + z)) / DA_lcdm(z)
    M = gas_cut(float(mg[i]) * qq**2.5, float(r5[i]) * qq, rcut)
    if shape == "G0":     # beta-model only: rebuild without the r^-3 outskirt
        r = RG; rc0 = 0.15 * float(r5[i]) * qq; sh = (1 + (r / rc0)**2)**(-1.0)
        sh = np.where(r > rcut, 0.0, sh)
        dm = 4 * np.pi * (r * MPC)**2 * sh
        M = np.r_[0, np.cumsum(0.5 * (dm[1:] + dm[:-1]) * np.diff(r * MPC))]
        M = M * (float(mg[i]) * qq**2.5 * MSUN / np.interp(float(r5[i]) * qq, r, M))
    return M * (1 + FSTAR)

def charge_S2(Mb, z, h, cstar=0.40, ratio=5.41):
    Hz = 100 * h * 1e3 / MPC * math.sqrt(0.3 * (1 + z)**3 + 0.7); rc_ = 3 * Hz**2 / (8 * math.pi * G)
    tot = Mb * (1 + ratio) - 200 * rc_ * 4 / 3 * math.pi * RM**3
    pos = np.nonzero(tot > 0)[0]
    R200 = RG[min(pos[-1] + 1, len(RG) - 1)] if pos.size else RG[0]
    M200c = ratio * np.interp(R200, RG, Mb)
    mfun = lambda x: np.log1p(x) - x / (1 + x)
    return M200c * mfun(cstar * np.minimum(RG, R200) / R200) / mfun(cstar), float(R200)

def zn1_profile(Mb, rta_mpc, z, rrat=NAT_RRAT):
    """zn1_def.py's zn1_fn re-implemented: the record's own charge profile."""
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
    meta = dict(M2=float(M2 / MSUN), R2=float(R2 / MPC), xe=float(xe), re=float(re / MPC), Mfair=float(Mfair / MSUN), fc=float(fc))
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
def dsig_g(g, offdeg, z, hk):
    return dsig_M(g * RM**2 / G, offdeg, z, hk)

def gravity(Mb, Mc, z, hk, offdeg, kind, ext=None):
    gNb = G * Mb / RM**2; gNt = G * (Mb + Mc) / RM**2
    if kind == "newt_tot":   g = gNt
    elif kind == "aqual_tot": g = g_aqual_sph(gNt, A0["canonical"])
    elif kind == "bp_sw":    s = Sbp(gNt / ext); g = gNt + s * (g_aqual_sph(gNt, A0["canonical"]) - gNt)
    elif kind == "bp_sum":   s = Sbp(gNt / ext); g = gNt + s * (g_aqual_sph(gNb, A0["canonical"]) - gNb)
    elif kind == "bp_bary":  s = Sbp(gNb / ext); g = gNb + s * (g_aqual_sph(gNb, A0["canonical"]) - gNb)
    else: raise ValueError(kind)
    return dsig_g(g, offdeg, z, hk)

# ===================================================================== 3. the models, stacked on ZN1
SHAPES = ["S1", "S1t", "S2", "G0"]
KINDS = ["newt_tot", "aqual_tot", "bp_sw", "bp_sum", "bp_bary"]
EXT = {"a0": A0["canonical"], "a0_10": 0.1 * A0["canonical"], "efe": 10**(-3.215) * 1.2e-10}
RES = dict(constants=dict(CHG=CHG, FSTAR=FSTAR, q1=Q1, q2=Q2, n=NE, a0=A0, ext=EXT, R_ratio=NAT_RRAT,
                          efe_source="10**-3.215*1.2e-10: F2/Chae+21 noclu median (X2's YE[f]['noclu'])"),
           clusters=dict(n=int(N), m3=int(len(IDS)), edges=[float(qv[0]), float(qv[1])],
                         med_Mgas500_M3=float(np.median(mg[M3])), med_R500_M3=float(np.median(r5[M3])),
                         med_rta_M3=float(np.median(RTA[M3]))),
           models={}, bins={}, q_table={}, z={}, bracket={}, zn1={}, checks={})
MODELS = {}
for hk in HK:
    nI = len(IDS); ih = 1 if hk == "h0672" else 2
    E = np.asarray(X7["E"][:, ih], float); W = np.where((E > 0) & (E < 1e8), 1 / E**2, 0.0)
    Wm = W[IDS]
    Pz = np.empty((nI, 8)); A = {k: np.empty((nI, 8)) for k in KINDS}
    for s in SHAPES: MODELS[(hk, "newt_tot", s)] = np.empty((nI, 8))
    Qa = np.empty((nI, len(RG)))
    for a, i in enumerate(IDS):
        z = float(zc[i]); rta = float(RTA[i])
        Mbt = baryons(i, hk, "P", rta); Mb3 = baryons(i, hk, "P", 3.0)
        Mb0 = baryons(i, hk, "G0", 3.0)
        Mh, meta, mode = zn1_profile(Mbt, rta, z)
        Pz[a] = dsig_M(Mbt + Mh, float(off[i]), z, hk)
        if a == 0: RES["zn1"][hk] = dict(meta=meta, mode=mode)
        SM = {"S1": (Mb3, CHG * Mb3), "S1t": (Mbt, CHG * Mbt), "G0": (Mb0, CHG * Mb0)}
        SM["S2"] = (Mb3, charge_S2(Mb3, z, HMAP[hk])[0])
        for s in SHAPES:
            Mb, Mc = SM[s]
            MODELS[(hk, "newt_tot", s)][a] = dsig_M(Mb + Mc, float(off[i]), z, hk)
        Mb1, Mc1 = SM["S1t"]
        for k in KINDS[1:]:
            A[k][a] = gravity(Mb1, Mc1, z, hk, float(off[i]), k, EXT["a0"])
        Qa[a] = G * (Mb1 + Mc1) / RM**2
    MIDI = BANDS["MID"]
    def st(Pm): return float((Wm[:, 6:8] * Pm[:, 6:8]).sum() / (Wm[:, 6:8] * Pz[:, 6:8]).sum())
    def stm(Pm): return float((Wm[:, MIDI] * Pm[:, MIDI]).sum() / (Wm[:, MIDI] * Pz[:, MIDI]).sum())
    R = {f"newt_tot|{s}": st(MODELS[(hk, "newt_tot", s)]) for s in SHAPES}
    R.update({k: st(A[k]) for k in KINDS[1:]})
    RES["models"][hk] = R
    RMID = {f"newt_tot|{s}": stm(MODELS[(hk, "newt_tot", s)]) for s in SHAPES}
    RMID.update({k: stm(A[k]) for k in KINDS[1:]})
    RES.setdefault("models_mid", {})[hk] = RMID
    RES["bins"][hk] = dict(RC=[float(x) for x in RC],
                           **{f"newt_tot|{s}": [float((Wm[:, j] * MODELS[(hk, "newt_tot", s)][:, j]).sum() / (Wm[:, j] * Pz[:, j]).sum()) for j in range(8)] for s in SHAPES},
                           **{k: [float((Wm[:, j] * A[k][:, j]).sum() / (Wm[:, j] * Pz[:, j]).sum()) for j in range(8)] for k in KINDS[1:]})
    Qb = np.array([[float(np.interp(RC[j], RG, Qa[a])) for j in range(8)] for a in range(nI)])
    RES["q_table"][hk] = {e: dict(q=[float(np.median(Qb[:, j] / EXT[e])) for j in range(8)],
                                  S=[float(np.median(Sbp(Qb[:, j] / EXT[e]))) for j in range(8)]) for e in EXT}
    QMED = np.median(Qb, 0)
    P(f"\n[{hk}]  model / ZN1 stacked ratios (OUTER band), {len(IDS)} clusters:")
    P("   " + "   ".join(f"{k} {R[k]:+.4f}" for k in R))
    P("   ZN1 meta (first cluster): " + json.dumps(RES["zn1"][hk]))
    P("   median q at the 8 bin centres (" + ", ".join(f"{x:.2f}" for x in RC) + "):")
    for e in EXT:
        P("     " + f"{e:6s} q " + " ".join(f"{x:8.3f}" for x in RES['q_table'][hk][e]['q']))
        P("     " + f"{'':6s} S " + " ".join(f"{x:8.3f}" for x in RES['q_table'][hk][e]['S']))
P(f"\n  median g_self at the bin centres (m/s^2): " + " ".join(f"{x:.3e}" for x in QMED))

# ===================================================================== 4. pred and Z, anchored on the record's own charge profile
P("\n=== pred_X = pred_record x (model / ZN1), and Z = (A - pred_X)/s ===")
ZT = {}
for src in ("KLC", "ZN4"):
    for foot in ("canonical", "alt"):
        for hk in HK:
            if src == "KLC":
                c = KLC["primary"][foot]["cells"][hk]; A_, s_, pred_rec, zrec = c["meas"], c["s"], c["pred"], c["Z"]
            else:
                if foot != "canonical": continue
                c = ZN4[hk]["G-OUT-M3"]; A_, s_, pred_rec, zrec = c["meas"], c["s"], c["pred"], c["Z"]
            row = dict(A=A_, s=s_, pred_record=pred_rec, record=zrec, need_Z2=float(A_ - 2 * s_))
            for k, r in RES["models"][hk].items():
                pr = pred_rec * r
                row[k] = dict(r=r, pred=float(pr), Z=float((A_ - pr) / s_))
            ZT[f"{src}|{foot}|{hk}"] = row
KEYS = list(RES["models"]["h0672"].keys())
P(f"{'cell':28s} {'A':>8s} {'s':>7s} {'predrec':>8s} | " + " ".join(f"{k:>16s}" for k in ["newt_tot|S1", "newt_tot|S1t", "newt_tot|S2", "bp_sw", "bp_sum"]))
for k in ZT:
    r = ZT[k]
    P(f"{k:28s} {r['A']:8.4f} {r['s']:7.4f} {r['pred_record']:8.4f} | " +
      " ".join(f"{r[x]['pred']:7.3f}/{r[x]['Z']:+6.2f}" for x in ["newt_tot|S1", "newt_tot|S1t", "newt_tot|S2", "bp_sw", "bp_sum"]))
RES["z"] = ZT

# ===================================================================== 5. the bracket
P("\n=== bracket: charge shape x hydrostatic aperture x miscentering (canonical, h0672) ===")
hk = "h0672"; ih = 1
E = np.asarray(X7["E"][:, ih], float); W = np.where((E > 0) & (E < 1e8), 1 / E**2, 0.0); Wm = W[IDS]
Pz = np.empty((len(IDS), 8))
for a, i in enumerate(IDS):
    z = float(zc[i]); Mbt = baryons(i, hk, "P", float(RTA[i]))
    Mh, _, _ = zn1_profile(Mbt, float(RTA[i]), z)
    Pz[a] = dsig_M(Mbt + Mh, float(off[i]), z, hk)
def st(Pm): return float((Wm[:, 6:8] * Pm[:, 6:8]).sum() / (Wm[:, 6:8] * Pz[:, 6:8]).sum())
BR = {}
for shape in ("P", "G0"):
    for rfac in (0.94, 1.0, 1.077):
        for om in (0.0, 1.0, 3.0):
            if (rfac, om) not in ((1.0, 1.0), (0.94, 1.0), (1.077, 1.0), (1.0, 0.0), (1.0, 3.0)):
                continue
            PM = np.empty((len(IDS), 8))
            for a, i in enumerate(IDS):
                z = float(zc[i]); qq = (float(DM(z, HMAP[hk])) / (1 + z)) / DA_lcdm(z)
                M = gas_cut(float(mg[i]) * qq**2.5, float(r5[i]) * qq * rfac, float(RTA[i])) * (1 + FSTAR)
                if shape == "G0":
                    r = RG; rc0 = 0.15 * float(r5[i]) * qq * rfac; sh = (1 + (r / rc0)**2)**(-1.0)
                    sh = np.where(r > float(RTA[i]), 0.0, sh)
                    dm = 4 * np.pi * (r * MPC)**2 * sh
                    M = np.r_[0, np.cumsum(0.5 * (dm[1:] + dm[:-1]) * np.diff(r * MPC))]
                    M = M * (float(mg[i]) * qq**2.5 * MSUN / np.interp(float(r5[i]) * qq * rfac, r, M)) * (1 + FSTAR)
                PM[a] = dsig_M(M + CHG * M, float(off[i]) * om, z, hk)
            BR[f"{shape}|rfac{rfac}|off{om}"] = st(PM)
for rfac in (0.94, 1.0, 1.077):
    PM = np.empty((len(IDS), 8))
    for a, i in enumerate(IDS):
        z = float(zc[i]); qq = (float(DM(z, HMAP[hk])) / (1 + z)) / DA_lcdm(z)
        M = gas_cut(float(mg[i]) * qq**2.5, float(r5[i]) * qq * rfac, 3.0) * (1 + FSTAR)
        PM[a] = dsig_M(M + charge_S2(M, z, HMAP[hk])[0], float(off[i]), z, hk)
    BR[f"S2|rfac{rfac}|off1"] = st(PM)
P("  model/ZN1 ratios (OUTER):  " + "   ".join(f"{k} {v:+.4f}" for k, v in BR.items()))
lo, hi = min(BR.values()), max(BR.values())
pr0 = ZT['KLC|canonical|h0672']['pred_record']
P(f"  span {lo:+.4f} to {hi:+.4f}  ->  pred {pr0*lo:.4f} to {pr0*hi:.4f} on KLC1 h0672 (record {pr0:.4f})")
RES["bracket"] = BR

# ===================================================================== 6. checks
P("\n=== checks ===")
# K0: the ZN1 re-implementation against DR6's published M3-median values (41.5, 25.8, 14.6 at 1.42/2.0/3.0)
srt = IDS[np.argsort(mg[IDS])]; imed = int(srt[len(srt)//2])
z = float(zc[imed]); h = HMAP["h0672"]; qq = (float(DM(z, h)) / (1 + z)) / DA_lcdm(z)
Mbt = gas_cut(float(mg[imed]) * qq**2.5, float(r5[imed]) * qq, float(RTA[imed])) * (1 + FSTAR)
Mh, meta, mode = zn1_profile(Mbt, float(RTA[imed]), z)
Mt = Mbt + Mh
rho_t = np.gradient(Mt, RM) / (4 * math.pi * RM**2)
Sig_t, ds_t = project(rho_t)
dr6 = [41.5, 25.8, 14.6]; rq = [1.42, 2.0, 3.0]
mine = [float(np.interp(x, RF, ds_t) / KG_PC2) for x in rq]
dev0 = max(abs(a / b - 1) for a, b in zip(mine, dr6))
check("K0  ZN1 re-implementation vs DR6's published M3-median DeltaSigma (41.5/25.8/14.6 at 1.42/2.0/3.0)",
      dev0 < 0.35, f"mine {mine[0]:.1f}/{mine[1]:.1f}/{mine[2]:.1f}, max rel dev {dev0:.3f}", "< 0.35 (DR6 calls it a side calculation)")
RES["zn1"]["median_check"] = dict(i=imed, dr6=dr6, mine=[float(x) for x in mine], max_rel_dev=float(dev0), meta=meta, mode=mode)
# K1: the measured M3 stack at the two SI radii against RTG13's committed measured values
hk1 = "h0672"; ih1 = 1
E1 = np.asarray(X7["E"][:, ih1], float); W1 = np.where((E1 > 0) & (E1 < 1e8), 1 / E1**2, 0.0)
den1 = np.asarray(X7["den"][:, ih1], float); denr1 = np.asarray(X7["den_r"][:, ih1], float)
B1 = np.where(denr1 > 0, den1 / np.where(denr1 > 0, denr1, 1), 1.0)
D1 = np.asarray(X7["D"][:, ih1], float)
mu = [(W1[IDS] * B1[IDS] * D1[IDS])[:, j].sum() / W1[IDS][:, j].sum() for j in (6, 7)]
SIJ = json.load(open(os.path.join(REPO, "closure_2026_12_03/RTG13_red_team_cluster_shear/rtg13_carry.json")))["SI"]["h0672"]["bins"]
d1 = max(abs(mu[a] / SIJ[a]["meas"] - 1) for a in (0, 1))
check("K1  the measured M3 stack at 1.711 / 2.488 Mpc reproduces RTG13's committed values (49.82 / 41.98 Msun/pc^2)",
      d1 < 0.01, f"mine {mu[0]:.2f} / {mu[1]:.2f}, max rel dev {d1:.2e}", "< 0.01")
# the absolute ZN1 calibration against RTG13's committed model (32.05 / 18.99 at the same radii)
zmed = float(zc[imed]); hmed = HMAP["h0672"]
qqm = (float(DM(zmed, hmed)) / (1 + zmed)) / DA_lcdm(zmed)
Mbm = gas_cut(float(mg[imed]) * qqm**2.5, float(r5[imed]) * qqm, float(RTA[imed])) * (1 + FSTAR)
Mhm, _, _ = zn1_profile(Mbm, float(RTA[imed]), zmed)
Mtm = Mbm + Mhm
rho_m2 = np.gradient(Mtm, RM) / (4 * math.pi * RM**2)
Sig_m2, ds_m2 = project(rho_m2)
zn1_abs = [float(np.interp(1.7107168400436887, RF, ds_m2) / KG_PC2), float(np.interp(2.487750831052557, RF, ds_m2) / KG_PC2)]
zn4_abs = [SIJ[0]["model"], SIJ[1]["model"]]
fzn1 = float(np.exp(np.mean(np.log([zn4_abs[a] / zn1_abs[a] for a in (0, 1)]))))
P(f"\n  [calibration] my ZN1 at M3's median {zn1_abs[0]:.2f} / {zn1_abs[1]:.2f} Msun/pc^2 vs RTG13's committed "
  f"ZN4 shape {zn4_abs[0]:.2f} / {zn4_abs[1]:.2f}: factor {fzn1:.4f}")
RES["zn1"]["abs"] = dict(mine=zn1_abs, zn4=zn4_abs, factor=fzn1)
_s = 1e6; _rho = _s**2 / (2 * np.pi * G * RM**2); _, _ds = project(_rho)
_r = at_bins(_ds) / (_s**2 / (2 * G * RC * MPC))
check("K2  SIS projection self-test (F1 K4)", bool(np.all(np.abs(_r[3:] - 1) < 0.01)), f"max |ratio-1| bins 3-7 {np.max(np.abs(_r[3:]-1)):.4f}", "< 0.01")
rho_m, Rm_m, Rmx_m = 1e-24, 1.0 * MPC, 60.0 * MPC
rr_m = np.geomspace(Rm_m, Rmx_m, 400000)
rho_r = rho_m * (Rm_m / rr_m) ** 3
dM = 4 * np.pi * rho_r * rr_m**2
M_cum = np.r_[0, np.cumsum(0.5 * (dM[1:] + dM[:-1]) * np.diff(rr_m))]
def direct(R_m):
    y = rr_m[rr_m > R_m]; rho_y = rho_m * (Rm_m / y) ** 3
    f = rho_y * y / np.sqrt(y**2 - R_m**2)
    Sig_ = 2 * (np.trapezoid(f, y) if hasattr(np, "trapezoid") else np.trapz(f, y))
    M_ = float(np.interp(R_m, rr_m, M_cum))
    return M_ / (np.pi * R_m**2) - Sig_
devs = []
for Rmpc in (3.0, 5.0, 10.0):
    R_m = Rmpc * MPC
    d_ = direct(R_m)
    an_ = (4 * rho_m * Rm_m**3 / R_m**2) * np.log(R_m / Rm_m) - (2 * rho_m * Rm_m**3 / R_m**2) * np.sqrt(max(0.0, 1 - (R_m / Rmx_m)**2))
    devs.append(abs(d_ / an_ - 1))
dev = float(max(devs))
check("K3  closed form DeltaSigma = (2 rho Rm^3/R^2)(2 ln(R/Rm)-1) vs direct quadrature at 3/5/10 Rm",
      dev < 0.01, f"max rel dev {dev:.4f}", "< 0.01")
i0 = IDS[0]; Mb0 = baryons(i0, "h0672", "P", 3.0); Mc0 = CHG * Mb0
d4 = abs(np.interp(3.0, RG, Mc0) / (CHG * np.interp(3.0, RG, Mb0)) - 1)
check("K4  profile integral M_X(<3 Mpc) = 5.41 M_b(<3 Mpc)", d4 < 1e-12, f"|ratio-1| {d4:.1e}", "< 1e-12")
MUTv = np.array([dsig_M(baryons(i, hk1, "P", 3.0), float(off[i]), float(zc[i]), hk1) for i in IDS])
Pz0 = np.array([dsig_M(baryons(i, hk1, "P", float(RTA[i])) + zn1_profile(baryons(i, hk1, "P", float(RTA[i])),
                                                                          float(RTA[i]), float(zc[i]))[0],
                      float(off[i]), float(zc[i]), hk1) for i in IDS])
Wm0 = W1[IDS]
rmut = float((Wm0[:, 6:8] * MUTv[:, 6:8]).sum() / (Wm0[:, 6:8] * Pz0[:, 6:8]).sum())
ck = KLC["primary"]["canonical"]["cells"]["h0672"]
rmod = RES["models"]["h0672"]["newt_tot|S1t"]
dz = abs((ck["meas"] - ck["pred"] * rmut) / ck["s"] - (ck["meas"] - ck["pred"] * rmod) / ck["s"])
check("MUTATE  charge -> 0 (baryons only) moves Z by > 2 on KLC1 h0672", dz > 2.0,
      f"|dZ| {dz:.2f} (ratio {rmut:+.4f} vs model {rmod:+.4f})", "> 2")
q25 = RES["q_table"]["h0672"]["a0"]["q"][7] * EXT["a0"]
RES["bandpass_verdict"] = dict(g_self_2p49=float(q25), q25_over_a0=float(q25 / A0["canonical"]),
                               gext_for_q1=float(q25 / Q1), gext_for_q2=float(q25 / Q2),
                               q_at_efe=float(q25 / EXT["efe"]), S_at_efe=float(Sbp(np.array([q25 / EXT["efe"]]))[0]),
                               S_at_a0=float(np.median(Sbp(np.array(RES["q_table"]["h0672"]["a0"]["q"][-2:])))))
P(f"\n  g_self(2.49 Mpc) median {q25:.3e} m/s^2 = {q25/A0['canonical']:.4f} a0")
P(f"  S = 1/2 at the lower edge needs g_ext = {q25/Q1:.3e}; at the upper edge {q25/Q2:.3e}; "
  f"the record's EFE value {EXT['efe']:.3e} gives q {q25/EXT['efe']:.1f}")

# ===================================================================== 7. the reading
P("\n=== the reading ===")
for hk in HK:
    A_k = KLC["primary"]["canonical"]["cells"][hk]; A_z = ZN4[hk]["G-OUT-M3"]
    P(f"  {hk}: record pred {A_k['pred']:.4f}; the model ratios are "
      + ", ".join(f"{k} {RES['models'][hk][k]:+.4f}" for k in ["newt_tot|S1", "newt_tot|S1t", "newt_tot|S2", "bp_sw"]))
    for src, cc in (("KLC1", A_k), ("ZN4 ", A_z)):
        r = ZT[f"{'KLC' if src=='KLC1' else 'ZN4'}|canonical|{hk}"]
        P(f"    {src} Z: record {cc['Z']:+.2f} | " + " ".join(f"{k} {r[k]['Z']:+.2f}" for k in
          ["newt_tot|S1", "newt_tot|S1t", "newt_tot|S2", "aqual_tot", "bp_sw", "bp_sum", "bp_bary"]))
# the second anchor: RTG13's committed ZN4 shape sets the ZN1 normalisation (pred_record x r / fzn1)
ZT2 = {}
for hk in HK:
    for src, cc in (("KLC", KLC["primary"]["canonical"]["cells"][hk]), ("ZN4", ZN4[hk]["G-OUT-M3"])):
        row = {}
        for k in ["newt_tot|S1", "newt_tot|S1t", "newt_tot|S2"]:
            pr = cc["pred"] * RES["models"][hk][k] / fzn1
            row[k] = dict(pred=float(pr), Z=float((cc["meas"] - pr) / cc["s"]))
        ZT2[f"{src}|{hk}"] = row
RES["z_rtg13_anchor"] = ZT2
P("\n  --- with the ZN1 normalisation set by RTG13's committed ZN4 shape (factor %.4f) ---" % fzn1)
for k, v in ZT2.items():
    P(f"    {k}: " + "  ".join(f"{m} pred {v[m]['pred']:.3f} Z {v[m]['Z']:+.2f}" for m in v))
# MID band (0.5-1.2 Mpc) on the record's own G-MID-T3 cells
MIDZ = {}
for hk in HK:
    c = ZN4[hk]["G-MID-T3"]
    MIDZ[hk] = dict(record=c["Z"], meas=c["meas"], s=c["s"], pred_record=c["pred"],
                    **{k: dict(r=RES["models_mid"][hk][k], pred=float(c["pred"] * RES["models_mid"][hk][k]),
                               Z=float((c["meas"] - c["pred"] * RES["models_mid"][hk][k]) / c["s"]))
                       for k in ["newt_tot|S1", "newt_tot|S1t", "newt_tot|S2"]})
RES["z_mid"] = MIDZ
P("\n  --- MID band 0.5-1.2 Mpc on ZN4's G-MID-T3 cells (record Z +%.2f / +%.2f) ---" % (MIDZ['h0672']['record'], MIDZ['h0686']['record']))
for hk in HK:
    P(f"    {hk}: " + "  ".join(f"{k} r {MIDZ[hk][k]['r']:.3f} pred {MIDZ[hk][k]['pred']:.3f} Z {MIDZ[hk][k]['Z']:+.2f}" for k in MIDZ[hk] if k in ("newt_tot|S1", "newt_tot|S1t", "newt_tot|S2")))
# the profile integral of the median M3 cluster, in the four readings
PI_ = {}
for hk in HK:
    z = float(zc[imed]); qq = (float(DM(z, HMAP[hk])) / (1 + z)) / DA_lcdm(z)
    rta = float(RTA[imed])
    M1 = gas_cut(float(mg[imed]) * qq**2.5, float(r5[imed]) * qq, 3.0) * (1 + FSTAR)
    M1t = gas_cut(float(mg[imed]) * qq**2.5, float(r5[imed]) * qq, rta) * (1 + FSTAR)
    M2, R200 = charge_S2(M1, z, HMAP[hk])
    Mh, _, _ = zn1_profile(M1t, rta, z)
    rr_ = [0.5, 1.0, 1.7107168400436887, 2.487750831052557, 3.0]
    PI_[hk] = dict(r=rr_, S1=[float(np.interp(x, RG, CHG * M1) / MSUN) for x in rr_],
                   S1t=[float(np.interp(x, RG, CHG * M1t) / MSUN) for x in rr_],
                   S2=[float(np.interp(x, RG, M2) / MSUN) for x in rr_],
                   baryons_S1=[float(np.interp(x, RG, M1) / MSUN) for x in rr_],
                   baryons_S1t=[float(np.interp(x, RG, M1t) / MSUN) for x in rr_],
                   ZN1_halo=[float(np.interp(x, RG, Mh) / MSUN) for x in rr_],
                   rta=rta, R200_S2=R200)
    P(f"  profile integral (median M3 cluster, {hk}): M_X(<0.5/1/1.711/2.488/3 Mpc) = " +
      " / ".join(f"{v:.2e}" for v in PI_[hk]["S1"]) + "  (S1, Msun);  S1t at 3 Mpc " + f"{PI_[hk]['S1t'][4]:.2e}" + ";  rta " + f"{rta:.2f}")
RES["profile_integral"] = PI_
# what S would be needed, and what g_ext that implies
SN = {}
for hk in HK:
    for src, cc in (("KLC", KLC["primary"]["canonical"]["cells"][hk]), ("ZN4", ZN4[hk]["G-OUT-M3"])):
        base = cc["pred"] * RES["models"][hk]["newt_tot|S1"]
        full = cc["pred"] * RES["models"][hk]["aqual_tot"]
        need = cc["meas"] - 2 * cc["s"]
        sn = (need - base) / (full - base)
        q_need = Q1 * (max(sn, 1e-12) / (1 - max(sn, 1e-12))) ** (1.0 / NE) if 0 < sn < 1 else float("nan")
        SN[f"{src}|{hk}"] = dict(base=float(base), full=float(full), need=float(need), S_needed=float(sn),
                                 gext_needed=float(RES["bandpass_verdict"]["g_self_2p49"] / q_need) if q_need == q_need else None)
RES["S_needed"] = SN
P("\n  the S that would just reach |Z| = 2: " + "  ".join(f"{k} S {v['S_needed']:.3f} -> g_ext {v['gext_needed']:.2e}" for k, v in SN.items()))
RES["checks"] = {k: v for k, v in CHECK}
RES["wall_s"] = time.time() - T0
json.dump(RES, open(os.path.join(HERE, "numbers.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "g13a_first.out"), "w").write("\n".join(OUT) + "\n")
P(f"\nnumbers.json written; wall {time.time()-T0:.0f} s")
sys.exit(0 if all(v for _, v in CHECK) else 1)
