#!/usr/bin/env python3
"""KO3 (FROZEN_CRITERIA.md sha256 34f9a58080..., section 6): the planted sums of each prediction on every lens. A COPY of
RKB1's rkb1_ko2B.py (closure_2026_11_30/RKB1_rgk1_brackets_and_kernel/). Changes, and only these: --layout also takes LCDM
and LCDM_TW3 (KO3's ko3_layout_<name>.npz, built by ko3_lcdm_layout.py in RGK1's interface, variant index 0); KA-N runs for
A_c and LCDM; after the neighbour sums the planted sums OWN + NB per footing are saved to $KO3_PLANTS/plant_<layout>.npz and
the script stops: the fits are done by ko3_fit.py with the repaired and the unrepaired columns.
  KO2_CACHE=<ko3 cache>/ko2 KO3_PLANTS=<ko3 cache> nice -n 15 python3 -I -B ko3_plants.py --layout A_c  -> ko3_plants_A_c.json / .out
RKB1's docstring follows.
RKB1 (CRITERIA.md, sha256 e13551073c..., section 4): a COPY of RGK1's rgk1_ko2B.py, run with --layout A_c only. Changes, and
only these: the fit section also builds KO2's B1 design (primary design on the 115 Mpc neighbour columns written by
rkb1_ko2_pass.py, read from KO2_CACHE as float64) and KO2's B2 design (primary design with the neighbours' far band left out of
ext, KO2's closure "zero"), fits the unchanged plant (layout A_c, 230 Mpc sky) and the data with them, and checks KA-B1d / KA-B2d
(ko2.json's B1 / B2 data readings), KA-B4 on both, and twin T2 (B1 data built from the 230 columns must miss ko2.json's B1).
  KO2_CACHE=<rkb1 cache> python3 -I -B rkb1_ko2B.py --layout A_c   -> rkb1_ko2B_A_c.json / .out
RGK1's docstring follows.
RGK1 row 12 (criteria 9d568f2392, section 4 (ii)): a COPY of closure_2026_11_09/KO2_kids_own_field_by_type/ko2_formB.py with one
switch, the layout placed on every lens and every pool neighbour:
  --layout PD1  : A3's form B exactly as KO2 ran it (known answer KA-K1: reproduces ko2_formB.json)
  --layout A_c  : the adopted rule 6 (XJ1's exact junction at R_3, reference layout above v*(z)), from rgk1_layout.npz,
                  at each galaxy's own catalogued Mgal and redshift; A_m / A_p: R_3 read at Mgal x 10^-0.2 / 10^+0.2
  --mutate      : reads the wrong twin's layout file (R_fold in place of R_3) and must stop at KA-L1
Under A the own cells are cell averages of G M_A(<R) / R^2 (A3's convention), node-interpolated as XJ1 interpolates its lens
table; the neighbour J tables are built from layout A's projected profile at nodes in (log M, z), linear in both. KO2's
pool, reach, window, d >= 5 kpc, shuffles, centre-point convention, designs, normal matrix and jackknife are unchanged.
Outputs rgk1_ko2B_<layout>[_MUTATE].json / .out; ko2.json is read from KO2's own folder for KA-B5.
The original docstring follows.
KO2 form B prediction (AMENDMENT_A3.md, ece364d804).  REPORTED COMPARISON ONLY: no frozen label, line or bracket depends on it.

Form B = PD1's frozen per-halo rule (closure_2026_11_09/PD1_phantom_is_dust, copied, not imported, not changed): the law's phantom
runs out to R_trunc where M_ph = the z = 0 Lagrangian share, capped at R_ms with PD1's leftover spread, Newtonian beyond.
Lensing in PD1's own KiDS convention, 4 G DeltaSigma_B(R) = G M_B(<R) / R^2 (the convention in which KO1/KO2 write the law).
Every lens and every pool neighbour follows the rule; planted sums are fitted with KO2's primary and secondary designs.

Run (after ko2.py, same cache):  KO2_CACHE=<dir> python3 ko2_formB.py  -> ko2_formB.json, ko2_formB.out
kappa = 1/2 FITTED; not theory closed.  Adopts nothing.
"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
if sys.platform == "darwin" and os.environ.get("MallocMediumZone") != "0":
    os.environ["MallocMediumZone"] = "0"; os.environ["MallocLargeCache"] = "0"
    os.execv(sys.executable, [sys.executable] + sys.argv)
import json, math, time, resource
import numpy as np
from scipy.spatial import cKDTree
from scipy import sparse
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar")
PD1DIR = os.path.join(REPO, "closure_2026_11_09", "PD1_phantom_is_dust")
KO2DIR = os.path.join(REPO, "closure_2026_11_09", "KO2_kids_own_field_by_type")
CACHE = os.environ.get("KO2_CACHE", "")
if not CACHE: sys.exit("set KO2_CACHE (the cache ko2.py wrote)")
LAYOUT = sys.argv[sys.argv.index("--layout") + 1] if "--layout" in sys.argv else "PD1"; assert LAYOUT in ("A_c", "LCDM", "LCDM_TW3")
SUF = os.environ.get("KO3_SUFFIX", "")   # KO3 AMENDMENT A1: "_A1" with RGK1_NM_STEP=0.05
MUT = "--mutate" in sys.argv; TAG = "_MUTATE" if MUT else ""; AMODE = LAYOUT != "PD1"
RGK1 = os.path.join(REPO, "closure_2026_11_29", "RGK1_kids_stack_rows_adopted_rule"); sys.path.insert(0, RGK1); import rgk1_layout_eval as E
T0 = time.time(); CPU0 = time.process_time(); OUT = []
def mem(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 20 if sys.platform == "darwin" else resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 10
def P(s=""):
    print(s, flush=True); OUT.append(s)
CHK = {}
def check(name, ok, msg):
    CHK[name] = bool(ok); P(f"  [{'PASS' if ok else 'FAIL'}] {name}: {msg}")

# ================================================================== PD1's rule, copied verbatim from pd1.py (lines 24-111)
G_, MS, PC = 6.6743e-11, 1.98892e30, 3.0857e16; MPC = 1e6 * PC; KPC = 1e3 * PC
A0_PD1 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
def glaw_pd1(g, a0): g = np.asarray(g, float); return 0.5 * g + np.sqrt(0.25 * g * g + a0 * np.maximum(g, 0.0))
def Mph(r, Mb, a0):
    if r <= 0: return 0.0
    y = G_ * Mb / r ** 2 / a0; return Mb * (math.sqrt(0.25 + 1.0 / y) - 0.5)
class BG:
    def __init__(s, OB, OD, h, OR_h2=4.15e-5):
        s.OB, s.OD, s.h = OB, OD, h; s.R = OD / OB; s.Om = (OB + OD) / h ** 2; s.Orr = OR_h2 / h ** 2; s.OL = 1 - s.Om - s.Orr
        s.H0s = 100 * h * 1e3 / MPC; s.RHOC = 3 * s.H0s ** 2 / (8 * math.pi * G_); s.RHO_M0 = s.Om * s.RHOC; s.RHO_D0 = OD / h ** 2 * s.RHOC
    def Hs(s, a): return s.H0s * math.sqrt(s.Orr / a ** 4 + s.Om / a ** 3 + s.OL)
    def shell(s, xL, dM, a0, a_end=1.0):
        AI = 1 / 1001.0
        def rhs(t, y):
            a, r, v = y; acc = -(4 * math.pi * G_ / 3) * (s.RHO_M0 / a ** 3 + 2 * s.Orr * s.RHOC / a ** 4 - 2 * s.OL * s.RHOC) * r; gN = G_ * dM / r ** 2
            acc -= (float(glaw_pd1(gN, a0)) if a0 > 0 else gN); return [a * s.Hs(a), v, acc]
        def turn(t, y): return y[2]
        turn.terminal, turn.direction = True, -1
        def end(t, y): return y[0] - a_end
        end.terminal = True
        r0 = xL * AI; so = solve_ivp(rhs, (0, 3e18), [AI, r0, s.Hs(AI) * r0], events=(turn, end), rtol=1e-9, atol=[1e-12, r0 * 1e-12, 1e-6], method="DOP853")
        if so.t_events[0].size: return "early", so.y_events[0][0]
        return "late", so.y_events[1][0] if so.t_events[1].size else so.y[:, -1]
    def r_ta(s, dM, a0, a_end=1.0):
        lo, hi = math.log(1e-6 * MPC), math.log(1e3 * MPC)
        for _ in range(60):
            mid = 0.5 * (lo + hi); kind, st = s.shell(math.exp(mid), dM, a0, a_end)
            if kind == "early": lo = mid
            else: hi = mid
            if hi - lo < 1e-7: break
        kind, st = s.shell(math.exp(hi), dM, a0, a_end); return float(st[1]), math.exp(hi)
Q15 = json.load(open(os.path.join(REPO, "closure_2026_11_06", "QX15_cmb_primary_likelihood", "qx15.json")))
def footing_bg(f): th = Q15["footings"][f]["main"]["theta"]; return BG(th["omega_b"], th["omega_d"], float(Q15["footings"][f]["main"]["h"]))
LM = np.arange(7.0, 15.001, 0.25)
def share_table(B, a0, z, share_mult=1.0, rule="ta"):
    aE = 1 / (1 + z); rows = []
    for m in LM:
        Mb = 10 ** m * MS; rms, xL = B.r_ta(Mb * (1 + B.R), 0.0, aE)
        sh = B.RHO_D0 * 4 * math.pi / 3 * xL ** 3 + B.R * Mb; am_ok = None
        sh *= share_mult; mp = Mph(rms, Mb, a0)
        rt = brentq(lambda r: Mph(r, Mb, a0) - sh, 1e-6 * KPC, rms) if mp > sh else rms; left = max(0.0, sh - mp)
        rows.append(dict(AM_in_range=am_ok, logMb=float(m), R_ms_Mpc=rms / MPC, x_ta_Mpc=xL / MPC, share_over_Mb=sh / Mb, Mph_Rms_over_share=mp / sh, R_trunc_kpc=rt / KPC, leftover_over_Mb=left / Mb))
    return rows
def interp(tab, key, m): return float(10 ** np.interp(m, [r["logMb"] for r in tab], np.log10(np.maximum([r[key] for r in tab], 1e-300))))
def halo_of(tab, Mb_sun, trunc=True):
    m = math.log10(Mb_sun); rms = interp(tab, "R_ms_Mpc", m) * MPC
    if not trunc: return math.inf, rms, 0.0
    rt = interp(tab, "R_trunc_kpc", m) * KPC; lm = np.array([r["logMb"] for r in tab]); lv = np.array([r["leftover_over_Mb"] for r in tab])
    j = int(np.clip(np.searchsorted(lm, m), 1, len(lm) - 1)); left = (interp(tab, "leftover_over_Mb", m) * Mb_sun * MS) if (lv[j - 1] > 0 and lv[j] > 0) else 0.0
    return rt, rms, left
# ================================================================== end of the copy

FOOT = ("canonical", "alt"); NF = 2
P("KO2 form B (A3).  PD1's z = 0 share tables, transcribed")
TABS = {}
PD1J = json.load(open(os.path.join(PD1DIR, "pd1.json")))
ka_b1 = 0.0
for f in FOOT:
    TABS[f] = share_table(footing_bg(f), A0_PD1[f], 0.0)
    ref = PD1J[f]["share_tables"]["z0.0"]
    for a, b in zip(TABS[f], ref):
        for k in ("share_over_Mb", "R_ms_Mpc", "R_trunc_kpc", "leftover_over_Mb"):
            if b[k] != 0 or a[k] != 0:
                ka_b1 = max(ka_b1, abs(a[k] - b[k]) / max(abs(b[k]), 1e-300))
    P(f"  {f}: share {TABS[f][0]['share_over_Mb']:.3f} M_b; first node with a leftover log M_b {min(r['logMb'] for r in TABS[f] if r['leftover_over_Mb'] > 0):.2f}  [{time.time() - T0:.0f} s]")
check("KA-B1 transcribed share tables equal pd1.json's z = 0 tables (share, R_ms, R_trunc, leftover) to 1e-6", ka_b1 < 1e-6, f"max relative deviation {ka_b1:.1e}")
def halo_vec(tab, Mb_sun):
    """vectorised halo_of: R_trunc (m), R_ms (m), leftover / M_b."""
    m = np.log10(Mb_sun); lm = np.array([r["logMb"] for r in tab])
    li = lambda key: 10 ** np.interp(m, lm, np.log10(np.maximum([r[key] for r in tab], 1e-300)))
    rms = li("R_ms_Mpc") * MPC; rt = li("R_trunc_kpc") * KPC; lv = np.array([r["leftover_over_Mb"] for r in tab])
    j = np.clip(np.searchsorted(lm, m), 1, len(lm) - 1); has = (lv[j - 1] > 0) & (lv[j] > 0)
    lam = np.where(has, li("leftover_over_Mb"), 0.0)
    return rt, rms, lam
rng = np.random.default_rng(52); mt = 10 ** rng.uniform(7.5, 13.5, 1000); kv = 0.0
for f in FOOT:
    rt, rms, lam = halo_vec(TABS[f], mt)
    for i in range(1000):
        a, b, c = halo_of(TABS[f], mt[i])
        kv = max(kv, abs(rt[i] / a - 1), abs(rms[i] / b - 1), abs(lam[i] * mt[i] * MS - c) / max(c, 1e-300) if c > 0 else lam[i])
check("KA-B1b vectorised halo_of equals PD1's halo_of at 1,000 masses", kv < 1e-12, f"max deviation {kv:.1e}")

# ================================================================== KO2's machinery (copied from ko2.py)
G = 6.674e-11; Msun = 1.989e30; Mpc = 3.0857e22; c_SI = 2.998e8; H0_SI = 70e3 / Mpc
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
NPAT = 50; NB = 13; W_PRI = 230.0; REACH = 2.0; DMIN = 0.005; NSHUF = 5
def nu(y): return 0.5 + np.sqrt(0.25 + 1.0 / y)
def glaw(g, a0): return nu(g / a0) * g
def Qf(g, a0): return g / 2 + np.sqrt(g) / 2 * np.sqrt(g + 4 * a0) + 2 * a0 * np.arcsinh(np.sqrt(g / (4 * a0)))
def Sf(g, a0): return Qf(g, a0) - glaw(g, a0)
def DC(z, n=2048):
    zz = np.linspace(0, np.max(z), n); E = np.sqrt(0.3 * (1 + zz) ** 3 + 0.7)
    chi = np.concatenate([[0], np.cumsum(0.5 * (1 / E[1:] + 1 / E[:-1]) * np.diff(zz))]) * (c_SI / H0_SI) / Mpc
    return np.interp(z, zz, chi)
def unitvec(ra_deg, dec_deg):
    ra, dec = np.radians(ra_deg), np.radians(dec_deg)
    return np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]
def mgal_of(logMs): return 10 ** logMs * (1 + 10 ** (-0.69 * logMs + 6.63))
from astropy.io import fits
HB = fits.open(os.path.join(DATA, "KiDS_DR4_brightsample.fits"), memmap=True); bcat = HB[1].data
HL = fits.open(os.path.join(DATA, "KiDS_DR4_brightsample_LePhare.fits"), memmap=True); Lp = HL[1].data
r_ = np.array(bcat["MAG_AUTO_CALIB"], dtype="f8"); z_ = np.array(bcat["zphot_ANNz2"], dtype="f8")
logM_ = np.array(Lp["MASS_MED"], dtype="f8") + 0.15
ra_ = np.array(bcat["RAJ2000"], dtype="f8"); dec_ = np.array(bcat["DECJ2000"], dtype="f8")
del bcat, Lp; HB.close(); HL.close(); del HB, HL
ln = np.load(os.path.join(DATA, "lr_lenses.npz")); PL = np.load(os.path.join(DATA, "cfg110_perlens.npz"))
WW, WG, EDGES = PL["WW"], PL["WG"], PL["gbar_edges"]; WX = np.load(os.path.join(DATA, "cfg116_perlens.npz"))["WX"]
patch = np.load(os.path.join(DATA, "cfg96_stack.npz"))["patch"]
NL = len(ln["ra"]); typ = ln["typ"]; zl = ln["z"]; logMs = ln["logM"]; Mg = ln["Mgal"] * Msun; chil = ln["chi"]
e0 = EDGES[0]; e13 = EDGES[13]
RH = np.minimum(3.0, np.sqrt(G * Mg / e0) / Mpc); DMAX = RH + REACH; DA = chil / (1 + zl)
RE = np.minimum(np.sqrt(G * Mg[:, None] / EDGES[None, :14]) / Mpc, 3.0)
nb = (r_ < 20) & (z_ >= 0.02) & (z_ <= 0.8) & np.isfinite(logM_) & (logM_ > 7); inb = np.where(nb)[0]
xN = unitvec(ra_[inb], dec_[inb]); chiN = DC(z_[inb]); logMN = logM_[inb]
MbN = mgal_of(logMN)                                               # M_b of every pool object, Msun
ellN = np.sqrt(G * MbN * Msun / e0) / Mpc
kp = np.ascontiguousarray(np.c_[ra_[inb], dec_[inb]]).view(np.dtype((np.void, 16))).ravel()
kl = np.ascontiguousarray(np.c_[ln["ra"], ln["dec"]]).view(np.dtype((np.void, 16))).ravel()
okp = np.argsort(kp, kind="stable"); pos_ = np.minimum(np.searchsorted(kp[okp], kl), len(kp) - 1)
selfN = np.where(kp[okp][pos_] == kl, okp[pos_], -1); assert np.all(selfN >= 0)
zN = z_[inb].copy()                                                # RGK1: each pool object's photometric redshift (layout A's epoch)
del kp, kl, okp, pos_, r_, z_, logM_, ra_, dec_, nb
treeN = cKDTree(xN); xL = xN[selfN]
P(f"  pool {len(inb):,}; max log M_b of the pool {np.log10(MbN).max():.2f}  [{time.time() - T0:.0f} s, peak {mem():.0f} MB]")

# ------------------------------------------------------------------ form B's profile in units l = sqrt(G M_b / e0)
XG, WGL = np.polynomial.legendre.leggauss(24); R3 = (3.0 * Mpc) ** 2
def MB_over_Mb(x, xt, lam, a0):
    """M_B(<r) / M_b at r = x l (3D, PD1's rule): 1 + M_ph(min(x, xt)) / M_b + lam min(x, xt) / xt."""
    xc = np.minimum(x, xt); y = e0 / (a0 * xc * xc)
    return 1 + (np.sqrt(0.25 + 1.0 / y) - 0.5) + (lam * xc / xt if lam > 0 else 0.0)
def sB(x, xt, lam, a0):
    """4 G Sigma_B / e0 at radius x (projected, Sigma -> 0 at infinity, from 4 G DeltaSigma_B = G M_B(<R) / R^2)."""
    if not np.isfinite(xt):
        return Sf(e0 / x ** 2, a0) / e0
    v = (Sf(e0 / x ** 2, a0) - Sf(e0 / xt ** 2, a0)) / e0 + (lam / xt) * (1.0 / x - 1.0 / xt)
    return np.where(x < xt, v, 0.0)
X13 = math.sqrt(e0 / e13)                                         # the innermost measured radius in units l
def FB_true(x, xt, lam, a0):
    """4 M_2D(<x) / M_b (projected enclosed mass of the resolved profile, the B21-convention point included)."""
    return math.pi * MB_over_Mb(x, xt, lam, a0) + math.pi * x * x * sB(x, xt, lam, a0)
def mc_of(xt, lam, a0):
    """the centre point's mass (units 4 M / M_b): all projected mass inside x13 (the frozen band convention). Vectorised."""
    xt = np.asarray(xt, float); lam = np.asarray(lam, float); fin = np.isfinite(xt); xts = np.where(fin, xt, 1.0)
    xc = np.where(fin, np.minimum(X13, xts), X13); y = e0 / (a0 * xc * xc)
    MB = 1 + (np.sqrt(0.25 + 1.0 / y) - 0.5) + np.where(lam > 0, lam * xc / xts, 0.0)
    St = np.where(fin, Sf(e0 / xts ** 2, a0), 0.0)
    sb = np.where(X13 < xts, (Sf(e0 / X13 ** 2, a0) - St) / e0 + np.where(lam > 0, (lam / xts) * (1.0 / X13 - 1.0 / xts), 0.0), 0.0)
    sb = np.where(fin, sb, Sf(e0 / X13 ** 2, a0) / e0)
    return math.pi * MB + math.pi * X13 * X13 * sb
def FB(x, xt, lam, a0):
    """projected mass of the EXTENDED part only (beyond x13); the centre point is added analytically, never tabulated."""
    return FB_true(np.maximum(x, X13), xt, lam, a0) - float(mc_of(xt, lam, a0))
NR, ND = 801, 561
LNR = np.linspace(math.log(1e-3), math.log(60.0), NR); LND = np.linspace(math.log(1e-3), math.log(60.0), ND); DLR = LNR[1] - LNR[0]; DLD = LND[1] - LND[0]
XQ, WQ = np.polynomial.legendre.leggauss(48); TH = (XQ + 1) * math.pi / 2; WTH = WQ * math.pi / 2
def m_prof(r, delta, xt, lam, a0):
    m = np.zeros_like(r)
    full = r > delta
    if full.any(): m[full] = FB(r[full] - delta, xt, lam, a0)
    lo = np.maximum(np.abs(r - delta), X13); hi = np.minimum(r + delta, xt); okp = hi > lo   # extended part only beyond x13
    if okp.any():
        a, b = lo[okp][:, None], hi[okp][:, None]
        x = (a + b) / 2 - (b - a) / 2 * np.cos(TH)[None, :]; jac = (b - a) / 2 * np.sin(TH)[None, :]
        arg = np.clip((x * x + delta * delta - r[okp][:, None] ** 2) / (2 * x * delta), -1.0, 1.0)
        m[okp] += (2 * math.pi * x * sB(x, xt, lam, a0) * (np.arccos(arg) / math.pi) * jac * WTH[None, :]).sum(1)
    return m
def build_table(xt, lam, a0):
    T = np.zeros((NR, ND)); r = np.exp(LNR)
    for jd, dl in enumerate(np.exp(LND)):
        m = m_prof(r, dl, xt, lam, a0)
        T[:, jd] = np.concatenate([[0.0], np.cumsum((m[1:] + m[:-1]) * DLR)]) - m
    return T
def lookup(T, r, j0, h):
    t = np.clip((np.log(np.maximum(r, 1e-300)) - LNR[0]) / DLR, 0.0, NR - 1 - 1e-9); i0 = t.astype(np.int64); f = t - i0
    Tf = T.ravel(); base = i0 * ND + j0
    return Tf[base] * (1 - f) * (1 - h) + Tf[base + ND] * f * (1 - h) + Tf[base + 1] * (1 - f) * h + Tf[base + ND + 1] * f * h
def dindex(delta):
    t = np.clip((np.log(np.maximum(delta, 1e-300)) - LND[0]) / DLD, 0.0, ND - 1 - 1e-9); j0 = t.astype(np.int64); return j0, t - j0
def cell_kernel(T, rlo, rhi, delta):
    """the tabulated (extended) part only."""
    j0, h = dindex(delta)
    return (e0 / math.pi) * (lookup(T, rhi, j0, h) - lookup(T, rlo, j0, h)) / (rhi ** 2 - rlo ** 2)
def point_cell(mc, rlo, rhi, delta):
    with np.errstate(divide="ignore", invalid="ignore"):
        Jh = np.where(rhi > delta, 2 * np.log(rhi / delta) - 1, 0.0); Jl = np.where(rlo > delta, 2 * np.log(rlo / delta) - 1, 0.0)
    return (e0 / math.pi) * mc * (Jh - Jl) / (rhi ** 2 - rlo ** 2)

# ------------------------------------------------------------------ the profile of every galaxy, per footing
def params(f, Mb_sun):
    rt, rms, lam = halo_vec(TABS[f], Mb_sun)
    ell = np.sqrt(G * Mb_sun * Msun / e0)
    return rt / ell, lam                                            # x_t (with a leftover x_t = x_ms), lam = leftover / M_b
NODES, TBL = {}, {}
for fi, f in enumerate(FOOT):
    a0 = A0[f]
    xt_l, lam_l = params(f, ln["Mgal"]); xt_n, lam_n = params(f, MbN)
    lm = np.array([r["logMb"] for r in TABS[f]]); lv = np.array([r["leftover_over_Mb"] for r in TABS[f]])
    m_on = float(lm[np.argmax(lv > 0)]); m_u = float(lm[np.argmax(lv > 0) - 1])
    xt_u = float(np.median(params(f, 10 ** np.array([9.0, 10.0, 10.5]))[0]))
    spread = float(np.max(np.abs(params(f, 10 ** np.arange(8.0, m_u + 1e-9, 0.25))[0] / xt_u - 1)))
    P(f"  {f}: uncapped galaxies (log M_b <= {m_u:.2f}) truncated at x_t {xt_u:.5f} (g_t {e0 / xt_u ** 2:.4e} m/s^2; a0 / (s (s + 1)) "
      f"{a0 / (TABS[f][0]['share_over_Mb'] * (TABS[f][0]['share_over_Mb'] + 1)):.4e}); spread of x_t over uncapped nodes {spread:.1e}; leftover from log M_b > {m_on:.2f}")
    nodes = sorted(set([round(v, 4) for v in np.arange(m_u, m_on - 0.01, 0.05)] + [m_on - 1e-7, m_on + 1e-6]
                       + [round(v, 4) for v in np.arange(m_on + 0.05, max(np.log10(MbN).max(), 12.35) + 0.05, 0.05)]))   # PD1's leftover switches on just above m_on
    NODES[f] = dict(m_u=m_u, m_on=m_on, xt_u=xt_u, nodes=np.array(nodes))
    TBL[f] = [build_table(xt_u, 0.0, a0)] + [build_table(*[float(v[0]) for v in params(f, np.array([10 ** m]))], a0) for m in nodes]
    P(f"  {f}: {len(nodes) + 1} form-B tables built  [{time.time() - T0:.0f} s, peak {mem():.0f} MB]")
    frac_l = float((np.log10(ln["Mgal"]) > m_u).mean()); frac_n = float((np.log10(MbN) > m_u).mean())
    NODES[f].update(frac_lenses_beyond_universal=frac_l, frac_pool_beyond_universal=frac_n,
                    frac_lenses_with_leftover=float((lam_l > 0).mean()), frac_pool_with_leftover=float((lam_n > 0).mean()))
    P(f"  {f}: lenses beyond the universal truncation {100 * frac_l:.2f} % (with a leftover {100 * (lam_l > 0).mean():.2f} %); pool {100 * frac_n:.2f} % ({100 * (lam_n > 0).mean():.2f} %)")
def node_weights(f, logm):
    """table index pairs and weights: index 0 = universal table; k >= 1 = node k - 1."""
    nd = NODES[f]["nodes"]; uni = logm <= NODES[f]["m_u"]
    k = np.clip(np.searchsorted(nd, logm) - 1, 0, len(nd) - 2); w = np.clip((logm - nd[k]) / (nd[k + 1] - nd[k]), 0.0, 1.0)
    return np.where(uni, 0, k + 1), np.where(uni, 0, k + 2), np.where(uni, 0.0, w)

# ------------------------------------------------------------------ KA-B2 / KA-B3: the form-B kernels
P("\nKA-B2 / KA-B3: form-B kernels")
def ref_prof(xt, lam, a0, rlo, rhi, delta):
    """A1's reference: the extended profile integrated directly about the lens + the centre point (pi in units 4 M / M_b)."""
    R = np.concatenate([np.exp(np.linspace(math.log(1e-4 * rhi), math.log(rlo), 1600))[:-1], np.exp(np.linspace(math.log(rlo), math.log(rhi), 401))])
    psi = (np.arange(4096) + 0.5) * 2 * math.pi / 4096; cps = np.cos(psi); C = np.zeros(len(R))
    for i0 in range(0, len(R), 100):
        Rr = R[i0:i0 + 100][:, None]; X = np.sqrt(np.maximum(Rr * Rr + delta * delta - 2 * Rr * delta * cps[None, :], 1e-300))
        C[i0:i0 + 100] = np.where(X >= X13, sB(X, xt, lam, a0), 0.0).mean(1)
    lnR = np.log(R); fR = C * 2 * math.pi * R * R
    M = C[0] * math.pi * R[0] ** 2 + np.concatenate([[0.0], np.cumsum((fR[1:] + fR[:-1]) / 2 * np.diff(lnR))]); k0 = 1599
    g2 = 2 * M[k0:]; I = float(((g2[1:] + g2[:-1]) / 2 * np.diff(lnR[k0:])).sum())
    ext = (e0 / math.pi) * (I - (M[-1] - M[k0])) / (rhi ** 2 - rlo ** 2)
    def Jp(r): return 2 * math.log(r / delta) - 1 if r > delta else 0.0
    mc_ = float(FB_true(np.array([X13]), xt, lam, a0)[0])           # the centre point: all mass inside x13
    pt = (e0 / math.pi) * mc_ * (Jp(rhi) - Jp(rlo)) / (rhi ** 2 - rlo ** 2)
    return ext + pt
MAINT = np.load(os.path.join(CACHE, "ko2_tables_2401x1681.npy"), mmap_mode="r")
def law_total_kernel(fi, rlo, rhi, delta):
    """the law's whole profile from the main tables: centre point + inner + middle + outer + far."""
    NRm, NDm = MAINT.shape[0], MAINT.shape[1]
    lnr = np.linspace(math.log(1e-3), math.log(60.0), NRm); lnd = np.linspace(math.log(1e-3), math.log(60.0), NDm)
    def lk(r):
        t = np.clip((math.log(r) - lnr[0]) / (lnr[1] - lnr[0]), 0, NRm - 1 - 1e-9); i0 = int(t); fr = t - i0
        u = np.clip((math.log(delta) - lnd[0]) / (lnd[1] - lnd[0]), 0, NDm - 1 - 1e-9); j0 = int(u); hh = u - j0
        v = (np.asarray(MAINT[i0, j0]) * (1 - fr) * (1 - hh) + np.asarray(MAINT[i0 + 1, j0]) * fr * (1 - hh) + np.asarray(MAINT[i0, j0 + 1]) * (1 - fr) * hh
             + np.asarray(MAINT[i0 + 1, j0 + 1]) * fr * hh)
        return float(sum(v[2 * b + fi] for b in range(4)))
    mc = math.pi * Qf(e13, A0[FOOT[fi]]) / e13
    def Jc(r): return mc * (2 * math.log(r / delta) - 1) if r > delta else 0.0
    return (e0 / math.pi) * ((lk(rhi) + Jc(rhi)) - (lk(rlo) + Jc(rlo))) / (rhi ** 2 - rlo ** 2)
cfg = []
for i in range(300):
    li = rng.integers(NL); b = int(rng.integers(NB)); lMj = rng.uniform(8.0, 12.3)
    ellj = math.sqrt(G * mgal_of(lMj) * Msun / e0) / Mpc; rhi, rlo = RE[li, b], RE[li, b + 1]
    if rhi <= rlo * 1.0001: rhi, rlo = RE[li, 4], RE[li, 5]
    d = math.exp(rng.uniform(math.log(0.005), math.log(DMAX[li]))); cfg.append((lMj, rlo / ellj, rhi / ellj, d / ellj))
kb2, kb3 = {}, {}
for fi, f in (enumerate(FOOT) if not AMODE else []):               # RGK1: PD1's kernel checks run in PD1 mode only
    a0 = A0[f]; Tinf = build_table(np.inf, 0.0, a0)
    mcinf = float(mc_of(np.inf, 0.0, a0))
    v2 = np.array([(float(cell_kernel(Tinf, np.array([rl]), np.array([rh]), np.array([dl]))[0] + point_cell(mcinf, np.array([rl]), np.array([rh]), np.array([dl]))[0]),
                    law_total_kernel(fi, rl, rh, dl)) for _, rl, rh, dl in cfg])
    mx = np.max(np.abs(v2[:, 1])); kb2[f] = (int((np.abs(v2[:, 0] - v2[:, 1]) > 0.01 * np.abs(v2[:, 1]) + 0.003 * mx).sum()), float(np.max(np.abs(v2[:, 0] - v2[:, 1])) / mx))
    del Tinf
    v3 = []
    for k, (lMj, rl, rh, dl) in enumerate(cfg):
        logmb = math.log10(mgal_of(lMj)); a_, b_, w_ = node_weights(f, np.array([logmb]))
        kt = float((1 - w_[0]) * cell_kernel(TBL[f][a_[0]], np.array([rl]), np.array([rh]), np.array([dl]))[0] + w_[0] * cell_kernel(TBL[f][b_[0]], np.array([rl]), np.array([rh]), np.array([dl]))[0])
        xt, lam = [float(v[0]) for v in params(f, np.array([10 ** logmb]))]
        kt += float(point_cell(float(mc_of(xt, lam, a0)), np.array([rl]), np.array([rh]), np.array([dl]))[0])
        v3.append((kt, ref_prof(xt, lam, a0, rl, rh, dl)))
    v3 = np.array(v3); mx = np.max(np.abs(v3[:, 1])); kb3[f] = (int((np.abs(v3[:, 0] - v3[:, 1]) > 0.01 * np.abs(v3[:, 1]) + 0.003 * mx).sum()), float(np.max(np.abs(v3[:, 0] - v3[:, 1])) / mx))
if not AMODE:
    check("KA-B2b truncation off: the form-B table equals the law's whole profile from the main tables (300 configurations)", all(v[0] == 0 for v in kb2.values()),
          "; ".join(f"{f}: {v[0]} outside, max {v[1]:.1e} of max" for f, v in kb2.items()))
    check("KA-B3 form-B kernels (node-interpolated in mass) against direct quadrature about the lens (300 configurations, masses 10^8-10^12.3)", all(v[0] == 0 for v in kb3.values()),
          "; ".join(f"{f}: {v[0]} outside, max {v[1]:.1e} of max" for f, v in kb3.items()))
P(f"  [{time.time() - T0:.0f} s, peak {mem():.0f} MB]")
if os.environ.get("KO2B_STAGE") == "kernels":
    sys.exit(0)

# ------------------------------------------------------------------ own form-B cells
def own_B(fi, trunc=True):
    f = FOOT[fi]; a0 = A0[f]; out = np.zeros((NL, NB))
    rt, rms, lam = halo_vec(TABS[f], ln["Mgal"])
    if not trunc: rt = np.full(NL, np.inf); lam = np.zeros(NL)
    for b in range(NB):
        lo = np.sqrt(G * Mg / EDGES[b + 1]); hi = np.minimum(np.sqrt(G * Mg / EDGES[b]), 3.0 * Mpc); ok = hi > lo
        acc = np.zeros(NL)
        for (p, q) in ((lo, np.clip(rt, lo, hi)), (np.clip(rt, lo, hi), hi)):          # split at R_trunc (= R_ms with a leftover)
            t = p[:, None] ** 2 + (q ** 2 - p ** 2)[:, None] * (XG[None, :] + 1) / 2; R = np.sqrt(t)
            rc = np.minimum(R, rt[:, None]); y = G * Mg[:, None] / (a0 * rc * rc)
            M = Mg[:, None] * (1 + np.sqrt(0.25 + 1.0 / y) - 0.5) + lam[:, None] * Mg[:, None] * rc / np.where(np.isfinite(rt), rt, 1.0)[:, None]
            acc += (G * M / t * WGL[None, :]).sum(1) / 2 * (q ** 2 - p ** 2)
        out[:, b] = np.where(ok, acc / np.where(ok, hi ** 2 - lo ** 2, 1.0), 0.0)
    return out
LAWC = {}
for fi, f in enumerate(FOOT):
    L = np.zeros((NL, NB))
    for b in range(NB):
        t_lo = G * Mg / EDGES[b + 1]; t_hi = np.minimum(G * Mg / EDGES[b], R3); ok = t_hi > t_lo
        t = t_lo[:, None] + (t_hi - t_lo)[:, None] * (XG[None, :] + 1) / 2
        L[:, b] = np.where(ok, (glaw(G * Mg[:, None] / t, A0[f]) * WGL[None, :]).sum(1) / 2, 0.0)
    LAWC[f] = L
kb2a = max(float(np.max(np.abs(own_B(fi, trunc=False) - LAWC[f]) / np.maximum(LAWC[f], 1e-300) * (LAWC[f] > 0))) for fi, f in enumerate(FOOT))
check("KA-B2a truncation off: own form-B cells equal the law's own cells to 1e-6", kb2a < 1e-6, f"max relative deviation {kb2a:.1e}")
OWNB = {f: own_B(fi) for fi, f in enumerate(FOOT)}

# ================================================================== RGK1: layout A (adopted rule 6) on every lens and neighbour
def prof_fns(m3, xe, Xtot):
    """A3's projected profile, generic: m3(x) the cold enclosed mass / M_b at x (units l), edge xe (cold mass Xtot there).
    4 G Sigma / e0 = -m3(x) / x^2 + 2 int_x^inf m3 / x'^3 dx' (the baryon point adds nothing at x > 0); FB_true = 4 M_2D / M_b."""
    xg = np.geomspace(1e-7, xe, 12000); mg = m3(xg); f_ = mg / xg ** 2; lx = np.log(xg)
    I = np.concatenate([np.cumsum(((f_[1:] + f_[:-1]) / 2 * np.diff(lx))[::-1])[::-1], [0.0]]) + Xtot / (2 * xe * xe)
    sg = -f_ + 2 * I
    def sBf(x):
        x = np.asarray(x, float); return np.where(x < xe, np.interp(np.log(np.maximum(x, 1e-300)), lx, sg), 0.0)
    def FBt(x):
        x = np.asarray(x, float); return math.pi * (1 + m3(x)) + math.pi * x * x * sBf(x)
    mc = float(FBt(np.array([X13]))[0])
    def FBx(x): return FBt(np.maximum(x, X13)) - mc
    return dict(sB=sBf, FBt=FBt, FB=FBx, mc=mc, xe=xe)
def m_prof_gen(r, delta, F):
    m = np.zeros_like(r)
    full = r > delta
    if full.any(): m[full] = F["FB"](r[full] - delta)
    lo = np.maximum(np.abs(r - delta), X13); hi = np.minimum(r + delta, F["xe"]); okp = hi > lo
    if okp.any():
        a, b = lo[okp][:, None], hi[okp][:, None]
        x = (a + b) / 2 - (b - a) / 2 * np.cos(TH)[None, :]; jac = (b - a) / 2 * np.sin(TH)[None, :]
        arg = np.clip((x * x + delta * delta - r[okp][:, None] ** 2) / (2 * x * delta), -1.0, 1.0)
        m[okp] += (2 * math.pi * x * F["sB"](x) * (np.arccos(arg) / math.pi) * jac * WTH[None, :]).sum(1)
    return m
def build_table_gen(F):
    T = np.zeros((NR, ND)); r = np.exp(LNR)
    for jd, dl in enumerate(np.exp(LND)):
        m = m_prof_gen(r, dl, F)
        T[:, jd] = np.concatenate([[0.0], np.cumsum((m[1:] + m[:-1]) * DLR)]) - m
    return T
def ref_prof_gen(F, rlo, rhi, delta):
    """A1's reference (ref_prof, copied) with the generic profile."""
    R = np.concatenate([np.exp(np.linspace(math.log(1e-4 * rhi), math.log(rlo), 1600))[:-1], np.exp(np.linspace(math.log(rlo), math.log(rhi), 401))])
    psi = (np.arange(4096) + 0.5) * 2 * math.pi / 4096; cps = np.cos(psi); C = np.zeros(len(R))
    for i0 in range(0, len(R), 100):
        Rr = R[i0:i0 + 100][:, None]; Xd = np.sqrt(np.maximum(Rr * Rr + delta * delta - 2 * Rr * delta * cps[None, :], 1e-300))
        C[i0:i0 + 100] = np.where(Xd >= X13, F["sB"](Xd), 0.0).mean(1)
    lnR = np.log(R); fR = C * 2 * math.pi * R * R
    M = C[0] * math.pi * R[0] ** 2 + np.concatenate([[0.0], np.cumsum((fR[1:] + fR[:-1]) / 2 * np.diff(lnR))]); k0 = 1599
    g2 = 2 * M[k0:]; I = float(((g2[1:] + g2[:-1]) / 2 * np.diff(lnR[k0:])).sum())
    ext = (e0 / math.pi) * (I - (M[-1] - M[k0])) / (rhi ** 2 - rlo ** 2)
    def Jp(r): return 2 * math.log(r / delta) - 1 if r > delta else 0.0
    return ext + (e0 / math.pi) * F["mc"] * (Jp(rhi) - Jp(rlo)) / (rhi ** 2 - rlo ** 2)
def fns_of(p, a0):
    q = math.sqrt(a0 / e0)                                          # l / r_M
    return prof_fns(lambda x, p=p, q=q: E.M3(p, np.asarray(x, float) * q), p["xta"] / q, p["X"])
if AMODE:
    if LAYOUT.startswith("LCDM"):
        LYF = os.path.join(HERE, f"ko3_layout_{LAYOUT}.npz"); LY = np.load(LYF); LJ = json.load(open(os.path.join(HERE, f"ko3_layout_{LAYOUT}.json")))
    else:
        LYF = os.path.join(RGK1, f"rgk1_layout{TAG}.npz"); LY = np.load(LYF); LJ = json.load(open(os.path.join(RGK1, f"rgk1_layout{TAG}.json")))
    P(f"\nlayout {LAYOUT}: known answers {LJ['KA']}")
    RES_L = dict(KA_layout=LJ["KA"])
    if not LJ["KA_ok"]:
        P("A layout known answer fails: no prediction and no word are printed.")
        json.dump(dict(lane="RGK1", layout=LAYOUT, twin=MUT, stopped_at="KA-L1/KA-L2", KA_layout=LJ["KA"]), open(os.path.join(HERE, f"ko3_plants_{LAYOUT}{SUF}.json"), "w"), indent=1)
        open(os.path.join(HERE, f"ko3_plants_{LAYOUT}{SUF}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0 if MUT else 1)
    VI = 0; LMG, ZG = LY["LMG"], LY["ZG"]
    del TBL
    XG96, W96 = np.polynomial.legendre.leggauss(96)
    def own_A(fi, law=False):
        f = FOOT[fi]; a0 = A0[f]; out = np.zeros((NL, NB)); rM = np.sqrt(G * Mg / a0)
        cor = E.corners(LMG, ZG, np.log10(ln["Mgal"]), zl)
        for c0 in range(0, NL, 4000):
            sl = slice(c0, min(c0 + 4000, NL)); pcs = [({k: LY[k][fi, VI][ic[sl], jc[sl]][:, None] for k in E.KEYS}, wc[sl][:, None]) for ic, jc, wc in cor]
            for b in range(NB):
                lo = np.sqrt(G * Mg[sl] / EDGES[b + 1]); hi = np.minimum(np.sqrt(G * Mg[sl] / EDGES[b]), 3.0 * Mpc); ok = hi > lo
                t = lo[:, None] ** 2 + (hi ** 2 - lo ** 2)[:, None] * (XG96[None, :] + 1) / 2; x = np.sqrt(t) / rM[sl][:, None]
                m3 = E.Mph(x) if law else sum(w_ * E.M3(p_, x) for p_, w_ in pcs)
                out[sl, b] = np.where(ok, (G * Mg[sl][:, None] * (1 + m3) / t * W96[None, :]).sum(1) / 2, 0.0)
        return out
    kk2a = max(float(np.max(np.abs(own_A(fi, law=True) - LAWC[f]) / np.maximum(LAWC[f], 1e-300) * (LAWC[f] > 0))) for fi, f in enumerate(FOOT))
    check("KA-K2a layout-A own-cell quadrature with the law (no end) equals the law's own cells to 1e-6", kk2a < 1e-6, f"max relative deviation {kk2a:.1e}")
    OWNB = {f: own_A(fi) for fi, f in enumerate(FOOT)}
    P(f"  own layout-A cells done  [{time.time() - T0:.0f} s, peak {mem():.0f} MB]")
    # KA-K3: the generic table builder fed PD1's profile reproduces PD1's own table builder
    kk3 = 0.0
    for fi, f in enumerate(FOOT):
        a0 = A0[f]
        for lmb in (9.5, 11.6, 11.9):
            xt, lam = [float(v[0]) for v in params(f, np.array([10 ** lmb]))]
            Fp = prof_fns(lambda x, xt=xt, lam=lam, a0=a0: MB_over_Mb(np.asarray(x, float), xt, lam, a0) - 1.0, xt, float(MB_over_Mb(np.array([xt]), xt, lam, a0)[0]) - 1.0)
            Tg = build_table_gen(Fp); Tp = build_table(xt, lam, a0); kk3 = max(kk3, float(np.max(np.abs(Tg - Tp)) / np.max(np.abs(Tp))), abs(Fp["mc"] / float(mc_of(xt, lam, a0)) - 1))
    check("KA-K3 the generic J-table builder fed PD1's profile reproduces PD1's builder (3 masses per footing; 1e-3 of the table's max)", kk3 < 1e-3, f"max deviation {kk3:.1e} of max")
    # node tables in (log M, z), linear in both
    NMn = np.round(np.arange(float(os.environ.get("RGK1_NM_LO", "7.75")), 12.5001, float(os.environ.get("RGK1_NM_STEP", "0.25"))), 4); NZn = np.round(np.arange(0.0, 0.8001, 0.2), 4)
    TBLA, MCNODE = {}, {}
    for fi, f in enumerate(FOOT):
        TBLA[f] = []; MCNODE[f] = []
        for lm in NMn:
            for z in NZn:
                i = int(np.argmin(np.abs(LMG - lm))); jz = int(np.argmin(np.abs(ZG - z))); assert abs(LMG[i] - lm) < 1e-9 and abs(ZG[jz] - z) < 1e-9
                Fn = fns_of(E.node_params(LY, fi, VI, i, jz), A0[f]); TBLA[f].append(build_table_gen(Fn).astype(np.float32)); MCNODE[f].append(Fn["mc"])
        MCNODE[f] = np.array(MCNODE[f])
        P(f"  {f}: {len(TBLA[f])} layout-A tables built (log M {NMn[0]}-{NMn[-1]} by 0.25, z {NZn[0]}-{NZn[-1]} by 0.2)  [{time.time() - T0:.0f} s, peak {mem():.0f} MB]")
    TBL = TBLA
    def nb_corners_lmz(lm, z):
        fi_ = np.clip((lm - NMn[0]) / (NMn[1] - NMn[0]), 0, len(NMn) - 1 - 1e-9); im = np.floor(fi_).astype(np.int64); aa = fi_ - im
        fj_ = np.clip((z - NZn[0]) / (NZn[1] - NZn[0]), 0, len(NZn) - 1 - 1e-9); iz = np.floor(fj_).astype(np.int64); bb = fj_ - iz
        return [((im + di) * len(NZn) + iz + dj, wi * wj) for di, wi in ((0, 1 - aa), (1, aa)) for dj, wj in ((0, 1 - bb), (1, bb))]
    def nb_corners(f, j): return nb_corners_lmz(np.log10(MbN[j]), zN[j])
    MCN = {f: sum(w_ * MCNODE[f][t_] for t_, w_ in nb_corners_lmz(np.log10(MbN), zN)) for f in FOOT}
    # KA-N: node-interpolated kernels against direct quadrature with the exact layout at the neighbour's own (M, z)
    if LAYOUT in ("A_c", "LCDM"):
        kn = {}
        for fi, f in enumerate(FOOT):
            a0 = A0[f]; rr = np.random.default_rng(152 + fi); v3 = []
            for n in range(300):
                p = {k: float(LY[f"KAN_{k}"][fi, n]) for k in E.KEYS}; lm, z = float(LY["KAN_lm"][n]), float(LY["KAN_z"][n])
                li = rr.integers(NL); b = int(rr.integers(NB)); ellj = math.sqrt(G * 10 ** lm * Msun / e0) / Mpc; rhi, rlo = RE[li, b], RE[li, b + 1]
                if rhi <= rlo * 1.0001: rhi, rlo = RE[li, 4], RE[li, 5]
                d = math.exp(rr.uniform(math.log(0.005), math.log(DMAX[li]))); rl, rh, dl = rlo / ellj, rhi / ellj, d / ellj
                cw = nb_corners_lmz(np.array([lm]), np.array([z]))
                kt = sum(float(w_[0]) * float(cell_kernel(TBL[f][int(t_[0])], np.array([rl]), np.array([rh]), np.array([dl]))[0]) for t_, w_ in cw if w_[0] > 0)
                kt += float(point_cell(sum(float(w_[0]) * MCNODE[f][int(t_[0])] for t_, w_ in cw), np.array([rl]), np.array([rh]), np.array([dl]))[0])
                v3.append((kt, ref_prof_gen(fns_of(p, a0), rl, rh, dl)))
            v3 = np.array(v3); mx = np.max(np.abs(v3[:, 1])); kn[f] = (int((np.abs(v3[:, 0] - v3[:, 1]) > 0.01 * np.abs(v3[:, 1]) + 0.003 * mx).sum()), float(np.max(np.abs(v3[:, 0] - v3[:, 1])) / mx))
            bad = np.where(np.abs(v3[:, 0] - v3[:, 1]) > 0.01 * np.abs(v3[:, 1]) + 0.003 * mx)[0]
            P(f"    KA-N {f} configurations outside the line (log M, z, table, direct): " + "; ".join(f"{LY['KAN_lm'][k]:.2f}, {LY['KAN_z'][k]:.2f}, {v3[k, 0]:.3e}, {v3[k, 1]:.3e}" for k in bad[:12]))
        check("KA-N layout-A kernels (node-interpolated in log M and z) against direct quadrature with the exact layout (300 configurations per footing)", all(v[0] == 0 for v in kn.values()),
              "; ".join(f"{f}: {v[0]} outside, max {v[1]:.1e} of max" for f, v in kn.items()))
        P(f"  [{time.time() - T0:.0f} s, peak {mem():.0f} MB]")
    # lenses and pool objects faster than v*(z) (reference layout at every radius), at the nearest grid node
    AB = {}
    for fi, f in enumerate(FOOT):
        il = np.clip(np.rint((np.log10(ln["Mgal"]) - LMG[0]) / (LMG[1] - LMG[0])).astype(int), 0, len(LMG) - 1); jl = np.clip(np.rint((zl - ZG[0]) / (ZG[1] - ZG[0])).astype(int), 0, len(ZG) - 1)
        ip = np.clip(np.rint((np.log10(MbN) - LMG[0]) / (LMG[1] - LMG[0])).astype(int), 0, len(LMG) - 1); jp = np.clip(np.rint((zN - ZG[0]) / (ZG[1] - ZG[0])).astype(int), 0, len(ZG) - 1)
        AB[f] = dict(lenses=int(LY["ABOVE"][fi][il, jl].sum()), n_lenses=int(NL), pool=int(LY["ABOVE"][fi][ip, jp].sum()), n_pool=int(len(MbN)))
        P(f"  {f}: faster than v*(z), reference layout kept: lenses {AB[f]['lenses']:,} of {NL:,}; pool objects {AB[f]['pool']:,} of {len(MbN):,}")
    RES_L["above_vstar"] = AB
    if os.environ.get("KO2B_STAGE") == "akernels":                # numerics check only, before any neighbour sum or fit
        sys.exit(0)

# ------------------------------------------------------------------ neighbour form-B sums (real - mean of the five shuffles, as the main columns)
def chunk_B(ids, qx, qself, fi):
    f = FOOT[fi]; n = len(ids); out = np.zeros((n, NB))
    chord = 2 * np.sin(DMAX[ids] * (1 + zl[ids]) / chil[ids] / 2)
    lists = treeN.query_ball_point(qx, r=chord)
    c = np.fromiter((len(x) for x in lists), dtype=np.int64, count=n); tot = int(c.sum())
    if tot == 0: return out
    li = np.repeat(np.arange(n), c); j = np.fromiter((jj for x in lists for jj in x), dtype=np.int64, count=tot); del lists
    gl = ids[li]; dchi = np.abs(chiN[j] - chil[gl]); keep = (j != qself[li]) & (dchi < W_PRI)
    li, j, gl = li[keep], j[keep], gl[keep]
    d = 2 * np.arcsin(np.minimum(np.linalg.norm(xN[j] - qx[li], axis=1) / 2, 1.0)) * DA[gl]
    keep = (d >= DMIN) & (d < DMAX[gl]); li, j, gl, d = li[keep], j[keep], gl[keep], d[keep]
    if len(li) == 0: return out
    ell = ellN[j]; delta = d / ell; REl = RE[gl]
    CW = nb_corners(f, j)                                            # RGK1: list of (table index, weight) per pair
    K = np.zeros((len(li), NB))
    mcj = MCN[f][j]; rp0 = REl[:, 0] / ell
    for b in range(NB):
        rn0 = REl[:, b + 1] / ell; den0 = rp0 ** 2 - rn0 ** 2
        K[:, b] += np.where(den0 > 1e-12 * rp0 ** 2, point_cell(mcj, rn0, rp0, delta), 0.0); rp0 = rn0
    for tix in np.unique(np.concatenate([t_[w_ > 0] for t_, w_ in CW])):
        wt = sum(np.where(t_ == tix, w_, 0.0) for t_, w_ in CW); s_ = wt > 0
        if not s_.any(): continue
        T = TBL[f][tix]; j0, h = dindex(delta[s_]); el = ell[s_]
        Jp = lookup(T, REl[s_, 0] / el, j0, h); rp = REl[s_, 0] / el
        for b in range(NB):
            rn = REl[s_, b + 1] / el; Jn = lookup(T, rn, j0, h); den = rp ** 2 - rn ** 2
            K[s_, b] += wt[s_] * np.where(den > 1e-12 * rp ** 2, (e0 / math.pi) * (Jp - Jn) / np.where(den > 0, den, 1.0), 0.0)
            Jp, rp = Jn, rn
    for b in range(NB):
        out[:, b] = np.bincount(li, weights=K[:, b], minlength=n)
    return out
perms = [np.random.default_rng(52 + s).permutation(NL) for s in range(NSHUF)]
if not AMODE:
    MCN = {f: mc_of(*params(f, MbN), A0[f]) for f in FOOT}                  # each pool object's own centre point
    def nb_corners(f, j):
        ka, kb, w = node_weights(f, np.log10(MbN[j])); return [(ka, 1 - w), (kb, w)]
NBB = {f: np.zeros((NL, NB)) for f in FOOT}
P("\nneighbour form-B sums (real positions minus the mean of the five shuffles)")
CH = 1200
for c0 in range(0, NL, CH):
    ids = np.arange(c0, min(c0 + CH, NL))
    for fi, f in enumerate(FOOT):
        real = chunk_B(ids, xL[ids], selfN[ids], fi)
        sh = sum(chunk_B(ids, xL[perms[s][ids]], selfN[perms[s][ids]], fi) for s in range(NSHUF)) / NSHUF
        NBB[f][ids] = real - sh
    if (c0 // CH) % 30 == 0:
        P(f"  lenses {c0 + len(ids):,} / {NL:,}  [{time.time() - T0:.0f} s, peak {mem():.0f} MB]")
del TBL

# ------------------------------------------------------------------ KO3: save the planted sums and stop
PDIR = os.environ.get("KO3_PLANTS", ""); assert PDIR
np.savez(os.path.join(PDIR, f"plant_{LAYOUT}{SUF}.npz"), **{f"own_{f}": OWNB[f] for f in FOOT}, **{f"nb_{f}": NBB[f] for f in FOOT})
RES = dict(lane="KO3", part=f"plants {LAYOUT}", copy_of="RKB1 rkb1_ko2B.py (sha256 e13551073c criteria)", checks=CHK, rgk1=RES_L,
           cpu_s=time.process_time() - CPU0, runtime_s=time.time() - T0, peak_MB=mem())
P(f"plant saved; checks {sum(CHK.values())} of {len(CHK)} pass.  Compute: wall {RES['runtime_s']:.0f} s, CPU {RES['cpu_s']:.0f} s, peak {RES['peak_MB']:.0f} MB.  Adopts nothing.")
def _clean(o):
    if isinstance(o, dict): return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [_clean(v) for v in o]
    if isinstance(o, (np.floating,)): return float(o)
    if isinstance(o, (np.integer,)): return int(o)
    if isinstance(o, np.bool_): return bool(o)
    return o
json.dump(_clean(RES), open(os.path.join(HERE, f"ko3_plants_{LAYOUT}{SUF}.json"), "w"), indent=1)
open(os.path.join(HERE, f"ko3_plants_{LAYOUT}{SUF}.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if all(CHK.values()) else 1)
# ------------------------------------------------------------------ fit the planted sums with KO2's designs (main normal matrix rebuilt from the cache)
OWNF = None
def own_cells_all(fi):
    own = np.zeros((NL, NB, 4)); a0 = A0[FOOT[fi]]
    def bk(g, B):
        if B == 0: return g * Qf(e13, a0) / e13
        g1 = EDGES[{1: 7, 2: 4, 3: 0}[B]]; g2 = EDGES[{1: 13, 2: 7, 3: 4}[B]]
        return np.where(g >= g2, 0.0, np.where(g >= g1, glaw(g, a0) - g * Qf(g2, a0) / g2, g * (Qf(g1, a0) / g1 - Qf(g2, a0) / g2)))
    for c0 in range(0, NL, 20000):
        sl = slice(c0, c0 + 20000); M_ = Mg[sl]
        for b in range(NB):
            t_lo = G * M_ / EDGES[b + 1]; t_hi = np.minimum(G * M_ / EDGES[b], R3); ok = t_hi > t_lo
            t = t_lo[:, None] + (t_hi - t_lo)[:, None] * (XG[None, :] + 1) / 2; g = G * M_[:, None] / t
            for B in range(4): own[sl, b, B] = np.where(ok, (bk(g, B) * WGL[None, :]).sum(1) / 2, 0.0)
    return own
# classes, exactly as ko2.py (weights only)
urN = None
HB = fits.open(os.path.join(DATA, "KiDS_DR4_brightsample_LePhare.fits"), memmap=True); Lp = HB[1].data
urN = (np.array(Lp["MAG_ABS_u"], dtype="f8") - np.array(Lp["MAG_ABS_r"], dtype="f8"))[inb]; del Lp; HB.close(); del HB
wl = WW[:, :NB].sum(1); THR = {}
for t in (0, 1):
    m = typ == t; o = np.argsort(logMs[m]); lv_ = logMs[m][o]; cw = np.cumsum(wl[m][o]); v = float(lv_[np.searchsorted(cw, 0.5 * cw[-1])])
    THR[t] = 0.5 * (v + float(logMN[logMN > v].min()))
def class_of(logm, ur, giant_ok=True):
    t = (ur > 2.0).astype(np.int64); thr = np.where(t == 1, THR[1], THR[0]); c = 2 * t + (logm >= thr).astype(np.int64)
    return np.where(logm >= 11.0, 4, c) if giant_ok else c
CLS = class_of(logMs, np.where(typ == 1, 3.0, 1.0), giant_ok=False)
NBASE = 41
XFILES = [os.path.join(CACHE, f"ko2_X230_{f}.f32") for f in FOOT]
def read_X(fi, c0, n):
    return np.fromfile(XFILES[fi], dtype=np.float32, count=n * NB * 25, offset=c0 * NB * 25 * 4).reshape(n, NB, 25).astype(np.float64)
XFILES115 = [os.path.join(CACHE, f"ko2_X115_{f}.f64") for f in FOOT]          # RKB1
def read_X115(fi, c0, n):
    return np.fromfile(XFILES115[fi], dtype=np.float64, count=n * NB * 25, offset=c0 * NB * 25 * 8).reshape(n, NB, 25)
def design(kind, closure="continued"):
    cols, names = [], []
    def add(entries, name):
        v = np.zeros(NBASE)
        for e_ in entries: v[e_] += 1.0
        cols.append(v); names.append(name)
    oc = lambda c, B: 4 * c + B; nc = lambda g, B: 16 + 5 * g + B
    if kind == "untied":
        for c in range(4):
            add([oc(c, 0)], (c, "centre")); add([oc(c, 1)], (c, "inner")); add([oc(c, 2), oc(c, 3)], (c, "ext"))
        for g in range(5):
            add([nc(g, 0)], ("nb", g, "centre")); add([nc(g, 1)], ("nb", g, "inner")); add([nc(g, 2), nc(g, 3), nc(g, 4)], ("nb", g, "ext"))
        return np.array(cols).T, names
    far = [4] if closure == "continued" else []                       # RKB1: KO2's closure switch (B2 = "zero")
    for c in range(5):
        o = c < 4
        add(([oc(c, 0)] if o else []) + [nc(c, 0)], (c, "centre")); add(([oc(c, 1)] if o else []) + [nc(c, 1)], (c, "inner"))
        if kind == "primary":
            add(([oc(c, 2), oc(c, 3)] if o else []) + [nc(c, 2), nc(c, 3)] + [nc(c, B) for B in far], (c, "ext"))
        else:
            add(([oc(c, 2)] if o else []) + [nc(c, 2)], (c, "middle")); add(([oc(c, 3)] if o else []) + [nc(c, 3), nc(c, 4)], (c, "outer"))
    return np.array(cols).T, names
def solve(N, v, T):
    Nt, vt = N.sum(0), v.sum(0); M = T.T @ Nt @ T; b = T.T @ vt; sc = 1 / np.sqrt(np.diag(M))
    a = sc * np.linalg.solve(M * sc[:, None] * sc[None, :], b * sc); al = np.zeros((NPAT, T.shape[1]))
    for p in range(NPAT):
        Mp = T.T @ (Nt - N[p]) @ T; bp = T.T @ (vt - v[p]); al[p] = sc * np.linalg.solve(Mp * sc[:, None] * sc[None, :], bp * sc)
    return a, al
def jk(xl): xl = np.asarray(xl); return float(np.sqrt((NPAT - 1) / NPAT * ((xl - xl.mean(0)) ** 2).sum(0)))
RES = dict(lane="KO2", stage="form B prediction", amendment="ece364d804", note="reported comparison only", checks=CHK, nodes={f: dict((k, (v.tolist() if isinstance(v, np.ndarray) else v)) for k, v in NODES[f].items()) for f in FOOT},
           share_over_Mb={f: TABS[f][0]["share_over_Mb"] for f in FOOT}, foot={})
TYPN = {0: "late", 1: "early"}
for fi, f in enumerate(FOOT):
    own = own_cells_all(fi)
    W = np.array([float((WW[CLS == c, :NB] * own[CLS == c].sum(2) ** 2).sum()) for c in range(4)]); WCL = {0: W[:2] / W[:2].sum(), 1: W[2:] / W[2:].sum()}
    N = np.zeros((NPAT, NBASE, NBASE)); vB = np.zeros((NPAT, NBASE)); vX = np.zeros((NPAT, NBASE)); vD = np.zeros((NPAT, NBASE)); vM3 = np.zeros((NPAT, NBASE))
    N1 = np.zeros((NPAT, NBASE, NBASE)); vB1 = np.zeros((NPAT, NBASE)); vX1 = np.zeros((NPAT, NBASE)); vD1 = np.zeros((NPAT, NBASE))   # RKB1: B1 (115 Mpc columns)
    WGM3 = WG[:, :NB].copy(); WGM3[np.ix_(typ == 0, np.arange(7))] *= 0.4
    mB = OWNB[f] + NBB[f]
    vL = None
    for c0 in range(0, NL, 5000):
        ids = np.arange(c0, min(c0 + 5000, NL)); n = len(ids); x = np.zeros((n, NB, NBASE))
        for c in range(4):
            m = CLS[ids] == c; x[m, :, 4 * c:4 * c + 4] = own[ids][m]
        x[:, :, 16:] = read_X(fi, c0, n); ww = WW[ids, :NB]
        oh = sparse.csr_matrix((np.ones(n), (patch[ids], np.arange(n))), shape=(NPAT, n))
        N += (oh @ np.einsum("nb,nbk,nbl->nkl", ww, x, x, optimize=True).reshape(n, -1)).reshape(NPAT, NBASE, NBASE)
        vB += oh @ np.einsum("nb,nbk->nk", ww * mB[ids], x)
        vX += oh @ np.einsum("nb,nbk->nk", 4 * G * WX[ids, :NB] * (ww > 0), x)
        vD += oh @ np.einsum("nb,nbk->nk", 4 * G * WG[ids, :NB] * (ww > 0), x)
        vM3 += oh @ np.einsum("nb,nbk->nk", 4 * G * WGM3[ids] * (ww > 0), x)
        x1 = x.copy(); x1[:, :, 16:] = read_X115(fi, c0, n)                # RKB1
        N1 += (oh @ np.einsum("nb,nbk,nbl->nkl", ww, x1, x1, optimize=True).reshape(n, -1)).reshape(NPAT, NBASE, NBASE)
        vB1 += oh @ np.einsum("nb,nbk->nk", ww * mB[ids], x1)
        vX1 += oh @ np.einsum("nb,nbk->nk", 4 * G * WX[ids, :NB] * (ww > 0), x1)
        vD1 += oh @ np.einsum("nb,nbk->nk", 4 * G * WG[ids, :NB] * (ww > 0), x1); del x1
    vL = N.sum(axis=2)                                              # the law everywhere: every base column at amplitude 1
    F = {}
    for kind, nb_ in (("primary", "ext"), ("secondary", "outer"), ("untied", "ext")):
        T, names = design(kind); F[kind] = {}
        for tag, vv in (("noiseless", vB), ("with WX noise", vB + vX), ("law everywhere, noiseless (KA-B4)", vL), ("data (check against ko2.json)", vD), ("data, M3 (D2)", vM3)):
            a, al = solve(N, vv, T); F[kind][tag] = {}
            for t in (0, 1):
                cs = (2 * t, 2 * t + 1); Wt = WCL[t]
                inum = [names.index((c, nb_)) for c in cs]; iden = [names.index((c, "inner")) for c in cs]
                R = float(Wt @ a[inum]) / float(Wt @ a[iden]); Rl = (al[:, inum] @ Wt) / (al[:, iden] @ Wt)
                per = {f"{['late-low', 'late-high', 'early-low', 'early-high'][c]}": float(a[names.index((c, nb_))] / a[names.index((c, 'inner'))]) for c in cs}
                F[kind][tag][TYPN[t]] = dict(R=R, s=jk(Rl), per_class=per, Rl=Rl)
            P(f"  {f:9s} {kind:9s} {tag:32s}: " + "; ".join(f"{TYPN[t]} R {F[kind][tag][TYPN[t]]['R']:+.3f} +- {F[kind][tag][TYPN[t]]['s']:.3f} "
                                                       f"(classes {', '.join(f'{k} {v:+.2f}' for k, v in F[kind][tag][TYPN[t]]['per_class'].items())})" for t in (0, 1)))
    # ---------------- RKB1: B1 and B2 (same plant; the instrument changes)
    def ratio(a, al, names, t, nb_="ext"):
        cs = (2 * t, 2 * t + 1); Wt = WCL[t]; inum = [names.index((c, nb_)) for c in cs]; iden = [names.index((c, "inner")) for c in cs]
        return float(Wt @ a[inum]) / float(Wt @ a[iden]), (al[:, inum] @ Wt) / (al[:, iden] @ Wt)
    K2f = json.load(open(os.path.join(KO2DIR, "ko2.json")))["foot"][f]["fits"]
    for bk, (NN, vv_, clo) in {"B1 window 115": ((N1, dict(noiseless=vB1, wx=vB1 + vX1, law=N1.sum(axis=2), data=vD1)), None, "continued"),
                              "B2 closure zero": ((N, dict(noiseless=vB, wx=vB + vX, law=vL, data=vD)), None, "zero")}.items():
        NN, vvs = NN; T, names = design("primary", clo); F[bk] = {}
        for tag, vv in vvs.items():
            a, al = solve(NN, vv, T); F[bk][tag] = {}
            for t in (0, 1):
                R, Rl = ratio(a, al, names, t); F[bk][tag][TYPN[t]] = dict(R=R, s=jk(Rl))
        dd = max(max(abs(F[bk]["data"][TYPN[t]]["R"] - K2f[bk]["R"][TYPN[t]]["R"]), abs(F[bk]["data"][TYPN[t]]["s"] - K2f[bk]["R"][TYPN[t]]["s_jk"])) for t in (0, 1))
        check(f"KA-{'B1d' if bk.startswith('B1') else 'B2d'} data fit under {bk} reproduces ko2.json's R and s_jk ({f})", dd < 1e-6, f"max |difference| {dd:.1e}")
        kb = max(abs(F[bk]["law"][TYPN[t]]["R"] - 1) for t in (0, 1))
        check(f"KA-B4 law planted everywhere returns R = 1 under {bk} ({f})", kb < 1e-6, f"max |R - 1| {kb:.1e}")
        P(f"  {f:9s} {bk:16s}: " + "; ".join(f"{TYPN[t]} noiseless {F[bk]['noiseless'][TYPN[t]]['R']:+.4f} +- {F[bk]['noiseless'][TYPN[t]]['s']:.4f}, with WX {F[bk]['wx'][TYPN[t]]['R']:+.3f} +- {F[bk]['wx'][TYPN[t]]['s']:.3f}, data {F[bk]['data'][TYPN[t]]['R']:+.4f} +- {F[bk]['data'][TYPN[t]]['s']:.4f}" for t in (0, 1)))
    # twin T2: the B1 data fit built from the 230 Mpc columns must miss ko2.json's B1
    T, names = design("primary"); a, al = solve(N, vD, T)
    t2 = max(abs(ratio(a, al, names, t)[0] - K2f["B1 window 115"]["R"][TYPN[t]]["R"]) for t in (0, 1))
    F["twin_T2"] = dict(max_dev=t2, fails=bool(t2 >= 1e-6)); P(f"  twin T2 ({f}): B1 from the 230 Mpc columns misses ko2.json's B1 by {t2:.3f} -> {'FAILS as required' if t2 >= 1e-6 else 'PASSES (twin does not bite)'}")
    del N1
    kb4 = max(abs(F[k]["law everywhere, noiseless (KA-B4)"][t]["R"] - 1) for k in ("primary", "secondary", "untied") for t in ("late", "early"))
    K2 = json.load(open(os.path.join(KO2DIR, "ko2.json")))["foot"][f]["fits"]
    kb5 = max(abs(F[k]["data (check against ko2.json)"][t]["R"] - K2[{"primary": "primary", "secondary": "secondary", "untied": "B3 untied"}[k]]["R"][t]["R"]) for k in ("primary", "secondary", "untied") for t in ("late", "early"))
    check(f"KA-B5 the rebuilt normal matrix reproduces ko2.json's data readings ({f})", kb5 < 1e-6, f"max |difference| {kb5:.1e}")
    # D1: per-amplitude pulls of the cross-shear fit (primary design)
    Tp, namp = design("primary"); a, al = solve(N, vX, Tp); pulls = a / np.array([jk(al[:, k]) for k in range(len(namp))])
    io = int(np.argmax(np.abs(pulls)))
    D1 = dict(pulls={f"{['late-low', 'late-high', 'early-low', 'early-high', 'giant'][nm[0]]} {nm[1]}": float(pulls[k]) for k, nm in enumerate(namp)},
              max=(f"{['late-low', 'late-high', 'early-low', 'early-high', 'giant'][namp[io][0]]} {namp[io][1]}", float(pulls[io])),
              n_over_2=int((np.abs(pulls) > 2).sum()), n_over_3=int((np.abs(pulls) > 3).sum()))
    P(f"  D1 {f}: cross-shear fit, largest pull {D1['max'][0]} {D1['max'][1]:+.2f}; |pull| > 2: {D1['n_over_2']}, > 3: {D1['n_over_3']} of {len(namp)}")
    # D2: M3 on each design
    D2 = {}
    for k in ("primary", "secondary", "untied"):
        dl = F[k]["data, M3 (D2)"]["late"]["Rl"] - F[k]["data (check against ko2.json)"]["late"]["Rl"]
        d0 = F[k]["data, M3 (D2)"]["late"]["R"] - F[k]["data (check against ko2.json)"]["late"]["R"]; sd = jk(dl)
        D2[k] = dict(change=d0, s=sd, z=d0 / sd, bites=bool(d0 < -2 * sd))
        P(f"  D2 {f} M3 on {k:9s}: R(late) {F[k]['data (check against ko2.json)']['late']['R']:+.3f} -> {F[k]['data, M3 (D2)']['late']['R']:+.3f}; change {d0:+.3f} +- {sd:.3f} ({d0 / sd:+.2f} sigma) -> {'BITES' if d0 < -2 * sd else 'does not bite'}")
    # D3: information shares of each class's ext column in the primary design
    Nt = N.sum(0); D3 = {}
    for c in range(5):
        to = np.zeros(NBASE); tn = np.zeros(NBASE)
        if c < 4: to[[4 * c + 2, 4 * c + 3]] = 1
        tn[[16 + 5 * c + 2, 16 + 5 * c + 3, 16 + 5 * c + 4]] = 1
        Io, In, Ic = float(to @ Nt @ to), float(tn @ Nt @ tn), float(2 * to @ Nt @ tn); It = Io + In + Ic
        D3[['late-low', 'late-high', 'early-low', 'early-high', 'giant'][c]] = dict(own=Io / It, neighbours=In / It, cross=Ic / It)
    P(f"  D3 {f} ext information shares (own / neighbours / cross): " + "; ".join(f"{k} {v['own']:.2f}/{v['neighbours']:.2f}/{v['cross']:+.2f}" for k, v in D3.items()))
    F["D1"], F["D2"], F["D3"] = D1, D2, D3
    check(f"KA-B4 the law planted everywhere is recovered at R = 1 ({f})", kb4 < 1e-6, f"max |R - 1| {kb4:.1e}")
    rt, rms, lam = halo_vec(TABS[f], ln["Mgal"])
    F["planted_truth"] = dict(share_over_Mb=TABS[f][0]["share_over_Mb"], g_t_uncapped=float(e0 / NODES[f]["xt_u"] ** 2),
                              R_trunc_kpc_at_class_medians={nm: float(np.median(rt[CLS == c]) / KPC) for c, nm in enumerate(["late-low", "late-high", "early-low", "early-high"])},
                              lenses_with_leftover=float((lam > 0).mean()))
    RES["foot"][f] = F
    del own
P(f"\nchecks: {sum(CHK.values())} of {len(CHK)} pass;  runtime {time.time() - T0:.0f} s, peak {mem():.0f} MB")
P("kappa = 1/2 FITTED; not theory closed. Adopts nothing.")
def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, np.ndarray): return [clean(v) for v in o.tolist()]
    if isinstance(o, (np.floating, float)): return float(o) if np.isfinite(o) else None
    if isinstance(o, np.integer): return int(o)
    if isinstance(o, np.bool_): return bool(o)
    return o
RES["layout"] = LAYOUT; RES["twin"] = MUT; RES["lane_copy"] = "RKB1 copy of RGK1's rgk1_ko2B.py (criteria sha256 e13551073c)"
if AMODE: RES["rgk1"] = RES_L
RES["checks"] = CHK; RES["cpu_s"] = time.process_time() - CPU0; RES["runtime_s"] = time.time() - T0; RES["peak_MB"] = mem()
P(f"Compute: wall {RES['runtime_s']:.0f} s, CPU {RES['cpu_s']:.0f} s, peak {RES['peak_MB']:.0f} MB.")
json.dump(clean(RES), open(os.path.join(HERE, f"rkb1_ko2B_{LAYOUT}{TAG}.json"), "w"), indent=1)
open(os.path.join(HERE, f"rkb1_ko2B_{LAYOUT}{TAG}.out"), "w").write("\n".join(OUT) + "\n")
