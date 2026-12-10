#!/usr/bin/env python3
"""VG13 (FROZEN_CRITERIA.md, committed alone first): verify the claimed G13a flip.

Own code.  Re-uses only record data files (X2 / X7 per-cluster stores, ZN4 cells) and record grader definitions
(F1 and X2 kernel text, executed read-only).  Imports nothing from deepseek_push.  The S1 baseline, r_ta / M_b, the
(e2) shells, my own projection with miscentering, the band statistic, Z, the feasibility and the controls are
written here.
  nice -n 15 python3 -I -B vg13.py  ->  vg13.json / vg13.out
Information only: adopts nothing, changes no gate word.  kappa = 1/2 and 5.41 FITTED.  Footings never pooled.
No network.  One thread.
"""
import hashlib, json, math, os, sys, time, resource
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.interpolate import PchipInterpolator

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
RB = os.path.join(REPO, "rebuild_2026_10_22")
T0 = time.time(); LOG = []
RES = dict(lane="VG13", checks={}, k0={}, k1={}, k2={}, mutate={}, floor={}, routes={}, feas={}, side={}, lee={}, words={})
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
def jd(o):
    if hasattr(o, "tolist"): return o.tolist()
    if isinstance(o, (np.floating, np.integer)): return o.item()
    if isinstance(o, np.bool_): return bool(o)
    return str(o)
def save():
    RES["seconds"] = round(time.time() - T0, 1)
    RES["peak_rss_gb"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9   # macOS: bytes
    json.dump(RES, open(os.path.join(HERE, "vg13.json"), "w"), indent=1, default=jd)
    open(os.path.join(HERE, "vg13.out"), "w").write("\n".join(LOG) + "\n")
def chk(name, ok, **kw):
    RES["checks"][name] = dict(pass_=bool(ok), **kw)
    P(f"CHECK {name}: {'PASS' if ok else 'FAIL'} {json.dumps(kw, default=jd)}")
def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()

P("VG13: verify the claimed G13a flip (floor + signed regrade + feasibility + side keys + fit count).")
P("kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.  No network.")

# =============================================================== record grader definitions (read-only text)
F1P = os.path.join(RB, "F1_cluster_cores", "f1_cluster_cores.py"); X2P = os.path.join(RB, "X2_cluster_outskirts", "x2_cluster_outskirts.py")
F1T = open(F1P).read(); X2T = open(X2P).read()
def cut(T, a, b):
    i = T.index(a); j = T.index(b, i); return T[i:j]
NS = {"np": np, "_trap": np.trapz, "PchipInterpolator": PchipInterpolator}
exec("G = 6.674e-11; C = 2.998e8; MSUN = 1.989e30; MPC = 3.0857e22; MP = 1.6726e-27; KG_PC2 = MSUN/(3.0857e16)**2", NS)
assert "G = 6.674e-11; C = 2.998e8; MSUN = 1.989e30; MPC = 3.0857e22; MP = 1.6726e-27; KG_PC2 = MSUN/(3.0857e16)**2" in F1T
exec(cut(F1T, "zb_ = [0.510", "HS = {"), NS)                       # DM, DA_lcdm
exec(cut(F1T, "EDGES = np.logspace", "def gather("), NS)            # EDGES, RC, BANDS
exec(cut(F1T, "RG = np.logspace(-3", "# SIS self-test (K4)"), NS)   # RG, RF, UU, project, offset, dsig_from_sig, at_bins
exec(cut(X2T, "def project_floor(rho, r=RG):", "def sig_bins(Sig):"), NS)   # project_floor, offset_floor
G, MSUN, MPC, KG_PC2 = NS["G"], NS["MSUN"], NS["MPC"], NS["KG_PC2"]
RG, RF, RC = NS["RG"], NS["RF"], NS["RC"]; DM, DA_lcdm = NS["DM"], NS["DA_lcdm"]
project_floor, offset_floor, dsig_from_sig, at_bins = NS["project_floor"], NS["offset_floor"], NS["dsig_from_sig"], NS["at_bins"]
RM = RG * MPC
P(f"F1 kernels sha256 {sha(F1P)[:16]}; X2 kernels sha256 {sha(X2P)[:16]}; RC = {np.round(RC, 4).tolist()} Mpc")
assert "np.log(np.maximum(ds, 1e-30))" in cut(F1T, "def at_bins(ds)", "\n")

# =============================================================== record data
X2 = np.load(os.path.join(RB, "X2_cluster_outskirts", "x2_replay_percluster.npz"))
X7 = np.load(os.path.join(RB, "X7_cluster_core_significance", "x7_measure_percluster.npz"))
ZN4P = os.path.join(RB, "ZN4_cluster_resolution", "zn4_results.json")
ZN4 = json.load(open(ZN4P))["runs"]["f* 0.034, gas +0.005"]["cells"]
mg, r5, zc, off = (np.asarray(X2[k], float) for k in ("Mgas500", "R500", "z", "off_deg"))
NCL = len(zc); q1, q2 = np.quantile(mg, [1 / 3, 2 / 3])
SETS = {"M1": np.nonzero(mg <= q1)[0], "M2": np.nonzero((mg > q1) & (mg <= q2))[0], "M3": np.nonzero(mg > q2)[0],
        "Mall": np.arange(NCL)}
FOOT = {"canonical": "h0672", "alt": "h0686"}; HV = {"h0672": 0.672, "h0686": 0.686}; IH = {"h0672": 1, "h0686": 2}
P(f"clusters {NCL}; M3 {len(SETS['M3'])}; ZN4 sha256 {sha(ZN4P)[:16]}")
for f, hk in FOOT.items():
    P(f"  [{f}] ZN4 G-OUT-M3 meas {ZN4[hk]['G-OUT-M3']['meas']:.6f} pred {ZN4[hk]['G-OUT-M3']['pred']:.6f} "
      f"s {ZN4[hk]['G-OUT-M3']['s']:.6f} Z {ZN4[hk]['G-OUT-M3']['Z']:+.6f}")

CHG = 5.41; FSTAR = 0.034; GC2 = 2.7774425603108597
# record r_ta recipe (Planck-like constants of the record's rule-6 turnaround; DTA 5.55)
G946, MPC946 = 6.67430e-11, 3.0856775814913673e22
H0_946 = 67.4e3 / MPC946; RHOC_946 = 3 * H0_946 ** 2 / (8 * math.pi * G946)
OB946 = 0.0493; OC946 = 5.364 * OB946; OM946 = OB946 + OC946; RHOM946 = OM946 * RHOC_946; DTA = 5.55
RHOB0 = OB946 * RHOC_946                                  # kg/m^3, z = 0 mean baryon density

def qfac(i, hk):
    z = float(zc[i]); return (float(DM(z, HV[hk])) / (1 + z)) / DA_lcdm(z)

def gas_mass(Mg500, R500, rcut, slope, Rm_fac):
    """my own write of the record recipe: beta = 2/3, r_c = 0.15 R500, r^-slope beyond Rm_fac R500, zero beyond rcut
    (Mpc); M(<r) normalised to Mg500 at R500.  Returns M(<r) [kg] on RG."""
    r = RG; rc0 = 0.15 * R500; sh = (1 + (r / rc0) ** 2) ** (-1.0)
    Rm = Rm_fac * R500; sm = (1 + (Rm / rc0) ** 2) ** (-1.0)
    sh = np.where(r > Rm, sm * (r / Rm) ** (-slope), sh)
    sh = np.where(r > rcut, 0.0, sh)
    dm = 4 * np.pi * (r * MPC) ** 2 * sh
    M = np.r_[0, np.cumsum(0.5 * (dm[1:] + dm[:-1]) * np.diff(r * MPC))]
    return M * (Mg500 * MSUN / np.interp(R500, r, M))

def S1_mass(i, hk, rcut=3.0, slope=3.0):
    q = qfac(i, hk); return gas_mass(float(mg[i]) * q ** 2.5, float(r5[i]) * q, rcut, slope, 2.2) * (1 + FSTAR)

def r_ta_of(Mb_kg, z):
    return (3 * (OM946 / OB946) * Mb_kg / (4 * math.pi * DTA * RHOM946)) ** (1 / 3) / MPC / (1 + z)

def record_baryons(i, hk):
    """uncut profile (GC2 slope beyond R500), r_ta by fixed point; returns (M on RG [kg], r_ta [Mpc], M_b [kg])."""
    q = qfac(i, hk); z = float(zc[i])
    Mb = gas_mass(float(mg[i]) * q ** 2.5, float(r5[i]) * q, 1e9, GC2, 1.0) * (1 + FSTAR)
    rta = r_ta_of(float(Mb[-1]), z)
    for _ in range(200):
        new = r_ta_of(float(np.interp(rta, RG, Mb)), z)
        if abs(new / rta - 1) < 1e-6: rta = new; break
        rta = new
    return Mb, rta, float(np.interp(rta, RG, Mb))

def off_mpc(i, hk):
    z = float(zc[i]); return math.radians(float(off[i])) * float(DM(z, HV[hk])) / (1 + z)

# --------------------------------------------------------------- record route (floored) and signed variant
def ds_record(M, d, signed=False):
    rho = np.gradient(M, RM) / (4 * math.pi * RM ** 2)
    Sig = project_floor(rho)
    if d > 0: Sig = offset_floor(Sig, d)
    ds = dsig_from_sig(Sig)
    if signed: return np.interp(np.log(RC), np.log(RF), ds) / KG_PC2, ds / KG_PC2
    return at_bins(ds) / KG_PC2, ds / KG_PC2

# --------------------------------------------------------------- my own projection of uniform shells
def shell_sigma(R, r1, r2, M):
    """analytic Sigma of a uniform shell [r1, r2] (lengths in Mpc, M in kg) -> kg/m^2 (R array, Mpc)."""
    C = 3.0 * M / (2 * math.pi * ((r2 * MPC) ** 3 - (r1 * MPC) ** 3))
    R = np.asarray(R, float)
    a = np.sqrt(np.maximum(r2 ** 2 - R ** 2, 0.0)); b = np.sqrt(np.maximum(r1 ** 2 - R ** 2, 0.0))
    return C * (a - b) * MPC

def shell_ds_exact(R, r1, r2, M):
    """analytic DeltaSigma at R (my derivation: cum(R) = int_0^R Sigma R' dR' = C/3 [(r2^3-(r2^2-R^2)^1.5) - (r1^3-...)])."""
    C = 3.0 * M / (2 * math.pi * ((r2 * MPC) ** 3 - (r1 * MPC) ** 3))
    R = np.asarray(R, float)
    def part(a): return a ** 3 - np.maximum(a ** 2 - R ** 2, 0.0) ** 1.5
    cum = C / 3.0 * (part(r2) - part(r1)) * MPC ** 3           # kg/m^2 * m^2
    return 2 * cum / (R * MPC) ** 2 - shell_sigma(R, r1, r2, M)

def ds_bug(R, r1, r2, M):
    """K1b (D2): a replica of G13A_CONV's shell_dsig, which omits -r1^3 in cum(R) for r1 < R <= r2."""
    C = 3.0 * M / (2 * math.pi * ((r2 * MPC) ** 3 - (r1 * MPC) ** 3)); R = np.asarray(R, float)
    cum = np.where(R <= r1, (r2 ** 3 - (r2 ** 2 - R ** 2) ** 1.5) - (r1 ** 3 - np.maximum(r1 ** 2 - R ** 2, 0) ** 1.5),
                   np.where(R <= r2, r2 ** 3 - np.maximum(r2 ** 2 - R ** 2, 0) ** 1.5, r2 ** 3 - r1 ** 3)) * C / 3.0 * MPC ** 3
    return 2 * cum / (R * MPC) ** 2 - shell_sigma(R, r1, r2, M)

_xg, _wg = np.polynomial.legendre.leggauss(256)
PHI = 0.5 * math.pi * (_xg + 1); WPHI = 0.5 * math.pi * _wg
def own_grid(n):
    g = np.unique(np.r_[np.logspace(-5, math.log10(RC[-1] * 1.0001), n), RC]); return g
GRID_FULL = own_grid(8000)                     # D1: 3000 -> 8000 nodes
def shell_ds_own(r1, r2, M, d, grid=GRID_FULL, phi=PHI, wphi=WPHI):
    """my own miscentred DeltaSigma at RC: Sigma_off(R) = (1/pi) int_0^pi Sigma(|R + d e^{i phi}|) dphi, then
    DS = 2/R^2 int_0^R Sigma_off R' dR' - Sigma_off(R), signed, read exactly at RC (no interpolation)."""
    if d > 1e-6:
        Rp = np.sqrt(grid[:, None] ** 2 + d ** 2 + 2 * grid[:, None] * d * np.cos(phi[None, :]))
        S = (shell_sigma(Rp, r1, r2, M) * wphi[None, :]).sum(1) / math.pi
    else:
        S = shell_sigma(grid, r1, r2, M)
    y = S * grid
    cum = np.r_[0.5 * S[0] * grid[0] ** 2, 0.5 * S[0] * grid[0] ** 2 + np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(grid))]
    ds = 2 * cum / grid ** 2 - S
    idx = np.searchsorted(grid, RC); assert np.allclose(grid[idx], RC)
    return ds[idx]

def own_floor_logint(r1, r2, M, d):
    """MUTATE M1: my own Sigma_off and DS on the record's RF grid, then the floor + log interpolation."""
    if d > 1e-6:
        Rp = np.sqrt(RF[:, None] ** 2 + d ** 2 + 2 * RF[:, None] * d * np.cos(PHI[None, :]))
        S = (shell_sigma(Rp, r1, r2, M) * WPHI[None, :]).sum(1) / math.pi
    else:
        S = shell_sigma(RF, r1, r2, M)
    ds = dsig_from_sig(S)
    return at_bins(ds)

# =============================================================== per-cluster setup
P("\n===== per-cluster setup (own S1 baseline through the record kernels, own r_ta / M_b)")
CL = {}
for hk in ("h0672", "h0686"):
    E = np.asarray(X7["E"][:, IH[hk], :], float); W = np.where((E > 0) & (E < 1e8), 1 / E ** 2, 0.0)
    rows = []
    for i in range(NCL):
        Ms1 = S1_mass(i, hk); d = off_mpc(i, hk)
        s1, s1grid = ds_record(Ms1 * (1 + CHG), d)
        s1s, _ = ds_record(Ms1 * (1 + CHG), d, signed=True)
        Mrec, rta, Mb = record_baryons(i, hk)
        rows.append(dict(S1=s1, S1s=s1s, S1min_grid=float(s1grid.min()), S1min_R=float(RF[np.argmin(s1grid)]),
                         S1neg_Rmax=float(RF[s1grid < 0].max()) if (s1grid < 0).any() else 0.0, d=d, rta=rta, Mb=Mb, Ms1=Ms1, Mrec=Mrec, W=W[i]))
    CL[hk] = rows
    m3 = SETS["M3"]
    P(f"  [{hk}] M3 r_ta median {np.median([rows[i]['rta'] for i in m3]):.3f} Mpc (range "
      f"{min(rows[i]['rta'] for i in m3):.2f}-{max(rows[i]['rta'] for i in m3):.2f}); M_b median "
      f"{np.median([rows[i]['Mb'] for i in m3]) / MSUN:.3e} Msun; offset median {np.median([rows[i]['d'] for i in m3]):.3f} Mpc  [{time.time()-T0:.0f} s]")
save()

def band_rel(hk, U, ids, jj, base="S1"):
    rows = CL[hk]; num = sum((rows[i]["W"][jj] * U[i][jj]).sum() for i in ids)
    den = sum((rows[i]["W"][jj] * rows[i][base][jj]).sum() for i in ids); return num / den

def Zcell(hk, key, rel, A):
    c = ZN4[hk][key]; return (c["meas"] - c["pred"] * (1 + A * rel)) / c["s"]
def A_at(hk, key, rel, Zt=2.0):
    c = ZN4[hk][key]; return (c["meas"] - Zt * c["s"] - c["pred"]) / (c["pred"] * rel) if rel != 0 else float("inf")

def shape_radii(sh, rta):
    return (sh["x1"] * rta, sh["x2"] * rta, sh["xc"] * rta) if sh["key"] == "T" else (sh["x1"], sh["x2"], sh["xc"])

def unit_U(hk, sh, route, ids, grid=GRID_FULL, phi=PHI, wphi=WPHI):
    """U per cluster at A = 1 for the route.  Returns dict i -> array(8)."""
    out = {}
    for i in ids:
        rw = CL[hk][i]; r1, r2, rc = shape_radii(sh, rw["rta"]); amp = CHG * rw["Mb"]
        if route in ("floor", "signed"):
            lob = amp * np.clip((RG ** 3 - r1 ** 3) / (r2 ** 3 - r1 ** 3), 0, 1)
            dfc = amp * np.clip((RG ** 3 - r2 ** 3) / (rc ** 3 - r2 ** 3), 0, 1)
            sg = route == "signed"
            out[i] = ds_record(lob, rw["d"], sg)[0] - ds_record(dfc, rw["d"], sg)[0]
        elif route == "own_mis":
            out[i] = (shell_ds_own(r1, r2, amp, rw["d"], grid, phi, wphi) - shell_ds_own(r2, rc, amp, rw["d"], grid, phi, wphi)) / KG_PC2
        elif route == "own_exact":
            out[i] = (shell_ds_exact(RC, r1, r2, amp) - shell_ds_exact(RC, r2, rc, amp)) / KG_PC2
        elif route == "ds_bug":
            out[i] = (ds_bug(RC, r1, r2, amp) - ds_bug(RC, r2, rc, amp)) / KG_PC2
        elif route == "own_floor":
            out[i] = (own_floor_logint(r1, r2, amp, rw["d"]) - own_floor_logint(r2, rc, amp, rw["d"])) / KG_PC2
        else: raise ValueError(route)
    return out

OUTJ, MIDJ = [6, 7], [3, 4, 5]
SH_C = dict(key="T", x1=0.1, x2=0.3, xc=1.0); A_DEC = {"canonical": 0.390, "alt": 0.350}
ROUTES = ("floor", "signed", "own_mis", "own_exact")

# =============================================================== K2: planted signed DeltaSigma (before any graded number)
P("\n===== K2: planted signed DeltaSigma (uniform shell 1-3 Mpc, 1e14 Msun; SIS sanity)")
Mpl = 1e14 * MSUN; tru = shell_ds_exact(RC, 1.0, 3.0, Mpl) / KG_PC2
own0 = shell_ds_own(1.0, 3.0, Mpl, 0.0) / KG_PC2
Mpl_prof = Mpl * np.clip((RG ** 3 - 1.0) / (27.0 - 1.0), 0, 1)
rsig, _ = ds_record(Mpl_prof, 0.0, signed=True); rflo, _ = ds_record(Mpl_prof, 0.0)
P("  truth   " + " ".join(f"{v:+.4f}" for v in tru))
P("  own     " + " ".join(f"{v:+.4f}" for v in own0))
P("  signed  " + " ".join(f"{v:+.4f}" for v in rsig))
P("  floored " + " ".join(f"{v:+.4f}" for v in rflo))
neg = tru < 0
rel_own = np.max(np.abs(own0 - tru) / np.max(np.abs(tru)))
rel_sig = np.max(np.abs(rsig - tru) / np.max(np.abs(tru)))
RES["k2"] = dict(truth=tru, own=own0, signed=rsig, floored=rflo, neg_bins=np.nonzero(neg)[0])
chk("K2_own_matches_analytic", rel_own <= 1e-4, rel=rel_own, note="relative to max |truth|")
chk("K2_signed_matches_analytic", rel_sig <= 0.02, rel=rel_sig)
chk("K2_truth_has_negative_band", neg.any(), n_neg=int(neg.sum()))
chk("K2_floor_bites_on_negative_band", bool(np.all(rflo[neg] >= 0)) and neg.any(), floored_at_neg=rflo[neg])
# a miscentred planted shell: own (256 phi) vs own at 1024 phi
d_t = 0.3
o256 = shell_ds_own(1.0, 3.0, Mpl, d_t); xg2, wg2 = np.polynomial.legendre.leggauss(1024)
o1024 = shell_ds_own(1.0, 3.0, Mpl, d_t, own_grid(8000), 0.5 * math.pi * (xg2 + 1), 0.5 * math.pi * wg2)
chk("K2_own_mis_converged", np.max(np.abs(o256 - o1024)) / np.max(np.abs(o1024)) <= 1e-3,
    rel=float(np.max(np.abs(o256 - o1024)) / np.max(np.abs(o1024))))
# SIS: positive everywhere; all routes agree
sig_v = 1e6; rho_sis = sig_v ** 2 / (2 * math.pi * G * RM ** 2); M_sis = np.cumsum(np.r_[0, 0.5 * (4 * math.pi * RM[1:] ** 2 * rho_sis[1:] + 4 * math.pi * RM[:-1] ** 2 * rho_sis[:-1]) * np.diff(RM)])
sis_true = sig_v ** 2 / (2 * G * RC * MPC) / KG_PC2
a_f, _ = ds_record(M_sis, 0.0); a_s, _ = ds_record(M_sis, 0.0, signed=True)
chk("K2_SIS_routes_agree", np.max(np.abs(a_f[3:] / sis_true[3:] - 1)) < 0.01 and np.max(np.abs(a_s[3:] / sis_true[3:] - 1)) < 0.01,
    floor=float(np.max(np.abs(a_f[3:] / sis_true[3:] - 1))), signed=float(np.max(np.abs(a_s[3:] / sis_true[3:] - 1))))
save()

# =============================================================== K0: A = 0 and JLS1's e2 key L
P("\n===== K0: ZN4 at A = 0; JLS1's e2 key L (0.2, 0.75, 2.75) on the floored route")
for f, hk in FOOT.items():
    z0 = Zcell(hk, "G-OUT-M3", 0.0, 0.0)
    chk(f"K0_Z0|{f}", abs(z0 - ZN4[hk]["G-OUT-M3"]["Z"]) <= 1e-6, Z0=z0)
SH_L = dict(key="L", x1=0.2, x2=0.75, xc=2.75); JLS_REF = {"canonical": (0.1539, 2.225), "alt": (0.1577, 1.995)}
for f, hk in FOOT.items():
    U = unit_U(hk, SH_L, "floor", SETS["M3"]); rel = band_rel(hk, U, SETS["M3"], OUTJ)
    # the floored route is not linear in A: evaluate at the stated A directly as well
    A_, zref = JLS_REF[f]
    Ua = {}
    for i in SETS["M3"]:
        rw = CL[hk][i]; amp = A_ * CHG * rw["Mb"]
        lob = amp * np.clip((RG ** 3 - 0.2 ** 3) / (0.75 ** 3 - 0.2 ** 3), 0, 1)
        dfc = amp * np.clip((RG ** 3 - 0.75 ** 3) / (2.75 ** 3 - 0.75 ** 3), 0, 1)
        Ua[i] = ds_record(lob, rw["d"])[0] - ds_record(dfc, rw["d"])[0]
    z_direct = Zcell(hk, "G-OUT-M3", band_rel(hk, Ua, SETS["M3"], OUTJ), 1.0)
    z_lin = Zcell(hk, "G-OUT-M3", rel, A_)
    RES["k0"][f"jls1_e2L|{f}"] = dict(A=A_, Z_direct=z_direct, Z_linear=z_lin, ref=zref)
    chk(f"K0_JLS1_e2L|{f}", abs(z_direct - zref) <= 0.002, Z_direct=z_direct, Z_linear=z_lin, ref=zref)
save()

# =============================================================== (a)+(b): the claimed shape on all routes
P("\n===== (a)+(b): claimed shape key T (0.1, 0.3, 1.0) on G-OUT-M3, four routes")
UN = {}
for f, hk in FOOT.items():
    for route in ROUTES:
        UN[(hk, route, "M3")] = unit_U(hk, SH_C, route, SETS["M3"])
    P(f"  [{f}] unit responses built  [{time.time()-T0:.0f} s]")
for f, hk in FOOT.items():
    A_ = A_DEC[f]
    for route in ROUTES:
        U = UN[(hk, route, "M3")]
        rel_o = band_rel(hk, U, SETS["M3"], OUTJ); rel_m = band_rel(hk, U, SETS["M3"], MIDJ)
        z = Zcell(hk, "G-OUT-M3", rel_o, A_)
        RES["routes"][f"{route}|{f}"] = dict(rel_outer=rel_o, rel_mid=rel_m, Z_at_A=z, A_at_Z2=A_at(hk, "G-OUT-M3", rel_o),
                                             Z_at_A0=Zcell(hk, "G-OUT-M3", rel_o, 0.0))
        P(f"  [{f:9s}|{route:9s}] outer rel {rel_o:+.6f}  mid rel {rel_m:+.6f}  Z_out(A={A_:.3f}) {z:+.6f}  "
          f"A at |Z|=2 {A_at(hk, 'G-OUT-M3', rel_o):.4f}")
# floored route at A directly (non-linear): direct evaluation
for f, hk in FOOT.items():
    A_ = A_DEC[f]; Ua = {}
    for i in SETS["M3"]:
        rw = CL[hk][i]; r1, r2, rc = shape_radii(SH_C, rw["rta"]); amp = A_ * CHG * rw["Mb"]
        lob = amp * np.clip((RG ** 3 - r1 ** 3) / (r2 ** 3 - r1 ** 3), 0, 1)
        dfc = amp * np.clip((RG ** 3 - r2 ** 3) / (rc ** 3 - r2 ** 3), 0, 1)
        Ua[i] = ds_record(lob, rw["d"])[0] - ds_record(dfc, rw["d"])[0]
    zd = Zcell(hk, "G-OUT-M3", band_rel(hk, Ua, SETS["M3"], OUTJ), 1.0)
    RES["routes"][f"floor_direct|{f}"] = dict(Z_at_A=zd)
    P(f"  [{f:9s}|floor at A directly] Z_out {zd:+.6f}")

# K1: DeepSeek's numbers
P("\n===== K1: reproduce G13A_CONV's table")
K1REF = {("floor", "canonical"): 2.0400546, ("floor", "alt"): 1.9977503, ("signed", "canonical"): 1.9827724,
         ("signed", "alt"): 1.9453013, ("own_exact", "canonical"): 1.8123603, ("own_exact", "alt"): 1.8016455}
for (route, f), ref in K1REF.items():
    z = RES["routes"][f"{route}|{f}"]["Z_at_A"]; RES["k1"][f"{route}|{f}"] = dict(mine=z, ref=ref, d=z - ref)
    chk(f"K1|{route}|{f}", abs(z - ref) <= 0.002, mine=z, ref=ref, diff=z - ref)
for f, hk in FOOT.items():
    Ub = unit_U(hk, SH_C, "ds_bug", SETS["M3"]); z = Zcell(hk, "G-OUT-M3", band_rel(hk, Ub, SETS["M3"], OUTJ), A_DEC[f])
    ref = K1REF[("own_exact", f)]; RES["k1"][f"K1b_bug_replica|{f}"] = dict(mine=z, ref=ref, d=z - ref)
    chk(f"K1b_bug_replica|{f}", abs(z - ref) <= 0.002, mine=z, ref=ref, diff=z - ref,
        note="G13A_CONV shell_dsig omits -r1^3 in cum for r1 < R <= r2 (D2)")
    dz = abs(RES["routes"][f"own_exact|{f}"]["Z_at_A"] - Zcell(hk, "G-OUT-M3", band_rel(hk, UN[(hk, "own_mis", "M3")], SETS["M3"], OUTJ), A_DEC[f]))
    chk(f"K1b_correct_exact_vs_own_numeric|{f}", dz <= 0.01, dZ_exact_vs_own_mis=dz,
        note="own_mis carries the small miscentring; at d = 0 K2 checks the numerics to 1e-4")
save()

# (a) the floor: where DeltaSigma goes negative; the bias
P("\n===== (a) the floor: negative samples and their effect")
for f, hk in FOOT.items():
    m3 = SETS["M3"]; nneg_lob = nneg_dfc = nneg_U = 0; nneg_bins = np.zeros(8, int); s1min = min(CL[hk][i]["S1min_grid"] for i in m3)
    for i in m3:
        rw = CL[hk][i]; r1, r2, rc = shape_radii(SH_C, rw["rta"]); amp = CHG * rw["Mb"]
        lob = amp * np.clip((RG ** 3 - r1 ** 3) / (r2 ** 3 - r1 ** 3), 0, 1)
        dfc = amp * np.clip((RG ** 3 - r2 ** 3) / (rc ** 3 - r2 ** 3), 0, 1)
        _, gl = ds_record(lob, rw["d"]); _, gd = ds_record(dfc, rw["d"])
        el = shell_ds_own(r1, r2, amp, rw["d"]); ed = shell_ds_own(r2, rc, amp, rw["d"])
        nneg_lob += int((el < 0).any()); nneg_dfc += int((ed < 0).any()); nneg_bins += (ed < 0).astype(int)
        nneg_U += int(((el - ed) < 0).any())
    # NFW sanity: c = 4, M200 = 6.41 M_b, on each M3 cluster, through the floored and signed route
    dmax = 0.0; nfw_min = np.inf; nfw_negR = 0.0
    for i in m3:
        rw = CL[hk][i]; M200 = (1 + CHG) * rw["Mb"]; z = float(zc[i])
        H = 100 * HV[hk] * 1e3 / MPC * math.sqrt(0.3 * (1 + z) ** 3 + 0.7); rhoc = 3 * H ** 2 / (8 * math.pi * G)
        r200 = (3 * M200 / (4 * math.pi * 200 * rhoc)) ** (1 / 3) / MPC; rs = r200 / 4.0
        mu = lambda x: np.log1p(x) - x / (1 + x)
        Mn = M200 * mu(RG / rs) / mu(4.0)
        a_f, g_ = ds_record(Mn, rw["d"]); a_s, _ = ds_record(Mn, rw["d"], signed=True)
        dmax = max(dmax, float(np.max(np.abs(a_f / a_s - 1)[3:]))); nfw_min = min(nfw_min, float(g_[RF > 0.1].min()))
        if g_[RF > 0.1].min() < 0: nfw_negR = max(nfw_negR, float(RF[(g_ < 0)].max()))
    zf = RES["routes"][f"floor|{f}"]["Z_at_A"]; zs = RES["routes"][f"signed|{f}"]["Z_at_A"]
    rf_ = RES["routes"][f"floor|{f}"]["rel_outer"]; rs_ = RES["routes"][f"signed|{f}"]["rel_outer"]
    RES["floor"][f] = dict(clusters_lobe_negative_at_bins=nneg_lob, clusters_deficit_negative_at_bins=nneg_dfc,
                           deficit_negative_per_bin=nneg_bins, clusters_U_negative=nneg_U, S1_min_DS_grid=s1min,
                           NFW_min_DS_grid_R_gt_0p1=nfw_min, NFW_floor_vs_signed_maxrel_bins3to7=dmax,
                           Z_floor_minus_signed=zf - zs, rel_signed_over_floor_minus1=rs_ / rf_ - 1,
                           Z_floor_minus_signed_A0=0.0)
    P(f"  [{f}] M3 clusters with negative DS at the bins: lobe {nneg_lob}, deficit {nneg_dfc} (per bin {nneg_bins.tolist()}), U {nneg_U}")
    rows = CL[hk]; ids = SETS["M3"]
    nS1neg = sum(1 for i in ids if rows[i]["S1min_grid"] < 0)
    negRmax = max(rows[i]["S1neg_Rmax"] for i in ids); dmax_ = max(rows[i]["d"] for i in ids)
    relb = np.max([np.abs(rows[i]["S1"] / rows[i]["S1s"] - 1) for i in ids], axis=0)
    def bsum(key, jj): return sum((rows[i]["W"][jj] * rows[i][key][jj]).sum() for i in ids)
    oF, oS = bsum("S1", OUTJ), bsum("S1s", OUTJ); mF, mS = bsum("S1", MIDJ), bsum("S1s", MIDJ)
    iF, iS = bsum("S1", [0, 1, 2]), bsum("S1s", [0, 1, 2])
    iFa = sum((rows[i]["W"][[0, 1, 2]] * rows[i]["S1"][[0, 1, 2]]).sum() for i in SETS["Mall"])
    iSa = sum((rows[i]["W"][[0, 1, 2]] * rows[i]["S1s"][[0, 1, 2]]).sum() for i in SETS["Mall"])
    P(f"        D5 INNER band sum floored/signed - 1: M3 {iF / iS - 1:+.2e}, all clusters {iFa / iSa - 1:+.2e}")
    RES["floor"][f"S1_A0|{f}"] = dict(n_clusters_neg_on_RF=nS1neg, neg_R_max_mpc=negRmax, offset_max_mpc=dmax_,
                                      maxrel_floor_vs_signed_per_bin=relb, outer_sum_rel=oF / oS - 1, mid_sum_rel=mF / mS - 1,
                                      inner_sum_rel_M3=iF / iS - 1, inner_sum_rel_all=iFa / iSa - 1)
    P(f"        S1 (A = 0): {nS1neg}/109 clusters have DS < 0 somewhere on RF (min {s1min:+.3e}); negative samples only at "
      f"R <= {negRmax:.3f} Mpc (offsets up to {dmax_:.3f} Mpc: miscentring makes Sigma_off rise inside d)")
    P(f"        S1 floored vs signed at the bins, max rel per bin {np.array2string(relb, precision=1)}; OUTER band sum "
      f"{oF / oS - 1:+.2e}, MID {mF / mS - 1:+.2e}")
    P(f"        NFW c 4: min DS (R > 0.1 Mpc) {nfw_min:+.4e}, negative samples only at R <= {nfw_negR:.3f} Mpc (miscentring); "
      f"floored vs signed max rel at bins 3-7 {dmax:.2e}")
    RES["floor"][f]["NFW_neg_R_max"] = nfw_negR
    P(f"        floor bias at A_dec: Z_floor - Z_signed = {zf - zs:+.6f}; outer response signed/floor - 1 = {rs_ / rf_ - 1:+.4%}")
# data side
Dd = np.asarray(X2["D"], float); Ed = np.asarray(X2["E"], float)
for hk in ("h0672", "h0686"):
    dd = Dd[:, IH[hk], 6:8]; ee = Ed[:, IH[hk], 6:8]; ok = (ee > 0) & (ee < 1e8)
    nneg = int(((dd < 0) & ok).sum()); ntot = int(ok.sum())
    RES["floor"][f"data|{hk}"] = dict(neg_outer_bins=nneg, of=ntot)
    P(f"  data [{hk}]: negative measured outer-band per-cluster bins {nneg} of {ntot}; the band amplitude "
      f"sum(W D)/sum(W P) is linear in D (F1 `A_band`), no floor on data")
assert "sum()/(W[sel][:, j]*P[sel][:, j]).sum()" in F1T and "(W[sel][:, j]*D[sel][:, j]).sum()" in F1T
save()

# MUTATE
P("\n===== MUTATE")
for f, hk in FOOT.items():
    A_ = A_DEC[f]
    Ufl = unit_U(hk, SH_C, "own_floor", SETS["M3"]); rel = band_rel(hk, Ufl, SETS["M3"], OUTJ)
    z_m1 = Zcell(hk, "G-OUT-M3", rel, A_); z_own = RES["routes"][f"own_mis|{f}"]["Z_at_A"]; z_fl = RES["routes"][f"floor|{f}"]["Z_at_A"]
    chk(f"MUTATE_M1_floor_into_own|{f}", z_m1 > z_own + 0.01, Z_mutant=z_m1, Z_own=z_own, Z_record_floor=z_fl)
    for route in ROUTES:
        rel_o = RES["routes"][f"{route}|{f}"]["rel_outer"]; zm = Zcell(hk, "G-OUT-M3", -rel_o, A_)
        RES["mutate"][f"M2|{route}|{f}"] = zm
        chk(f"MUTATE_M2_signflip|{route}|{f}", abs(zm) > 2, Z=zm)
    zm3 = Zcell(hk, "G-OUT-M3", RES["routes"][f"own_mis|{f}"]["rel_outer"], 0.0)
    chk(f"MUTATE_M3_A0|{f}", abs(zm3 - ZN4[hk]["G-OUT-M3"]["Z"]) <= 1e-9, Z=zm3)
save()

# =============================================================== (c) feasibility
P("\n===== (c) feasibility of A in the deficit shell [0.3, 1.0] r_ta, 109 M3 clusters")
def rho_of(M):
    return np.maximum(np.gradient(M, RM) / (4 * math.pi * RM ** 2), 0.0)
FE = {}
for f, hk in FOOT.items():
    vals = {}
    for i in SETS["M3"]:
        rw = CL[hk][i]; r1, r2, rc = shape_radii(SH_C, rw["rta"]); z = float(zc[i])
        Vd = 4 / 3 * math.pi * ((rc * MPC) ** 3 - (r2 * MPC) ** 3)
        rr = np.linspace(r2 * 1.001, rc, 600)
        Ms = rw["Ms1"]; rho_s = rho_of(Ms)
        # C0 stored (cut at 3 Mpc, r^-3 beyond 2.2 R500)
        c0 = np.interp(rr, RG, rho_s)
        # C1 stored shape continued with its own r^-3 slope (no 3 Mpc cut)
        c1 = np.interp(rr, RG, rho_of(S1_mass(i, hk, rcut=1e9, slope=3.0)))
        # C2 the record's uncut baryons_record profile (GC2 slope beyond R500)
        c2 = np.interp(rr, RG, rho_of(rw["Mrec"]))
        # C3 r^-2 continuation from the last stored density inside 3 Mpc
        k = np.nonzero(rho_s > 1e-6 * rho_s.max())[0][-1] - 2; Rk, rk = RG[k], rho_s[k]      # D3
        c3 = np.where(rr <= Rk, np.interp(rr, RG, rho_s), rk * (Rk / rr) ** 2)
        for nm, rb in (("C0", c0), ("C1", c1), ("C2", c2), ("C3", c3)):
            for mean_nm, mean in (("nomean", 0.0), ("mean_z0", RHOB0), ("mean_z", RHOB0 * (1 + z) ** 3)):
                cold = CHG * (rb + mean)
                vals.setdefault(f"{nm}|{mean_nm}", []).append(float(cold.min() * Vd / (CHG * rw["Mb"])))
    FE[f] = {k: dict(A_max=float(np.min(v)), median=float(np.median(v)), n_below_A=int(np.sum(np.array(v) < A_DEC[f])))
             for k, v in vals.items()}
    RES["feas"][f] = FE[f]
    for k, v in FE[f].items():
        P(f"  [{f}] {k:14s} A_max {v['A_max']:.4f} (median {v['median']:.3f}); clusters with A_max < A_dec {v['n_below_A']}/109")
for f in FOOT:
    for nm in ("C0", "C1", "C2", "C3"):
        RES["feas"][f][f"verdict|{nm}"] = A_DEC[f] <= FE[f][f"{nm}|mean_z"]["A_max"]          # D3: JLS1's rho_b(z)
        RES["feas"][f][f"verdict_z0|{nm}"] = A_DEC[f] <= FE[f][f"{nm}|mean_z0"]["A_max"]
save()

# =============================================================== (d) side keys
P("\n===== (d) side keys at A_dec (own_mis and floor routes)")
for f, hk in FOOT.items():
    A_ = A_DEC[f]; side = {}
    for route in ("own_mis", "signed", "floor"):
        for key, setn, jj in (("G-OUT-Mall", "Mall", OUTJ), ("G-OUT-M1", "M1", OUTJ), ("G-OUT-M2", "M2", OUTJ)):
            ids = SETS[setn]
            if (hk, route, setn) not in UN: UN[(hk, route, setn)] = unit_U(hk, SH_C, route, ids)
            rel = band_rel(hk, UN[(hk, route, setn)], ids, jj)
            side[f"{key}|{route}"] = dict(rel=rel, Z0=ZN4[hk][key]["Z"], Z=Zcell(hk, key, rel, A_))
        # proxies
        relmid = band_rel(hk, UN[(hk, route, "M3")], SETS["M3"], MIDJ)
        side[f"G-MID-T3(PROXY M3 mid)|{route}"] = dict(rel=relmid, Z0=ZN4[hk]["G-MID-T3"]["Z"], Z=Zcell(hk, "G-MID-T3", relmid, A_))
        relall = side[f"G-OUT-Mall|{route}"]["rel"]
        side[f"G-OUT-all(PROXY Mall outer)|{route}"] = dict(rel=relall, Z0=ZN4[hk]["G-OUT-all"]["Z"], Z=Zcell(hk, "G-OUT-all", relall, A_))
    RES["side"][f] = side
    for k, v in side.items():
        P(f"  [{f}] {k:38s} rel {v['rel']:+.5f}  Z {v['Z0']:+.3f} -> {v['Z']:+.3f}  {'PASS' if abs(v['Z']) <= 2 else 'FAIL'}")
    P(f"  [{f}] A at |Z| = 2 for G-OUT-Mall (own_mis): {A_at(hk, 'G-OUT-Mall', side['G-OUT-Mall|own_mis']['rel']):.3f}")
    RES["side"][f]["A_Z2_Mall_own_mis"] = A_at(hk, "G-OUT-Mall", side["G-OUT-Mall|own_mis"]["rel"])
save()

# G11a, G14 READ
G11R2J = os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_10", "G11R2", "g11r2.json")
R11 = json.load(open(G11R2J))
RES["side"]["G11a_READ"] = dict(sha256=sha(G11R2J), decide={f: R11["e2"][f"decide|{f}"] for f in FOOT})
for f in FOOT:
    d = R11["e2"][f"decide|{f}"]
    P(f"  G11a READ [{f}] KRR G1M {d['KRR']['G1M']} G3M {d['KRR']['G3M']} chi2 {d['KRR']['chi2']}; RAW7 G1M {d['RAW7']['G1M']}")
# own eps_lin order of magnitude per M3 cluster: delta M(k)/M_tot = sum dm [sinc(k r) - 1] / M_tot at k = 0.05/Mpc
k = 0.05; epsk = {}
for f, hk in FOOT.items():
    e = []
    for i in SETS["M3"]:
        rw = CL[hk][i]; r1, r2, rc = shape_radii(SH_C, rw["rta"])
        def msinc(a, b):
            r = np.linspace(a, b, 2000); w = r ** 2; s = np.sinc(k * r / math.pi)
            return float(np.trapz(w * s, r) / np.trapz(w, r))
        dm = A_DEC[f] * CHG * rw["Mb"] * (msinc(r1, r2) - msinc(r2, rc))
        e.append(dm / ((1 + CHG) * rw["Mb"]))
    epsk[f] = dict(median=float(np.median(e)), max=float(np.max(e)))
    P(f"  G14 own order [{f}]: per-cluster Fourier mass shift at k = 0.05/Mpc median {np.median(e):+.2e}, max {np.max(e):+.2e} "
      f"(an upper envelope; the halo-model eps_lin is mass-weighted over all haloes)")
RES["side"]["G14_own_order"] = epsk
# G10a rule F5
for lgMb in (8.0, 9.0, 10.0, 11.0):
    rt = r_ta_of(10 ** lgMb * MSUN, 0.0)
    RES["side"][f"G10a_rule|lgMb{lgMb}"] = dict(r_ta_mpc=rt, lobe_inner_kpc=0.1 * rt * 1e3)
    P(f"  G10a rule: log M_b {lgMb}: r_ta {rt:.3f} Mpc, lobe inner edge {0.1 * rt * 1e3:.0f} kpc "
      f"({'inside' if 0.1 * rt < 0.1 else 'outside'} 100 kpc)")
save()

# =============================================================== (e) look-elsewhere over JLS1's frozen key-T grid
P("\n===== (e) look-elsewhere: JLS1's frozen key-T grid on own_mis (reduced resolution), C0 and C3 feasibility")
GRID_LO = own_grid(800); xl, wl = np.polynomial.legendre.leggauss(64); PL = 0.5 * math.pi * (xl + 1); WL = 0.5 * math.pi * wl
# resolution check on the claimed shape
for f, hk in FOOT.items():
    U = unit_U(hk, SH_C, "own_mis", SETS["M3"], GRID_LO, PL, WL)
    z = Zcell(hk, "G-OUT-M3", band_rel(hk, U, SETS["M3"], OUTJ), A_DEC[f])
    chk(f"LEE_lowres_vs_full|{f}", abs(z - RES["routes"][f"own_mis|{f}"]["Z_at_A"]) <= 0.005, lowres=z, full=RES["routes"][f"own_mis|{f}"]["Z_at_A"])
shapes = []
for x1 in (0.05, 0.1, 0.2, 0.3, 0.5):
    for x2 in (0.3, 0.5, 0.75, 1.0, 1.5):
        if x2 <= x1: continue
        for r_ in (1.5, 2.0, 3.0): shapes.append(dict(key="T", x1=x1, x2=x2, xc=round(x2 * r_, 6)))
shapes.append(dict(key="T", x1=0.1, x2=0.3, xc=1.0))
LEE = []
def feas_shape(hk, sh, which):
    v = []
    for i in SETS["M3"]:
        rw = CL[hk][i]; r1, r2, rc = shape_radii(sh, rw["rta"])
        Vd = 4 / 3 * math.pi * ((rc * MPC) ** 3 - (r2 * MPC) ** 3); rr = np.linspace(r2 * 1.001, rc, 400)
        rho_s = rho_of(rw["Ms1"])
        if which == "C0": rb = np.interp(rr, RG, rho_s)
        else:
            kk = np.nonzero(rho_s > 1e-6 * rho_s.max())[0][-1] - 2; Rk, rk = RG[kk], rho_s[kk]   # D3
            rb = np.where(rr <= Rk, np.interp(rr, RG, rho_s), rk * (Rk / rr) ** 2)
        v.append(float((CHG * (rb + RHOB0 * (1 + float(zc[i])) ** 3)).min() * Vd / (CHG * rw["Mb"])))
    return float(np.min(v))
for sh in shapes:
    row = dict(shape=sh, offgrid=(sh["xc"] / sh["x2"] not in (1.5, 2.0, 3.0)))
    for f, hk in FOOT.items():
        U = unit_U(hk, sh, "own_mis", SETS["M3"], GRID_LO, PL, WL); rel = band_rel(hk, U, SETS["M3"], OUTJ)
        az = A_at(hk, "G-OUT-M3", rel); a0 = feas_shape(hk, sh, "C0"); a3 = feas_shape(hk, sh, "C3")
        row[f] = dict(rel=rel, A_Z2=az, Amax_C0=a0, Amax_C3=a3,
                      closes_C0=bool(0 < az <= a0), closes_C3=bool(0 < az <= a3))
    LEE.append(row)
    P(f"  T {sh['x1']:.2f}-{sh['x2']:.2f}-{sh['xc']:.3f}{' (off grid)' if row['offgrid'] else ''}: "
      + "  ".join(f"[{f}] A|Z|=2 {row[f]['A_Z2']:9.3f} Amax C0 {row[f]['Amax_C0']:.4f} C3 {row[f]['Amax_C3']:.3f}"
                  f" {'CLOSES(C0)' if row[f]['closes_C0'] else ('closes(C3 only)' if row[f]['closes_C3'] else '-')}" for f in FOOT))
ongrid = [r for r in LEE if not r["offgrid"]]
RES["lee"] = dict(rows=LEE, n_grid=len(ongrid),
                  n_close_C0={f: sum(r[f]["closes_C0"] for r in ongrid) for f in FOOT},
                  n_close_C3={f: sum(r[f]["closes_C3"] for r in ongrid) for f in FOOT},
                  n_close_both_C3=sum(r["canonical"]["closes_C3"] and r["alt"]["closes_C3"] for r in ongrid))
P(f"  JLS1 frozen key-T grid: {len(ongrid)} shapes; close inside C0: {RES['lee']['n_close_C0']}; inside C3: {RES['lee']['n_close_C3']}")
save()

# =============================================================== words
P("\n===== words")
fl_conf = any(abs(RES["floor"][f]["Z_floor_minus_signed"]) > 0.01 for f in FOOT) and \
    any(RES["floor"][f]["clusters_deficit_negative_at_bins"] > 0 for f in FOOT)
w = {}
for f, hk in FOOT.items():
    z = RES["routes"][f"own_mis|{f}"]["Z_at_A"]; zs = RES["routes"][f"signed|{f}"]["Z_at_A"]
    feas0 = RES["feas"][f]["verdict|C0"]
    passes = abs(z) <= 2
    frag_reasons = []
    if passes:
        if 2 - abs(z) < 0.1: frag_reasons.append(f"margin {2 - abs(z):.3f} < 0.1")
        if not feas0: frag_reasons.append("infeasible under JLS1's frozen C0")
        frag_reasons.append("shape off JLS1's frozen grid (xc/x2 = 3.33)")
        if (abs(zs) <= 2) != passes: frag_reasons.append("signed and own_mis words differ")
    word = "DOES NOT PASS" if not passes else ("FRAGILE" if frag_reasons else "PASSES WITH e2 (verified, A counted as a fit)")
    w[f] = dict(Z_own_mis=z, Z_signed=zs, Z_own_exact=RES["routes"][f"own_exact|{f}"]["Z_at_A"], Z_floor=RES["routes"][f"floor|{f}"]["Z_at_A"],
                feasible_C0=feas0, word=word, reasons=frag_reasons,
                Mall=RES["side"][f]["G-OUT-Mall|own_mis"]["Z"], MIDT3_proxy=RES["side"][f]["G-MID-T3(PROXY M3 mid)|own_mis"]["Z"])
    P(f"  [{f}] G-OUT-M3 own_mis Z_out {z:+.4f} (signed {zs:+.4f}, exact {w[f]['Z_own_exact']:+.4f}, floor {w[f]['Z_floor']:+.4f}); "
      f"feasible C0 {feas0}; word {word}; reasons {frag_reasons}")
RES["words"] = dict(floor="FLOOR ARTIFACT CONFIRMED" if fl_conf else "FLOOR ARTIFACT NOT CONFIRMED",
                    floor_touches_A0_outer=any(abs(RES["floor"][f"S1_A0|{f}"]["outer_sum_rel"]) > 1e-6 for f in FOOT), per_footing=w)
P(f"  floor: {RES['words']['floor']} (e2 path); A = 0 effect on the S1 OUTER band sum "
  + " / ".join(f"{RES['floor'][f'S1_A0|{f}']['outer_sum_rel']:+.1e}" for f in FOOT))
P(f"\ndone [{time.time()-T0:.0f} s]; peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e9:.2f} GB")
save()
