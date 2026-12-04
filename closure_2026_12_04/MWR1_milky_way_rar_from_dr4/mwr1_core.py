#!/usr/bin/env python3
"""MWR1 core: the Milky Way as a radial acceleration relation from the self-built Gaia DR4 curve.

Criteria: FROZEN_CRITERIA.md (b89eca3536, committed alone). POST HOC, information only. kappa = 1/2 and 5.41 FITTED.
Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

Machinery: CFG532's head (baryons, nu_mono, Mtab, RS), executed read-only exactly as KDR4 does
(closure_2026_12_02/KAP1_kappa_from_dr4_mw_curve/kdr4_scan.py), including KDR4's placeholder for the one line that parses
an external compilation (it feeds no baryon and no model). vc_rmv below is KDR4's function, rewritten to take the B1
components and s separately (linear in s, identical arithmetic).
Units inside: kpc, km/s, (km/s)^2 / kpc for accelerations.
"""
import os, io, sys, json, contextlib, math
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
sys.dont_write_bytecode = True
import warnings
warnings.filterwarnings("ignore", category=RuntimeWarning)
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
CFG = os.path.join(ROOT, "campaign_fresh_gravity")
SRC532 = os.path.join(CFG, "CFG532_mw_gaia_rotation_curves", "cfg532_mw_curves.py")
_src = open(SRC532).read()
_head = _src.split("\n# ------------------------------------------------------------------ controls\n")[0]
_LINE = "CR, CV, CE = parse_compilation(REVIEW_TEX)"
assert _head.count(_LINE) == 1
_head = _head.replace(_LINE, "CR, CV, CE = np.array([10.0, 20.0]), np.array([220.0, 200.0]), np.array([5.0, 5.0])  # KDR4 placeholder")
N5 = {"__file__": os.path.abspath(SRC532)}
os.environ.pop("CFG532_MUTATE", None)
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(_head, "cfg532_head", "exec"), N5)
G, A0, GR, nu_mono, Mtab, RS, Base = N5["G"], N5["A0"], N5["GR"], N5["nu_mono"], N5["Mtab"], N5["RS"], N5["Base"]
b_st, b_gas, b_b2, b_b2b = N5["b_st"], N5["b_gas"], N5["b_b2"], N5["b_b2b"]
b_b3 = Base("B3_short_disc_2.15", N5["ns"]["rho_b3"])
ZC0 = GR.zc[0]
KPC_M = 3.0856775814913673e19
SI = 1e6 / KPC_M                        # (km/s)^2/kpc -> m/s^2
A0_SI = {"canonical": 9.36e-11, "alt": 1.13e-10}
FOOTS = ("canonical", "alt")
TSTAR = {"canonical": 0.0664, "alt": 0.0786}
DS = 0.57e10 / 5.43e10
S_LO, S_HI = 1 - DS, 1 + DS
S_GRID = np.linspace(S_LO, S_HI, 43)
FLOOR = 0.02
LNA_GRID = np.linspace(math.log(4.0e-11), math.log(3.0e-10), 403)   # ln a0 in SI
YBINS = [(0.0, 0.32), (0.32, 0.9), (0.9, 1.8), (1.8, 4.0), (4.0, np.inf)]
SUN_BIN = 2
CURVE = os.path.join(ROOT, "closure_2026_12_03/MWD1_milky_way_decision_design/run/mwd1_dr4_mwb1.json")
CURVE_RAND = os.path.join(ROOT, "closure_2026_12_03/MWD1_milky_way_decision_design/run/mwd1_dr4_mwb1_random_only.json")
FRAG = os.path.join(ROOT, "closure_2026_12_03/MWD1_milky_way_decision_design/run/fragile")
KDR4_FILE = os.path.join(ROOT, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json")
SURV = os.path.join(ROOT, "closure_2026_12_04/KLP1_kernel_linear_programme/klp1_survivors.csv")


def nu_rar(y):
    return nu_mono(np.asarray(y, float))


def nu_simple(y):
    y = np.maximum(np.asarray(y, float), 1e-30)
    return 0.5 * (1 + np.sqrt(1 + 4 / y))


def load(path, rmax_data=13.0, rmin_model=5.0, rmax_model=27.0):
    A = json.load(open(path)); c = A["curve"]; R0 = float(A.get("R0_kpc", 8.178))
    Rd = np.array(c["R"], float)
    R = Rd * 8.122 / R0
    V = np.array(c["V"], float); st = np.array(c["sigma_stat"], float); nf = float(c.get("norm_frac", 0.0))
    keep = (R >= rmin_model) & (R <= rmax_model)
    if rmax_data is not None:
        keep &= Rd < rmax_data
    return dict(Rd=Rd[keep], R=R[keep], V=V[keep], st=st[keep], nf=nf, idx=np.where(keep)[0])


class Bary:
    """in-plane Newtonian field of a mix s x part1 + part2 (+ optional single part) at radii R; linear in s."""

    def __init__(self, R, parts=(b_st, b_gas)):
        R = np.asarray(R, float)
        self.R = R
        self.parts = parts
        z = np.full_like(R, ZC0)
        self.g = [p.m.gRz(R, z)[0] for p in parts]            # positive = inward
        self.gpl = [p.gNplane for p in parts]
        self.Menc = [p.Menc for p in parts]
        self.single = len(parts) == 1

    def gbar(self, s):
        if self.single:
            return np.abs(s * self.g[0])
        return np.abs(s * self.g[0] + self.g[1])

    def rmv(self, s, a0):
        """KDR4's vc_rmv (CFG553 Pred(kind RMv)) with the mix written as s x stars + gas; a0 in (km/s)^2/kpc."""
        R = self.R
        if self.single:
            gpl = np.abs(s * self.gpl[0]); Menc = s * self.Menc[0]; dR = s * self.g[0]
        else:
            gpl = np.abs(s * self.gpl[0] + self.gpl[1]); Menc = s * self.Menc[0] + self.Menc[1]
            dR = s * self.g[0] + self.g[1]
        Mc = RS * (RS * nu_mono(gpl / a0) * gpl) / G - Menc
        z = np.full_like(R, ZC0)
        r = np.sqrt(R ** 2 + z ** 2)
        gR = dR + G * Mtab(Mc, r) / r ** 2 * R / r
        return np.sqrt(np.maximum(R * gR, 0))


def a0_int(lna_si):
    return math.exp(lna_si) / SI


def model_V(B, reading, s, a0_si, kernel=None):
    a0 = a0_si / SI
    if reading == "B":
        return B.rmv(s, a0)
    gb = B.gbar(s)
    if reading == "A":
        nu = nu_rar(gb / a0)
    elif reading == "Bp":
        nu = nu_simple(gb / a0)
    elif reading == "K":
        nu = kernel(gb / a0)
    return np.sqrt(B.R * nu * gb)


def chi2_sm(Vobs, M, st, nf, floor=FLOOR):
    """MWB1's chi2, C = diag(st^2 + (floor M)^2) + u u^T with u = nf Vobs, by Sherman-Morrison. Broadcasts over leading axes
    of M (..., n); Vobs (n,) or broadcastable."""
    D = st ** 2 + (floor * M) ** 2
    r = Vobs - M
    u = nf * Vobs
    a = np.sum(r * r / D, -1); b = np.sum(u * r / D, -1); c = np.sum(u * u / D, -1)
    return a - b * b / (1 + c)


def model_table(B, reading, s_grid=S_GRID, lna=LNA_GRID, kernel=None):
    """M[s, a, n]"""
    out = np.empty((len(s_grid), len(lna), len(B.R)))
    for i, s in enumerate(s_grid):
        if reading == "B":
            for j, l in enumerate(lna):
                out[i, j] = model_V(B, "B", s, math.exp(l))
        else:
            gb = B.gbar(s)
            a0 = np.exp(lna)[:, None] / SI
            y = gb[None, :] / a0
            nu = nu_rar(y) if reading == "A" else (nu_simple(y) if reading == "Bp" else kernel(y))
            out[i] = np.sqrt(B.R[None, :] * nu * gb[None, :])
    return out


def post_a0(Vobs, st, nf, MT, s_w=None, floor=FLOOR):
    """marginal posterior on the ln a0 grid; s weights s_w (prior) over MT's first axis. chi2-only likelihood (MWB1's)."""
    c2 = chi2_sm(Vobs[None, None, :], MT, st[None, None, :], nf, floor)         # (s, a)
    if s_w is None:
        s_w = np.ones(MT.shape[0])
    m = c2.min()
    L = np.exp(-0.5 * (c2 - m)) * s_w[:, None]
    p = L.sum(0); p /= p.sum()
    return p, float(c2.min())


def quant(grid, p, qs):
    c = np.cumsum(p); c = c / c[-1]
    return [float(np.interp(q, c, grid)) for q in qs]


QS = [0.00135, 0.025, 0.16, 0.5, 0.84, 0.975, 0.99865]


def summarise(p):
    q = quant(LNA_GRID, p, QS)
    med = q[3]
    out = dict(a0_med=math.exp(med), lo68=math.exp(q[2]), hi68=math.exp(q[4]), lo95=math.exp(q[1]), hi95=math.exp(q[5]),
               lo3s=math.exp(q[0]), hi3s=math.exp(q[6]), rel68=(q[4] - q[2]) / 2,
               edge=bool(p[0] > 1e-4 * p.max() or p[-1] > 1e-4 * p.max()))
    for f in FOOTS:
        la = math.log(A0_SI[f])
        hw = (q[4] - med) if la > med else (med - q[2])
        out[f"z_{f}"] = (la - med) / hw
        out[f"out3s_{f}"] = bool(la < q[0] or la > q[6])
    return out


def a0_word(sm):
    o = [f for f in FOOTS if sm[f"out3s_{f}"]]
    if len(o) == 1:
        return f"THE MILKY WAY SEPARATES THE FOOTINGS ({o[0]} outside 3 sigma)"
    return "DOES NOT SEPARATE THE FOOTINGS" + (" (both footings outside 3 sigma)" if len(o) == 2 else "")


# ---------------------------------------------------------------- kernel band (ln g space, linear in d)
def bin_index(y):
    b = np.full(len(y), -1)
    for k, (lo, hi) in enumerate(YBINS):
        b[(y >= lo) & (y < hi)] = k
    return b


def band(Vobs, R, st, nf, B, a0_si, s_grid=S_GRID, s_w=None, floor=FLOOR, kernel_truth=None):
    """per-bin posterior of d (dex). Returns dict per occupied bin: med, lo68, hi68, lo95, hi95, maxdep95."""
    a0 = a0_si / SI
    y1 = B.gbar(1.0) / a0
    bi = bin_index(y1)
    occ = sorted(set(bi.tolist()) - {-1})
    A = np.zeros((len(R), len(occ)))
    for j, k in enumerate(occ):
        A[bi == k, j] = math.log(10)
    yobs = np.log(Vobs ** 2 / R)
    C = np.diag(4 * (st / Vobs) ** 2 + 4 * floor ** 2) + 4 * nf ** 2 * np.ones((len(R), len(R)))
    W = np.linalg.inv(C)
    F = A.T @ W @ A
    Fi = np.linalg.inv(F)
    if s_w is None:
        s_w = np.ones(len(s_grid))
    dh, c2 = [], []
    for s in s_grid:
        gb = B.gbar(s)
        m = np.log(nu_rar(gb / a0) * gb)
        r = yobs - m
        d = Fi @ (A.T @ W @ r)
        rr = r - A @ d
        dh.append(d); c2.append(float(rr @ W @ rr))
    dh = np.array(dh); c2 = np.array(c2)
    w = np.exp(-0.5 * (c2 - c2.min())) * s_w; w /= w.sum()
    out = {}
    dg = np.linspace(-0.6, 0.6, 4801)
    for j, k in enumerate(occ):
        sd = math.sqrt(Fi[j, j])
        cdf = np.zeros_like(dg)
        from math import erf
        for wi, mu in zip(w, dh[:, j]):
            cdf += wi * 0.5 * (1 + np.vectorize(erf)((dg - mu) / (sd * math.sqrt(2))))
        q = [float(np.interp(x, cdf, dg)) for x in (0.025, 0.16, 0.5, 0.84, 0.975)]
        out[k] = dict(n=int((bi == k).sum()), y_lo=float(y1[bi == k].min()), y_hi=float(y1[bi == k].max()),
                      lo95=q[0], lo68=q[1], med=q[2], hi68=q[3], hi95=q[4], hw95=(q[4] - q[0]) / 2,
                      maxdep95=max(abs(q[0]), abs(q[4])), sd_fixed_s=sd)
    return out


def band_fast(Vobs, R, st, nf, B, a0_si, s_grid=S_GRID, floor=FLOOR):
    """Gaussian-moment version of band() for mocks: returns (mean, sd) of d in the Sun's bin (mixture moments)."""
    a0 = a0_si / SI
    y1 = B.gbar(1.0) / a0
    bi = bin_index(y1)
    occ = sorted(set(bi.tolist()) - {-1})
    j = occ.index(SUN_BIN)
    A = np.zeros((len(R), len(occ)))
    for jj, k in enumerate(occ):
        A[bi == k, jj] = math.log(10)
    yobs = np.log(Vobs ** 2 / R)
    C = np.diag(4 * (st / Vobs) ** 2 + 4 * floor ** 2) + 4 * nf ** 2 * np.ones((len(R), len(R)))
    W = np.linalg.inv(C); Fi = np.linalg.inv(A.T @ W @ A); P = Fi @ A.T @ W
    M = np.array([np.log(nu_rar(B.gbar(s) / a0) * B.gbar(s)) for s in s_grid])   # (s, n)
    Rr = yobs[None, :] - M
    D = Rr @ P.T                                                                    # (s, nb)
    res = Rr - D @ A.T
    c2 = np.einsum("si,ij,sj->s", res, W, res)
    w = np.exp(-0.5 * (c2 - c2.min())); w /= w.sum()
    mu = float(w @ D[:, j]); var = float(w @ (D[:, j] - mu) ** 2) + Fi[j, j]
    return mu, math.sqrt(var)


def load_survivor(col):
    import csv
    rows = list(csv.DictReader(open(SURV)))
    ly = np.array([float(r["log10_y"]) for r in rows]); nu = np.array([float(r[col]) for r in rows])
    return lambda y: np.interp(np.log10(np.maximum(np.asarray(y, float), 1e-30)), ly, nu)
