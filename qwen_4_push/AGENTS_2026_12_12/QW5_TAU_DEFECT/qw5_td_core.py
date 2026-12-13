"""QW5_TAU_DEFECT core: read-only loaders, fold-geometry measurement and fixed-exponent fits.

Lane qwen_4_push/AGENTS_2026_12_12/QW5_TAU_DEFECT. Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

The frozen QW5_FORMATION_TAU engine (`qw5_tau_core.py`, itself read-only over the frozen
QW4_FORMATION `formation_core.py` and the QW5_FORMATION_CONT `qw5_cont_core.py`) is
imported read-only and anchored by sha256 before and after every section.  Nothing in the
record is written.  The only new dynamics this module can run is the declared AUX defect
sweep: the same frozen engine with the label array re-implemented as
lambda_i = lambda_0 + i*(100 - lambda_0)/(N - 1), which reduces exactly to the record's
`edge` family at lambda_0 = 0 and to its `node` family at lambda_0 = 100/N.
"""
from __future__ import annotations

import hashlib
import json
import math
import resource
import sys
import time
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
TAU = REPO / "qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_TAU"
CONT = REPO / "qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT"
CAUSTIC = REPO / "qwen_4_push/AGENTS_2026_12_12/QW5_CAUSTIC_TRANSPORT"
RUNS = TAU / "_scratch/runs"

sys.path.insert(0, str(TAU))
import qw5_tau_core as core          # noqa: E402  (read-only)
import qw5_cont_core as qc           # noqa: E402  (read-only)

fc = qc.fc

TERMINATION = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never\n"
               "pooled; adopts nothing; changes no gate word.")

# frozen inputs (read-only), anchored before/after every section
ANCHOR_FILES = {
    "formation_core.py": REPO / "qwen_4_push/AGENTS_2026_12_11/QW4_FORMATION/formation_core.py",
    "qw5_cont_core.py": CONT / "qw5_cont_core.py",
    "qw5_tau_core.py": TAU / "qw5_tau_core.py",
    "QW5_TAU_FROZEN_CRITERIA.md": TAU / "FROZEN_CRITERIA.md",
    "QW5_TAU_ladder.out": TAU / "qw5_tau_ladder.out",
    "QW5_TAU_results.json": TAU / "QW5_FORMATION_TAU_results.json",
    "QW5_CONT_REPORT.md": CONT / "REPORT.md",
    "QW5_CAUSTIC_REPORT.md": CAUSTIC / "REPORT.md",
}

FAMILIES = ("node", "cell", "edge")
LADDER = (120, 240, 480, 960, 1920, 3840)
FOOTINGS = ("canonical", "alt")
LAM_MAX = 100.0


# ---------------------------------------------------------------- anchors / resources
def sha256_of(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def anchor_pair() -> dict:
    return {k: sha256_of(v) for k, v in ANCHOR_FILES.items()}


def print_anchors(tag: str, before: dict, after: dict) -> bool:
    ok = before == after
    print(f"[A0 anchor {tag}] read-only sources unchanged: {ok}")
    for k in ANCHOR_FILES:
        print(f"    {k} sha256={before[k][:16]} -> {after[k][:16]}")
    return ok


def peak_rss_mb() -> float:
    v = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return v / (1024.0 * 1024.0) if sys.platform == "darwin" else v / 1024.0


# ---------------------------------------------------------------- frozen definitions
def D_of(N: int) -> float:
    return LAM_MAX / float(N)


def lam0_of(family: str, N: int) -> float:
    """Innermost label of each frozen family (FROZEN_CRITERIA section 2)."""
    if family == "node":
        return LAM_MAX / N
    if family == "cell":
        return 0.5 * LAM_MAX / N
    if family == "edge":
        return 0.0
    raise ValueError(family)


def dlam_of(family: str, N: int) -> float:
    if family in ("node", "cell"):
        return LAM_MAX / N
    if family == "edge":
        return LAM_MAX / (N - 1)
    raise ValueError(family)


# ---------------------------------------------------------------- ladder and runs
def load_ladder() -> dict:
    """The committed ladder values (QW5_FORMATION_TAU_results.json, section data.ladder)."""
    d = json.loads((TAU / "QW5_FORMATION_TAU_results.json").read_text())
    out = {}
    for foot in FOOTINGS:
        for fam in FAMILIES:
            key = f"{foot}_{fam}"
            out[key] = dict(N=[int(x) for x in d["data"]["ladder"][key]["N"]],
                            D=[float(x) for x in d["data"]["ladder"][key]["D"]],
                            tau=[float(x) for x in d["data"]["ladder"][key]["tau"]])
    out["_fits"] = d["data"]["fits"]
    return out


def load_run(family: str, N: int, foot: str = "canonical", nx: int = 481):
    """Stored per-run audit arrays (read-only) written by the frozen QW5_FORMATION_TAU core."""
    key = f"{family}_N{N}_{foot}_nx{nx}"
    with np.load(RUNS / f"{key}.npz") as z:
        A = {k: z[k] for k in z.files}
    smy = json.loads((RUNS / f"{key}.json").read_text())
    return smy, A


def tau_fold(smy: dict) -> float:
    return float(smy["tau_zero"])


# ---------------------------------------------------------------- fold geometry
def fold_zero_order(A: dict, tau_f: float, lo=0.3, hi=1e-5):
    """J_min(tau) = c (tau_f - tau)^alpha over four decades of J (FROZEN_CRITERIA R2/C2).

    Fits ln|J| against ln(tau_f - tau) on the stored audit points whose J lies in
    [hi, lo] (pre-grind); reports alpha, the linear-window closing rate c and the
    J/(tau_f-tau) constancy.  Also returns the sequence of local exponents.
    """
    t, J = A["tau"], A["J"]
    d = tau_f - t
    ok = (J > 0) & (J <= lo) & (J >= hi) & (d > 0)
    if ok.sum() < 8:
        return dict(alpha=np.nan, c=np.nan, clin=np.nan, n=int(ok.sum()), loc=[])
    x, y = np.log(d[ok]), np.log(J[ok])
    alpha, logc = np.polyfit(x, y, 1)
    c = math.exp(logc)
    # local exponents between successive J marks (geometric)
    marks = [0.3, 0.1, 0.03, 0.01, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5]
    ks = []
    for m in marks:
        k = int(np.argmin(np.abs(np.where(J > 0, J, np.inf) - m)))
        if J[k] > 0 and d[k] > 0:
            ks.append(k)
    loc = []
    for i in range(len(ks) - 1):
        k0, k1 = ks[i], ks[i + 1]
        if J[k0] > 0 and J[k1] > 0 and d[k0] > 0 and d[k1] > 0:
            loc.append(float(np.log(J[k1] / J[k0]) / np.log(d[k1] / d[k0])))
    # linear-window closing rate: median of J/(tau_f-tau) on J in [1e-3, 3e-2]
    win = (J > 1e-3) & (J < 3e-2) & (d > 0)
    clin = float(np.median(J[win] / d[win])) if win.sum() else np.nan
    return dict(alpha=float(alpha), c=float(c), clin=clin, n=int(ok.sum()), loc=loc)


def J_at(A: dict, tau_q: float, i: int = 0) -> float:
    return float(np.interp(tau_q, A["tau"], A["Ji"][:, i]))


def matched_dj(N: int, foot: str = "canonical", conv=("node", "cell", "edge")):
    """delta_J(f) = J_disc,f(tau_q) - J_disc,edge(tau_q) at tau_q = 0.5*tau_f,node."""
    runs = {c: load_run(c, N, foot) for c in conv}
    tau_q = 0.5 * tau_fold(runs["node"][0])
    out = dict(tau_q=float(tau_q), J={}, dj={})
    for c in conv:
        out["J"][c] = J_at(runs[c][1], tau_q, 0)
    ev = out["J"]["edge"]
    for c in conv:
        out["dj"][c] = out["J"][c] - ev
    if out["dj"]["cell"] != 0.0:
        out["ratio_node_cell"] = out["dj"]["node"] / out["dj"]["cell"]
        out["ratio_cell_node"] = out["dj"]["cell"] / out["dj"]["node"]
    else:
        out["ratio_node_cell"] = np.nan
        out["ratio_cell_node"] = np.nan
    out["ratio_minus_2"] = (out["ratio_node_cell"] - 2.0
                            if np.isfinite(out["ratio_node_cell"]) else np.nan)
    return out


def fold_geometry(family: str, N: int, foot: str = "canonical"):
    """The fold-geometry numbers used by the derivation: alpha, c, J_{,lambda} at the fold."""
    smy, A = load_run(family, N, foot)
    tz = tau_fold(smy)
    fz = fold_zero_order(A, tz)
    Ji = A["Ji"][-1]
    dlam = dlam_of(family, N)
    jlam = float((Ji[1] - Ji[0]) / dlam) if len(Ji) > 1 else np.nan
    return dict(family=family, N=N, foot=foot, tau_f=tz, dlam=dlam,
                alpha=fz["alpha"], c=fz["clin"], c_free=fz["c"],
                J0=float(Ji[0]), J1=float(Ji[1]) if len(Ji) > 1 else np.nan,
                jlam=jlam)


# ---------------------------------------------------------------- fits
def fit_fixed_p(D, tau, p: float):
    """OLS for tau = T + A D^p (linear in T, A once p is fixed). Returns T, A, rms, r2."""
    D = np.asarray(D, float)
    tau = np.asarray(tau, float)
    x = D ** float(p)
    X = np.column_stack([np.ones_like(x), x])
    coef, *_ = np.linalg.lstsq(X, tau, rcond=None)
    T, A = float(coef[0]), float(coef[1])
    res = tau - X @ coef
    rms = float(np.sqrt(np.mean(res ** 2)))
    ss_tot = float(np.sum((tau - tau.mean()) ** 2))
    r2 = 1.0 - float(np.sum(res ** 2)) / ss_tot if ss_tot > 0 else np.nan
    return dict(T=T, A=A, p=float(p), rms=rms, r2=r2, res=[float(v) for v in res],
                pred=[float(v) for v in X @ coef])


def fit_free_p(D, tau, p_lo=0.02, p_hi=2.5, n=2500):
    """Free-exponent fit tau = T + A D^p (grid in p, closed-form (T, A) at each p)."""
    D = np.asarray(D, float)
    tau = np.asarray(tau, float)
    best = None
    for p in np.linspace(p_lo, p_hi, n):
        f = fit_fixed_p(D, tau, p)
        if best is None or f["rms"] < best["rms"]:
            best = f
            best["p"] = float(p)
    return best


def loo_fixed_p(D, tau, p: float):
    D = np.asarray(D, float)
    tau = np.asarray(tau, float)
    Ts, Aps = [], []
    for k in range(len(D)):
        m = np.ones(len(D), bool)
        m[k] = False
        f = fit_fixed_p(D[m], tau[m], p)
        Ts.append(f["T"])
        Aps.append(f["A"])
    return dict(T_loo=[float(v) for v in Ts], A_loo=[float(v) for v in Aps],
                T_spread=float(max(Ts) - min(Ts)),
                T_rel_spread=float((max(Ts) - min(Ts)) / np.mean(Ts)))


def local_exponent(D, R):
    """Successive-doubling local exponent of R(D): ln(R_i/R_{i+1})/ln(D_i/D_{i+1})."""
    D = np.asarray(D, float)
    R = np.asarray(R, float)
    out = []
    for i in range(len(D) - 1):
        if R[i] > 0 and R[i + 1] > 0:
            out.append(float(np.log(R[i] / R[i + 1]) / np.log(D[i] / D[i + 1])))
        else:
            out.append(np.nan)
    return out


# ---------------------------------------------------------------- AUX defect sweep
class SweepEngine(core.LadderEngine):
    """Frozen engine, label array lambda_i = lam0 + i*(100-lam0)/(N-1) (AUX only)."""

    def __init__(self, *a, lam0=0.0, **k):
        self.lam0 = float(lam0)
        super().__init__(*a, **k)

    def reset(self):
        super(core.LadderEngine, self).reset()      # frozen fc.Engine.reset
        N, lm = self.NL, self.lam_max
        d = (lm - self.lam0) / (N - 1)
        self.lam = self.lam0 + d * np.arange(N, dtype=float)
        self.dlam = d
        a = self.R0 / 2.0
        self.X = (a ** 3 + (self.R0 ** 3 - a ** 3) * self.lam / lm) ** (1.0 / 3.0)
        if self.family == "E1":
            lb = lm / 2.0
            H = 0.9 * math.sqrt(2.0 * (1.0 + lb) / self.R0 ** 3)
            self.V = H * self.X
        else:
            self.V = np.zeros(N)
        self.tau = 0.0
        self.dt = 0.002 * self.tau_c
        self.field = None
        self.C_warm = None
        self.x_grid_warm = None
        self.history = []
        self.snapshots = {}
        self.X_out_hist = []
        self.V_out_hist = []
        self.audit = []
        self.stop = None
        self.steps = 0
        self.wall0 = None
        self._accel_state()
        if self.stop is None:
            self.a_prev = self.a_next


def run_sweep(lam0: float, N: int, foot: str, bench: dict, n_x: int = 481,
              wall_cap: float = 600.0):
    """One AUX defect-sweep run. Returns the summary dict (tau_zero, alpha, etc.)."""
    t0 = time.time()
    R0 = float(bench[foot]["x_ta"])
    eng = SweepEngine(lam0=lam0, lam_max=LAM_MAX, R0_x=R0, family="E1",
                      eta0=bench[foot]["eta"], footing=foot, n_lambda=N, n_x=n_x,
                      muvar=False, wall_cap=wall_cap)
    stop = eng.run()
    A = dict(tau=np.array([a["tau"] for a in eng.audit]),
             J=np.array([a["J_min"] for a in eng.audit]),
             pair=np.array([a["pair"] for a in eng.audit]),
             Ji=np.array([a["Ji"] for a in eng.audit]))
    neg = np.flatnonzero(A["J"] <= 0.0)
    tau_zero = None
    if len(neg):
        k = int(neg[0])
        if k >= 1:
            j0, j1 = A["J"][k - 1], A["J"][k]
            t1, t2 = A["tau"][k - 1], A["tau"][k]
            frac = float(j0 / (j0 - j1)) if j0 != j1 else 0.0
            tau_zero = float(t1 + frac * (t2 - t1))
        else:
            tau_zero = float(A["tau"][k])
    out = dict(lam0=float(lam0), N=int(N), foot=foot, tau_zero=tau_zero,
               condition=(stop["condition"] if stop else "WINDOW-END"),
               steps=int(stop["step"] if stop else eng.steps),
               dlam=float(eng.dlam), pair_end=int(A["pair"][-1]) if len(A["pair"]) else None,
               wall_s=float(time.time() - t0))
    fz = fold_zero_order(A, tau_zero) if tau_zero is not None else dict(alpha=np.nan, clin=np.nan)
    out["alpha"] = fz["alpha"]
    out["c"] = fz["clin"]
    return out, A

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
# adopts nothing; changes no gate word.
