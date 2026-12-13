"""QW5_FORMATION_TAU core: the frozen QW4 engine with a re-implemented label array.

Lane qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_TAU. Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

The QW4_FORMATION core is imported READ-ONLY (sys.dont_write_bytecode) and anchored by
sha256 before and after every section. The QW5_FORMATION_CONT core supplies the record
loader, the Section/check container and the anchor helpers; it is also read-only. This
module re-implements ONLY the label array lambda_i in reset() and audits the label map
each step. The frozen SplitSolver, monitors, dt rules, step cap and tolerances are reused
unchanged (FROZEN_CRITERIA.md section 2).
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
CONT_DIR = REPO / "qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT"
sys.path.insert(0, str(CONT_DIR))
import qw5_cont_core as qc  # noqa: E402  (read-only: loads formation_core read-only)

fc = qc.fc

SCRATCH = HERE / "_scratch"
SCRATCH.mkdir(exist_ok=True)
RUNS = SCRATCH / "runs"
RUNS.mkdir(exist_ok=True)

TERMINATION = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never\n"
               "pooled; adopts nothing; changes no gate word.")

# read-only sources that define the frozen instrument, anchored before/after each section
ANCHOR_FILES = {
    "formation_core.py": REPO / "qwen_4_push/AGENTS_2026_12_11/QW4_FORMATION/formation_core.py",
    "qw5_cont_core.py": CONT_DIR / "qw5_cont_core.py",
    "QW4_FROZEN_CRITERIA.md": REPO / "qwen_4_push/AGENTS_2026_12_11/QW4_FORMATION/FROZEN_CRITERIA.md",
    "QW5_CONT_FROZEN_CRITERIA.md": CONT_DIR / "FROZEN_CRITERIA.md",
}

# the three relabeling families frozen in FROZEN_CRITERIA.md section 3 (D2)
FAMILIES = ("node", "cell", "edge")
LADDER = (120, 240, 480, 960, 1920, 3840)
FOOTINGS = ("canonical", "alt")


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
    print(f"[A0 anchor {tag}] frozen sources unchanged: {ok}")
    for k in ANCHOR_FILES:
        print(f"    {k} sha256={before[k][:16]} -> {after[k][:16]}")
    return ok


def peak_rss_mb() -> float:
    v = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return v / (1024.0 * 1024.0) if sys.platform == "darwin" else v / 1024.0


def labels_of(conv: str, N: int, lam_max: float = 100.0):
    """The three frozen relabeling families (FROZEN_CRITERIA.md D2)."""
    if conv == "node":                      # the record's own (bit-exact to fc.Engine)
        d = lam_max / N
        return lam_max * np.arange(1, N + 1, dtype=float) / N, d
    if conv == "cell":                      # consistent cell placement
        d = lam_max / N
        return d * (np.arange(N, dtype=float) + 0.5), d
    if conv == "edge":                      # continuum inner boundary Q(edge) = 0
        d = lam_max / (N - 1)
        return d * np.arange(N, dtype=float), d
    if conv == "edge_defect":               # TWIN T1 ONLY: the record's O(D) core charge
        d = lam_max / (N - 1)               # planted on the edge family's grid
        lam = d * np.arange(N, dtype=float)
        lam[0] = d
        return lam, d
    raise ValueError(conv)


class LadderEngine(qc.AuditEngine):
    """Frozen engine; only the label array and the IC placement are re-implemented.

    Audits per step: tau, J_min = min_i dX_i/dlam, argmin pair, the inner k_in shell
    positions/velocities (for the fixed-time inner-edge derivative of D5) and the first
    k_in cell Jacobians.
    """

    K_IN = 8

    def __init__(self, *a, conv="node", **k):
        self.conv = conv
        super().__init__(*a, **k)

    def reset(self):
        super().reset()                      # frozen reset (sets node labels, X, V, dt)
        N, lm = self.NL, self.lam_max
        self.lam, self.dlam = labels_of(self.conv, N, lm)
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

    def step_once(self):
        stop = fc.Engine.step_once(self)      # frozen dynamics; AuditEngine's own audit
        X, V = self.X, self.V                # is bypassed so the audit has one schema
        if len(X) >= 2:
            j = np.diff(X) / self.dlam
            k = int(np.argmin(j))
            kin = min(self.K_IN, len(X))
            self.audit.append(dict(
                tau=float(self.tau), step=int(self.steps),
                J_min=float(j[k]), pair=k, dX=float(np.diff(X)[k]),
                X_contact=float(X[k]), dV=float(V[k + 1] - V[k]),
                Xi=[float(v) for v in X[:kin]], Vi=[float(v) for v in V[:kin]],
                Ji=[float(v) for v in j[:kin]], Xout=float(X[-1]), Vout=float(V[-1]),
                Xmin=float(np.min(X))))
        return stop


def R0_x_of(foot: str, bench: dict) -> float:
    return float(bench[foot]["x_ta"])


def run_one(conv: str, N: int, foot: str, bench: dict, n_x: int = 481,
            wall_cap: float = 600.0, family: str = "E1", lam_max: float = 100.0,
            r0_x=None, muvar: bool = False, audit=True):
    """One ladder run. Returns (summary dict, arrays dict)."""
    t0 = time.time()
    R0 = float(r0_x) if r0_x is not None else R0_x_of(foot, bench)
    eng = LadderEngine(conv=conv, lam_max=lam_max, R0_x=R0, family=family,
                       eta0=bench[foot]["eta"], footing=foot, n_lambda=N, n_x=n_x,
                       muvar=muvar, wall_cap=wall_cap)
    stop = eng.run()
    tau_stop = float(stop["tau"] if stop else eng.tau)
    cond = stop["condition"] if stop else "WINDOW-END"
    A = dict(tau=np.array([a["tau"] for a in eng.audit]),
             J=np.array([a["J_min"] for a in eng.audit]),
             pair=np.array([a["pair"] for a in eng.audit]),
             Xi=np.array([a["Xi"] for a in eng.audit]),
             Vi=np.array([a["Vi"] for a in eng.audit]),
             Ji=np.array([a["Ji"] for a in eng.audit]),
             X=np.array(eng.X), V=np.array(eng.V), lam=np.array(eng.lam))
    # ---- first downward zero of J_min, linearly interpolated between the bracketing steps
    tau_zero = None
    k_zero = None
    neg = np.flatnonzero(A["J"] <= 0.0)
    if len(neg):
        k = int(neg[0])
        if k >= 1:
            j0, j1 = A["J"][k - 1], A["J"][k]
            t0_, t1_ = A["tau"][k - 1], A["tau"][k]
            frac = float(j0 / (j0 - j1)) if j0 != j1 else 0.0
            tau_zero = float(t0_ + frac * (t1_ - t0_))
            k_zero = k
        else:
            tau_zero = float(A["tau"][k])
            k_zero = k
    smy = dict(conv=conv, N=int(N), foot=foot, n_x=int(n_x), family=family,
               lam_max=float(lam_max), condition=cond, tau_stop=tau_stop,
               tau_zero=tau_zero, k_zero=k_zero,
               steps=int(stop["step"] if stop else eng.steps),
               dlam=float(eng.dlam), R0=float(R0), tau_c=float(eng.tau_c),
               pair_end=int(A["pair"][-1]) if len(A["pair"]) else None,
               J_end=float(A["J"][-1]) if len(A["J"]) else None,
               J_prev=(float(A["J"][-2]) if len(A["J"]) > 1 else None),
               X_min_end=float(np.min(eng.X)), X_max_end=float(np.max(eng.X)),
               X0_end=float(eng.X[0]), resid=float(eng.field["resid"]) if eng.field else None,
               pmax=float(eng.field["pmax"]) if eng.field else None,
               wall_s=float(time.time() - t0))
    return smy, A


def run_key(conv, N, foot, nx=481):
    return f"{conv}_N{N}_{foot}_nx{nx}"


def save_run(smy: dict, A: dict):
    key = run_key(smy["conv"], smy["N"], smy["foot"], smy["n_x"])
    (RUNS / f"{key}.json").write_text(json.dumps(smy, indent=1, default=float))
    np.savez_compressed(RUNS / f"{key}.npz", **A)
    return key


def load_run(key: str):
    smy = json.loads((RUNS / f"{key}.json").read_text())
    with np.load(RUNS / f"{key}.npz") as z:
        A = {k: z[k] for k in z.files}
    return smy, A


def inner_edge_derivative(A: dict, tau_q: float, lam_k, k_fit: int = 6):
    """D5: dX/dlambda at lambda = 0 from a least-squares cubic in lambda through the first
    k_fit inner shells, at time tau_q (each shell position linearly interpolated in tau).

    lam_k are the first-shell labels of the run's family. Returns None outside the run's
    time span.
    """
    t = A["tau"]
    if len(t) < 3 or tau_q < float(t[0]) or tau_q > float(t[-1]):
        return None
    Xi = A["Xi"]
    k = int(min(k_fit, Xi.shape[1], len(lam_k)))
    if k < 3:
        return None
    xs = np.array([float(np.interp(tau_q, t, Xi[:, j])) for j in range(k)])
    coef = np.polyfit(np.asarray(lam_k[:k], float), xs, min(k - 1, 3))
    return float(np.polyval(np.polyder(coef), 0.0))

