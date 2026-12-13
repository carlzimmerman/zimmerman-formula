"""QW5_FORMATION_CONT core: read-only frozen engine + continuation engines.

Lane qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT. Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

The QW4_FORMATION core is imported READ-ONLY from the sibling lane folder with
bytecode writing disabled (anchor checks in every section script). Nothing in that
folder is edited by this lane.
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
FROZEN_DIR = REPO / "qwen_4_push/AGENTS_2026_12_11/QW4_FORMATION"
sys.path.insert(0, str(FROZEN_DIR))
import formation_core as fc  # noqa: E402

SCRATCH = HERE / "_scratch"
SCRATCH.mkdir(exist_ok=True)

TERMINATION = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never\n"
               "pooled; adopts nothing; changes no gate word.")

ANCHORS = ("formation_core.py", "qw4_formation.py", "FROZEN_CRITERIA.md")


def sha256_of(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def anchor_pair() -> dict:
    return {n: sha256_of(FROZEN_DIR / n) for n in ANCHORS}


def print_anchors(tag: str, before: dict, after: dict) -> bool:
    ok = before == after
    print(f"[A0 anchor {tag}] QW4_FORMATION sources unchanged: {ok}")
    for n in ANCHORS:
        print(f"    {n} sha256={before[n][:16]} -> {after[n][:16]}")
    return ok


def load_benchmark() -> dict:
    """Record-pinned geometry through the record's own loader (read-only), exactly the
    path astra_63_push/unheld.py and QW4_FORMATION use."""
    import runpy

    grid_dir = REPO / "closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule"
    ev = runpy.run_path(str(grid_dir / "rgk1_layout_eval.py"))
    out = {}
    with np.load(grid_dir / "rgk1_layout.npz") as g:
        i, = np.flatnonzero(g["LMG"] == 10.75)
        j, = np.flatnonzero(np.isclose(g["ZG"], 0.3, rtol=0, atol=1e-12))
        foots = [str(f) for f in g["foots"]]
        variants = [str(v) for v in g["variants"]]
        for foot in ("canonical", "alt"):
            p = ev["node_params"](g, foots.index(foot), variants.index("c"), i, j)
            xta = float(p["xta"])
            rM = float(p["rM"])
            R_mpc = xta * rM / 3.0857e22
            assert xta >= 112.0, f"record inequality x>=112 failed ({foot})"
            assert 198.0 * R_mpc >= 200.0, f"record inequality muR>=200 failed ({foot})"
            out[foot] = dict(rM_m=rM, x_ta=xta, R_Mpc=R_mpc, b=198.0 * R_mpc,
                             eta=198.0 * rM / 3.0857e22)
    return out


def peak_rss_mb() -> float:
    v = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return v / (1024.0 * 1024.0) if sys.platform == "darwin" else v / 1024.0


class Section:
    """Check/collection container with house-style printing and JSON capture."""

    def __init__(self, name: str):
        self.name = name
        self.checks = []
        self.data = {}
        self.twins = []
        self.t0 = time.time()
        self.anchors_before = anchor_pair()

    def check(self, name, ok, measured, threshold, reading):
        rec = dict(name=name, ok=bool(ok), measured=measured, threshold=threshold,
                   reading=reading)
        self.checks.append(rec)
        print(f"\n[{name}]")
        print(f"  measured:  {measured}")
        print(f"  threshold: {threshold}")
        print(f"  {'PASS' if ok else 'FAIL'}")
        print(f"  reading:   {reading}")
        return bool(ok)

    def twin(self, name, expected, observed, broke, detail):
        rec = dict(name=name, expected=expected, observed=observed,
                   failed_as_required=bool(broke), detail=detail)
        self.twins.append(rec)
        print(f"\n[TWIN {name}]")
        print(f"  expected: {expected}")
        print(f"  observed: {observed}")
        print(f"  {'FAILED AS REQUIRED' if broke else 'PASSED (criteria wrong?)'}")
        print(f"  detail:   {detail}")

    def finish(self):
        anchor_ok = print_anchors(self.name, self.anchors_before, anchor_pair())
        payload = dict(section=self.name, checks=self.checks, twins=self.twins,
                       data=self.data, anchors_ok=anchor_ok,
                       wall_s=time.time() - self.t0, peak_rss_mb=peak_rss_mb(),
                       _termination=TERMINATION)
        (SCRATCH / f"sec_{self.name}.json").write_text(
            json.dumps(payload, indent=1, default=str))
        npass = sum(1 for c in self.checks if c["ok"])
        print(f"\n{self.name}: {npass}/{len(self.checks)} checks PASS; "
              f"wall {payload['wall_s']:.1f}s; peak RSS {payload['peak_rss_mb']:.1f} MB")
        print("wrote _scratch/sec_%s.json" % self.name)
        print(TERMINATION)
        return payload


# ----------------------------------------------------------------- frozen-run configs
def frozen_runs(bench):
    """The seven frozen QW4_FORMATION runs, configs verbatim."""
    return [
        ("R1", dict(family="E1", footing="canonical", lam_max=100.0)),
        ("R2", dict(family="E1", footing="alt", lam_max=100.0)),
        ("R3", dict(family="E2", footing="canonical", lam_max=100.0)),
        ("R4", dict(family="E1", footing="canonical", lam_max=100.0, muvar=True)),
        ("R5", dict(family="E1", footing="canonical", lam_max=100.0, R0_Mpc=0.5)),
        ("R6", dict(family="E1", footing="canonical", lam_max=100.0, R0_Mpc=2.0)),
        ("R7", dict(family="E1", footing="canonical", lam_max=50.0)),
    ]


def R0_x_of(cfg, bench):
    foot = cfg["footing"]
    if cfg.get("R0_Mpc") is not None:
        return cfg["R0_Mpc"] * 3.0857e22 / bench[foot]["rM_m"]
    return bench[foot]["x_ta"]


class AuditEngine(fc.Engine):
    """Frozen engine, dynamics untouched; records the label-map audit each step."""

    def __init__(self, *a, **k):
        self.audit = []
        super().__init__(*a, **k)

    def reset(self):
        super().reset()
        self.audit = []

    def step_once(self):
        stop = super().step_once()
        X, V = self.X, self.V
        if len(X) >= 2:
            d = np.diff(X)
            k = int(np.argmin(d))
            dv = float(V[k + 1] - V[k])
            f = self.field or {}
            self.audit.append(dict(
                tau=float(self.tau), step=int(self.steps), J_min=float(d[k] / self.dlam),
                pair=k, dX=float(d[k]), X_contact=float(X[k]), dV=dv,
                REL=abs(dv) / max(abs(V[k]), abs(V[k + 1]), 1e-12),
                pmax=float(f.get("pmax", np.nan)) if f.get("pmax") is not None else np.nan,
                resid=float(f.get("resid", np.nan)) if f.get("resid") is not None else np.nan))
        return stop


def run_audited(cfg, bench, n_lambda=240, n_x=481, wall_cap=300.0, **kw):
    foot = cfg["footing"]
    R0 = R0_x_of(cfg, bench)
    eng = AuditEngine(lam_max=cfg["lam_max"], R0_x=R0, family=cfg["family"],
                      eta0=bench[foot]["eta"], footing=foot, n_lambda=n_lambda,
                      n_x=n_x, muvar=cfg.get("muvar", False), wall_cap=wall_cap, **kw)
    stop = eng.run()
    return eng, stop, R0


# ----------------------------------------------------------------- multi-stream engine
def cic_enclosed(xg, X, dlam):
    """CIC deposit of the shell charges dlam at positions X onto the grid xg, and the
    cumulative (enclosed) charge on the grid. Exact charge conservation:
    Q[-1] = len(X) * dlam. This is the PIC representation of the multi-stream sum
    Q_tot(x) = dlam * #{X_i <= x}; it removes the force discontinuity that the exact
    rank step has at every shell (see DEPARTURES)."""
    dep = np.zeros(len(xg))
    j = np.searchsorted(xg, X, side="right") - 1
    j = np.clip(j, 0, len(xg) - 2)
    frac = (X - xg[j]) / (xg[j + 1] - xg[j])
    np.add.at(dep, j, dlam * (1.0 - frac))
    np.add.at(dep, j + 1, dlam * frac)
    return np.cumsum(dep), dep


def rho_of(X):
    """charge density per shell up to 4 pi (positive for ordered positions)."""
    d = np.diff(X)
    if np.any(d <= 0.0):
        return np.full(len(X), np.inf)
    return 1.0 / (X ** 2 * d)


class MultiStreamEngine(fc.Engine):
    """Same action, same split solver and steppers; the enclosed charge is the sum over
    streams, Q_tot(x) = dlam * rank(x), so shell crossing is an ordinary event (counted,
    never a stop). Acceleration is the position-only field
        a(x) = -(1 + Q_tot(x))/x^2 + W'(p(x)).
    """

    def __init__(self, *a, x_surface=None, **k):
        self.x_surface = x_surface
        self.crossings = []
        self.n_cross_events = 0
        self.n_out = 0
        self.n_in = 0
        self.ledger = []
        super().__init__(*a, **k)

    def reset(self):
        super().reset()
        self.crossings = []
        self.n_cross_events = 0
        self.n_out = 0
        self.n_in = 0
        self.ledger = []
        if self.x_surface is not None:
            Qs = self.dlam * float(np.sum(self.X <= self.x_surface))
            self.ledger.append(dict(tau=0.0, Qs=Qs, n_out=0, n_in=0))

    def _accel_state(self):
        X, V = self.X, self.V
        fired = {}
        if not np.all(np.isfinite(X)) or not np.all(np.isfinite(V)):
            fired["NUMERIC_BREAKDOWN"] = "nonfinite state"
            self._stop(fired)
            return
        diffs = np.diff(X)
        neg = np.flatnonzero(diffs <= 0.0)
        if len(neg):
            self.n_cross_events += 1
            k = int(np.argmin(diffs))
            self.crossings.append(dict(tau=float(self.tau), step=int(self.steps),
                                       n_pairs=int(len(neg)), worst=float(diffs[k]),
                                       X=float(X[k])))
        xmin = float(np.min(X))
        if xmin < 0.05:
            fired["CENTRAL_FOCUSING"] = f"X_min={xmin:.6f} < 0.05"
        if fired:
            self._stop(fired)
            return
        order = np.argsort(X, kind="stable")
        Xs = X[order]
        N = len(X)
        x1, x2 = float(Xs[0]), float(Xs[-1])
        xg = fc.geo_grid(max(x1, 1e-8), x2, self.NX)
        Q, _dep = cic_enclosed(xg, X, self.dlam)
        Qsh = np.interp(X, xg, Q)
        eta = self.eta_now()
        sol = self._solve_split(xg, Q, eta)
        if sol["p"] is None or not sol["ok"]:
            fired["ADMISSIBILITY_LOST"] = (
                f"solver reason={sol.get('reason', '')}, resid={sol['resid_inf']:.3e}, "
                f"gamma={sol.get('gamma_used')}")
            self._stop(fired)
            return
        C, p = sol["C"], sol["p"]
        pmax = float(np.max(np.abs(p)))
        if pmax >= 0.995:
            fired["SATURATION"] = f"max|p|={pmax:.8f} >= 0.995"
        dC = np.diff(C)
        cslope = float(np.min(dC))
        tol_pos = 1e-10 * max(1.0, float(np.max(np.abs(C))))
        if cslope < -tol_pos:
            fired["LOSS_OF_POSITIVITY"] = f"min dC={cslope:.6e} < -{tol_pos:.3e}"
        if not np.all(np.isfinite(C)) or not np.all(np.isfinite(p)):
            fired["NUMERIC_BREAKDOWN"] = "nonfinite split output"
        if fired:
            self._stop(fired)
            return
        rank = np.empty(N, dtype=int)
        rank[order] = np.arange(1, N + 1)
        psh = np.interp(X, xg, p)
        acc = -(1.0 + Qsh) / X ** 2 + fc.Wp(psh)
        fdg = fc.GridFD(xg)
        Cx_nodes = fdg.d1_full(C)
        wgt = np.gradient(xg)
        kin = float(np.sum(Cx_nodes ** 2 / (2.0 * eta * eta * xg ** 2) * wgt))
        pot = float(np.sum(xg ** 2 * fc.W(p) * wgt))
        L1 = (Cx_nodes[0] ** 2 / (2.0 * eta * eta * xg[0] ** 2)
              + xg[0] ** 2 * float(fc.W(np.array([p[0]]))[0]))
        L2 = (Cx_nodes[-1] ** 2 / (2.0 * eta * eta * xg[-1] ** 2)
              + xg[-1] ** 2 * float(fc.W(np.array([p[-1]]))[0]))
        self.field = dict(xg=xg, Q=Q, C=C, p=p, kin=kin, pot=pot, eta=eta,
                          L1=L1, L2=L2, psh=psh.copy(), Qsh=Qsh.copy(),
                          i_min=int(np.argmin(X)), i_max=int(np.argmax(X)),
                          cslope_min=cslope, pmax=pmax, resid=sol["resid_inf"],
                          iters=sol["iters"])
        self.C_warm = C
        self.x_grid_warm = xg
        self.a_next = acc

    def step_once(self):
        if self.stop is not None:
            return self.stop
        if self.wall0 is None:
            self.wall0 = time.monotonic()
        el = time.monotonic() - self.wall0
        if el > self.wall_cap:
            self.stop = dict(condition="WALLCAP", tau=self.tau, step=self.steps,
                             details={"wall_s": el}, X_min=float(np.min(self.X)),
                             pmax=None)
            return self.stop
        if self.steps >= self.step_cap:
            self.stop = dict(condition="STEPCAP", tau=self.tau, step=self.steps,
                             details={}, X_min=float(np.min(self.X)), pmax=None)
            return self.stop
        dt = self.dt
        X_prev = self.X.copy()
        self.X = self.X + self.V * dt + 0.5 * self.a_prev * dt * dt
        if self.x_surface is not None:
            xs = self.x_surface
            out = int(np.sum((X_prev < xs) & (self.X >= xs)))
            inn = int(np.sum((X_prev >= xs) & (self.X < xs)))
            self.n_out += out
            self.n_in += inn
            self._pending_x = (out, inn)
        self._accel_state()
        if self.stop is not None:
            return self.stop
        an = self.a_next
        self.V = self.V + 0.5 * (self.a_prev + an) * dt
        self.a_prev = an
        self.tau += dt
        self.steps += 1
        f = self.field
        V, X = self.V, self.X
        eshell = float(np.sum(0.5 * V * V - (1.0 + f["Qsh"]) / X)) * self.dlam
        wrate = f["L2"] * float(V[f["i_max"]]) - f["L1"] * float(V[f["i_min"]])
        self.history.append(dict(tau=self.tau, kin=f["kin"], pot=f["pot"],
                                 eshell=eshell, wrate=wrate,
                                 X_min=float(np.min(X)), pmax=f["pmax"],
                                 cslope_min=f["cslope_min"], resid=f["resid"]))
        io = int(np.argmax(X))
        self.X_out_hist.append(float(self.X[io]))
        self.V_out_hist.append(float(self.V[io]))
        if self.x_surface is not None:
            Qs = self.dlam * float(np.sum(self.X <= self.x_surface))
            self.ledger.append(dict(tau=float(self.tau), Qs=Qs,
                                    n_out=int(self.n_out), n_in=int(self.n_in),
                                    step=int(self.steps)))
            out, inn = getattr(self, "_pending_x", (0, 0))
            self._pending_x = (0, 0)
            led = self.ledger[-2] if len(self.ledger) >= 2 else dict(Qs=Qs)
            dQ_exact = self.dlam * (inn - out)
            self.ledger[-1]["dQ_count"] = float(Qs - led["Qs"])
            self.ledger[-1]["dQ_exact"] = float(dQ_exact)
            self.ledger[-1]["resid"] = float(Qs - led["Qs"] - dQ_exact)
        dV = np.abs(np.diff(self.V))
        sp = np.diff(self.X)
        health_sp = float(np.min(sp / (dV + 0.1))) if len(sp) else np.inf
        health_X = float(np.min(self.X / (np.abs(self.V) + 0.1)))
        if health_sp > 20.0 * dt and health_X > 20.0 * dt:
            self.dt = min(dt * 1.3, self.dt_max)
        else:
            self.dt = max(dt * 0.5, 1e-8)
        return None


def energy_series_ms(history):
    """E = F + E_shell - int(wrate) with F = kin + pot on the solver grid."""
    if not history:
        return np.array([]), np.array([])
    tau = np.array([h["tau"] for h in history])
    F = np.array([h["kin"] + h["pot"] for h in history])
    esh = np.array([h["eshell"] for h in history])
    wr = np.array([h["wrate"] for h in history])
    Wacc = np.zeros_like(tau)
    if len(tau) > 1:
        Wacc[1:] = np.cumsum(0.5 * (wr[1:] + wr[:-1]) * np.diff(tau))
    return tau, F + esh - Wacc


# ----------------------------------------------------------------- pressure engine
def pressure_accel(X, cs2):
    """Symmetric two-cell discretisation of -(1/rho) dp/dx with p = cs2 * rho
    (the QW4_CHART_DENSITY p_b = m rho' - rho polytrope form, constants absorbed).
    rho_i = 1/(X_{i+1}^3 - X_i^3) is the exact cell mean density (per 4 pi/3);
    cell centres xhat.
    Interior shells use the two adjacent cells; the two free surfaces use the vacuum
    boundary condition p -> 0 outside (standard Lagrangian hydro): the inner boundary is
    pushed INWARD, the outer boundary OUTWARD, both by 2 cs2 / (cell thickness)."""
    X = np.asarray(X, float)
    d = np.diff(X)
    if np.any(d <= 0.0):
        return np.zeros(len(X))
    rho = 1.0 / (X[1:] ** 3 - X[:-1] ** 3)     # exact cell mean density (per 4 pi/3)
    xhat = 0.5 * (X[:-1] + X[1:])
    den = rho[1:] + rho[:-1]
    ratio = np.where(den > 0, (rho[1:] - rho[:-1]) / np.where(den > 0, den, 1.0), 0.0)
    dxh = np.maximum(xhat[1:] - xhat[:-1], 1e-300)
    ap = np.zeros(len(X))
    ap[1:-1] = -2.0 * cs2 * ratio / dxh
    ap[0] = -2.0 * cs2 / max(d[0], 1e-300)     # inner free surface: inward
    ap[-1] = +2.0 * cs2 / max(d[-1], 1e-300)   # outer free surface: outward
    return ap


def _pressure_specific_volume(X):
    """rho per cell up to 4 pi (used by the P1/P3 reporters)."""
    d = np.diff(X)
    return 1.0 / (np.asarray(X, float)[:-1] ** 2 * d)


class PressureEngine(fc.Engine):
    """Frozen single-stream engine plus the comoving-fluid pressure force
        a_p,i = -(2 cs2/(xhat_i - xhat_{i-1})) * (rho_i - rho_{i-1})/(rho_i + rho_{i-1}),
    the symmetric two-cell discretisation of -(1/rho) dp/dx with p = cs2 * rho
    (the QW4_CHART_DENSITY p_b = m rho' - rho polytrope form, constants absorbed).
    Active for tau >= tau_on only. cs2 <= 0 returns the frozen path exactly.
    """

    def __init__(self, *a, cs2=0.0, tau_on=0.0, **k):
        self.cs2 = float(cs2)
        self.tau_on = float(tau_on)
        self.pforce_max = 0.0
        self.pforce_min = 0.0
        super().__init__(*a, **k)

    def reset(self):
        super().reset()
        self.pforce_max = 0.0
        self.pforce_min = 0.0

    def _accel_state(self):
        super()._accel_state()
        if self.stop is not None or self.field is None:
            return
        if self.cs2 <= 0.0 or self.tau < self.tau_on:
            return
        ap = pressure_accel(self.X, self.cs2)
        self.pforce_max = float(np.max(ap))
        self.pforce_min = float(np.min(ap))
        self.a_next = self.a_next + ap


# ----------------------------------------------------------------- reconstruction tools
def reconstruct_spline(eng_lam, X, V, grid):
    """Frozen C6 reconstruction: sort by position, clip, cubic spline of lambda and V."""
    from scipy.interpolate import make_interp_spline
    order = np.argsort(X)
    Xo = X[order]
    xr = np.clip(grid, Xo[0], Xo[-1])
    lam_sp = make_interp_spline(Xo, eng_lam[order], k=3)
    v_sp = make_interp_spline(Xo, V[order], k=3)
    return lam_sp(xr), v_sp(xr)


def reconstruct_linear(eng_lam, X, V, grid):
    order = np.argsort(X)
    Xo = X[order]
    xr = np.clip(grid, Xo[0], Xo[-1])
    return np.interp(xr, Xo, eng_lam[order]), np.interp(xr, Xo, V[order])


def reconstruct_spectral(eng_lam, X, V, grid, degree=24):
    """Independent discretisation: Chebyshev least-squares series of lambda(X) and
    V(X) on the material span, with the analytic derivative for Q_x."""
    from numpy.polynomial import chebyshev as Ch
    order = np.argsort(X)
    Xo = X[order]
    lo, hi = float(Xo[0]), float(Xo[-1])
    xr = np.clip(grid, lo, hi)
    s_nodes = 2.0 * (Xo - lo) / (hi - lo) - 1.0
    s = 2.0 * (xr - lo) / (hi - lo) - 1.0
    deg = int(min(degree, len(Xo) - 1))
    cl = Ch.chebfit(s_nodes, eng_lam[order], deg)
    cv = Ch.chebfit(s_nodes, V[order], deg)
    lam_g = Ch.chebval(s, cl)
    v_g = Ch.chebval(s, cv)
    dcl = Ch.chebder(cl)
    dlam_ds = Ch.chebval(s, dcl)
    dlam_dx = dlam_ds * (2.0 / (hi - lo))
    return lam_g, v_g, dlam_dx


def continuity_residual(qa, va, qb, vb, qc, vc, grid, dt):
    Qt = (qc - qa) / dt
    Qx = np.gradient(qb, grid)
    VQx = vb * Qx
    rf = Qt + VQx
    norm = max(1.0, float(np.max(np.abs(VQx))))
    return float(np.max(np.abs(rf))) / norm, rf, norm


def continuity_residual_spectral(qa, va, qb, vb, qc, vc, glx, dt):
    """Same residual with the analytic spectral Q_x (glx = lambda'(x) at the grid)."""
    Qt = (qc - qa) / dt
    VQx = vb * glx
    rf = Qt + VQx
    norm = max(1.0, float(np.max(np.abs(VQx))))
    return float(np.max(np.abs(rf))) / norm, rf, norm
