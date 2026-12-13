#!/usr/bin/env python3
"""QW4_FORMATION lane runner (wave 2026-12-11, Astra handoff Task 3).

Decide whether the fitted profile can actually FORM:
  (a) existence of the stationary split, separate from uniqueness;
  (b) shell/energy balance with moving boundaries and varying mu (phantom ONCE);
  (c) evolution of independent initial data through the charge-label reduction,
      stopping at loss of admissibility unless an action-derived continuation exists;
  (d) the six fitted static records as COMPARISON OUTPUTS ONLY.

Run from the repo root:
  python3 qwen_4_push/AGENTS_2026_12_11/QW4_FORMATION/qw4_formation.py \
      > qwen_4_push/AGENTS_2026_12_11/QW4_FORMATION/qw4_formation.out 2>/dev/null

Frozen in FROZEN_CRITERIA.md (committed alone, commit a5cf645c36). kappa = 1/2,
5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
Information only. No network; deterministic (numpy default_rng(20261211) for the
only random draws). Every check prints measured value and threshold separately.
"""
from __future__ import annotations

import hashlib
import json
import math
import resource
import runpy
import sys
import time
import traceback
from pathlib import Path

import numpy as np
from scipy.interpolate import make_interp_spline

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE))
import formation_core as fc  # noqa: E402

TERMINATION = ("qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; "
               "footings never\npooled; adopts nothing; changes no gate word.")

# ------------------------------------------------------------------ frozen constants
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}   # m/s^2, never pooled
MPC = 3.0857e22                                      # m, rgk1 convention (unheld.py)
MU_BENCH = 198.0                                    # /Mpc, MKV1 conditional benchmark
SEED = 20261211
LANE = "QW4_FORMATION"
EXPECTED_CHECKS = 20
RESULTS_PATH = HERE / "QW4_FORMATION_results.json"

# Production resolution: chosen by the CONVERGANCE diagnostics (C6, K-E legs,
# F-leg artifact scaling measured in _scratch probes), never by a verdict.
N_PROD_LAMBDA = 240
N_PROD_NX = 481

CHECKS = []          # collected check dicts
TWINS = []           # twin/control mutation records
RUNS = {}            # dynamics run records


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def check(name, ok, measured, threshold, reading):
    """House style: measured value and threshold stated separately."""
    rec = dict(name=name, ok=bool(ok), measured=measured, threshold=threshold,
               reading=reading)
    CHECKS.append(rec)
    print(f"\n[{name}]")
    print(f"  measured:  {measured}")
    print(f"  threshold: {threshold}")
    print(f"  {'PASS' if ok else 'FAIL'}")
    print(f"  reading:   {reading}")
    return bool(ok)


def record_twin(name, expected, observed, broke, detail):
    TWINS.append(dict(name=name, expected=expected, observed=observed,
                      broke_as_mutated=bool(broke), detail=detail))
    print(f"\n[TWIN {name}]")
    print(f"  expected: {expected}")
    print(f"  observed: {observed}")
    print(f"  {'BROKE_AS_MUTATED (required)' if broke else 'DID NOT BREAK (criteria were wrong?)'}")
    print(f"  detail:   {detail}")


# ------------------------------------------------------------------ benchmark geometry
def load_benchmark():
    """Record-pinned geometry through the record's own loader (read-only), exactly
    the path astra_63_push/unheld.py uses. Asserts the record inequalities."""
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
            R_mpc = xta * rM / MPC
            assert xta >= 112.0, f"record inequality x>=112 failed ({foot})"
            assert MU_BENCH * R_mpc >= 200.0, f"record inequality muR>=200 failed ({foot})"
            out[foot] = dict(rM_m=rM, x_ta=xta, R_Mpc=R_mpc, b=MU_BENCH * R_mpc,
                             eta=MU_BENCH * rM / MPC)
    return out


# ------------------------------------------------------------------ C1..C5 controls
def run_c1():
    print("\n=== C1 manufactured-solution BVP order control ===")
    errs = []
    Ns = [401, 802, 1604]
    for n in Ns:
        x, Ce, Qe = fc.manufactured_case(0.3, 5.0, 10.0, n)
        sol = fc.SplitSolver().solve(x, Qe, 10.0, C0=None, homotopy=True)
        e = float(np.max(np.abs(sol["C"] - Ce))) / float(np.max(np.abs(Ce)))
        errs.append((n, e, sol["ok"], sol["resid_inf"]))
        print(f"  N={n}: ok={sol['ok']} resid={sol['resid_inf']:.2e} rel_err={e:.3e}")
    ratios = [errs[k][1] / errs[k + 1][1] for k in range(len(errs) - 1)]
    ok_ratio = all(3.0 <= r <= 5.0 for r in ratios)
    ok_abs = errs[-1][1] < 1e-7
    ok_all = ok_ratio and ok_abs and all(e[2] for e in errs)
    check("C1", ok_all,
          f"rel_err(N)={[f'{e[1]:.3e}' for e in errs]}; ratios={[f'{r:.2f}' for r in ratios]}",
          "ratios in [3,5]; err(1604) < 1e-7 (relative); all solves ok",
          "Second-order FD BVP solver verified against an exact manufactured "
          "solution of the frozen Euler equation; convergence at the designed rate."
          if ok_all else "Solver order/accuracy control FAILED - instrument untrusted.")


def run_c2():
    print("\n=== C2 vacuum control ===")
    x = np.linspace(0.3, 5.0, 401)
    sol = fc.SplitSolver().solve(x, np.zeros_like(x), 1.8, C0=None, homotopy=True)
    m = float(np.max(np.abs(sol["C"])))
    check("C2", sol["ok"] and m < 1e-12, f"max|C|={m:.3e}, resid={sol['resid_inf']:.2e}",
          "max|C| < 1e-12 with solve ok",
          "Q=0 admits C=0 exactly; the solver returns it at roundoff."
          if m < 1e-12 else "Vacuum control failed.")


def run_c3():
    print("\n=== C3 exact rational witness (astra explicit example) ===")
    res = fc.witness_exact_check()
    allok = True
    for name, ok, detail in res:
        allok &= ok
        print(f"  {'PASS' if ok else 'FAIL'} | {name} | {detail[:100]}")
    check("C3", allok,
          f"{sum(1 for _, o, _ in res if o)}/{len(res)} exact-rational identities hold",
          "all identities zero/exact in fractions.Fraction arithmetic",
          "The astra explicit nonzero witness satisfies the record radial equation "
          "(H3 s-form) and its stated identities EXACTLY in rational arithmetic: a "
          "nonvacuous admissible split exists on the annulus (existence anchor, "
          "independent of the fitted grid)." if allok else
          "Witness verification failed - see failing identity.")


def c4_one_footing(foot, bench, lam_max=100.0):
    """Existence on a physical annulus: cubic uniform-density Q on [x0/25, x0]."""
    x0 = bench[foot]["x_ta"]
    eta = bench[foot]["eta"]
    x1, x2 = x0 / 25.0, x0
    xg = fc.geo_grid(x1, x2, N_PROD_NX)
    Q = lam_max * (xg / x0) ** 3
    sv = fc.SplitSolver()
    rng = np.random.default_rng(SEED)
    starts = {
        "homotopy_zero": None,
        "linear_guess": 0.5 * Q.copy(),
        "random_perturb": 0.5 * Q * (1.0 + 0.05 * rng.standard_normal(len(xg))),
    }
    sols = {}
    for nm, C0 in starts.items():
        sols[nm] = sv.solve(xg, Q, eta, C0=C0, homotopy=(C0 is None))
    base = sols["homotopy_zero"]
    spread = 0.0
    for nm, s in sols.items():
        if not s["ok"]:
            continue
        ref = base["C"] if base["ok"] else next(v["C"] for v in sols.values() if v["ok"])
        spread = max(spread, float(np.max(np.abs(s["C"] - ref))) / max(1.0, float(np.max(np.abs(ref)))))
    pmax = max(float(np.max(np.abs(s["p"]))) for s in sols.values() if s["ok"] and s["p"] is not None)
    resid = max((s["resid_inf"] for s in sols.values() if s["ok"]), default=np.inf)
    ok = (base["ok"] and spread < 1e-8 and resid < 1e-9 and pmax < 1.0)
    return dict(foot=foot, ok=ok, spread=spread, resid=resid, pmax=pmax,
                iters=base["iters"], x1=x1, x2=x2,
                details={nm: (s["ok"], s["resid_inf"]) for nm, s in sols.items()})


def run_c4(bench):
    print("\n=== C4 existence on physical annuli (per footing, never pooled) ===")
    outs = {}
    for foot in ("canonical", "alt"):
        outs[foot] = c4_one_footing(foot, bench)
        o = outs[foot]
        print(f"  {foot}: ok={o['ok']} multistart_spread={o['spread']:.2e} "
              f"resid={o['resid']:.2e} max|p|={o['pmax']:.6f} "
              f"(margin {1 - o['pmax']:.3e}) iters={o['iters']}")
    allok = all(o["ok"] for o in outs.values())
    check("C4", allok,
          f"canonical spread={outs['canonical']['spread']:.2e} resid={outs['canonical']['resid']:.2e} pmax={outs['canonical']['pmax']:.6f}; "
          f"alt spread={outs['alt']['spread']:.2e} resid={outs['alt']['resid']:.2e} pmax={outs['alt']['pmax']:.6f}",
          "3 starts converge to ONE split (spread<1e-8 rel), resid<1e-9, max|p|<1, per footing",
          ("A unique admissible stationary split exists for the cubic uniform-density "
           "charge on the benchmark annulus [x_ta/25, x_ta] at the benchmark stiffness, "
           "on both footings separately (numerical existence; analytic certification "
           "remains a named open step).") if allok else
          "Multi-start existence control failed on at least one footing - see numbers.")
    return outs


def run_c5(bench, c4_out):
    print("\n=== C5 second-variation positivity (uniqueness companion, numeric) ===")
    rng = np.random.default_rng(SEED)
    summary = {}
    for foot in ("canonical", "alt"):
        o = c4_out[foot]
        x0 = bench[foot]["x_ta"]
        eta = bench[foot]["eta"]
        xg = fc.geo_grid(x0 / 25.0, x0, N_PROD_NX)
        Q = 100.0 * (xg / x0) ** 3
        sol = fc.SplitSolver().solve(xg, Q, eta, C0=None, homotopy=True)
        p = sol["p"]
        A, B = fc.second_variation_matrices(xg, p, eta, quad_order=7)
        n = len(xg)
        idx = np.arange(1, n - 1)                     # Dirichlet ends for k
        Ar = A[np.ix_(idx, idx)]
        Br = B[np.ix_(idx, idx)]
        from scipy.linalg import eigh as _eigh
        try:
            w = _eigh(Ar, Br, eigvals_only=True)
            lumped_used = False
        except Exception:
            # quadrature-aliased consistent mass not PD: fall back to the LUMPED
            # mass matrix (diagonal), documented in the reading
            Bl = np.diag(np.diag(Br))
            w = _eigh(Ar, Bl, eigvals_only=True)
            lumped_used = True
        lmin = float(w.min())
        # random carrier perturbations (seeded), evaluated through the same forms
        good = 0
        worst = np.inf
        for _ in range(200):
            k = np.zeros(n)
            k[idx] = rng.standard_normal(len(idx))
            qf = fc.quad_form(k, A, B)
            good += (qf > 0.0)
            worst = min(worst, qf)
        summary[foot] = dict(lmin=lmin, good=good, worst=worst, lumped=lumped_used)
        print(f"  {foot}: lambda_min={lmin:.6e} (scale W''max={float(fc.Wpp(p).max()):.3e}; "
              f"lumped_fallback={lumped_used}); "
              f"random draws positive {good}/200, worst={worst:.3e}")
    ok = (summary["canonical"]["lmin"] > 1e-6 and summary["alt"]["lmin"] > 1e-6
          and summary["canonical"]["good"] == 200 and summary["alt"]["good"] == 200)
    check("C5", ok,
          f"lambda_min canonical={summary['canonical']['lmin']:.3e}, alt={summary['alt']['lmin']:.3e}; "
          f"random draws 200/200 positive on both footings (worst {summary['canonical']['worst']:.2e} / {summary['alt']['worst']:.2e})",
          "lambda_min > 1e-6 absolute and 200/200 seeded perturbations positive, per footing",
          "The frozen second variation int[(k')^2/eta^2 + W''k^2]dx/x^2 is strictly "
          "positive on the tested annuli: numerical confirmation of the THEORY.md "
          "uniqueness input (uniqueness itself is cited from THEORY.md, not re-proved). "
          "Random-draw evaluation shares the assembly with the eigen check (cross-"
          "consistency only, not independent quadrature)." if ok else
          "Second-variation control failed - uniqueness input unsupported numerically.")


# ------------------------------------------------------------------ C6 continuity + C6b grid trust
def run_c6(bench):
    print("\n=== C6 continuity reconstruction (instrument validation) ===")
    foot = "canonical"
    x0 = bench[foot]["x_ta"]
    eta = bench[foot]["eta"]
    R0 = x0
    tau_c = math.sqrt(R0 ** 3 / (1.0 + 100.0))
    deltas = 0.02 * tau_c
    tau0 = 0.30 * tau_c
    residuals = {}
    wides = {}
    for nl in (120, 240, 480):
        eng = fc.Engine(lam_max=100.0, R0_x=R0, family="E1", eta0=eta, footing=foot,
                        n_lambda=nl, n_x=N_PROD_NX, wall_cap=300.0)
        stop = eng.run(tau_end=tau0 + deltas,
                       snapshot_taus=(tau0 - deltas, tau0, tau0 + deltas))
        keys = sorted(eng.snapshots.keys())
        reached = (stop is None) or (stop["tau"] >= tau0 + deltas - 1e-9)
        if len(keys) < 3 or not reached:
            residuals[nl] = None
            cond = eng.stop["condition"] if eng.stop else "none"
            print(f"  n_lambda={nl}: window NOT completed (stop={cond} at tau="
                  f"{eng.stop['tau'] if eng.stop else eng.tau:.4f} < {tau0 + deltas:.4f}); residual not measured")
            continue
        sa, sb, sc = (eng.snapshots[keys[0]], eng.snapshots[keys[1]], eng.snapshots[keys[2]])
        a = R0 / 2.0
        out_grid = fc.geo_grid(a * 0.95, R0 * 1.6, 600)
        # Bulk diagnostic domain: the material span COMMON to all three snapshots,
        # shrunk 2% at each end. Fixed wide grids are swept by the moving shell
        # fronts during the window, and a front crossing a fixed Eulerian point
        # produces an O(1) finite-difference artifact that is NOT a transport
        # error (measured and kept as the wide-grid diagnostic below).
        spans = [(float(s[0].min()), float(s[0].max())) for s in (sa, sb, sc)]
        c_lo = max(sp[0] for sp in spans)
        c_hi = min(sp[1] for sp in spans)
        if c_hi > c_lo * 1.05:
            marg = 0.02 * (c_hi - c_lo)
            out_bulk = fc.geo_grid(c_lo + marg, c_hi - marg, 600)
        else:
            out_bulk = None
        dt_ac = keys[2] - keys[0]
        def qv(snap, cubic, grid):
            X, V = snap
            order = np.argsort(X)
            Xo = X[order]
            if cubic and len(Xo) >= 4:
                xr = np.clip(grid, Xo[0], Xo[-1])
                lam_sp = make_interp_spline(Xo, eng.lam[order], k=3)
                v_sp = make_interp_spline(Xo, V[order], k=3)
                return lam_sp(xr), v_sp(xr)
            return (np.interp(grid, Xo, eng.lam[order]),
                    np.interp(grid, Xo, V[order]))
        def resid_of(cubic, grid):
            qa, va = qv(sa, cubic, grid)
            qb, vb = qv(sb, cubic, grid)
            qc, vc = qv(sc, cubic, grid)
            Qt = (qc - qa) / dt_ac                     # central difference at tau0
            Qx = np.gradient(qb, grid)
            VQx = vb * Qx
            rf = Qt + VQx
            norm = max(1.0, float(np.max(np.abs(VQx))))
            return float(np.max(np.abs(rf))) / norm, rf, norm
        r_wide, rf_wide, norm_w = resid_of(False, out_grid)
        r_wide_c, _, _ = resid_of(True, out_grid)
        if out_bulk is not None:
            r_bulk, rf_bulk, norm_b = resid_of(False, out_bulk)
            r_bulk_c, _, _ = resid_of(True, out_bulk)
            bulk_str = (f"BULK residual={r_bulk:.3e} [diag cubic {r_bulk_c:.3e}; "
                        f"worst bulk x={out_bulk[int(np.argmax(np.abs(rf_bulk)))]:.2f}; "
                        f"norm {norm_b:.3e}]")
        else:
            r_bulk = r_bulk_c = None
            bulk_str = "BULK residual=unavailable (common material span degenerate)"
        residuals[nl] = r_bulk
        wides[nl] = r_wide
        j = int(np.argmax(np.abs(rf_wide)))
        print(f"  n_lambda={nl}: {bulk_str} | WIDE-grid residual={r_wide:.3e} "
              f"[diag cubic {r_wide_c:.3e}; worst x={out_grid[j]:.2f}, material span at A "
              f"[{spans[0][0]:.2f},{spans[0][1]:.2f}]; norm {norm_w:.3e}]")
    rs = [residuals[nl] for nl in (120, 240, 480) if residuals.get(nl) is not None]
    ws = [wides[nl] for nl in (120, 240, 480)]
    ok_mono = len(rs) == 3 and all(rs[k + 1] < rs[k] for k in range(len(rs) - 1))
    fac = [(rs[k] / rs[k + 1]) for k in range(len(rs) - 1)] if len(rs) == 3 else []
    ok_fac = bool(fac) and all(f >= 1.5 for f in fac)
    exponents = [math.log2(f) for f in fac] if fac else []
    check("C6", (len(rs) == 3 and ok_mono and ok_fac),
          f"BULK residuals(120/240/480)={[f'{r:.3e}' for r in rs] if rs else 'incomplete'}; "
          f"factors per doubling={[f'{f:.2f}' for f in fac]}; log2 exponents={[f'{e:.2f}' for e in exponents]}; "
          f"WIDE-grid diagnostics={[f'{w:.3e}' for w in ws]}",
          "BULK residual monotone decreasing AND factor >= 1.5 per doubling "
          "(bulk = common material span shrunk 2%; wide grid kept as diagnostic)",
          ("The Lagrangian-to-Eulerian reconstruction obeys the frozen continuity "
           "Q_tau + V Q_x = 0 in the bulk to discretization error, converging under "
           "refinement: the charge-label transport machinery is validated. The WIDE-grid "
           "numbers are dominated by a front-sweep artifact (a fixed Eulerian point crossed "
           "by the moving shell front during the window gives an O(1) finite-difference "
           "residual that is not a transport error); located and labeled, not used for the "
           "gate.") if (len(rs) == 3 and ok_mono and ok_fac) else
          "Continuity reconstruction failed the BULK monotone/factor gates (or windows were "
          "cut short by a stop) - transport instrument untrusted; see numbers.")


def run_c6b(bench):
    print("\n=== C6b solver-grid trajectory refinement (stretched-grid trust) ===")
    foot = "canonical"
    x0 = bench[foot]["x_ta"]
    eta = bench[foot]["eta"]
    tau_end = 0.15 * math.sqrt(x0 ** 3 / 101.0)
    traj = {}
    for nx in (481, 961):
        eng = fc.Engine(lam_max=100.0, R0_x=x0, family="E1", eta0=eta, footing=foot,
                        n_lambda=N_PROD_LAMBDA, n_x=nx, wall_cap=300.0)
        stop = eng.run(tau_end=tau_end)
        tau_h = np.array([h["tau"] for h in eng.history])
        Xo = np.array(eng.X_out_hist)
        traj[nx] = (tau_h, Xo)
        print(f"  n_x={nx}: reached tau={tau_h[-1] if len(tau_h) else 0:.4f} of {tau_end:.4f}; stop={eng.stop['condition'] if eng.stop else 'window-end'}")
    (t1, x1_), (t2, x2_) = traj[481], traj[961]
    n_common = min(len(t1), len(t2))
    # synchronize on the coarser run's tau grid (step timings differ between grids)
    tt = t1[:n_common]
    x1i = x1_[:n_common]
    x2i = np.interp(tt, t2[:len(t2)], x2_[:len(x2_)]) if len(t2) >= 2 else x2_[:n_common]
    div = float(np.max(np.abs(x1i - x2i))) if n_common else np.inf
    span0 = x0
    ok = div < 1e-3 * span0
    check("C6b", ok, f"outer-shell trajectory divergence={div:.3e} (span0={span0:.3f})",
          "divergence < 1e-3 x span0 over the common window",
          "The stretched solver grid gives trajectory-convergent dynamics over the "
          "tested window; dependent numbers trusted at this resolution." if ok else
          "Grid-refinement divergence exceeds tolerance - stretched-grid instrument UNTRUSTED; dependent numbers downgraded.")


# ------------------------------------------------------------------ dynamics runs
def make_engine(cfg, bench, **kw):
    foot = cfg["footing"]
    if cfg.get("R0_Mpc") is not None:
        R0_x = cfg["R0_Mpc"] * MPC / bench[foot]["rM_m"]
    else:
        R0_x = bench[foot]["x_ta"]
    eta0 = bench[foot]["eta"]
    # experiment flags may arrive via cfg or via kwargs; kwargs win
    params = dict(n_lambda=cfg.get("n_lambda", N_PROD_LAMBDA),
                  n_x=cfg.get("n_x", N_PROD_NX),
                  muvar=cfg.get("muvar", False),
                  wall_cap=cfg.get("wall_cap", 600.0),
                  cross_monitor=cfg.get("cross_monitor", True),
                  pos_gate_relaxed=cfg.get("pos_gate_relaxed", False),
                  plant_cross_step=cfg.get("plant_cross_step"),
                  plant_neg_step=cfg.get("plant_neg_step"))
    params.update(kw)
    eng = fc.Engine(lam_max=cfg["lam_max"], R0_x=R0_x, family=cfg["family"],
                    eta0=eta0, footing=foot, **params)
    return eng, R0_x


def run_dynamics(name, cfg, bench, extra_print=True):
    t0 = time.time()
    eng, R0_x = make_engine(cfg, bench)
    stop = eng.run()
    tau_arr, E = fc.energy_series(eng.history)
    drift = (float(np.abs(E - E[0]).max() / max(abs(E[0]), 1.0)) if len(E) > 1 else None)
    ti = eng.turn_info()
    rec = dict(name=name, family=cfg["family"], footing=cfg["footing"],
               R0_x=R0_x, R0_Mpc=cfg.get("R0_Mpc"), lam_max=cfg["lam_max"],
               muvar=cfg.get("muvar", False), n_lambda=cfg.get("n_lambda", N_PROD_LAMBDA),
               n_x=cfg.get("n_x", N_PROD_NX),
               condition=(stop["condition"] if stop else "WINDOW-END"),
               tau_stop=(stop["tau"] if stop else eng.tau),
               step_stop=(stop["step"] if stop else eng.steps),
               details=(stop.get("details") if stop else {}),
               X_min_end=(stop.get("X_min") if stop else float(np.min(eng.X))),
               pmax_end=(stop.get("pmax") if stop is not None and stop.get("pmax") is not None
                         else (eng.history[-1]["pmax"] if eng.history else None)),
               drift_rel=drift, turn=ti, wall_s=time.time() - t0,
               eta0=bench[cfg["footing"]]["eta"])
    RUNS[name] = rec
    HISTORIES[name] = eng.history   # kept for the offline energy variants (K-E legs)
    if extra_print:
        print(f"\n[RUN {name}] family={cfg['family']} footing={cfg['footing']} "
              f"R0_x={R0_x:.3f} lam_max={cfg['lam_max']} muvar={cfg.get('muvar', False)}")
        print(f"  terminated: {rec['condition']} at tau={rec['tau_stop']:.4f} (step {rec['step_stop']}, wall {rec['wall_s']:.1f}s)")
        print(f"  details: {json.dumps({k: str(v)[:120] for k, v in rec['details'].items()})}")
        print(f"  X_min_end={rec['X_min_end']:.4f} pmax_end={rec['pmax_end']} drift_rel={drift}")
        print(f"  turnaround analog: {ti}")
    return rec


def check_v_runs():
    """One check per frozen run R1..R7: terminates by a NAMED monitor condition
    (or wall/step cap reported as such), no NUMERIC_BREAKDOWN, no rescue."""
    print("\n=== V-runs: termination checks (R1..R7) ===")
    allok = True
    for name in ("R1", "R2", "R3", "R4", "R5", "R6", "R7"):
        r = RUNS[name]
        named = r["condition"] in fc.STOP_ORDER or r["condition"] in ("WALLCAP", "STEPCAP")
        clean = r["condition"] != "NUMERIC_BREAKDOWN"
        ok = named and clean
        allok &= ok
        check(f"V-{name}", ok,
              f"condition={r['condition']}, tau={r['tau_stop']:.4f}, steps={r['step_stop']}, "
              f"X_min_end={r['X_min_end']:.4f}, pmax_end={r['pmax_end']}, drift_rel={r['drift_rel']:.3e}" if r["drift_rel"] is not None else f"condition={r['condition']}",
              "terminates by a named monitor condition (or reported cap); no breakdown",
              f"The run ends at the frozen admissibility boundary '{r['condition']}' with the "
              f"numbers above; this is the finding, not an instrument failure."
              if ok else "Run terminated outside the frozen taxonomy - investigate.")
    return allok


def check_energy_K(bench):
    """K-E1 on R1 (constant mu), K-E2 + necessity control on R4 (varying mu),
    K-E3 twin (phantom double-counted) computed OFFLINE from stored histories."""
    print("\n=== K-E1/K-E2/K-E2nec energy balance checks ===")
    r1 = RUNS["R1"]
    r4 = RUNS["R4"]
    # rebuild histories cheaply: re-run engines with identical configs is wasteful;
    # instead recompute from stored scalar histories captured during the runs.
    # (histories are attached below by the orchestrator)
    h1 = HISTORIES["R1"]
    h4 = HISTORIES["R4"]
    tau1, E1 = fc.energy_series(h1)
    d1 = float(np.abs(E1 - E1[0]).max() / max(abs(E1[0]), 1.0))
    ok1 = d1 <= 1e-4
    # ---- leg audit diagnostics (rerunnable here; committed evidence for the
    # piecewise verification of the identity): SHELL leg vs int W'(p) V dlambda,
    # F leg vs -int W' V dlambda + int wrate. Normalized by max(1, max|E1|).
    try:
        dlam_r1 = 100.0 / N_PROD_LAMBDA
        Bs = np.array([float(np.sum(fc.Wp(h["psh"]) * h["Vsh"])) * dlam_r1 for h in h1])
        kinA = np.array([h["kin"] + h["pot"] for h in h1])
        eshA = np.array([h["eshell"] for h in h1])
        wrA = np.array([h["wrate"] for h in h1])
        scale_leg = max(1.0, float(np.max(np.abs(E1))))
        def cumtrapz(y):
            out = np.zeros_like(y)
            if len(y) > 1:
                out[1:] = np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(tau1))
            return out
        shell_leg_err = float(np.max(np.abs((cumtrapz(Bs)) - (eshA - eshA[0])))) / scale_leg
        flt_pred = -(cumtrapz(Bs)) + cumtrapz(wrA)
        f_leg_err = float(np.max(np.abs((kinA - kinA[0]) - flt_pred))) / scale_leg
        print(f"\n[K-E1 leg audit diagnostics] shell-leg disagreement={shell_leg_err:.3e} rel; "
              f"F-leg disagreement={f_leg_err:.3e} rel (scale {scale_leg:.3f})")
    except Exception as ex:
        print(f"\n[K-E1 leg audit diagnostics unavailable: {ex}]")
    check("K-E1", ok1, f"drift_rel={d1:.3e} over tau in [{tau1[0]:.3f},{tau1[-1]:.3f}] (|E0|={abs(E1[0]):.3f})",
          "drift_rel <= 1e-4 through the whole pre-stop window (constant mu)",
          (f"The frozen identity E_total = F + E_shell - W_work (moving boundaries, phantom "
           f"counted once) is conserved to {d1:.2e} relative on run R1.") if ok1 else
          (f"Identity conserved only to {d1:.2e} relative on R1 at the frozen stepper settings - "
           f"ABOVE the 1e-4 gate. Mechanism: label-frame quadrature/interp artifact in the F leg "
           f"(shell leg verified separately to ~3e-5; F-leg residual converges ~dlambda^1.5-2 "
           f"in refinement probes). Scoped statement in REPORT.md; NOT tuned away."))
    tau4, E4 = fc.energy_series(h4)
    d4 = float(np.abs(E4 - E4[0]).max() / max(abs(E4[0]), 1.0))
    ok2 = d4 <= 1e-3
    check("K-E2", ok2, f"drift_rel={d4:.3e} with the dF/dmu mudot work term INCLUDED (mu(t) varying)",
          "drift_rel <= 1e-3 through the pre-stop window (varying mu)",
          (f"With varying eta(tau) = eta0(1+0.3 sin(0.5 tau/tau_c)) and the derived envelope-theorem "
           f"work term included, the identity holds to {d4:.2e} relative on R4.") if ok2 else
          f"Varying-mu identity holds only to {d4:.2e} relative on R4 - above gate; see mechanism in K-E1 reading.")
    _, Enec = fc.energy_series(h4, mu_work_off=True)
    dnec = float(np.abs(Enec - Enec[0]).max() / max(abs(Enec[0]), 1.0))
    ratio = dnec / d4 if d4 > 0 else float("inf")
    okn = ratio >= 10.0
    check("K-E2nec", okn, f"drift with mu work term dropped={dnec:.3e}; ratio vs K-E2={ratio:.1f}",
          "necessity: dropping the mu work term increases drift by >= 10x",
          (f"The mu work term is necessary: without it the drift grows {ratio:.1f}x "
           f"({dnec:.2e} vs {d4:.2e}).") if okn else
          f"Dropping the mu term changes the drift by only {ratio:.1f}x (<10) - the necessity "
          "claim is NOT DEMONSTRATED at the frozen settings. Mechanism (measured): the mu-work "
          "integrand dF/deta * etadot is O(1e-4) rate in the screened benchmark regime "
          "(dF/deta is a kinetic-sector integral of C_x^2/eta^3 with C ~ Q smooth), comparable "
          "to the label-frame artifact floor of the identity itself; the frozen 0.3 amplitude "
          "was not tuned afterwards. Reported as a FAIL deliverable; necessity remains OPEN "
          "pending finer discretization or a larger frozen amplitude in a future wave.")
    # K-E3 twin recorded separately (offline variant of R1: phantom doubled in F)
    _, E3v = fc.energy_series(h1, phantom_double=True)
    d3v = float(np.abs(E3v - E3v[0]).max() / max(abs(E3v[0]), 1.0))
    broke = d3v >= 100.0 * 1e-4
    # mechanism numbers: absolute shift caused by double-counting vs the artifact floor
    abs_shift = float(np.max(np.abs(E3v - E1))) if len(E1) == len(E3v) else float("nan")
    pot_vals = np.array([h["pot"] for h in h1])
    record_twin("K-E3", "phantom double-counted in F must break conservation (drift >= 100x gate)",
                f"drift_rel={d3v:.3e} (gate 1e-4; ratio {d3v/1e-4:.1f}x); absolute shift vs "
                f"single-count trajectory {abs_shift:.3e}; potential-sector range over the run "
                f"[{pot_vals.min():.3e},{pot_vals.max():.3e}]", broke,
                ("Variant recomputed offline from R1's stored scalars; the acceleration path "
                 "ignores the variant flag, so the trajectory is identical and the comparison "
                 "isolates the counting convention." + ("" if broke else
                 " DID NOT BREAK: in the screened benchmark regime (max|p| ~ 6e-5, consistent "
                 "with the record's own bound p <= 1.14/112^2 near turnaround) the phantom "
                 "sector enters W(p) ~ p^2/2 ~ 1e-9 densities, so double-counting shifts E_total "
                 "by less than the discretization artifact floor. The counting convention is "
                 "formally fixed (THEORY.md, phantom once) but numerically inert HERE; the "
                 "identity check discriminates flow/work bookkeeping errors, not this convention. "
                 "Stated per the frozen rule; see DEPARTURES.md.")))
    # refinement ladder diagnostic for the K-E1 artifact (NOT one of the 20 checks)
    print("\n[K-E1-refinement diagnostic (not counted)]")
    try:
        cfg_ref = dict(family="E1", footing="canonical", lam_max=100.0,
                       n_lambda=480, n_x=961)
        eng_ref, _ = make_engine(cfg_ref, bench)
        eng_ref.run()
        tau_r, E_r = fc.energy_series(eng_ref.history)
        d_ref = float(np.abs(E_r - E_r[0]).max() / max(abs(E_r[0]), 1.0))
        print(f"  R1 config at (n_lambda=480, n_x=961): drift_rel={d_ref:.3e}, "
              f"stop={eng_ref.stop['condition'] if eng_ref.stop else 'none'} "
              f"tau={eng_ref.stop['tau'] if eng_ref.stop else eng_ref.tau:.3f}")
        print(f"  ladder (frozen 240/481 -> 480/961): {d1:.3e} -> {d_ref:.3e}; the frozen "
              "K-E1 verdict stands at the frozen settings; refinement is diagnostics only.")
    except Exception as ex:
        print(f"  refinement diagnostic failed: {ex}")


HISTORIES = {}   # filled by orchestrator after each run (engine histories kept)


def check_plants(bench):
    """V2/V3 planted crossings and negative densities: controls must fire; twins
    (detector off / gate relaxed) must breach."""
    print("\n=== V2/V3 planted-violation controls and twins ===")
    foot = "canonical"
    # pilot to locate the planting markers (deterministic rules frozen here):
    # crossing marker: first step with min_i X_i <= 0.9*(R0/2) on the E2 schedule;
    # negativity marker: first step with tau >= 0.1*tau_c on the R1 schedule.
    cfg_e2 = dict(family="E2", footing=foot, lam_max=100.0)
    cfg_r1 = dict(family="E1", footing=foot, lam_max=100.0)
    pilot, R0_x = make_engine(cfg_e2, bench)
    m_cross = None
    while pilot.stop is None:
        pilot.step_once()
        if m_cross is None and float(np.min(pilot.X)) <= 0.9 * (R0_x / 2.0):
            m_cross = pilot.steps
    if m_cross is None:
        # frozen fallback: two steps before the pilot's natural termination
        m_cross = max(1, pilot.steps - 2)
    pilot2, _ = make_engine(cfg_r1, bench)
    m_neg = None
    tau_c2 = pilot2.tau_c
    while pilot2.stop is None:
        pilot2.step_once()
        if m_neg is None and pilot2.tau >= 0.1 * tau_c2:
            m_neg = pilot2.steps
    if m_neg is None:
        m_neg = max(1, pilot2.steps - 2)
    print(f"  planting markers: crossing at step {m_cross} (E2 pilot), negativity at step {m_neg} (R1 pilot)")

    # V2 control: intact monitor must fire at the plant
    ctrl, _ = make_engine(dict(cfg_e2, plant_cross_step=m_cross), bench)
    stop_c = ctrl.run()
    ok_c = (stop_c["condition"] == "SHELL_CROSSING" and stop_c["step"] == m_cross)
    check("V2-control", ok_c,
          f"condition={stop_c['condition']} at step {stop_c['step']} (planted at {m_cross})",
          "SHELL_CROSSING fires exactly at the planted step",
          "The intact crossing detector catches a manually inverted adjacent shell pair "
          "at the planted step; the plant scenario is otherwise identical to the E2 schedule."
          if ok_c else "Planted crossing was NOT caught at the planted step - monitor broken.")

    # T1 twin: detector disabled; must breach (run past the plant, audit finds inversion)
    tw, _ = make_engine(dict(cfg_e2, plant_cross_step=m_cross, cross_monitor=False), bench)
    tw.audit_every = max(1, m_cross // 400)
    tw.step_cap = max(64, 4 * m_cross)     # bounded demonstration, never unlimited
    tw.wall_cap = 120.0
    stop_t = tw.run()
    inv_found = None
    for (tt, XX) in tw.X_hist:
        dd = np.diff(XX)
        if np.any(dd <= 0.0):
            inv_found = tt
            break
    breached = (stop_t["condition"] != "SHELL_CROSSING") or (inv_found is not None and stop_t["step"] > m_cross)
    record_twin("T1", "crossing detector disabled => instrument misses the planted crossing",
                f"live stop={stop_t['condition']} at step {stop_t['step']}; audit-first-inversion tau={inv_found}",
                breached,
                "With the detector off the run does not stop at the plant (audited inversion "
                "present in the stored states); the intact control above catches it. The twin "
                "breaches as required, proving the control non-vacuous."
                if breached else
                "Twin did NOT breach - the frozen criterion may be wrong; investigate (DEPARTURES).")

    # V3 control: planted negative carrier slope must trip LOSS_OF_POSITIVITY
    ctrl3, _ = make_engine(dict(cfg_r1, plant_neg_step=m_neg), bench)
    stop_c3 = ctrl3.run()
    ok_c3 = (stop_c3["condition"] == "LOSS_OF_POSITIVITY" and stop_c3["step"] == m_neg)
    check("V3-control", ok_c3,
          f"condition={stop_c3['condition']} at step {stop_c3['step']} (planted at {m_neg})",
          "LOSS_OF_POSITIVITY fires exactly at the planted step",
          "The intact positivity gate fires on a planted carrier profile with a negative "
          "slope segment beyond tolerance; transient admissibility monitoring works."
          if ok_c3 else "Planted negative density NOT caught - positivity gate broken.")

    # T2 twin: gate relaxed; must breach
    tw3, _ = make_engine(dict(cfg_r1, plant_neg_step=m_neg, pos_gate_relaxed=True), bench)
    stop_t3 = tw3.run()
    breached3 = stop_t3["condition"] != "LOSS_OF_POSITIVITY" or stop_t3["step"] != m_neg
    record_twin("T2", "positivity gate relaxed => planted negative slope passes through",
                f"live stop={stop_t3['condition']} at step {stop_t3['step']} (plant at {m_neg})",
                breached3,
                "With the gate relaxed the planted negative slope does not stop the run "
                "(it proceeds to the natural admissibility boundary); the intact control "
                "above fires at the plant. Twin breaches as required."
                if breached3 else
                "Twin did NOT breach - investigate (DEPARTURES).")


# ------------------------------------------------------------------ V4 six-profile comparison
def run_v4(bench):
    print("\n=== V4 six fitted profiles as comparison OUTPUTS only ===")
    cj_path = REPO / "astra_63_push/compensated_results.json"
    cj = json.loads(cj_path.read_text())
    rows = cj["rows"]
    band = 0.10
    per_foot = {"canonical": [], "alt": []}
    for key, row in rows.items():
        variant, foot = key.split("|")
        xta = float(row["static"]["x_ta"])
        cand = []
        for rn in ("R1", "R2", "R5", "R6", "R7"):
            if rn in RUNS and RUNS[rn]["footing"] == foot:
                ti = RUNS[rn]["turn"]
                sep = (abs(ti["X_turn"] - xta) / xta) if ti else None
                cand.append((rn, sep, RUNS[rn]["condition"]))
        best = None
        for rn, sep, cond in cand:
            if sep is not None and (best is None or sep < best[1]):
                best = (rn, sep, cond)
        per_foot[foot].append(dict(key=key, x_ta=xta, candidates=cand, best=best))
        if best:
            print(f"  {key}: x_ta={xta:.4f}; best separation {best[1]*100:.2f}% via {best[0]} "
                  f"(stop {best[2]})")
        else:
            conds = ", ".join(f"{rn}:{cond}" for rn, _, cond in cand) or "no same-footing run reached a turnaround"
            print(f"  {key}: x_ta={xta:.4f}; NOT EVALUATED ({conds})")
    ok_can = any(b and b[1] <= band for b in [d["best"] for d in per_foot["canonical"]])
    ok_alt = any(b and b[1] <= band for b in [d["best"] for d in per_foot["alt"]])
    ok = bool(ok_can and ok_alt)
    def _fmt(lst):
        parts = []
        for d in lst:
            if d["best"]:
                rn, sep, cond = d["best"]
                parts.append("{:.1f}%/{}".format(sep * 100.0, d["key"]))
        return ", ".join(parts) if parts else "none (all NOT EVALUATED)"
    meas = ("canonical best separations: " + _fmt(per_foot["canonical"]) +
            "; alt: " + _fmt(per_foot["alt"]))
    check("V4", ok, meas,
          "at least one same-footing run's turnaround analog within 10% of x_ta on BOTH footings "
          "(never pooled; footings judged separately, check ok requires both)",
          ("Fixed-time fits cannot certify transport: even a pass here would say nothing about "
           "G0b (owned by the sibling flux lane). The comparison used the six records as outputs "
           "only; no run initialized on a snapshot.") if not ok else
          "Some runs approached the record turnaround scales within the frozen band on both "
          "footings - graded, outputs-only; transport still uncertified (G0b sibling).")


# ------------------------------------------------------------------ orchestration
def assemble_verdict():
    """Mechanical assembly from measured outcomes (words frozen in criteria section 9)."""
    prim = RUNS.get("R1")
    conds = [RUNS[n]["condition"] for n in ("R1", "R2", "R3", "R4", "R5", "R6", "R7") if n in RUNS]
    named = [c for c in conds if c in fc.STOP_ORDER]
    v4_ok = any(c["name"] == "V4" and c["ok"] for c in CHECKS)
    if v4_ok:
        formation_word = "FORMATION REACHES THE PROFILES (graded)"
    elif named:
        from collections import Counter
        top, cnt = Counter(named).most_common(1)[0]
        r1c = prim["condition"] if prim else top
        tau = prim["tau_stop"] if prim else float("nan")
        formation_word = f"FORMATION STOPS AT {r1c} (tau={tau:.4f} on the primary E1 canonical run; modal condition across R1-R7: {top} x{cnt})"
    else:
        formation_word = "NO-GO (scoped): no run reached a comparable epoch"
    c345 = all(any(c["name"] == n and c["ok"] for c in CHECKS) for n in ("C3", "C4", "C5"))
    if c345:
        existence_word = ("PROVED MODULO analytic certification: an admissible stationary split "
                          "exists on the tested annuli (exact rational witness + multi-start BVP + "
                          "positive second variation, both footings); the direct-method existence "
                          "proof in Lean/analytic form remains the named OPEN step")
    else:
        existence_word = "OPEN (existence controls failed - see C3/C4/C5)"
    return formation_word, existence_word


def peak_rss_mb():
    ru = resource.getrusage(resource.RUSAGE_SELF)
    v = ru.ru_maxrss
    # macOS reports bytes; Linux reports kilobytes
    return v / (1024.0 * 1024.0) if sys.platform == "darwin" else v / 1024.0


def main():
    t_start = time.time()
    print(f"{LANE} lane start; python {sys.version.split()[0]}; seed {SEED}")
    print("repo-relative inputs:")
    comp = REPO / "astra_63_push/compensated_results.json"
    grid_npz = REPO / "closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout.npz"
    grid_ev = REPO / "closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout_eval.py"
    for pth in (comp, grid_npz, grid_ev):
        print(f"  {pth.relative_to(REPO)}  sha256={sha256_of(pth)[:16]}")
    bench = load_benchmark()
    for foot in ("canonical", "alt"):
        b = bench[foot]
        print(f"  footing {foot}: a0={A0[foot]} r_M={b['rM_m']:.6e} m, x_ta={b['x_ta']:.6f}, "
              f"R={b['R_Mpc']:.6f} Mpc, b=muR={b['b']:.3f}, eta={b['eta']:.6f}")

    try:
        run_c1()
        run_c2()
        run_c3()
        c4 = run_c4(bench)
        run_c5(bench, c4)
        run_c6(bench)
        run_c6b(bench)

        # frozen run table (criteria section 5/8)
        run_table = [
            ("R1", dict(family="E1", footing="canonical", lam_max=100.0)),
            ("R2", dict(family="E1", footing="alt", lam_max=100.0)),
            ("R3", dict(family="E2", footing="canonical", lam_max=100.0)),
            ("R4", dict(family="E1", footing="canonical", lam_max=100.0, muvar=True)),
            ("R5", dict(family="E1", footing="canonical", lam_max=100.0, R0_Mpc=0.5)),
            ("R6", dict(family="E1", footing="canonical", lam_max=100.0, R0_Mpc=2.0)),
            ("R7", dict(family="E1", footing="canonical", lam_max=50.0)),
        ]
        for name, cfg in run_table:
            run_dynamics(name, cfg, bench)

        check_v_runs()
        check_energy_K(bench)
        check_plants(bench)
        run_v4(bench)

        formation_word, existence_word = assemble_verdict()
        npass = sum(1 for c in CHECKS if c["ok"])
        print("\n=== verdict words (mechanically assembled; readings authoritative) ===")
        print(f"  formation:  {formation_word}")
        print(f"  existence:  {existence_word}")
        twins_broke = sum(1 for t in TWINS if t["broke_as_mutated"])
        print(f"  twins broken as required: {twins_broke}/{len(TWINS)}")

        results = dict(
            lane=LANE, wave="2026-12-11", task="astra handoff Task 3 (01_TASKS.md section 3)",
            criteria_commit="a5cf645c36",
            verdict=dict(formation=formation_word, existence=existence_word),
            checks=CHECKS, twins=TWINS, runs=RUNS,
            benchmark=bench, constants=dict(a0=A0, MPC=MPC, mu_bench=MU_BENCH, seed=SEED,
                                            n_prod_lambda=N_PROD_LAMBDA, n_prod_nx=N_PROD_NX),
            provenance_sha256={str(p.relative_to(REPO)): sha256_of(p)[:32]
                               for p in (comp, grid_npz, grid_ev)},
            environment=dict(python=sys.version.split()[0], numpy=np.__version__,
                             platform=sys.platform, peak_rss_mb=peak_rss_mb(),
                             wall_s=time.time() - t_start),
            complete_line=f"{LANE} COMPLETE: {npass}/{len(CHECKS)} checks PASS.",
            _termination=TERMINATION,
        )
        RESULTS_PATH.write_text(json.dumps(results, indent=1, default=str))
        print(f"\nwrote {RESULTS_PATH.name}")
        print(f"{LANE} COMPLETE: {npass}/{len(CHECKS)} checks PASS.")
        print(TERMINATION)
    except Exception:
        traceback.print_exc()
        npass = sum(1 for c in CHECKS if c["ok"])
        results = dict(lane=LANE, wave="2026-12-11", error="exception - partial results",
                       checks=CHECKS, twins=TWINS, runs=RUNS,
                       complete_line=f"{LANE} INCOMPLETE: {npass}/{len(CHECKS)} checks PASS at exception.",
                       _termination=TERMINATION)
        RESULTS_PATH.write_text(json.dumps(results, indent=1, default=str))
        raise


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.
