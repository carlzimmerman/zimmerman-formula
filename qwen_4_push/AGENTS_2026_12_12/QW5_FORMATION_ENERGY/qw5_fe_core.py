"""QW5_FORMATION_ENERGY core: read-only frozen engine + the action-level comoving energy
and the conservative shell-merging continuation.

Lane qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_ENERGY. Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

The QW4_FORMATION core is imported READ-ONLY from the sibling lane folder with bytecode
writing disabled (anchor checks in every section script). Nothing in that folder is
edited by this lane.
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
CONT_DIR = REPO / "qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT"
sys.path.insert(0, str(FROZEN_DIR))
import formation_core as fc  # noqa: E402

SCRATCH = HERE / "_scratch"
SCRATCH.mkdir(exist_ok=True)

TERMINATION = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never\n"
               "pooled; adopts nothing; changes no gate word.")

ANCHORS = (FROZEN_DIR / "formation_core.py", FROZEN_DIR / "qw4_formation.py",
           FROZEN_DIR / "FROZEN_CRITERIA.md", CONT_DIR / "qw5_continuations.out")


def sha256_of(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def anchor_pair() -> dict:
    return {p.name: sha256_of(p) for p in ANCHORS}


def print_anchors(tag: str, before: dict, after: dict) -> bool:
    ok = before == after
    print(f"[A0 anchor {tag}] read-only sources unchanged: {ok}")
    for n in before:
        print(f"    {n} sha256={before[n][:16]} -> {after[n][:16]}")
    return ok


def load_benchmark() -> dict:
    """Record-pinned geometry through the record's own loader (read-only), exactly the
    path astra_63_push/unheld.py, QW4_FORMATION and QW5_FORMATION_CONT use."""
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


# ---------------------------------------------------------------- charge representations
def cic_charges(xg, X, c):
    """Cloud-in-cell deposit of the per-shell charges c at positions X onto the grid xg,
    and the cumulative (enclosed) charge on the grid. Exact charge conservation:
    Q[-1] = sum(c).  This is the PIC representation of Q_tot(x) = sum_{X_i<=x} c_i used by
    the frozen continuation lane (QW5_FORMATION_CONT D8); this lane re-implements it so
    the merge-off arm is an independent reproduction of that lane's published numbers."""
    dep = np.zeros(len(xg))
    j = np.searchsorted(xg, X, side="right") - 1
    j = np.clip(j, 0, len(xg) - 2)
    frac = (X - xg[j]) / (xg[j + 1] - xg[j])
    np.add.at(dep, j, c * (1.0 - frac))
    np.add.at(dep, j + 1, c * frac)
    return np.cumsum(dep), dep


def tophat_enclosed(xg, X, c, h):
    """Exact top-hat smoothing of the enclosed charge: Q_h(x) = sum_i c_i T((x-X_i)/h)
    with T the integrated top-hat (0 below -h/2, linear inside, 1 above +h/2).  h -> 0
    recovers the rank sum; h > 0 is the declared smoothing-length arm."""
    z = (np.asarray(xg)[:, None] - np.asarray(X)[None, :]) / float(h)
    T = np.clip(z + 0.5, 0.0, 1.0)
    return T @ np.asarray(c, dtype=float)


def enclosed_rank(X, c):
    """Exact self-inclusive enclosed charge at each shell, in the label (array) order."""
    X = np.asarray(X, dtype=float)
    c = np.asarray(c, dtype=float)
    order = np.argsort(X, kind="stable")
    cs = c[order]
    lam_s = np.cumsum(cs)
    lams = np.empty_like(lam_s)
    lams[order] = lam_s
    return lams, order


def trapezoid_weights(lam):
    """Label-measure cell weights for nodes at the cell right edges lam_i = sum_{j<=i}c_j
    (IDENTICAL to the cell rule w_i = c_i; verified in A1c)."""
    lam = np.asarray(lam, dtype=float)
    left = np.concatenate([[0.0], lam[:-1]])
    right = np.concatenate([lam[1:], [lam[-1] + (lam[-1] - lam[-2])]])
    return 0.5 * (right - left)


def jacobian_labels(Xs, lams):
    """dX/dlambda at the label nodes (non-uniform second order interior, one-sided ends)."""
    Xs = np.asarray(Xs, dtype=float)
    lams = np.asarray(lams, dtype=float)
    n = len(Xs)
    Xl = np.empty(n)
    if n >= 3:
        Xl[1:-1] = (Xs[2:] - Xs[:-2]) / (lams[2:] - lams[:-2])
        Xl[0] = (Xs[1] - Xs[0]) / max(lams[1] - lams[0], 1e-300)
        Xl[-1] = (Xs[-1] - Xs[-2]) / max(lams[-1] - lams[-2], 1e-300)
    else:
        Xl[:] = (Xs[-1] - Xs[0]) / max(lams[-1] - lams[0], 1e-300)
    return np.maximum(Xl, 1e-300)


def potential_refined(Xs, cs, M=8):
    """CONVERGED label quadrature of int (1+lambda)/X dlambda: each label cell is split
    into M sub-cells with X linear in lambda inside the cell.  M -> infinity is the
    continuum action's potential; used to measure the order of the two cell rules
    (right-endpoint = first order, midpoint = second order; A1d)."""
    Xs = np.asarray(Xs, dtype=float)
    cs = np.asarray(cs, dtype=float)
    lam = np.cumsum(cs)
    tot = 0.0
    t = np.arange(M)
    s = (t + 0.5) / M                       # sub-cell midpoint positions in [0,1]
    w = 1.0 / M
    for i in range(len(Xs)):
        lo = lam[i] - cs[i]
        X_lo = Xs[i] - (Xs[i] - Xs[i - 1]) if i > 0 else Xs[i]
        sub = lo + s * cs[i]
        Xsub = X_lo + s * (Xs[i] - X_lo)
        tot += float(np.sum((1.0 + sub) / np.maximum(Xsub, 1e-300) * w * cs[i]))
    return tot


# ---------------------------------------------------------------- the energy engine
class EnergyEngine(fc.Engine):
    """Frozen charge-label engine, dynamics exactly the multi-stream rule of
    QW5_FORMATION_CONT T2(i) (Q_tot = sum over streams, a(x) position-only), plus:

      * per-shell charges c_i (equal to d_lambda until a merge; unequal after),
      * the ACTION-LEVEL COMOVING ENERGY: quadrature nodes at the labels, cell weight
        c_i, Jacobian X'(tau,lambda) (section 3a of FROZEN_CRITERIA),
      * a conservative merge (charge, momentum exact; energy exact by position solve or
        booked in an internal reservoir) and a smoothing-length arm,
      * the signed-delivery ledger at a fixed accounting surface.

    With delta_merge = 0 and smooth_h = 0 the acceleration path is the frozen multi-stream
    rule; that configuration is the null control (S3) which must reproduce the published
    QW5_FORMATION_CONT numbers.
    """

    def __init__(self, *a, delta_merge=0.0, merge_scheme="book", smooth_h=0.0,
                 x_surface=None, merge_tau_on=0.0, merge_tau_off=None,
                 wrate_mode="rank", force="cic", merge_gate="closing", **k):
        self.delta_merge = float(delta_merge)
        self.merge_scheme = str(merge_scheme)
        self.smooth_h = float(smooth_h)
        self.x_surface = None if x_surface is None else float(x_surface)
        self.merge_tau_on = float(merge_tau_on)
        self.merge_tau_off = None if merge_tau_off is None else float(merge_tau_off)
        self.wrate_mode = str(wrate_mode)
        self.force = str(force)   # 'rank' (the frozen system's own Q_tot) or 'cic' (instrument)
        self.merge_gate = str(merge_gate)   # 'sep' (frozen form) or 'closing' (D-declared)
        self.tau_end = k.pop("tau_end", None) if "tau_end" in k else None
        super().__init__(*a, **k)

    # -- state ---------------------------------------------------------------
    def reset(self):
        n = int(self.NL)
        dlam = self.lam_max / n
        self.c = np.full(n, dlam)
        self.n_merges = 0
        self.merges = []
        self.E_int = 0.0
        self.E_int_abs = 0.0
        self.E_int_right = 0.0
        self.n_cross_events = 0
        self.crossings = []
        self.ledger = []
        self.post_cross_field = None
        self.post_merge_field = None
        self.post_merge_tau = None
        self.first_merge_tau = None
        self.merge_dF = 0.0
        self._F_pending = None
        self._pending_x = (0.0, 0.0, 0, 0)
        super().reset()
        self.lam = np.cumsum(self.c)
        self.Q0 = float(np.sum(self.c))
        self.P0 = float(np.sum(self.c * self.V))
        if self.x_surface is not None:
            Qs = float(np.sum(self.c[self.X <= self.x_surface]))
            self.ledger.append(dict(tau=0.0, Qs=Qs, n_out=0, n_in=0, dQ_count=0.0,
                                    dQ_exact=0.0, resid=0.0, step=0,
                                    n_out_charge=0.0, n_in_charge=0.0))

    # -- energy assembly ------------------------------------------------------
    def _energies(self, xg, Qcic, C, Cx_nodes, p, Xs, cs, Vs, lams, eta):
        """The frozen energy definitions of FROZEN_CRITERIA section 3a on one state.
        Xs/cs/Vs/lams are in ascending-position order; electromagnetism-free units."""
        from scipy.interpolate import make_interp_spline

        def to_shells(nodes):
            if len(nodes) >= 4:
                try:
                    return make_interp_spline(xg, nodes, k=3)(Xs)
                except Exception:
                    pass
            return np.interp(Xs, xg, nodes)

        Cs = to_shells(C)
        Cxs = to_shells(Cx_nodes)
        ps = np.interp(Xs, xg, p)
        f_shell = Cxs ** 2 / (2.0 * eta * eta * Xs ** 2) + Xs ** 2 * fc.W(ps)
        n = len(Xs)
        Xl = np.empty(n)
        Xl[1:-1] = (Xs[2:] - Xs[:-2]) / (lams[2:] - lams[:-2])
        Xl[0] = (Xs[1] - Xs[0]) / max(lams[1] - lams[0], 1e-300)
        Xl[-1] = (Xs[-1] - Xs[-2]) / max(lams[-1] - lams[-2], 1e-300)
        w_cell = np.asarray(cs, dtype=float)              # the action's cell rule
        xmid = np.concatenate([[Xs[0]], 0.5 * (Xs[1:] + Xs[:-1])])   # cell midpoints
        w_tz = trapezoid_weights(lams)                    # variant (endpoint-halved)
        lam_cic_s = np.interp(Xs, xg, Qcic)
        w_g = np.gradient(xg)
        F_eul = float(np.sum(Cx_nodes ** 2 / (2.0 * eta * eta * xg ** 2) * w_g)
                      + np.sum(xg ** 2 * fc.W(p) * w_g))
        out = dict(
            F_com_cell=float(np.sum(Xl * f_shell * w_cell)),
            F_com_tz=float(np.sum(Xl * f_shell * w_tz)),
            F_eul=F_eul,
            potE_cell_rank=float(np.sum((1.0 + lams) / Xs * w_cell)),
            potE_cell_mid=float(np.sum((1.0 + lams - 0.5 * w_cell) / xmid * w_cell)),
            potE_cell_cic=float(np.sum((1.0 + lam_cic_s) / Xs * w_cell)),
            potE_tz_rank=float(np.sum((1.0 + lams) / Xs * w_tz)),
            Xl_min=float(np.min(Xl)), Xl_max=float(np.max(Xl)),
            f_edge_in=float(f_shell[0]), f_edge_out=float(f_shell[-1]),
            qs_edge_in=float(lams[0]))
        return out

    def _accel_state(self):
        X, V, c = self.X, self.V, self.c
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
                                       X=float(X[k]), pair=int(k),
                                       dV=float(V[k + 1] - V[k])))
            if self.post_cross_field is None:
                pass
        xmin = float(np.min(X))
        if xmin < 0.05:
            fired["CENTRAL_FOCUSING"] = f"X_min={xmin:.6f} < 0.05"
        if fired:
            self._stop(fired)
            return
        lams, order = enclosed_rank(X, c)
        Xs, cs, Vs = X[order], c[order], V[order]
        lam_s = lams[order]
        x1, x2 = float(Xs[0]), float(Xs[-1])
        xg = fc.geo_grid(max(x1, 1e-8), x2, self.NX)
        if self.force == "rank":
            # the frozen system's own enclosed charge Q_tot(x) = sum_{X_i<=x} c_i:
            # exact step function on the solver grid (no deposit, no smoothing)
            idx = np.searchsorted(Xs, xg, side="right")
            cs_prefix = np.concatenate([[0.0], np.cumsum(cs)])
            Q = cs_prefix[idx]
            Qsh = lam_s.copy()
        elif self.force == "smooth" or self.smooth_h > 0.0:
            Q = tophat_enclosed(xg, X, c, self.smooth_h)
            Qsh = np.interp(X, xg, Q)
        else:
            Q, _dep = cic_charges(xg, X, c)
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
        psh = np.interp(X, xg, p)
        acc = -(1.0 + Qsh) / X ** 2 + fc.Wp(psh)
        fdg = fc.GridFD(xg)
        Cx_nodes = fdg.d1_full(C)
        en = self._energies(xg, Q, C, Cx_nodes, p, Xs, cs, Vs, lam_s, eta)
        if self._F_pending is not None:
            self.merge_dF += float(en["F_com_cell"] - self._F_pending)
            self._F_pending = None
        jac = np.diff(Xs) / np.maximum(cs[1:], 1e-300)
        self.field = dict(xg=xg, Q=Q, C=C, p=p, eta=eta, psh=psh.copy(), Qsh=Qsh.copy(),
                          cslope_min=cslope, pmax=pmax, resid=sol["resid_inf"],
                          iters=sol["iters"], i_min=int(np.argmin(X)),
                          i_max=int(np.argmax(X)), jac_min=float(np.min(jac)),
                          n_shells=int(len(X)), **en)
        self.C_warm = C
        self.x_grid_warm = xg
        self.a_next = acc
        if self.post_cross_field is None and len(self.crossings):
            self.post_cross_field = dict(self.field)
        if self.post_merge_field is None and self.n_merges > 0:
            self.post_merge_field = dict(self.field)
            self.post_merge_tau = float(self.tau)

    # -- the conservative merge ---------------------------------------------
    def _shell_energy(self, Xs, cs, Vs):
        """Frozen right-endpoint label quadrature: sum c (V^2/2 - (1+lambda)/X), lambda
        self-inclusive (the record's own convention; first order in the label measure)."""
        lam = np.cumsum(cs)
        return float(np.sum((0.5 * Vs ** 2 - (1.0 + lam) / Xs) * cs))

    def _shell_energy_mid(self, Xs, cs, Vs):
        """MIDPOINT label quadrature (second order in the label measure and the one that is
        merge-covariant to O(c^2)): sum c (V^2/2 - (1 + lambda - c/2)/X).  Derived in
        qw5_fe_action.py (A1d/A3); the merge book uses this functional."""
        lam = np.cumsum(cs)
        xmid = np.concatenate([[Xs[0]], 0.5 * (Xs[1:] + Xs[:-1])])
        return float(np.sum((0.5 * Vs ** 2 - (1.0 + lam - 0.5 * cs) / xmid) * cs))

    def _F_com_of(self, Xs, cs):
        """The comoving field quadrature F on a given node set, with the CURRENT field
        (C, p) held fixed: used to book the F re-sampling at a merge event."""
        from scipy.interpolate import make_interp_spline
        f = self.field
        xg = f["xg"]
        eta = f["eta"]
        Cx = fc.GridFD(xg).d1_full(f["C"])

        def to_shells(nodes):
            try:
                return make_interp_spline(xg, nodes, k=3)(Xs)
            except Exception:
                return np.interp(Xs, xg, nodes)
        Cxs = to_shells(Cx)
        ps = np.interp(Xs, xg, f["p"])
        fsh = Cxs ** 2 / (2.0 * eta * eta * Xs ** 2) + Xs ** 2 * fc.W(ps)
        lam = np.cumsum(cs)
        Xl = jacobian_labels(Xs, lam)
        return float(np.sum(Xl * fsh * cs))

    def _merge_pass(self):
        if self.delta_merge <= 0.0:
            return
        if self.tau < self.merge_tau_on:
            return
        if self.merge_tau_off is not None and self.tau >= self.merge_tau_off:
            return
        X, V, c = self.X, self.V, self.c
        n = len(X)
        if n < 3:
            return
        d = X[1:] - X[:-1]
        dv = V[1:] - V[:-1]
        cand = []
        for i in range(n - 1):
            if abs(d[i]) >= self.delta_merge:
                continue
            if self.merge_gate == "closing":
                # the pair must be CLOSING (relative velocity directed at coincidence):
                # a caustic consumes shells, an expanding flow does not
                if not (dv[i] * (1.0 if d[i] > 0 else -1.0) < 0.0):
                    continue
            elif self.merge_gate == "crossed":
                # the merge is TRIGGERED BY the caustic: only a pair that has actually
                # inverted (the multi-stream event the continuation declares ordinary)
                if not (d[i] <= 0.0):
                    continue
            cand.append((abs(float(d[i])), i))
        if not cand:
            return
        cand.sort()
        used = np.zeros(n, dtype=bool)
        merges = []
        for _sep, i in cand:
            if used[i] or used[i + 1]:
                continue
            if self.x_surface is not None and ((X[i] - self.x_surface) *
                                               (X[i + 1] - self.x_surface) < 0.0):
                continue    # never straddle the accounting surface
            used[i] = used[i + 1] = True
            merges.append(i)
        if not merges:
            return
        iord = np.argsort(X, kind="stable")
        Xs0, cs0, Vs0 = X[iord].copy(), c[iord].copy(), V[iord].copy()
        E_before = self._shell_energy_mid(Xs0, cs0, Vs0)
        E_before_right = self._shell_energy(Xs0, cs0, Vs0)
        self._F_pending = float(self.field["F_com_cell"]) if self.field else None
        keep = np.ones(n, dtype=bool)
        newX, newV, newc = [], [], []
        for i in merges:
            keep[i] = keep[i + 1] = False
            ci, cj = float(c[i]), float(c[i + 1])
            cn = ci + cj
            vn = (ci * V[i] + cj * V[i + 1]) / cn
            xn = (ci * X[i] + cj * X[i + 1]) / cn
            newX.append(xn)
            newV.append(vn)
            newc.append(cn)
            self.merges.append(dict(tau=float(self.tau), step=int(self.steps),
                                    sep=float(X[i + 1] - X[i]), ci=ci, cj=cj,
                                    X=float(xn), V=float(vn), Xi=float(X[i]),
                                    Xj=float(X[i + 1]), Vi=float(V[i]),
                                    Vj=float(V[i + 1]), scheme=self.merge_scheme,
                                    dVsame=float(abs(V[i + 1] - V[i]))))
        Xa = np.concatenate([X[keep], np.array(newX)])
        Va = np.concatenate([V[keep], np.array(newV)])
        ca = np.concatenate([c[keep], np.array(newc)])
        iord = np.argsort(Xa, kind="stable")
        Xs, cs, Vs = Xa[iord], ca[iord], Va[iord]
        shift = 0.0
        if self.merge_scheme == "exact":
            # one-dimensional solve in the position of every merged node (charge
            # identified by not being a dlam multiple) so the shell energy is exact
            for k in [j for j in range(len(Xs)) if abs(cs[j] / self.dlam - round(cs[j] / self.dlam)) > 1e-9]:
                E_tgt = E_before
                lo, hi = 0.25 * Xs[k], 4.0 * Xs[k]

                def Eof(xn, k=k):
                    Xt = Xs.copy()
                    Xt[k] = xn
                    o = np.argsort(Xt, kind="stable")
                    return self._shell_energy(Xt[o], cs[o], Vs[o])
                flo, fhi = Eof(lo) - E_tgt, Eof(hi) - E_tgt
                if flo * fhi >= 0.0:
                    continue
                a, b, fa = lo, hi, flo
                for _ in range(90):
                    m = 0.5 * (a + b)
                    fm = Eof(m) - E_tgt
                    if fa * fm <= 0.0:
                        b = m
                    else:
                        a, fa = m, fm
                    if abs(b - a) < 1e-13 * max(1.0, abs(b)):
                        break
                shift = max(shift, abs(0.5 * (a + b) - Xs[k]) / Xs[k])
                Xs[k] = 0.5 * (a + b)
            o = np.argsort(Xs, kind="stable")
            Xs, cs, Vs = Xs[o], cs[o], Vs[o]
        self.X, self.V, self.c = Xs.copy(), Vs.copy(), cs.copy()
        self.lam = np.cumsum(self.c)
        self.n_merges += len(merges)
        if self.first_merge_tau is None:
            self.first_merge_tau = float(self.tau)
        E_after = self._shell_energy_mid(self.X, self.c, self.V)
        E_after_right = self._shell_energy(self.X, self.c, self.V)
        F_before = self._F_com_of(Xs0, cs0)
        F_after = self._F_com_of(self.X, self.c)
        dE = (E_after - E_before) + (F_after - F_before)
        dE_right = E_after_right - E_before_right
        self.E_int -= dE          # booking makes the comoving energy invariant across the merge
        self.E_int_abs += abs(dE)
        self.E_int_right -= dE_right   # diagnostic: the same book on the frozen quadrature
        for rec in self.merges[-len(merges):]:
            rec["dE"] = float(dE / len(merges))
            rec["dE_right"] = float(dE_right / len(merges))
            rec["dF_resample"] = float((F_after - F_before) / len(merges))
            rec["shift_rel"] = float(shift)
        self.C_warm = None            # node set changed: re-solve cold on the next step
        self.x_grid_warm = None
        self._needs_reaccel = True

    # -- stepping ------------------------------------------------------------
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
        self._merge_pass()
        if self.stop is not None:
            return self.stop
        if getattr(self, "_needs_reaccel", False):
            # a merge changed the node set: the force must be re-evaluated at the merged
            # state before the kick/drift is taken (operator split at the merge event)
            self._accel_state()
            if self.stop is not None:
                return self.stop
            self.a_prev = self.a_next
            self._needs_reaccel = False
        dt = self.dt
        X_prev = self.X.copy()
        self.X = self.X + self.V * dt + 0.5 * self.a_prev * dt * dt
        if self.x_surface is not None:
            xs = self.x_surface
            mo = (X_prev < xs) & (self.X >= xs)
            mi = (X_prev >= xs) & (self.X < xs)
            out = float(np.sum(self.c[mo]))
            inn = float(np.sum(self.c[mi]))
            self._pending_x = (out, inn, int(np.sum(mo)), int(np.sum(mi)))
        self._accel_state()
        if self.stop is not None:
            return self.stop
        an = self.a_next
        self.V = self.V + 0.5 * (self.a_prev + an) * dt
        self.a_prev = an
        self.tau += dt
        self.steps += 1
        f = self.field
        c = self.c
        V = self.V
        kin_cell = 0.5 * float(np.sum(c * V * V))
        i_lo, i_hi = int(np.argmin(self.X)), int(np.argmax(self.X))
        wrate = f["f_edge_out"] * float(V[i_hi]) - f["f_edge_in"] * float(V[i_lo])
        self.history.append(dict(tau=self.tau, kin_cell=kin_cell,
                                 F_com_cell=f["F_com_cell"], F_com_tz=f["F_com_tz"],
                                 F_eul=f["F_eul"],
                                 potE_cell_rank=f["potE_cell_rank"],
                                 potE_cell_mid=f["potE_cell_mid"],
                                 potE_cell_cic=f["potE_cell_cic"],
                                 potE_tz_rank=f["potE_tz_rank"],
                                 wrate=wrate, jac_min=f["jac_min"],
                                 X_min=float(np.min(self.X)), pmax=f["pmax"],
                                 cslope_min=f["cslope_min"], resid=f["resid"],
                                 n_shells=f["n_shells"], n_merges=int(self.n_merges),
                                 E_int=float(self.E_int)))
        io = int(np.argmax(self.X))
        self.X_out_hist.append(float(self.X[io]))
        self.V_out_hist.append(float(self.V[io]))
        if self.x_surface is not None:
            Qs = float(np.sum(self.c[self.X <= self.x_surface]))
            out, inn, out_n, inn_n = self._pending_x
            prev = self.ledger[-1]
            self.ledger.append(dict(tau=float(self.tau), Qs=Qs,
                                    n_out=int(prev["n_out"] + out_n),
                                    n_in=int(prev["n_in"] + inn_n),
                                    dQ_count=float(Qs - prev["Qs"]),
                                    dQ_exact=float(inn - out),
                                    resid=float(Qs - prev["Qs"] - (inn - out)),
                                    step=int(self.steps),
                                    n_out_charge=float(prev["n_out_charge"] + out),
                                    n_in_charge=float(prev["n_in_charge"] + inn)))
            self._pending_x = (0.0, 0.0, 0, 0)
        dV = np.abs(np.diff(self.V))
        sp = np.diff(self.X)
        health_sp = float(np.min(sp / (dV + 0.1))) if len(sp) else np.inf
        health_X = float(np.min(self.X / (np.abs(self.V) + 0.1)))
        if health_sp > 20.0 * dt and health_X > 20.0 * dt:
            self.dt = min(dt * 1.3, self.dt_max)
        else:
            self.dt = max(dt * 0.5, 1e-8)
        return None


# ---------------------------------------------------------------- energy series
def energy_series(history, mode="com_rank"):
    """E(tau) = F + E_shell - int(wrate dtau) for each energy definition.

    com_rank  : the ACTION's comoving quadrature (label nodes, cell weights c_i,
                Jacobian X', exact self-inclusive enclosed charge)
    com_cic   : same quadrature with the CIC-smoothed charge inside the potential
    com_tz    : same quadrature with endpoint-halved trapezoid label weights (variant)
    eul_qw5   : the frozen continuation lane's diagnostic (Eulerian F on the solver grid,
                cell weights, CIC charge) -- reproduces 1.512e-03 in the null control
    """
    if not history:
        return np.array([]), np.array([])
    tau = np.array([h["tau"] for h in history])
    kin = np.array([h["kin_cell"] for h in history])
    if mode == "com_rank":
        # E = F - sum c (1+lam)/X + sum c V^2/2
        E = kin - np.array([h["potE_cell_rank"] - h["F_com_cell"] for h in history])
    elif mode == "com_cic":
        E = kin - np.array([h["potE_cell_cic"] - h["F_com_cell"] for h in history])
    elif mode == "com_tz":
        E = kin - np.array([h["potE_tz_rank"] - h["F_com_tz"] for h in history])
    elif mode == "eul_qw5":
        E = kin - np.array([h["potE_cell_cic"] - h["F_eul"] for h in history])
    elif mode == "com_rank_total":
        E = kin - np.array([h["potE_cell_rank"] - h["F_com_cell"] for h in history])
        E = E + np.array([h["E_int"] for h in history])
    elif mode == "com_mid":
        E = kin - np.array([h["potE_cell_mid"] - h["F_com_cell"] for h in history])
    elif mode == "com_mid_total":
        E = kin - np.array([h["potE_cell_mid"] - h["F_com_cell"] for h in history])
        E = E + np.array([h["E_int"] for h in history])
    else:
        raise ValueError(mode)
    wr = np.array([h["wrate"] for h in history])
    Wacc = np.zeros_like(tau)
    if len(tau) > 1:
        Wacc[1:] = np.cumsum(0.5 * (wr[1:] + wr[:-1]) * np.diff(tau))
    return tau, E - Wacc


def drift_of(history, mode="com_rank"):
    tau, E = energy_series(history, mode)
    if len(E) < 2:
        return None, None
    return float(np.max(np.abs(E - E[0])) / max(abs(E[0]), 1.0)), float(E[0])


def approach_law(tau, jmin, tau_stop, dt_hist, dt_floor=1e-7, n=200):
    """Least squares log|J_min| against log(tau_stop - tau) over the last n steps whose
    dt > dt_floor (QW5_FORMATION_CONT's own window); returns (alpha, R2, count)."""
    tau = np.asarray(tau)
    jmin = np.asarray(jmin)
    dt_hist = np.asarray(dt_hist)
    sel = np.flatnonzero((dt_hist > dt_floor) & (jmin > 0.0) & (tau_stop > tau))
    sel = sel[-n:]
    if len(sel) < 8:
        return None, None, int(len(sel))
    x = np.log(tau_stop - tau[sel])
    y = np.log(jmin[sel])
    A = np.vstack([x, np.ones_like(x)]).T
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    yhat = A @ coef
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    r2 = 1.0 - float(np.sum((y - yhat) ** 2)) / ss_tot if ss_tot > 0 else None
    return float(coef[0]), r2, int(len(sel))


def stationarity_lmin(field):
    """Second variation of F[C,Q_tot] at a stored field (lambda_min, Dirichlet ends)."""
    from scipy.linalg import eigh as _eigh
    A, B = fc.second_variation_matrices(field["xg"], field["p"], field["eta"], quad_order=7)
    idx = np.arange(1, A.shape[0] - 1)
    try:
        w = _eigh(A[np.ix_(idx, idx)], B[np.ix_(idx, idx)], eigvals_only=True)
        return float(w.min())
    except Exception:
        Bl = np.diag(np.diag(B[np.ix_(idx, idx)]))
        w = _eigh(A[np.ix_(idx, idx)], Bl, eigvals_only=True)
        return float(w.min())


def frozen_cfg(footing, lam_max=100.0, family="E1"):
    return dict(family=family, footing=footing, lam_max=lam_max)


def run_engine(bench, cfg, tau_end=None, **kw):
    """Run one EnergyEngine from the frozen ICs. Returns (engine, stop)."""
    foot = cfg["footing"]
    defaults = dict(lam_max=cfg["lam_max"], R0_x=bench[foot]["x_ta"], family=cfg["family"],
                    eta0=bench[foot]["eta"], footing=foot, n_lambda=240, n_x=481,
                    wall_cap=600.0, step_cap=60000)
    defaults.update(kw)
    eng = EnergyEngine(**defaults)
    stop = eng.run(tau_end=tau_end)
    return eng, stop
