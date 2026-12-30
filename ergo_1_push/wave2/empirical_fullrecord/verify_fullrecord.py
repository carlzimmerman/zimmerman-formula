#!/usr/bin/env python3
"""W2-C independent implementation of the frozen full-record SPARC protocol.

Three independent pieces, mirroring the wave-1 pattern:
  1. a second parser (manual line loop, explicit field validation);
  2. an independent inversion of the record's D0/eps relation (vectorised
     bisection on the monotone branch, not the closed-form quadratic);
  3. an independent optimizer: the per-galaxy nuisances are profiled out
     analytically (the prediction depends on distance and inclination only
     through the single scalar 10^q = sqrt(d) sin i / sin i0) and the outer
     parameters are optimised by differential evolution + Nelder-Mead.

`--check`  : parser cross-check and sample counts (no fit).
`--selftest`: known-answer tests on synthetic data only.
`--run`    : refit the real data; refuses to run if FROZEN.md is absent.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fullrecord as FR  # noqa: E402

G = FR.G
KPC = FR.KPC
SPARC2 = FR.SPARC
ROTMOD2 = FR.ROTMOD
MRT2 = FR.MRT


# --------------------------------------------------------------- parser 2 ---
def parse_metadata2(path=MRT2):
    """Independent parser: manual loop, regex-free, explicit field count and
    a check that the galaxy name has no digits-in-name surprises."""
    out = {}
    for raw in open(path, "r", errors="replace").read().splitlines():
        parts = raw.split()
        if len(parts) != 19:
            continue
        name = parts[0]
        if len(name) < 2:
            continue
        try:
            q = int(parts[17])
        except ValueError:
            continue
        if q not in (1, 2, 3):
            continue
        out[name] = dict(
            T=int(parts[1]), D=float(parts[2]), eD=float(parts[3]), fD=int(parts[4]),
            Inc=float(parts[5]), eInc=float(parts[6]), L36=float(parts[7]),
            eL=float(parts[8]), Reff=float(parts[9]), SBeff=float(parts[10]),
            Rdisk=float(parts[11]), SBdisk=float(parts[12]),
            MHI=float(parts[13]), RHI=float(parts[14]),
            Vflat=float(parts[15]), eVflat=float(parts[16]),
            Q=q, Ref=str(parts[18]),
        )
    return out


def load_rotmod2(name):
    p = ROTMOD2 / (name + "_rotmod.dat")
    if not p.exists():
        return None
    rows = []
    for raw in open(p, "r", errors="replace").read().splitlines():
        line = raw.strip()
        if (not line) or line.startswith("#"):
            continue
        f = line.split()
        if len(f) < 6:
            continue
        try:
            vals = [float(v) for v in f[:8]]
        except ValueError:
            continue
        if not all(math.isfinite(v) for v in vals[:6]):
            continue
        if vals[0] <= 0.0 or vals[2] <= 0.0:
            continue
        rows.append(vals)
    if not rows:
        return None
    return np.array(rows, dtype=float)


def sample2(min_points=0, q_exclude=(3,), inc_min=30.0):
    meta = parse_metadata2()
    gals = []
    for name in sorted(meta):
        m = meta[name]
        if m["Q"] in q_exclude or m["Inc"] < inc_min:
            continue
        d = load_rotmod2(name)
        if d is None or len(d) < max(1, min_points):
            continue
        gals.append(dict(name=name, meta=m, d=d))
    return gals


def cross_check():
    """Parser 1 vs parser 2 on every retained row."""
    g1 = FR.load_sample()
    g2 = sample2()
    n1 = [g["name"] for g in g1]
    n2 = [g["name"] for g in g2]
    same_names = (n1 == n2)
    maxdiff = 0.0
    if same_names:
        for a, b in zip(g1, g2):
            A = np.array([a["R"], a["Vobs"], a["errv"], a["vgas"], a["vdisk"], a["vbul"]]).T
            maxdiff = max(maxdiff, float(np.max(np.abs(A - b["d"][:, :6]))))
    m1 = FR.parse_metadata()
    m2 = parse_metadata2()
    metadiff = 0.0
    if set(m1) == set(m2):
        for k in m1:
            for f in ("D", "eD", "Inc", "eInc", "Q", "T", "L36", "SBeff", "RHI", "MHI"):
                metadiff = max(metadiff, abs(float(m1[k][f]) - float(m2[k][f])))
    return dict(
        parser1_n_gal=len(n1), parser1_n_rows=int(sum(len(g["R"]) for g in g1)),
        parser2_n_gal=len(n2), parser2_n_rows=int(sum(len(g["d"]) for g in g2)),
        names_identical=bool(same_names),
        max_abs_row_difference=float(maxdiff),
        max_abs_metadata_difference=float(metadiff),
        n_metadata_parser1=len(m1), n_metadata_parser2=len(m2),
        baseline_expected=[153, 3168],
        baseline_match=bool(len(n2) == 153 and sum(len(g["d"]) for g in g2) == 3168),
    )


# ------------------------------------------------- independent law (2) ------
def record_x_bisect(u, D0, eps, n_iter=200):
    """Invert the record relation by bisection on Phi(x) = x - D(x) = u.

    phi(x) = x - (D0 + eps x)                for x/(1+x) <= D0   (x <= E0)
    phi(x) = x - x/(1+x) - eps x             for x/(1+x) >= D0   (x >= E0)
    Both pieces are increasing on the branch they are used on (for x >= E0 the
    derivative is x(2+x)/(1+x)^2 - eps > 0; on the threshold piece it is 1-eps).
    """
    u = np.asarray(u, dtype=float)
    x = np.zeros_like(u)
    regime = np.zeros(u.shape, dtype=np.int8)

    if D0 > 0.0:
        E0 = D0 / (1.0 - D0)
        u_min = (1.0 - eps) * E0 - D0
    else:
        E0 = 0.0
        u_min = 0.0

    pos = u > 0.0
    outer = pos & (u >= u_min)
    thr = pos & (u < u_min)

    if np.any(thr):
        lo = np.full(int(np.sum(thr)), 0.0)
        hi = np.full(int(np.sum(thr)), E0 if D0 > 0 else 0.0)
        ut = u[thr]
        for _ in range(n_iter):
            mid = 0.5 * (lo + hi)
            f = mid - (D0 + eps * mid)
            lo = np.where(f < ut, mid, lo)
            hi = np.where(f < ut, hi, mid)
        x[thr] = 0.5 * (lo + hi)
        regime[thr] = FR.REGIME_THRESHOLD

    if np.any(outer):
        uo = u[outer]
        lo = np.full(uo.shape, 0.0)
        hi = np.maximum(2.0 * uo + 10.0, 10.0)
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            f = mid - mid / (1.0 + mid) - eps * mid
            lo = np.where(f < uo, mid, lo)
            hi = np.where(f < uo, hi, mid)
        x[outer] = 0.5 * (lo + hi)
        regime[outer] = FR.REGIME_OUTER

    regime[(~pos)] = FR.REGIME_ZERO
    return x, regime


def kernel2(gN, a0, name, D0=0.0, eps=0.0):
    """Independent kernel.  Uses bisection for the record form."""
    gN = np.asarray(gN, dtype=float)
    u = gN / a0
    if name == "record":
        x, reg = record_x_bisect(u, D0, eps)
        return a0 * x
    if name == "record_outer_only":
        # Independent bisection on the outer branch, applied even below D0.
        # This is the forbidden mutation; it is a diagnostic, never a theory row.
        x = np.zeros_like(u)
        pos = u > 0.0
        uo = u[pos]
        lo = np.zeros_like(uo)
        hi = np.maximum(2.0 * uo + 10.0, 10.0)
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            f = mid - mid / (1.0 + mid) - eps * mid
            lo = np.where(f < uo, mid, lo)
            hi = np.where(f < uo, hi, mid)
        x[pos] = 0.5 * (lo + hi)
        return a0 * x
    if name == "a0line":
        return np.sqrt(gN * (a0 + gN))
    if name == "mond_nu":
        y = u
        den = -np.expm1(-np.sqrt(np.maximum(y, 0.0)))
        return a0 * np.where(den > 0, y / den, 0.0)
    if name == "newton":
        return gN
    raise ValueError(name)


# ------------------------------------------------ independent problem (3) ---
class Indep:
    """Per-galaxy arrays plus the precomputed profile of the (d, i) priors."""

    def __init__(self, gals, model, a0, noise="floor_free_s", ml_prior=True,
                 D0=None, eps=None, qgrid=401):
        spec = FR.MODELS[model]
        self.model = model
        self.a0 = float(a0)
        self.kind = spec["form"]
        self.D0 = spec["D0"] if D0 is None else D0
        self.eps = spec["eps"] if eps is None else eps
        self.noise = noise
        self.ml_prior = bool(ml_prior)
        self.n_gal = len(gals)
        self.names = [g["name"] for g in gals]
        self.data = []
        for g in gals:
            m = g["meta"]
            R = g["R"]
            self.data.append(dict(
                R=R, Vobs=g["Vobs"], errv=g["errv"],
                v2g=g["vgas"] * np.abs(g["vgas"]),
                v2d=g["vdisk"] * np.abs(g["vdisk"]),
                v2b=g["vbul"] * np.abs(g["vbul"]),
                inc0=m["Inc"], eInc=m["eInc"],
                sig_t=math.log10(1.0 + m["eD"] / max(m["D"], 1e-6)),
            ))
        self.N = int(sum(len(d["R"]) for d in self.data))
        # ------------------------------------------------------------------
        # profile of the nuisance priors over q = log10(sqrt(d) sin i/sin i0)
        # ------------------------------------------------------------------
        self.qgrid = np.linspace(-1.0, 1.0, qgrid)
        self.prior_q = []
        self.t_of_q = []
        self.i_of_q = []
        for d in self.data:
            tlo, thi = -5.0 * d["sig_t"], 5.0 * d["sig_t"]
            tt = np.linspace(tlo, thi, 401)
            sin0 = math.sin(math.radians(d["inc0"]))
            qq = self.qgrid[:, None]
            sini = sin0 * 10.0 ** (qq - 0.5 * tt[None, :])
            ok = sini <= 1.0
            ii = np.degrees(np.arcsin(np.clip(sini, -1.0, 1.0)))
            pen = (tt[None, :] / d["sig_t"]) ** 2 + ((ii - d["inc0"]) / d["eInc"]) ** 2
            pen = np.where(ok, pen, np.inf)
            best = np.argmin(pen, axis=1)
            self.prior_q.append(pen[np.arange(len(self.qgrid)), best])
            self.t_of_q.append(tt[best])
            self.i_of_q.append(ii[np.arange(len(self.qgrid)), best])
            # local refinement around the grid minimum
            for k in range(len(self.qgrid)):
                j = best[k]
                j0, j1 = max(j - 2, 0), min(j + 2, len(tt) - 1)
                tt2 = np.linspace(tt[j0], tt[j1], 21)
                s2 = sin0 * 10.0 ** (self.qgrid[k] - 0.5 * tt2)
                ok2 = s2 <= 1.0
                i2 = np.degrees(np.arcsin(np.clip(s2, -1.0, 1.0)))
                p2 = (tt2 / d["sig_t"]) ** 2 + ((i2 - d["inc0"]) / d["eInc"]) ** 2
                p2 = np.where(ok2, p2, np.inf)
                b = int(np.argmin(p2))
                if p2[b] < self.prior_q[-1][k]:
                    self.prior_q[-1][k] = p2[b]
                    self.t_of_q[-1][k] = tt2[b]
                    self.i_of_q[-1][k] = i2[b]

    # ---- per-galaxy predicted baryonic speed in km/s at (d=1, i=i0)
    def B_of(self, theta):
        lud, lub, lug, lls = theta[:4]
        Ud, Ub, Ug = 10.0 ** lud, 10.0 ** lub, 10.0 ** lug
        Bs = []
        for d in self.data:
            v2 = Ug * d["v2g"] + Ud * d["v2d"] + Ub * d["v2b"]
            gN = np.maximum(v2, 0.0) * 1e6 / (d["R"] * KPC)
            g = kernel2(gN, self.a0, self.kind, self.D0, self.eps)
            Bs.append(np.sqrt(d["R"] * KPC * g / 1e6))
        return Bs

    def nll(self, theta, return_best=False):
        """Profiled -2 ln posterior over the per-galaxy nuisances."""
        s = 10.0 ** theta[3]
        Bs = self.B_of(theta)
        total = 0.0
        nll_det = 0.0
        qbest = []
        cg = 10.0 ** self.qgrid
        dq = self.qgrid[1] - self.qgrid[0]
        for gi, d in enumerate(self.data):
            sig2 = d["errv"] ** 2 + s ** 2
            nll_det += float(np.sum(np.log(sig2)))
            B = Bs[gi]
            A = float(np.sum(B * B / sig2))
            Bc = float(np.sum(d["Vobs"] * B / sig2))
            C = float(np.sum(d["Vobs"] ** 2 / sig2))
            # the data part is exactly quadratic in c = 10^q
            val = A * cg ** 2 - 2.0 * Bc * cg + C + self.prior_q[gi]
            k = int(np.argmin(val))
            bestv = float(val[k])
            qb = float(self.qgrid[k])
            if 0 < k < len(cg) - 1:
                y0, y1, y2 = val[k - 1], val[k], val[k + 1]
                den = y0 - 2.0 * y1 + y2
                if np.isfinite(den) and den > 0:
                    step = 0.5 * (y0 - y2) / den
                    if abs(step) <= 1.0:
                        qloc = self.qgrid[k] + step * dq
                        cl = 10.0 ** qloc
                        p1 = float(np.interp(qloc, self.qgrid, self.prior_q[gi]))
                        v = A * cl ** 2 - 2.0 * Bc * cl + C + p1
                        if v < bestv:
                            bestv, qb = float(v), float(qloc)
            total += bestv
            qbest.append(qb)
        total += nll_det
        if self.ml_prior:
            total += ((theta[0] - math.log10(0.5)) / 0.1) ** 2
            total += ((theta[1] - math.log10(0.7)) / 0.1) ** 2
            total += ((theta[2] - 0.0) / 0.04) ** 2
        if return_best:
            return total, qbest
        return total

    def nuisances(self, theta):
        _, qbest = self.nll(theta, return_best=True)
        out = []
        for gi, q in enumerate(qbest):
            t = float(np.interp(q, self.qgrid, self.t_of_q[gi]))
            inc = float(np.interp(q, self.qgrid, self.i_of_q[gi]))
            out.append((t, inc))
        return np.array(out)

    def chi2_at(self, theta, nuis):
        """Direct recomputation of chi2_data + chi2_prior at given nuisances."""
        s = 10.0 ** theta[3]
        Bs = self.B_of(theta)
        chi2_data = 0.0
        chi2_prior = 0.0
        for gi, d in enumerate(self.data):
            t, inc = nuis[gi]
            sig = np.sqrt(d["errv"] ** 2 + s ** 2)
            Vpred = 10.0 ** (0.5 * t) * math.sin(math.radians(inc)) / math.sin(math.radians(d["inc0"])) * Bs[gi]
            chi2_data += float(np.sum(((d["Vobs"] - Vpred) / sig) ** 2))
            chi2_prior += (t / d["sig_t"]) ** 2 + ((inc - d["inc0"]) / d["eInc"]) ** 2
        if self.ml_prior:
            chi2_prior += ((theta[0] - math.log10(0.5)) / 0.1) ** 2
            chi2_prior += ((theta[1] - math.log10(0.7)) / 0.1) ** 2
            chi2_prior += ((theta[2] - 0.0) / 0.04) ** 2
        return chi2_data, chi2_prior


def fit_indep(indep, theta0=None, de=False, seed=20261230):
    """Independent optimizer: differential evolution + Nelder-Mead on the
    profiled objective."""
    from scipy.optimize import differential_evolution, minimize
    bnds = [(math.log10(0.01), math.log10(5.0))] * 3
    if indep.noise == "floor_free_s":
        bnds = bnds + [(math.log10(0.1), math.log10(100.0))]
    else:
        sfix = FR.FLOOR_FIXED if indep.noise == "floor_fixed" else 1e-6
        bnds = bnds + [(math.log10(sfix) - 1e-6, math.log10(sfix) + 1e-6)]

    def f(th):
        return indep.nll(th)

    starts = []
    if de:
        r = differential_evolution(f, bnds, seed=seed, tol=1e-8, atol=1e-8,
                                   maxiter=200, polish=False)
        starts.append(r.x)
    if theta0 is not None:
        starts.append(np.asarray(theta0, dtype=float))
    best = None
    for st in starts:
        r = minimize(f, st, method="Nelder-Mead",
                     options=dict(xatol=1e-8, fatol=1e-8, maxiter=6000, maxfev=6000))
        r = minimize(f, r.x, method="Nelder-Mead",
                     options=dict(xatol=1e-10, fatol=1e-10, maxiter=6000, maxfev=6000))
        if best is None or r.fun < best.fun:
            best = r
    return best.x, float(best.fun)


# ------------------------------------------------------------------ tests ---
def selftest():
    out = {}
    # --- parser cross-check (counts only, no outcome read) ----------------
    cc = cross_check()
    out["parser_cross_check"] = cc

    # --- independent vs primary kernel ------------------------------------
    a0 = FR.A0_CANON
    u = 10.0 ** np.linspace(-10, 6, 2000)
    for tag, D0, eps in (("full", FR.D0_PRIMARY, FR.EPS_PRIMARY),
                         ("eps0", 0.0, 0.0), ("eps_only", 0.0, FR.EPS_PRIMARY),
                         ("D0_only", FR.D0_PRIMARY, 0.0)):
        x1, r1 = FR._record_branch(u, D0, eps)
        x2, r2 = record_x_bisect(u, D0, eps)
        out[f"kernel_cross_{tag}"] = dict(
            max_rel=float(np.max(np.abs(x1 - x2) / np.maximum(x1, 1e-30))),
            regimes_identical=bool(np.array_equal(r1, r2)),
        )
    # --- independent kernel vs primary for all forms ----------------------
    gN = u * a0
    for name, fn in (("a0line", "a0line"), ("mond_nu", "mond_nu"), ("newton", "newton")):
        gp = FR.kernel(gN, a0, fn, 0.0, 0.0)[0]
        gi = kernel2(gN, a0, name)
        out[f"kernel_cross_{name}"] = dict(
            max_rel=float(np.max(np.abs(gp - gi) / np.maximum(gp, 1e-30)))
        )

    # --- end-to-end: primary fit vs independent refit on synthetic data ---
    prob, p_true = FR._synth_problem(n_gal=5, n_rows=14, model="full", seed=1234)
    xp, chk = FR.fit(prob, n_starts=8)
    gals = FR._gals_of(prob)
    ind = Indep(gals, "full", FR.A0_CANON, noise=prob.noise)
    xi, nll_i = fit_indep(ind, theta0=xp[:4], de=True)
    nuis = ind.nuisances(xp[:4])
    chi2d_i, chi2p_i = ind.chi2_at(xp[:4], nuis)
    chi2d_p, chi2p_p, _ = FR.chi2_terms(prob, xp)
    out["end_to_end"] = dict(
        primary_chi2_data=chi2d_p, indep_chi2_data_at_primary=chi2d_i,
        rel_diff_chi2_data=float(abs(chi2d_p - chi2d_i) / max(chi2d_p, 1.0)),
        primary_chi2_prior=chi2p_p, indep_chi2_prior_at_primary=chi2p_i,
        rel_diff_chi2_prior=float(abs(chi2p_p - chi2p_i) / max(abs(chi2p_p), 1.0)),
        indep_theta=[float(v) for v in xi],
        primary_theta=[float(v) for v in xp[:4]],
        max_abs_theta_difference=float(np.max(np.abs(xi - xp[:4]))),
        primary_chi2_total=float(chi2d_p + chi2p_p),
        indep_chi2_total_at_primary=float(chi2d_i + chi2p_i),
    )
    return out


def run_verification(results_path):
    """Recompute and refit the real data at the reported optimum.  Only valid
    after the primary run exists."""
    res = json.loads(Path(results_path).read_text())
    out = {"parser_cross_check": cross_check(), "footings": {}}
    for footing, block in res["footings"].items():
        a0 = block["a0"]
        out["footings"][footing] = {}
        for model, entry in block["models"].items():
            if model == "nfw":
                continue
            gals = FR.load_sample()
            ind = Indep(gals, model, a0,
                        noise=entry.get("noise", "floor_free_s"),
                        ml_prior=entry.get("ml_prior", True))
            theta = np.array([math.log10(entry["best_fit"]["upsilon_d"]),
                              math.log10(entry["best_fit"]["upsilon_b"]),
                              math.log10(entry["best_fit"]["upsilon_g"]),
                              math.log10(max(entry["best_fit"]["s_kms"], 1e-6))])
            # Pre-outcome verifier correction: profile the per-galaxy
            # nuisances instead of evaluating every galaxy at (t,i)=(0,0).
            nuis = ind.nuisances(theta)
            cd, cp = ind.chi2_at(theta, nuis)
            xi, _ = fit_indep(ind, theta0=theta, de=True)
            out["footings"][footing][model] = dict(
                reported_chi2_data=entry["chi2_data"],
                independent_chi2_data_at_reported=cd,
                rel_diff=abs(cd - entry["chi2_data"]) / max(entry["chi2_data"], 1.0),
                indep_theta=[float(v) for v in xi],
                reported_theta=[float(v) for v in theta],
                max_abs_theta_difference=float(np.max(np.abs(xi - theta))),
            )
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--results", default=str(HERE / "results.json"))
    args = ap.parse_args(argv)
    if args.check:
        print(json.dumps(cross_check(), indent=2))
        return 0
    if args.selftest:
        r = selftest()
        (HERE / "selftest_independent.json").write_text(json.dumps(r, indent=2))
        print(json.dumps(r, indent=2))
        return 0
    if args.run:
        if not (HERE / "FROZEN.md").exists():
            raise SystemExit("refusing to run: FROZEN.md is absent")
        r = run_verification(args.results)
        (HERE / "verification_independent.json").write_text(json.dumps(r, indent=2))
        print(json.dumps(r, indent=2))
        return 0
    ap.print_help()
    return 0


if __name__ == "__main__":
    sys.exit(main())
