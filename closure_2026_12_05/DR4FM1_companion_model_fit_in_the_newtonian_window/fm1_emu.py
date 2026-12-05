#!/usr/bin/env python3
"""DR4FM1 main path: emulator, covariance, training fit, validation (V1, V2), wide prediction and template amplitudes
(criteria sections 6-9).  Reads only stored statistics (work/stats); forms no velocity.
POST HOC, information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import glob, json, math, os
import numpy as np
from scipy import optimize, stats as sst
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fm1_lib as F  # noqa: E402

NC, NW = F.NCLOSE, F.NWIDE
IT = slice(0, NC); IH = slice(NC, 2 * NC); IW = slice(2 * NC, 2 * NC + NW)
SEED_STARTS = 46_199_000_003
SIG_CAP_U = 1.0   # departure D1: eigen-directions of the Hessian with sigma_u > 1 (wider than the half-box) are capped at 1


def load_stats(fam):
    fs = sorted(glob.glob(os.path.join(F.WORK, "stats", f"{fam}_*.npz")))
    S, M = [], []
    for f in fs:
        z = np.load(f, allow_pickle=False)
        S.append(z["S"]); M.append(json.loads(str(z["meta"])))
    return np.array(S), M


def feats(u):
    u = np.atleast_2d(u)
    n, p = u.shape
    cols = [np.ones(n)]
    cols += [u[:, j] for j in range(p)]
    cols += [u[:, j] * u[:, k] for j in range(p) for k in range(j, p)]
    cols += [u[:, j] ** 3 for j in range(p)]
    return np.stack(cols, 1)


def hartlap(N, nfeat, p):
    return (N - nfeat - p - 2) / (N - nfeat - 1)


class Emu:
    def __init__(self):
        S, M = load_stats("DES")
        good = np.all(np.isfinite(S), 1)          # departure D3
        S = S[good]; M = [m for m, g_ in zip(M, good) if g_]
        th = np.array([F.theta_of(m["nu"]) for m in M])
        self.u = F.to_unit(th)
        self.N = len(S)
        Phi = feats(self.u)
        self.nf = Phi.shape[1]
        self.B, *_ = np.linalg.lstsq(Phi, S, rcond=None)
        R = S - Phi @ self.B
        self.C = R.T @ R / (self.N - self.nf)
        self.resvar = np.diag(self.C).copy()
        # template responses (linear in u over TPL k = 0-63)
        self.dT = {}
        idx = {m["k"]: i for i, m in enumerate(M)}
        for T in F.TEMPLATES:
            ST, MT = load_stats("TPL_" + T)
            if len(ST) == 0:
                continue
            keep = [i for i, m in enumerate(MT) if m["k"] in idx and np.all(np.isfinite(ST[i]))]
            ST = ST[keep]; MT = [MT[i] for i in keep]
            ks = [m["k"] for m in MT]
            Dl = ST[:, IW] - S[[idx[k] for k in ks]][:, IW]
            X = np.hstack([np.ones((len(ks), 1)), self.u[[idx[k] for k in ks]]])
            b, *_ = np.linalg.lstsq(X, Dl, rcond=None)
            self.dT[T] = b

    def mu(self, u):
        return (feats(u) @ self.B)[0]

    def jac(self, u, sl, h=1e-4):
        u = np.asarray(u, float)
        J = np.zeros((sl.stop - sl.start, F.NPAR))
        for j in range(F.NPAR):
            e = np.zeros(F.NPAR); e[j] = h
            J[:, j] = (self.mu(u + e)[sl] - self.mu(u - e)[sl]) / (2 * h)
        return J

    def delta(self, T, u):
        return np.concatenate([[1.0], np.asarray(u)]) @ self.dT[T]

    def block(self, sl):
        return self.C[sl, sl]


PRI = [(j, p[3]) for j, p in enumerate(F.PAR) if p[3][0] == "gauss"]


def prior_chi2(theta, priors=True):
    if not priors:
        return 0.0
    return float(sum(((theta[j] - pr[1]) / pr[2]) ** 2 for j, pr in PRI))


class Fit:
    """training-half fit on a statistics vector s_train (41)."""

    def __init__(self, E, s_train, priors=True, fixed=None):
        self.E = E
        self.s = np.asarray(s_train, float)
        self.priors = priors
        self.fixed = fixed or {}
        Ct = E.block(IT)
        self.Ci = np.linalg.inv(Ct) * hartlap(E.N, E.nf, NC)

    def chi2u(self, u):
        r = self.s - self.E.mu(u)[IT]
        return float(r @ self.Ci @ r) + prior_chi2(F.from_unit(u), self.priors)

    def _full(self, v):
        u = np.zeros(F.NPAR); free = [j for j in range(F.NPAR) if j not in self.fixed]
        u[free] = v
        for j, val in self.fixed.items():
            u[j] = val
        return u

    def run(self, starts=None):
        free = [j for j in range(F.NPAR) if j not in self.fixed]
        if starts is None:
            rng = np.random.default_rng(SEED_STARTS)
            c = F.to_unit(F.theta_of(F.CENTRE))
            starts = [c] + [rng.uniform(-0.9, 0.9, F.NPAR) for _ in range(7)]
        best = None
        for s0 in starts:
            r = optimize.minimize(lambda v: self.chi2u(self._full(v)), np.clip(np.asarray(s0)[free], -1, 1),
                                  method="L-BFGS-B", bounds=[(-1, 1)] * len(free))
            if best is None or r.fun < best.fun:
                best = r
        self.uhat = self._full(best.x)
        self.chi2 = float(best.fun)
        return self

    def hessian(self, h=0.02):
        u0 = self.uhat; n = F.NPAR
        H = np.zeros((n, n))
        f0 = self.chi2u(u0)

        def pt(du):
            return self.chi2u(np.clip(u0 + du, -1, 1))
        # step directions that stay inside the box (one-sided at a bound)
        sgn = np.where(u0 + 2 * h > 1, -1.0, 1.0)
        for i in range(n):
            ei = np.zeros(n); ei[i] = h * sgn[i]
            for j in range(i, n):
                ej = np.zeros(n); ej[j] = h * sgn[j]
                if i == j:
                    if abs(u0[i]) + h <= 1:
                        H[i, i] = (pt(ei) - 2 * f0 + pt(-ei)) / h ** 2
                    else:
                        H[i, i] = (pt(2 * ei) - 2 * pt(ei) + f0) / h ** 2
                else:
                    H[i, j] = H[j, i] = (pt(ei + ej) - pt(ei) - pt(ej) + f0) / (h * h)
        self.H = H
        w, V = np.linalg.eigh(H)
        w = np.maximum(w, 2.0 / SIG_CAP_U ** 2)
        self.Su = 2 * (V / w) @ V.T
        Dm = np.diag((F.HI - F.LO) / 2)
        self.Sth = Dm @ self.Su @ Dm
        return self

    def theta(self):
        return F.from_unit(self.uhat)


def validate(E, fit, s_held):
    r = np.asarray(s_held) - E.mu(fit.uhat)[IH]
    J = E.jac(fit.uhat, IH)
    CV = E.block(IH) + J @ fit.Su @ J.T
    Ci = np.linalg.inv(CV) * hartlap(E.N, E.nf, NC)
    chi2 = float(r @ Ci @ r)
    z = r / np.sqrt(np.diag(CV))
    return dict(chi2=chi2, dof=NC, p=float(sst.chi2.sf(chi2, NC)), z=z.tolist(), n2=int(np.sum(np.abs(z) > 2)),
                zmax=float(np.max(np.abs(z))))


def wide(E, fit, s_wide, templates=None):
    u = fit.uhat
    mu = E.mu(u)[IW]
    r = np.asarray(s_wide) - mu
    J = E.jac(u, IW)
    CW = E.block(IW) + J @ fit.Su @ J.T
    Ci = np.linalg.inv(CW) * hartlap(E.N, E.nf, NW)
    chi0 = float(r @ Ci @ r)
    th = F.from_unit(u).copy()
    th[F.PNAMES.index("f")] = 0.0; th[F.PNAMES.index("bbl")] = 0.0
    muN = E.mu(F.to_unit(th))[IW]
    out = dict(r=r.tolist(), sig=np.sqrt(np.diag(CW)).tolist(), chi2_0=chi0, p0=float(sst.chi2.sf(chi0, NW)),
               meas_exc=(np.exp(np.asarray(s_wide) - muN) - 1).tolist(), pred_exc=(np.exp(mu - muN) - 1).tolist(),
               resid_exc=(np.exp(r) - 1).tolist(), A={})
    for T in (templates or list(E.dT)):
        d = E.delta(T, u)
        I = float(d @ Ci @ d)
        A = float(d @ Ci @ r) / I
        sA = 1 / math.sqrt(I)
        rr = r - A * d
        c2 = float(rr @ Ci @ rr)
        out["A"][T] = dict(A=A, sA=sA, z=A / sA, chi2=c2, p=float(sst.chi2.sf(c2, NW - 1)), ul95=max(A, 0.0) + 1.645 * sA,
                           delta=d.tolist())
    return out


def chain(E, S, templates=None, priors=True):
    """the whole chain on one statistics vector (96): fit, validation, wide."""
    ft = Fit(E, S[IT], priors=priors).run().hessian()
    v = validate(E, ft, S[IH])
    w = wide(E, ft, S[IW], templates)
    return dict(theta=dict(zip(F.PNAMES, F.from_unit(ft.uhat).tolist())), chi2_train=ft.chi2, valid=v, wide=w,
                sig_theta=dict(zip(F.PNAMES, np.sqrt(np.diag(ft.Sth)).tolist())))


def jdump(o):
    def conv(x):
        if isinstance(x, dict):
            return {str(k): conv(v) for k, v in x.items()}
        if isinstance(x, (list, tuple)):
            return [conv(v) for v in x]
        if isinstance(x, (np.floating, float)):
            return None if not np.isfinite(x) else float(x)
        if isinstance(x, (np.integer,)):
            return int(x)
        if isinstance(x, np.ndarray):
            return conv(x.tolist())
        return x
    return json.dumps(conv(o), indent=1)
