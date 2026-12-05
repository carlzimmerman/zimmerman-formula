#!/usr/bin/env python3
"""DR4FM1 second implementation (criteria section 10, C7).  Imports none of fm1_emu's emulator, fitting or amplitude
functions: its own Legendre quadratic emulator with ridge, its own Ledoit-Wolf covariance, its own chi2, Powell then
Nelder-Mead in a tanh map of the box, its own finite-difference Hessian, its own linear template response and GLS.
It reads the stored statistics files directly and fm1_lib's frozen constants (box, priors, names) only.
POST HOC, information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import glob, json, math, os
import numpy as np
from scipy import optimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fm1_lib as F  # noqa: E402  (constants only)

NC, NW = F.NCLOSE, F.NWIDE
LOB, HIB = np.array(F.LO), np.array(F.HI)


def read(fam):
    out = []
    for f in sorted(glob.glob(os.path.join(F.WORK, "stats", f"{fam}_*.npz"))):
        z = np.load(f)
        m = json.loads(str(z["meta"]))
        out.append((m["k"], np.array([m["nu"][k] for k in F.PNAMES]), np.array(z["S"])))
    return out


def unit(th):
    return (2 * np.asarray(th) - (LOB + HIB)) / (HIB - LOB)


def leg(u):
    u = np.atleast_2d(u)
    n, p = u.shape
    P1 = u; P2 = 1.5 * u ** 2 - 0.5
    cols = [np.ones((n, 1)), P1, P2]
    cr = [u[:, [a]] * u[:, [b]] for a in range(p) for b in range(a + 1, p)]
    return np.hstack(cols + cr)


def ledoit_wolf(R):
    n, p = R.shape
    X = R - R.mean(0)
    S = X.T @ X / n
    mu = np.trace(S) / p
    d2 = np.sum((S - mu * np.eye(p)) ** 2)
    b2 = 0.0
    for i in range(n):
        x = X[i][:, None]
        b2 += np.sum((x @ x.T - S) ** 2)
    b2 = min(b2 / n ** 2, d2)
    a = b2 / d2 if d2 > 0 else 1.0
    return a * mu * np.eye(p) + (1 - a) * S


class Second:
    def __init__(self, ridge=1e-8):
        des = [x for x in read("DES") if np.all(np.isfinite(x[2]))]   # departure D3
        U = np.array([unit(t) for _, t, _ in des]); Y = np.array([s for _, _, s in des])
        P = leg(U)
        A = P.T @ P + ridge * np.eye(P.shape[1])
        self.W = np.linalg.solve(A, P.T @ Y)
        R = Y - P @ self.W
        dof = len(Y) - P.shape[1]
        self.Cov = ledoit_wolf(R) * len(Y) / dof
        self.U = U
        kidx = {k: i for i, (k, _, _) in enumerate(des)}
        self.resp = {}
        for T in F.TEMPLATES:
            tp = read("TPL_" + T)
            if not tp:
                continue
            tp = [x for x in tp if x[0] in kidx and np.all(np.isfinite(x[2]))]
            X = np.array([np.r_[1.0, U[kidx[k]]] for k, _, _ in tp])
            Dl = np.array([s[2 * NC:] - Y[kidx[k]][2 * NC:] for k, _, s in tp])
            self.resp[T] = np.linalg.lstsq(X, Dl, rcond=None)[0]

    def pred(self, u):
        return (leg(u) @ self.W)[0]

    def fit(self, s_train):
        Ci = np.linalg.inv(self.Cov[:NC, :NC])
        pri = [(j, p[3][1], p[3][2]) for j, p in enumerate(F.PAR) if p[3][0] == "gauss"]

        def c2(u):
            r = s_train - self.pred(u)[:NC]
            th = (u * (HIB - LOB) + (LOB + HIB)) / 2
            return float(r @ Ci @ r) + sum(((th[j] - m) / s) ** 2 for j, m, s in pri)

        def obj(v):
            return c2(np.tanh(v))
        best = None
        for u0 in [unit([F.CENTRE[k] for k in F.PNAMES]), np.zeros(F.NPAR)]:
            v0 = np.arctanh(np.clip(u0, -0.95, 0.95))
            r1 = optimize.minimize(obj, v0, method="Powell", options=dict(maxiter=20000, xtol=1e-4, ftol=1e-6))
            r2 = optimize.minimize(obj, r1.x, method="Nelder-Mead", options=dict(maxiter=20000, xatol=1e-5, fatol=1e-7))
            if best is None or r2.fun < best.fun:
                best = r2
        u = np.tanh(best.x)
        # finite-difference Hessian in u (central, step shrunk near the box edge)
        n = F.NPAR; H = np.zeros((n, n)); h = 0.015
        for i in range(n):
            for j in range(n):
                hi = h if abs(u[i]) < 1 - 2 * h else -h
                hj = h if abs(u[j]) < 1 - 2 * h else -h
                e_i = np.zeros(n); e_i[i] = hi; e_j = np.zeros(n); e_j[j] = hj
                H[i, j] = (c2(u + e_i + e_j) - c2(u + e_i) - c2(u + e_j) + c2(u)) / (hi * hj)
        H = 0.5 * (H + H.T)
        w, V = np.linalg.eigh(H)
        w = np.maximum(w, 2.0)
        Su = 2 * (V / w) @ V.T
        return u, Su, best.fun

    def amp(self, u, Su, s_wide, T):
        mu = self.pred(u)[2 * NC:]
        eps = 1e-4
        J = np.array([(self.pred(u + eps * np.eye(F.NPAR)[j])[2 * NC:] - self.pred(u - eps * np.eye(F.NPAR)[j])[2 * NC:]) / (2 * eps)
                      for j in range(F.NPAR)]).T
        C = self.Cov[2 * NC:, 2 * NC:] + J @ Su @ J.T
        d = np.r_[1.0, u] @ self.resp[T]
        r = s_wide - mu
        L = np.linalg.cholesky(C)
        dw = np.linalg.solve(L, d); rw = np.linalg.solve(L, r)
        I = float(dw @ dw)
        return float(dw @ rw) / I, 1 / math.sqrt(I)

    def chain(self, S, templates):
        u, Su, c2 = self.fit(S[:NC])
        return {T: self.amp(u, Su, S[2 * NC:], T) for T in templates}
