#!/usr/bin/env python3
"""HEQ3 Q3: two halos and the push that ends by itself. Lowest J of the smooth form on an axis-symmetric net of triangles, from two starts: two zones, and one joined zone.
Units a0 = 1, 4 pi G = 1, r in sqrt(G M/a0) of the larger galaxy.    python3 -B heq3_two.py [ratio] [net step] [distances in R1 + R2, comma separated] -> prints; heq3_two.sh gathers the runs.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled (none enters)."""
import sys
import numpy as np
from scipy.optimize import brentq
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import splu

RC, SOFT = 5.88, 1.


def pE(E):
    return E * E / (1 + E) - E + np.log1p(E)


class Halo:
    """halo at rest on the law out to RC rims-units of its own ordinary mass m"""

    def __init__(s, m, z):
        s.m, s.z, s.rc, s.a = m, z, RC * np.sqrt(m), SOFT * np.sqrt(m)
        x = np.linspace(0, s.rc, 4001)
        s.x, F = x, x * x * s.D(x)
        s.Q = 4 * np.pi * F[-1]
        s.rho = np.gradient(F, x) / np.maximum(x, 1e-9) ** 2
        k = int(np.searchsorted(x, .3 * np.sqrt(m)))
        s.rho[:k] = 3 * F[k] / x[k] ** 3

    def D(s, r):
        q = np.minimum(r, s.rc)
        gb = s.m * q / (q * q + s.a ** 2) ** 1.5
        g = (gb + np.sqrt(gb * gb + 4 * gb)) / 2
        return g / (1 + g) * (q / np.maximum(r, 1e-12)) ** 2

    def end(s, E0):
        return brentq(lambda r: s.D(r) - E0 / (1 + E0), .2 * s.rc, 1e4)

    def alone(s, r, E0):
        """the push's potential of this halo alone, zero beyond its end"""
        R = s.end(E0)
        t = np.linspace(1e-6, R, 6001)
        y = s.D(t) / (1 - s.D(t))
        u = np.append(np.cumsum(((y[1:] + y[:-1]) / 2 * np.diff(t))[::-1])[::-1], 0)
        return np.interp(r, t, u, right=0.)


class Net:
    def __init__(s, h1, h2, h, rad):
        lo, hi = h1.z - h * round(rad / h), h2.z + rad
        nz, nr = int(np.ceil((hi - lo) / h)), int(np.ceil(rad / h))
        s.z, s.r = lo + h * np.arange(nz + 1), h * np.arange(nr + 1)
        R, Z = np.meshgrid(s.r, s.z)
        s.R, s.Z, s.N = R.ravel(), Z.ravel(), R.size
        i = np.arange(s.N).reshape(R.shape)
        a, b, c, d = i[:-1, :-1].ravel(), i[:-1, 1:].ravel(), i[1:, :-1].ravel(), i[1:, 1:].ravel()
        odd = (np.add.outer(np.arange(nz), np.arange(nr)) % 2).ravel().astype(bool)
        T = np.concatenate([np.stack([a, b, np.where(odd, d, c)], 1), np.stack([d, c, np.where(odd, a, b)], 1)])
        s.T = T
        x, y = s.R[T], s.Z[T]
        det = (x[:, 1] - x[:, 0]) * (y[:, 2] - y[:, 0]) - (x[:, 2] - x[:, 0]) * (y[:, 1] - y[:, 0])
        s.gr = np.stack([y[:, 1] - y[:, 2], y[:, 2] - y[:, 0], y[:, 0] - y[:, 1]], 1) / det[:, None]
        s.gz = np.stack([x[:, 2] - x[:, 1], x[:, 0] - x[:, 2], x[:, 1] - x[:, 0]], 1) / det[:, None]
        s.w = np.abs(det) / 2 * 2 * np.pi * x.mean(1)
        s.m = np.zeros(s.N)
        for k in range(3):
            np.add.at(s.m, T[:, k], np.abs(det) / 6 * 2 * np.pi * (x.sum(1) + x[:, k]) / 4)
        s.free = (s.R < s.r[-1] - h / 2) & (s.Z > s.z[0] + h / 2) & (s.Z < s.z[-1] - h / 2)
        s.k = np.flatnonzero(s.free)
        s.I, s.J = np.repeat(T, 3, 1).ravel(), np.tile(T, (1, 3)).ravel()
        s.q = []
        for H in (h1, h2):
            d_ = np.hypot(s.R, s.Z - H.z)
            q = np.interp(d_, H.x, H.rho, right=0.)
            s.q.append(q * H.Q / (q * s.m).sum())
        s.d = [np.hypot(s.R, s.Z - H.z) for H in (h1, h2)]

    def grad(s, u):
        U = u[s.T]
        return (U * s.gr).sum(1), (U * s.gz).sum(1)

    def cost(s, u, b, e):
        a, c = s.grad(u)
        y = np.hypot(a, c)
        return float((s.w * (y - np.log1p(y))).sum() + (s.m * (b * u * u / (u * u + e * e) - (s.q[0] + s.q[1]) * u)).sum())

    def rest(s, u, b, e, tol=1e-9, nmax=400):
        """goes downhill in J: each step solves the problem with the slopes held (J never rises), then plain Newton steps where they lower J"""
        q = s.m * (s.q[0] + s.q[1])
        J, over = s.cost(u, b, e), 2.
        for it in range(nmax):
            a, c = s.grad(u)
            y = np.hypot(a, c)
            C = s.w / (1 + y)
            if it >= 12:
                t = -1 / ((1 + y) ** 2 * np.maximum(y, 1e-12))
                B = s.w * t
                sl = a[:, None] * s.gr + c[:, None] * s.gz
                E = C[:, None, None] * (s.gr[:, :, None] * s.gr[:, None, :] + s.gz[:, :, None] * s.gz[:, None, :]) + B[:, None, None] * sl[:, :, None] * sl[:, None, :]
                G = np.bincount(s.T.ravel(), (C[:, None] * sl).ravel(), s.N)
                G = G + s.m * 2 * b * u * e * e / (u * u + e * e) ** 2 - q
                M = coo_matrix((E.ravel(), (s.I, s.J)), shape=(s.N, s.N)).tocsc() + diags(s.m * 2 * b * e * e * (e * e - 3 * u * u) / (u * u + e * e) ** 3, format="csc")
                du = np.zeros(s.N)
                try:
                    du[s.k] = splu(M[s.k][:, s.k].tocsc()).solve(-G[s.k])
                except RuntimeError:
                    du[:] = np.nan
                n, good = u + du, False
                for f in (1., .5, .25):
                    n = u + f * du
                    Jn = s.cost(n, b, e)
                    if Jn <= J + 1e-10 * abs(J):
                        good = True
                        break
                if good:
                    m = np.abs(n - u).max()
                    u, J = n, Jn
                    if m < tol:
                        return u, J, it
                    continue
            E = C[:, None, None] * (s.gr[:, :, None] * s.gr[:, None, :] + s.gz[:, :, None] * s.gz[:, None, :])
            M = coo_matrix((E.ravel(), (s.I, s.J)), shape=(s.N, s.N)).tocsc() + diags(s.m * 2 * b * e * e / (u * u + e * e) ** 2, format="csc")
            n = np.zeros(s.N)
            n[s.k] = splu(M[s.k][:, s.k].tocsc()).solve(q[s.k])
            m = np.abs(n - u).max()
            Jn = s.cost(n, b, e)
            for f in (over, 1.5):  # a longer step along the same line, if J is lower there
                if f > 1.5 or over > 1.5:
                    t = u + f * (n - u)
                    Jt = s.cost(t, b, e)
                    if Jt < Jn:
                        n, Jn, over = t, Jt, min(f * 1.5, 40.)
                        break
            else:
                over = 2.
            u, J = n, Jn
            if m < tol:
                break
        return u, J, it

    def push(s, u, which):
        """push on one halo's charge along the axis, positive toward larger z"""
        _, c = s.grad(u)
        return -float((s.w * s.q[which][s.T].mean(1) * c).sum())


if __name__ == "__main__":
    ratio = float(sys.argv[1]) if len(sys.argv) > 1 else 1.
    h = float(sys.argv[2]) if len(sys.argv) > 2 else .2
    fr = [float(x) for x in sys.argv[3].split(",")] if len(sys.argv) > 3 else [.9, 1., 1.1, 1.2, 1.3, 1.4, 1.5]
    b = float(sys.argv[4]) if len(sys.argv) > 4 else 7.834e-4
    E0 = brentq(lambda E: pE(E) - b, 1e-9, 50)
    e = (float(sys.argv[5]) if len(sys.argv) > 5 else 2.) * h * E0
    A, B = Halo(1., 0.), Halo(1. / ratio, 0.)
    R1, R2 = A.end(E0), B.end(E0)
    print(f"mass ratio {ratio:g}, cost {b:g}, net step {h:g}, smooth width e {e:.4f}; ends of the zones alone R1 {R1:.2f}, R2 {R2:.2f}")
    print("d/(R1+R2) | J two zones | J joined | lower | u between, two / joined (in e) | push over cold pull between them, two / joined")
    for f in fr:
        d = h * round(f * (R1 + R2) / h)
        h1, h2 = Halo(1., 0.), Halo(1. / ratio, d)
        s = Net(h1, h2, h, 1.4 * R1)
        two = np.maximum(h1.alone(s.d[0], E0), h2.alone(s.d[1], E0))
        a = s.rest(two, b, e)
        w = s.rest(h1.alone(s.d[0], E0 / 3) + h2.alone(s.d[1], E0 / 3), b / 10, e)[0]
        w = s.rest(w, b / 3, e)[0]
        c = s.rest(w, b, e)
        ax = np.flatnonzero((s.R < h / 2) & (s.Z > 0) & (s.Z < d))
        pull = h1.Q * h2.Q / (4 * np.pi * d * d)
        o = [(x[0][ax].min() / e, s.push(x[0], 1) / pull) for x in (a, c)]
        same = abs(a[1] - c[1]) < 1e-7 * abs(a[1])
        print(f"{d / (R1 + R2):5.3f} | {a[1]:.5f} | {c[1]:.5f} | {'same state' if same else 'two zones' if a[1] < c[1] else 'joined'} | {o[0][0]:.2f} / {o[1][0]:.2f} | {o[0][1]:.3f} / {o[1][1]:.3f}   (steps {a[2]}, {c[2]})", flush=True)
