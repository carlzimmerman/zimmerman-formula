"""FCP1B step 1: two point bodies in one zone of push, weak pull. Two methods of this program's own, no Legendre series.
LAYER: on the edge of the zone phi = 0 and |grad phi| = E0, so the edge acts on the inside like a thin skin of even charge -E0/(4 pi): phi = sum Q/|x-xi| - E0/(4 pi) int dS/|x-y|, and phi = 0 on the skin fixes its shape. Skin = spline r(u) round the point between the bodies; Newton on phi at the nodes.
GRID: w = phi - sum Q/|x-xi| is smooth; Laplace w = 0 on a grid in cylinder coordinates inside the zone (cut cells at the edge), w = -sum Q/|x-xi| on the edge; the edge moves until |grad phi| = E0.
Units E0 = 1, Q1 + Q2 = 1, R_i = sqrt(Q_i). J = -1/2 sum Q_i (w_i + Q_j/d) + V/(8 pi), self-energies left out; apart J = 2/3 (Q1^1.5 + Q2^1.5).
python3 -B fcp1b_two.py layer | grid | table. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
np.seterr(all='ignore')                                   # this numpy build raises false flags in matrix products
from scipy.special import ellipkm1
from scipy.interpolate import CubicSpline
from numpy.polynomial.legendre import leggauss          # only Gauss points for integrals
HERE = os.path.dirname(os.path.abspath(__file__)); LOG = []
def P(s=""): print(s, flush=True); LOG.append(s)
def nodes(N, w=.35):
    """angles 0..pi, closer together near the waist"""
    t = np.linspace(-1, 1, N); a = np.arcsinh(math.pi / 2 / w); return math.pi / 2 + w * np.sinh(a * t)
def spl(U, r): z = np.zeros(np.shape(r)[1:]); return CubicSpline(U, r, bc_type=((1, z), (1, z)))
class Layer:
    def __init__(s, N=49, nq=28, pw=3):
        s.U = nodes(N); s.N = N; g, w = leggauss(nq); g, w = (g + 1) / 2, w / 2; uq, wq = [], []
        for i, ui in enumerate(s.U):                      # from each node to both sides, points crowding at the node; each side in 3 pieces
            a, b = [], []
            for L in (-ui, math.pi - ui):
                if abs(L) < 1e-12: a.append(np.full(3 * nq, ui)); b.append(np.zeros(3 * nq)); continue
                e = np.array([0, .12, .45, 1.])
                for k in range(3):
                    if k == 0: a.append(ui + L * e[1] * g ** pw); b.append(abs(L) * e[1] * pw * g ** (pw - 1) * w)
                    else: a.append(ui + L * (e[k] + (e[k + 1] - e[k]) * g)); b.append(abs(L) * (e[k + 1] - e[k]) * w)
            uq.append(np.concatenate(a)); wq.append(np.concatenate(b))
        s.uq, s.wq = np.array(uq), np.array(wq); I = np.eye(N); S = spl(s.U, I); s.B, s.dB = S(s.uq), S(s.uq, 1); s.Sq, s.Cq = np.sin(s.uq), np.cos(s.uq)
        x, wx = leggauss(16); e = np.linspace(0, math.pi, 61); s.uf = (e[:-1, None] + np.diff(e)[:, None] * (x + 1) / 2).ravel(); s.wf = (np.diff(e)[:, None] * wx / 2).ravel(); s.Bf, s.dBf = S(s.uf), S(s.uf, 1)
    def set(s, q, d): s.Q = np.array([q, 1 - q]); s.R = np.sqrt(s.Q); s.d = d; z1 = -d * s.R[0] / s.R.sum(); s.z = np.array([z1, z1 + d]); return s
    def phi(s, r):
        """phi at the nodes"""
        rq, dq = s.B @ r, s.dB @ r; rh, z = rq * s.Sq, rq * s.Cq; ds = np.sqrt(rq ** 2 + dq ** 2); r0, z0 = (r * np.sin(s.U))[:, None], (r * np.cos(s.U))[:, None]; D = np.maximum((rh + r0) ** 2 + (z - z0) ** 2, 1e-200); m1 = np.clip(((rh - r0) ** 2 + (z - z0) ** 2) / D, 1e-30, 1.); K = ellipkm1(m1)
        lay = (rh * ds * K / np.sqrt(D) * s.wq).sum(1) / math.pi                      # (1/(4 pi)) 2 pi rh ds (2/pi) K / sqrt(D)
        pt = sum(Q / np.hypot(r0[:, 0], z0[:, 0] - z) for Q, z in zip(s.Q, s.z)); return pt - lay
    def solve(s, r, it=30, tol=1e-11):
        for k in range(it):
            f = s.phi(r); 
            if np.abs(f).max() < tol: break
            J = np.empty((s.N, s.N)); h = 1e-6
            for j in range(s.N): e = np.zeros(s.N); e[j] = h; J[:, j] = (s.phi(r + e) - s.phi(r - e)) / (2 * h)
            st = np.linalg.solve(J, -f); lam = min(1., .3 / np.max(np.abs(st) / r)); r = r + lam * st
            if not np.isfinite(r).all() or r.min() < 1e-3: return None
        return r if np.abs(s.phi(r)).max() < 1e-8 else None
    def read(s, r):
        """pushes on 1 and 2 (away from the other, over Q1 Q2/d^2), J, area over 4 pi, waist"""
        rq, dq = s.Bf @ r, s.dBf @ r; rh, z = rq * np.sin(s.uf), rq * np.cos(s.uf); dS = 2 * math.pi * rh * np.sqrt(rq ** 2 + dq ** 2) * s.wf; w = [-(dS / np.hypot(rh, z - zi)).sum() / 4 / math.pi for zi in s.z]; Ez = [-(dS * (zi - z) / np.hypot(rh, z - zi) ** 3).sum() / 4 / math.pi for zi in s.z]; q1, q2 = s.Q; F0 = q1 * q2 / s.d ** 2
        V = (2 * math.pi / 3 * rq ** 3 * np.sin(s.uf) * s.wf).sum(); J = -.5 * (q1 * (w[0] + q2 / s.d) + q2 * (w[1] + q1 / s.d)) + V / 8 / math.pi
        return np.array([1 - q1 * Ez[0] / F0, 1 + q2 * Ez[1] / F0, J, dS.sum() / 4 / math.pi, rh[np.abs(s.uf - math.pi / 2) < 1.2].min()])
Jap = lambda q: 2 / 3 * (q ** 1.5 + (1 - q) ** 1.5)
def start(L, q, d):
    """first guess for small d: a ball of the whole charge round the charge's middle"""
    zc = q * L.z[0] + (1 - q) * L.z[1]; c = np.cos(L.U); return zc * c + np.sqrt(1 - zc ** 2 * (1 - c ** 2))
def track(L, q, S):
    """joined zones along rising s = d/(R1+R2); stops where none is found"""
    out = []; r = None; R = math.sqrt(q) + math.sqrt(1 - q); prev = []
    for s in S:
        L.set(q, s * R); g = start(L, q, s * R) if not prev else prev[-1][1] if len(prev) < 2 else prev[-1][1] + (s - prev[-1][0]) / (prev[-1][0] - prev[-2][0]) * (prev[-1][1] - prev[-2][1])
        r = L.solve(g); 
        if r is None and prev: r = L.solve(prev[-1][1])
        if r is None: break
        prev.append((s, r)); out.append(np.r_[s, L.read(r)])
    return np.array(out), prev
# ---- grid
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
class Grid:
    def __init__(s, n, q, d, U):
        """n grid steps per unit length"""
        s.h = 1. / n; s.q, s.d, s.U = q, d, U; s.Q = np.array([q, 1 - q]); R = np.sqrt(s.Q); z1 = -d * R[0] / R.sum(); s.z = np.array([z1, z1 + d]); s.z0 = -(d + 1.3) - .37 * s.h; s.nz = int(2 * (d + 1.3) * n) + 2; s.nr = int(1.35 * n) + 2; s.Z = s.z0 + s.h * np.arange(s.nz); s.RH = s.h * np.arange(s.nr)
    def bc(s, rh, z): return -sum(Q / np.hypot(rh, z - zi) for Q, zi in zip(s.Q, s.z))
    def w(s, r):
        """solve Laplace w = 0 in the zone r(u)"""
        S = spl(s.U, r); h = s.h; A, B = np.meshgrid(s.RH, s.Z, indexing="ij"); lev = lambda rh, z: S(np.arctan2(rh, z)) - np.hypot(rh, z); L = lev(A, B); ins = L > 1e-9; idx = -np.ones(ins.shape, int); n = ins.sum(); idx[ins] = np.arange(n); I, K = np.nonzero(ins); rh, z = s.RH[I], s.Z[K]; diag = np.zeros(n); rhs = np.zeros(n); rows, cols, val = [], [], []
        def arm(di, dk):
            """length of the arm to the edge or neighbour, index of the neighbour (-1: the edge), edge value"""
            i, k = I + di, K + dk; m = i < 0; i = np.abs(i); inside = ins[i, k]; a = np.full(n, h); o = ~inside; v = np.zeros(n)
            if o.any():
                lo, hi = np.zeros(o.sum()), np.ones(o.sum())
                for _ in range(45): c = .5 * (lo + hi); g = lev(rh[o] + di * h * c, z[o] + dk * h * c) > 0; lo, hi = np.where(g, c, lo), np.where(g, hi, c)
                c = np.maximum(.5 * (lo + hi), 1e-6); a[o] = c * h; v[o] = s.bc(rh[o] + di * a[o], z[o] + dk * a[o])
            return a, np.where(inside, idx[i, k], -1), v
        def add(c, j, v):
            nonlocal rhs; k = j >= 0; rows.append(np.flatnonzero(k)); cols.append(j[k]); val.append(c[k]); rhs -= np.where(k, 0, c * v)
        a, ja, va = arm(0, -1); b, jb, vb = arm(0, 1); add(2 / a / (a + b), ja, va); add(2 / b / (a + b), jb, vb); diag -= 2 / a / b
        a, ja, va = arm(-1, 0); b, jb, vb = arm(1, 0); ax = I == 0; rr = np.where(ax, 1., rh)
        ca = np.where(ax, 0., 2 / a / (a + b) - b / a / (a + b) / rr); cb = np.where(ax, 4 / b ** 2, 2 / b / (a + b) + a / b / (a + b) / rr); cd = np.where(ax, -4 / b ** 2, -2 / a / b + (b - a) / a / b / rr); add(ca, ja, va); add(cb, jb, vb); diag += cd
        M = coo_matrix((np.concatenate(val + [diag]), (np.concatenate(rows + [np.arange(n)]), np.concatenate(cols + [np.arange(n)]))), shape=(n, n)).tocsc(); x = splu(M).solve(rhs); W = np.full(ins.shape, np.nan); W[ins] = x; s.W = W; s.S = S; return W
    def at(s, rh, z):
        """biquadratic value from the 3 by 3 nodes round the nearest one"""
        i = np.rint(rh / s.h).astype(int); k = np.rint((z - s.z0) / s.h).astype(int); a, b = rh / s.h - i, (z - s.z0) / s.h - k; q = lambda t: (t * (t - 1) / 2, 1 - t * t, t * (t + 1) / 2); o = 0
        for u, ca in zip((-1, 0, 1), q(a)):
            for v, cb in zip((-1, 0, 1), q(b)): o = o + ca * cb * s.W[np.abs(i + u), k + v]
        return o
    def edge(s, r):
        """|grad phi| at the nodes, from 4 points along the inward normal (the edge and 2.2, 4.4, 6.6 steps)"""
        s.w(r); u = s.U; dr = s.S(u, 1); rh, z = r * np.sin(u), r * np.cos(u); tr, tz = dr * np.sin(u) + r * np.cos(u), dr * np.cos(u) - r * np.sin(u); t = np.hypot(tr, tz); nr, nz = -tz / t, tr / t; nr[0] = nr[-1] = 0.; D = 2.2 * s.h; f = [s.bc(rh, z)] + [s.at(rh - j * D * nr, z - j * D * nz) for j in (1, 2, 3)]; dw = (11 * f[0] - 18 * f[1] + 9 * f[2] - 2 * f[3]) / (6 * D); g = -sum(Q * (rh * nr + (z - zi) * nz) / np.hypot(rh, z - zi) ** 3 for Q, zi in zip(s.Q, s.z)); return -(g + dw), nr * np.sin(u) + nz * np.cos(u)
    def solve(s, r, it=60, tol=2e-7):
        """the edge moves out where the slope is above E0: Anderson mixing"""
        X, F = [], []
        for k in range(it):
            g, c = s.edge(r); f = .12 * (g - 1) / np.maximum(c, .2); X.append(r); F.append(f)
            if np.abs(g - 1).max() < tol: break
            m = min(k, 12)
            if m == 0: r = r + f
            else: dF = np.array([F[-1] - F[-2 - j] for j in range(m)]).T; dX = np.array([X[-1] - X[-2 - j] for j in range(m)]).T; c_ = np.linalg.lstsq(dF, f, rcond=1e-9)[0]; r = r + f - (dX + dF) @ c_
        s.err = np.abs(g - 1).max(); s.it = k; return r
    def read(s, r):
        s.w(r); h = s.h; q1, q2 = s.Q; F0 = q1 * q2 / s.d ** 2; O = np.zeros(1); e = 2 * h; w = [float(s.at(O, O + zi)[0]) for zi in s.z]; dz = [float((8 * (s.at(O, O + zi + e) - s.at(O, O + zi - e)) - (s.at(O, O + zi + 2 * e) - s.at(O, O + zi - 2 * e)))[0] / 12 / e) for zi in s.z]; x, wx = leggauss(400); u = (x + 1) * math.pi / 2; V = (2 * math.pi / 3 * s.S(u) ** 3 * np.sin(u) * wx * math.pi / 2).sum(); J = -.5 * (q1 * (w[0] + q2 / s.d) + q2 * (w[1] + q1 / s.d)) + V / 8 / math.pi
        return np.array([1 + q1 * dz[0] / F0, 1 - q2 * dz[1] / F0, J])                      # force on 1 along -z is Q1 (Q2/d^2 + dw/dz)
if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "layer":
        P("Layer method: push over Q1 Q2/d^2 on body 1 and body 2, J over J of two zones apart, charge of the skin over Q1+Q2, narrowest radius near the middle")
        for N in (49, 73):
            L = Layer(N)
            for q in (.5, .8):
                S = np.r_[.1, .2, .25, .3, .4, .5, .6, .7, .75, .8, .85, .9, .95, 1., 1.02, 1.04, 1.05, 1.06, np.arange(1.064, 1.16, .004)]; o, _ = track(L, q, S)
                for x in o: P(f"  N {N} share {q:g} s {x[0]:.3f}: push {x[1]:.4f} {x[2]:.4f}; J/J_apart {x[3] / Jap(q):.5f}; skin {x[4]:.6f}; waist {x[5]:.3f}")
                k = np.flatnonzero(o[:, 3] > Jap(q)); P(f"  N {N} share {q:g}: joined zone found up to s = {o[-1, 0]:.3f}; its J is the lower one up to s = " + (f"{np.interp(Jap(q), o[k[0] - 1:k[0] + 1, 3], o[k[0] - 1:k[0] + 1, 0]):.4f}" if len(k) else "the last one found"))
                R = math.sqrt(q) + math.sqrt(1 - q)
                for s0 in (.5, .95):                       # push from the change of J with distance
                    t, _ = track(L, q, [.3, s0 - .005, s0 + .005]); f, _ = track(L, q, [.3, s0]); P(f"  N {N} share {q:g} s {s0}: push from the change of J over the direct one {-(t[2, 3] - t[1, 3]) / (.01 * R) / (f[1, 1] * q * (1 - q) / (s0 * R) ** 2):.5f}")
    if mode == "grid":
        P("Grid method: push over Q1 Q2/d^2 on body 1 and body 2, J over J apart; n grid steps per unit length (the zone of the whole charge has radius 1)")
        for n in [int(x) for x in sys.argv[2:]]:
            for q in (.5, .8):
                R = math.sqrt(q) + math.sqrt(1 - q); U = nodes(41, .45); r = None
                for s in (.25, .5, .75, .95):
                    g = Grid(n, q, s * R, U); L_ = type("o", (), dict(z=g.z, U=U)); r0 = start(L_, q, s * R) if r is None else r; r = g.solve(r0); x = g.read(r); P(f"  n {n} share {q:g} s {s:g}: push {x[0]:.4f} {x[1]:.4f}; J/J_apart {x[2] / Jap(q):.5f}; largest error of the edge pull {g.err:.1e} after {g.it} moves")
    if mode == "table":
        QS = np.r_[.5, .6, .7, .8, .87, .92, .95, .97, .98, .99]; SS = np.r_[np.arange(.05, 1.0001, .05), np.arange(1.01, 1.12, .005)]; T = np.full((len(QS), len(SS)), np.nan); SC = np.zeros(len(QS)); L = Layer(61)
        for i, q in enumerate(QS):
            o, _ = track(L, q, SS); T[i, :len(o)] = .5 * (o[:, 1] + o[:, 2]); k = np.flatnonzero(o[:, 3] > Jap(q)); SC[i] = np.interp(Jap(q), o[k[0] - 1:k[0] + 1, 3], o[k[0] - 1:k[0] + 1, 0]) if len(k) else o[-1, 0]; P(f"  share {q:g}: push at s 0.25 0.5 0.75 0.95 1.0: " + " ".join(f"{np.interp(v, o[:, 0], o[:, 1]):.4f}" for v in (.25, .5, .75, .95, 1.)) + f"; found to s {o[-1, 0]:.3f}; lower J to s {SC[i]:.4f}{'' if len(k) else ' (last found)'}; push there {np.interp(SC[i], o[:, 0], o[:, 1]):.3f}")
        np.savez(os.path.join(HERE, "fcp1b_two.npz"), q=QS, s=SS, push=T, sc=SC)
    open(os.path.join(HERE, f"fcp1b_two_{mode}.out"), "w").write("\n".join(LOG) + "\n")
