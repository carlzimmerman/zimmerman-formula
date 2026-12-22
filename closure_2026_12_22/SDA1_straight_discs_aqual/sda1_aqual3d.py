"""SDA1 step 2a: pull on a galaxy from its neighbours in the AQUAL equation itself, and in the QUMOND form on the same shells. Known answers: python3 -B sda1_aqual3d.py
Units a0 and Mpc; q_j = G M_j/a0 [Mpc^2]. phi = Sum c_i,lm Y_lm, linear in ln r between shells. Minimum of E = Int e(|grad phi|) dV + 4 pi Sum q_j phi(x_j) - background; own mass = flux through the inner sphere; phi = 0 on the outer one.
Pull on the galaxy from momentum: a = -(1/(4 pi q1)) Oint [mu d_n phi grad phi - e n] dS over any sphere that holds only the galaxy. Neighbours are smoothed over the angular resolution, the same way in both forms."""
from sda1_laws import *
from scipy.special import lpmv, gammaln
np.seterr(all="ignore")                                                # this Mac's matmul raises empty warnings; every result is checked to be finite instead
class Shells:
    def __init__(s, lmax=12, dl=0.14, r0=0.003, r1=50.0, nth=None):
        s.lmax = lmax; s.nr = int(round(math.log(r1 / r0) / dl)) + 1; s.s = np.linspace(math.log(r0), math.log(r1), s.nr); s.r = np.exp(s.s); s.d = s.s[1] - s.s[0]; nt = nth or int(1.5 * (lmax + 1)) + 1; np_ = 2 * nt
        c, wc = np.polynomial.legendre.leggauss(nt); f = 2 * math.pi * (np.arange(np_) + 0.5) / np_; C, F = [a.ravel() for a in np.meshgrid(c, f, indexing="ij")]; s.w = (wc[:, None] * np.ones(np_)).ravel() * 2 * math.pi / np_; S = np.sqrt(1 - C * C)
        s.n = np.stack([S * np.cos(F), S * np.sin(F), C], -1); s.et = np.stack([C * np.cos(F), C * np.sin(F), -S], -1); s.ef = np.stack([-np.sin(F), np.cos(F), 0 * F], -1); s.l = np.concatenate([[l] * (2 * l + 1) for l in range(lmax + 1)])
        s.Y = s.ylm(C, F); h = 1e-5; th = np.arccos(C); s.Yt = (s.ylm(np.cos(th + h), F) - s.ylm(np.cos(th - h), F)) / (2 * h); s.Yf = (s.ylm(C, F + h) - s.ylm(C, F - h)) / (2 * h) / S[:, None]
        g = 0.5 - 0.5 / math.sqrt(3); s.u = np.array([g, 1 - g]); s.sg = (s.s[:-1, None] + s.u * s.d).ravel(); s.rg = np.exp(s.sg); s.ig = np.repeat(np.arange(s.nr - 1), 2); s.ug = np.tile(s.u, s.nr - 1); s.wg = 0.5 * s.d * s.rg                     # Int |grad|^2 dV = Int [(d_s)^2 + (ang)^2] r ds dOmega
    def ylm(s, c, f):
        o = []
        for l in range(s.lmax + 1):
            for m in range(-l, l + 1):
                a = abs(m); N = math.sqrt((2 * l + 1) / (4 * math.pi) * math.exp(gammaln(l - a + 1) - gammaln(l + a + 1))) * (math.sqrt(2) if m else 1) * (-1) ** a; o.append(N * lpmv(a, l, c) * (np.cos(a * f) if m >= 0 else np.sin(a * f)))
        return np.array(o).T
    def smooth(s, X, q):
        """multipoles of the neighbours, damped at the angular resolution"""
        r = np.linalg.norm(X, axis=1); n = X / r[:, None]; k = s.l * (s.l + 1); return r, s.ylm(n[:, 2], np.arctan2(n[:, 1], n[:, 0])) * np.exp(-2.0 * k / (s.lmax * (s.lmax + 1)))[None] * q[:, None]
    def grad(s, c):
        """(radial, theta, phi) parts of grad phi at the Gauss spheres [sphere, angle]"""
        ds = (c[s.ig + 1] - c[s.ig]) / s.d; v = c[s.ig] * (1 - s.ug)[:, None] + c[s.ig + 1] * s.ug[:, None]; R = 1 / s.rg[:, None]; return ds @ s.Y.T * R, v @ s.Yt.T * R, v @ s.Yf.T * R
    def back(s, a, b, c_):
        """transpose of grad with the volume weight r^3 ds dOmega"""
        W = (0.5 * s.d * s.rg ** 2)[:, None] * s.w; ds = (a * W) @ s.Y / s.d; v = (b * W) @ s.Yt + (c_ * W) @ s.Yf; o = np.zeros((s.nr, s.Y.shape[1])); np.add.at(o, s.ig + 1, ds + s.ug[:, None] * v); np.add.at(o, s.ig, -ds + (1 - s.ug)[:, None] * v); return o
    def load(s, q1, X, q, nb=0.0):
        o = np.zeros((s.nr, s.Y.shape[1])); o[0, 0] += 4 * math.pi * q1 / math.sqrt(4 * math.pi)
        if len(q): r, A = s.smooth(X, q); t = np.clip((np.log(r) - s.s[0]) / s.d, 0, s.nr - 1.001); i = t.astype(int); t = t - i; np.add.at(o, i, 4 * math.pi * A * (1 - t)[:, None]); np.add.at(o, i + 1, 4 * math.pi * A * t[:, None])
        if nb: w = 0.5 * s.d * s.rg ** 3 * 4 * math.pi * nb * math.sqrt(4 * math.pi); np.add.at(o[:, 0], s.ig, -w * (1 - s.ug)); np.add.at(o[:, 0], s.ig + 1, -w * s.ug)
        return o                                                       # E = Int e dV + <load, c>
    def aqual(s, law, q1, X, q, nb=0.0, tol=1e-7, c0=None, floor=1e-7, full=False):
        l = LAW[law]; J = s.load(q1, X, q, nb); qt = q1 + (q.sum() if len(q) else 0); c = np.zeros((s.nr, s.Y.shape[1])) if c0 is None else c0.copy(); vol = (0.5 * s.d * s.rg ** 3)[:, None] * s.w
        if c0 is None: c[:, 0] = math.sqrt(4 * math.pi) * math.sqrt(q1) * (s.s - s.s[-1]); 
        ll = (s.l * (s.l + 1)).astype(float); lu = np.unique(s.l); en = lambda g: float((l.e(g) * vol).sum())
        G = s.grad(c); x = np.sqrt(G[0] ** 2 + G[1] ** 2 + G[2] ** 2); E = en(x) + float((J * c).sum()); hist = []
        for it in range(60):
            m = l.mu(x + floor); L = l.L(x + floor); R = s.back(m * G[0], m * G[1], m * G[2]) + J; R[-1] = 0; n = [g / (x + floor) for g in G]
            mr = ((m * (1 + L * n[0] ** 2)) @ s.w) / (4 * math.pi); mt = ((m * (1 + 0.5 * L * (n[1] ** 2 + n[2] ** 2))) @ s.w) / (4 * math.pi); Pi = []
            for k in lu:
                A = np.zeros((s.nr, s.nr)); a, b = s.wg * mr / s.d ** 2, s.wg * mt * k * (k + 1); i, u = s.ig, s.ug
                np.add.at(A, (i, i), a + b * (1 - u) ** 2); np.add.at(A, (i + 1, i + 1), a + b * u * u); np.add.at(A, (i, i + 1), -a + b * u * (1 - u)); np.add.at(A, (i + 1, i), -a + b * u * (1 - u)); Pi.append(np.linalg.inv(A[:-1, :-1]))
            def pre(r):
                z = np.zeros_like(r)
                for k in lu: j = s.l == k; z[:-1, j] = Pi[k] @ r[:-1, j]
                return z
            def H(p):
                g = s.grad(p); dot = L * (n[0] * g[0] + n[1] * g[1] + n[2] * g[2]); o = s.back(*[m * (g[k] + n[k] * dot) for k in range(3)]); o[-1] = 0; return o
            d = np.zeros_like(c); r = -R; z = pre(r); p = z.copy(); rz = rz0 = float((r * z).sum())
            for cg in range(60):
                q_ = H(p); al = rz / float((p * q_).sum()); d += al * p; r -= al * q_; z = pre(r); rn = float((r * z).sum()); 
                if rn < 1e-4 * rz0: break
                p = z + rn / rz * p; rz = rn
            t, sl = 1.0, float((R * d).sum())
            while True:
                G1 = s.grad(c + t * d); x1 = np.sqrt(G1[0] ** 2 + G1[1] ** 2 + G1[2] ** 2); E1 = en(x1) + float((J * (c + t * d)).sum())
                if E1 <= E + 1e-4 * t * sl + 1e-13 * abs(E) or t < 1e-4: break
                t /= 2
            c, G, x, E = c + t * d, G1, x1, E1; hist.append(-sl)
            if -sl < tol ** 2 * hist[0] or -sl < 1e-11 * abs(E) or t < 1e-4: break
        assert np.isfinite(c).all() and np.isfinite(E)
        F = s.force(l, G, x) / q1; return (F, it + 1, c) if full else F
    def force(s, l, G, x):
        """pull times q1 through every Gauss sphere [sphere, 3]"""
        m = l.mu(x); g = G[0][..., None] * s.n + G[1][..., None] * s.et + G[2][..., None] * s.ef; T = (m * G[0])[..., None] * g - l.e(x)[..., None] * s.n; return -(T * s.w[None, :, None]).sum(1) * (s.rg ** 2)[:, None] / (4 * math.pi)
    def qumond(s, law, q1, X, q, nb=0.0):
        """total pull (Newton + extra) of the same smoothed neighbours in the QUMOND form"""
        rj, A = s.smooth(X, q); c = np.zeros((len(s.rg), s.Y.shape[1])); dc = np.zeros_like(c)
        lo = np.minimum(s.rg[:, None], rj); hi = np.maximum(s.rg[:, None], rj); ins = s.rg[:, None] < rj; lg = np.log(lo / hi)
        for k in range(s.lmax + 1): j = s.l == k; K = -4 * math.pi / (2 * k + 1) * np.exp(k * lg) / hi; c[:, j] = K @ A[:, j]; dc[:, j] = (K * np.where(ins, k, -(k + 1))) @ A[:, j]
        R = 1 / s.rg[:, None]; g = [-(dc @ s.Y.T) * R, -(c @ s.Yt.T) * R, -(c @ s.Yf.T) * R]; g[0] = g[0] - (q1 * R ** 2) + 4 * math.pi / 3 * nb * s.rg[:, None]; x = np.sqrt(g[0] ** 2 + g[1] ** 2 + g[2] ** 2); W = LAW[law].W(np.maximum(x, 1e-12))
        F = W[..., None] * (g[0][..., None] * s.n + g[1][..., None] * s.et + g[2][..., None] * s.ef); h = ((F - 3 * s.n * (W * g[0])[..., None]) * s.w[None, :, None]).sum(1) / (4 * math.pi); return (h * 0.5 * s.d).sum(0) + (q[:, None] * X / rj[:, None] ** 3).sum(0)
def mean_pull(S, F, rmin):
    """mean over spheres from 0.02 Mpc (or a fifth of the nearest neighbour) to half the nearest neighbour; and its spread"""
    k = (S.rg < 0.5 * rmin) & (S.rg > 0.1 * rmin); return F[k].mean(0), F[k].std(0)
if __name__ == "__main__":
    import time; bad = 0; HERE = os.path.dirname(os.path.abspath(__file__)); O = open(os.path.join(HERE, "sda1_aqual3d.out"), "w")
    def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
    def ck(ok, m):
        global bad; P(("PASS " if ok else "FAIL ") + m); bad += not ok
    S = Shells(); t0 = time.time(); GM = 6.6743e-11 * 1.98892e30 / 3.0856775814913673e22 ** 2 / A0["canonical"]
    for M1, M2, r in ((1e10, 1e10, 1.0), (1e10, 1e11, 1.0), (3e9, 1e11, 0.5), (1e10, 1e9, 2.0)):
        q1, q2 = GM * M1, GM * M2; ex = 2 / 3 * ((q1 + q2) ** 1.5 - q1 ** 1.5 - q2 ** 1.5) / (r * q1); X = np.array([[0.3, -0.5, 0.8]]); X *= r / np.linalg.norm(X); u = X[0] / r
        t1 = time.time(); F, it, c = S.aqual("simple", q1, X, np.array([q2]), full=True); a, sd = mean_pull(S, F, r); t2 = time.time(); b = S.qumond("simple", q1, X, np.array([q2])); side = np.linalg.norm(a - (a @ u) * u)
        ck(abs(a @ u / ex - 1) < 0.05 and abs(b @ u / ex - 1) < 0.05 and np.linalg.norm(sd) < 0.03 * ex, f"two lone masses {M1:.0e} {M2:.0e} at {r} Mpc: AQUAL {a@u:.5f}, QUMOND {b@u:.5f}, exact in the weak limit {ex:.5f} a0; ratios {a@u/ex:.3f} {b@u/ex:.3f}; sideways {side/ex:.1e}; spread over spheres {np.linalg.norm(sd)/ex:.1e}; {it} steps, {t2-t1:.1f} s")
    P(f"[{time.time()-t0:.0f} s]"); P("ALL PASS" if not bad else f"{bad} FAIL"); sys.exit(bad > 0)
