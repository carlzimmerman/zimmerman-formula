"""GWP12 known answer (d): the law of meetings written for any speed, held against the two sums that RFM3's action asks of every meeting (FROZEN_CRITERIA.md section 4 d).
A charge: m, rest mass M = m (1 + u), four-velocity U, state f (1 calm, 0 free); it carries m and pi_m = M U_m + m (f y + kap) n_m, n the clock's direction at the place, y the depth of the push there.
  soft (relative speed below w_b, both calm):  P = M1 U1 + M2 U2 is kept; both leave along P, the rest mass is |P|: the lost motion is warmth, shared by charge.
  breaking (w_b or faster):  f -> 0, so P' = P + (m1 + m2) y n; rest masses stay; the two leave back to back in the frame of P', in a direction at random.
python3 -B gwp12_form.py -> gwp12_form.out | MUTATE -> gwp12_form_MUTATE.out, exit 1: the energy of the push is handed over along the pair's own motion, not along the clock
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); MUT = "MUTATE" in sys.argv; LG = []; bad = 0; C = 299792.458; E_ = np.longdouble; eta = np.diag([-1, 1, 1, 1]).astype(E_)
def ok(c, s):
    global bad; bad += not c; s = ("PASS " if c else "FAIL ") + s; print(s); LG.append(s)
def say(s): print(s); LG.append(s)
dot = lambda a, b: (a * b * np.array([-1, 1, 1, 1], E_)).sum(-1)
def four(v): v = np.asarray(v, E_); g = 1 / np.sqrt(1 - (v * v).sum(-1)); return np.concatenate([g[..., None], g[..., None] * v], -1)
def boost(P, q):
    """q given in the rest frame of P (|P| > 0) -> the frame where P is written"""
    W = np.sqrt(-dot(P, P)); U = P / W[..., None]; s = (q[..., 1:] * U[..., 1:]).sum(-1); g = U[..., 0]; t = g * q[..., 0] + s; return np.concatenate([t[..., None], q[..., 1:] + U[..., 1:] * (q[..., 0] + s / (1 + g))[..., None]], -1)
def meet(m, u, U, y, n, wb, e):
    """m, u: (N, 2); U: (N, 2, 4); y: N; n: (N, 4); e: unit vectors (N, 3). Returns new u, U, f"""
    M = m * (1 + u); P = (M[..., None] * U).sum(1); g = -dot(U[:, 0], U[:, 1]); w = np.sqrt(1 - 1 / g ** 2); br = w >= wb
    W = np.sqrt(-dot(P, P)); d = (W - M.sum(1)) / m.sum(1); u1 = u + np.where(br, 0, d)[:, None]; way = P / W[:, None] if MUT else n
    Q = P + np.where(br, m.sum(1) * y, 0)[:, None] * way; Wq = np.sqrt(-dot(Q, Q)); M1 = m * (1 + u1); a, b = M1[:, 0], M1[:, 1]; p = np.sqrt(np.maximum((Wq - a - b) * (Wq + a + b) * (Wq - a + b) * (Wq + a - b), 0)) / (2 * Wq); p = np.where(br, p, 0)
    out = [boost(Q, np.concatenate([np.sqrt(x * x + p * p)[:, None], s * p[:, None] * e], 1)) / x[:, None] for x, s in ((a, 1), (b, -1))]; return u1, np.stack(out, 1), np.where(br, 0, 1), w
def pair(N, vmax, seed, slow=0):
    r = np.random.default_rng(seed); vec = lambda k, s: (lambda z: z / np.linalg.norm(z, axis=-1, keepdims=True) * (s * r.random(z.shape[:-1]) ** (1 / 3))[..., None])(r.normal(size=(N, k, 3))); m = r.uniform(.2, 3, (N, 2)).astype(E_); u = r.uniform(0, 1e-3 if slow else .5, (N, 2)).astype(E_)
    return m, u, four(vec(2, vmax)), (r.random(N) * (1e-5 if slow else .5)).astype(E_), four(vec(1, 1e-3 if slow else .9))[:, 0], (lambda z: z / np.linalg.norm(z, axis=1, keepdims=True))(r.normal(size=(N, 3))).astype(E_)
N = 200000; m, u, U, y, n, e = pair(N, .95, 1); kap = E_(.07); u1, U1, f1, w = meet(m, u, U, y, n, .6, e); pi = lambda u_, U_, f_: (m[..., None] * ((1 + u_)[..., None] * U_ + (f_[:, None] * y[:, None] + kap)[..., None] * n[:, None, :])).sum(1)
a, b = pi(u, U, np.ones(N)), pi(u1, U1, f1); br = f1 == 0; r_ = np.abs(b - a).max(1) / np.abs(a).max(1); say("%d meetings at random, speeds up to 0.95 of light, clocks moving at up to 0.9, depth y up to 0.5 of c^2: %d soft, %d breaking" % (N, (~br).sum(), br.sum()))
ok(r_[~br].max() < 1e-12, "soft: the sum of pi_m is kept, worst %.1e" % r_[~br].max()); ok(r_[br].max() < 1e-12, "breaking: the sum of pi_m is kept, worst %.1e" % r_[br].max()); ok(np.abs(dot(U1, U1) + 1).max() < 1e-10, "every charge leaves on its mass shell, worst %.1e" % np.abs(dot(U1, U1) + 1).max())
ok((u1 - u)[~br].min() >= 0, "warmth never falls: least gain %.1e" % (u1 - u)[~br].min()); ok(np.abs((u1 - u)[br]).max() == 0, "a breaking leaves the warmth as it was"); ok(np.abs(U1[~br][:, 0] - U1[~br][:, 1]).max() < 1e-12, "after a soft meeting the two move as one")
g1 = -dot(U1[:, 0], U1[:, 1]); g0 = -dot(U[:, 0], U[:, 1]); ok((g1 - g0)[br].min() > 0, "after a breaking the two part faster than they came, always: least change of gamma %.1e" % (g1 - g0)[br].min())
V = np.random.default_rng(5).normal(size=3); V = V / np.linalg.norm(V) * .8; L0 = four(V[None])[0]; bst = lambda X: boost(np.broadcast_to(L0, X.shape), X); u2, U2, f2, _ = meet(m, u, bst(U), y, bst(n), .6, e); ok(np.abs(u2 - u1).max() < 1e-12 and (f2 == f1).all(), "seen from another frame (0.8 of light) the same meetings break and the warmth is the same: %.1e" % np.abs(u2 - u1).max())
m, u, U, y, n, e = pair(N, 500 / C, 2, slow=1); m[:] = 1; u[:] = 0; u1, U1, f1, w = meet(m, u, U, y, n, 600 / C, e); br = f1 == 0; v = (U / U[..., :1])[..., 1:]; v1 = (U1 / U1[..., :1])[..., 1:]; w2 = ((v[:, 0] - v[:, 1]) ** 2).sum(1); q2 = ((v1[:, 0] - v1[:, 1]) ** 2).sum(1); k = (~br) & (w2 > (30 / C) ** 2)
x1 = np.abs((u1 - u)[k] / (w2[k] / 8)[:, None] - 1).max(); x2 = np.abs(q2[br] / (w2[br] + 8 * y[br]) - 1).max(); ok(x1 < 1e-4, "at galaxies' speeds, up to 1000 km/s against each other: warmth over w^2/8: off by %.1e at most" % x1); ok(x2 < 1e-4, "    w'^2 over w^2 + 4 (y + y): off by %.1e at most; y up to %.1e (km/s)^2" % (x2, float(y.max()) * C * C))
LG.append(("ALL PASS" if not bad else "%d FAILED" % bad)); print(LG[-1]); END = "GWP12; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"; open(HERE + ("/gwp12_form_MUTATE.out" if MUT else "/gwp12_form.out"), "w").write("\n".join(LG + [END]) + "\n"); sys.exit(1 if bad else 0)
