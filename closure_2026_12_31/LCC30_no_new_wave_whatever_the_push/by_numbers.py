"""Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

LCC30: the targets by numbers, before anything is frozen. No Lean here. Two dimensions, sides that are one, 21 by 21 places (Fourier), slices of any
shape h, any clock's rate N, three kinds of charge, one local energy W of all the pulls with no symmetry; and the special W of GRH2.

    nice -n 10 python3 -B closure_2026_12_31/LCC30_no_new_wave_whatever_the_push/by_numbers.py > by_numbers.out

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
np.seterr(all="ignore")  # the maths library of this Mac raises empty warnings in matmul
LINE = __doc__.splitlines()[0]
print(LINE)
rng = np.random.default_rng(30)
n, L = 21, 1.0
M = n * n
x = np.arange(n) * L / n
X, Yy = np.meshgrid(x, x, indexing="ij")
k = np.fft.fftfreq(n, 1 / n)
d1 = np.real(np.fft.ifft(2j * np.pi * k[:, None] / L * np.fft.fft(np.eye(n), axis=0), axis=0))
I = np.eye(n)
DX = [np.kron(d1, I), np.kron(I, d1)]            # slopes
w = (L / n) ** 2                                  # volume of one place
def wave(c=3, size=1.0):
    f = np.zeros((n, n))
    for a in range(-c, c + 1):
        for b in range(-c, c + 1): f += size * rng.normal() / (1 + a * a + b * b) * np.cos(2 * np.pi * (a * X + b * Yy) + rng.uniform(0, 7))
    return f.ravel()
def sl(f): return np.array([D @ f for D in DX])
def summ(f): return w * f.sum()
# the slice's shape h (any), the clock's rate N (any, above zero), charges per coordinate volume
E = np.array([wave(2, .15) for _ in range(3)])
h = np.zeros((M, 2, 2)); h[:, 0, 0] = np.exp(E[0]); h[:, 1, 1] = np.exp(E[1]); h[:, 0, 1] = h[:, 1, 0] = .4 * np.sin(E[2]) * np.exp((E[0] + E[1]) / 2)
root = np.sqrt(np.linalg.det(h)); up = np.linalg.inv(h)
A = root[:, None, None] * up
N = np.exp(wave(2, .3)); K = 3
rho = np.array([1.5 + wave(3, .6) for _ in range(K)])
nu = np.array([summ(r) / summ(root) for r in rho])
Lap = -sum(DX[a].T @ (A[:, a, b][:, None] * DX[b]) for a in range(2) for b in range(2))
s = np.linalg.svd(Lap, compute_uv=False)
print("T1  zeros of the chi-equation's operator: %d (the constant), the next smallest value %.2e of the largest" % ((s < 1e-9 * s[0]).sum(), s[-2] / s[0]))
def solve(rhs):
    assert abs(rhs.sum()) < 1e-8 * max(1, abs(rhs).sum()), "mean not taken off"
    return np.linalg.lstsq(Lap, rhs, rcond=1e-11)[0]
chi = np.array([solve(-(rho[i] - nu[i] * root)) for i in range(K)])
p = np.array([sl(c) for c in chi])                # kinds, direction, place
# one local energy, no symmetry between kinds or directions, and its slopes
C1 = rng.normal(size=(K, 2)); C2 = rng.normal(size=(K, 2)); C3 = rng.normal(size=(K, 2, K, 2)); C3 = .05 * (C3 + C3.transpose(2, 3, 0, 1))
def W(p): return np.sin(np.einsum("ia,iax->x", C1, p)) + np.log(1 + np.einsum("ia,iax->x", C2, p) ** 2) + np.einsum("iax,iajb,jbx->x", p, C3, p)
def dW(p):
    u = np.einsum("ia,iax->x", C2, p)
    return np.cos(np.einsum("ia,iax->x", C1, p))[None, None] * C1[:, :, None] + (2 * u / (1 + u ** 2))[None, None] * C2[:, :, None] + 2 * np.einsum("iajb,jbx->iax", C3, p)
def dot(a, b): return np.einsum("ax,xab,bx->x", a, A, b)
def action(chi, Y, N=N, W=W):
    p = np.array([sl(c) for c in chi])
    return summ(sum(dot(p[i], sl(Y[i])) + nu[i] * root * Y[i] for i in range(K)) - root * N * W(p)) - summ((rho * Y).sum(0))
Y = np.array([wave(3) for _ in range(K)])         # any Y at all
print("T2  push part with its coupling %+.10f, -sum of N W %+.10f" % (action(chi, Y), -summ(root * N * W(p))))
# y and a_m in place of Y
y = Y / N; am = sl(N) / N
first = summ(N * sum(dot(p[i], sl(y[i]) + y[i] * am) + root * nu[i] * y[i] for i in range(K)) - root * N * W(p)) - summ((rho * N * y).sum(0))
print("    the same from y and the clock's slope a_m        %+.10f" % first)
# T3: the equation of Y
g = dW(p)
def pushY(N): return np.array([solve(-sum(DX[a].T @ (root * N * g[i, a]) for a in range(2))) for i in range(K)])
YY = pushY(N)
f = np.array([wave(3) for _ in range(K)]); e = 1e-5
print("T3  slope of the action when every chi is changed, at the solved Y: %+.2e (size of its parts %.2f); when every Y is changed: %+.2e" % (
    (action(chi + e * f, YY) - action(chi - e * f, YY)) / (2 * e), abs(summ(sum(dot(sl(f[i]), sl(YY[i])) for i in range(K)))), (action(chi, YY + e * f) - action(chi, YY - e * f)) / (2 * e)))
N2 = N * np.exp(wave(2, .2)); print("    the slopes of Y with another clock's rate differ by %.2f of their size (so N has to be given)" % (np.linalg.norm([sl(a) - sl(b) for a, b in zip(pushY(N2), YY)]) / np.linalg.norm([sl(a) for a in YY])))
# altered: the term y a_m left out (then N stands in the charge's equation)
def LapN(N): return -sum(DX[a].T @ ((N * A[:, a, b])[:, None] * DX[b]) for a in range(2) for b in range(2))
def chiN(N): r = rho[0] * N; q = summ(r) / summ(root * N); return np.linalg.lstsq(LapN(N), -(r - q * root * N), rcond=1e-11)[0]
print("F   without the term y a_m the slopes of chi change with N by %.2f of their size" % (np.linalg.norm(sl(chiN(N2)) - sl(chiN(N))) / np.linalg.norm(sl(chiN(N)))))
# altered: a free flux (flat, one dimension, W = P^2/2): the action's value is not linear in N
P0 = np.sin(2 * np.pi * x); val = lambda N: -.5 * ((N * P0 ** 2).mean() - (N * P0).mean() ** 2 / N.mean())
Na, Nb = 1 + .5 * np.sin(2 * np.pi * x), 1 - .5 * np.sin(2 * np.pi * x)
print("F   free flux in one dimension: value at N1 + N2 %.5f, sum of the values %.5f" % (val(Na + Nb), val(Na) + val(Nb)))
# T5, the special W of GRH2, flat slice, N = 1, units a0 = 4 pi G = 1
D0, eps, B = .0741, .003, .0752
def EE(D): # the push that belongs to the flux
    lo = np.maximum((D - D0) / eps, 0)
    # above the edge: D = e/(1+e) + eps e
    b = 1 + eps - D; hi = (-b + np.sqrt(b * b + 4 * eps * D)) / (2 * eps)
    return np.where(D <= D0, 0, np.where(lo <= D0 / (1 - D0), lo, hi))
gx, gw = np.polynomial.legendre.leggauss(40)
def U(D):
    edge = D0 + eps * D0 / (1 - D0); q = np.minimum(np.maximum(D, D0), edge); r = (q - D0) ** 2 / (2 * eps)
    top = np.maximum(D, edge); m, hlf = (top + edge) / 2, (top - edge) / 2
    return r + hlf * sum(a * EE(m + hlf * z) for z, a in zip(gx, gw))
def S(D): t = np.clip(2 * D / D0 - 1, 0, 1); return 3 * t ** 2 - 2 * t ** 3
def dS(D): t = np.clip(2 * D / D0 - 1, 0, 1); return 6 * t * (1 - t) * 2 / D0
def nrm(v): return np.sqrt((v ** 2).sum(0))
def Wsp(p): return U(nrm(p[0])) + sum(U(nrm(p[0] + q)) - U(nrm(p[0])) - B * S(nrm(q)) for q in p[1:])
def along(v, f): m = nrm(v); return np.where(m > 0, f(m) / np.where(m > 0, m, 1), 0) * v
def dWsp(p):
    a0 = along(p[0], EE); g = [a0 + sum(along(p[0] + q, EE) - a0 for q in p[1:])]
    return np.array(g + [along(p[0] + q, EE) - B * along(q, dS) for q in p[1:]])
flat = -sum(D.T @ D for D in DX)
def pot(r): return np.linalg.lstsq(flat, -(r - r.mean()), rcond=1e-11)[0]
def lump(c, m=1.0): # a smooth bit, sides glued, charge m
    f = np.exp(4 * (np.cos(2 * np.pi * (X - c[0])) + np.cos(2 * np.pi * (Yy - c[1])) - 2)).ravel(); return m * f / summ(f)
bits = [(0, (.3, .4), .25), (0, (.7, .2), .2), (1, (.5, .5), .5), (1, (.62, .55), .25), (2, (.2, .8), .4)]
def charges(b): r = np.zeros((K, M)); [r.__setitem__(i, r[i] + lump(c, m)) for i, c, m in b]; return r
def F(r, W=Wsp): return summ(W(np.array([sl(pot(q)) for q in r])))
def ys(r): g = dWsp(np.array([sl(pot(q)) for q in r])); out = [np.linalg.lstsq(flat, -sum(DX[a].T @ g[i, a] for a in range(2)), rcond=1e-11)[0] for i in range(len(r))]; return np.array([q - q.mean() for q in out])
r0 = charges(bits); y0 = ys(r0); e = 2e-5
for j, name in ((0, "loose"), (2, "settled")):
    i, c, m = bits[j]
    for a in range(2):
        up_, dn_ = list(c), list(c); up_[a] += e; dn_[a] -= e
        bu, bd = list(bits), list(bits); bu[j] = (i, tuple(up_), m); bd[j] = (i, tuple(dn_), m)
        print("T5  slope of F with the place of a %-7s bit %+.7f, slope of y over the bit %+.7f" % (name, (F(charges(bu)) - F(charges(bd))) / (2 * e), summ(lump(c, m) * (DX[a] @ y0[i]))))
e = 1e-5; c = (.45, .6)
for j, l in ((0, 1), (1, 2), (2, 0)):
    q = lump(c); up_, dn_ = r0.copy(), r0.copy(); up_[j] -= e * q; up_[l] += e * q; dn_[j] += e * q; dn_[l] -= e * q
    want = summ(q * (y0[l] - y0[j]))
    print("    a bit goes from kind %d to kind %d: dF/dm %+.7f, y_new - y_old over the bit %+.7f; with 0.1 added to y_new %+.7f" % (j, l, (F(up_) - F(dn_)) / (2 * e), want, want + .1))
r1 = np.vstack([r0, np.zeros((2, M))]); y1 = ys(r1)
print("    two empty kinds added: F changes by %.1e, the pushes of the others by %.1e; slope of an empty kind's y %.2f (not nil)" % (F(r1) - F(r0), abs(y1[:3] - y0).max(), np.linalg.norm(sl(y1[3])) / n))
# the law of a round halo alone: D = flux(E), pull g = a0 E, g_N = g - g_c
g_ = np.array([.09, .3, 1, 4, 30.]); gc = g_ / (1 + g_) + eps * g_
print("    round halo alone: EE(g_c) - g %s; g - g_c - (g^2/(1+g) - eps g) %s" % (np.array2string(EE(gc) - g_, precision=1), np.array2string(g_ - gc - (g_ ** 2 / (1 + g_) - eps * g_), precision=1)))
# T4: second order of the push part in the glass against the plain expression
print("T4  second order of the push part's change, at one place of the glass, against  sum dz.du - f a B.dz - W''[dz,dz]/2")
def state(e):
    t, u, v = e
    hh = np.array([[1 + .3 * np.sin(t + u) * u, .2 * u * v + .1 * t], [.2 * u * v + .1 * t, 1 + .2 * v]]); NN = 1 + .4 * u - .3 * v + .2 * t
    q = np.array([[.5 + .3 * u, -.2 + v], [.1 - u * v, .7 + t], [-.4 + t * u, .3 - v]]); Ys = np.array([1 + u, v - 2, u * v]); dYs = np.array([[.3, -.5], [.8 + u, .2], [-.6, .1 + v]])
    return hh, NN, q, Ys, dYs
def TT(hh, NN, q, dYs): return np.sqrt(np.linalg.det(hh)) * (np.einsum("ia,ab,ib->", q, np.linalg.inv(hh), dYs) - NN * W(q[:, :, None])[0])
rip = dict(a=.7, s=np.array([[.4, -.2], [-.2, .9]]), dz=rng.normal(size=(3, 2)), du=rng.normal(size=(3, 2)))
q0 = state((0, 0, 0))[2]; HH = np.zeros((3, 2, 3, 2)); ee = 1e-4
for i in range(3):
    for a in range(2):
        u_ = q0.copy(); d_ = q0.copy(); u_[i, a] += ee; d_[i, a] -= ee; HH[i, a] = (dW(u_[:, :, None])[:, :, 0] - dW(d_[:, :, None])[:, :, 0]) / (2 * ee)
Bb = dW(q0[:, :, None])[:, :, 0]
for o, f_ in ((1, 1e-3), (1e-3, 1), (.03, .03)):
    def val(r):
        hh, NN, q, Ys, dYs = state((o * o * f_ * .3, o * f_ * .2, -o * f_ * .5)); return TT(hh + r * o * o * f_ * rip["s"], NN + r * f_ * rip["a"], q + r * rip["dz"], dYs + r * rip["du"])
    r = 1e-3; lim = (o * f_ == 1e-3 and (1 if o == 1 else 0), 0)
    fl = f_  # f itself is kept: only o f has to be small
    print("    o %.3f f %.3f: %+.5f against %+.5f" % (o, f_, (val(r) + val(-r) - 2 * val(0)) / (2 * r * r), (rip["dz"] * rip["du"]).sum() - fl * rip["a"] * (Bb * rip["dz"]).sum() - .5 * np.einsum("ia,iajb,jb->", rip["dz"], HH, rip["dz"])))
# T4: plane waves of the leading equations: what is there besides the two waves
print("T4  plane waves of the leading equations (crests across q, in time exp(i om t)); unknowns a, b, s, l, z_i, u_i; zeros beyond names")
def count(om, o, f, seed, loose=True):
    r = np.random.default_rng(seed); q = r.normal(size=3); k0 = r.normal(size=(3, 3)); k0 = k0 + k0.T; B3 = r.normal(size=(K, 3)); H3 = r.normal(size=(3 * K, 3 * K)); H3 = (H3 + H3.T).reshape(K, 3, K, 3); G16 = 16 * np.pi
    nn = 1 + 3 + 6 + 3 + 2 * K; sy = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
    def eqs(v):
        a, b, sv, l, z, u = v[0], v[1:4], v[4:10], v[10:13], v[13:13 + K], v[13 + K:]; s_ = np.zeros((3, 3), complex)
        for c_, (i, j) in zip(sv, sy): s_[i, j] = s_[j, i] = c_
        D = 1j * q; d0 = 1j * om; rate = (d0 * s_ - np.outer(D, b) - np.outer(b, D)) / 2; tied = rate - np.eye(3) * (D @ l) - f * a * k0; tr = np.trace(tied); firm = tied - np.eye(3) * tr
        bent = D @ s_ @ D - (D @ D) * np.trace(s_); ric = (np.outer(D, s_ @ D) + np.outer(s_ @ D, D) - (D @ D) * s_ - np.outer(D, D) * np.trace(s_)) / 2
        dz = np.outer(z, D); out = list(D * tr) + [bent - f * (2 * ((k0 * tied).sum() - np.trace(k0) * tr) + G16 * (B3 * dz).sum())] + list(D @ firm)
        sh = d0 * firm - np.outer(D, D) * a + np.eye(3) * (D @ D) * a + o ** 2 * (ric - np.eye(3) * bent / 2); out += [sh[i, j] for i, j in sy]
        out += list((D @ D) * z) + [(D @ D) * u[i] - f * a * (B3[i] @ D) - np.einsum("a,ajb,jb->", D, H3[i], dz) for i in range(K)]
        return np.array(out)
    Mx = np.array([eqs(np.eye(nn)[c]) for c in range(nn)]).T; sv = np.linalg.svd(Mx, compute_uv=False); null = nn - (sv > 1e-9 * sv[0]).sum()
    kern = np.linalg.svd(Mx)[2].conj()[len(sv) - (sv <= 1e-9 * sv[0]).sum():] if null else np.zeros((0, nn))
    # what the kernel does to the clock's rate, the helper's spreading, chi and Y
    seen = 0 if not null else max(abs(kern[:, 0]).max(), abs(kern[:, 10:13] @ q).max(), abs(kern[:, 13:]).max())
    return null, seen, np.linalg.norm(q)
for o, f, nm in ((1, 0, "light's pace"), (0, 1, "far faster"), (0, 0, "between")):
    q = count(1, o, f, 1)[2]
    print("    %-12s om = o|q|: %d, any other om: %s (names: 3 + 2); largest part of them in clock, helper's spreading, chi, Y: %.0e" % (nm, count(o * q, o, f, 1)[0], sorted({count(z, o, f, 1)[0] for z in (.37 * q, 1.7 * q, 5j, 2 + 1j)}), max(count(z, o, f, 1)[1] for z in (o * q, 1.7 * q, 5j))))
print(LINE)
