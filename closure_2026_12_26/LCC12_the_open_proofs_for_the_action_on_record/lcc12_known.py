#!/usr/bin/env python3
"""LCC12, known answers: the formulas of LCC12_Statement.lean checked by computer algebra and by numbers, before any proof.
usage: python3 -I lcc12_known.py [mutate]      with `mutate` eight formulas are put in wrong and must be caught
G = 1/(4 pi) in the algebra unless said otherwise (so 4 pi G = 1)."""
import sys, random
import sympy as sp
MUT = "mutate" in sys.argv[1:]
random.seed(12)
res = []
def say(name, ok, note=""):
    res.append((name, bool(ok))); print(("ok   " if ok else "FAIL ") + name + ("   " + note if note else ""), flush=True)
def m(right, wrong):
    return wrong if MUT else right

t, x, y, z, r = sp.symbols("t x y z r", real=True)
X = (x, y, z)
Q = sp.Rational

# ---------------------------------------------------------------- 1. k_ij in the place of K_ij, and theta
def rnd(): return Q(random.randint(-9, 9), 10)
def k1():
    h = sp.Matrix(3, 3, lambda i, j: 0)
    A = sp.Matrix(3, 3, lambda i, j: rnd())
    h = sp.eye(3) + (A + A.T) / 8
    K = sp.Matrix(3, 3, lambda i, j: rnd()); K = K + K.T
    s = rnd() + Q(1, 7)
    hi = h.inv()
    kk = K - h * s
    pairs = lambda M: (hi * M * hi * M).trace() - (hi * M).trace() ** 2
    th = (hi * K).trace()
    return sp.simplify(pairs(kk) - pairs(K) - (4 * th * s - m(6, 5) * s ** 2)) == 0
say("1. k_ij k^ij - k^2 = K_ij K^ij - K^2 + 4 theta s - 6 s^2", all(k1() for _ in range(5)))

# ---------------------------------------------------------------- 2. Theta by its definition (LCC2), and its slow limit
import numpy as np
def theta_def(g, k):
    gi = np.linalg.inv(g)
    lapse = 1 / np.sqrt(-gi[0, 0])
    Gam = np.zeros((4, 4, 4))
    for c in range(4):
        for a in range(4):
            for b in range(4):
                Gam[c, a, b] = .5 * sum(gi[c, d] * (k[a, d, b] + k[b, d, a] - k[d, a, b]) for d in range(4))
    dinv = -np.einsum("ad,cde,eb->cab", gi, k, gi)
    clock = -lapse * gi[:, 0]
    out = sum(-(lapse ** 3 / 2 * dinv[a, 0, 0]) * gi[a, 0] - lapse * dinv[a, a, 0] for a in range(4))
    return out + sum(Gam[a, a, b] * clock[b] for a in range(4) for b in range(4)), lapse, np.sqrt(-np.linalg.det(g))
rng = np.random.default_rng(3)
def sym(): 
    A = rng.normal(size=(4, 4)); return (A + A.T) / 2
eta = np.diag([-1., 1, 1, 1])
def k2():
    h, dh, dl = sym(), np.array([np.zeros((4, 4)), sym(), sym(), sym()]), rng.normal()
    slow = 4 * theta_def(eta, dh)[0] * dl - m(6, 3) * dl ** 2
    err = []
    for s in (1e-3, 1e-4):
        th, N, V = theta_def(eta + s * h, s * dh)
        root = np.sqrt(np.linalg.det((eta + s * h)[1:, 1:]))
        q = s * dl / (root * N)
        err.append(abs(V * (4 * th * q - 6 * q ** 2) / s ** 2 - slow))
        assert abs(V - N * root) < 1e-12
    return err[1] < 1e-2 and err[1] < .2 * err[0]
say("2. slow limit of the helper's part (E4), four random bendings", all(k2() for _ in range(4)))
def k2b():
    h = np.zeros((4, 4)); A = sym()[1:, 1:]; h[1:, 1:] = np.eye(3) + .1 * A; h[0, 0] = -1.3
    dh = np.zeros((4, 4, 4))
    for c in range(1, 4):
        dh[c, 0, 0] = rng.normal(); B = sym(); dh[c, 1:, 1:] = B[1:, 1:]
    return abs(theta_def(h, dh)[0]) < 1e-12
say("3. theta = 0 at rest without shift (E2)", all(k2b() for _ in range(4)))
# theta's first change about even space
def k2c():
    a, da = 1.7, .6
    g = np.diag([-1., a * a, a * a, a * a]); k = np.zeros((4, 4, 4)); k[0] = np.diag([0, 2 * a * da, 2 * a * da, 2 * a * da])
    H, K = sym(), np.array([sym() for _ in range(4)])
    e = 1e-6
    num = (theta_def(g + e * H, k + e * K)[0] - theta_def(g - e * H, k - e * K)[0]) / (2 * e)
    f = (K[0, 1, 1] + K[0, 2, 2] + K[0, 3, 3]) / (2 * a * a) - (K[1, 0, 1] + K[2, 0, 2] + K[3, 0, 3]) / a ** 2 - da * (H[1, 1] + H[2, 2] + H[3, 3]) / a ** 3 + 3 * da * H[0, 0] / (2 * a)
    return abs(num - f) < 1e-6
say("4. theta's first change about even space", all(k2c() for _ in range(4)))

# ---------------------------------------------------------------- 5. the equations E9 from the action in the record's words, for ripples that run along x (all ten parts of the metric, helper, two streams)
# truncated series in r: a list of three coefficients
def S(*c): return list(c) + [0] * (3 - len(c))
def mul(p, q): return [sp.expand(p[0] * q[0]), sp.expand(p[0] * q[1] + p[1] * q[0]), sp.expand(p[0] * q[2] + p[1] * q[1] + p[2] * q[0])]
def add(*ps): return [sum(c) for c in zip(*ps)]
def sc(c, p): return [c * v for v in p]
def fun(p, f0, f1, f2):       # f(p) with f, f', f''/2 at p[0]
    d = [0, p[1], p[2]]; return add([f0, 0, 0], sc(f1, d), sc(f2, mul(d, d)))
def inv(p): return fun(p, 1 / p[0], -1 / p[0] ** 2, 1 / p[0] ** 3)
def root(p): 
    q = sp.sqrt(p[0]); q = sp.powdenest(q, force=True); return fun(p, q, 1 / (2 * q), -1 / (8 * q ** 3))
def dd(p, v): return [sp.diff(c, v) for c in p]
a = sp.Function("a", positive=True)(t)
Lam, M1, M2 = sp.symbols("Lambda M1 M2", positive=True)
G = 1 / (4 * sp.pi)
F = lambda n: sp.Function(n)(t, x)
tick, sw = F("A"), F("C")
w = [F("w1"), F("w2"), F("w3")]
sk = sp.Matrix(3, 3, lambda i, j: 0)
g11, g22, g12, g13, g23 = F("g11"), F("g22"), F("g12"), F("g13"), F("g23")
sk = sp.Matrix([[g11, g12, g13], [g12, g22, g23], [g13, g23, -g11 - g22]])
ell = F("L1")
v = [[F("u1"), F("u2"), F("u3")], [F("p1"), F("p2"), F("p3")]]
M = [M1, M2]
hh = [[S(a ** 2 * (1 if i == j else 0), a ** 2 * ((2 * sw if i == j else 0) + sk[i, j])) for j in range(3)] for i in range(3)]
def det3(h):
    o = S(0)
    for (i, j, k), s in {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}.items():
        o = add(o, sc(s, mul(mul(h[0][i], h[1][j]), h[2][k])))
    return o
def inv3(h):
    # h = a^2 (1 + E): 1 - E + E^2
    E = [[[0, h[i][j][1] / a ** 2, h[i][j][2] / a ** 2] for j in range(3)] for i in range(3)]
    out = [[None] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            E2 = S(0)
            for k in range(3): E2 = add(E2, mul(E[i][k], E[k][j]))
            out[i][j] = sc(1 / a ** 2, add(S(1 if i == j else 0), sc(-1, E[i][j]), E2))
    return out
hi = inv3(hh)
rh = root([sp.expand(c) for c in det3(hh)])
rh = [sp.simplify(c) for c in rh]
# lapse and shift: g_00 = -(1 + 2 r A), g_0i = r w_i  =>  N^2 = 1 + 2 r A + V_i V^i
VV = S(0)
for i in range(3):
    for j in range(3): VV = add(VV, mul(hi[i][j], mul(S(0, w[i]), S(0, w[j]))))
N = root(add(S(1, 2 * tick), VV)); Ni = inv(N)
Vd = [S(0, w[i]) for i in range(3)]
dX = lambda p, i: dd(p, x) if i == 0 else S(0)
Ga = [[[S(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
for c in range(3):
    for i in range(3):
        for j in range(3):
            o = S(0)
            for d in range(3): o = add(o, sc(Q(1, 2), mul(hi[c][d], add(dX(hh[d][j], i), dX(hh[d][i], j), sc(-1, dX(hh[i][j], d))))))
            Ga[c][i][j] = o
K = [[None] * 3 for _ in range(3)]
for i in range(3):
    for j in range(3):
        o = dd(hh[i][j], t)
        o = add(o, sc(-1, dX(Vd[j], i)), sc(-1, dX(Vd[i], j)))
        for c in range(3): o = add(o, sc(2, mul(Ga[c][i][j], Vd[c])))
        K[i][j] = sc(Q(1, 2), mul(Ni, o))
s_ = mul(S(0, sp.diff(ell, x)), mul(inv(rh), Ni))
kk = [[add(K[i][j], sc(-1, mul(hh[i][j], s_))) for j in range(3)] for i in range(3)]
mix = [[S(0) for _ in range(3)] for _ in range(3)]
for i in range(3):
    for j in range(3):
        for c in range(3): mix[i][j] = add(mix[i][j], mul(hi[i][c], kk[c][j]))
tr = add(mix[0][0], mix[1][1], mix[2][2])
sq = S(0)
for i in range(3):
    for j in range(3): sq = add(sq, mul(mix[i][j], mix[j][i]))
R3 = S(0)
for i in range(3):
    for j in range(3):
        o = S(0)
        for c in range(3):
            o = add(o, dX(Ga[c][i][j], c), sc(-1, dX(Ga[c][i][c], j)))
            for d in range(3): o = add(o, mul(Ga[c][c][d], Ga[d][i][j]), sc(-1, mul(Ga[c][j][d], Ga[d][i][c])))
        R3 = add(R3, mul(hi[i][j], o))
Lg = sc(1 / (16 * sp.pi * G), mul(mul(N, rh), add(R3, sq, sc(-1, mul(tr, tr)), S(-2 * Lam))))
# cold matter: M sqrt(-g(V, V)) where the bit now is
Lm = S(0)
for j in range(2):
    vel = [sp.diff(v[j][i], t) for i in range(3)]
    sh = lambda p: [p[0], p[1], p[2] + sp.diff(p[1], x) * v[j][0]]
    gVV = sh(S(1, 2 * tick))
    for i in range(3):
        gVV = add(gVV, sc(-2, mul(sh(S(0, w[i])), S(0, vel[i]))))
        for l in range(3): gVV = add(gVV, sc(-1, mul(sh(hh[i][l]), mul(S(0, vel[i]), S(0, vel[l])))))
    Lm = add(Lm, sc(-M[j], root(gVV)))
L2 = sp.expand(Lg[2] + Lm[2])
def EL(f):
    o = sp.diff(L2, f)
    for u in (t, x): o -= sp.diff(sp.diff(L2, sp.diff(f, u)), u)
    o += sp.diff(sp.diff(L2, sp.diff(f, x, 2)), x, 2)
    # mixed second slopes do not occur in L2
    return o
H = sp.diff(a, t) / a
rho = (M1 + M2) / a ** 3
a2 = -a * (rho * 4 * sp.pi * G) + a * H ** 2            # dH/dt = -4 pi G rho
LamF = 3 * H ** 2 - 8 * sp.pi * G * rho                 # H^2 = (8 pi G rho + Lambda)/3
def red(e):
    e = e.subs(Lam, LamF).doit()
    for _ in range(3): e = e.subs(sp.diff(a, t, 3), sp.diff(a2, t)).subs(sp.diff(a, t, 2), a2).doit()
    return sp.simplify(sp.expand(e))
D = lambda f, *i: sp.diff(f, *i) if i else f
dx_ = lambda f, i: sp.diff(f, x) if i == 0 else sp.Integer(0)
lap = lambda f: sp.diff(f, x, 2)
sig = sp.diff(ell, x) / a ** 3
W = sp.diff(w[0], x)
gain = 3 * (sp.diff(sw, t) - H * tick) - W / a ** 2
feed = 2 * (sp.diff(sw, t) - H * tick) - m(2, 1) * sig
comb = [sp.diff(sk[0, i], x) for i in range(3)]
CC = sp.diff(comb[0], x)
haul = [sp.diff(w[i], t) + H * w[i] for i in range(3)]
flow = [[w[i] + a ** 2 * sp.diff(v[j][i], t) for i in range(3)] for j in range(2)]
chime = lambda f: sp.diff(f, t, 2) + 3 * H * sp.diff(f, t) - lap(f) / a ** 2
ask = sp.diff(feed, t) + 3 * H * feed + 8 * sp.pi * G * rho * tick
clock = H * (gain - m(3, 2) * sig) - lap(sw) / a ** 2 + CC / (4 * a ** 2) + 4 * sp.pi * G * sum(M[j] * (sp.diff(v[j][0], x) + 3 * sw) for j in range(2)) / a ** 3
shift = [dx_(feed, i) + (lap(w[i]) - dx_(W, i)) / (2 * a ** 2) - sp.diff(comb[i], t) / 2 - 8 * sp.pi * G * sum(M[j] * flow[j][i] for j in range(2)) / a ** 3 for i in range(3)]
def space(i, j):
    o = dx_(dx_(tick + sw, i), j) + (dx_(haul[j], i) + dx_(haul[i], j)) / 2 - a ** 2 * chime(sk[i, j]) / 2 - (dx_(comb[j], i) + dx_(comb[i], j)) / 2
    if i == j: o += a ** 2 * ask - lap(tick + sw) - dx_(haul[0], 0) + CC / 2
    return o
sp3 = [[space(i, j) for j in range(3)] for i in range(3)]
trs = sum(sp3[i][i] for i in range(3))
kp = 1 / (16 * sp.pi * G)
c0 = a ** 3 / (8 * sp.pi * G)
# g_00 = -(1 + 2 r A): dS/dA = -2 dS/dg_00, with dS/dg_00 = -(a^3/8 pi G) clock (LCC6)
say("5. clock's equation", red(EL(tick) - 2 * c0 * clock) == 0)
say("6. shift's equations", all(red(EL(w[i]) + a / (8 * sp.pi * G) * shift[i]) == 0 for i in range(3)))
# dS/dg_ij = (kp/a) space_ij with g_ij = a^2 (...): d/dC = 2 a^2 trace, d/d gamma_ij = a^2 (...)
say("7. size of space", red(EL(sw) - 2 * a ** 2 * kp / a * trs) == 0)
say("8. bending of shape", all(red(e) == 0 for e in (EL(g11) - a * kp * (sp3[0][0] - sp3[2][2]), EL(g22) - a * kp * (sp3[1][1] - sp3[2][2]), EL(g12) - 2 * a * kp * sp3[0][1], EL(g13) - 2 * a * kp * sp3[0][2], EL(g23) - 2 * a * kp * sp3[1][2])))
say("9. the helper's own equation (level)", red(EL(ell) + sp.diff(gain - m(3, 2) * sig, x) / (4 * sp.pi * G)) == 0)
say("10. the bits", all(red(EL(v[j][i]) + M[j] * (sp.diff(flow[j][i], t) + dx_(tick, i))) == 0 for j in range(2) for i in range(3)))

# ---------------------------------------------------------------- 11. the identity behind E10, any shape in three directions, with y and kap
def poly(sd):
    rg = random.Random(sd)
    mon = [t, x, y, z]
    o = 0
    for _ in range(5):
        c = Q(rg.randint(-9, 9), rg.randint(1, 5)); e = [rg.randint(0, 2) for _ in range(4)]
        o += c * sp.prod([mm ** ee for mm, ee in zip(mon, e)])
    return o
b = t ** Q(2, 3)                         # matter alone: H = 2/(3t), 4 pi G rho = 2/(3 t^2)
Hb = Q(2, 3) / t; rb = Q(2, 3) / t ** 2  # rb = 4 pi G rho
gr = lambda f: [sp.diff(f, q) for q in X]
lp3 = lambda f: sum(sp.diff(f, q, 2) for q in X)
dv3 = lambda V: sum(sp.diff(V[i], X[i]) for i in range(3))
def ident(sd):
    A_, C_ = poly(sd), poly(sd + 1)
    w_ = [poly(sd + 2 + i) for i in range(3)]
    s6 = [poly(sd + 5 + i) for i in range(5)]
    sk_ = sp.Matrix([[s6[0], s6[1], s6[2]], [s6[1], s6[3], s6[4]], [s6[2], s6[4], -s6[0] - s6[3]]])
    v_ = [poly(sd + 10 + i) for i in range(3)]
    l_ = [poly(sd + 13 + i) for i in range(3)]
    Y_ = poly(sd + 16)                   # 4 pi G (nu y + mu kap)
    sg = dv3(l_) / b ** 3
    W_ = dv3(w_)
    gn = 3 * (sp.diff(C_, t) - Hb * A_) - W_ / b ** 2
    fd = 2 * (sp.diff(C_, t) - Hb * A_ - sg)
    cb = [sum(sp.diff(sk_[l, i], X[l]) for l in range(3)) for i in range(3)]
    hl = [sp.diff(w_[i], t) + Hb * w_[i] for i in range(3)]
    fl = [w_[i] + b ** 2 * sp.diff(v_[i], t) for i in range(3)]
    ch = lambda f: sp.diff(f, t, 2) + 3 * Hb * sp.diff(f, t) - lp3(f) / b ** 2
    ak = sp.diff(fd, t) + 3 * Hb * fd + 2 * (rb * A_ + Y_)
    Rc = Hb * (gn - 3 * sg) - lp3(C_) / b ** 2 + dv3(cb) / (4 * b ** 2) + rb * (dv3(v_) + 3 * C_)
    Rs = [sp.diff(fd, X[i]) + (lp3(w_[i]) - sp.diff(W_, X[i])) / (2 * b ** 2) - sp.diff(cb[i], t) / 2 - 2 * rb * fl[i] for i in range(3)]
    tS = 0
    for i in range(3):
        tS += sp.diff(A_ + C_, X[i], 2) + sp.diff(hl[i], X[i]) - b ** 2 * ch(sk_[i, i]) / 2 - sp.diff(cb[i], X[i]) + b ** 2 * ak - lp3(A_ + C_) - dv3(hl) + dv3(cb) / 2
    left = sp.diff(b ** 2 * Rc, t) + Hb * b ** 2 * Rc + dv3(Rs) / 2 - Hb / 2 * tS
    right = m(3, 1) * rb * b ** 2 * sg - lp3(sg) - 3 * Hb * b ** 2 * Y_
    return sp.simplify(sp.expand(left - right)) == 0
say("11. identity: d_t(a^2 clock) + H a^2 clock + div shift/2 - H tr space/2 = 12 pi G rho a^2 s - lap s - 12 pi G H a^2 (nu y + mu kap)", all(ident(100 * i) for i in range(1, 4)))

# ---------------------------------------------------------------- 12. another reading of the clock (E11)
q = sp.symbols("q", positive=True)
Z = sp.Function("Z")(t)
ze = Z * sp.cos(q * x)
nA, nw, nC = sp.diff(ze, t), -sp.diff(ze, x), Hb * ze
ng = 3 * (sp.diff(nC, t) - Hb * nA) - sp.diff(nw, x) / b ** 2
say("12. t -> t - ze changes theta's ripple by -(q^2/a^2 + 12 pi G rho) ze", sp.simplify(ng + (q ** 2 / b ** 2 + m(3, 1) * rb) * ze) == 0)

# ---------------------------------------------------------------- 13. a growing wave of matter, told on even slices, obeys all of E9 with helper 0 (E11, E12)
f0, d0 = sp.symbols("f0 d0")
c_ = sp.cos(q * x)
# LCC4's gauge B = 0 (one potential): A = -C = phi, phi = f0 + d0 t^(-5/3)
ph = f0 + d0 * t ** Q(-5, 3)
A0, C0 = ph * c_, -ph * c_
# bits: d_t (a^2 v') = -d_x A;  clock: H*3(C' - H A) - lap C/a^2 + 4 pi G rho (div v + 3 C) = 0 gives div v
dvv = -(Hb * 3 * (sp.diff(C0, t) - Hb * A0) - sp.diff(C0, x, 2) / b ** 2) / rb - 3 * C0
v0 = sp.integrate(sp.expand(dvv), x)
assert sp.simplify(sp.diff(b ** 2 * sp.diff(v0, t), t) + sp.diff(A0, x)) == 0
gn0 = 3 * (sp.diff(C0, t) - Hb * A0)
zz = sp.simplify(gn0 / (q ** 2 / b ** 2 + 3 * rb))
A1, w1, C1 = A0 + sp.diff(zz, t), -sp.diff(zz, x), C0 + m(Hb, Hb / 2) * zz
def e9(A_, w_, C_, v_, sg=0):
    W_ = sp.diff(w_, x); l2 = lambda f: sp.diff(f, x, 2)
    gn = 3 * (sp.diff(C_, t) - Hb * A_) - W_ / b ** 2
    fd = 2 * (sp.diff(C_, t) - Hb * A_ - sg)
    hl = sp.diff(w_, t) + Hb * w_
    fl = w_ + b ** 2 * sp.diff(v_, t)
    ak = sp.diff(fd, t) + 3 * Hb * fd + 2 * rb * A_
    return [sp.simplify(e) for e in (sp.diff(gn - 3 * sg, x), Hb * (gn - 3 * sg) - l2(C_) / b ** 2 + rb * (sp.diff(v_, x) + 3 * C_), sp.diff(fd, x) - 2 * rb * fl,
        l2(A_ + C_) + sp.diff(hl, x) + b ** 2 * ak - l2(A_ + C_) - sp.diff(hl, x), b ** 2 * ak - l2(A_ + C_) - sp.diff(hl, x), sp.diff(fl, t) + sp.diff(A_, x))]
e_old, e_new = e9(A0, sp.Integer(0), C0, v0), e9(A1, w1, C1, v0)
say("13. the same wave on LCC4's slices obeys all but `level`, on even slices all", all(e == 0 for e in e_new) and all(e == 0 for e in e_old[1:]) and e_old[0] != 0)
hj = sp.simplify(-sp.diff(v0, x) / c_)
wide = 3 * rb * b ** 2 / q ** 2
dn = sp.simplify((hj - 3 * Hb * b ** 2 * sp.diff(hj, t) / q ** 2) / (1 + wide))
say("14. d'' + 2H d' = 4 pi G rho d at every length, and each kind's height is fed by the same d (E12)", sp.simplify(sp.diff(dn, t, 2) + 2 * Hb * sp.diff(dn, t) - m(1, Q(3, 2)) * rb * dn) == 0 and sp.simplify(sp.diff(hj, t, 2) + 2 * Hb * sp.diff(hj, t) - rb * dn) == 0)
al1, be1, ga1 = [sp.simplify(e / c_) for e in (A1, C1, C1)][0], sp.simplify(-zz / c_), sp.simplify(C1 / c_)
say("15. one potential, Poisson with the full G, and theta even (E12)", sp.simplify(al1 + sp.diff(be1, t) + ga1 + Hb * be1) == 0 and sp.simplify(-q ** 2 * (al1 + sp.diff(be1, t)) - rb * b ** 2 * dn) == 0 and sp.simplify(3 * (sp.diff(ga1, t) - Hb * al1) + q ** 2 * be1 / b ** 2) == 0)

# ---------------------------------------------------------------- 16. the history (E8)
A_, L_, T_ = sp.symbols("A L T", positive=True)
Gn = sp.symbols("G", positive=True)
size = (8 * sp.pi * Gn * A_ / L_) ** Q(1, 3) * sp.sinh(Q(3, 2) * sp.sqrt(L_ / 3) * T_) ** Q(2, 3)
fr = lambda vals: [abs(float((sp.diff(size, T_) / size).subs(vals) ** 2 - ((8 * sp.pi * Gn * A_ / size ** 3 + L_) / 3).subs(vals))) for _ in (0,)][0]
say("16. the size obeys H^2 = (8 pi G rho + Lambda)/3", all(fr({A_: u, L_: p, T_: s, Gn: g}) < 1e-12 for u, p, s, g in ((1.3, .7, .9, .2), (.4, 2.1, .3, 1.1))))

# ---------------------------------------------------------------- 17. the altered statements are false: the cases that show it
# F5: C = c0, S = 2 (C' - s) = -2 c0/t (so 4 pi G (nu y + mu kap) = c0/t^2), helper l = (a^3 s/3) x, s = c0/t: allowed, though the helper spreads
cc = sp.symbols("c0")
s5 = cc / t; S5 = -2 * s5; Y5 = cc / t ** 2
say("17. F5's case: E9 holds for an even ripple whose helper spreads by c0/t everywhere", sp.simplify(Hb * 3 * (0 - s5) + rb * 3 * cc) == 0 and sp.simplify(sp.diff(S5, t) + 3 * Hb * S5 + 2 * Y5) == 0)
# F1: still empty space, the time read as t - cos x: theta's ripple is -cos x, not even
say("18. F1's case: the time read as t - cos x in still empty space gives theta the ripple -cos x", sp.simplify(-sp.diff(-sp.diff(sp.cos(x), x), x) - m(-1, 1) * sp.cos(x)) == 0)
bad = [n for n, ok in res if not ok]
print(f"{len(res) - len(bad)} of {len(res)} ok" + (" (mutated run: these had to fail: " + "; ".join(n.split('.')[0] for n in bad) + ")" if MUT else ""))
sys.exit(0 if (bool(bad) == MUT) else 1)
