#!/usr/bin/env python3
"""OWH17, claims B (in numbers), C1, C2, D, known answers, sabotages (i) and (ii): plane ripples on patches, the full action of FROZEN_CRITERIA.md section 2.
  nice -n 10 python3 -B owh17_patch.py known | count | rest canonical | rest alt | even | control | apart   -> owh17_patch_<which>.out
The second-order action is written out by hand here (gravity, clock, dust at rest or streaming, any local W of the pulls); OWH12's and STA1's numbers are its known answers.
Counts are exact: the degree of the determinant in omega modulo two primes of 61 bits. Frequencies: 160 digits.
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True; os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
import random, time
from fractions import Fraction as Q
from multiprocessing import Pool
import mpmath as mp, owh17_law as L
HERE = os.path.dirname(os.path.abspath(__file__)); LG, bad = [], []; mp.mp.dps = 50
def say(s=""): LG.append(s); print(s, flush=True)
def ok(n, c, s): c = bool(c); say("%s %s  %s" % ("PASS" if c else "FAIL", n, s)); (None if c else bad.append(n))
G_, C_, MS, KPC = 6.6743e-11, 2.99792458e8, 1.98892e30, 3.0856776e19; GM = G_ * MS / C_ ** 2 / KPC; YR = 3.15576e7; UU = (C_ / KPC) ** 2
fr = lambda v: v if isinstance(v, Q) else Q(int(mp.nint(mp.mpf(v) * mp.mpf(10) ** 60)), 10 ** 60)
PRIMES = [2305843009213693921, 2305843009213693613]            # both 1 mod 4; tested below
def isprime(n): return all(pow(a, n - 1, n) == 1 for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37))
def good_primes():
    out, n = [], 2 ** 61 - 1
    while len(out) < 2:
        n -= 2
        if n % 4 == 1 and isprime(n): out.append(n)
    return out
PRIMES = good_primes()


def build(v, num, im, w):
    """the matrix q* M q of the second-order action at one omega. v: the patch; num: turns a Fraction into the number type; im: the unit i there"""
    half, k, g16 = num(Q(1, 2)), num(v["k"]), num(v["g16"]); dusts, kinds = v["dust"], v["kinds"]; nk = len(kinds); R3 = range(3)
    names = ["a", "b", "d", "al", "Bx", "By", "Bz"] + {"even": ["v"], "forced": ["q"], "lam": []}[v["clock"]]
    for i, q in enumerate(kinds): names += (["f%d%d" % (i, s) for s in R3] if q.get("free") else ["x%d" % i]) + ["u%d" % i]
    for j in range(len(dusts)): names += ["%s%d" % (c, j) for c in "XYZ"]
    ix = {n: i for i, n in enumerate(names)}; n = len(names); M = [[0] * n for _ in range(n)]
    def F(nm, nt=0, nz=0, c=1):
        a, b = 1, 1
        for _ in range(nt): a, b = a * (-im) * w, b * im * w
        for _ in range(nz): a, b = a * im * k, b * (-im) * k
        return {ix[nm]: (a * c, b * c)}
    def add(*fs):
        o = {}
        for f in fs:
            for i, (a, b) in f.items(): p = o.get(i, (0, 0)); o[i] = (p[0] + a, p[1] + b)
        return o
    def mul(c, f): return {i: (c * a, c * b) for i, (a, b) in f.items()}
    def quad(c, A, B):
        for i, (a1, c1) in A.items():
            for j, (a2, c2) in B.items(): M[i][j] += c * c1 * a2; M[j][i] += c * c2 * a1
    H = [[F("a"), F("b"), {}], [F("b"), F("d"), {}], [{}, {}, {}]]; al = F("al"); alz = F("al", 0, 1); az, bz, dz = F("a", 0, 1), F("b", 0, 1), F("d", 0, 1); B = [F("Bx"), F("By"), F("Bz")]; Bz_ = [F(x, 0, 1) for x in ("Bx", "By", "Bz")]; rt1 = mul(half, add(F("a"), F("d")))
    def rt2(c): quad(c * half, F("a"), F("d")); quad(-c * half, F("b"), F("b")); quad(-c * half, rt1, rt1)                 # (ad - b^2)/2 - (a+d)^2/8
    # gravity and clock: N sqrt(h) R3 to second order, and k_ij k^ij - (1 + lam) k^2
    quad(g16, alz, add(az, dz)); quad(g16 * half, az, dz); quad(-g16 * half, bz, bz)
    K = {(0, 0): mul(half, F("a", 1)), (1, 1): mul(half, F("d", 1)), (2, 2): mul(-1, Bz_[2]), (0, 1): mul(half, F("b", 1)), (0, 2): mul(-half, Bz_[0]), (1, 2): mul(-half, Bz_[1])}
    if v["clock"] == "even":
        for s in R3: K[s, s] = add(K[s, s], F("v", 0, 1, -1))
    tr = add(K[0, 0], K[1, 1], K[2, 2])
    for (i, j), f in K.items(): quad(g16 if i == j else 2 * g16, f, f)
    quad(-g16 * (1 + num(v.get("lam", Q(0)))), tr, tr)
    if v["clock"] == "forced": quad(g16, F("q"), {i: (a * im * k, b * (-im) * k) for i, (a, b) in tr.items()})
    # dust, at rest or streaming with V through the clock's frame; s = (1 - V^2)^(1/2)
    for j, d in enumerate(dusts):
        r, V, s = num(d["rho"]), [num(x) for x in d.get("V", (Q(0),) * 3)], num(d.get("s", Q(1))); si = num(1 / d.get("s", Q(1))); xi = [F("%s%d" % (c, j)) for c in "XYZ"]
        du = [add(F("%s%d" % (c, j), 1), F("%s%d" % (c, j), 0, 1, V[2]), B[a]) for a, c in enumerate("XYZ")]; c2 = -r * si * half; X1 = mul(2, al)
        for a in R3:
            X1 = add(X1, mul(-2 * V[a], du[a]))
            for b in R3: X1 = add(X1, mul(-V[a] * V[b], H[a][b]))
        quad(c2, al, al); quad(2 * c2, alz, xi[2])
        for a in R3:
            quad(-c2, du[a], du[a]); quad(-2 * c2 * V[a], Bz_[a], xi[2])
            for b in R3: quad(2 * c2 * V[a], H[a][b], B[b]); quad(-2 * c2 * V[a], H[a][b], du[b]); quad(-c2 * V[a] * V[b], [[az, bz, {}], [bz, dz, {}], [{}, {}, {}]][a][b], xi[2])
        quad(r * num(Q(1, 8)) * si * si * si, X1, X1)
        i = d.get("kind")
        if i is not None:
            quad(-r, F("u%d" % i, 0, 1), xi[2])
            if not kinds[i].get("rate", 1): quad(-r, al, add(F("u%d" % i), *[mul(num(kinds[i]["S"][a]), xi[a]) for a in R3]))
    # the push
    P = [[num(x) for x in q["P"]] for q in kinds]; Sb = [[num(x) for x in q["S"]] for q in kinds]; p = [[F("f%d%d" % (i, s)) for s in R3] if q.get("free") else [{}, {}, F("x%d" % i, 0, 1)] for i, q in enumerate(kinds)]; hv = lambda A: [add(*[mul(A[b], H[a][b]) for b in R3]) for a in R3]; HP = [hv(x) for x in P]; HS = [hv(x) for x in Sb]; con = lambda A, f: add(*[mul(A[a], f[a]) for a in R3])
    for i, q in enumerate(kinds):
        PS = sum(a * b for a, b in zip(P[i], Sb[i])); uz = F("u%d" % i, 0, 1); one = add(con(Sb[i], p[i]), mul(P[i][2], uz), mul(-1, con(Sb[i], HP[i])))
        quad(1, p[i][2], uz)
        for a in R3: quad(-1, p[i][a], HS[i][a]); quad(1, HP[i][a], HS[i][a])
        quad(-1, HP[i][2], uz); quad(1, rt1, one); rt2(PS); quad(num(q["nu"]), rt1, F("u%d" % i))
        if not q.get("rate", 1): quad(1, al, one); quad(PS, al, rt1); quad(num(q["nu"]), al, F("u%d" % i))
    if v.get("W"):
        W0, w1, w2 = v["W"]; W0 = num(W0); g1 = {}
        rt2(-W0); quad(-W0, al, rt1)
        for (i, j), c in w1.items():
            c = num(c); g1[i, j] = add(con(P[i], p[j]), con(P[j], p[i]), mul(-1, con(P[j], HP[i]))); quad(-c, add(al, rt1), g1[i, j])
            for a in R3: quad(-c, p[i][a], p[j][a]); quad(c, p[i][a], HP[j][a]); quad(c, p[j][a], HP[i][a]); quad(-c, HP[i][a], HP[j][a])
        for (A, C), c in w2.items():
            if c != 0: quad(-num(c) * half, g1[A], g1[C])
    return names, M


def modular(v, pr):
    """(names, function omega -> matrix) over the integers modulo pr"""
    def num(x): x = Q(x); return x.numerator % pr * pow(x.denominator % pr, -1, pr) % pr
    i_ = next(r for r in (pow(g, (pr - 1) // 4, pr) for g in range(2, 50)) if r * r % pr == pr - 1)
    return lambda w: (lambda nM: (nM[0], [[x % pr for x in r] for r in nM[1]]))(build(v, num, i_, w % pr))
def det_mod(A, pr):
    A = [r[:] for r in A]; n = len(A); d = 1
    for c in range(n):
        q = next((r for r in range(c, n) if A[r][c]), None)
        if q is None: return 0
        if q != c: A[c], A[q] = A[q], A[c]; d = -d
        d = d * A[c][c] % pr; iv = pow(A[c][c], -1, pr); Ac = A[c]
        for r in range(c + 1, n):
            f = A[r][c] * iv % pr
            if f: Ar = A[r]; A[r] = [0] * (c + 1) + [(Ar[j] - f * Ac[j]) % pr for j in range(c + 1, n)]
    return d % pr
def degree(v):
    """degree of the determinant in omega, modulo two primes; the two must agree"""
    out = []
    for pr in PRIMES:
        f = modular(v, pr); m = 2 * len(f(1)[0]) + 2; X = list(range(1, m + 1)); Y = [det_mod(f(x)[1], pr) for x in X]; c = Y[:]                 # Newton's divided differences, then to plain powers
        for a in range(1, m):
            for b in range(m - 1, a - 1, -1): c[b] = (c[b] - c[b - 1]) * pow(X[b] - X[b - a], -1, pr) % pr
        p = [0] * m
        for a in range(m - 1, -1, -1):
            q = [0] * m
            for e in range(m - 1): q[e + 1] = p[e]
            p = [(q[e] - X[a] * p[e]) % pr for e in range(m)]; p[0] = (p[0] + c[a]) % pr
        out.append(max((e for e in range(m) if p[e]), default=-1))
    assert out[0] == out[1], out; return out[0]
def extra(v): return Q(degree(v), 2) - 2 - 3 * len(v["dust"])
def rate_stands(v):
    """claim B: put the kinds' potentials (or fluxes) in, and read the coefficient of (clock's rate)^2 that is left; 0 = linear. exact, modulo both primes"""
    o = []
    for pr in PRIMES:
        nm, M = modular(v, pr)(12345); I = [i for i, n in enumerate(nm) if n[0] in "xuf" and n[1:].isdigit()]; a = nm.index("al"); A = [[M[i][j] for j in I] + [M[i][a]] for i in I]; n = len(I)
        for c in range(n):
            q = next(r for r in range(c, n) if A[r][c]); A[c], A[q] = A[q], A[c]; iv = pow(A[c][c], -1, pr); A[c] = [x * iv % pr for x in A[c]]
            for r in range(n):
                if r != c and A[r][c]: f = A[r][c]; A[r] = [(x - f * y) % pr for x, y in zip(A[r], A[c])]
        o.append((M[a][a] - sum(M[a][j] * A[r][n] for r, j in enumerate(I))) % pr)
    return o


def det_mp(A):
    A = [r[:] for r in A]; n = len(A); d = mp.mpf(1)
    for c in range(n):
        q = max(range(c, n), key=lambda r: abs(A[r][c]))
        if A[q][c] == 0: return mp.mpf(0)
        if q != c: A[c], A[q] = A[q], A[c]; d = -d
        d *= A[c][c]; Ac = A[c]
        for r in range(c + 1, n):
            if A[r][c] != 0:
                f = A[r][c] / Ac[c]; Ar = A[r]
                for j in range(c + 1, n):
                    if Ac[j] != 0: Ar[j] = Ar[j] - f * Ac[j]
    return d
def roots(v, deg, dps=160):
    """omega^2 of every motion on a patch at rest (the determinant is even in omega); one place more than needed is the check"""
    old, mp.mp.dps = mp.mp.dps, dps; num = lambda x: mp.mpf(Q(x).numerator) / Q(x).denominator; g = num(v["k"]); Z = [build(v, num, mp.mpc(0, 1), mp.mpf(x))[1] for x in (0, 1, -1)]; n = len(Z[0]); sc = []
    T = [[(Z[0][i][j], (Z[1][i][j] - Z[2][i][j]) / 2, (Z[1][i][j] + Z[2][i][j]) / 2 - Z[0][i][j]) for j in range(n)] for i in range(n)]
    for i in range(n): sc.append(1 / mp.sqrt(max(abs(T[i][j][0]) + g * abs(T[i][j][1]) + g * g * abs(T[i][j][2]) for j in range(n))))
    def val(x): w = mp.sqrt(x) * g; return mp.re(det_mp([[sc[i] * sc[j] * (T[i][j][0] + w * T[i][j][1] + w * w * T[i][j][2]) for j in range(n)] for i in range(n)]))
    X = [mp.mpf(j + 1) / 2 for j in range(deg // 2 + 2)]; Y = [val(x) for x in X]; m = len(X) - 1; c = mp.lu_solve(mp.matrix([[x ** j for j in range(m)] for x in X[:m]]), mp.matrix(Y[:m])); assert abs(sum(c[j] * X[m] ** j for j in range(m)) / Y[m] - 1) < mp.mpf(10) ** -60, "degree"
    c = list(c)[::-1]; top = max(abs(x) for x in c)
    while abs(c[-1]) < top * mp.mpf(10) ** -115: c.pop()
    q = abs(c[-1] / c[0]) ** (mp.mpf(1) / (len(c) - 1)); c = [x * q ** (len(c) - 1 - i) / (c[0] * q ** (len(c) - 1)) for i, x in enumerate(c)]; r = sorted([x * q * g ** 2 for x in mp.polyroots(c, maxsteps=3000, extraprec=800)], key=abs); mp.mp.dps = old; return r
def slow(v):
    """omega^2 of matter in the slow limit: one pull for all, and the second slopes of W between the kinds"""
    num = lambda x: mp.mpf(Q(x).numerator) / Q(x).denominator; d = v["dust"]; n = len(d); B = mp.matrix(n); four = 1 / (4 * num(v["g16"])); P = [[num(x) for x in q["P"]] for q in v["kinds"]]; z = 2
    def h(a, b):
        W0, w1, w2 = v["W"]; r = (2 if a == b else 1) * num(w1[min(a, b), max(a, b)]); dg = lambda A, i: (P[A[1]][z] if A[0] == i else 0) + (P[A[0]][z] if A[1] == i else 0)
        return r + sum(num(c) * dg(A, a) * dg(C, b) for (A, C), c in w2.items() if c != 0)
    for a in range(n):
        for b in range(n): i, j = d[a].get("kind"), d[b].get("kind"); B[a, b] = num(d[a]["rho"]) * (four - (h(i, j) if v.get("W") and i is not None and j is not None else 0))
    return [-B[0, 0]] if n == 1 else sorted([-mp.re(x) for x in mp.eig(B, left=False, right=False)], key=float)               # mpmath gives a list in a list for one number


def patch(foot, D, rho, rord, wl, clock="even", lam=0, law="F", bag=L.BG, free=False, shrink=1.):
    """D: list of pulls over a0 (vectors, kind 0 first); rho: calm densities of the kinds, rord: ordinary, Msun/kpc^3; wl in kpc. shrink: all densities and a0^2 times this"""
    a = L.FOOT[foot] / C_ ** 2 * KPC * mp.sqrt(shrink); w, w1, w2 = L.gram(D, L.terms(len(D) - 1, bag, law)); c = a / (4 * mp.pi); m = len(D); A = L.pairs(m)
    W = (fr(w * a * a / (4 * mp.pi)), {q: fr(4 * mp.pi * x) for q, x in w1.items()}, {q: fr(4 * mp.pi / c / c * x) if x else Q(0) for q, x in w2.items()}); P = [[fr(c * x) for x in d] for d in D]
    return finish(dict(k=fr(2 * mp.pi / wl), g16=1 / (16 * fr(mp.pi)), clock=clock, lam=fr(lam), W=W, kinds=[dict(P=P[i], nu=fr(rho[i] * GM * shrink), free=free) for i in range(m)], dust=[dict(rho=fr(r * GM * shrink), kind=i) for i, r in enumerate(rho)] + [dict(rho=fr(rord * GM * shrink))]))
def finish(v):
    """the resting slopes of the potentials, S_i = dW/dP_i, from W itself"""
    w1 = v["W"][1]; P = [q["P"] for q in v["kinds"]]
    for i, q in enumerate(v["kinds"]): q["S"] = [sum((2 if i == j else 1) * w1[min(i, j), max(i, j)] * P[j][s] for j in range(len(P))) for s in range(3)]
    return v
def off(v):
    """the same patch without any push"""
    return {**v, "kinds": [], "W": None, "dust": [{"rho": d["rho"]} for d in v["dust"]]}


def one(job):
    tag, v = job; num = lambda x: mp.mpf(Q(x).numerator) / Q(x).denominator; n = degree(v); nd = len(v["dust"]); r = roots(v, n); kk = num(v["k"]); four = sum(num(d["rho"]) for d in v["dust"]) / (4 * num(v["g16"])); im = max([float(abs(mp.im(x) / mp.re(x))) for x in r if abs(x) > 0] + [0]); r = [mp.re(x) for x in r]
    gw = [x for x in r if abs(x / kk ** 2 - 1) < 1e-3]; mat = sorted([x for x in r if 1e-9 * four < abs(x) < .5 * kk ** 2], key=float); ex = [x for x in r if abs(x) >= .5 * kk ** 2 and x not in gw]; s = [x for x in slow(v) if abs(x) > 1e-9 * four]
    return dict(tag=tag, extra=Q(n, 2) - 2 - 3 * nd, gw=len(gw), gwoff=float(max([abs(x / kk ** 2 - 1) for x in gw] + [0])), size=float(four / kk ** 2), ex=[float(x / kk ** 2) for x in ex], mat=[float(x / four) for x in mat], slow=[float(x / four) for x in s], im=im)
def miss(r): return max([abs(a / b - 1) for a, b in zip(r["mat"], r["slow"])] + [0]) if len(r["mat"]) == len(r["slow"]) else 9.
def tell(r): say("  %-92s extra %s, gravity waves %d (off %.1e)%s; matter %s, slow limit %s" % (r["tag"], r["extra"], r["gw"], r["gwoff"], "".join("; also %.4g k^2" % x for x in r["ex"]), ", ".join("%.6g" % x for x in r["mat"]), ", ".join("%.6g" % x for x in r["slow"])))
def run(jobs):
    with Pool(int(os.environ.get("OWH17_PROCS", "1"))) as p: return p.map(one, jobs, chunksize=1)
def unit(g): x = [mp.mpf(g.gauss(0, 1)) for _ in range(3)]; n = mp.sqrt(sum(y * y for y in x)); return [y / n for y in x]
flux = lambda e: mp.mpf(e) / (1 + mp.mpf(e)) + L.EPS * e
at = lambda deg, az=0: [mp.sin(mp.radians(deg)) * mp.cos(mp.radians(az)), mp.sin(mp.radians(deg)) * mp.sin(mp.radians(az)), mp.cos(mp.radians(deg))]
sc = lambda c, u: [c * x for x in u]


def known():
    Z = [mp.mpf(0)] * 3; v = patch("canonical", [Z, sc(flux(.3), at(45))], [0, 3e6], 1e6, 10); v["dust"] = v["dust"][1:]; r = one(("OWH12's first patch, a loose kind without charge beside it", v)); tell(r)
    ok("KNOWN ANSWER, OWH12's first patch", r["extra"] == 0 and r["gw"] == 2 and abs(r["mat"][0] / -.4733459 - 1) < 1e-6 and abs(r["mat"][1] / .5895051 - 1) < 1e-6, "matter %.7f, %.7f; wanted -0.4733459, +0.5895051. The empty kind 0 changes nothing" % tuple(r["mat"]))
    v = patch("canonical", [Z, sc(mp.mpf(".334833"), at(30)), sc(mp.mpf(".06"), at(60, 90))], [0, 2e6, 5e5], 1e6, 10, bag=.0752216184); v["dust"] = v["dust"][1:]; r = one(("the second way's patch with two kinds", v)); tell(r)
    ok("KNOWN ANSWER, two kinds", r["extra"] == 0 and max(abs(a / b - 1) for a, b in zip(r["mat"], (-2.5022428, -.4014931, .7682649))) < 1e-5, "matter %s; wanted -2.5022428, -0.4014931, +0.7682649 (with OWH12's own b, 0.0752216184; this lane takes LTF1's 0.0752)" % ", ".join("%.7f" % x for x in r["mat"]))
    v = patch("canonical", [sc(flux(.3), at(45))], [3e6], 1e6, 10, clock="lam", lam=1e-3, free=True); r = one(("STA1: one push for all, free flux, old clock", v)); tell(r)
    ok("KNOWN ANSWER, STA1's ripple", r["extra"] == 1 and len(r["ex"]) == 1 and abs(r["ex"][0] / 6.311e12 - 1) < 1e-3, "omega^2/k^2 = %.5g, wanted 6.311e12" % (r["ex"] or [0])[0])


def rnd(g, m, free=False, clock="even", rates=None, lam=0, V=None, nd=None, law=None):
    """a patch with random numbers, W with no meaning: random value, first and second slopes, not convex"""
    q = lambda lo=-1, hi=1: Q(g.randint(int(lo * 997), int(hi * 997)) or 1, g.randint(500, 1500)); A = L.pairs(m); w2 = {}
    for i, a in enumerate(A):
        for c in A[i:]: w2[a, c] = w2[c, a] = q()
    V = V or {}; nd = m + 1 if nd is None else nd; rho = [abs(q()) + Q(1, 50) for _ in range(nd)]
    return finish(dict(k=Q(7, 3), g16=Q(3, 151), clock=clock, lam=Q(lam), W=(q(), {a: q() for a in A}, w2), kinds=[dict(P=[q() if i < nd else Q(0) for _ in range(3)], nu=rho[i] if i < nd else Q(0), free=free, rate=1 if rates is None else rates[i]) for i in range(m)], dust=[dict(rho=rho[j], **({"kind": j} if j < m else {}), **({"V": V[j][0], "s": V[j][1]} if j in V else {})) for j in range(nd)]))


def count():
    say("\nB in exact numbers: random W of three pulls (loose, halo 1, halo 2), random slopes and second slopes. What is left of (clock's rate)^2 once the potentials are put in, modulo two primes of 61 bits"); g = random.Random(17)
    z = [rate_stands(rnd(g, m)) for m in (1, 2, 3, 4, 5) for _ in range(4)]; ok("B, the rate stands linearly", all(x == [0, 0] for x in z), "%d random W of 1 to 5 kinds: nothing is left" % len(z))
    z = [rate_stands(rnd(g, 3, free=True)) for _ in range(4)]; y = [rate_stands(rnd(g, 3, rates=(0, 1, 1))) for _ in range(4)]; ok("B, controls", all(0 not in x for x in z + y), "with free fluxes, or with the loose charge's potential without the clock's rate, something is left each time")
    say("\nC2, motions beyond two gravity waves and three per dust. Three kinds (loose, two halos) and ordinary matter, random W"); show = lambda c: ", ".join(str(x) for x in c)
    R = [extra(rnd(g, 3)) for _ in range(6)]; ok("C2, at rest", R == [0] * 6, "six random states in random directions: %s" % show(R))
    u, t = (Q(2, 3), Q(1, 3), Q(2, 3)), (Q(6, 7), Q(2, 7), Q(3, 7)); mv = lambda a, s, d: (tuple(a * x for x in d), s); A, B_ = (Q(3, 5), Q(4, 5)), (Q(-5, 13), Q(12, 13))
    for nm, V in (("loose charge streams", {0: mv(*A, u)}), ("halo 1's charge streams", {1: mv(*A, u)}), ("loose charge and both halos' charge stream, three ways", {0: mv(*A, u), 1: mv(*B_, t), 2: mv(Q(8, 17), Q(15, 17), (Q(1, 9), Q(8, 9), Q(4, 9)))})):
        r = {c: [extra(rnd(g, 3, clock=c, V=V, lam=Q(1, 1000) if c == "lam" else 0)) for _ in range(3)] for c in ("even", "lam", "forced")}; ok("C2, %s, even clock" % nm, r["even"] == [0] * 3, "momentum not balanced: %s" % show(r["even"])); ok("C2, the same, OWH12's clock", r["lam"] == [Q(1, 2)] * 3, "half a motion wanted: %s; expansion merely forced to be even: %s" % (show(r["lam"]), show(r["forced"])))
    R = []
    for _ in range(3):
        v = rnd(g, 3, V={0: mv(*A, u), 1: mv(*B_, u), 2: mv(*A, t), 3: mv(*B_, t)})                                    # Sum rho V/s = 0, pair by pair
        for a, b in ((0, 1), (2, 3)): v["dust"][b]["rho"] = v["dust"][a]["rho"] * Q(3, 4) / Q(5, 12)
        for i in range(3): v["kinds"][i]["nu"] = v["dust"][i]["rho"]
        R.append((extra(v), extra({**v, "clock": "lam", "lam": Q(1, 1000)})))
    ok("C2, all stream, momentum balanced", all(a == 0 and b == 0 for a, b in R), "even clock %s, OWH12's clock %s: none is right for both" % (show(a for a, b in R), show(b for a, b in R)))
    R = [extra(rnd(g, 3, rates=(0, 1, 1))) for _ in range(4)] + [extra(rnd(g, 3, rates=(0, 1, 1), clock="lam", lam=Q(1, 1000))) for _ in range(4)]; ok("SABOTAGE (i), loose charge's potential without the clock's rate", any(x != 0 for x in R), "at rest: even clock %s; OWH12's clock %s. The even clock hides it at rest, as OWH13 found for the free flux" % (show(R[:4]), show(R[4:]))); R = [extra(rnd(g, 3, rates=(0, 1, 1), V={0: mv(*A, u)})) for _ in range(4)]; say("  no vote: the same with the even clock where loose charge streams, momentum not balanced: %s" % show(R))
    R = [extra(rnd(g, 3, free=True, clock="lam", lam=Q(1, 1000))) for _ in range(4)]; r = [extra(rnd(g, 3, free=True)) for _ in range(4)]; ok("SABOTAGE (ii), free fluxes with the old clock", any(x != 0 for x in R), "old clock %s; no vote, even clock %s" % (show(R), show(r)))
    R = []
    for _ in range(3): v = rnd(g, 4, nd=3); R.append(extra(v))
    say("  no vote: a fourth kind without charge and with a random W that reads it: extra %s (its charge is nil, so it can carry nothing)" % show(R))


def rest(ft):
    say("\nC1, %s: loose charge (kind 0), halo 1, halo 2, ordinary matter at rest. D in a0, angle to the ripple" % ft); g = random.Random(12 if ft == "canonical" else 13); J, K = [], []
    for two in (0, 1):
        for lo in ("below", "above"):
            for wall in (0, 1):
                for i in range(6):
                    d0 = g.uniform(.2, .97) * L.D0 if lo == "below" else float(flux(10 ** g.uniform(-1.09, .7))); d1 = g.uniform(.55, .97) * L.D0 if wall else float(flux(10 ** g.uniform(-1.09, .7))); D = [sc(d0, unit(g)), sc(d1, unit(g))] + ([sc(float(flux(10 ** g.uniform(-1.09, .7))), unit(g))] if two else [])
                    if i == 5: n = mp.sqrt(sum((a + b) ** 2 for a, b in zip(D[0], D[1]))); t = (L.D0 + .5 * L.E0 * L.EPS); D = [sc(t / n, D[0]), sc(t / n, D[1])] + D[2:]                     # the sum of both pulls on the steep step
                    rho = [10 ** g.uniform(4.5, 6.5) for _ in D]; rho[1] = 10 ** g.uniform(3.3, 4) if wall else rho[1]; wl = 10 ** g.uniform(0, 1.3); nn = [float(mp.sqrt(sum(x * x for x in d))) for d in D]; T = [float(mp.sqrt(sum((a + b) ** 2 for a, b in zip(D[0], d)))) for d in D[1:]]
                    J.append(("%s, loose %s the threshold, halo 1 %s; D %s, |D_0+D_k| %s, wave %.1f" % ("two halos" if two else "one halo", lo, "in its wall" if wall else "out of it", " ".join("%.4f" % x for x in nn), " ".join("%.4f" % x for x in T), wl), patch(ft, D, rho, 10 ** g.uniform(5, 6.5), wl)))
    t0 = time.time(); R = run(J); [tell(r) for r in R]; ok("C1, " + ft, all(r["extra"] == 0 and r["gw"] == 2 and not r["ex"] and miss(r) < 1e-3 for r in R), "%d patches: %d with an extra motion, %d with other than two gravity waves; matter as in the slow limit to %.1e; no omega^2 has an imaginary part above %.0e" % (len(R), sum(r["extra"] != 0 or bool(r["ex"]) for r in R), sum(r["gw"] != 2 for r in R), max(miss(r) for r in R), max(r["im"] for r in R)))
    K = [J[i] for i in (3, 10, 27, 46)]; S = []
    for tag, v in K:
        o = one((tag, off(v))); S.append((next(r for r in R if r["tag"] == tag), o))
    say("\nD, gravity waves, %s: omega^2/k^2 - 1 with the push, and on the same patch without it (4 pi G rho/k^2 behind it): %s" % (ft, "; ".join("%.1e, %.1e (%.1e)" % (a["gwoff"], b["gwoff"], a["size"]) for a, b in S)))
    T = []
    for i in (3, 46):
        g2 = random.Random(5); tag = J[i][0]; x = []
        for c in (1, 1e-2, 1e-4):
            D = [sc(.05 if i == 3 else .2, unit(g2)), sc(.3, unit(g2)), sc(.15, unit(g2))]; x.append(one((tag, patch(ft, D, [1e6, 2e6, 1e6], 1e6, 10, shrink=c)))["gwoff"]); g2 = random.Random(5)
        T.append(x)
    q = max(a["gwoff"] / a["size"] for a in R); ok("D, waves, " + ft, q < 1 and all(x[1] < 1.1e-2 * x[0] and x[2] < 1.1e-2 * x[1] for x in T), "on all %d patches off light's speed by at most %.1e, never more than %.1e of the patch's own error, 4 pi G rho/k^2 (as OWH13's D5 has it); densities and a0^2 made 100 and 10,000 times smaller: %s. So light's speed in the limit" % (len(R), max(a["gwoff"] for a in R), q, "; ".join(", ".join("%.1e" % y for y in x) for x in T)))
    n = sum(a["gwoff"] > 1.01 * b["gwoff"] + 1e-40 for a, b in S); ok("D, waves, the strict reading, " + ft, n == 0, "farther off than ordinary gravity's own waves on the same patch in %d of %d cases; with matter at rest those are exact, and the push's stress adds a little. Against matter with the same stress: owh17_patch_control.out" % (n, len(S))); say("  (%.0f s)" % (time.time() - t0))


def even():
    say("\nD, all calm charge loose and even: no pull at rest, so W and its slopes are nil up to the threshold"); Z = [mp.mpf(0)] * 3
    for ft in L.FOOT:
        d = []
        for wl, rho, ro in ((10, 3e6, 1e6), (1, 3e6, 1e6), (100, 3e5, 6e4)):
            v = patch(ft, [Z], [rho], ro, wl); a, b = one(("even", v)), one(("off", off(v))); w = patch(ft, [Z, Z, Z], [rho, 0, 0], ro, wl); w["dust"] = [w["dust"][0], w["dust"][3]]; c = one(("with two kinds without charge beside it", w)); d.append((a["extra"], b["extra"], c["extra"], a["gw"], max([abs(x / y - 1) for x, y in zip(a["mat"], b["mat"])] + [abs(a["gwoff"] - b["gwoff"])]), max([abs(x / y - 1) for x, y in zip(c["mat"], b["mat"])] + [abs(c["gwoff"] - b["gwoff"])]), a["mat"]))
        ok("D, even loose charge, " + ft, all(x[:4] == (0, 0, 0, 2) and x[4] < 1e-12 and x[5] < 1e-12 and len(x[6]) == 1 and abs(x[6][0] + 1) < 1e-3 for x in d), "counts and frequencies those of the push switched off, to %.0e; matter falls together at %s times 4 pi G rho; kinds without charge change nothing" % (max(max(x[4], x[5]) for x in d), ", ".join("%.6f" % x[6][0] for x in d)))


def stress(v):
    """largest stress of the resting push on a patch, by size: Sum P_i S_i + delta (W - Sum P_i.S_i), G = c = 1, per kpc^2"""
    num = lambda x: mp.mpf(Q(x).numerator) / Q(x).denominator; P = [[num(x) for x in q["P"]] for q in v["kinds"]]; S_ = [[num(x) for x in q["S"]] for q in v["kinds"]]; tr = sum(a * b for p, q in zip(P, S_) for a, b in zip(p, q)); M = mp.matrix(3)
    for a in range(3):
        for b in range(3): M[a, b] = sum(p[a] * q[b] + p[b] * q[a] for p, q in zip(P, S_)) / 2 + ((num(v["W"][0]) - tr) if a == b else 0)
    return max(abs(x) for x in mp.eigsy(M, eigvals_only=True))
def control():
    """added after the freeze, no vote: is the push's leftover in the gravity waves more than what ordinary matter with the same stress leaves on the same flat patch?"""
    say("\nno vote. Gravity waves on a flat patch: |omega^2/k^2 - 1| over 16 pi G x stress/k^2, for the resting push, and for ordinary gravity alone with the same amount of stress: ordinary cold matter in two streams, +V and -V"); g = random.Random(99); A, B_ = [], []
    for ft in L.FOOT:
        for D, rho, wl in (((.05, .3, .15), (1e6, 2e6, 1e6), 10), ((.2, .5, .3), (1e6, 2e6, 1e6), 10), ((.3, .9, .6), (3e6, 2e6, 2e6), 3), ((.02, .06, .4), (3e5, 1e4, 1e6), 20)):
            v = patch(ft, [sc(d, unit(g)) for d in D], list(rho), 1e6, wl); num = lambda x: mp.mpf(Q(x).numerator) / Q(x).denominator; kk = num(v["k"]); sg = stress(v); a = one(("push", v)); r0 = sum(d["rho"] for d in v["dust"][:-1]); V2 = sg / num(r0); q = fr((1 - mp.sqrt(1 - V2)) / mp.sqrt(V2)); Vn, s_ = 2 * q / (1 + q * q), (1 - q * q) / (1 + q * q); o = []
            for u in ((Q(1), Q(0), Q(0)), (Q(2, 3), Q(1, 3), Q(2, 3)), (Q(0), Q(0), Q(1))):
                w = dict(k=v["k"], g16=v["g16"], clock="even", lam=Q(0), W=None, kinds=[], dust=[dict(rho=r0 / 2, V=tuple(z * Vn * x for x in u), s=s_) for z in (1, -1)] + [v["dust"][-1]]); n = degree(w); x = [z for z in roots(w, n) if abs(z / kk ** 2 - 1) < 1e-3]; o.append((len(x), float(max(abs(z / kk ** 2 - 1) for z in x)), Q(n, 2) - 2 - 9))
            c = float(16 * mp.pi * sg / kk ** 2); A.append(a["gwoff"] / c); B_ += [q[1] / c for q in o]; say("  %-9s D %s, wave %g: the push %.1e, that is %.2f; streams of %.0f km/s along three directions: %s, that is %s" % (ft, D, wl, a["gwoff"], a["gwoff"] / c, float(Vn) * C_ / 1e3, ", ".join("%.1e" % q[1] for q in o), ", ".join("%.2f" % (q[1] / c) for q in o)))
    for D, rho in (((.05, .3, .15), (1e6, 2e6, 1e6)), ((.3, .9, .6), (3e6, 2e6, 2e6))):
        U_ = [unit(g) for _ in D]; o = []
        for wl in (1, 10, 100): v = patch("canonical", [sc(d, x) for d, x in zip(D, U_)], list(rho), 1e6, wl); kk = mp.mpf(v["k"].numerator) / v["k"].denominator; o.append([float(mp.re(z) - kk ** 2) for z in roots(v, degree(v)) if abs(z / kk ** 2 - 1) < 1e-3])
        say("  canonical D %s: omega^2 - k^2 per kpc^2, waves of 1, 10, 100 kpc: %s" % (D, "; ".join(", ".join("%.4e" % y for y in x) for x in o)))
    say("  push: %.2f to %.2f; ordinary matter with the same stress: %.2f to %.2f. The same order, not less: in %d of %d cases the push leaves more than the streams do. The leftover is the same number at every length, so it is not another speed: it fades as the square of the length, and short waves run at light's. A flat patch leaves out the bending that a stress of this size makes, and cannot judge a leftover of that size" % (min(A), max(A), min(B_), max(B_), sum(a > max(B_[3 * i:3 * i + 3]) for i, a in enumerate(A)), len(A)))


def apart():
    """added after the freeze, no vote: the size of F3's fault in the full action"""
    say("\nno vote, F3's size. Loose charge and the charge of n halos in one place, nothing else. Pulls of the halos 0.05 to 0.5 a0 (out of the wall), densities 1 to 10 of each other, all directions at random. The fastest fall, as a rate over that of free fall, (4 pi G rho)^(1/2) with all charge there"); g = random.Random(41); num = lambda x: mp.mpf(Q(x).numerator) / Q(x).denominator; K = []
    def rate(v): z = slow(v); t = sum(num(d["rho"]) for d in v["dust"]) / (4 * num(v["g16"])); return float(mp.sqrt(max(-z[0] / t, 0)))
    for n, m in ((1, 300), (2, 300), (5, 150)):
        for nm, d0 in (("nothing", 1e-4), ("0.81 of the threshold", .06), ("on the steep step", L.D0 + .5 * L.E0 * L.EPS), ("1.01", float(flux(.0805))), ("1.35", .1), ("2.7", .2), ("6.8", .5), ("12", .9), ("27", 2.)):
            T = []
            for _ in range(m):
                dk = [g.choice((g.uniform(.03, .5) * L.D0, float(flux(10 ** g.uniform(-1.09, -.01))))) for _ in range(n)]; v = patch("canonical", [sc(d0, unit(g))] + [sc(x, unit(g)) for x in dk], [10 ** g.uniform(5.5, 6.5) for _ in range(n + 1)], 1e6, 10); v["dust"].pop(); T.append((rate(v), v))
            T.sort(key=lambda q: q[0]); K.append(("%d halos, loose pull %s, the fastest" % (n, nm), T[-1][1])); say("  %d halo%s, loose pull %-22s middle %.2f, one in ten above %.2f, one in a hundred above %.2f, most %.2f" % (n, " " if n == 1 else "s", nm + ":", T[m // 2][0], T[9 * m // 10][0], T[99 * m // 100][0], T[-1][0]))
    say("\nno vote, does a loose medium fall through this term? Loose charge alone in a place, the pulls of n halos pass through it from elsewhere. Rate over free fall; ordinary cold matter has 1.00")
    for n, m in ((0, 20), (1, 400), (2, 400), (10, 200)):
        for nm, d0 in (("nothing", 1e-4), ("0.81 of the threshold", .06), ("on the steep step", L.D0 + .5 * L.E0 * L.EPS), ("1.01", float(flux(.0805))), ("1.35", .1), ("2.7", .2), ("6.8", .5), ("12", .9)):
            T = []
            for _ in range(m): dk = [float(10 ** g.uniform(-3, -.3)) for _ in range(n)]; v = patch("canonical", [sc(d0, unit(g))] + [sc(x, unit(g)) for x in dk], [1e6] + [0] * n, 1e6, 10); v["dust"] = v["dust"][:1]; T.append(rate(v))
            T.sort(); say("  %2d halos, loose pull %-22s middle %.2f, one in ten above %.2f, one in a hundred above %.2f, most %.2f" % (n, nm + ":", T[m // 2], T[9 * m // 10], T[99 * m // 100], T[-1]))
    R = run([K[i] for i in (2, 11, 13, 15, 17, 20, 23)]); ok("check, full action", all(r["extra"] == 0 and r["gw"] == 2 and not r["ex"] and miss(r) < 1e-3 for r in R), "on %d of the fastest the full action gives the slow limit's rates to %.0e, and no extra motion" % (len(R), max(miss(r) for r in R)))


if __name__ == "__main__":
    a = sys.argv[1:]; say("OWH17 patches, %s. %s" % (" ".join(a), L.END)); {"known": known, "count": count, "rest": lambda: rest(a[1]), "even": even, "control": control, "apart": apart}[a[0]]()
    say("\n%s" % ("ALL AS WANTED" if not bad else "NOT AS WANTED: " + ", ".join(bad))); say(L.END); open(os.path.join(HERE, "owh17_patch_%s.out" % "_".join(a)), "w").write("\n".join(LG) + "\n"); sys.exit(1 if bad else 0)
