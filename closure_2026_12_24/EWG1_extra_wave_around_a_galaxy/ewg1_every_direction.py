#!/usr/bin/env python3
"""EWG1, E1 and E4 (FROZEN_CRITERIA.md 27cac0bffa): plane ripples on a small patch of a halo where the push works; all ten parts of the metric, y, P, three kinds of dust.
  python3 -B ewg1_every_direction.py          -> ewg1_every_direction.out
  python3 -B ewg1_every_direction.py MUTATE   -> ewg1_every_direction_MUTATE.out, exit 1: lam with the wrong sign; the push and its charge without N in front
c = 1. The second-order action comes from the full action by computer algebra; counts are exact fractions, frequencies 200 digits.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True
import sympy as sp, mpmath as mp
from sympy import Rational as Q
HERE = os.path.dirname(os.path.abspath(__file__)); MUT = "MUTATE" in sys.argv; LG, bad = [], []; mp.mp.dps = 60
def say(s=""): LG.append(s); print(s, flush=True)
def ok(name, c, s): c = bool(c); say("%s %s  %s" % ("PASS" if c else "FAIL", name, s)); (None if c else bad.append(name))

# ---- the second-order action per volume. z runs along the ripple; h_zi = 0 uses up the names of places
t, z, ep = sp.symbols("t z ep"); lam, G, ca, s0, p0, K, F0, sn, cs, nu = sp.symbols("lam G ca s0 p0 K F0 sn cs nu")
NAMES = ["a", "b", "d", "al", "Bx", "By", "Bz", "u"] + ["%s%d" % (c, j) for j in range(3) for c in ("X", "Y", "Z")]
f = {n: sp.Function(n)(t, z) for n in NAMES}; rho = sp.symbols("r0:3"); charge = (1, 0, 0)          # calm, stirred, ordinary
def cut(e, n=2):
    """orders 0 to n in ep"""
    e = sp.series(sp.expand(e), ep, 0, n + 1).removeO() if not e.is_polynomial(ep) else sp.expand(e); return sum(e.coeff(ep, i) * ep ** i for i in range(n + 1))
def second(lam_sign=1, push_N=True, charge_N=True):
    x = (sp.Symbol("x"), sp.Symbol("y"), z); H = sp.Matrix([[f["a"], f["b"], 0], [f["b"], f["d"], 0], [0, 0, 0]]); h = sp.eye(3) + ep * H
    hi = (sp.eye(3) - ep * H + ep ** 2 * H * H).applyfunc(sp.expand); N = 1 + ep * f["al"]; Ni = [ep * f[n] for n in ("Bx", "By", "Bz")]
    det = sp.expand(h.det()); X = det - 1; rt = cut(1 + X / 2 - X ** 2 / 8); iN = 1 - ep * f["al"] + ep ** 2 * f["al"] ** 2
    Ga = [[[cut(sum(hi[i, l] * (sp.diff(h[l, j], x[k]) + sp.diff(h[l, k], x[j]) - sp.diff(h[j, k], x[l])) for l in range(3)) / 2) for k in range(3)] for j in range(3)] for i in range(3)]
    Ric = [[cut(sum(sp.diff(Ga[l][i][j], x[l]) - sp.diff(Ga[l][i][l], x[j]) + sum(Ga[l][l][m] * Ga[m][i][j] - Ga[l][j][m] * Ga[m][i][l] for m in range(3)) for l in range(3))) for j in range(3)] for i in range(3)]
    R3 = cut(sum(hi[i, j] * Ric[i][j] for i in range(3) for j in range(3)))
    Kij = sp.Matrix(3, 3, lambda i, j: cut((sp.diff(h[i, j], t) - sp.diff(Ni[i], x[j]) - sp.diff(Ni[j], x[i]) + 2 * sum(Ga[l][i][j] * Ni[l] for l in range(3))) / 2, 1))   # first order is enough: K starts at order 1
    KK = cut(sum(Kij[i, j] ** 2 for i in range(3) for j in range(3))); tr = cut(sum(Kij[i, i] for i in range(3)))
    grav = N * rt * R3 + KK - (1 + lam_sign * lam) * tr ** 2 + ca * sp.diff(ep * f["al"], z) ** 2
    # the push: P by its own equation leaves F(|Dy|), F' = |P| = p0, F'' = K
    Dy = [s0 * sn, 0, s0 * cs + ep * sp.diff(f["u"], z)]; q = cut(sum(hi[i, j] * Dy[i] * Dy[j] for i in range(3) for j in range(3))); w = sp.expand((q - s0 ** 2) / s0 ** 2)
    ds = cut(s0 * (w / 2 - w ** 2 / 8)); push = (N if push_N else 1) * rt * (F0 + p0 * ds + K * ds ** 2 / 2 + nu * ep * f["u"])
    dust = 0
    for j in range(3):
        xi = [f["%s%d" % (c, j)] for c in "XYZ"]; v = [ep * (sp.diff(xi[i], t) + f[("Bx", "By", "Bz")[i]]) for i in range(3)]
        at = lambda g: ep * g + ep ** 2 * sp.diff(g, z) * xi[2]                                                        # a ripple g read at the displaced place
        n_, y_ = 1 + at(f["al"]), at(f["u"]) + ep * s0 * (sn * xi[0] + cs * xi[2])
        dust += -rho[j] * (n_ - sum(a * a for a in v) / 2 + charge[j] * (n_ if charge_N else 1) * y_)
    L = cut(grav) / (16 * sp.pi * G) + cut(push) + cut(dust); return sp.expand(L).coeff(ep, 2)
w, k = sp.symbols("w k")
def matrix(L2, names):
    """L2 averaged over a ripple q exp(i(kz - wt)) + c.c.: q* M q"""
    jets = {}; sub = {}
    for n in NAMES:
        for i in range(3):
            for j in range(3):
                if i + j > 2: continue
                d = f[n]
                for v, m in ((t, i), (z, j)):
                    if m: d = sp.diff(d, v, m)
                s = sp.Symbol("%s_%d_%d" % (n, i, j)); jets[d] = s; sub[s] = (n, i, j)
    e = sp.expand(L2.xreplace({d: s for d, s in jets.items() if d.is_Derivative}).xreplace({d: s for d, s in jets.items()}).doit()); M = sp.zeros(len(names)); ix = {n: i for i, n in enumerate(names)}
    gens = [s for s in e.free_symbols if s in sub]
    for mon, c in sp.Poly(e, *gens).terms():
        fac = [gens[i] for i, m in enumerate(mon) for _ in range(m)]; assert len(fac) == 2
        (n1, i1, j1), (n2, i2, j2) = sub[fac[0]], sub[fac[1]]
        if n1 not in ix or n2 not in ix: continue
        amp = lambda i, j: (-sp.I * w) ** i * (sp.I * k) ** j; con = lambda i, j: (sp.I * w) ** i * (-sp.I * k) ** j
        M[ix[n1], ix[n2]] += c * con(i1, j1) * amp(i2, j2); M[ix[n2], ix[n1]] += c * con(i2, j2) * amp(i1, j1)
    return M.applyfunc(sp.expand)
def polynomial(M, val):
    """the determinant as an exact polynomial in w (pi is put in as a fraction good to 40 digits)"""
    from sympy.polys.matrices import DomainMatrix
    A = M.subs(val); R = sp.QQ_I[w]; D = DomainMatrix([[R.from_sympy(sp.expand(A[i, j])) for j in range(A.cols)] for i in range(A.rows)], A.shape, R)
    return sp.Poly(R.to_sympy(D.charpoly()[-1]), w)
PI = Q(str(mp.nstr(mp.pi, 40)))
OFF = [n for n in NAMES if n != "u"]
def count(M, val): p = polynomial(M, val); return Q(p.degree(), 2), p

# ---- one patch in numbers, lengths in kpc
G_, C_, MS, KPC = 6.6743e-11, 2.99792458e8, 1.98892e30, 3.0856776e19; GM = G_ * MS / C_ ** 2 / KPC; YR = 3.15576e7; EPS, D0 = .003, .08 / 1.08; FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
fr = lambda v: Q(int(mp.nint(mp.mpf(v) * mp.mpf(10) ** 60)), 10 ** 60)
def patch(a0, E, rc, rs, ro, lam_, ca_, ang, kk):
    """a0 in m/s^2, E = |Dy|/a0, densities in Msun/kpc^3, ang between ripple and flux, kk in 1/kpc. G = 1: masses as lengths"""
    a = a0 / C_ ** 2 * KPC; D = E / (1 + E) + EPS * E; P = a * D / (4 * mp.pi); s = a * E; th = mp.radians(ang)
    kl = (1 / mp.mpf(1 + E) ** 2 + EPS) / (4 * mp.pi); W = mp.quad(lambda d: (d - D0) * 0 + inv(d), [D0, D]) * a ** 2 / (4 * mp.pi)
    return {G: 1, sp.pi: PI, lam: fr(lam_), ca: fr(ca_), s0: fr(s), p0: fr(P), K: fr(kl), F0: fr(P * s - W), sn: fr(mp.sin(th)), cs: fr(mp.cos(th)), nu: fr(rc * GM), rho[0]: fr(rc * GM), rho[1]: fr(rs * GM), rho[2]: fr(ro * GM), k: fr(kk)}
def inv(D): b = 1 + EPS - D; return (-b + mp.sqrt(b * b + 4 * EPS * D)) / (2 * EPS)
def number(x): x = sp.sympify(x); return mp.mpc(mp.mpf(sp.re(x).p) / sp.re(x).q, mp.mpf(sp.im(x).p) / sp.im(x).q)
ORDER = [G, lam, ca, s0, p0, K, F0, sn, cs, nu, *rho, k]; KEEP = {}
def table(M, val):
    """M = M0 + w M1 + w^2 M2 in numbers"""
    if id(M) not in KEEP: KEEP[id(M)] = (M, [(i, j, e, sp.lambdify(ORDER, c, "mpmath")) for i in range(M.rows) for j in range(M.cols) if M[i, j] != 0 for e, c in enumerate(sp.Poly(M[i, j].subs(sp.pi, PI), w).all_coeffs()[::-1]) if c != 0])
    T = [mp.matrix(M.rows) for _ in range(3)]; a = [number(val[s]).real for s in ORDER]
    for i, j, e, c in KEEP[id(M)][1]: T[e][i, j] = mp.mpc(c(*a))
    return T
def roots(M, val, deg):
    """omega^2 of every motion. The determinant is an even polynomial in omega of known degree (the exact count): its values at deg/2 + 1 places give it, one more place checks it; 200 digits"""
    dps, mp.mp.dps = mp.mp.dps, 200; T = table(M, val); g = mp.mpf(val[k].p) / val[k].q; X = [mp.mpf(j + 1) / 2 for j in range(deg // 2 + 2)]; val_ = lambda x: mp.re(mp.det(T[0] + mp.sqrt(x) * g * T[1] + x * g ** 2 * T[2])); Y = [val_(x) for x in X]; n = len(X) - 1
    c = mp.lu_solve(mp.matrix([[x ** j for j in range(n)] for x in X[:n]]), mp.matrix(Y[:n])); pred = sum(c[j] * X[n] ** j for j in range(n)); assert abs(pred / Y[n] - 1) < mp.mpf(10) ** -80, "degree"
    c = list(c)[::-1]; top = max(abs(x) for x in c); still = 0
    while abs(c[-1]) < top * mp.mpf(10) ** -150: c.pop(); still += 1
    q = abs(c[-1] / c[0]) ** (mp.mpf(1) / (len(c) - 1)); c = [x * q ** (len(c) - 1 - i) / (c[0] * q ** (len(c) - 1)) for i, x in enumerate(c)]; r = sorted([x * q * g ** 2 for x in mp.polyroots(c, maxsteps=2000, extraprec=1000)], key=abs); mp.mp.dps = dps; return r, still
def formula(v):
    th = lambda s: mp.mpf(v[s].p) / v[s].q; rr = sum(th(r) for r in rho); kk, S, C, P = th(k), th(sn), th(cs), th(p0); Kd = th(K) * C ** 2 + P / th(s0) * S ** 2
    return Kd * kk ** 2 / (P * C) ** 2 * (rr - th(lam) * kk ** 2 / (8 * mp.pi))
def energy(M, val, om):
    """sign of omega q*(dM/domega)q on the motion with this omega"""
    T = table(M, val); A0, A1 = T[0] + om * T[1] + om ** 2 * T[2], T[1] + 2 * om * T[2]
    n = M.rows; sc = [1 / mp.sqrt(max(abs(A0[i, j]) for j in range(n))) for i in range(n)]
    for i in range(n):
        for j in range(n): A0[i, j] *= sc[i] * sc[j]; A1[i, j] *= sc[i] * sc[j]
    b = mp.matrix([mp.mpf(1) / (i + 2) for i in range(n)]); q = b
    for _ in range(3): q = mp.lu_solve(A0, q); q = q / mp.norm(q)
    return mp.re((q.H * A1 * q)[0] * om)

if __name__ == "__main__":
    say("EWG1, E1: ripples in every direction on a small patch of a halo%s" % (" [MUTATE]" if MUT else ""))
    L2 = second(-1 if MUT else 1); M = matrix(L2, NAMES); Moff = matrix(L2, OFF)
    rnd = {G: 1, sp.pi: PI, s0: Q(2, 7), p0: Q(3, 11), K: Q(5, 13), F0: Q(1, 17), sn: Q(3, 5), cs: Q(4, 5), nu: Q(2, 19), rho[0]: Q(2, 19), rho[1]: Q(3, 23), rho[2]: Q(5, 29), k: Q(7, 3)}
    say("\nQ1, the count (exact fractions; free motions at one wave number, three kinds of dust with three each)"); cnt = {}
    for nm, lv, cv in (("lam > 0", Q(1, 1000), 0), ("lam = 0", 0, 0), ("lam < 0", -Q(1, 1000), 0), ("lam > 0 and c_a > 0", Q(1, 1000), Q(1, 100))):
        v = dict(rnd); v.update({lam: lv, ca: cv}); cnt[nm] = (count(Moff, v)[0], count(M, v)[0]); say("  %-20s push off %s, push on %s: extra %s" % (nm, *cnt[nm], cnt[nm][1] - cnt[nm][0]))
    ok("KA(a) count, push off", cnt["lam > 0"][0] == cnt["lam = 0"][0] == 11, "two gravity waves and three motions for each of three dusts = 11")
    if not MUT:
        for S, C in ((0, 1), (Q(5, 13), Q(12, 13)), (Q(12, 13), Q(5, 13)), (1, 0)):
            v = dict(rnd); v.update({lam: Q(1, 1000), ca: 0, sn: S, cs: C}); v0 = dict(v); v0[lam] = 0; say("  direction cos = %-6s extra %s (lam > 0), %s (lam = 0)" % (C, count(M, v)[0] - 11, count(M, v0)[0] - 11))
    A = FOOT["canonical"]; kk = 2 * mp.pi
    r, z0 = roots(Moff, patch(A, .3, 3e6, 1e6, 1e6, 1e-3, 0, 30, kk), 22); four = 4 * mp.pi * 5e6 * GM
    say("\nknown answers, push off, ripple of 1 kpc: omega^2/k^2 = %s; still %d" % (", ".join(mp.nstr(x.real / kk ** 2, 8) for x in r), z0))
    ok("KA(a) frequencies", len(r) == 3 and abs(r[2].real / kk ** 2 - 1) < 1e-6 and abs(r[1].real / kk ** 2 - 1) < 1e-6 and abs(r[0].real / (-four) - 1) < 1e-3, "falls together at omega^2 = %s (-4 pi G rho)" % mp.nstr(r[0].real / four, 8))
    v = patch(A, .3, 0, 0, 0, 1e-3, 1e-4, 30, kk); names = NAMES[:7]; r, _ = roots(matrix(L2, names), v, 6); th = mp.mpf("1e-3") * (2 - mp.mpf("1e-4")) / (mp.mpf("1e-4") * (2 + 3 * mp.mpf("1e-3"))); s = [x.real / kk ** 2 for x in r]
    ok("KA(b) the clock's own wave", len(s) == 3 and min(abs(x / th - 1) for x in s) < 1e-6, "omega^2/k^2 = %s, khronometric gravity says %s" % (", ".join(mp.nstr(x, 8) for x in s), mp.nstr(th, 8)))
    if MUT:
        v = dict(rnd); v.update({lam: Q(1, 1000), ca: 0}); c1 = count(matrix(second(1, push_N=False), NAMES), v)[0]; c2 = count(matrix(second(1, push_N=False, charge_N=False), NAMES), v)[0]
        say("without N in front of the push's field alone: count %s, not changed. N still stands in front of the charge's m f y, and there it meets y all the same (DEPARTURES.md D3)" % c1)
        ok("SABOTAGE, no N in front of the push's field nor of the charge's m f y", c2 == cnt["lam > 0"][1], "count %s, in the action as it stands %s" % (c2, cnt["lam > 0"][1]))
    else:
        M = matrix(L2, [n for n in NAMES if n[-1] != "2"])          # no ordinary matter on this patch: its empty rows are left out
        say("\nQ2, Q3: the extra motion at E = 0.3, calm 3e6, stirred 1e6, no ordinary matter [Msun/kpc^3]"); U = (C_ / KPC) ** 2
        for ft, a0 in FOOT.items():
            say("  %s\n  lam      wave/kpc angle   omega^2 [1/s^2]  over k^2      formula/program  what" % ft)
            for lv in (1e-3,):          # smaller lam: ewg1_all_lam.py; this patch is held still by hand, which is wrong there (DEPARTURES.md D2)
                for wl in (100, 10, 1):
                    for an in (0, 45, 80):
                        v = patch(a0, .3, 3e6, 1e6, 0, lv, 0, an, 2 * mp.pi / wl); r, _ = roots(M, v, 18); o = r[-1].real; fo = formula(v)
                        what = "grows by e in %s yr" % mp.nstr(1 / mp.sqrt(-o * U) / YR, 3) if o < 0 else "rings, energy %s" % ("negative" if energy(M, v, mp.sqrt(o)) < 0 else "positive")
                        say("  %-8g %-8g %-5g  %-15s  %-12s  %-15s  %s" % (lv, wl, an, mp.nstr(o * U, 5), mp.nstr(o / (2 * mp.pi / wl) ** 2, 4), mp.nstr(fo / o, 6), what))
        say("\nthe same patch, all motions at 10 kpc, 45 degrees, lam = 0.001: omega^2/k^2 = " + ", ".join(mp.nstr(x.real / (2 * mp.pi / 10) ** 2, 6) for x in roots(M, patch(A, .3, 3e6, 1e6, 0, 1e-3, 0, 45, 2 * mp.pi / 10), 18)[0]))
        v = patch(A, .3, 3e6, 1e6, 0, 0, 0, 45, 2 * mp.pi / 10); ok("sign of energy, control", energy(M, v, 2 * mp.pi / 10 * (1 + mp.mpf(10) ** -25)) > 0, "a gravity wave comes out with positive energy")
        say("\nE4, no vote: with c_a (D ln N)^2/(16 pi G), lam = 0.001, canonical: omega^2/k^2 of the extra motion")
        for wl in (1000, 100, 10):
            for cv in (1e-14, 1e-12, 1e-10, 1e-8, 1e-6):
                row = []
                for an in (0, 45, 80):
                    v = patch(A, .3, 3e6, 1e6, 0, 1e-3, cv, an, 2 * mp.pi / wl); r, _ = roots(M, v, 18); ex = [x.real for x in r if abs(x.real / (2 * mp.pi / wl) ** 2 - 1) > 1e-3]; o = max(ex, key=abs)
                    row.append(mp.nstr(o / (2 * mp.pi / wl) ** 2, 4) + (("(+)" if energy(M, v, mp.sqrt(o)) > 0 else "(-)") if o > 0 else ""))
                say("  %-5g kpc  c_a %-7g  %s" % (wl, cv, "  ".join("%-16s" % x for x in row)))
    say("\n%s" % ("ALL AS WANTED" if not bad else "NOT AS WANTED: " + ", ".join(bad))); say("Termination line: EWG1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.")
    open(os.path.join(HERE, "ewg1_every_direction%s.out" % ("_MUTATE" if MUT else "")), "w").write("\n".join(LG) + "\n"); sys.exit(1 if bad else 0)
