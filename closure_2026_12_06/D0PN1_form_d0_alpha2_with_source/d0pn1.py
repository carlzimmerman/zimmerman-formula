"""D0PN1: alpha_1, alpha_2 of the pasted Form D0 (zero-condensate AeST) with a matter source.
Criteria: D0PN1_CRITERIA.md (frozen). Linear theory about flat space, one Fourier mode, PPN gauge.
MUTATE=1: c3 = +K_B instead of -K_B in Form D0. Adopts nothing."""
import json, os, sys, time
import sympy as sp

MUTATE = os.environ.get("MUTATE") == "1"
t, z = sp.symbols("t z", real=True)
a = sp.Symbol("a")
k, w, rho, vx, vz, eps = sp.symbols("k omega rho v_x v_z epsilon")
c1, c2, c3, c4, KB, lam, K2, S4 = sp.symbols("c1 c2 c3 c4 K_B lambda_s K_2 s4")
X = [t, None, None, z]  # derivatives only along t and z

names = ["h00", "h0x", "h0z", "hxx", "hyy", "hzz", "hxz", "ax", "az", "phi"]
F = {n: sp.Function(n)(t, z) for n in names}
h = sp.zeros(4, 4)
for (i, j), n in {(0, 0): "h00", (0, 1): "h0x", (0, 3): "h0z", (1, 1): "hxx", (2, 2): "hyy", (3, 3): "hzz", (1, 3): "hxz"}.items():
    h[i, j] = F[n]; h[j, i] = F[n]
eta = sp.diag(-1, 1, 1, 1)


def D(e, m):
    return 0 if X[m] is None else sp.diff(e, X[m])


def trunc(e, n=2):
    e = sp.expand(e)
    return sum(e.coeff(a, i) * a**i for i in range(n + 1))


def grav_quadratic():
    g = eta + a * h
    M = eta * h  # eta^-1 = eta
    ginv = eta - a * M * eta + a**2 * M * M * eta
    trM, trM2 = M.trace(), (M * M).trace()
    sg = 1 + a * trM / 2 + a**2 * (trM**2 / 8 - trM2 / 4)
    G = [[[0] * 4 for _ in range(4)] for _ in range(4)]
    for l in range(4):
        for m in range(4):
            for n in range(m, 4):
                s = sum(ginv[l, r] * (D(g[r, n], m) + D(g[r, m], n) - D(g[m, n], r)) for r in range(4)) / 2
                G[l][m][n] = G[l][n][m] = trunc(s)
    R = 0
    for m in range(4):
        for n in range(4):
            if ginv[m, n] == 0:
                continue
            Rmn = sum(D(G[l][m][n], l) - D(G[l][m][l], n) for l in range(4))
            Rmn += sum(G[l][l][s] * G[s][m][n] - G[l][n][s] * G[s][m][l] for l in range(4) for s in range(4))
            R += ginv[m, n] * trunc(Rmn)
    L = trunc(sg * trunc(R)).coeff(a, 2)
    G1 = [[[sp.expand(G[l][m][n]).coeff(a, 1) for n in range(4)] for m in range(4)] for l in range(4)]
    return L, G1


def aether_scalar_quadratic(G1, cc, scalar):
    """first-order pieces only; returns the quadratic Lagrangian (coefficient of a^2)."""
    A = [F["h00"] / 2, F["ax"], 0, F["az"]]  # first-order part of A^mu (A^0 = 1 + a h00/2)
    nA = [[D(A[n], m) + G1[n][m][0] for n in range(4)] for m in range(4)]  # (nabla_m A^n) at O(a)
    C1, C2, C3, C4 = cc
    L = 0
    for m in range(4):
        for n in range(4):
            L -= C1 * eta[m, m] * eta[n, n] * nA[m][n] ** 2
            L -= C3 * nA[m][n] * nA[n][m]
    L -= C2 * sum(nA[m][m] for m in range(4)) ** 2
    L -= S4 * C4 * sum(eta[n, n] * nA[0][n] ** 2 for n in range(4))
    if scalar:
        dphi = [D(F["phi"], m) for m in range(4)]
        J = [nA[0][n] for n in range(4)]  # J^mu = A^nu nabla_nu A^mu at O(a)
        L += 2 * (2 - KB) * sum(J[m] * dphi[m] for m in range(4))
        L += K2 * dphi[0] ** 2
        L -= (2 - KB + lam) * sum(dphi[i] ** 2 for i in (1, 2, 3))
    return sp.expand(L)


def matter():
    u = [1, vx, 0, vz]
    r = sp.Function("rhoS")(t, z)
    return sum(h[m, n] * r * u[m] * u[n] for m in range(4) for n in range(4)) / 2, r


def solve(L, label):
    Lm, r = matter()
    Ltot = L + Lm
    eqs = sp.euler_equations(Ltot, [F[n] for n in names], [t, z])
    ph = sp.exp(sp.I * (k * z - w * t))
    amp = {n: sp.Symbol("A_" + n) for n in names}
    sub = {F[n]: amp[n] * ph for n in names}
    sub[r] = rho * ph
    gauge = {amp["hxz"]: 0, amp["hzz"]: amp["hyy"], amp["h0z"]: 0}
    alg = []
    for e in eqs:
        ex = e.lhs - e.rhs
        ex = sp.simplify((ex.subs(sub).doit()) / ph)
        alg.append(sp.expand(ex.subs(gauge).subs(w, k * vz)))  # conserved source: omega = k v_z
    unk = [amp[n] for n in names if amp[n] not in gauge]
    sol = sp.linsolve(alg, unk)
    return sol, unk, alg, amp


def readout(sol, unk, amp, extra=None):
    if sol == sp.EmptySet:
        return {"status": "INCONSISTENT"}
    s = list(sol)[0]
    free = set().union(*[e.free_symbols for e in s]) & set(unk)
    d = dict(zip(unk, s))
    out = {"status": "UNDETERMINED" if free else "UNIQUE", "free": sorted(str(f) for f in free)}
    sc = {vx: vx * eps, vz: vz * eps}
    if extra:
        d = {kk: vv.subs(extra) for kk, vv in d.items()}
    h00 = sp.series(sp.together(d[amp["h00"]].subs(sc)), eps, 0, 3).removeO()
    h0x = sp.series(sp.together(d[amp["h0x"]].subs(sc)), eps, 0, 2).removeO()
    hyy = sp.series(sp.together(d[amp["hyy"]].subs(sc)), eps, 0, 1).removeO()
    U0 = sp.simplify(h00.coeff(eps, 0) / 2)
    GN_over_G = sp.simplify(U0 * k**2 / (4 * sp.pi * rho) * 16 * sp.pi)
    gamma = sp.simplify(hyy.coeff(eps, 0) / (2 * U0))
    h2 = sp.expand(h00.coeff(eps, 2))
    Can = sp.simplify(h2.coeff(vz, 2) - h2.coeff(vx, 2))
    alpha1 = sp.simplify(-2 * h0x.coeff(eps, 1) / (U0 * vx) - 4 * gamma - 4)
    combo = sp.simplify(-Can / U0)  # = 4 gamma + 2 + alpha1 - 2 alpha2
    alpha2 = sp.simplify((4 * gamma + 2 + alpha1 - combo) / 2)
    fm = lambda e: bool(e.free_symbols & free)
    out.update(free_in_hyy=fm(hyy))
    out.update(GN_over_G=GN_over_G, gamma=gamma, alpha1=alpha1, alpha2=alpha2,
               free_in_h00=fm(h00), free_in_h0x=fm(h0x))
    return out


def run(label, cc, scalar, subs=None):
    t0 = time.time()
    L = LG + aether_scalar_quadratic(G1, cc, scalar)
    if subs:
        L = L.subs(subs)
    sol, unk, alg, amp = solve(L, label)
    r = readout(sol, unk, amp)
    pass  # no timing in the output (byte-reproducible)
    return r


def S(x):
    return {kk: (str(vv) if isinstance(vv, sp.Basic) else vv) for kk, vv in x.items()}


if __name__ == "__main__":
    res = {"lane": "D0PN1", "mutate": MUTATE}
    LG, G1 = grav_quadratic()
    # C1 GR
    gr = run("GR", (0, 0, 0, 0), False)
    res["C1_GR"] = S(gr)
    c1ok = not (gr["free_in_h00"] or gr["free_in_h0x"]) and all(sp.simplify(gr[q] - v) == 0 for q, v in
                                            (("GN_over_G", 1), ("gamma", 1), ("alpha1", 0), ("alpha2", 0)))
    res["C1_pass"] = bool(c1ok)
    # C2 Einstein-aether at three generic rational points, s4 = +1 then (only if needed) -1
    def fj(C1, C2, C3, C4):
        a1 = -8 * (C3**2 + C1 * C4) / (2 * C1 - C1**2 + C3**2)
        c13, c14, c123 = C1 + C3, C1 + C4, C1 + C2 + C3  # Foster-Jacobson Eq. (11), as printed (departure D-pre 1)
        a2 = (2 * c13 - c14)**2 / (c123 * (2 - c14)) - (12 * C3 * c13 + 2 * C1 * c14 * (1 - 2 * c14)
              + (C1**2 - C3**2) * (4 - 6 * c13 + 7 * c14)) / ((2 - c14) * (2 * C1 - C1**2 + C3**2))
        return dict(GN_over_G=1 / (1 - (C1 + C4) / 2), alpha1=a1, alpha2=a2)
    pts = [tuple(sp.Rational(p, q) for p, q in pt) for pt in
           [((1, 7), (2, 9), (1, 11), (1, 13)), ((3, 10), (1, 5), (-1, 8), (1, 6)), ((1, 20), (3, 7), (2, 15), (-1, 9))]]
    c2res = {}
    for s4v in (1, -1):
        rows, ok = [], True
        for pt in pts:
            r = run("EA", pt, False, {S4: s4v})
            ref = fj(*pt)
            good = not (r["free_in_h00"] or r["free_in_h0x"]) and sp.simplify(r["gamma"] - 1) == 0 and all(
                sp.simplify(r[q] - ref[q]) == 0 for q in ref)
            ok &= bool(good)
            rows.append(dict(point=[str(p) for p in pt], mine=S({q: r[q] for q in ("GN_over_G", "gamma", "alpha1", "alpha2")}),
                             FJ=S(ref), match=bool(good)))
        c2res[f"s4={s4v}"] = dict(rows=rows, pass_=ok)
        if ok:
            break
    res["C2_EA"] = c2res
    s4_used = 1 if c2res["s4=1"]["pass_"] else (-1 if c2res.get("s4=-1", {}).get("pass_") else None)
    res["C2_pass"] = s4_used is not None
    res["s4_used"] = s4_used
    if not (c1ok and s4_used is not None):
        res["verdict"] = "GRADER FAILED"
        print(json.dumps(res, indent=1)); sys.exit(1)
    c3v = KB if MUTATE else -KB
    # Form D0, symbolic c2
    d0 = run("D0", (KB, c2, c3v, 0), True, {S4: s4_used})
    res["D0_symbolic_c2"] = S(d0)
    # Einstein-aether at the same c's, scalar off (does the scalar change the alphas?)
    ea = run("EA_at_D0", (KB, c2, c3v, 0), False, {S4: s4_used})
    res["EA_at_D0_c"] = S(ea)
    res["scalar_changes_alpha1"] = bool(sp.simplify(d0["alpha1"] - ea["alpha1"]) != 0)
    res["scalar_changes_alpha2"] = bool(sp.simplify(d0["alpha2"] - ea["alpha2"]) != 0)
    # H1: c2 = 0 directly
    L0 = (LG + aether_scalar_quadratic(G1, (KB, 0, c3v, 0), True)).subs({S4: s4_used})
    sol0, unk0, alg0, amp0 = solve(L0, "D0_c2_0")
    r0 = readout(sol0, unk0, amp0) if sol0 != sp.EmptySet else {"status": "INCONSISTENT"}
    res["H1_c2_0"] = S(r0)
    if r0["status"] == "INCONSISTENT":
        res["H1_word"] = "INCONSISTENT"
    elif r0["free_in_h00"] or r0["free_in_h0x"] or r0["free_in_hyy"]:
        res["H1_word"] = "UNDETERMINED"
    else:
        res["H1_word"] = "UNIQUE IN THE METRIC (alpha_2 = %s; free non-metric amplitudes: %s)" % (r0["alpha2"], r0["free"])
    # H2: c2 * alpha2 as c2 -> 0
    lim = sp.simplify(sp.limit(c2 * d0["alpha2"], c2, 0))
    res["H2_c2_alpha2_limit"] = str(lim)
    res["H2_word"] = "DIVERGES AS 1/c2" if lim != 0 else "FINITE LIMIT"
    # numbers for Lean: c2 * alpha2 limit at K_B = 1/10, lam = 1, K2 = 1 (exact rationals)
    pt = {KB: sp.Rational(1, 10), lam: 1, K2: 1}
    res["lean_point"] = {"K_B": "1/10", "lambda_s": 1, "K_2": 1,
                         "c2_alpha2_limit": str(sp.nsimplify(lim.subs(pt))),
                         "alpha1": str(sp.nsimplify(d0["alpha1"].subs(pt)))}
    print(json.dumps(res, indent=1))
