"""BMX1: BIMOND's TT and full spectrum on a static MOND background fixed by the law.
Criteria: BMX1_CRITERIA.md (frozen, e5d3078099). MUTATE=1: c1 = 0 everywhere. Adopts nothing."""
import json, os, sys
import sympy as sp
import mpmath as mp

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "D0PN1_form_d0_alpha2_with_source"))
MUTATE = os.environ.get("MUTATE") == "1"
mp.mp.dps = 40
eta = sp.diag(-1, 1, 1, 1)
out = {"mutate": MUTATE}


def upsilon_parts(Dtot):
    """Dtot[l][m][n] = d_l x_{mn} (derivative tensor). Returns Upsilon = eta^{mn}(C^g_ml C^l_ng - C^g_mn C^l_lg)."""
    C = [[[sum(sp.Rational(1, 2) * eta[l, r] * (Dtot[m][r][n] + Dtot[n][r][m] - Dtot[r][m][n]) for r in range(4))
           for n in range(4)] for m in range(4)] for l in range(4)]
    U = 0
    for m in range(4):
        U += eta[m, m] * sum(C[g][m][l] * C[l][m][g] - C[g][m][m] * C[l][l][g] for g in range(4) for l in range(4))
    return sp.expand(U)


# ---------------- C1: U2 vs D0PN1's quadratic sqrt(-g) R (independent code), via Euler-Lagrange operators
import d0pn1 as M
LG, _ = M.grav_quadratic()
Df = [[[M.D(M.h[m, n], l) for n in range(4)] for m in range(4)] for l in range(4)]
U2f = upsilon_parts(Df)
gnames = ["h00", "h0x", "h0z", "hxx", "hyy", "hzz", "hxz"]


def el_matrix(L):
    eqs = sp.euler_equations(L, [M.F[n] for n in gnames], [M.t, M.z])
    ph = sp.exp(sp.I * (M.k * M.z - M.w * M.t))
    amp = [sp.Symbol("B_" + n) for n in gnames]
    sub = {M.F[n]: amp[i] * ph for i, n in enumerate(gnames)}
    rows = [sp.expand(sp.simplify((e.lhs - e.rhs).subs(sub).doit() / ph)) for e in eqs]
    return sp.Matrix([[r.coeff(a_) for a_ in amp] for r in rows])


ML, MU = el_matrix(LG), el_matrix(U2f)
ratios = set()
for (kv, wv) in ((sp.Rational(3, 2), sp.Rational(1, 3)), (2, sp.Rational(7, 5)), (sp.Rational(1, 7), 5)):
    A_, B_ = ML.subs({M.k: kv, M.w: wv}), MU.subs({M.k: kv, M.w: wv})
    for i in range(A_.rows):
        for j in range(A_.cols):
            if A_[i, j] != 0 or B_[i, j] != 0:
                ratios.add(sp.nsimplify(B_[i, j] / A_[i, j]) if A_[i, j] != 0 else sp.oo)
s1 = list(ratios)[0] if len(ratios) == 1 else None
out["C1"] = {"U2_over_sqrtgR2_ratios": sorted(str(r) for r in ratios), "s1": str(s1),
             "word": "PASS" if s1 is not None and s1 not in (sp.oo, 0) else "FAIL"}
if out["C1"]["word"] != "PASS":
    print(json.dumps(out, indent=1)); sys.exit("GRADER FAILED at C1")

# ---------------- C2: GR limit through D0PN1's own solve/readout with L = U2 / s1
sol, unk, alg, amp = M.solve(U2f / s1, "c2")
rd = M.readout(sol, unk, amp)
out["C2"] = {k_: str(v) for k_, v in rd.items()}
out["C2"]["word"] = "PASS" if (sp.simplify(rd["GN_over_G"] - 1) == 0 and sp.simplify(rd["gamma"] - 1) == 0
                               and rd["alpha1"] == 0 and rd["alpha2"] == 0) else "FAIL"
if out["C2"]["word"] != "PASS":
    print(json.dumps(out, indent=1)); sys.exit("GRADER FAILED at C2")

# ---------------- algebraic machinery (plane waves, 10 + 10 amplitudes)
w, kx, kz, gs = sp.symbols("w k_x k_z g_star")
names = [(0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
Ah = [sp.Symbol("h%d%d" % ij) for ij in names]
Aq = [sp.Symbol("q%d%d" % ij) for ij in names]   # q = h^ (twin)
kvec = [-w, kx, 0, kz]


def mat(amps):
    Mx = [[0] * 4 for _ in range(4)]
    for (i, j), s in zip(names, amps):
        Mx[i][j] = s; Mx[j][i] = s
    return Mx


def U2(amps):
    Ax = mat(amps)
    return upsilon_parts([[[kvec[l] * Ax[m][n] for n in range(4)] for m in range(4)] for l in range(4)])


Dbg = [[[(-2 * gs if (l == 3 and m == n) else 0) for n in range(4)] for m in range(4)] for l in range(4)]
u0 = upsilon_parts(Dbg)
dAmps = [a_ - b_ for a_, b_ in zip(Ah, Aq)]
Dd = mat(dAmps)
eps = sp.Symbol("eps")
Ufull = upsilon_parts([[[Dbg[l][m][n] + eps * kvec[l] * Dd[m][n] for n in range(4)] for m in range(4)] for l in range(4)])
du1 = sp.expand(Ufull.coeff(eps, 1))
du2_check = sp.expand(Ufull.coeff(eps, 2) - U2(dAmps))
out["background"] = {"u0": str(u0), "du1": str(sp.factor(du1)), "du2_equals_U2_of_d": du2_check == 0,
                     "du1_amplitudes": sorted(str(s) for s in du1.free_symbols if str(s)[0] in "hq")}

al, be, cc, c1s = sp.symbols("alpha beta c c1")


def lagr(alv, bev, c0v, c1v):
    """L = (1/s1)[beta U2(h) + alpha U2(q) + c U2(d) + (1/2) c1 du1^2]  (c = s1 F', c1 = s1 F'')."""
    return sp.expand((bev * U2(Ah) + alv * U2(Aq) + c0v * U2(dAmps) + sp.Rational(1, 2) * c1v * du1**2) / s1)


# ---------------- static solve: c -> (g/gN, g*/gN); point source J00 only, k along z, w = 0
def static_ratios():
    Jsrc = sp.Symbol("J0")
    L = lagr(al, be, cc, 0).subs({w: 0, kx: 0, kz: 1}) + Jsrc * Ah[0]
    eqs = [sp.diff(L, s) for s in Ah + Aq]
    so = list(sp.linsolve(eqs, Ah + Aq))[0]
    d = dict(zip(Ah + Aq, so))
    LG_ = lagr(al, 1, 0, 0).subs({w: 0, kx: 0, kz: 1}) + Jsrc * Ah[0]
    sg = dict(zip(Ah + Aq, list(sp.linsolve([sp.diff(LG_, s) for s in Ah + Aq], Ah + Aq))[0]))
    nu = sp.factor(d[Ah[0]] / sg[Ah[0]])
    gst = sp.factor((d[Ah[0]] - d[Aq[0]]) / sg[Ah[0]])
    iso = [sp.simplify(d[Ah[i]] + d[Ah[0]]) for i in (4, 7, 9)] + [sp.simplify(d[Aq[i]] + d[Aq[0]]) for i in (4, 7, 9)]
    free = sorted(str(s) for s in set().union(*[e.free_symbols for e in (d[Ah[0]], d[Aq[0]])]) & set(Ah + Aq))
    return nu, gst, iso, free


nu_c, gst_c, iso, free_static = static_ratios()
out["static"] = {"g_over_gN(c)": str(nu_c), "gstar_over_gN(c)": str(gst_c),
                 "isotropic_Psi_eq_Phi_both_metrics": [str(e) for e in iso], "free_in_h00": free_static}
# C3a: alpha + beta = 0 -> g* = gN / beta for every c
c3a = sp.simplify(gst_c.subs(al, -be) - 1 / be)
xs = sp.Symbol("x", positive=True)
nu_law = 1 / (1 - sp.exp(-sp.sqrt(xs)))
c_of_x = sp.solve(sp.Eq(nu_c, nu_law), cc)
assert len(c_of_x) == 1
c_of_x = c_of_x[0]


def point(alv, bev, xv):
    cx = c_of_x.subs({al: alv, be: bev})
    gsx = (gst_c.subs({al: alv, be: bev, cc: cx}) * xs)
    ux = u0.subs(gs, gsx)
    dc = sp.diff(cx, xs) / sp.diff(ux, xs)
    ev = lambda e: sp.Rational(str(mp.mpf(sp.N(e.subs(xs, xv), 40))))
    return ev(cx), ev(gsx), ev(dc)


c0_deep = point(1, 1, sp.Rational(1, 10**6))[0]
out["C3"] = {"a_alpha_plus_beta_0_gstar_minus_gN_over_beta": str(c3a),
             "b_c0_at_x_1e-6_alpha_beta_1": float(c0_deep), "b_target": -0.5,
             "word": "PASS" if (c3a == 0 and abs(float(c0_deep) + 0.5) < 1e-2) else "FAIL"}
if out["C3"]["word"] != "PASS":
    print(json.dumps(out, indent=1)); sys.exit("GRADER FAILED at C3")


# ---------------- J (conserved, polynomial in w) and the amplitude X(W)
def conserved_J(seed, kxv, kzv):
    import random
    rnd = random.Random(seed)
    r = lambda: sp.Rational(rnd.randint(-9, 9) or 1, rnd.randint(1, 5))
    J = [[None] * 4 for _ in range(4)]
    kv = [-w, kxv, 0, kzv]
    # free: J00, J0a, J0y(=J02), Jaa, Jay, Jyy where a = the axis with zero k component chosen below
    if kzv != 0:
        lead, other = 3, 1
    else:
        lead, other = 1, 3
    for (i, j) in [(0, 0), (0, other), (0, 2), (other, other), (other, 2), (2, 2)]:
        J[i][j] = J[j][i] = r() * (w if i == 0 and j != 0 else 1)   # D-pre: J^{0i} = w b_i (X even in w)
    # conservation: sum_m kv[m] J[m][n] = 0 -> J[lead][n] = -(kv0 J0n + kv_other J_other n)/kv_lead
    for n in (0, other, 2, lead):
        if J[lead][n] is None:
            s = sum(kv[m] * J[m][n] for m in (0, other, 2) if J[m][n] is not None)
            J[lead][n] = J[n][lead] = sp.expand(-s / kv[lead])
    return J


def amplitude(alv, bev, c0v, c1v, gsv, kxv, kzv, seed):
    L = lagr(alv, bev, c0v, c1v).subs({gs: gsv, kx: kxv, kz: kzv})
    J = conserved_J(seed, kxv, kzv)
    Ax = mat(Ah)
    Lt = L + sum(J[m][n] * Ax[m][n] for m in range(4) for n in range(4))
    unk = Ah + Aq
    so = sp.linsolve([sp.diff(Lt, s) for s in unk], unk)
    if so == sp.EmptySet:
        return None, "INCONSISTENT"
    d = dict(zip(unk, list(so)[0]))
    X = sp.factor(sp.expand(sum(J[m][n] * Ax[m][n] for m in range(4) for n in range(4)).subs(d)))
    free = X.free_symbols & set(unk)
    return X, ("FREE PARAMETERS REACH J.A" if free else "OK")


W = sp.Symbol("W")


def poles(X, k2):
    if X.subs(w, -w) - X != 0 and sp.simplify(X.subs(w, -w) - X) != 0:
        return None
    XW = sp.factor(X.subs(w, sp.sqrt(W)))
    num, den = sp.fraction(sp.together(XW))
    res = {}
    for f, mlt in sp.factor_list(den)[1]:
        for root in sp.Poly(f, W).all_roots():
            res[str(root)] = mlt
    pf = sp.apart(XW, W)
    terms = sp.Add.make_args(pf)
    coef = {}
    for tt in terms:
        n_, d_ = sp.fraction(sp.together(tt))
        if d_.has(W):
            coef[str(sp.factor(d_))] = n_ / sp.LC(sp.Poly(d_, W)) if sp.Poly(d_, W).degree() == 1 else n_
        else:
            pass
    return res, coef, pf


# ---------------- C4: GR amplitude
dirs = {"parallel": (0, 1), "perpendicular": (1, 0), "oblique": (3, 2)}
c4 = {}
sigH = set()
for dn, (kxv, kzv) in dirs.items():
    k2 = kxv**2 + kzv**2
    for seed in (1, 2, 3):
        X, st = amplitude(1, 1, 0, 0, 1, kxv, kzv, seed)
        XW = sp.factor(X.subs(w, sp.sqrt(W)))
        rp = sp.residue(XW, W, k2)
        other = sp.simplify(XW - rp / (W - k2))
        c4[f"{dn}/J{seed}"] = {"X": str(XW), "status": st, "residue_at_k2": str(rp), "remainder_poly_in_W": other.is_polynomial(W)}
        if rp != 0:
            sigH.add(sp.sign(rp))
ok4 = len(sigH) == 1 and all(v["status"] == "OK" and v["remainder_poly_in_W"] for v in c4.values())
out["C4"] = {"rows": c4, "sigma_H": str(list(sigH)[0]) if len(sigH) == 1 else str(sigH), "word": "PASS" if ok4 else "FAIL"}
if not ok4:
    print(json.dumps(out, indent=1)); sys.exit("GRADER FAILED at C4")
sigma_H = list(sigH)[0]

# ---------------- H1: TT sector
pts = [sp.Integer(100), sp.Integer(1), sp.Rational(1, 100), sp.Rational(1, 10**4)]
choices = {"Milgrom main (alpha,beta)=(-1,1)": (-1, 1), "footnote 20 (1,1)": (1, 1),
           "info (2,1)": (2, 1), "info (1,2)": (1, 2)}
tt_amps = [Ah[4], Ah[7], Ah[5], Aq[4], Aq[7], Aq[5]]   # k along z: TT = (A11 - A22)/2, A12
du1_tt = {str(s) for s in du1.free_symbols} & {str(s) for s in tt_amps}
p_, x_ = sp.symbols("p x_")
hp, hx_, qp, qx_ = sp.symbols("hp hx qp qx")
ttsub = {Ah[4]: hp, Ah[7]: -hp, Ah[5]: hx_, Aq[4]: qp, Aq[7]: -qp, Aq[5]: qx_}
h1 = {"du1_TT_amplitudes": sorted(du1_tt)}


def tt_kin(alv, bev, c0v, c1v, gsv):
    L = lagr(alv, bev, c0v, c1v).subs({gs: gsv, kx: 0, kz: 1})
    keep = set(ttsub)
    L = L.subs({s: 0 for s in Ah + Aq if s not in keep}).subs(ttsub)
    Kp = sp.Matrix([[sp.diff(L, a_, b_) / 2 for b_ in (hp, qp)] for a_ in (hp, qp)])
    return sp.factor(Kp)


KGR = tt_kin(1, 1, 0, 0, 1)
healthy = sp.factor(KGR[0, 0])   # healthy TT form (function of w)
h1["healthy_TT_form"] = str(healthy)
for nm, (alv, bev) in choices.items():
    rows = {}
    for xv in pts + [sp.Rational(1, 10**6)]:
        c0v, gsv, c1v = point(alv, bev, xv)
        if MUTATE:
            c1v = 0
        K = sp.simplify(tt_kin(alv, bev, c0v, c1v, gsv) / healthy)
        ev = [sp.N(e, 12) for e in K.eigenvals(multiple=True)]
        word = "TT GHOST" if any(e < 0 for e in ev) else "TT HEALTHY"
        rows[str(xv)] = {"c0": float(c0v), "eig_over_healthy": [float(e) for e in ev], "det": float(K.det()), "word": word}
    if alv > 0 and bev > 0:
        e4 = min(rows[str(sp.Rational(1, 10**4))]["eig_over_healthy"]); e6 = min(rows[str(sp.Rational(1, 10**6))]["eig_over_healthy"])
        pexp = float(mp.log(e4 / e6) / mp.log(100))
        rows["deep_scaling_p"] = pexp
        rows["deep_word"] = "TT KINETIC TERM VANISHES IN THE DEEP-MOND LIMIT" if pexp > 0 else "TT KINETIC TERM STAYS FINITE"
    h1[nm] = rows
out["H1"] = h1

# ---------------- H2: full spectrum seen by matter
h2 = {}
for nm in ("Milgrom main (alpha,beta)=(-1,1)", "footnote 20 (1,1)"):
    alv, bev = choices[nm]
    for xv in pts:
        c0v, gsv, c1v = point(alv, bev, xv)
        if MUTATE:
            c1v = 0
        for dn, (kxv, kzv) in dirs.items():
            k2 = kxv**2 + kzv**2
            rec = {}
            r0s, r00s, extra = [], [], []
            for seed in (1, 2, 3):
                X, st = amplitude(alv, bev, c0v, c1v, gsv, kxv, kzv, seed)
                if st != "OK":
                    rec[f"J{seed}"] = st; continue
                if sp.simplify(X.subs(w, -w) - X) != 0:
                    rec[f"J{seed}"] = "ODD IN w"; continue
                XW = sp.factor(sp.expand(X).subs(w, sp.sqrt(W)))
                num, den = sp.fraction(sp.together(XW))
                rts = sp.Poly(den, W).all_roots() if sp.Poly(den, W).degree() > 0 else []
                pl = sorted(set(rts), key=lambda r: float(r))
                mult = {str(r): rts.count(r) for r in pl}
                ser = sp.series(XW, W, 0, 1).removeO() if 0 in pl else 0
                c_1 = sp.nsimplify(sp.expand(ser * W).subs(W, 0)) if 0 in pl else 0
                c_2 = sp.limit(XW * W**2, W, 0) if 0 in pl else 0
                r0s.append(c_1); r00s.append(c_2)
                extra += [r for r in pl if r != 0 and r != k2]
                rec[f"J{seed}"] = {"poles": mult, "res_1_over_W": str(c_1), "coef_1_over_W2": str(c_2)}
            words = []
            if any(isinstance(v, str) for v in rec.values()):
                words.append("GRADER FAILED (" + ";".join(v for v in rec.values() if isinstance(v, str)) + ")")
            else:
                has0 = any(r != 0 for r in r0s) or any(r != 0 for r in r00s)
                if not has0 and not extra:
                    words.append("NO EXTRA POLE" if c1v == 0 else "NO EXTRA POLE (EXTRA MODE DOES NOT COUPLE TO A CONSERVED SOURCE)")
                if any(r != 0 for r in r00s):
                    words.append("DOUBLE POLE AT W = 0 (secular)")
                if any(r != 0 for r in r0s):
                    sg = {sp.sign(r) for r in r0s if r != 0}
                    words.append("EXTRA POLE AT W = 0, " + ("HEALTHY SIGN" if sg == {sigma_H} else
                                 "GHOST SIGN" if sg == {-sigma_H} else "SIGN NOT DECIDED"))
                for r in sorted(set(extra), key=lambda r: float(r)):
                    s2 = r / k2
                    words.append(f"EXTRA PROPAGATING POLE AT W = {float(s2):.6g} k^2" + (" (IMAGINARY FREQUENCY)" if s2 < 0 else ""))
            rec["words"] = words
            h2[f"{nm} | x={xv} | {dn}"] = rec
out["H2"] = h2
print(json.dumps(out, indent=1, default=str))
