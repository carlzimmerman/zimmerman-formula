"""SPC2 F1: the principal symbol of C5's local matrix on one background (CHARTER_ADDENDUM_A1.md sec. 2).

det M(c k, k) is computed exactly (backgrounds as 110-digit rationals, cos/sin theta likewise) as a polynomial in k; its
leading coefficient LC(c) is the principal symbol. Well formed iff deg_k = 20 and LC is even in c of degree 10. The five
roots X = c^2 are found at dps 300 from the exact coefficients. No finite-k mode solver is called.
"""
PARS = ["P0", "g", "mu_K", "xi", "W1", "W2", "beta", "eta", "gamma_L", "gamma_F"]

def make_F1(sp, mp, Mloc, omega):
    SYM = {s.name: s for s in Mloc.free_symbols}
    c, kk, TH = sp.Symbol("c_front"), sp.Symbol("k_front"), sp.Symbol("theta_front")
    M0 = Mloc.subs({omega: c * kk}).subs({SYM["k"]: kk, SYM["theta"]: TH})

    def rat(x):
        x = mp.mpf(x)
        return sp.Integer(0) if x == 0 else sp.Rational(mp.nstr(x, 110))

    def F1(par, eta_scale=1):
        with mp.workdps(120):
            sub = {SYM[n]: rat(par[n]) for n in PARS}
            sub[SYM["eta"]] = rat(mp.mpf(par["eta"]) * eta_scale)
            ct, st = rat(mp.cos(par["theta"])), rat(mp.sin(par["theta"]))
        Mn = M0.subs(sub).subs({sp.cos(TH): ct, sp.sin(TH): st})
        assert Mn.free_symbols <= {c, kk}, Mn.free_symbols
        d = sp.expand(Mn.det(method="berkowitz"))
        P = sp.Poly(d, kk)
        D = P.degree()
        LC = sp.Poly(sp.expand(P.LC()), c)
        co = LC.all_coeffs()                                   # highest power first
        even = all(co[i] == 0 for i in range(1, len(co), 2))
        well = (D == 20) and (LC.degree() == 10) and even
        if not well:
            return {"well_formed": False, "deg_k": D, "deg_c": LC.degree(), "even": even, "X": []}
        with mp.workdps(300):
            cx = [mp.mpf(sp.N(co[i], 300)) for i in range(0, 11, 2)]
            X = mp.polyroots(cx, maxsteps=2000, extraprec=600)
            X = sorted(X, key=lambda z: (mp.re(z), mp.im(z)))
        return {"well_formed": True, "deg_k": D, "deg_c": 10, "even": True, "X": X}
    return F1
