"""QW5 J DERIVE — the record's frozen-coefficient interface model (HCK1 A4/A5), re-instantiated.

One class, `Pencil`, holds the record's L2 symbol (the 4x4 pencil M = M0 + lam M1 + lam^2 M2), the variational
junction rows `Rext` (h continuity + the three canonical-momentum/flux rows with the layer term ell = -m_L psi^2/2)
and the interior row `rows_int`, exactly as `closure_2026_12_10/HCK1_held_clock_p18/hck1_a5.py` defines them.  The
repair parameter is the record's `e_r` = e = eps H_l, with H -> H/(1 - eps H) (the compensated Legendre form) and the
term +(eps/2)|dA|^2.

Nothing here is exact arithmetic: every determinant is evaluated at 60 and at 100 decimal digits with the checks the
frozen criteria state (root residual, 60/100 agreement, no ambiguous root).  The structural statements (counts,
degeneracy, span invariance) are exact and live in the Lean file and in the symbolic part of qw5j_derive.py.

The model is the record's, not this lane's: no number here is a new piece of physics, and the lane adopts nothing.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import itertools
import sympy as sp
import mpmath as mp


# ---------------------------------------------------------------- symbolic build (the record's L2, verbatim structure)
def build_symbols():
    t, x, y = sp.symbols("t x y", real=True)
    eps = sp.symbols("eps")
    a, Hl, Ht, gam, K, Q0 = sp.symbols("a H_l H_t gamma K Q0", positive=True)
    P0, A0, th, sE, mL, er = sp.symbols("P0 A0 theta sigma_E m_L e_r", real=True)
    phi, ux, uy, h = [sp.Function(n)(t, x, y) for n in ("phi", "ux", "uy", "h")]
    Qsq = (Q0 + eps*phi.diff(t))**2*(1 + eps*h) - eps**2*(phi.diff(x)**2 + phi.diff(y)**2)
    Qf = sp.sqrt(Qsq)
    LK2 = sp.expand(sp.series(a*(Qf - 1)**2, eps, 0, 3).removeO().coeff(eps, 2))
    psi = sp.simplify(sp.series(sp.log(Qf), eps, 0, 2).removeO().coeff(eps, 1))
    dAx, dAy = -psi.diff(x), -psi.diff(y)
    dPi = ux.diff(x) + uy.diff(y) + P0*psi.diff(x) - A0*ux
    epsJ = er/Hl                                   # eps = e / H_l
    Wl = -((Hl/(1 - epsJ*Hl))*ux**2 + (Ht/(1 - epsJ*Ht))*uy**2)/2      # W_eps (compensated)
    L2 = (LK2 + ux*dAx + uy*dAy + Wl
          + epsJ*(dAx**2 + dAy**2)/2 - gam*th*dPi**2/2
          + sE/(16*K)*(h.diff(t)**2 - h.diff(x)**2 - h.diff(y)**2))
    Lint = sE/(16*K)*(h.diff(t)**2 - h.diff(x)**2 - h.diff(y)**2)
    ell = -mL*psi**2/2
    fields = [phi, ux, uy, h]
    s, lam, eta = sp.symbols("s lambda eta")
    E = sp.exp(s*t + lam*x + sp.I*eta*y)
    C = sp.symbols("C_phi C_ux C_uy C_h")
    sub = {f: c*E for f, c in zip(fields, C)}

    def symb(expr):
        return sp.expand(sp.simplify((expr.subs(sub).doit())/E))

    from sympy.calculus.euler import euler_equations
    EL = [eq.lhs for eq in euler_equations(L2, fields, [t, x, y])]
    M = sp.Matrix([[sp.expand(symb(e)).coeff(c) for c in C] for e in EL])
    M0s, M1s, M2s = [M.applyfunc(lambda e_: sp.expand(e_).coeff(lam, j)) for j in range(3)]

    def flux(L, f):
        fx = f.diff(x)
        e_ = sp.diff(L, fx)
        e_ -= sp.diff(sp.diff(L, f.diff(t).diff(x)), t) if L.has(f.diff(t).diff(x)) else 0
        e_ -= sp.diff(sp.diff(L, f.diff(x).diff(y)), y) if L.has(f.diff(x).diff(y)) else 0
        return e_

    Fphi, Fux, Fh = flux(L2, phi), flux(L2, ux), flux(L2, h)
    Fh_int = flux(Lint, h)
    pt = phi.diff(t)
    dell_h = sp.diff(ell, h)
    PT = sp.Symbol("PT")
    dell_pt = sp.diff(ell.subs(pt, PT), PT).subs(PT, pt)
    B2 = -Fh + dell_h
    B3_ = -Fphi - sp.diff(dell_pt, t)
    B4_ = -Fux
    li, Chi = sp.symbols("lambda_i C_hi")
    Ei = sp.exp(s*t + li*x + sp.I*eta*y)

    def bsym(expr):
        return sp.expand(sp.simplify((expr.subs(sub).doit()/E).subs(x, 0)))

    rows_ext = [[sp.Integer(0), sp.Integer(0), sp.Integer(0), sp.Integer(1)]]
    for Bx in (B2, B3_, B4_):
        rows_ext.append([bsym(Bx).coeff(cc) for cc in C])
    rows_int = [sp.Integer(-1),
                sp.expand(sp.simplify((Fh_int.subs(h, Chi*Ei).doit()/Ei))).coeff(Chi),
                sp.Integer(0), sp.Integer(0)]
    return dict(a=a, Hl=Hl, Ht=Ht, gam=gam, K=K, Q0=Q0, P0=P0, A0=A0, th=th, sE=sE, mL=mL, er=er,
                s=s, lam=lam, eta=eta, li=li, C=C, M=M, M0s=M0s, M1s=M1s, M2s=M2s,
                Rext=sp.Matrix(rows_ext), rows_int=rows_int)


def poly_dict(expr, gens, par):
    """exact rational coefficient dict: {powers tuple: (pn, qn, pi, qi)} after substituting par."""
    e = sp.expand(expr.subs(par))
    p = sp.Poly(e, *gens)
    d = {}
    for key, co in p.terms():
        cr = sp.Rational(sp.re(co))
        ci = sp.Rational(sp.im(co))
        d[tuple(key)] = (int(cr.p), int(cr.q), int(ci.p), int(ci.q))
    return d


def ev_mp(d, vals):
    tot = mp.mpc(0)
    for key, (pn, qn, pi_, qi_) in d.items():
        mon = mp.mpc(1)
        for k, v in zip(key, vals):
            if k:
                mon = mon*(v**k)
        tot = tot + mon*mp.mpc(mp.mpf(pn)/mp.mpf(qn), mp.mpf(pi_)/mp.mpf(qi_))
    return tot


class Pencil:
    """One frozen state of the A5 grid: exact rational entries, high-precision evaluation."""

    def __init__(self, SYM, par):
        self.SYM = SYM
        gens = (SYM["s"], SYM["eta"])
        self.Ms = [[[poly_dict(SYM["M0s"][i, j], gens, par) for j in range(4)] for i in range(4)],
                   [[poly_dict(SYM["M1s"][i, j], gens, par) for j in range(4)] for i in range(4)],
                   [[poly_dict(SYM["M2s"][i, j], gens, par) for j in range(4)] for i in range(4)]]
        RB = [[poly_dict(SYM["Rext"][i, j], (SYM["lam"], SYM["s"], SYM["eta"]), par) for j in range(4)]
              for i in range(4)]
        self.RB0 = [[{(k[1], k[2]): v for k, v in RB[i][j].items() if k[0] == 0} for j in range(4)]
                    for i in range(4)]
        self.RB1 = [[{(k[1], k[2]): v for k, v in RB[i][j].items() if k[0] == 1} for j in range(4)]
                    for i in range(4)]
        self.RI = [poly_dict(SYM["rows_int"][j], (SYM["s"], SYM["eta"], SYM["li"]), par) for j in range(4)]
        self.theta = int(par[SYM["th"]])
        self.par = par
        self.nd = 3 if self.theta == 1 else 2
        self.nb = 4 if self.theta == 1 else 3

    # ---- the 4x4 pencil at (s, eta)
    def mats(self, sv, ev):
        return [[[ev_mp(self.Ms[j][i][k], (sv, ev)) for k in range(4)] for i in range(4)] for j in range(3)]

    def num_mats(self, sv, ev):
        return self.mats(sv, ev)

    # ---- determinant polynomial in lam (coefficients high -> low), mp arithmetic
    @staticmethod
    def _pmul(a, b):
        out = [mp.mpc(0)]*(len(a) + len(b) - 1)
        for i, x in enumerate(a):
            if x == 0:
                continue
            for j, y in enumerate(b):
                out[i + j] += x*y
        return out

    def det_lampoly(self, sv, ev):
        """determinant of M0 + lam M1 + lam^2 M2 as coefficients high -> low in lam."""
        Mm = self.mats(sv, ev)
        asc = [mp.mpc(0)]*9
        for perm in itertools.permutations(range(4)):
            inv = sum(1 for i in range(4) for j2 in range(i + 1, 4) if perm[i] > perm[j2])
            term = [mp.mpc(1)]
            for r in range(4):
                c = perm[r]
                term = self._pmul(term, [Mm[0][r][c], Mm[1][r][c], Mm[2][r][c]])
            if inv % 2:
                term = [-x for x in term]
            for i, x in enumerate(term):
                asc[i] += x
        p = asc[::-1]                       # high -> low
        while len(p) > 1 and p[0] == 0:
            p = p[1:]
        return p

    def roots(self, sv, ev, dps):
        p = self.det_lampoly(sv, ev)
        with mp.workdps(dps + 20):
            r = mp.polyroots(p, maxsteps=400, extraprec=80)
            dp = [p[i]*(len(p) - 1 - i) for i in range(len(p) - 1)]
            out = []
            for z in r:
                for _ in range(60):
                    f = mp.polyval(p, z)
                    fp = mp.polyval(dp, z)
                    if fp == 0:
                        break
                    dz = f/fp
                    z = z - dz
                    if abs(dz) <= mp.mpf(10)**(-(dps + 15))*max(abs(z), mp.mpf(1)):
                        break
                out.append(z)
        return out, len(p) - 1

    # ---- the Lopatinskii determinant
    def delta(self, s_hat, eta, dps=60, rows_extra=None, dup_row=None, nb=None):
        """s_hat: (re, im) rationals -> s = s_hat * eta.  Returns dict with Delta and diagnostics."""
        mp.mp.dps = dps + 20
        sv = mp.mpc(mp.mpf(s_hat[0].numerator)/s_hat[0].denominator
                    if hasattr(s_hat[0], 'numerator') else mp.mpf(s_hat[0]),
                    mp.mpf(s_hat[1].numerator)/s_hat[1].denominator
                    if hasattr(s_hat[1], 'numerator') else mp.mpf(s_hat[1]))
        ev = mp.mpf(eta.numerator)/eta.denominator if hasattr(eta, 'numerator') else mp.mpf(eta)
        s = sv*ev
        roots, deg = self.roots(s, ev, dps)
        stable = [z for z in roots if mp.re(z) < 0]
        amb = min((abs(mp.re(z))/max(abs(z), mp.mpf(1)) for z in stable), default=mp.mpf(1))
        if len(stable) != self.nd:
            return dict(Delta=None, nstable=len(stable), nd=self.nd, deg=deg, count_error=True, amb=amb)
        Zsv, resid = [], []
        Mm = self.mats(s, ev)
        for z in stable:
            A = [[Mm[0][r][c] + z*Mm[1][r][c] + z*z*Mm[2][r][c] for c in range(4)] for r in range(4)]
            v, nrm = self._nullvec(A)
            v = [c/nrm for c in v]
            mv = [sum(A[i][k]*v[k] for k in range(4)) for i in range(4)]
            sc = max(max(abs(A[i][k]) for k in range(4)) for i in range(4))
            resid.append(float(max(abs(x) for x in mv)/(sc*max(abs(x) for x in v))))
            Zsv.append(list(v) + [z*v[k] for k in range(4)])
        Q = []
        for zz in Zsv:
            vv = list(zz)
            for q in Q:
                ip = sum(mp.conj(q[k])*vv[k] for k in range(8))
                vv = [vv[k] - ip*q[k] for k in range(8)]
            nn = mp.sqrt(sum(abs(x)**2 for x in vv))
            Q.append([x/nn for x in vv] if nn != 0 else vv)
        nb = nb or self.nb
        b0 = [[ev_mp(self.RB0[i][j], (s, ev)) for j in range(4)] for i in range(nb)]
        b1 = [[ev_mp(self.RB1[i][j], (s, ev)) for j in range(4)] for i in range(nb)]
        cols = [[sum(b0[i][j]*q[j] for j in range(4)) + sum(b1[i][j]*q[4+j] for j in range(4))
                 for i in range(nb)] for q in Q]
        li = mp.sqrt(s**2 + ev**2)
        if mp.re(li) < 0:
            li = -li
        ci = [ev_mp(self.RI[j], (s, ev, li)) for j in range(nb)]
        nci = mp.sqrt(sum(abs(x)**2 for x in ci))
        cols.append([c/nci for c in ci])
        if dup_row is not None:
            cols[dup_row] = list(cols[0])
        if rows_extra:
            cols = cols + rows_extra
        nr = len(cols[0])
        B = [[cols[k][i] for k in range(len(cols))] for i in range(nr)]
        rs = [mp.sqrt(sum(abs(B[i][k])**2 for k in range(len(cols)))) for i in range(nr)]
        Bn = [[B[i][k]/rs[i] for k in range(len(cols))] for i in range(nr)]
        if nr == len(cols):
            D = abs(self._det_n(Bn))
        else:
            D = None                                  # non-square: no determinant (short/long families)
        return dict(Delta=D, nstable=len(stable), nd=self.nd, deg=deg, resid=max(resid), amb=amb,
                    li=li, nr=nr, nc=len(cols), B=Bn, roots=stable)

    # ---- helpers
    @staticmethod
    def _det_n(A):
        n = len(A)
        if n == 1:
            return A[0][0]
        d = mp.mpc(0)
        for perm in itertools.permutations(range(n)):
            inv = sum(1 for i in range(n) for j in range(i + 1, n) if perm[i] > perm[j])
            t = mp.mpc(1)
            for i in range(n):
                t = t*A[i][perm[i]]
            d = d + (t if inv % 2 == 0 else -t)
        return d

    @classmethod
    def _nullvec(cls, A):
        """right null vector of a (near) singular 4x4: the best column of the adjugate."""
        best = None
        for j in range(4):
            cof = []
            for kk in range(4):
                sub = [[A[r][c] for c in range(4) if c != kk] for r in range(4) if r != j]
                cof.append(((-1)**(j + kk))*cls._det_n(sub))
            nrm = max(abs(c) for c in cof)
            if best is None or nrm > best[1]:
                best = (cof, nrm, j)
        return best[0], best[1]


# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
