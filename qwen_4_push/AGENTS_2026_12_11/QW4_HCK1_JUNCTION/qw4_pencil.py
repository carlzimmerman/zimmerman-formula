"""QW4 HCK1 JUNCTION pencil layer: the record's L2 (HCK1 A5), exact entry coefficients per state,
exact determinant polynomial, the three root-count methods, and the certified Lopatinskii determinant.
"""
import itertools
import sympy as sp
from sympy.calculus.euler import euler_equations
import mpmath as mp

from qw4_core import (GR, ZERO, ONE, F, pmul, padd, ptrim, peval, mp_polyroots, gr_to_mp,
                      count_left_halfplane_exact, count_method_A, real_norm_poly, routh_rhp)

# ---------------------------------------------------------------- symbolic build (the record's L2)
def build_symbols(mut=None):
    """mut: None (the record's L2), 'W_uy' (transverse kinetic sign flipped), 'W_ux' (longitudinal
    kinetic sign flipped), 'ch2' (superluminal metric proxy c_h = 2). Used by the MUTATE twins only."""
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
    epsJ = er/Hl
    Wl = -((Hl/(1-epsJ*Hl))*ux**2 + (Ht/(1-epsJ*Ht))*uy**2)/2
    if mut == "W_uy":
        Wl = -((Hl/(1-epsJ*Hl))*ux**2)/2 + (Ht/(1-epsJ*Ht))*uy**2/2
    elif mut == "W_ux":
        Wl = +((Hl/(1-epsJ*Hl))*ux**2)/2 - (Ht/(1-epsJ*Ht))*uy**2/2
    ch2 = 4 if mut == "ch2" else 1
    sgn_h = -1 if mut == "g_h" else 1
    L2 = (LK2 + ux*dAx + uy*dAy + Wl
          + epsJ*(dAx**2 + dAy**2)/2 - gam*th*dPi**2/2
          + sgn_h*sE/(16*K)*(h.diff(t)**2 - ch2*(h.diff(x)**2 + h.diff(y)**2)))
    Lint = sE/(16*K)*(h.diff(t)**2 - h.diff(x)**2 - h.diff(y)**2)
    ell = -mL*psi**2/2
    fields = [phi, ux, uy, h]
    s, lam, eta = sp.symbols("s lambda eta")
    E = sp.exp(s*t + lam*x + sp.I*eta*y)
    C = sp.symbols("C_phi C_ux C_uy C_h")
    sub = {f: c*E for f, c in zip(fields, C)}
    def symb(expr): return sp.expand(sp.simplify((expr.subs(sub).doit())/E))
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
    B2 = -Fh + dell_h; B3_ = -Fphi - sp.diff(dell_pt, t); B4_ = -Fux
    li, Chi = sp.symbols("lambda_i C_hi")
    Ei = sp.exp(s*t + li*x + sp.I*eta*y)
    def bsym(expr): return sp.expand(sp.simplify((expr.subs(sub).doit()/E).subs(x, 0)))
    rows_ext = [[sp.Integer(0), sp.Integer(0), sp.Integer(0), sp.Integer(1)]]
    for Bx in (B2, B3_, B4_):
        rows_ext.append([bsym(Bx).coeff(cc) for cc in C])
    rows_int = [sp.Integer(-1), sp.expand(sp.simplify((Fh_int.subs(h, Chi*Ei).doit()/Ei))).coeff(Chi),
                sp.Integer(0), sp.Integer(0)]
    return dict(t=t, x=x, y=y, eps=eps, a=a, Hl=Hl, Ht=Ht, gam=gam, K=K, Q0=Q0, P0=P0, A0=A0, th=th,
                sE=sE, mL=mL, er=er, s=s, lam=lam, eta=eta, li=li, Chi=Chi, C=C, M=M,
                M0s=M0s, M1s=M1s, M2s=M2s, Rext=sp.Matrix(rows_ext), rows_int=rows_int)

def dict_from_expr(expr, gens, par):
    d = {}
    p = sp.Poly(sp.expand(expr.subs(par)), *gens)
    for key, c in p.terms():
        cr = sp.Rational(sp.re(c)); ci = sp.Rational(sp.im(c))
        d[tuple(key)] = (cr.p, cr.q, ci.p, ci.q)
    return d

def matrix_dicts(Mat, gens, par):
    return [[dict_from_expr(Mat[i, j], gens, par) for j in range(Mat.cols)] for i in range(Mat.rows)]

def ev_gr(d, vals):
    tot = ZERO
    for key, (pn, qn, pi_, qi_) in d.items():
        mon = ONE
        for k, v in zip(key, vals):
            for _ in range(k): mon = mon*v
        tot = tot + mon*GR(F(pn, qn), F(pi_, qi_))
    return tot

def ev_mp(d, vals):
    tot = mp.mpc(0)
    for key, (pn, qn, pi_, qi_) in d.items():
        mon = mp.mpc(1)
        for k, v in zip(key, vals):
            if k: mon = mon*(v**k)
        tot = tot + mon*mp.mpc(mp.mpf(pn)/qn, mp.mpf(pi_)/qi_)
    return tot

def det_poly_exact(Ms, sv, evv):
    S = GR(sv[0], sv[1]); E = GR(evv[0], evv[1])
    Mm = [[[ev_gr(Ms[j][r][c], (S, E)) for c in range(4)] for r in range(4)] for j in range(3)]
    poly = []
    for perm in itertools.permutations(range(4)):
        inv = sum(1 for i in range(4) for j2 in range(i+1, 4) if perm[i] > perm[j2])
        term = [ONE]
        for r in range(4):
            c = perm[r]
            term = pmul(term, [Mm[0][r][c], Mm[1][r][c], Mm[2][r][c]])
        if inv % 2: term = [-x for x in term]
        poly = padd(poly, term)
    return poly

def det4_mp(A):
    d = mp.mpc(0)
    for perm in itertools.permutations(range(4)):
        inv = sum(1 for i in range(4) for j in range(i+1, 4) if perm[i] > perm[j])
        t = mp.mpc(1)
        for i in range(4): t = t*A[i][perm[i]]
        d = d + (t if inv % 2 == 0 else -t)
    return d

def det3_mp(A):
    d = mp.mpc(0)
    for perm in itertools.permutations(range(3)):
        inv = sum(1 for i in range(3) for j in range(i+1, 3) if perm[i] > perm[j])
        t = mp.mpc(1)
        for i in range(3): t = t*A[i][perm[i]]
        d = d + (t if inv % 2 == 0 else -t)
    return d

def nullvec(A):
    best = None
    for r in range(4):
        cof = []
        for j in range(4):
            sub = [[A[i][k] for k in range(4) if k != j] for i in range(4) if i != r]
            cof.append(((-1)**j)*det3_mp(sub))
        nrm = max(abs(c) for c in cof)
        if best is None or nrm > best[1]: best = (cof, nrm, r)
    return best[0], best[1]

# ---------------------------------------------------------------- per-state pencil
class Pencil:
    """One frozen-coefficient state of the A5 grid; exact entries after substituting the parameters."""
    def __init__(self, SYM, par):
        self.SYM = SYM
        gens = (SYM["s"], SYM["eta"])
        self.Ms = [matrix_dicts(m, gens, par) for m in (SYM["M0s"], SYM["M1s"], SYM["M2s"])]
        RB = matrix_dicts(SYM["Rext"], (SYM["lam"], SYM["s"], SYM["eta"]), par)
        self.RB0 = [[{(k[1], k[2]): v for k, v in RB[i][j].items() if k[0] == 0} for j in range(4)] for i in range(4)]
        self.RB1 = [[{(k[1], k[2]): v for k, v in RB[i][j].items() if k[0] == 1} for j in range(4)] for i in range(4)]
        self.RI = [dict_from_expr(SYM["rows_int"][j], (SYM["s"], SYM["eta"], SYM["li"]), par) for j in range(4)]
        self.theta = int(par[SYM["th"]])

    def det_poly(self, sv, ev=(None, None)):
        return det_poly_exact(self.Ms, sv, ev)

    def counts(self, sv, ev):
        p = self.det_poly(sv, ev)
        nA, okA, detA = count_method_A(p, dps=80)
        nB, eps, certB = count_left_halfplane_exact(p)
        P = real_norm_poly(p)
        rhp, deg = routh_rhp(P)
        nC = (len(P)-1) - rhp if not deg else None
        return dict(deg=len(p)-1, nA=nA, okA=okA, amb=detA["ambiguous"], nB=nB, certB=certB, eps=str(eps),
                    nC=nC, routh_degenerate=deg)

    def delta(self, sv, ev, dps=60, want_detail=False):
        mp.mp.dps = dps + 20
        p = self.det_poly(sv, ev)
        nB, eps, certB = count_left_halfplane_exact(p)
        roots = mp_polyroots(p, dps)
        svm = mp.mpc(mp.mpf(sv[0].numerator)/sv[0].denominator, mp.mpf(sv[1].numerator)/sv[1].denominator)
        evm = mp.mpc(mp.mpf(ev[0].numerator)/ev[0].denominator, mp.mpf(ev[1].numerator)/ev[1].denominator)
        Mm = [[[ev_mp(self.Ms[j][r][c], (svm, evm)) for c in range(4)] for r in range(4)] for j in range(3)]
        stable = [z for z in roots if z.real < 0]
        if len(stable) != 3:
            mp.mp.dps = 30
            return dict(Delta=None, nB=nB, certB=certB, nstable=len(stable), res=None, li=None,
                        row_norms=[], roots=stable, count_error=True)
        Zsv = []; resid = []
        for z in stable:
            A = [[Mm[0][r][c] + z*Mm[1][r][c] + z*z*Mm[2][r][c] for c in range(4)] for r in range(4)]
            v, nrm = nullvec(A)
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
        b0 = [[ev_mp(self.RB0[i][j], (svm, evm)) for j in range(4)] for i in range(4)]
        b1 = [[ev_mp(self.RB1[i][j], (svm, evm)) for j in range(4)] for i in range(4)]
        cols = [[sum(b0[i][j]*q[j] for j in range(4)) + sum(b1[i][j]*q[4+j] for j in range(4))
                 for i in range(4)] for q in Q]
        li = mp.sqrt(svm**2 + evm**2)
        if li.real < 0: li = -li
        ci = [ev_mp(self.RI[j], (svm, evm, li)) for j in range(4)]
        nci = mp.sqrt(sum(abs(x)**2 for x in ci))
        cols.append([c/nci for c in ci])
        B = [[cols[k][i] for k in range(len(cols))] for i in range(4)]
        rs = [mp.sqrt(sum(abs(B[i][k])**2 for k in range(len(cols)))) for i in range(4)]
        Bn = [[B[i][k]/rs[i] for k in range(len(cols))] for i in range(4)]
        D = abs(det4_mp(Bn))
        out = dict(Delta=D, nB=nB, certB=certB, nstable=len(stable), res=max(resid), li=li,
                   row_norms=[r for r in rs], roots=stable)
        mp.mp.dps = 30
        return out

    def delta_nb3(self, sv, ev, dps=60):
        """theta = 0: A5's nb = 3 (first three boundary rows, first three components)."""
        mp.mp.dps = dps + 20
        p = self.det_poly(sv, ev)
        nB, eps, certB = count_left_halfplane_exact(p)
        roots = mp_polyroots(p, dps)
        svm = mp.mpc(mp.mpf(sv[0].numerator)/sv[0].denominator, mp.mpf(sv[1].numerator)/sv[1].denominator)
        evm = mp.mpc(mp.mpf(ev[0].numerator)/ev[0].denominator, mp.mpf(ev[1].numerator)/ev[1].denominator)
        Mm = [[[ev_mp(self.Ms[j][r][c], (svm, evm)) for c in range(4)] for r in range(4)] for j in range(3)]
        stable = [z for z in roots if z.real < 0]
        if len(stable) != 2:
            mp.mp.dps = 30
            return dict(Delta=None, nB=nB, certB=certB, nstable=len(stable), roots=stable, count_error=True)
        Zsv = []
        for z in stable:
            A = [[Mm[0][r][c] + z*Mm[1][r][c] + z*z*Mm[2][r][c] for c in range(4)] for r in range(4)]
            v, nrm = nullvec(A)
            v = [c/nrm for c in v]
            Zsv.append(list(v) + [z*v[k] for k in range(4)])
        Q = []
        for zz in Zsv:
            vv = list(zz)
            for q in Q:
                ip = sum(mp.conj(q[k])*vv[k] for k in range(8))
                vv = [vv[k] - ip*q[k] for k in range(8)]
            nn = mp.sqrt(sum(abs(x)**2 for x in vv))
            Q.append([x/nn for x in vv] if nn != 0 else vv)
        nb = 3
        b0 = [[ev_mp(self.RB0[i][j], (svm, evm)) for j in range(4)] for i in range(nb)]
        b1 = [[ev_mp(self.RB1[i][j], (svm, evm)) for j in range(4)] for i in range(nb)]
        cols = [[sum(b0[i][j]*q[j] for j in range(4)) + sum(b1[i][j]*q[4+j] for j in range(4))
                 for i in range(nb)] for q in Q]
        li = mp.sqrt(svm**2 + evm**2)
        if li.real < 0: li = -li
        ci = [ev_mp(self.RI[j], (svm, evm, li)) for j in range(nb)]
        nci = mp.sqrt(sum(abs(x)**2 for x in ci))
        cols.append([c/nci for c in ci])
        B = [[cols[k][i] for k in range(len(cols))] for i in range(nb)]
        rs = [mp.sqrt(sum(abs(B[i][k])**2 for k in range(len(cols)))) for i in range(nb)]
        Bn = [[B[i][k]/rs[i] for k in range(len(cols))] for i in range(nb)]
        D = abs(det3_mp(Bn))
        out = dict(Delta=D, nB=nB, certB=certB, nstable=len(stable), roots=stable)
        mp.mp.dps = 30
        return out

# qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
