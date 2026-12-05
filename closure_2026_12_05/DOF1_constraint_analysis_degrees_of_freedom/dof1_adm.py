"""DOF1 item 1: my ADM (unitary-gauge) Lagrangian against the printed E1-E5, and the QX17B momentum-density row re-done.
Criteria cc33dcff9c.  Information only; adopts nothing.  Usage: python3 dof1_adm.py [--mutate]
--mutate (TW4) flips the sign of the 2 P_(m d_n) l term of the printed T^P: the E4 residual must become nonzero.

ADM Lagrangian (form U, the form QX17 varied), derived by hand (RESULT.md section 1):
  L = N sqrt(h) { [R3 + K_ij K^ij - K^2 - 2 Lambda + 2 mu^2 (1/N - 1)^2] / (4K)
                  + h^ij P_i d_j N / N - Pp n.d ln N - W(K sqrt(h^ij P_i P_j - Pp^2)) - gamma F(Pi_U) + lambda Pp }
                  - N sqrt(h) (1/2) g^mn d_m phi d_n phi                              (E5 test matter)
  Pi_U = D_i P^i - [d_t(sqrt(h) Pp) - d_i(sqrt(h) N^i Pp)] / (N sqrt(h)) + Pp n.d ln N,  n.d = (d_t - N^i d_i)/N,
  Pp = n^m P_m, P_0 = N Pp + N^i P_i.
"""
import json, sys, time
import sympy as sp
import mpmath as mp

MUT = "--mutate" in sys.argv
E3SHELL = "--e3shell" in sys.argv
mp.mp.dps = 50
t0 = time.time()
t, x, y, z = sp.symbols("t x y z", real=True)
X = [t, x, y, z]
Kc, a0, mu, gam, Lam = sp.Rational(1, 2), sp.Integer(1), sp.Rational(7, 10), sp.Rational(3, 5), sp.Rational(1, 10)


def Wf(p):
    return (a0 ** 2 / Kc) * (-p / a0 - sp.log(1 - p / a0))


def Wp(p):
    return p / (Kc * (1 - p / a0))


class WXp(sp.Function):
    """d/dX of W(K sqrt(X)) = K / (2 (1 - K sqrt(X)/a0)); regular at X = 0."""
    def fdiff(self, argindex=1):
        X_ = self.args[0]
        return Kc ** 2 / (4 * a0 * sp.sqrt(X_) * (1 - Kc * sp.sqrt(X_) / a0) ** 2)

    def _eval_evalf(self, prec):
        X_ = self.args[0]
        return (Kc / (2 * (1 - Kc * sp.sqrt(X_) / a0)))._eval_evalf(prec)


class WX(sp.Function):
    """W(K sqrt(X)), X = |P|^2, written so that its first derivative is regular at P = 0."""
    def fdiff(self, argindex=1):
        return WXp(self.args[0])

    def _eval_evalf(self, prec):
        X_ = self.args[0]
        if X_ == 0:
            return sp.Float(0, prec)
        return Wf(Kc * sp.sqrt(X_))._eval_evalf(prec)


def Ff(P):
    return P ** 2 / 2 + P ** 4 / 5


def Fp(P):
    return P + 4 * P ** 3 / 5


def log(*a):
    print(*a, flush=True)


# ------------------------------------------------------------------ ADM Lagrangian
def L_adm(f):
    """f: dict of field expressions in (t, x, y, z): N, s (3 shift up), h (3x3), P (3 lower), Pp, lam, phi."""
    N, s, h, P, Pp, lam, phi = f["N"], f["s"], f["h"], f["P"], f["Pp"], f["lam"], f["phi"]
    d = lambda e, c: sp.diff(e, X[c])
    hinv = h.inv(); deth = h.det(); sqh = sp.sqrt(deth)
    Gam = [[[sum(hinv[k, l] * (d(h[j, l], i + 1) + d(h[i, l], j + 1) - d(h[i, j], l + 1)) for l in range(3)) / 2
             for j in range(3)] for i in range(3)] for k in range(3)]
    Ric = sp.Matrix(3, 3, lambda i, j: sum(d(Gam[k][i][j], k + 1) for k in range(3)) - sum(d(Gam[k][i][k], j + 1) for k in range(3))
                    + sum(Gam[k][k][l] * Gam[l][i][j] for k in range(3) for l in range(3))
                    - sum(Gam[k][j][l] * Gam[l][i][k] for k in range(3) for l in range(3)))
    R3 = sum(hinv[i, j] * Ric[i, j] for i in range(3) for j in range(3))
    sl = [sum(h[i, j] * s[j] for j in range(3)) for i in range(3)]
    Dsl = [[d(sl[j], i + 1) - sum(Gam[k][i][j] * sl[k] for k in range(3)) for j in range(3)] for i in range(3)]
    Kij = sp.Matrix(3, 3, lambda i, j: (d(h[i, j], 0) - Dsl[i][j] - Dsl[j][i]) / (2 * N))
    Kup = hinv * Kij * hinv
    KK = sum(Kij[i, j] * Kup[i, j] for i in range(3) for j in range(3))
    Ktr = sum(hinv[i, j] * Kij[i, j] for i in range(3) for j in range(3))
    ndot = lambda e: (d(e, 0) - sum(s[i] * d(e, i + 1) for i in range(3))) / N
    Pu = [sum(hinv[i, j] * P[j] for j in range(3)) for i in range(3)]
    DP = sum(d(sqh * Pu[i], i + 1) for i in range(3)) / sqh
    PiU = DP - (d(sqh * Pp, 0) - sum(d(sqh * s[i] * Pp, i + 1) for i in range(3))) / (N * sqh) + Pp * ndot(sp.log(N))
    Pmod2 = sum(Pu[i] * P[i] for i in range(3)) - Pp ** 2
    coup = sum(Pu[i] * d(N, i + 1) for i in range(3)) / N - Pp * ndot(sp.log(N))
    # 4D inverse metric for the matter scalar
    gi = sp.zeros(4, 4); gi[0, 0] = -1 / N ** 2
    for i in range(3):
        gi[0, i + 1] = gi[i + 1, 0] = s[i] / N ** 2
        for j in range(3):
            gi[i + 1, j + 1] = hinv[i, j] - s[i] * s[j] / N ** 2
    Lm = -sum(gi[m, n] * d(phi, m) * d(phi, n) for m in range(4) for n in range(4)) / 2
    return N * sqh * ((R3 + KK - Ktr ** 2 - 2 * Lam + 2 * mu ** 2 * (1 / N - 1) ** 2) / (4 * Kc)
                      + coup - WX(Pmod2) - gam * Ff(PiU) + lam * Pp + Lm)


def el_at(Lfun, f, key, idx, coords, pt):
    """Euler-Lagrange expression of field f[key][idx] at the point pt (dict), by first variation + integration by parts."""
    psi = sp.Function("psi")(*coords)
    s_ = sp.Symbol("s_")
    g = {k: (v.copy() if isinstance(v, sp.MatrixBase) else (list(v) if isinstance(v, list) else v)) for k, v in f.items()}
    if key == "h":
        i, j = idx
        g["h"] = g["h"].copy(); g["h"][i, j] = g["h"][i, j] + s_ * psi
        if i != j:
            g["h"][j, i] = g["h"][j, i] + s_ * psi
    elif idx is None:
        g[key] = g[key] + s_ * psi
    else:
        g[key] = list(g[key]); g[key][idx] = g[key][idx] + s_ * psi
    dL = sp.diff(Lfun(g), s_).subs(s_, 0)
    derivs = sorted(dL.atoms(sp.Derivative), key=lambda e: -len(e.variables))
    syms = {}
    for k_, D in enumerate(derivs):
        syms[D] = sp.Symbol(f"J{k_}")
    dLs = dL.subs(syms).subs(psi, sp.Symbol("J_0"))
    total = sp.diff(dLs, sp.Symbol("J_0"))
    for D, S in syms.items():
        c = sp.diff(dLs, S)
        vs = D.variables
        term = c
        for v in vs:
            term = sp.diff(term, v)
        total += (-1) ** len(vs) * term
    return total.subs(pt)


# ------------------------------------------------------------------ printed equations (covariant)
def printed(g, tau, Pl, lam, phi, pt, mutate=False, gi_sg=None):
    """Return E4 tensor E_mn = G + Lam g - 2K (T^Q + T^W + T^P + T^mat), E2 vector E^m (upper), sqrt(-g), J_cov,
    J_adm (QX17B checker form), at pt.  Everything symbolic, then evaluated."""
    d = lambda e, c: sp.diff(e, X[c])
    gi, sg = gi_sg if gi_sg is not None else (g.inv(), sp.sqrt(-g.det()))
    Gam = [[[sum(gi[a, e] * (d(g[e, b], c) + d(g[e, c], b) - d(g[b, c], e)) for e in range(4)) / 2
             for c in range(4)] for b in range(4)] for a in range(4)]
    Ric = sp.Matrix(4, 4, lambda b, c: sum(d(Gam[a][b][c], a) for a in range(4)) - sum(d(Gam[a][b][a], c) for a in range(4))
                    + sum(Gam[a][a][e] * Gam[e][b][c] for a in range(4) for e in range(4))
                    - sum(Gam[a][c][e] * Gam[e][b][a] for a in range(4) for e in range(4)))
    Rs = sum(gi[a, b] * Ric[a, b] for a in range(4) for b in range(4))
    dtau = [d(tau, a) for a in range(4)]
    Q = sp.sqrt(-sum(gi[a, b] * dtau[a] * dtau[b] for a in range(4) for b in range(4)))
    nl = [-dtau[a] / Q for a in range(4)]
    nu = [sum(gi[a, b] * nl[b] for b in range(4)) for a in range(4)]
    hl = sp.Matrix(4, 4, lambda a, b: g[a, b] + nl[a] * nl[b])
    hmix = sp.Matrix(4, 4, lambda a, b: sp.KroneckerDelta(a, b) + nu[a] * nl[b])      # h^a_b
    l = sp.log(Q); dl = [d(l, a) for a in range(4)]
    A = [-sum(hmix[c, a] * dl[c] for c in range(4)) for a in range(4)]               # A_a = -h_a^c d_c l
    Pu = [sum(gi[a, b] * Pl[b] for b in range(4)) for a in range(4)]
    divP = sum(d(sg * Pu[a], a) for a in range(4)) / sg
    Pdl = sum(Pu[a] * dl[a] for a in range(4))
    Pi = divP + Pdl                     # the varied (U) form; equals div P - P.A when n.P = 0
    PA = sum(Pu[a] * A[a] for a in range(4))
    Pm = sp.sqrt(sum(Pu[a] * Pl[a] for a in range(4)))
    Fv, Fpv = Ff(Pi), Fp(Pi)
    dFp = [d(Fpv, a) for a in range(4)]
    calD = [dFp[a] - Fpv * dl[a] for a in range(4)]
    PcD = sum(Pu[a] * calD[a] for a in range(4))
    Wv = WX(sum(Pu[a] * Pl[a] for a in range(4)))
    Wover = 1 / (1 - Kc * Pm / a0)                     # W'(K|P|)/|P|, regular at P = 0
    sgn = -1 if mutate else 1
    dphi = [d(phi, a) for a in range(4)]
    X2 = sum(gi[a, b] * dphi[a] * dphi[b] for a in range(4) for b in range(4))
    E = sp.zeros(4, 4)
    for a in range(4):
        for b in range(4):
            TQ = g[a, b] * mu ** 2 * (Q - 1) ** 2 / (2 * Kc) + (mu ** 2 / Kc) * Q * (Q - 1) * nl[a] * nl[b]
            TW = -g[a, b] * Wv + Kc * Wover * Pl[a] * Pl[b]
            TP = (g[a, b] * PA + sgn * (Pl[a] * dl[b] + Pl[b] * dl[a]) + divP * nl[a] * nl[b] - lam * (nl[a] * Pl[b] + nl[b] * Pl[a])
                  + gam * (-g[a, b] * Fv + Pi * Fpv * hl[a, b] + hl[a, b] * PcD - (Pl[a] * calD[b] + Pl[b] * calD[a])))
            Tm = dphi[a] * dphi[b] - g[a, b] * X2 / 2
            G_ab = Ric[a, b] - g[a, b] * Rs / 2
            E[a, b] = G_ab + Lam * g[a, b] - 2 * Kc * (TQ + TW + TP + Tm)
    # E2 as printed: spatial (1 + gam F') A + gam D F' - K W' Phat ; lambda line
    DFp = [sum(hmix[c, a] * dFp[c] for c in range(4)) for a in range(4)]
    E2v = [(1 + gam * Fpv) * A[a] + gam * DFp[a] - Kc * Wover * Pl[a] for a in range(4)]       # lower
    ndlnN = -sum(nu[c] * dl[c] for c in range(4))
    ndFp = sum(nu[c] * dFp[c] for c in range(4))
    E2lam = lam - (1 + gam * Fpv) * ndlnN - gam * ndFp
    E2up = [sum(gi[a, b] * E2v[b] for b in range(4)) + nu[a] * E2lam for a in range(4)]          # E^m = E2v^m + n^m E2lam
    # momentum densities (QX17B row)
    T = sp.zeros(4, 4)
    for a in range(4):
        for b in range(4):
            T[a, b] = -(E[a, b] - (Ric[a, b] - g[a, b] * Rs / 2) - Lam * g[a, b]) / (2 * Kc) - (dphi[a] * dphi[b] - g[a, b] * X2 / 2)
    Jcov = [-sum(nu[m] * hmix[n, a] * T[m, n] for m in range(4) for n in range(4)) for a in range(4)]
    ndl = sum(nu[c] * dl[c] for c in range(4))
    ndPi = sum(nu[c] * d(Fpv, c) for c in range(4))
    Jadm = [Pl[a] * (ndl + lam - gam * (ndPi - Fpv * ndl)) for a in range(4)]                     # QX17B checker form
    vals = lambda e: sp.N(e.subs(pt), 50)
    return ({"E": E.applyfunc(vals), "E2up": [vals(e) for e in E2up], "sg": vals(sg),
             "Jcov": [vals(e) for e in Jcov], "Jadm": [vals(e) for e in Jadm], "T": T.applyfunc(vals),
             "nu": [vals(e) for e in nu], "hmix": hmix.applyfunc(vals)})


def adm_inv(f):
    """closed-form g^mn and sqrt(-g) from the ADM fields (no 4x4 inversion)."""
    N, s, h = f["N"], f["s"], f["h"]
    hinv = h.inv() if not h.is_diagonal() else sp.diag(*[1 / h[i, i] for i in range(3)])
    gi = sp.zeros(4, 4); gi[0, 0] = -1 / N ** 2
    for i in range(3):
        gi[0, i + 1] = gi[i + 1, 0] = s[i] / N ** 2
        for j in range(3):
            gi[i + 1, j + 1] = hinv[i, j] - s[i] * s[j] / N ** 2
    return gi, N * sp.sqrt(h.det())


def adm_to_cov(f):
    N, s, h, P, Pp = f["N"], f["s"], f["h"], f["P"], f["Pp"]
    sl = [sum(h[i, j] * s[j] for j in range(3)) for i in range(3)]
    g = sp.zeros(4, 4)
    g[0, 0] = -N ** 2 + sum(sl[i] * s[i] for i in range(3))
    for i in range(3):
        g[0, i + 1] = g[i + 1, 0] = sl[i]
        for j in range(3):
            g[i + 1, j + 1] = h[i, j]
    Pl = [N * Pp + sum(s[i] * P[i] for i in range(3))] + list(P)
    return g, Pl


def check_config(name, f, coords, pt):
    log(f"== {name}")
    g, Pl = adm_to_cov(f)
    pr = printed(g, t, Pl, f["lam"], f["phi"], pt, mutate=MUT, gi_sg=adm_inv(f))
    # d g^{mn} / d(ADM var): differentiate the inverse-metric formula
    Ns, ss, hs = sp.Symbol("Nn"), sp.symbols("S1:4"), sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"h{min(i,j)}{max(i,j)}"))
    hinv = hs.inv()
    ginv = sp.zeros(4, 4); ginv[0, 0] = -1 / Ns ** 2
    for i in range(3):
        ginv[0, i + 1] = ginv[i + 1, 0] = ss[i] / Ns ** 2
        for j in range(3):
            ginv[i + 1, j + 1] = hinv[i, j] - ss[i] * ss[j] / Ns ** 2
    at = {Ns: f["N"], **{ss[i]: f["s"][i] for i in range(3)}, **{hs[i, j]: f["h"][i, j] for i in range(3) for j in range(i, 3)}}
    atv = {k_: v.subs(pt) for k_, v in at.items()}
    rows = []
    sg, E = pr["sg"], pr["E"]

    def contract(var):
        return sum(sp.N(sp.diff(ginv[m, n], var).subs(atv), 50) * sg / (4 * Kc) * E[m, n] for m in range(4) for n in range(4))

    targets = [("N", None, Ns), ("s", 0, ss[0]), ("s", 1, ss[1]), ("s", 2, ss[2])]
    targets += [("h", (i, j), hs[i, j]) for i in range(3) for j in range(i, 3)]
    scale = max(abs(E[m, n]) for m in range(4) for n in range(4)) * abs(sg)
    E2pre = pr["E2up"]
    for key, idx, var in targets:
        el = sp.N(el_at(L_adm, f, key, idx, coords, pt), 50)
        cv = contract(var)
        # P_0 = N Pp + N^i P_i depends on N and N^i: add (dP_0/dvar) dS/dP_0 = (dP_0/dvar) sqrt(-g) E^0
        if key == "s":
            cv += f["P"][idx].subs(pt) * sg * E2pre[0]
        if key == "N":
            cv += f["Pp"].subs(pt) * sg * E2pre[0]
        rows.append({"eq": f"E4 via {key}{'' if idx is None else idx}", "EL_adm": float(el), "printed": float(cv),
                     "rel": float(abs(el - cv) / max(scale, 1e-40))})
    # E2: P_i and Pp ; E^0, E^i
    E2 = pr["E2up"]; Nv = f["N"].subs(pt); sv = [e.subs(pt) for e in f["s"]]
    sc2 = max(abs(e) for e in E2) * abs(sg) + 1e-40
    for i in range(3):
        el = sp.N(el_at(L_adm, f, "P", i, coords, pt), 50)
        cv = sg * (E2[i + 1] + sv[i] * E2[0])
        rows.append({"eq": f"E2 via P_{i+1}", "EL_adm": float(el), "printed": float(cv), "rel": float(abs(el - cv) / sc2)})
    el = sp.N(el_at(L_adm, f, "Pp", None, coords, pt), 50)
    cv = sg * Nv * E2[0]
    rows.append({"eq": "E2 lambda line via Pp", "EL_adm": float(el), "printed": float(cv), "rel": float(abs(el - cv) / sc2)})
    el = sp.N(el_at(L_adm, f, "lam", None, coords, pt), 50)
    cv = sg * f["Pp"].subs(pt)
    rows.append({"eq": "E1 via lambda", "EL_adm": float(el), "printed": float(cv), "rel": float(abs(el - cv) / (abs(sg) + 1e-40))})
    # E5: scalar
    el = sp.N(el_at(L_adm, f, "phi", None, coords, pt), 50)
    gi, sgf = adm_inv(f)
    box = sum(sp.diff(sgf * sum(gi[m, n] * sp.diff(f["phi"], X[n]) for n in range(4)), X[m]) for m in range(4))
    cv = sp.N(box.subs(pt), 50)
    rows.append({"eq": "E5 (box phi) via phi", "EL_adm": float(el), "printed": float(cv), "rel": float(abs(el - cv) / (abs(cv) + 1e-40))})
    for r in rows:
        log(f"  {r['eq']:22s} EL_adm {r['EL_adm']: .6e}  printed {r['printed']: .6e}  rel {r['rel']:.2e}")
    # QX17B row
    Jc, Ja = pr["Jcov"], pr["Jadm"]
    jsc = max(abs(e) for e in Jc) + 1e-40
    jrow = {"J_minus_Jadm": float(max(abs(Jc[a] - Ja[a]) for a in range(4)) / jsc),
            "J_plus_Jadm": float(max(abs(Jc[a] + Ja[a]) for a in range(4)) / jsc),
            "Jcov": [float(e) for e in Jc], "Jadm": [float(e) for e in Ja]}
    # my momentum constraint: non-GR part of EL_adm[N^i] must equal sqrt(h) J_i (J_i = -n^m h_i^n T_mn)
    log(f"  QX17B row: |Jcov - Jadm|/|J| {jrow['J_minus_Jadm']:.3e}   |Jcov + Jadm|/|J| {jrow['J_plus_Jadm']:.3e}")
    return {"config": name, "rows": rows, "J": jrow, "printed_scale": float(scale)}


def L_cov(f):
    """Covariant Lagrangian density, form U (QX17's), tau a field (Stueckelberg).  Gravity omitted (tau-independent)."""
    g, tau, Pl, lam = f["g"], f["tau"], f["Pl"], f["lam"]
    d = lambda e, c: sp.diff(e, X[c])
    gi, sg = f["gi"], f["sg"]
    dtau = [d(tau, a) for a in range(4)]
    Q = sp.sqrt(-sum(gi[a, b] * dtau[a] * dtau[b] for a in range(4) for b in range(4)))
    nl = [-dtau[a] / Q for a in range(4)]
    nu = [sum(gi[a, b] * nl[b] for b in range(4)) for a in range(4)]
    dl = [d(sp.log(Q), a) for a in range(4)]
    Pu = [sum(gi[a, b] * Pl[b] for b in range(4)) for a in range(4)]
    divP = sum(d(sg * Pu[a], a) for a in range(4)) / sg
    Pdl = sum(Pu[a] * dl[a] for a in range(4))
    Pi = divP + Pdl
    Pm = sp.sqrt(sum(Pu[a] * Pl[a] for a in range(4)))
    nP = sum(nu[a] * Pl[a] for a in range(4))
    return sg * (mu ** 2 * (Q - 1) ** 2 / (2 * Kc) - Pdl - Wf(Kc * Pm) - gam * Ff(Pi) + lam * nP)


def E3_printed(f, pt):
    g, tau, Pl, lam = f["g"], f["tau"], f["Pl"], f["lam"]
    d = lambda e, c: sp.diff(e, X[c])
    gi, sg = f["gi"], f["sg"]
    dtau = [d(tau, a) for a in range(4)]
    Q = sp.sqrt(-sum(gi[a, b] * dtau[a] * dtau[b] for a in range(4) for b in range(4)))
    nl = [-dtau[a] / Q for a in range(4)]
    nu = [sum(gi[a, b] * nl[b] for b in range(4)) for a in range(4)]
    dl = [d(sp.log(Q), a) for a in range(4)]
    Pu = [sum(gi[a, b] * Pl[b] for b in range(4)) for a in range(4)]
    divP = sum(d(sg * Pu[a], a) for a in range(4)) / sg
    Pi = divP + sum(Pu[a] * dl[a] for a in range(4))
    rhoQ = sum(d(sg * (1 + gam * Fp(Pi)) * Pu[a], a) for a in range(4)) / sg / Q + mu ** 2 * (Q - 1) / Kc
    return sp.N(sum(d(sg * (nu[a] * rhoQ - lam * Pu[a] / Q), a) for a in range(4)).subs(pt), 50)


def L_adm_newonly(f):
    """the non-GR, non-matter part (for the momentum-density sign)."""
    zero = dict(f)
    return L_adm(f) - L_gr_only(f)


def L_gr_only(f):
    g = dict(f); g["P"] = [sp.Integer(0)] * 3; g["Pp"] = sp.Integer(0); g["lam"] = sp.Integer(0)
    saved = globals()["mu"]
    globals()["mu"] = sp.Integer(0)
    try:
        v = L_adm(g)
    finally:
        globals()["mu"] = saved
    return v


out = {"mutate": MUT, "configs": []}
e = sp.Rational(1, 10)
# T1: Minkowski + perturbation, fields of (t, z), P spatial (Pp = 0), lambda arbitrary
T1 = {"N": 1 + e * (t / 3 + z / 5 + t * z / 7), "s": [e * (z / 4 - t / 9), e * (t * z / 6), e * (t / 5 + z ** 2 / 8)],
      "h": sp.diag(1 + e * (t / 3 + z ** 2 / 5), 1 + e * (z / 4 - t / 6), 1 + e * (z ** 2 / 3 + t / 5)),   # diagonal (D3)
      "P": [sp.Rational(1, 5) + t / 7 + z / 9, sp.Rational(1, 7) - z / 5, sp.Rational(1, 6) + t * z / 4], "Pp": sp.Integer(0),
      "lam": sp.Rational(1, 3) + t / 5 - z / 7, "phi": t / 3 + z ** 2 / 5 + t * z / 4}
# T2: FRW with P = 0
aF = 1 + t / 3 + t ** 2 / 7
T2 = {"N": 1 + t / 5, "s": [sp.Integer(0)] * 3, "h": sp.eye(3) * aF ** 2, "P": [sp.Integer(0)] * 3, "Pp": sp.Integer(0),
      "lam": sp.Rational(2, 5) + t / 3, "phi": t / 2 + t ** 2 / 9}
# T3: static spherical weak field (Cartesian), radial P
r2 = x ** 2 + y ** 2 + z ** 2
m_ = sp.Rational(1, 20)
Phi = -m_ / (1 + r2)
T3 = {"N": 1 + Phi, "s": [sp.Integer(0)] * 3, "h": sp.eye(3) * (1 - 2 * Phi), "P": [x / (3 * (1 + r2)), y / (3 * (1 + r2)), z / (3 * (1 + r2))],
      "Pp": sp.Integer(0), "lam": sp.Rational(1, 9) + r2 / 11, "phi": r2 / 6}
pts = {"T1": {t: sp.Rational(3, 10), x: 0, y: 0, z: sp.Rational(-1, 5)}, "T2": {t: sp.Rational(1, 2), x: 0, y: 0, z: 0},
       "T3": {t: 0, x: sp.Rational(3, 10), y: sp.Rational(-1, 5), z: sp.Rational(2, 5)}}
for name, f, coords in ([] if E3SHELL else [("T2 FRW, P = 0", T2, (t,))]) + ([] if E3SHELL else [ ("T1 Minkowski + perturbation", T1, (t, z)),
                        ("T3 static spherical weak field", T3, (x, y, z))]):
    key = name.split()[0]
    res = check_config(name, f, coords, pts[key])
    out["configs"].append(res)
    log(f"  ({time.time()-t0:.0f} s)")

# E3 by the Stueckelberg route: tau = t + perturbation, P with a normal part allowed by tau's tilt (P_m from T1)
gT1, PlT1 = adm_to_cov(T1)
giT1, sgT1 = adm_inv(T1)
tau_tilt = t + e * (t * z / 3 + z ** 2 / 5)
dtt = [sp.diff(tau_tilt, X[a]) for a in range(4)]
Qt = sp.sqrt(-sum(giT1[a, b] * dtt[a] * dtt[b] for a in range(4) for b in range(4)))
nlt = [-dtt[a] / Qt for a in range(4)]
nut = [sum(giT1[a, b] * nlt[b] for b in range(4)) for a in range(4)]
nV = sum(nut[a] * PlT1[a] for a in range(4))
Pproj = [PlT1[a] + nlt[a] * nV for a in range(4)]                 # h_m^n V_n: n.P = 0 for the tilted clock
rows_e3 = [("T1 tau = t + pert, P projected (D4)", tau_tilt, Pproj)] if E3SHELL else \
          [("T1 tau = t + pert", tau_tilt, PlT1), ("T1 tau = t", t, PlT1)]
for tname, tau_, Pl_ in rows_e3:
    fc = {"g": gT1, "gi": giT1, "sg": sgT1, "tau": tau_, "Pl": Pl_, "lam": T1["lam"]}
    elt = sp.N(el_at(L_cov, fc, "tau", None, (t, z), pts["T1"]), 50)
    e3 = E3_printed(fc, pts["T1"])
    row = {"eq": f"E3 ({tname})", "EL_tau": float(elt), "sqrtg_E3": float(e3), "ratio": float(elt / e3) if e3 != 0 else None,
           "rel_minus": float(abs(elt + e3) / (abs(e3) + 1e-40))}
    out.setdefault("E3", []).append(row)
    log(f"  {row['eq']}: EL_tau {row['EL_tau']:.6e}  d(sqrt g [n rho - lam P/Q]) {row['sqrtg_E3']:.6e}  ratio {row['ratio']}  rel(EL + printed) {row['rel_minus']:.2e}")

worst = max([r["rel"] for c in out["configs"] for r in c["rows"]] + [r["rel_minus"] for r in out.get("E3", [])])
out["worst_rel"] = worst
out["word_ADM"] = "REPRODUCED" if worst <= 1e-25 else "MISMATCH"
Jflip = max((c["J"]["J_plus_Jadm"] for c in out["configs"]), default=None)
Jsame = max((c["J"]["J_minus_Jadm"] for c in out["configs"]), default=None)
out["QX17B_row"] = {"T1_J_plus_Jadm": Jflip, "T1_J_minus_Jadm": Jsame}
out["seconds"] = round(time.time() - t0, 1)
log("WORD (ADM row):", out["word_ADM"], f"worst rel {worst:.2e}", f"({out['seconds']} s)")
json.dump(out, open("dof1_adm_E3SHELL.json" if E3SHELL else ("dof1_adm_MUTATE.json" if MUT else "dof1_adm.json"), "w"), indent=1)
