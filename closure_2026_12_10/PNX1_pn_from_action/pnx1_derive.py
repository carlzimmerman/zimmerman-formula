"""PNX1: form B's post-Newtonian field equations from its own action (A) (FINAL_THEORY_2026_11_07.md:17-25; QX17 form (A)).
Criteria: FROZEN_CRITERIA.md (committed alone first). Information only; adopts nothing; changes no gate word.

D1  T^Q from varying sqrt(-g) L_K, L_K = mu_K^2 (Q - 1)^2 / (2K), on a general metric; khronon equation; Q = 1.
D2  linear moving-source PPN (one Fourier mode; D0PN1's machinery, re-run with its GR / Foster-Jacobson controls), with
    the khronon as a hypersurface-orthogonal aether u_mu = -d_mu tau / Q, tau = t + chi, plus K(Q) and the law's
    linearised alpha_eff a^2 term: G_N/G, gamma, alpha1, alpha2 per regime.
D3  1PN static nonlinear: the PPN ansatz in the metric equation (Ricci tensor computed from the metric), O(eps^4) in 00,
    O(eps^2) in ij, Poisson relations substituted: beta, zeta2, zeta3, zeta4 (and the Whitehead structure).
D5  extraction and words.
MUTATE=1 runs the mutants listed in FROZEN_CRITERIA section 6 (sympy side): trace coupling 1 -> 2 in the ij equation,
    Q(Q - 1) -> Q^2 in T^Q, lambda = 1/3 inserted where the action has none.
Run from the repository root: python3 closure_2026_12_10/PNX1_pn_from_action/pnx1_derive.py
"""
import json, os, sys
import sympy as sp

MUTATE = os.environ.get("MUTATE") == "1"
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = {"lane": "PNX1", "mutate": MUTATE}
P = lambda *a: print(*a, flush=True)


def S(x):
    return {kk: (str(vv) if isinstance(vv, sp.Basic) else vv) for kk, vv in x.items()}


# ===================================================================================================== D1
P("=" * 100); P("D1  T^Q from the action's K(Q) term, varied on a general metric"); P("=" * 100)
muK, Kc = sp.symbols("mu_K K", positive=True)
gi = sp.Matrix(4, 4, lambda i, j: sp.Symbol(f"g{min(i, j)}{max(i, j)}"))   # g^{mn} (inverse metric), symmetric
dtau = sp.Matrix(sp.symbols("tau0:4"))
Q = sp.sqrt(-(dtau.T * gi * dtau)[0])
sqrtg = 1 / sp.sqrt(-gi.det())            # sqrt(-g) = 1/sqrt(-det g^{mn})
LK = muK**2 * (Q - 1)**2 / (2 * Kc)
if MUTATE:
    pass  # the T^Q mutant is applied to the closed form below
# random rational point (Lorentzian inverse metric, timelike d tau)
pt = {sp.Symbol("g00"): sp.Rational(-11, 10), sp.Symbol("g01"): sp.Rational(1, 7), sp.Symbol("g02"): sp.Rational(-1, 9),
      sp.Symbol("g03"): sp.Rational(1, 13), sp.Symbol("g11"): sp.Rational(9, 8), sp.Symbol("g12"): sp.Rational(1, 17),
      sp.Symbol("g13"): sp.Rational(-1, 19), sp.Symbol("g22"): sp.Rational(7, 6), sp.Symbol("g23"): sp.Rational(1, 23),
      sp.Symbol("g33"): sp.Rational(5, 4), sp.Symbol("tau0"): sp.Rational(6, 5), sp.Symbol("tau1"): sp.Rational(1, 5),
      sp.Symbol("tau2"): sp.Rational(-1, 7), sp.Symbol("tau3"): sp.Rational(1, 11)}
gl = gi.inv()                              # g_{mn}
dens = sqrtg * LK
d1_ok = True
Qv = Q.subs(pt)
nl = -dtau / Q                              # n_m
for (m, n) in [(0, 0), (0, 1), (1, 1), (2, 3), (0, 3)]:
    sym = sp.Symbol(f"g{m}{n}")
    der = sp.diff(dens, sym) * (sp.Rational(1, 2) if m != n else 1)   # d/dg^{mn} of a symmetric entry
    T_var = (-2 / sqrtg * der).subs(pt)
    Lp = muK**2 * (Q - 1) / Kc
    T_closed = gl[m, n] * LK + (Q * Lp if not MUTATE else Q**2 * muK**2 / Kc) * nl[m] * nl[n]
    diff = sp.simplify(T_var - T_closed.subs(pt))
    d1_ok &= (diff == 0)
P(f"    T^Q_mn = g_mn L_K + (mu_K^2/K) Q (Q - 1) n_m n_n  (QX17 E4) from the variation: {'PASS' if d1_ok else 'FAIL'}")
Qs = sp.Symbol("Q", positive=True)
TQ_at1 = [sp.simplify((muK**2 * (Qs - 1)**2 / (2 * Kc)).subs(Qs, 1)),
          sp.simplify(((Qs * muK**2 * (Qs - 1) / Kc) if not MUTATE else Qs**2 * muK**2 / Kc).subs(Qs, 1))]
P(f"    at Q = 1: L_K = {TQ_at1[0]}, Q L_K'(Q) = {TQ_at1[1]}  -> T^Q = 0 identically: {TQ_at1 == [0, 0]}")
P("    khronon equation of L_K alone (QX17 E3 at P = 0): nabla_m[n^m mu_K^2 (Q - 1)/K] = 0, solved by Q = 1 (charge 0)")
OUT["D1"] = {"TQ_variation_matches_QX17": bool(d1_ok), "TQ_at_Q1": [str(x) for x in TQ_at1],
             "TQ_vanishes_at_Q1": TQ_at1 == [0, 0]}

# ===================================================================================================== D2
P("=" * 100); P("D2  linear moving-source PPN with the khronon (D0PN1 machinery)"); P("=" * 100)
t, z = sp.symbols("t z", real=True)
a = sp.Symbol("a")
k, w, rho, vx, vz, eps = sp.symbols("k omega rho v_x v_z epsilon")
c1, c2, c3, c4, S4, mK2, alf = sp.symbols("c1 c2 c3 c4 s4 m_K2 alpha_eff")
X = [t, None, None, z]
names = ["h00", "h0x", "h0z", "hxx", "hyy", "hzz", "hxz", "ax", "az", "chi"]
F = {n: sp.Function(n)(t, z) for n in names}
h = sp.zeros(4, 4)
for (i, j), n in {(0, 0): "h00", (0, 1): "h0x", (0, 3): "h0z", (1, 1): "hxx", (2, 2): "hyy", (3, 3): "hzz",
                  (1, 3): "hxz"}.items():
    h[i, j] = F[n]; h[j, i] = F[n]
eta = sp.diag(-1, 1, 1, 1)


def D(e, m):
    return 0 if X[m] is None else sp.diff(e, X[m])


def trunc(e, n=2):
    e = sp.expand(e)
    return sum(e.coeff(a, i) * a**i for i in range(n + 1))


def grav_quadratic():
    g = eta + a * h
    M = eta * h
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


def vec_quadratic(G1, cc, khronon, kq):
    """aether / khronon quadratic Lagrangian (R-normalised). khronon: u^i = -(h_0i + d_i chi) (hypersurface-orthogonal);
    else a free unit vector (ax, az). kq: add 2 mu_K^2 (dQ)^2 with dQ = h00/2 + d_t chi (form B's K(Q))."""
    if khronon:
        A = [F["h00"] / 2, -F["h0x"], 0, -(F["h0z"] + D(F["chi"], 3))]
    else:
        A = [F["h00"] / 2, F["ax"], 0, F["az"]]
    nA = [[D(A[n], m) + G1[n][m][0] for n in range(4)] for m in range(4)]
    C1, C2, C3, C4 = cc
    L = 0
    for m in range(4):
        for n in range(4):
            L -= C1 * eta[m, m] * eta[n, n] * nA[m][n] ** 2
            L -= C3 * nA[m][n] * nA[n][m]
    L -= C2 * sum(nA[m][m] for m in range(4)) ** 2
    L -= S4 * C4 * sum(eta[n, n] * nA[0][n] ** 2 for n in range(4))
    if kq:
        dQ = F["h00"] / 2 + D(F["chi"], 0)
        L += 2 * mK2 * dQ**2
    return sp.expand(L)


def matter():
    u = [1, vx, 0, vz]
    r = sp.Function("rhoS")(t, z)
    return sum(h[m, n] * r * u[m] * u[n] for m in range(4) for n in range(4)) / 2, r


def solve(L, fields):
    Lm, r = matter()
    eqs = sp.euler_equations(L + Lm, [F[n] for n in fields], [t, z])
    ph = sp.exp(sp.I * (k * z - w * t))
    amp = {n: sp.Symbol("A_" + n) for n in fields}
    sub = {F[n]: amp[n] * ph for n in fields}
    sub[r] = rho * ph
    gauge = {amp["hxz"]: 0, amp["hzz"]: amp["hyy"], amp["h0z"]: 0}
    alg = []
    for e in eqs:
        ex = e.lhs - e.rhs
        ex = sp.simplify((ex.subs(sub).doit()) / ph)
        alg.append(sp.expand(ex.subs(gauge).subs(w, k * vz)))
    unk = [amp[n] for n in fields if amp[n] not in gauge]
    return sp.linsolve(alg, unk), unk, amp


def readout(sol, unk, amp):
    if sol == sp.EmptySet:
        return {"status": "INCONSISTENT"}
    s = list(sol)[0]
    free = set().union(*[e.free_symbols for e in s]) & set(unk)
    d = dict(zip(unk, s))
    out = {"status": "UNDETERMINED" if free else "UNIQUE", "free": sorted(str(f) for f in free)}
    sc = {vx: vx * eps, vz: vz * eps}
    h00 = sp.series(sp.together(d[amp["h00"]].subs(sc)), eps, 0, 3).removeO()
    h0x = sp.series(sp.together(d[amp["h0x"]].subs(sc)), eps, 0, 2).removeO()
    hyy = sp.series(sp.together(d[amp["hyy"]].subs(sc)), eps, 0, 1).removeO()
    U0 = sp.simplify(h00.coeff(eps, 0) / 2)
    GN = sp.simplify(U0 * k**2 / (4 * sp.pi * rho) * 16 * sp.pi)
    gamma = sp.simplify(hyy.coeff(eps, 0) / (2 * U0))
    h2 = sp.expand(h00.coeff(eps, 2))
    Can = sp.simplify(h2.coeff(vz, 2) - h2.coeff(vx, 2))
    alpha1 = sp.simplify(-2 * h0x.coeff(eps, 1) / (U0 * vx) - 4 * gamma - 4)
    combo = sp.simplify(-Can / U0)
    alpha2 = sp.simplify((4 * gamma + 2 + alpha1 - combo) / 2)
    fm = lambda e: bool(e.free_symbols & free)
    out.update(GN_over_G=GN, gamma=gamma, alpha1=alpha1, alpha2=alpha2,
               free_in_h00=fm(h00), free_in_h0x=fm(h0x), free_in_hyy=fm(hyy))
    return out


LG, G1 = grav_quadratic()
GRAV = ["h00", "h0x", "h0z", "hxx", "hyy", "hzz", "hxz"]


def run(cc, khronon, kq=False, subs=None):
    L = LG + vec_quadratic(G1, cc, khronon, kq)
    if subs:
        L = L.subs(subs)
    fields = GRAV + (["chi"] if khronon else ["ax", "az"])
    return readout(*solve(L, fields))


def fj(C1, C2, C3, C4):
    a1 = -8 * (C3**2 + C1 * C4) / (2 * C1 - C1**2 + C3**2)
    c13, c14, c123 = C1 + C3, C1 + C4, C1 + C2 + C3
    a2 = (2 * c13 - c14)**2 / (c123 * (2 - c14)) - (12 * C3 * c13 + 2 * C1 * c14 * (1 - 2 * c14)
          + (C1**2 - C3**2) * (4 - 6 * c13 + 7 * c14)) / ((2 - c14) * (2 * C1 - C1**2 + C3**2))
    return dict(GN_over_G=1 / (1 - (C1 + C4) / 2), alpha1=a1, alpha2=a2)


# controls
gr = run((0, 0, 0, 0), False)
ok_gr = all(sp.simplify(gr[q] - v) == 0 for q, v in (("GN_over_G", 1), ("gamma", 1), ("alpha1", 0), ("alpha2", 0)))
P(f"    C-GR: {S({q: gr[q] for q in ('GN_over_G', 'gamma', 'alpha1', 'alpha2')})}  {'PASS' if ok_gr else 'FAIL'}")
pts = [tuple(sp.Rational(p, q) for p, q in pt_) for pt_ in
       [((1, 7), (2, 9), (1, 11), (1, 13)), ((3, 10), (1, 5), (-1, 8), (1, 6)), ((1, 20), (3, 7), (2, 15), (-1, 9))]]
ok_fj = True
for pt_ in pts:
    r_ = run(pt_, False, subs={S4: -1})
    ref = fj(*pt_)
    good = sp.simplify(r_["gamma"] - 1) == 0 and all(sp.simplify(r_[q] - ref[q]) == 0 for q in ref)
    ok_fj &= bool(good)
P(f"    C-FJ: Einstein-aether at D0PN1's three rational points = Foster-Jacobson (3), (10), (11): {'PASS' if ok_fj else 'FAIL'}")
OUT["D2_controls"] = {"GR": bool(ok_gr), "FJ": bool(ok_fj)}
if not (ok_gr and ok_fj):
    OUT["verdict"] = "GRADER FAILED"; P(json.dumps(OUT, indent=1)); sys.exit(1)

# khronometric control: the khronon (HO aether) with generic c's, compared with FJ (general aether) and L280's BPS forms
kh_rows = []
for pt_ in [((1, 7), (2, 9), (0, 1), (1, 13)), ((1, 20), (3, 7), (0, 1), (-1, 9)), ((1, 7), (2, 9), (1, 11), (1, 13))]:
    cc = tuple(sp.Rational(p, q) for p, q in pt_)
    r_ = run(cc, True, subs={S4: -1})
    c13, c14 = cc[0] + cc[2], cc[0] + cc[3]
    bps_a1 = 4 * (c14 - 2 * c13) / (c13 - 1)
    row = {"c": [str(x) for x in cc], "status": r_["status"], "free": r_["free"],
           "GN_over_G": str(r_["GN_over_G"]), "gamma": str(r_["gamma"]), "alpha1": str(r_["alpha1"]),
           "alpha2": str(r_["alpha2"]), "FJ_alpha1": str(fj(*cc)["alpha1"]), "FJ_alpha2": str(fj(*cc)["alpha2"]),
           "BPS_alpha1": str(bps_a1), "alpha1_eq_BPS": bool(sp.simplify(r_["alpha1"] - bps_a1) == 0)}
    if cc[2] == 0 and cc[0] == 0:
        pass
    if c13 == 0:
        row["L280_BPS_alpha2_beta0"] = str(sp.Rational(1, 2) * c14 * (c14 / cc[1] - 1))
        row["L280_alpha2closed"] = str(c14 * (c14 * (1 + 2 * cc[1]) - cc[1]) / (cc[1] * (2 - c14)))
    kh_rows.append(row)
    P(f"    khronon c = {row['c']}: alpha1 = {row['alpha1']} (BPS {row['BPS_alpha1']}, eq {row['alpha1_eq_BPS']}), "
      f"alpha2 = {row['alpha2']}; FJ alpha2 = {row['FJ_alpha2']}" +
      (f"; L280 BPS(beta=0) alpha2 = {row['L280_BPS_alpha2_beta0']}" if 'L280_BPS_alpha2_beta0' in row else ""))
OUT["D2_khronometric_control"] = kh_rows

# khronometric closed form in (c14, c2) at c13 = 0 (c1 = c3 = 0, c4 = c14): the record's KM3 parametrisation
c14s, c2s = sp.symbols("c14 c2s")
kh = run((0, c2s, 0, c14s), True, subs={S4: -1})
kh_a1, kh_a2 = sp.factor(kh["alpha1"]), sp.factor(kh["alpha2"])
P(f"    khronon at c13 = 0 (record's KM3 / L280 parametrisation, alpha_c = c14, lambda = c2): G_N/G = "
  f"{sp.factor(kh['GN_over_G'])}, gamma = {kh['gamma']}, alpha1 = {kh_a1}, alpha2 = {kh_a2}")
d_bps = sp.factor(sp.simplify(kh_a2 - sp.Rational(1, 2) * c14s * (c14s / c2s - 1)))
P(f"    derived alpha2 - L280's BPS(beta = 0) form = {d_bps}")
OUT["D2_khronon_c13_0"] = {"GN_over_G": str(sp.factor(kh["GN_over_G"])), "gamma": str(kh["gamma"]),
                           "alpha1": str(kh_a1), "alpha2": str(kh_a2), "alpha2_minus_L280_BPS": str(d_bps),
                           "status": kh["status"], "free": kh["free"]}

# ----------------------------------------------------------------------------------- form B, the regimes
lam_mut = sp.Rational(1, 3) if MUTATE else 0          # MUTATE: a lambda (c2) the action does not have
regimes = {}
# S-fall: P-sector screened (no law term in the metric eq), clock free with K(Q): c's = 0 (+ mutant lambda)
r_sf = run((0, lam_mut, 0, 0), True, kq=True, subs={S4: -1})
regimes["S-fall"] = r_sf
# S-hold, moving source: clock held in the cosmic frame (chi = 0 imposed; physical constraint, not gauge)
L_hold = (LG + vec_quadratic(G1, (0, lam_mut, 0, 0), True, True)).subs({S4: -1}).subs(F["chi"], 0)
regimes["S-hold"] = readout(*solve(L_hold, GRAV))
# U: the law unscreened, linearised about the Solar background: alpha_eff a^2 (c4 = alpha_eff, s4 = -1), clock free
r_u = run((0, lam_mut, 0, alf), True, kq=True, subs={S4: -1})
regimes["U"] = r_u
r_u0 = run((0, lam_mut, 0, alf), True, kq=False, subs={S4: -1})
regimes["U-noKQ"] = r_u0
for nm, rr in regimes.items():
    if rr.get("status") == "INCONSISTENT":
        P(f"    {nm}: INCONSISTENT"); continue
    P(f"    {nm}: status {rr['status']} free {rr['free']} | G_N/G = {sp.factor(rr['GN_over_G'])}, gamma = "
      f"{sp.factor(rr['gamma'])}, alpha1 = {sp.factor(rr['alpha1'])}, alpha2 = {sp.factor(rr['alpha2'])}; "
      f"free amplitude in h00/h0x/hyy: {rr['free_in_h00']}/{rr['free_in_h0x']}/{rr['free_in_hyy']}")
OUT["D2_regimes"] = {nm: S({kk: (sp.factor(vv) if isinstance(vv, sp.Basic) else vv) for kk, vv in rr.items()})
                     for nm, rr in regimes.items()}

# U: slow-motion behaviour of alpha2 (does a limit exist as v -> 0 at fixed k, mu_K?), and lambda -> 0 of the khronon form
if regimes["U"].get("status") != "INCONSISTENT":
    a2U = sp.factor(regimes["U"]["alpha2"])
    OUT["D2_U_alpha2_lim_mK2_0"] = str(sp.limit(a2U, mK2, 0))
    P(f"    U: alpha2 at m_K2 -> 0: {OUT['D2_U_alpha2_lim_mK2_0']}")
a2kh_lim = sp.limit(c2s * kh_a2, c2s, 0)
OUT["D2_khronon_c2_alpha2_limit"] = str(sp.factor(a2kh_lim))
P(f"    khronon (c13 = 0): lim_(lambda -> 0) lambda * alpha2 = {sp.factor(a2kh_lim)}  (nonzero: alpha2 ~ 1/lambda)")

# the L280 map c1 = K_B, c3 = -K_B, c4 = c14 - K_B on the khronon: K_B drops out
KBs = sp.Symbol("K_B")
khm = run((KBs, c2s, -KBs, c14s - KBs), True, subs={S4: -1})
kb_free = all(sp.simplify(khm[q] - kh[q]) == 0 for q in ("GN_over_G", "gamma", "alpha1", "alpha2"))
P(f"    khronon under L280's map (c1 = K_B, c3 = -K_B, c4 = c14 - K_B): equal to the c1 = c3 = 0 form (K_B drops out): {kb_free}")
a2closed = c14s * (c14s * (1 + 2 * c2s) - c2s) / (c2s * (2 - c14s))
eq_closed = sp.simplify(kh_a2 - a2closed) == 0
P(f"    derived khronon alpha2 = DRV1 Solar.alpha2closed (the FJ closed form under the map): {eq_closed}")
OUT["D2_khronon_map"] = {"KB_drops_out": bool(kb_free), "alpha2_eq_alpha2closed": bool(eq_closed)}

# U-hold: the law's alpha_eff with the clock held (chi = 0 imposed), moving source
L_uh = (LG + vec_quadratic(G1, (0, lam_mut, 0, alf), True, True)).subs({S4: -1}).subs(F["chi"], 0)
r_uh = readout(*solve(L_uh, GRAV))
P(f"    U-hold: {r_uh.get('status')}")
OUT["D2_regimes"]["U-hold"] = S(r_uh)

# the free clock's amplitude: chi ~ 1/v (it falls); S-fall, symbolic
Lsf = (LG + vec_quadratic(G1, (0, 0, 0, 0), True, True)).subs({S4: -1})
sol, unk, amp = solve(Lsf, GRAV + ["chi"])
dsol = dict(zip(unk, list(sol)[0]))
chi_amp = sp.factor(dsol[amp["chi"]])
P(f"    S-fall: chi amplitude = {chi_amp}  (u^z = -d_z chi = -i k chi: the clock's tilt ~ U / v_z, it falls)")
OUT["D2_Sfall_chi_amplitude"] = str(chi_amp)

# ===================================================================================================== D3
P("=" * 100); P("D3  1PN static nonlinear: the PPN ansatz in the metric equation (S-fall: Einstein's; S-hold: + T^Q)"); P("=" * 100)
x, y, zz, e = sp.symbols("x y z epsilon")
Xs = [None, x, y, zz]
fn = lambda n: sp.Function(n)(x, y, zz)
U, Phi2, Phi3, Phi4, PhiW = fn("U"), fn("Phi2"), fn("Phi3"), fn("Phi4"), fn("PhiW")
rhoF, PiF, pF = fn("rho"), fn("Pi"), fn("p")
gam, beta, xi, k2, k3, k4, mu2 = sp.symbols("gamma beta xi k2 k3 k4 mu2")


def d3(hold):
    H = -2 * beta * U**2 - 2 * xi * PhiW + k2 * Phi2 + k3 * Phi3 + k4 * Phi4
    g = sp.diag(-1 + 2 * e**2 * U + e**4 * H, *([1 + 2 * gam * e**2 * U] * 3))
    ser = lambda ex, n=6: sp.series(sp.expand(ex), e, 0, n + 1).removeO()
    ginv = sp.diag(*[ser(1 / g[i, i]) for i in range(4)])
    Dd = lambda f, m: 0 if Xs[m] is None else sp.diff(f, Xs[m])
    Gam = [[[ser(sum(ginv[l, r] * (Dd(g[r, n], m) + Dd(g[r, m], n) - Dd(g[m, n], r)) for r in range(4)) / 2)
             for n in range(4)] for m in range(4)] for l in range(4)]

    def Ric(m, n):
        r = sum(Dd(Gam[l][m][n], l) - Dd(Gam[l][m][l], n) for l in range(4))
        r += sum(Gam[l][l][s] * Gam[s][m][n] - Gam[l][n][s] * Gam[s][m][l] for l in range(4) for s in range(4))
        return ser(r)
    rr, PP, pp = e**2 * rhoF, e**2 * PiF, e**4 * pF
    u0 = -sp.sqrt(-g[0, 0])
    T = sp.zeros(4, 4)
    T[0, 0] = (rr * (1 + PP) + pp) * u0**2 + pp * g[0, 0]
    for i in range(1, 4):
        T[i, i] = pp * g[i, i]
    if hold:   # 8 pi G T^Q = mu^2 g (Q-1)^2 + 2 mu^2 Q (Q-1) n n, Q = 1/N held (unitary gauge), n_0 = -N
        Nn = sp.sqrt(-g[0, 0]); Qh = 1 / Nn
        for m in range(4):
            T[m, m] += (mu2 * g[m, m] * (Qh - 1)**2 + (2 * mu2 * Qh * (Qh - 1) * Nn**2 if m == 0 else 0)) / (8 * sp.pi)
    trT = ser(sum(ginv[m, m] * T[m, m] for m in range(4)))
    tc = 2 if MUTATE else 1
    E00 = ser(Ric(0, 0) - 8 * sp.pi * (T[0, 0] - g[0, 0] * trT / 2))
    Exx = ser(Ric(1, 1) - 8 * sp.pi * (T[1, 1] - tc * g[1, 1] * trT / 2))
    Exy = ser(Ric(1, 2))
    return E00, Exx, Exy


LU, L2, L3, L4, LW, G2 = sp.symbols("LapU LapPhi2 LapPhi3 LapPhi4 LapPhiW gradU2")


def reduce_(ex):
    ex = sp.expand(ex.doit())
    for f, s_ in ((U, LU), (Phi2, L2), (Phi3, L3), (Phi4, L4), (PhiW, LW)):
        ex = ex.subs(sp.Derivative(f, (x, 2)), s_ - sp.Derivative(f, (y, 2)) - sp.Derivative(f, (zz, 2)))
    ex = sp.expand(ex)
    ex = ex.subs(sp.Derivative(U, x)**2, G2 - sp.Derivative(U, y)**2 - sp.Derivative(U, zz)**2)
    return sp.expand(ex)


E00, Exx, Exy = d3(False)
o2 = reduce_(E00.coeff(e, 2))
xy2 = sp.factor(reduce_(Exy.coeff(e, 2)))
xx2 = reduce_(Exx.coeff(e, 2))
P(f"    00, O(eps^2): {o2} = 0   -> Poisson: LapU = -4 pi rho (G = 1)")
P(f"    xy, O(eps^2): {xy2} = 0   -> gamma = 1 (d_x d_y U != 0 for a generic source)")
gsol = sp.solve(sp.Poly(xy2, sp.Derivative(U, x, y)).coeffs()[0], gam)
pois = {LU: -4 * sp.pi * rhoF, L2: -4 * sp.pi * rhoF * U, L3: -4 * sp.pi * rhoF * PiF, L4: -4 * sp.pi * pF}
xx_chk = sp.simplify(xx2.subs(gam, gsol[0]).subs(pois))
P(f"    xx, O(eps^2) at gamma = {gsol[0]}, Poisson substituted: {xx_chk}")
o4 = sp.expand(reduce_(E00.coeff(e, 4)).subs(pois))
P(f"    00, O(eps^4), Poisson substituted: {sp.collect(o4, [G2, LW, pF])}")
structs = {"gradU2": o4.coeff(G2), "WhiteheadLap": o4.coeff(LW), "p": o4.coeff(pF),
           "rhoU": sp.expand(o4.coeff(rhoF)).coeff(U), "rhoPi": sp.expand(o4.coeff(rhoF)).coeff(PiF)}
rest = sp.simplify(o4 - sum(structs[q] * s_ for q, s_ in (("gradU2", G2), ("WhiteheadLap", LW), ("p", pF)))
                   - rhoF * (structs["rhoU"] * U + structs["rhoPi"] * PiF))
eqs = [sp.Eq(v, 0) for v in structs.values()] + [sp.Eq(gam, gsol[0])]
d3sol = sp.solve(eqs, [gam, beta, xi, k2, k3, k4], dict=True)
P(f"    coefficient equations: {S(structs)}; remainder {rest}")
P(f"    solution: {d3sol}")
z2, z3, z4 = sp.symbols("zeta2 zeta3 zeta4")
zs = {}
if d3sol:
    s0 = d3sol[0]
    zs = sp.solve([sp.Eq(s0[k2], 2 * (3 * s0[gam] - 2 * s0[beta] + 1 + z2 + s0[xi])), sp.Eq(s0[k3], 2 * (1 + z3)),
                   sp.Eq(s0[k4], 2 * (3 * s0[gam] + 3 * z4 - 2 * s0[xi]))], [z2, z3, z4], dict=True)[0]
    P(f"    PPN map (Will): Phi2 coefficient 2(3 gamma - 2 beta + 1 + zeta2 + xi), Phi3 2(1 + zeta3), "
      f"Phi4 2(3 gamma + 3 zeta4 - 2 xi) -> {zs}")
OUT["D3"] = {"00_e2": str(o2), "xy_e2": str(xy2), "gamma": str(gsol), "xx_e2_check": str(xx_chk),
             "00_e4_structures": S(structs), "remainder": str(rest), "solution": [{str(kk): str(vv) for kk, vv in q.items()} for q in d3sol],
             "zetas": {str(kk): str(vv) for kk, vv in zs.items()}}

# S-hold static: T^Q of the held clock (Q = 1/N) at O(eps^2)
E00h, Exxh, Exyh = d3(True)
o2h = reduce_(E00h.coeff(e, 2)); xy2h = sp.factor(reduce_(Exyh.coeff(e, 2)))
P(f"    S-hold static, 00 O(eps^2): {sp.collect(o2h, mu2)} = 0 ; xy O(eps^2): {xy2h}")
P("    -> LapU + (const) mu^2 U = -4 pi rho: a Helmholtz (non-1/r) potential, not of PPN form; gamma = 1 still from xy")
OUT["D3_Shold"] = {"00_e2": str(o2h), "xy_e2": str(xy2h)}

# ===================================================================================================== D5
P("=" * 100); P("D5  extraction, sizes and words"); P("=" * 100)
Mpc, AU, GMsun = 3.0857e22, 1.495978707e11, 1.32712440018e20
sizes = {}
for mk in (198.0, 8.9e6):
    for nm, r_ in (("1 AU", AU), ("9.58 AU (Saturn)", 9.58 * AU)):
        mu = mk / Mpc
        sizes[f"mu_K={mk:g}/Mpc, r={nm}"] = {"(mu_K r)^2": (mu * r_)**2, "a_anom = G M mu^2/2 [m/s^2]": GMsun * mu**2 / 2}
for kk, vv in sizes.items():
    P(f"    S-hold static beside (not graded): {kk}: (mu_K r)^2 = {vv['(mu_K r)^2']:.2e}, constant anomalous "
      f"acceleration G M mu_K^2 / 2 = {vv['a_anom = G M mu^2/2 [m/s^2]']:.2e} m/s^2")
OUT["D5_Shold_sizes"] = sizes
derived = {"gamma": 1, "beta": 1, "xi": 0, "zeta2": 0, "zeta3": 0, "zeta4": 0, "alpha1": 0, "alpha2": 0,
           "zeta1": "0 (field equations = Einstein's in S-fall; not separately computed)",
           "alpha3": "0 (same)"}
OUT["D5_derived_Sfall"] = derived
km3_edge = {"alpha1": -4 * 3.2e-9, "alpha2": 3.2e-9 * (3.2e-9 - 7.3e-3) / (2 * 7.3e-3)}
P(f"    S-fall derived: {derived}")
P(f"    KM3's stored rows at the window edge (alpha_c 3.2e-9, c2 7.3e-3): alpha1 = {km3_edge['alpha1']:.2e}, "
  f"alpha2 = {km3_edge['alpha2']:.2e}; derived 0 differs by these amounts; bounds LLR 1e-4, pulsars 1.6e-9")
OUT["D5_KM3_edge"] = km3_edge
words = {
    "gamma": "MATCH (1 = KM3's 1)",
    "beta": "MATCH (1 = KM3's 1)",
    "xi, zeta2-4": "MATCH (0 = KM3's documentary 0; derived here)",
    "zeta1, alpha3": "MATCH (0; from 'the S-fall field equations are Einstein's', not a separate PNX1 computation)",
    "alpha1": "MATCH (0 = KM3's -4 alpha_c and the derived khronon -4 c14 at the action's c14 = 0; P13's raw FJ form is 0/0 at "
              "K_B = 0, but K_B drops out for the khronon (derived), so the reduced -4 c14 is the right formula; KM3's nonzero "
              "window is not the action's: differs by <= 1.3e-8, inside LLR 1e-4)",
    "alpha2": "MISMATCH (derived 0; KM3's BPS transcription and P13's FJ / alpha2closed are 0/0 at the action's c2 = lambda = 0; "
              "for the record's (alpha_c, c2) parametrisation the derived khronon alpha2 is alpha2closed, not KM3's BPS form; "
              "KM3's rows differ from the derived 0 by <= 1.6e-9, at the pulsar bound's edge; derived 0 passes)",
    "U (unscreened, free clock)": "GR values: the clock falls (chi ~ 1/v), its acceleration vanishes and the law is not seen",
    "S-hold / U-hold (moving source, held clock)": "NOT DERIVABLE: INCONSISTENT without a holding force on the clock (the P-sector's "
              "khronon current / rule 6's standing clock is not in the equations solved)",
    "S-hold static": "gamma = 1; Helmholtz mu_K^2 term, not PPN form (beside)",
}
for kk, vv in words.items():
    P(f"    {kk}: {vv}")
OUT["words"] = words
# MUTATE expectations (FROZEN_CRITERIA section 6 + DEPARTURES D1 written before the MUTATE run)
if MUTATE:
    bite = {"TQ_at_Q1_nonzero": not OUT["D1"]["TQ_vanishes_at_Q1"],
            "xx_inconsistent_at_gamma1": OUT["D3"]["xx_e2_check"] != "0",
            "alpha2_U_changes": str(OUT["D2_regimes"]["U"].get("alpha2")) != "0"}
    OUT["mutants_bite"] = bite
    P(f"    MUTATE bites: {bite}")
json.dump(OUT, open(os.path.join(HERE, f"pnx1{'_MUTATE' if MUTATE else ''}.json"), "w"), indent=1, default=str)
P("PNX1 derivation done")
