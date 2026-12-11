"""HCK1 derivation: DRV1's candidate P18 (held clock) in form B's action (A), screened sector (P-sector off by P14).
Criteria: FROZEN_CRITERIA.md (committed alone first). Information only; adopts nothing; changes no gate word.

D1  literal P18, moving source: clock foliation pinned to PPN time (chi = 0 in PPN gauge), khronon equation replaced by
    the holding force, all metric equations kept. Status for symbolic m_K2 and at m_K2 = 0; the obstruction (left null
    vector of the linear system applied to the source) and the khronon equation on the held configuration.
D2  completion H: a holding agent at rest in the cosmic frame with stress T^H_00 = sigma only (variant H2: plus
    T^H_0i = j_i); status, sigma / rho, G_N/G, gamma, alpha1, alpha2 and their series in m_K2 / k^2.
D3  static point mass (Helmholtz, held clock): delta g, rho_eff, M_eff (symbolic; numbers in hck1_grade.py).

The linear moving-source machinery (grav_quadratic, vec_quadratic, matter, solve, readout, fj) is copied from PNX1
(closure_2026_12_10/PNX1_pn_from_action/pnx1_derive.py, D2), unchanged except that `solve` takes extra unknown source
amplitudes and a gauge dict; its controls are re-run first (criteria K1).
MUTATE=1: (S2) the completion removed must return INCONSISTENT; (S1, static sign) is in hck1_grade.py.
Run from the repository root: /usr/bin/python3 closure_2026_12_10/HCK1_held_clock_p18/hck1_derive.py
"""
import json, os, sys
import sympy as sp

MUTATE = os.environ.get("MUTATE") == "1"
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = {"lane": "HCK1", "mutate": MUTATE}
P = lambda *a: print(*a, flush=True)
S = lambda x: {kk: (str(vv) if isinstance(vv, sp.Basic) else vv) for kk, vv in x.items()}

# ------------------------------------------------------------------ PNX1 D2 machinery (copied)
t, z = sp.symbols("t z", real=True)
a = sp.Symbol("a")
k, w, rho, vx, vz, eps = sp.symbols("k omega rho v_x v_z epsilon")
S4, mK2 = sp.symbols("s4 m_K2")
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


rS = sp.Function("rhoS")(t, z)
sigF, jxF, jzF = sp.Function("sigH")(t, z), sp.Function("jxH")(t, z), sp.Function("jzH")(t, z)


def matter():
    u = [1, vx, 0, vz]
    return sum(h[m, n] * rS * u[m] * u[n] for m in range(4) for n in range(4)) / 2


def holding(variant):
    """holding agent at rest in the cosmic frame: source term (1/2) h_mn T^H^mn. H: T^H_00 = sigma; H2: + T^H_0i = j_i."""
    if variant is None:
        return 0, []
    L = h[0, 0] * sigF / 2
    src = [("sigH", sigF)]
    if variant == "H2":
        L += h[0, 1] * jxF + h[0, 3] * jzF
        src += [("jxH", jxF), ("jzH", jzF)]
    return L, src


PPN_GAUGE = ("hxz", "hzz=hyy", "h0z")


def solve(L, fields, variant=None, gauge=PPN_GAUGE, return_system=False):
    Lm = matter()
    LH, src = holding(variant)
    eqs = sp.euler_equations(L + Lm + LH, [F[n] for n in fields], [t, z])
    ph = sp.exp(sp.I * (k * z - w * t))
    amp = {n: sp.Symbol("A_" + n) for n in fields}
    for nm, _ in src:
        amp[nm] = sp.Symbol("A_" + nm)
    sub = {F[n]: amp[n] * ph for n in fields}
    for nm, f in src:
        sub[f] = amp[nm] * ph
    sub[rS] = rho * ph
    gd = {}
    if "hxz" in gauge: gd[amp["hxz"]] = 0
    if "hzz=hyy" in gauge: gd[amp["hzz"]] = amp["hyy"]
    if "h0z" in gauge: gd[amp["h0z"]] = 0
    alg = []
    for e in eqs:
        ex = e.lhs - e.rhs
        ex = sp.simplify((ex.subs(sub).doit()) / ph)
        alg.append(sp.expand(ex.subs(gd).subs(w, k * vz)))
    unk = [amp[n] for n in fields if amp[n] not in gd] + [amp[nm] for nm, _ in src]
    if return_system:
        return alg, unk, amp
    return sp.linsolve(alg, unk), unk, amp


def readout(sol, unk, amp):
    if sol == sp.EmptySet:
        return {"status": "INCONSISTENT"}
    s = list(sol)[0]
    free = set().union(*[e.free_symbols for e in s]) & set(unk)
    d = dict(zip(unk, s))
    out = {"status": "UNDETERMINED" if free else "UNIQUE", "free": sorted(str(f) for f in free), "_d": d}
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
    out.update(GN_over_G=GN, gamma=gamma, alpha1=alpha1, alpha2=alpha2)
    return out


def fj(C1, C2, C3, C4):
    a1 = -8 * (C3**2 + C1 * C4) / (2 * C1 - C1**2 + C3**2)
    c13, c14, c123 = C1 + C3, C1 + C4, C1 + C2 + C3
    a2 = (2 * c13 - c14)**2 / (c123 * (2 - c14)) - (12 * C3 * c13 + 2 * C1 * c14 * (1 - 2 * c14)
          + (C1**2 - C3**2) * (4 - 6 * c13 + 7 * c14)) / ((2 - c14) * (2 * C1 - C1**2 + C3**2))
    return dict(GN_over_G=1 / (1 - (C1 + C4) / 2), alpha1=a1, alpha2=a2)


GRAV = ["h00", "h0x", "h0z", "hxx", "hyy", "hzz", "hxz"]
LG, G1 = grav_quadratic()


def run(cc, khronon, kq=False, subs=None):
    L = LG + vec_quadratic(G1, cc, khronon, kq)
    if subs:
        L = L.subs(subs)
    return readout(*solve(L, GRAV + (["chi"] if khronon else ["ax", "az"])))


# ================================================================== K1 controls
P("=" * 100); P("K1  PNX1 D2 controls in HCK1's copy"); P("=" * 100)
gr = run((0, 0, 0, 0), False)
ok_gr = all(sp.simplify(gr[q] - v) == 0 for q, v in (("GN_over_G", 1), ("gamma", 1), ("alpha1", 0), ("alpha2", 0)))
pts = [tuple(sp.Rational(p, q) for p, q in pt_) for pt_ in
       [((1, 7), (2, 9), (1, 11), (1, 13)), ((3, 10), (1, 5), (-1, 8), (1, 6)), ((1, 20), (3, 7), (2, 15), (-1, 9))]]
ok_fj = True
for pt_ in pts:
    r_ = run(pt_, False, subs={S4: -1})
    ref = fj(*pt_)
    ok_fj &= bool(sp.simplify(r_["gamma"] - 1) == 0 and all(sp.simplify(r_[q] - ref[q]) == 0 for q in ref))
L_heldlit = (LG + vec_quadratic(G1, (0, 0, 0, 0), True, True)).subs({S4: -1}).subs(F["chi"], 0)
r_lit = readout(*solve(L_heldlit, GRAV))
ok_pnx1 = r_lit["status"] == "INCONSISTENT"
P(f"    C-GR {'PASS' if ok_gr else 'FAIL'}; C-FJ (3 points) {'PASS' if ok_fj else 'FAIL'}; PNX1 S-hold INCONSISTENT "
  f"reproduced: {'PASS' if ok_pnx1 else 'FAIL'}")
# S-fall (clock free) as PNX1: GR
r_sf = run((0, 0, 0, 0), True, kq=True, subs={S4: -1})
ok_sf = all(sp.simplify(r_sf[q] - v) == 0 for q, v in (("GN_over_G", 1), ("gamma", 1), ("alpha1", 0), ("alpha2", 0)))
P(f"    S-fall (free clock, K(Q) kept): GR {'PASS' if ok_sf else 'FAIL'}")
OUT["K1"] = {"GR": bool(ok_gr), "FJ": bool(ok_fj), "PNX1_Shold_inconsistent": bool(ok_pnx1), "Sfall_GR": bool(ok_sf)}
if not (ok_gr and ok_fj and ok_pnx1 and ok_sf):
    OUT["verdict"] = "GRADER FAILED"; json.dump(OUT, open(os.path.join(HERE, "hck1_derive_FAILED.json"), "w"), indent=1)
    sys.exit(1)

# ================================================================== D1 literal P18
P("=" * 100); P("D1  literal P18: clock foliation = PPN time (chi = 0, PPN gauge), khronon eq. replaced by the holding force"); P("=" * 100)
r0 = readout(*solve(L_heldlit.subs(mK2, 0), GRAV))
P(f"    m_K2 = 0: status {r0['status']} | G_N/G = {r0.get('GN_over_G')}, gamma = {r0.get('gamma')}, alpha1 = "
  f"{r0.get('alpha1')}, alpha2 = {r0.get('alpha2')}")
P(f"    m_K2 symbolic: {r_lit['status']}")
# obstruction: A x = b; left null vector y (y A = 0); y . b != 0 is the inconsistency
alg, unk, amp = solve(L_heldlit, GRAV, return_system=True)
Am, bm = sp.linear_eq_to_matrix(alg, unk)
ln = (Am.T).nullspace()
obstr = []
for y in ln:
    yb = sp.factor(sp.simplify((y.T * bm)[0]))
    obstr.append(yb)
P(f"    left null space of the held system: dim {len(ln)}; obstruction y.b = {obstr}")
# the khronon equation on the held configuration (chi = 0), with the metric of GR (the m_K2 -> 0 solution)
Lfull = (LG + vec_quadratic(G1, (0, 0, 0, 0), True, True)).subs({S4: -1})
eq_chi = sp.euler_equations(Lfull, [F["chi"]], [t, z])[0]
ph = sp.exp(sp.I * (k * z - w * t))
Echi = sp.simplify((eq_chi.lhs - eq_chi.rhs).subs({F[n]: sp.Symbol("A_" + n) * ph for n in GRAV + ["chi"]}).doit() / ph)
Echi_held = sp.factor(sp.expand(Echi.subs(sp.Symbol("A_chi"), 0).subs(w, k * vz)))
P(f"    khronon equation E_chi at chi = 0: {Echi_held}  (holding force density f_H = -E_chi)")
gr_h00 = r0["_d"][amp["h00"]]
f_size = sp.factor(sp.simplify(Echi_held.subs(sp.Symbol("A_h00"), gr_h00)))
P(f"    on the GR solution (A_h00 = {sp.factor(gr_h00)}): E_chi = {f_size}")
# does the obstruction vanish iff m_K2 * v_z = 0 ?
obs_zero = [sp.solve(o, mK2) for o in obstr]
y_mK2 = [sorted(str(s_) for s_ in y.free_symbols) for y in ln]
P(f"    symbols in the left null vectors: {y_mK2}")
# direct status checks at special points (no reliance on the symbolic null vector)
st = {}
for lab, sb in (("v_z=0 (mode static in the cosmic frame), m_K2 symbolic", {vz: 0}),
                ("v_z=1/1000, v_x=0, m_K2=1/10^6", {vz: sp.Rational(1, 1000), vx: 0, mK2: sp.Rational(1, 10**6)}),
                ("v_z=1/1000, v_x=0, m_K2=0", {vz: sp.Rational(1, 1000), vx: 0, mK2: 0})):
    alg_s = [sp.expand(e.subs(sb)) for e in alg]
    st[lab] = "INCONSISTENT" if sp.linsolve(alg_s, unk) == sp.EmptySet else "CONSISTENT"
    P(f"    literal held system at {lab}: {st[lab]}")
OUT["D1_points"] = st
OUT["D1_nullvector_symbols"] = y_mK2
OUT["D1"] = {"status_mK2_0": r0["status"], "GR_at_mK2_0": all(sp.simplify(r0[q] - v) == 0 for q, v in
             (("GN_over_G", 1), ("gamma", 1), ("alpha1", 0), ("alpha2", 0))),
             "status_symbolic": r_lit["status"], "left_null_dim": len(ln), "obstruction": [str(o) for o in obstr],
             "obstruction_mK2_roots": [str(o) for o in obs_zero], "Echi_held": str(Echi_held),
             "Echi_on_GR": str(f_size)}

# ================================================================== D2 completion H
P("=" * 100); P("D2  completion H: holding agent at rest in the cosmic frame, T^H_00 = sigma (H); + T^H_0i (H2)"); P("=" * 100)
d2 = {}
for variant in ([] if MUTATE else ["H", "H2"]) + ([None] if MUTATE else []):
    sol, unk, amp = solve(L_heldlit, GRAV, variant=variant)
    r = readout(sol, unk, amp)
    if r["status"] == "INCONSISTENT":
        P(f"    {variant}: INCONSISTENT"); d2[str(variant)] = {"status": "INCONSISTENT"}; continue
    row = {"status": r["status"], "free": r["free"]}
    sig = sp.factor(sp.simplify(r["_d"][sp.Symbol("A_sigH")] / rho))
    row["sigma_over_rho"] = str(sig)
    for q in ("GN_over_G", "gamma", "alpha1", "alpha2"):
        e = sp.factor(sp.simplify(r[q]))
        row[q] = str(e)
        m = sp.Symbol("m")   # m = m_K2 / k^2
        ser = sp.series(sp.simplify(e.subs(mK2, m * k**2)), m, 0, 2).removeO()
        row[q + "_series_m"] = str(sp.factor(sp.expand(ser)))
        row[q + "_at_m0"] = str(sp.simplify(e.subs(mK2, 0)))
    if variant == "H2":
        for nm in ("jxH", "jzH"):
            row[nm + "_over_rho"] = str(sp.factor(sp.simplify(r["_d"][sp.Symbol("A_" + nm)] / rho)))
    # the K(Q) term 2 m_K2 (h00/2)^2 sources the h00 equation with m_K2 h00 / 2 (the held clock's linear charge); the
    # holder enters as sigma / 2, so sigma = -2 m_K2 A_h00 is exact cancellation of that charge (G_N/G = 1 confirms)
    rhoQ = mK2 * r["_d"][amp["h00"]]
    row["sigma_over_rhoQ_unit"] = str(sp.factor(sp.simplify(r["_d"][sp.Symbol("A_sigH")] / rhoQ)))
    d2[str(variant)] = row
    P(f"    {variant}: status {row['status']} free {row['free']}; sigma/rho = {row['sigma_over_rho']}; "
      f"sigma / (m_K2 A_h00) = {row['sigma_over_rhoQ_unit']} (-2 = exact cancellation of the held clock's charge)" +
      (f"; j_x/rho = {row.get('jxH_over_rho')}, j_z/rho = {row.get('jzH_over_rho')}" if variant == "H2" else ""))
    for q in ("GN_over_G", "gamma", "alpha1", "alpha2"):
        P(f"      {q} = {row[q]}   series in m = m_K2/k^2: {row[q + '_series_m']}   at m_K2 = 0: {row[q + '_at_m0']}")
OUT["D2"] = d2

# ================================================================== D3 static (symbolic)
P("=" * 100); P("D3  static point mass, held clock: Helmholtz"); P("=" * 100)
r_, mu, GM, Mm, R = sp.symbols("r mu GM M R", positive=True)
Uh = GM * sp.cos(mu * r_) / r_
helm = sp.simplify(sp.diff(r_**2 * sp.diff(Uh, r_), r_) / r_**2 + mu**2 * Uh)
dg = sp.simplify(-sp.diff(Uh, r_) - GM / r_**2)
xx = sp.Symbol("x", positive=True)
dg_x = sp.simplify(dg * r_**2 / GM).subs(mu, xx / r_)
P(f"    Lap U + mu^2 U for U = GM cos(mu r)/r (r > 0): {helm}")
P(f"    delta g = -dU/dr - GM/r^2 = (GM/r^2) * ({sp.simplify(dg_x)}) ; series: {sp.series(dg_x, xx, 0, 6)}")
rho_eff = mu**2 * Mm / (4 * sp.pi * r_)
Meff = sp.integrate(4 * sp.pi * r_**2 * rho_eff, (r_, 0, R))
P(f"    rho_eff = mu^2 M/(4 pi r); M_eff(<R) = {Meff}; mean density inside R = {sp.simplify(Meff / (4 * sp.pi * R**3 / 3))}")
OUT["D3"] = {"helmholtz_residual": str(helm), "delta_g_over_gN": str(dg_x), "M_eff": str(Meff),
             "mean_rho_eff": str(sp.simplify(Meff / (4 * sp.pi * R**3 / 3)))}

if MUTATE:
    OUT["mutants_bite"] = {"S2_no_completion_inconsistent": d2.get("None", {}).get("status") == "INCONSISTENT"}
    P(f"    MUTATE bites: {OUT['mutants_bite']}")
json.dump(OUT, open(os.path.join(HERE, f"hck1_derive{'_MUTATE' if MUTATE else ''}.json"), "w"), indent=1, default=str)
P("HCK1 derivation done")
