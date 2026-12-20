#!/usr/bin/env python3
"""CONE1 note, verification V3: an independent derivation of the linear mode spectrum of the Khronon + P theory.

This script does not import, read or execute the CONE1 lane's machinery (C5's c5_health.py, cone1_window.py). It expands

  L/(N sqrt h) = [R3 + K_ij K^ij - (1+beta) theta^2]/(4K) + P^i D_i ln N - W(u) + (eta/2) E_i E^i
                 - (gamma/2)(D_i P^i)^2 - (gamma/4) F_ij F^ij          (mu_K = 0, gamma_F = gamma_L = gamma, c = 1)

to second order around flat space with sympy, in its own gauge (h_xz = h_yz = h_zz = 0 for a wave along z, which uses up
the spatial diffeomorphisms; the lapse perturbation cannot be gauged away), with an optional constant background
P-bar = p0 (sin th0, 0, cos th0) and the constant lapse gradient its field equation requires. u = K |P|, W = K |P|^2/2 at
small argument (w1 = dW/d|P|^2, w2 its derivative), E_i = dP_i/dt - N^j d_j P_i - P_j d_i N^j.

Checks I1-I12 compare the result with the formulas the CONE1 lane reports. Pass conditions are written in the code below.
Post-run verification for the note; not pre-registered. Information only; frozen v3s kappa = 1/2 FITTED; footings never
pooled (I12 treats each footing separately).

  python3 -I -B cone1n_independent_modes.py             must exit 0
  python3 -I -B cone1n_independent_modes.py --mutate    false twin (eta -> -eta in the P kinetic term): must exit 1
"""
import json, os, sys, time
import sympy as sp
import mpmath as mp

MUTATE = "--mutate" in sys.argv
TAG = "_MUTATE" if MUTATE else ""
HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.join(HERE, "..", "CONE1_subluminal_khronon_window")
T0 = time.time()
lines, checks = [], []

def log(s):
    print(s, flush=True); lines.append(s)

def check(cid, ok, val, thr):
    checks.append({"id": cid, "pass": bool(ok), "value": str(val), "threshold": thr})
    log(f"{cid} {'PASS' if ok else 'FAIL'}  {val}  [{thr}]")

# ------------------------------------------------------------------ second-order action
t, x, y, z = sp.symbols("t x y z", real=True)
eps = sp.Symbol("eps")
K, b, eta, gam = sp.symbols("K beta eta gamma", positive=True)
p0, w1, w2 = sp.symbols("p0 w1 w2", real=True)
cth, sth = sp.symbols("c s", real=True)            # cos(theta0), sin(theta0)
g1, g2, g3 = sp.symbols("g1 g2 g3", real=True)     # constant background gradient of the lapse
k, w, v = sp.symbols("k omega v", positive=True)
X = [x, y, z]
NAMES = ["n", "Nx", "Ny", "Nz", "hxx", "hyy", "hxy", "Px", "Py", "Pz"]
F = {nm: sp.Function(nm)(t, z) for nm in NAMES}
ETA_SIGN = -1 if MUTATE else 1

def tr2(e):
    e = sp.expand(e)
    return sum(e.coeff(eps, j) * eps ** j for j in range(3))

def d(e, i):
    return sp.diff(e, X[i])

Pbar = [p0 * sth, 0, p0 * cth]
h1 = sp.Matrix([[F["hxx"], F["hxy"], 0], [F["hxy"], F["hyy"], 0], [0, 0, 0]])
h = sp.eye(3) + eps * h1
hinv = sp.eye(3) - eps * h1 + eps ** 2 * h1 * h1
trA, trA2 = h1.trace(), (h1 * h1).trace()
sqrth = 1 + eps * trA / 2 + eps ** 2 * (trA ** 2 / 8 - trA2 / 4)
N = 1 + eps * F["n"]
Nl = [eps * F["Nx"], eps * F["Ny"], eps * F["Nz"]]
P = [Pbar[i] + eps * F["P" + "xyz"[i]] for i in range(3)]

Gam = [[[tr2(sum(hinv[a, l] * (d(h[l, j], i) + d(h[l, i], j) - d(h[i, j], l)) for l in range(3)) / 2)
         for j in range(3)] for i in range(3)] for a in range(3)]
Ric = [[tr2(sum(d(Gam[a][i][j], a) for a in range(3)) - sum(d(Gam[a][i][a], j) for a in range(3))
            + sum(Gam[a][a][l] * Gam[l][i][j] for a in range(3) for l in range(3))
            - sum(Gam[a][j][l] * Gam[l][i][a] for a in range(3) for l in range(3)))
        for j in range(3)] for i in range(3)]
R3 = tr2(sum(hinv[i, j] * Ric[i][j] for i in range(3) for j in range(3)))
Kij = [[(sp.diff(eps * h1[i, j], t) - d(Nl[j], i) - d(Nl[i], j)) / 2 for j in range(3)] for i in range(3)]
KK = sum(Kij[i][j] ** 2 for i in range(3) for j in range(3))
th = sum(Kij[i][i] for i in range(3))
Lgrav = tr2(N * sqrth * (R3 + KK - (1 + b) * th ** 2) / (4 * K))
gvec = [g1, g2, g3]
dN = [gvec[j] + eps * d(F["n"], j) for j in range(3)]
Lclock = tr2(sqrth * sum(hinv[i, j] * P[i] * dN[j] for i in range(3) for j in range(3)))
ssq = tr2(sum(hinv[i, j] * P[i] * P[j] for i in range(3) for j in range(3)))
s1, s2 = ssq.coeff(eps, 1), ssq.coeff(eps, 2)
LW = tr2(-N * sqrth * (w1 * (eps * s1 + eps ** 2 * s2) + w2 * eps ** 2 * s1 ** 2 / 2))
E = [sp.diff(P[i], t) - sum(Nl[j] * d(P[i], j) + P[j] * d(Nl[j], i) for j in range(3)) for i in range(3)]
LE = tr2(ETA_SIGN * eta / 2 * sum(E[i] ** 2 for i in range(3)))
divP = sum(d(P[i] - eps * sum(h1[i, j] * Pbar[j] for j in range(3)) + eps * trA / 2 * Pbar[i], i) for i in range(3))
LD = tr2(-gam / 2 * divP ** 2)
Fij = [[d(P[j], i) - d(P[i], j) for j in range(3)] for i in range(3)]
LF = tr2(-gam / 4 * sum(Fij[i][j] ** 2 for i in range(3) for j in range(3)))
L2 = tr2(Lgrav + Lclock + LW + LE + LD + LF).coeff(eps, 2)

ca = sp.symbols("ca0:10"); cb = sp.symbols("cb0:10")
Ex = sp.Symbol("Ex")
psi = k * z - w * t
sub = {F[nm]: ca[i] * sp.exp(sp.I * psi) + cb[i] * sp.exp(-sp.I * psi) for i, nm in enumerate(NAMES)}
L2s = sp.expand(L2.subs(sub).doit())
L2s = sp.expand(sp.powsimp(sp.expand(L2s.subs(sp.exp(sp.I * psi), Ex).subs(sp.exp(-sp.I * psi), 1 / Ex))))
avg = sp.expand(L2s.coeff(Ex, 0))
M = sp.Matrix(10, 10, lambda i, j: sp.simplify(avg.coeff(cb[i]).coeff(ca[j])))
log(f"CONE1N V3  mutate={MUTATE}  quadratic matrix built")

# ------------------------------------------------------------------ flat background, P-bar = 0
M0 = M.subs({p0: 0, g1: 0, g2: 0, g3: 0, w1: K / 2, w2: 0})
S = sp.eye(10); S[4, 5] = 1; S[5, 4] = 1; S[5, 5] = -1     # hxx = zeta + hp, hyy = zeta - hp
Mb = (S.T * M0 * S).applyfunc(sp.simplify)
BLOCKS = {"tensor": [5, 6], "vector_x": [1, 7], "vector_y": [2, 8], "scalar": [0, 3, 4, 9]}
decoupled = all(sp.simplify(Mb[i, j]) == 0 for nm, idx in BLOCKS.items() for i in idx for j in range(10) if j not in idx)
check("I1", decoupled, f"tensor, two vector and scalar sectors decouple: {decoupled}", "exact")

W2 = sp.Symbol("W2", positive=True)
def w2_roots(det):
    num = sp.expand(sp.numer(sp.together(det)))
    pol = sp.Poly(num, w)
    odd = [c for (pw,), c in pol.terms() if pw % 2]
    if any(sp.simplify(c) != 0 for c in odd):
        return None, None
    pw2 = sp.Poly(sp.expand(num.subs(w, sp.sqrt(W2))), W2)
    return pw2.degree(), [sp.simplify(r) for r in sp.solve(pw2.as_expr(), W2)]

EXPECT = {"tensor": k ** 2, "vector_x": (K + gam * k ** 2) / eta, "vector_y": (K + gam * k ** 2) / eta,
          "scalar": gam * k ** 4 / (K * (2 + 3 * b) / b + eta * k ** 2)}
MULT = {"tensor": 2, "vector_x": 1, "vector_y": 1, "scalar": 1}
n_modes, disp = 0, {}
for nm, idx in BLOCKS.items():
    deg, roots = w2_roots(Mb.extract(idx, idx).det())
    ok = deg == MULT[nm] and roots is not None and len(roots) == 1 and sp.simplify(roots[0] - EXPECT[nm]) == 0
    disp[nm] = {"degree_in_omega2": deg, "roots": [str(r) for r in (roots or [])], "match": bool(ok)}
    n_modes += deg or 0
check("I2", disp["tensor"]["match"], f"tensor omega^2 roots {disp['tensor']['roots']}, multiplicity {disp['tensor']['degree_in_omega2']}",
      "omega^2 = k^2, two modes")
check("I3", disp["vector_x"]["match"] and disp["vector_y"]["match"], f"transverse P omega^2 roots {disp['vector_x']['roots']}",
      "omega^2 = (K + gamma k^2)/eta, one mode per polarisation")
check("I4", disp["scalar"]["match"], f"scalar omega^2 roots {disp['scalar']['roots']}",
      "omega^2 = gamma k^4/(K(2+3 beta)/beta + eta k^2), one mode")
check("I5", n_modes == 5, f"propagating modes: {n_modes}", "5 (the determinant has degree 5 in omega^2)")

# kinetic signs: tensor, transverse P, and the scalar after its three constraints are solved
tens_kin = sp.diff(Mb[5, 5], w, 2) / 2
vec_kin = sp.diff(Mb[7, 7], w, 2) / 2
B4 = Mb.extract(BLOCKS["scalar"], BLOCKS["scalar"])
nn, Nz, z2, Pz = sp.symbols("nn Nz z2 Pz")
vec4 = sp.Matrix([nn, Nz, z2, Pz])
sol = sp.solve(list((B4 * vec4)[:3]), [nn, Nz, z2], dict=True)[0]
vs = vec4.subs(sol)
Leff = sp.simplify((vs.H * B4 * vs)[0].subs({sp.conjugate(Pz): 1, Pz: 1}))
target = (K * (2 + 3 * b) / b + eta * k ** 2) * w ** 2 / k ** 2 - gam * k ** 2
ratio = sp.simplify(Leff / target)
scal_ok = ratio.is_number and ratio > 0
check("I6", bool(tens_kin.is_positive and vec_kin.is_positive and scal_ok),
      f"kinetic coefficients: tensor {tens_kin}, transverse P {vec_kin}, reduced scalar L_eff/target = {ratio}",
      "all positive for beta, eta, gamma, K > 0 (no ghost)")

fronts = {nm: sp.limit(EXPECT[nm] / k ** 2, k, sp.oo) for nm in EXPECT}
front_ok = fronts["tensor"] == 1 and all(sp.simplify(fronts[nm] - gam / eta) == 0 for nm in ("vector_x", "vector_y", "scalar"))
check("I7", front_ok, f"front speeds squared {{tensor: {fronts['tensor']}, transverse: {fronts['vector_x']}, scalar: {fronts['scalar']}}}",
      "{1, gamma/eta, gamma/eta}: all <= 1 iff eta >= gamma")

xg = sp.Symbol("xg", positive=True)                          # xg = eta k^2 / (K(2+3 beta)/beta)
ratio_g = xg * (2 + xg) ** 2 / (1 + xg) ** 3                 # v_group^2 / v_front^2 on the scalar branch
Bq = sp.Symbol("Bq", positive=True)
om = sp.sqrt(gam * k ** 4 / (Bq + eta * k ** 2))
ratio_direct = sp.simplify((sp.diff(om, k) ** 2 / (gam / eta)).subs(k, sp.sqrt(xg * Bq / eta)))
crit = sp.solve(sp.diff(ratio_g, xg), xg)
gmax = sp.simplify(ratio_g.subs(xg, 2))
g_ok = sp.simplify(ratio_direct - ratio_g) == 0 and crit == [2] and gmax == sp.Rational(32, 27)
check("I8", g_ok, f"scalar v_group^2/v_front^2 = x(2+x)^2/(1+x)^3, stationary at x = {crit}, maximum {gmax}",
      "maximum 32/27 at eta k^2 = 2 K(2+3 beta)/beta: every group velocity <= 1 needs eta >= (32/27) gamma")

# ------------------------------------------------------------------ constant background P-bar
Mg = M.subs({g1: 2 * w1 * p0 * sth, g2: 0, g3: 2 * w1 * p0 * cth})    # P equation: d ln N = 2 w1 P-bar
D = sp.expand(Mg.det(method="berkowitz"))
D = sp.expand(D.subs(sth ** 2, 1 - cth ** 2))
log(f"  background determinant done; still contains sin(theta0): {D.has(sth)}")
PD = sp.Poly(sp.expand(D.subs(w, v * k)), k)
lead = sp.factor(PD.coeff_monomial(k ** PD.degree()))
u2 = K ** 2 * p0 ** 2                                                 # u0 = K p0
symbol = (v ** 2 - 1) ** 2 * (eta * v ** 2 - gam) ** 2 * (
    eta * v ** 2 - gam * (1 + 4 * eta * u2 * (1 - cth ** 2) / K) + 2 * eta * gam * u2 * cth ** 2 / (b * K))
rat = sp.simplify(lead / symbol)
check("I9", (not D.has(sth)) and rat != 0 and not rat.has(v) and not rat.has(cth) and not rat.has(p0),
      f"principal symbol / expected = {rat}",
      "(v^2-1)^2 (eta v^2-gamma)^2 [eta v^2 - gamma(1 + 4 eta u0^2 sin^2/K) + 2 eta gamma u0^2 cos^2/(beta K)], exact in u0")

u0 = sp.Symbol("u0", positive=True)
vs2 = (gam / eta) * (1 + 4 * eta * u0 ** 2 * (1 - cth ** 2) / K - 2 * eta * u0 ** 2 * cth ** 2 / (b * K))
aligned = sp.simplify(vs2.subs(cth, 1))
bstar = sp.solve(aligned, b)
sup = sp.simplify(vs2.subs(cth, 0))
mono = sp.simplify(sp.diff(vs2, cth))                                  # <= 0 for 0 <= cos <= 1
i10 = bstar == [2 * eta * u0 ** 2 / K] and sp.simplify(sup - (gam / eta) * (1 + 4 * eta * u0 ** 2 / K)) == 0 \
    and sp.simplify(mono / cth).is_negative
check("I10", i10, f"scalar front v^2 = {vs2}; zero along the field at beta = {bstar}; largest across it = {sup}",
      "health boundary beta > 2 eta u0^2/K; sup over angle (gamma/eta)(1 + 4 eta u0^2/K)")

# ------------------------------------------------------------------ static sector
SHIFT = (1, 2, 3)
Mstat = Mg.subs(w, 0)
dep = [(NAMES[i], NAMES[j], str(q)) for i in range(10) for j in range(10) if not (i in SHIFT and j in SHIFT)
       for q in (b, eta) if sp.simplify(sp.diff(Mstat[i, j], q)) != 0]
check("I11", len(dep) == 0, f"static entries outside the shift-shift block that depend on beta or eta: {len(dep)}",
      "0 (the static equations are those of the theory without the two added terms, at quadratic order)")

# ------------------------------------------------------------------ the record's numbers, each footing separately
mp.mp.dps = 40
C_SI, PC, LPC = mp.mpf("2.99792458e8"), mp.mpf("3.0856775814913673e16"), 24
FOOT = {"canonical": mp.mpf("9.360324825027975e-11"), "alt": mp.mpf("1.1312035414413022e-10")}
lane = json.load(open(os.path.join(LANE, "cone1_results.json")))["region"]
num, worst = {}, mp.mpf(0)
for foot, a0 in FOOT.items():
    xq = a0 * LPC * PC / C_SI ** 2                         # a0 L*/c^2; gamma = K L*^2/2 gives 4 gamma u^2/K = 2 xq^2
    eta_min = 1 / (1 - 2 * xq ** 2)                        # eta_min / gamma
    beta_min = mp.mpf("1.25") * xq ** 2                    # 2 eta u^2/K at eta = 1.25 gamma
    num[foot] = {"a0_Lstar": mp.nstr(xq, 10), "eta_min_over_gamma_minus_1": mp.nstr(eta_min - 1, 8),
                 "beta_min_at_eta_1.25_gamma": mp.nstr(beta_min, 8)}
    for mine, theirs in ((eta_min - 1, mp.mpf(lane[foot]["eta_min_over_gamma_L"]) - 1),
                         (beta_min, mp.mpf(lane[foot]["beta_min_at_candidate_eta"])),
                         (xq, mp.mpf(lane[foot]["a0_Lstar"]))):
        worst = max(worst, abs(mine / theirs - 1))
check("I12", worst < mp.mpf("1e-5"), f"window numbers {num}; largest relative difference from the lane's {mp.nstr(worst, 3)}",
      "canonical and alt each reproduce the lane's a0 L*, eta_min/gamma - 1 and beta_min to 1e-5 (its printed digits)")

npass = sum(c["pass"] for c in checks)
log(f"CONE1N V3: {npass}/{len(checks)} checks PASS")
print(f"  wall time {time.time() - T0:.0f} s (not written to the output files)", file=sys.stderr)
res = {"mutate": MUTATE, "checks": checks, "n_pass": npass, "n_checks": len(checks), "dispersion": disp,
       "front_speeds_squared": {a: str(q) for a, q in fronts.items()}, "principal_symbol_ratio": str(rat),
       "scalar_front_v2_with_background": str(vs2), "numbers": num}
open(os.path.join(HERE, f"cone1n_independent_modes{TAG}.out"), "w").write("\n".join(lines) + "\n")
json.dump(res, open(os.path.join(HERE, f"cone1n_independent_modes{TAG}.json"), "w"), indent=1)
sys.exit(0 if npass == len(checks) else 1)
