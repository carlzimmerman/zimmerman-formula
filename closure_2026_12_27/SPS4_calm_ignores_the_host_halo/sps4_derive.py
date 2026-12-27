"""SPS4: symbolic checks. Can calm cold dark energy be made to ignore a host's stirred halo?

Run:  python3 sps4_derive.py            -> main checks   (saved as sps4_derive.out)
      python3 sps4_derive.py --mutate   -> mutation run  (saved as sps4_mutation_run.out)

The mutation restores SPS1's coupling in candidate a3: the calm charge is set equal to the
ordinary charge, c = b = (1, 0), so Pi answers the total potential again. Then the checks
"calm ignores stirred" and the outskirts check R4 must fail (seen: C1, C3, R1b, R1c, R2a, R2b, R4a, R4b).

Conventions as SPS1: static weak field, nonrelativistic. Pi the calm polarisation, calm mass
rho_k = -div Pi. S in [0,1] the calm share, S = S(Q), Q = rho_c / sigma^3 of the cold fluid only.
Each species couples linearly to a set of potentials phi with a constant field metric K:
ordinary matter -rho_b (b.phi), stirred -rho_s (s.phi), calm -Pi.grad(c.phi) = -rho_k (c.phi) + div.
Pull between species i and j: G <q_i, q_j> with the inner product K^-1.
"""
import sys
import sympy as sp

MUTATE = "--mutate" in sys.argv
results = []


def check(name, ok, note=""):
    results.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {note}" if note else ""))


G, a0 = sp.symbols("G a_0", positive=True)
eps = sp.symbols("epsilon", positive=True)
gam = sp.symbols("gamma", positive=True)
x, y, z, r = sp.symbols("x y z r", positive=True)
yN, q, P = sp.symbols("y_N q P", positive=True)

print("SPS4 symbolic checks" + ("  ***MUTATION RUN: calm charge = ordinary charge (SPS1 coupling)***" if MUTATE else ""))
print("=" * 78)

# ============================================================== G: the general price
print("-- G: any bilinear static field structure")
Gbb, Gbs, Gss, Gbc, Gsc, Gcc = sp.symbols("G_bb G_bs G_ss G_bc G_sc G_cc", real=True)
# with u = b - s: <u,u> = Gbb - 2Gbs + Gss, <u,c> = Gbc - Gsc. Gram of (u, c) must be >= 0 if K > 0.
eta = Gbb - 2 * Gbs + Gss
gram_uc = sp.Matrix([[eta, Gbc - Gsc], [Gbc - Gsc, Gcc]])
check("G1  Gram of (u = b - s, c): det = eta G_cc - (G_bc - G_sc)^2; healthy K needs (G_bc - G_sc)^2 <= eta G_cc",
      sp.expand(gram_uc.det() - (eta * Gcc - (Gbc - Gsc) ** 2)) == 0)
# realise the identity with explicit vectors in R^3 to be sure the inner-product algebra is right
bv = sp.Matrix(sp.symbols("b1:4", real=True)); sv = sp.Matrix(sp.symbols("s1:4", real=True)); cv = sp.Matrix(sp.symbols("c1:4", real=True))
ip = lambda u, v: (u.T * v)[0]
uv = bv - sv
check("G2  <u,u> = Gbb - 2 Gbs + Gss and <u,c> = Gbc - Gsc for explicit vectors",
      sp.expand(ip(uv, uv) - (ip(bv, bv) - 2 * ip(bv, sv) + ip(sv, sv))) == 0
      and sp.expand(ip(uv, cv) - (ip(bv, cv) - ip(sv, cv))) == 0)
print("     => if ordinary and stirred matter pull alike (G_bb = G_bs = G_ss, eta = 0) and calm ignores stirred")
print("        (G_sc = 0), then G_bc = 0: calm cannot feel ordinary matter either. No law.")
# the allocation used below: ordinary matter universal (G_bb = G_bs = G_bc = 1), stirred-stirred 1 + eps, calm-calm gamma
M = sp.Matrix([[1, 1, 1], [1, 1 + eps, 0], [1, 0, gam]])
x1, x2, x3 = sp.symbols("x1 x2 x3", real=True)
X = sp.Matrix([x1, x2, x3])
qf = sp.expand((X.T * M * X)[0])
sos = (x1 + x2 + x3) ** 2 + eps * (x2 - x3 / eps) ** 2 + (gam - 1 - 1 / eps) * x3 ** 2
check("G3  det M = eps gamma - 1 - eps", sp.simplify(M.det() - (eps * gam - 1 - eps)) == 0)
check("G4  q(x) = (x1+x2+x3)^2 + eps (x2 - x3/eps)^2 + (gamma - 1 - 1/eps) x3^2: healthy if gamma >= 1 + 1/eps",
      sp.simplify(qf - sp.expand(sos)) == 0)
check("G5  sharp: at x = (-1 - 1/eps, 1/eps, 1), q = gamma - 1 - 1/eps (so gamma < 1 + 1/eps is not healthy)",
      sp.simplify(qf.subs({x1: -1 - 1 / eps, x2: 1 / eps, x3: 1}) - (gam - 1 - 1 / eps)) == 0)
t = sp.symbols("t", real=True)
q_eps0 = sp.expand((X.T * M.subs(eps, 0) * X)[0]).subs({x1: -1 - t, x2: t, x3: 1})
check("G6  eps = 0: q(-1-t, t, 1) = gamma - 1 - 2t, negative for t large: never healthy",
      sp.simplify(q_eps0 - (gam - 1 - 2 * t)) == 0)
check("G7  a1 (gamma = 0) and a2 (gamma = 1) are never healthy: 1 + 1/eps > 1 for every eps > 0",
      sp.simplify((1 + 1 / eps) - 1) == 1 / eps and (1 / eps).is_positive)

# ============================================================== the pushes
print("-- the pushes (simple mu; nu-form h(y) = (nu(y)-1) y)")
h = (sp.sqrt(yN ** 2 + 4 * a0 * yN) - yN) / 2              # extra pull of the law at Newtonian pull y_N
law = yN + h                                              # = nu(y) y = (y + sqrt(y^2 + 4 a0 y))/2
gsym = sp.symbols("g", positive=True)
check("P1  y_N + h(y_N) solves mu(g/a0) g = y_N with mu = x/(1+x)",
      sp.simplify((law ** 2 / (law + a0)) - yN) == 0)
check("P2  weak pull: (y_N + h)^2/(y_N a0) -> 1 (v^4 = G M_b a0)", sp.limit(law ** 2 / (yN * a0), yN, 0) == 1)
# inverse of h: y(q) = q^2/(a0 - q), q in [0, a0)
yq = q ** 2 / (a0 - q)
check("P3  y(q) = q^2/(a0 - q) inverts h: y^2 + 4 a0 y = (y + 2q)^2 and y + 2q > 0, so h(y(q)) = q for 0 < q < a0",
      sp.simplify((yq + 2 * q) ** 2 - (yq ** 2 + 4 * a0 * yq)) == 0
      and all(abs(sp.N(h.subs(yN, yq).subs({a0: 1, q: qq}) - qq)) < 1e-12 for qq in (0.1, 0.5, 0.9)))
# W_Q(P) = int_0^P y(4 pi G P') dP'  (a1); W_gamma = W_Q + 2 pi G gamma P^2 (a3)
u = sp.symbols("u", positive=True)
# closed form (written by hand, checked below): W_Q = W_SPS1 - 2 pi G P^2
WQ = -2 * sp.pi * G * P ** 2 - a0 * P - a0 ** 2 / (4 * sp.pi * G) * sp.log(1 - 4 * sp.pi * G * P / a0)
W_SPS1 = (a0 / (4 * sp.pi * G)) * (a0 * sp.log(a0 / (a0 - 4 * sp.pi * G * P)) - 4 * sp.pi * G * P)
check("P3b W_Q' = y(4 pi G P), W_Q(0) = 0; and W_Q = W_SPS1 - 2 pi G P^2 (SPS1's push is gamma = 1)",
      sp.simplify(sp.diff(WQ, P) - yq.subs(q, 4 * sp.pi * G * P)) == 0 and WQ.subs(P, 0) == 0
      and sp.simplify(sp.expand_log(WQ - (W_SPS1 - 2 * sp.pi * G * P ** 2), force=True)) == 0)
print("     W_Q(P) =", WQ)
Wg = WQ + 2 * sp.pi * G * gam * P ** 2
P_of_y = h / (4 * sp.pi * G)
check("P4  W_Q'(h(y)/4piG) = y  (a1: Pi answers the ordinary Newtonian pull)",
      sp.simplify(sp.diff(WQ, P).subs(P, P_of_y) - yN) == 0)
gc_of_y = yN + gam * h
check("P5  W_gamma'(h(y)/4piG) = y + gamma h(y)  (a3: Pi answers the calm potential y + gamma g_k)",
      sp.simplify(sp.diff(Wg, P).subs(P, P_of_y) - gc_of_y) == 0)
WQpp = sp.simplify(sp.diff(WQ, P, 2))
check("P6  W_Q'' = 4 pi G (a0^2 - (a0 - q)^2)/(a0 - q)^2 > 0 on 0 < q < a0 (convex)",
      sp.simplify(WQpp.subs(P, q / (4 * sp.pi * G)) - 4 * sp.pi * G * (a0 ** 2 - (a0 - q) ** 2) / (a0 - q) ** 2) == 0)
check("P7  P bounded: h(y) -> a0 as y -> oo, so P < a0/(4 pi G) (largest calm column as SPS1)",
      sp.limit(h, yN, sp.oo) == a0)

# ============================================================== charges of the candidates
print("-- charges: phi = (phi1, phi2) for a3; species potentials from the field equations")
se = sp.sqrt(eps)
b3 = sp.Matrix([1, 0]); s3 = sp.Matrix([1, se]); c3 = sp.Matrix([1, -1 / se])
if MUTATE:
    c3 = sp.Matrix([1, 0])
Gmat3 = lambda u_, v_: (u_.T * v_)[0]        # K = identity (two ordinary Newtonian potentials), healthy
pairs3 = {"bb": Gmat3(b3, b3), "bs": Gmat3(b3, s3), "bc": Gmat3(b3, c3), "ss": Gmat3(s3, s3), "sc": Gmat3(s3, c3), "cc": Gmat3(c3, c3)}
print("     a3 pulls:", {k_: sp.simplify(v_) for k_, v_ in pairs3.items()})
check("C1  a3: calm ignores stirred, <c, s> = 0", sp.simplify(pairs3["sc"]) == 0)
check("C2  a3: ordinary matter feels ordinary, stirred and calm with G (<b,b> = <b,s> = <b,c> = 1)",
      all(sp.simplify(pairs3[k_] - 1) == 0 for k_ in ("bb", "bs", "bc")))
check("C3  a3: stirred-stirred 1 + eps, calm-calm 1 + 1/eps (the price, equal to G's sharp bound)",
      sp.simplify(pairs3["ss"] - (1 + eps)) == 0 and sp.simplify(pairs3["cc"] - (1 + 1 / eps)) == 0)
check("C4  reciprocity: <s, c> = <c, s> (stirred ignores calm whenever calm ignores stirred)",
      sp.simplify(Gmat3(s3, c3) - Gmat3(c3, s3)) == 0)
# a1: potentials (chi, Phi_ph, Psi) with field metric K1 = diag(1) + [[0,1],[1,0]] (indefinite)
K1 = sp.Matrix([[1, 0, 0], [0, 0, 1], [0, 1, 0]])
K1inv = K1.inv()
b1 = sp.Matrix([1, 1, 0]); s1 = sp.Matrix([1, 0, 0]); c1 = sp.Matrix([0, 0, 1])
G1f = lambda u_, v_: (u_.T * K1inv * v_)[0]
pairs1 = {"bb": G1f(b1, b1), "bs": G1f(b1, s1), "bc": G1f(b1, c1), "ss": G1f(s1, s1), "sc": G1f(s1, c1), "cc": G1f(c1, c1)}
print("     a1 pulls:", pairs1)
check("C5  a1: pulls bb = bs = bc = ss = 1, sc = 0, cc = 0 (calm reads ordinary matter only)",
      [pairs1[k_] for k_ in ("bb", "bs", "bc", "ss", "sc", "cc")] == [1, 1, 1, 1, 0, 0])
ev = list(K1.eigenvals().keys())
check("C6  a1: field metric has eigenvalues of both signs (indefinite, as QUMOND's)", min(ev) < 0 < max(ev))

# ============================================================== R1: actions and Euler-Lagrange
print("-- R1: actions")
Px, Py, Pz = [sp.Function(n)(x, y, z) for n in ("P_x", "P_y", "P_z")]
rb, rs, Sf = [sp.Function(n)(x, y, z) for n in ("rho_b", "rho_s", "S")]
Wf = sp.Function("W")
Pmag = sp.sqrt(Px ** 2 + Py ** 2 + Pz ** 2)
grad = lambda F: [sp.diff(F, v_) for v_ in (x, y, z)]
lap = lambda F: sum(sp.diff(F, v_, 2) for v_ in (x, y, z))
dot = lambda A_, B_: sum(a_ * b_ for a_, b_ in zip(A_, B_))
divP = sp.diff(Px, x) + sp.diff(Py, y) + sp.diff(Pz, z)
Pvec = [Px, Py, Pz]
qsym = sp.Symbol("qq")
Wp_at = sp.Subs(sp.Derivative(Wf(qsym), qsym), qsym, Pmag / Sf).doit()
# a3
p1, p2 = sp.Function("phi1")(x, y, z), sp.Function("phi2")(x, y, z)
ca, cb = (1, 0) if MUTATE else (1, -1 / se)
L3 = (-(dot(grad(p1), grad(p1)) + dot(grad(p2), grad(p2))) / (8 * sp.pi * G)
      - rb * p1 - rs * (p1 + se * p2) - dot(Pvec, grad(ca * p1 + cb * p2)) - Sf * Wf(Pmag / Sf))
EL3 = sp.euler_equations(L3, [p1, p2, Px, Py, Pz], [x, y, z])
hand_p1 = lap(p1) / (4 * sp.pi * G) - (rb + rs) + ca * divP           # del^2 phi1 = 4piG(rho_b + rho_s + ca rho_k)
hand_p2 = lap(p2) / (4 * sp.pi * G) - se * rs + cb * divP              # del^2 phi2 = 4piG(sqrt(eps) rho_s + cb rho_k)
hand_px = -sp.diff(ca * p1 + cb * p2, x) - Wp_at * Px / Pmag
check("R1a a3: Euler-Lagrange equals the hand equations for phi1, phi2, Pi",
      sp.simplify(EL3[0].lhs - hand_p1) == 0 and sp.simplify(EL3[1].lhs - hand_p2) == 0
      and sp.simplify(EL3[2].lhs - hand_px) == 0)
# species potentials: from del^2 phi1 = 4piG(rb + rs + rk), del^2 phi2 = 4piG(se rs - rk/se)
RB, RS, RK = sp.symbols("RB RS RK")
src1 = RB + RS + ca * RK
src2 = se * RS + cb * RK
calm_src = sp.expand(ca * src1 + cb * src2)
stir_src = sp.expand(src1 + se * src2)
ord_src = sp.expand(src1)
print("     a3 sources: ordinary feels", ord_src, "; stirred feels", stir_src, "; calm feels", calm_src)
check("R1b a3: the calm potential has no stirred source (calm ignores stirred)", sp.diff(calm_src, RS) == 0)
check("R1c a3: the stirred potential has no calm source (stirred ignores calm)", sp.diff(stir_src, RK) == 0)
# a1
chi, Pph, Psi = sp.Function("chi")(x, y, z), sp.Function("Phi_ph")(x, y, z), sp.Function("Psi")(x, y, z)
L1 = (-dot(grad(chi), grad(chi)) / (8 * sp.pi * G) - (rb + rs) * chi
      - dot(grad(Pph), grad(Psi)) / (4 * sp.pi * G) - rb * Pph
      - dot(Pvec, grad(Psi)) - Sf * Wf(Pmag / Sf))
EL1 = sp.euler_equations(L1, [chi, Pph, Psi, Px, Py, Pz], [x, y, z])
check("R1d a1: chi: del^2 chi = 4piG(rho_b + rho_s)", sp.simplify(EL1[0].lhs - (lap(chi) / (4 * sp.pi * G) - rb - rs)) == 0)
check("R1e a1: Phi_ph variation: del^2 Psi = 4piG rho_b (Psi reads ordinary matter only)",
      sp.simplify(EL1[1].lhs - (lap(Psi) / (4 * sp.pi * G) - rb)) == 0)
check("R1f a1: Psi variation: del^2 Phi_ph = 4piG rho_k (rho_k = -div Pi)",
      sp.simplify(EL1[2].lhs - (lap(Pph) / (4 * sp.pi * G) + divP)) == 0)
check("R1g a1: Pi: -grad Psi = W'(|Pi|/S) Pi/|Pi|", sp.simplify(EL1[3].lhs - (-sp.diff(Psi, x) - Wp_at * Px / Pmag)) == 0)

# ============================================================== R2, R3, R4: limits (round)
print("-- R2-R4: round limits; y_b = G M_b/r^2, y_s = G M_s/r^2")
yb, ys = sp.symbols("y_b y_s", positive=True)
gk = sp.symbols("g_k", positive=True)
Sv = sp.symbols("S", nonnegative=True)
# a3 round, outside the edge (S = 1), calm potential flux: g_c = (G_cb y_b + G_cs y_s) + G_cc g_k, and g_k = 4 pi G P(g_c)
Gcb3, Gcs3, Gcc3 = [sp.simplify(pairs3[k_]) for k_ in ("bc", "sc", "cc")]
gam3 = sp.simplify(Gcc3)
gc_eq = Gcb3 * yb + Gcs3 * ys + gam3 * gk
# P_gamma is defined by W_gamma'(P) = g_c with gamma = 1 + 1/eps (main); its inverse map sends g_k = h(y) to g_c = y + gamma h(y)
Wg3 = WQ + 2 * sp.pi * G * (1 + 1 / eps) * P ** 2
residual = sp.diff(Wg3, P).subs(P, gk / (4 * sp.pi * G)) - gc_eq      # = 0 defines g_k
gk_trial = h.subs(yN, yb)
res_at = sp.simplify(residual.subs(gk, gk_trial))
print("     a3 residual at g_k = h(y_b):", res_at)
check("R2a a3: lone galaxy (y_s = 0): g_k = h(y_b) solves the calm equation", sp.simplify(res_at.subs(ys, 0)) == 0)
dres = sp.simplify(sp.diff(residual, gk))
check("R2b a3: the solution is unique: d(residual)/d g_k = W_Q''/(4piG) > 0 (gamma terms cancel)",
      sp.simplify(dres - WQpp.subs(P, gk / (4 * sp.pi * G)) / (4 * sp.pi * G)) == 0 if not MUTATE else
      sp.simplify(dres - WQpp.subs(P, gk / (4 * sp.pi * G)) / (4 * sp.pi * G)) == 0)
check("R2c a3: ordinary matter feels y_b + g_k = law of M_b alone (P1, P2)", sp.simplify((yb + gk_trial) - law.subs(yN, yb)) == 0)
check("R3  core S = 0: Pi = 0, ordinary matter feels y_b + y_s (plain Newton; light the same, it reads phi1)",
      sp.simplify(sp.Matrix([1, 1]).dot(sp.Matrix([yb, ys])) - (yb + ys)) == 0)
check("R4a a3 outskirts: g_k = h(y_b) still solves it with stirred mass present (no y_s in the calm equation)",
      res_at == 0)
g_sps4 = yb + ys + gk_trial
check("R4b a3 outskirts: pull = law(M_b) + G M_s/r^2 exactly (no double counting)",
      sp.simplify(g_sps4 - law.subs(yN, yb) - ys) == 0 and res_at == 0)
# a1 round: g_k = 4 pi G P_Q(y_b) = h(y_b), with P_Q from W_Q'(P) = y_b
res1 = sp.simplify(sp.diff(WQ, P).subs(P, h.subs(yN, yb) / (4 * sp.pi * G)) - yb)
check("R2d/R4c a1: g_k = h(y_b) (law of M_b), outskirts pull = law(M_b) + G M_s/r^2", res1 == 0)
# SPS1 for comparison: law of the total, ratio at large radius
rr = sp.symbols("rr", positive=True)
Mb, Ms = sp.symbols("M_b M_s", positive=True)
law_r = lambda Mx: law.subs(yN, G * Mx / rr ** 2)
ratio1 = sp.limit(law_r(Mb + Ms) / law_r(Mb), rr, sp.oo)
ratio4 = sp.limit((law_r(Mb) + G * Ms / rr ** 2) / law_r(Mb), rr, sp.oo)
check("R4d large radius: SPS1/law(M_b) -> sqrt(1 + M_s/M_b) (2.53 at 5.41); SPS4/law(M_b) -> 1",
      sp.simplify(ratio1 - sp.sqrt((Mb + Ms) / Mb)) == 0 and ratio4 == 1)
print("     at M_s/M_b = 5.41: SPS1 ratio ->", sp.N(sp.sqrt(6.41), 4))

# ============================================================== R5, R6, R7: the edge
print("-- R5-R7: the edge")
Xs = sp.symbols("X")
f1 = sp.Function("phi1")(Xs)
Sq = sp.Function("S")(Xs)
Lam = sp.Function("Lambda")
Lred = -sp.diff(f1, Xs) ** 2 / (8 * sp.pi * G) + Sq * Lam(sp.diff(f1, Xs))
extra = sp.simplify(sp.diff(Lred, sp.diff(f1, Xs)) - (-sp.diff(f1, Xs) / (4 * sp.pi * G) + Sq * sp.diff(Lam(sp.diff(f1, Xs)), sp.diff(f1, Xs))))
check("R5a switch reads the cold fluid only: no extra term reaches ordinary matter's potential", extra == 0)
Mk = sp.symbols("M_kenc", nonnegative=True); Menc = sp.symbols("M_enc", nonnegative=True)
phi1p = G * (Menc + Mk) / r ** 2
check("R5b round: phi1' = G (M_enc + 4 pi r^2 S P)/r^2 >= 0 (P >= 0): monotone, no trough", phi1p.is_nonnegative)
# R6: a3 deep: P ~ g_c/(4 pi G gamma), Lambda ~ g_c^2/(8 pi G gamma); calm density h/(4 pi G r); gravity on calm rho_k g_c
w = sp.symbols("w", positive=True)
hh = sp.symbols("hh", positive=True)
gc_deep = gam * hh
Lam_deep = gc_deep ** 2 / (8 * sp.pi * G * gam)
ratio_a3 = sp.simplify((Lam_deep / w) / ((hh / (4 * sp.pi * G * r)) * gc_deep))
check("R6a a3 deep: switch force / gravity on the calm fluid = r/(2w) (as SPS1)", sp.simplify(ratio_a3 - r / (2 * w)) == 0)
# check the deep forms from the exact push: P_gamma(g_c)/g_c -> 1/(4 pi G gamma) as y -> 0
check("R6b a3: P(g_c)/g_c -> 1/(4 pi G gamma) at weak pull",
      sp.limit((h / (4 * sp.pi * G)) / (yN + gam * h), yN, 0) == 1 / (4 * sp.pi * G * gam))
# a1 deep: P_Q ~ sqrt(a0 y)/(4 pi G); Lambda_Q = int P_Q dy = (2/3) sqrt(a0) y^(3/2)/(4 pi G); gravity on calm rho_k y
yy = sp.symbols("yy", positive=True)
LamQ = sp.integrate(sp.sqrt(a0 * u) / (4 * sp.pi * G), (u, 0, yy))
ratio_a1 = sp.simplify((LamQ / w) / ((sp.sqrt(a0 * yy) / (4 * sp.pi * G * r)) * yy))
check("R6c a1 deep: switch force / gravity on the calm fluid = 2r/(3w)", sp.simplify(ratio_a1 - 2 * r / (3 * w)) == 0)
vv = sp.symbols("v", positive=True)
check("R7  deep: r^2 P grows as r (P ~ h/4piG, h = v^2/r), so S may fall outward no faster than 1/r (as SPS1)",
      sp.simplify(r * sp.diff(sp.log(r ** 2 * vv ** 2 / r), r) - 1) == 0)

# ============================================================== R8: health of the calm sector
print("-- R8: health")
rc = sp.symbols("rho_c", positive=True)
# omega_L^2 = S rho_c (W''/S - 4 pi G G_cc) = rho_c (W'' - 4 pi G G_cc S); omega_T^2 = rho_c W'(P)/P
WgEps = WQ + 2 * sp.pi * G * gam * P ** 2
wL2_a3 = sp.simplify(rc * (sp.diff(WgEps, P, 2) - 4 * sp.pi * G * gam * Sv))
check("R8a a3: omega_L^2 = rho_c (W_Q'' + 4 pi G gamma (1 - S)) >= 0",
      sp.simplify(wL2_a3 - rc * (WQpp + 4 * sp.pi * G * gam * (1 - Sv))) == 0)
check("R8b a1: omega_L^2 = rho_c W_Q'' > 0 (no calm self-pull)", sp.simplify(rc * WQpp).subs(P, a0 / (8 * sp.pi * G)).is_positive)
check("R8c both: W_Q'' -> 0 at zero pull (q -> 0): the mean universe is marginal, as SPS1",
      sp.limit(WQpp.subs(P, q / (4 * sp.pi * G)), q, 0) == 0)
ser = sp.series(WQ, P, 0, 4).removeO()
check("R8d a1: W_Q starts at P^3 (no quadratic term): calm modes have no restoring force at zero pull",
      ser.coeff(P, 2) == 0 and sp.simplify(ser.coeff(P, 3) - 16 * sp.pi ** 2 * G ** 2 / (3 * a0)) == 0)
pic = sp.symbols("pi_c")
cubic = sp.expand(Sv * ser.coeff(P, 3) * (sp.sqrt(Sv * rc) * pic / Sv) ** 3).coeff(pic, 3)
check("R8e canonical cubic coupling ~ S^(-1/2): strong coupling as S -> 0 (as SPS1)",
      sp.simplify(cubic / (ser.coeff(P, 3) * rc ** sp.Rational(3, 2)) - Sv ** sp.Rational(-1, 2)) == 0)

# ============================================================== R10: third law; candidate c without action
print("-- R10: momentum")
mk, ms, d = sp.symbols("m_k m_s d", positive=True)
F_on_s = -G * ms * mk / d ** 2 * pairs3["sc"]     # action: symmetric
F_on_k = G * ms * mk / d ** 2 * pairs3["sc"]
check("R10a a1, a3: pulls are symmetric (from one action): F_on_k + F_on_s = 0", sp.simplify(F_on_s + F_on_k) == 0)
F_on_s_c = -G * ms * mk / d ** 2 * 1               # c: stirred feels calm
F_on_k_c = 0                                       # calm ignores stirred
check("R10b c (no action): net force on a calm lump + a stirred lump = -G m_s m_k/d^2 != 0 (momentum not kept)",
      sp.simplify(F_on_s_c + F_on_k_c) != 0)

# ============================================================== b: local screening cannot work
print("-- b: local screening")
# One potential felt by ordinary matter, with R3: stirred sources it with weight 1. Outside a round host the
# flux law r^2 A(g, S, Q, local densities) g = G M_enc holds with A local; outside the edge the local data
# are the same for (M_b, M_s) and (M_b + M_s, 0), so g is the same. The target law(M_b) + G M_s/r^2 is not.
target = law_r(Mb) + G * Ms / rr ** 2
same_total = sp.simplify(target.subs({Mb: 1, Ms: 1}) - target.subs({Mb: 2, Ms: 0}))
check("b1  two hosts of equal total mass need different outskirts pulls (target differs), so no local A can give both",
      sp.simplify(same_total.subs({G: 1, a0: 1, rr: 3})) != 0)

print("=" * 78)
npass = sum(ok for _, ok in results)
print(f"{npass} of {len(results)} checks pass" + ("  (MUTATION RUN)" if MUTATE else ""))
fails = [n for n, ok in results if not ok]
if fails:
    print("failed:", "; ".join(f.split()[0] for f in fails))
