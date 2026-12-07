# FPP2 criteria: cheapest kill tests for FPP1's open cells O3-O6 (FROZEN; committed alone before any script or number)

Lane: steps 6-9 of the outside model's (Neon's) closure plan, relayed by the coordinating session while the owner is away
("swing all this"). Cells from `closure_2026_12_07/FPP1_first_principles_phase0/FPP1_AXIOM_MATRIX.md` section 5:
O3 Ricci-type covariant nonlocal, O4 Finsler, O5 metric-affine, O6 GRT (non-Lagrangian conserved vacuum tensor).
Id check: `ls closure_2026_12_07/` and `git log --all -- 'closure_2026_12_07/FPP2*'` show no FPP2; no file names it.

kappa = 1/2 FITTED (and 5.41). Footings never pooled: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2. Law:
g^2 / (a0 + g) = g_N, nu(y) = 1/2 + sqrt(1/4 + 1/y), y = g_N / a0. Form B, rule 6 and P9 stay ADOPTED. Not theory
closed. **Adopts nothing.** Neon's predicted outcomes are hypotheses under test here, not inputs.

**Scope rule.** A cell is CLOSED only for the representative named below. Each word says what it does not cover.
Words: **CLOSED** (the representative fails its kill line), **SURVIVES TO THE NEXT GATE** (it passes this lane's kill
line; nothing else is graded), **NOT EVALUABLE** (the computation cannot be completed as frozen, or its control fails).

---

## 0. Record check (done before freezing; no computation)

Grep of the record (FPP1, K19/PA6, NED*, CSM*, QX*, MG_ZERO, closure_2026_11_*, rebuild_2026_10_22, opus_48 reviews,
why_4_puzzle, sol61_push) for nonlocal-Ricci, Finsler/Randers/Bogoslovsky, Palatini/metric-affine/non-metricity, and
self-force/vacuum-tensor terms. Findings FPP1 did not list:

| cell | record item | what it says | carried? |
|---|---|---|---|
| O3 | `opus_48_extended_research/reviews/route3_nonlocal_slip/r3_part3_variation_and_deltaPhi.py` (June 2026) | Deser-Woodard scalar R f(box^-1 R): "a CONFORMAL/scalar-tensor source ... it MOVES Phi"; graded against a different target (pure slip with delta-Phi = 0 for a modified-inertia matter action), on the July relation | Not a word on the law's lensing. Its structural point (scalar-R terms enter as (g box - nabla nabla) U) is re-derived here, not carried |
| O3 | `opus_48_extended_research/reviews/COVARIANT_LENSING_NOGO_2026-06-17.md` | Bianchi-leg no-go for a covariant PURE slip | Different question (pure slip); not carried |
| O4 | `opus_48_extended_research/reviews/routeC_finsler/ROUTE_C_FINSLER_VERDICT_2026-06-17.md` | "OBSTRUCTED (as a covariant MI action)": ordinary F(x,y) is velocity-keyed and cannot carry mu(\|a\|/a0); the acceleration-jet Finsler has an Ostrogradski ghost; the published Berwald-Finsler MOND (Chang-Li) is MG whose lensing factor is "just a HYPOTHESIS" | **Carried** for Finsler-as-modified-inertia (OBSTRUCTED, July relation; structural). Not carried for the lensing test below, which it did not do |
| O5 | none | no Palatini / metric-affine / non-metricity result on the record (`W4_*` and `sol61` hits are kappa / 32 pi routes) | - |
| O6 | none | no self-force or vacuum-tensor momentum test (FA3 I4 "conserved phantom charge" is a history ratchet, not this) | - |

Literature (web search 2026-12-07, abstract level, PROVISIONAL): Deffayet, Esposito-Farese & Woodard, arXiv:1106.4984,
"Nonlocal metric formulations of MOND with sufficient lensing": purely metric, nonlocal, GR in the Solar System, MOND
force with enough lensing. Its construction uses a timelike vector built from box^-1 acting on a constant, i.e. it is
**not** a functional of the Ricci scalar alone. It is outside O3's representative and is named as uncovered.

No record result answers any of O3-O6 against the standing law. All four are computed.

---

## O3. Ricci-type covariant nonlocal

**Representative (the "R-channel" class).** S = S_EH[g] + W[g] + S_m[g, matter], with W any functional that depends on
the metric through the Ricci scalar R (through X = box^-1 R, Y = box^-1 (grad X)^2, R itself, and their functions), plus
its explicit sqrt(-g), contractions and box^-1. Two named members:
- **O3a** (Neon's): (c^4 / 16 pi G) sqrt(-g) f(X) R, X = box^-1 R, f smooth, f(Xbar) = 1 on the background.
- **O3b** (single box^-1 gradient, with a0 by hand): (c^4 / 16 pi G) sqrt(-g) l^-2 K(l^2 g^{mu nu} d_mu X d_nu X),
  l = c^2 / a0, K chosen so the dynamics follow the law.
Why representative: these are the Deser-Woodard / Maggiore RR-type scalar constructions, and Neon's named cell.

**Computation (sympy, static weak field, metric -(1 + 2 Phi) dt^2 + (1 - 2 Psi) dx^2).**
1. The leading variation of any R-channel W is (eta_{mu nu} box - d_mu d_nu) U with U = 16 pi G/c^4 x dW/dR. Solve the
   linear 00 and ij equations with a general U(x): read Phi, Psi, and Phi + Psi.
2. O3a: U = a X with a = f'(Xbar) at linear order. Read gamma = Psi/Phi and G_eff/G as functions of a; check whether
   any length or acceleration enters (dimensional check: the only constants are G, c and the number Xbar).
3. O3b: write U for this K, and estimate the explicit-metric terms (from sqrt(-g), g^{mu nu}, box^-1 at fixed R)
   against the U term at a Milky-Way-like point (M = 6e10 Msun, r = 8 and 50 kpc), both footings.

**Kill line.** CLOSED if Phi + Psi = 2 Phi_N exactly at leading order (sympy zero) for general U, and the explicit-metric
terms are below 1e-3 of the U term at both points. Then lensing sees baryons only while dynamics need nu > 1:
M_lens / M_dyn = 1 / nu, which is MGMI1's eta = 1 row (`closure_2026_12_07/MGMI1_mixed_gravity_inertia/RESULT.md`,
origin 782ca25ac0, KL2: KiDS-1000 lensing RAR Delta chi2 +694.2 / +719.1 vs line 4). That row is **carried, not
recomputed**. For O3a also: CLOSED if the dynamical boost is r-independent (no flat curves) or |gamma - 1| > 2.3e-5
(Cassini) whenever the boost exceeds 1e-3. SURVIVES TO THE NEXT GATE if Phi + Psi != 2 Phi_N at leading order.
**Not covered:** Ricci-tensor or Einstein-tensor nonlocal terms (Maggiore RT, box^-1 G_{mu nu}), and preferred-frame
constructions built from box^-1 1 (Deffayet-Esposito-Farese-Woodard 2011). Those stay OPEN; this lane gives them no word.

**Controls.** a = 0 / U = 0 returns GR (Phi = Psi = Phi_N). The f(R) check: a massive-scalar U reproduces the textbook
f(R) weak field Phi = Phi_N (1 + e^{-mr}/3), Psi = Phi_N (1 - e^{-mr}/3) (U treated in Fourier space).
**MUTATE (O3).** Replace the conformal stress by a pure 00 source of the same size: Phi + Psi must then differ from
2 Phi_N (the check must be able to read SURVIVES).

## O4. Finsler

Carried from the record: Finsler as **modified inertia** is OBSTRUCTED (route C, above). Tested here: Finsler geometries
that reproduce the law on slow circular orbits, for lensing and GW speed.

**Representative O4a (null-cone-sharing, Bogoslovsky type).** F^2(x, y) = A(x, y) a_{mu nu}(x) y^mu y^nu, A > 0 and
homogeneous of degree 0 in y (Bogoslovsky's (b.y)^{2b} (a(y,y))^{-b} is a member; position-dependent A allowed). Slow
bodies feel the law through A (and a share through a). Light and GWs: perturbations and null curves of F, i.e. of a.
**Representative O4b (Randers).** F = sqrt(-a(y,y)) + b_mu y^mu with static b = b_0(x) dt; b_0 carries the law's extra
potential for slow bodies. Light: (i) on a's null cone, or (ii) on F's null cone; both printed.

**Computation.**
1. Sympy: Euler-Lagrange equations of F^2 = A a(y,y) on a null curve of a, with A depending on y: show they equal a's
   null geodesic equations up to a term proportional to a_{mu nu} y^nu (reparametrisation) only. Checked for a general
   2+1 static metric and a general degree-0 A.
2. Then lensing = a's metric. Case alpha (a = GR of baryons): M_lens / M_dyn = 1 / nu. Case beta (a carries a share
   eta of ln nu): M_lens / M_dyn = nu^-eta, MGMI1's family. Printed: spherical 1/nu at y = 0.01, 0.1, 1; and a Kuzmin
   disc (M = 5e10 Msun, scale a_K = 3 kpc), M_dyn(R) = v_c^2 R / G (law on circular orbits in the plane) against the
   projected baryonic mass in a circular aperture R, face-on and edge-on, R = 6, 15, 30, 60 kpc, both footings
   (information; the kill is the carried KiDS row).
3. GW: O4a |c_GW / c_gamma - 1| (both on a's cone). O4b (ii): the shift of F's null cone, about b_0^2 / 2, with b_0 =
   Phi_extra / c^2 from the law for M = 1e11 Msun at r = 50 kpc and 1 Mpc, against GW170817's 1e-15; and the gauge check
   (b_0 -> b_0 + const leaves slow-body dynamics unchanged but moves F's null cone).

**Kill line.** O4a: CLOSED if step 1 holds (sympy zero) and the lensing ratio is 1/nu (case alpha) or nu^-eta with
eta >= 0.01 (case beta), because MGMI1 rejects every eta >= 0.01 on KiDS (Delta chi2 +8.84 / +7.44 at eta = 0.01,
carried); eta = 0 means A is trivial for slow bodies, i.e. a Riemannian theory (form B's cell or AQUAL), not Finsler.
O4b: CLOSED if under (i) and (ii) light's deflection is set by a to better than 1e-3 of the law's boost (then case
alpha). If (ii)'s null-cone shift is gauge-dependent, it is printed as **ill-defined**, not as a GW fail.
**Not covered:** Berwald-Finsler field-equation MOND (Chang-Li), whose lensing factor the record calls a hypothesis; no
word. Finsler spacetimes whose null cone differs from a's at O(Phi/c^2) by construction (other than Randers) are not
graded.
**Controls.** A = 1, b = 0: GR geodesics. **MUTATE (O4).** F^2 = A a(y,y) + B (u.y)^2 (a term that does not vanish on
a's cone): step 1 must read NOT EQUAL.

## O5. Metric-affine

**Representative O5a (Palatini f(R), matter coupled to g only).** Independent torsion-free connection; S =
(1/2 kappa) int sqrt(-g) f(g^{mu nu} R_{mu nu}(Gamma)) + S_m[g]. Why: the standard metric-affine MOND candidate class
and the base of Ricci-based gravities.
**Computation.** Sympy: the trace equation f'(R) R - 2 f(R) = kappa T for general f; in vacuum (T = 0) R = R_0 is a
root, f' constant, the connection is Levi-Civita of g, and the metric equation is G + Lambda_eff g = 0. Number: the law's
excess g - g_N at r = 50 kpc outside a point mass M = 1e11 Msun against the largest Lambda_eff term Lambda c^2 r / 3
(Lambda = Planck value 1.1e-52 m^-2), both footings.
**Kill line.** CLOSED if the vacuum reduction is exact for general f (sympy) and the excess the law needs exceeds the
Lambda term by > 10x. **Not covered:** Ricci-based gravities beyond f(R) (EiBI etc.; literature says vacuum = GR as well,
not graded here), projective-non-invariant or torsionful couplings to matter.
**Representative O5b (dynamical connection: symmetric-teleparallel f(Q), coincident gauge, Cartesian coordinates).**
Why: its connection is flat but not Levi-Civita and Q is first-derivative quadratic, so f(Q) is the metric-affine route
to an AQUAL-type non-analytic kinetic term.
**Computation.** Sympy, static, quadratic order in h (all 10 components functions of x, y, z): Q_2, then the
Euler-Lagrange equations of f(Q_2) + matter (-rho Phi). (1) GR control f = Q: must give nabla^2 Phi = 4 pi G rho and
Phi = Psi; sign of the action fixed by this control. (2) Linear spectrum around Minkowski with f'(0) != 0: the quadratic
action is f'(0) x STEGR (no new propagating mode at linear order: Neon's ghost check). (3) Non-linear f: insert the
isotropic ansatz h_00 = -2 Phi, h_ij = -2 Psi delta_ij and check all ten equations, including off-diagonal ij; if the
isotropic ansatz fails, repeat with the general static spherical form h_ij = -2 Psi delta_ij + B(r) n_i n_j.
**Words O5b.** SURVIVES TO THE NEXT GATE if a static solution exists with Phi = Psi (gamma = 1) and a modified Poisson
equation of AQUAL form (then it inherits AQUAL's record rows K8 canonical G10b and K15 unscreened Solar System, as form
B's static limit does). CLOSED if a consistent static solution exists and Phi + Psi = 2 Phi_N (lensing unboosted). NOT
EVALUABLE if no consistent static solution exists in this gauge (other connection branches are then needed; a gauge
choice is not a closure). Strong coupling and non-linear ghosts are not graded.
**Neon's thin-disc sign test** (d_z^2 Phi_N in g_R(R, 0)) is graded only if O5b SURVIVES; for O5a the extra force is
zero outside matter, so it is moot.
**Controls.** f = R (O5a) and f = Q (O5b) return GR. **MUTATE (O5).** O5a: metric f(R) (connection = Levi-Civita),
where the trace equation is 3 box f' + f' R - 2 f = kappa T: the vacuum check must read NOT GR. O5b: drop the
Q_alpha Qtilde^alpha term from Q: the GR control must fail.

## O6. GRT: conserved vacuum tensor from the law's phantom density

**Representative O6a (field phantom).** T^{mu nu}_vac = rho_ph u^mu u^nu + sigma^{ij} (static, comoving with baryons),
rho_ph = (1 / 4 pi G) div[(nu(|g_N| / a0) - 1) g_N], with g_N the Newtonian field of all baryons; sigma^{ij} the
hydrostatic stress that makes nabla_mu T^{mu nu}_vac = 0, entering gravity only at post-Newtonian order. Newtonian order:
nabla^2 Phi = 4 pi G (rho_b + rho_ph).
**Representative O6b (per-body phantom).** rho_ph = sum over bodies of each body's own spherical phantom halo (the
law applied to each body's own g_N). Why both: they are the two ways "the law's phantom density" is read in the record's
halo language; Neon's test applies to both.
**Computation.** Two unequal Plummer spheres, M_A = 5e10 and M_B = 5e9 Msun, softening 2 kpc, separation d = 40 kpc,
both footings. O6a: 3-D grid (128^3 cells in a 200 kpc box, zero-padded FFT for g_N and for the curl-free part of
nu g_N), F_net = sum rho_b grad Phi over the grid, ratio R6 = |F_net| / |F_on_A|. O6b: the same F_net with each body's
phantom field taken analytically (spherical), plus the point-mass form G M_A M_B / d^2 [nu(y_B) - nu(y_A)].
**Controls.** KN0 (nu = 1, Newton): R6_Newton is the grid floor; must be < 1e-3, else the O6a word is NOT EVALUABLE.
KN1: F_on_A from the grid agrees with the direct Plummer-pair force to 2 % in the Newton run. Hydrostatic stress:
check that sigma solving d_j sigma_ij = rho_ph d_i Phi exists (always, static) and print |sigma| / (rho_ph c^2) as the
post-Newtonian suppression.
**Kill line.** CLOSED if R6 > 0.01 and > 10 x R6_Newton (a net self-force). SURVIVES TO THE NEXT GATE if R6 <= 0.01. A
SURVIVES for O6a will be stated with what it means: at Newtonian order O6a is QUMOND (a Lagrangian theory), so the cell
is distinct from MG only at post-Newtonian order, which is not graded; QUMOND's record rows (K8, K15) apply.
**MUTATE (O6).** O6b is itself the mutation of O6a (per-body, not field); in addition a run with M_B = M_A must give
R6 near the floor for O6b (equal masses cancel), so the script can tell a real self-force from grid noise.

---

## By-hand expectation (written before any script, so it can be wrong in public)

O3: CLOSED (conformal channel leaves Phi + Psi = 2 Phi_N; O3a has no scale). O4: CLOSED for O4a and O4b (light follows
a). O5a: CLOSED (vacuum = GR + Lambda). O5b: unsure; I expect the off-diagonal equations to fail for non-linear f in
Cartesian coincident gauge (NOT EVALUABLE), with gamma = 1 if it is consistent. O6a: SURVIVES (QUMOND conserves
momentum; Neon's predicted kill does not fire). O6b: CLOSED (R6 of order |nu(y_B) - nu(y_A)| / nu(y_B)).

## Lean

`FPP2.lean` certifies the graded comparisons as printed (decide, the record's pattern); `FPP2_MUTATE.lean` states one
planted false comparison per graded number set and must fail. Outputs `fpp2.out` / `fpp2.json`, MUTATE twin
`fpp2_MUTATE.out` / `fpp2_MUTATE.json` (exit 1 if any MUTATE does not bite).
