# 1. The theory, from scratch (state of 2026-11-29)

Written for a reader with no prior context. Every statement points at a file under `sources/`; where this page and a
lane file differ, the lane file is right. Pairs of numbers are canonical / alt, the record's two footings, never
averaged. kappa = 1/2 and the share 5.41 are FITTED. Nothing here says the data favour the framework over LCDM.

This is a modified-gravity framework built during 2026 by one independent researcher with AI assistance. It is public as
working papers on Zenodo and is not peer reviewed. Its own record says it is **not a closed theory**: two constants are
fitted, and two of its six rules are rules, not solutions of its action.

## 1.1 The observational starting point

Galaxies rotate faster than their visible mass allows. In disc galaxies the observed acceleration g depends only on the
Newtonian acceleration of the visible matter, g_N, through one relation with one acceleration scale a0 of about
1e-10 m/s^2 (the radial acceleration relation, as in MOND). The framework takes that relation as physics and adds one
claim: **a0 is set by the dark energy.**

## 1.2 The law and its scale

- **The law:** g^2 / (a0 + g) = g_N, that is g = [g_N + sqrt(g_N^2 + 4 g_N a0)] / 2. In field form,
  div[ mu(|grad Phi| / a0) grad Phi ] = 4 pi G rho_b with mu(x) = x / (1 + x).
- **The scale:** a0 = kappa c sqrt(G rho_DE) with **kappa = 1/2, FITTED**. With kappa = 1/2 this is the identity
  Lambda = 32 pi a0^2 / c^4. A Lean proof in the record shows kappa is not derivable from the programme's premises
  (PAPER70, Conventions).
- **Two footings**, reported side by side and never pooled:
  - canonical a0 = 9.3603e-11 m/s^2. The dark-energy density alone sets the scale.
  - alt a0 = 1.1312e-10 m/s^2. The total density sets the scale, a0 = c H0 / sqrt(32 pi / 3).
  - In SI, checked for this handoff and not a lane number: the canonical value corresponds to
    rho_DE = 4 a0^2 / (G c^2) = 5.842e-27 kg/m^3 and Lambda = 1.0904e-52 m^-2; the alt value is reproduced by
    H0 = 67.4 km/s/Mpc.
- If the dark energy evolves, a0 evolves with it: a0(z) proportional to sqrt(rho_DE(z)).
- **A length used everywhere:** r_M = sqrt(G M_b / a0), the radius at which the Newtonian field of a baryon mass M_b
  equals a0. Around a point mass the law's extra ("phantom") mass inside x r_M is
  X(x) = (sqrt(1 + 4 x^2) - 1) / 2 in units of M_b. It grows without limit: X(60) = 59.50.

## 1.3 The fields and the action ("v3s", the screened khronon action)

Fields: the metric g; **one clock field tau** (a khronon: it picks a preferred slicing of spacetime, with unit normal
n_m = -d_m tau / Q); and **a polarization vector P** on the clock's slices (n.P = 0). Matter couples to the metric only.

Definitions (PAPER70, section "The action, in Legendre form"):

- Q = sqrt(-g^{mn} d_m tau d_n tau), which is 1 / lapse in unitary gauge
- h_mn = g_mn + n_m n_n; l = ln Q; A_m = n^n nabla_n n_m = -h_m^n d_n l (the clock's acceleration)
- D_m = h_m^n d_n; Pi = nabla_m P^m - P^m A_m; Pi_+ = max(Pi, 0)
- Units c = 1 and K = 4 pi G unless stated. PAPER70's Conventions line gives the factors of c.

The operative Lagrangian density (PAPER70 Eq. A, which corrects the printed form in PAPER68):

    L / sqrt(-g) = [R - 2 Lambda + 2 mu_K^2 (Q - 1)^2] / (4K)  +  P^m A_m  -  W(K|P|)  -  gamma_L F(Pi)  +  lambda n^m P_m
    W(p) = (a0^2 / K) [ -p/a0 - ln(1 - p/a0) ],      gamma_L = K L_*^2 / 2

- **P^m A_m - W** is a Legendre form. Maximising over P gives (a0^2 / K)[u - ln(1 + u)] with u = |A| / a0, attained at
  K|P| = a0 u / (1 + u). This is what gives the law where the clock stands still around baryons.
- **mu_K^2 (Q - 1)^2** is the dust term. Where the clock free-falls it behaves as pressureless matter. mu_K is the dust
  stiffness, an inverse length.
- **gamma_L F(Pi)** is the screening stiffness. Adopted form (owner decision, 2026-11-07): F(Pi) = b^2 f(Pi / b) with
  b = rho_DE, so no new constant; f(q) = (122363904 / 44610575) q^6 for q <= 1/2, f(q) = q^2 / 2 for q >= 1, and a C^4
  convex blend between. It screens the law in the Solar System and in wide binaries. Power 6 is admissible, not forced.
- **lambda** is a Lagrange multiplier enforcing n.P = 0.

Field equations (PAPER70, certified against a direct Euler-Lagrange variation; largest relative residual 1.2e-40):

    (E1)  n^m P_m = 0
    (E2)  (1 + gamma_L Pi_+) A_m + gamma_L D_m Pi_+ = K W'(K|P|) Phat_m
          lambda = (1 + gamma_L Pi_+) n.d ln N_lapse + gamma_L n.d Pi_+   (N_lapse: the ADM lapse of the clock's leaves)
    (E3)  nabla_m [ n^m rho_Q - lambda P^m / Q ] = 0
          rho_Q = nabla_m[(1 + gamma_L Pi_+) P^m] / Q + mu_K^2 (Q - 1) / K
    (E4)  G_mn + Lambda g_mn = 2K (T^mat_mn + T^Q_mn + T^W_mn + T^P_mn)

with the three stress tensors written out in PAPER70. With the adopted blend, Pi_+ is read as F'(Pi) throughout. (E5)
matter is minimally coupled. The energy density seen by the foliation is
n^m n^n T_mn = (mu_K^2 / 2K)(Q^2 - 1) + W + Pi + gamma_L F.

What the equations give, exactly (PAPER70, "3+1 form, reductions and solutions"):

- **(E3) is a conserved current.** This is the theory's one conserved charge. At Newtonian order the record writes it
  N = mu_K^2 h / K + div P (this N is the charge, not the lapse N_lapse of E2), with d_t N + div(N v) = 0: a dust part and a held (polarization) part.
- **FRW with P = 0:** dust-like, rho proportional to a^-3 (1 + w_0 / a^3).
- **Static, weak field, gamma_L = 0:** div[mu(|grad Phi| / a0) grad Phi] + mu_K^2 Phi = 4 pi G rho_b, with the two
  metric potentials equal.
- **Spherical, mu_K = 0:** the law, g_N = g^2 / (g + a0) (Lean).
- **3+1 form:** P and the lapse carry no time derivatives, so their equations are constraints on each slice. The tensor
  principal part is GR's, so gravitational waves travel at c.
- **Static slaving** (no-go theorem, hypothesis H3): in a static region, wherever gamma_L = 0 or div P < 0,
  K P = a0 g / (a0 + |g|) with g the local total field. mu_K does not appear.

## 1.4 The six rules of form B

Form B is the version the record closes on (PAPER72, "The a0 law with cold dark energy counted once").

1. **Fields.** As in 1.3.
2. **One conserved charge.** The universe carries **X = 5.41** units of it per unit of baryon mass, **FITTED** to the
   CMB's acoustic peaks. In the action it is an integration constant.
3. **Falling clock = cold dust.** Where the clock free-falls with the expansion, P = 0 and the charge is pressureless.
   This is the cold component of cosmology (CMB peaks, growth, structure). The record calls it **cold dark energy**: a
   gravitating field component, never a particle.
4. **Standing clock = the law.** Where the clock stands still around baryons, its own equations give the law, and the
   halo is the charge itself: an isothermal halo with sigma^2 = (1/2) sqrt(G M_b a0) that gravitates and lenses like
   mass.
5. **Counted once.** A halo is made of the charge its region brought in. For a galaxy: the dust inside the Lagrangian
   sphere of its turnaround shell, **59.5 M_b** at every mass. For a hot system (group, cluster): 5.41 times the
   baryons that fell in. A body that brought no charge (tidal debris) has no halo. The hot branch is a rule, not a
   solution of the action.
6. **The joint.** How a falling clock becomes a standing one. **NOT DERIVED.** On 2026-11-29 the owner adopted a text
   for it as a postulate, not as a solution of the action and not as a pass:

   > In a system slower than v*(z) the cold component is the law's own halo, unscaled, inside the third caustic of the
   > clock's infall, R_3. Outside R_3 the rest of the system's share keeps the reference layout's shape. A system faster
   > than v*(z) keeps the reference layout at every radius.

   The junction is exact (lane XJ1): for r <= R_3 the mass is the law's; beyond it the mass is the baryons plus the
   law's cold halo at R_3 plus t times the reference's cold mass between R_3 and r, with t fixed by the system's
   turnaround mass. R_3 is the largest radius reached by shells of the clock that have passed the centre at least three
   times.

The owner confirmed the adoption later the same day, after being told four things that count against the rule (the
weak-lensing amplitude row reads as a fail with the exact junction; the matter-power row has no verdict on alt; the
older matter-level forest gate fails on alt; the layout that conserves charge at the junction fails the forest):
`closure_2026_11_29/OWNER_DECISION_2026-11-29b_RULE_6_STANDS.md`.

The record's own one-page statement of the form as adopted, with every quoted phrase audited against its file:
`closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md`. Rule 6 as adopted, and what it leaves
failing: `closure_2026_11_29/OWNER_DECISION_2026-11-29_RULE_6_THIRD_CAUSTIC.md`. The rule's gates:
`closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/COMPLETED_FORM_V2_CANDIDATE.md`.

What comes from the action and what does not (FORM6, section 3): the law where the clock stands, cold dust where it
falls, and the conserved charge come from the action. The hot branch of rule 5 and the whole of rule 6 are rules. The
adopted layout is drawn, not delivered: the clock's own flow delivers 1 to 7 % of the charge the layout needs, and 2 to
12 % even when the patch is seeded with the cosmological share (lane CSD1), and the layout that does conserve charge at
the junction FAILS THE FOREST (lane BJ1).

## 1.5 Every number in the theory

| number | value (canonical / alt) | status |
|---|---|---|
| kappa | 1/2 | FITTED. Measured, on one H0 convention: 0.450 +- 0.073 from the baryonic Tully-Fisher zero point, 0.58 +- 0.18 distance-free, 0.417 +- 0.095 combined (`STANDING.md` lines 400-405; the older 0.465 +- 0.076 mixed two H0 values and is superseded) |
| X, the share | 5.41 | FITTED |
| v*(0); v*(z) = v*(0) H0 / H(z) | 668.5 / 807.9 km/s, from a0 / (10 (1 + X) H0) | ALGEBRAIC SPEED INTERSECTION of two speed relations; not a derived switch |
| k, the caustic of rule 6 | 3 | AN INTEGER CHOSEN BY LOOKING (rotation curves allow 2, 3 and 4; the forest was run for 1, 2 and 3) |
| R_fold, R_2, R_3 | R_2 = 0.68 R_fold and R_3 = 0.535 R_fold today; for example 186, 127, 99 kpc at log M_b 10.825 | TAKEN FROM A LANE'S CONSTRUCTION (FLD1's shells); not derived from the action |
| the fair share per kept baryon | 59.49 / 59.50 M_b | 5.41 per baryon brought, written per retained baryon (retention F_b = 0.0909) |
| mu_K, the dust stiffness | at least 198 per Mpc by z 3400 and 8.89e6 per Mpc at BBN; at most 1.00 / 0.765 per Mpc in KiDS wells and 7.08 / 5.62 in SPARC wells | one constant cannot do both: the gap is a factor 8.9e6 / 1.2e7 |
| L_*, the screening length | set so the Solar System and wide binaries are screened | a constant of v3s |

## 1.6 Words the record uses

- **Clock, khronon:** the field tau. **Falling:** moving with the cold flow. **Standing, held:** at rest around
  baryons, with the charge carried by div P.
- **Fold:** where the clock's flow lines first cross (a caustic). **k-th caustic, R_k:** the largest radius reached by
  shells that have passed the centre at least k times. R_1 is R_fold.
- **Charge, share, supply:** the conserved N of (E3); 5.41 per baryon in the universe; what a galaxy's patch can
  deliver, 59.49 / 59.50 M_b.
- **Phantom:** the extra mass the law implies beyond the baryons, X(x) of 1.2.
- **Reference layout:** the cold component arranged as in an N-body-calibrated, self-gravitating gathering; what the
  cold dust does if nothing switches it.
- **Counted once:** the Poisson source is rho_b + N_total. The halo is the charge; it is not added on top of the law.
- **Delivery, the joint, the second law, rule 6:** names for the same missing piece.
- **Cell:** a test case. The joint lanes use log M_b 9.4 / 10.45 / 11.5 (some add 10.7, 10.9), z 0 / 0.3, k 2 / 3.
- **Lane:** one self-contained piece of work with an id (for example AEK1). **Criteria frozen:** written and hashed
  before any number. **POST HOC:** decided after seeing numbers; kept apart. **Known answer:** a case the code must
  reproduce. **MUTATE, wrong twin:** a deliberately broken copy that must fail. **Gate:** a pass line fixed in
  advance. **Blind:** rebuilt by a session that had not seen the first build's numbers.
- **Verdict words** are printed in capitals and are exact: for example EMPTY, NO CONSTRUCT, NOT CONSTRUCTIBLE,
  NO VERDICT (the test could not decide; not a fail), NOT EVALUABLE (the test could not be run as frozen; not a fail).
- **KiDS, SPARC, the forest:** the weak-lensing survey used for galaxy lensing profiles to 1-3 Mpc; the rotation-curve
  sample of 175 galaxies; the Lyman-alpha forest flux power, which limits small-scale structure at z 2.2 to 4.4.

## 1.7 What works and what fails

See `04_OTHER_OPEN_PROBLEMS.md`, which gives the scorecard with source lines.

## 1.8 Public papers (Zenodo DOIs)

- PAPER67, the law and its failure record: 10.5281/zenodo.23968171
- PAPER68, the screened khronon action: 10.5281/zenodo.23990944
- PAPER69, closure by verdict: 10.5281/zenodo.24025170
- PAPER70, the field equations: in `sources/qwen_claude_field_theory/papers_2026/`
- PAPER72, form B: v1.0 10.5281/zenodo.24106867; latest v1.7 10.5281/zenodo.24249046
- The elimination note, "What Builds the a0 Law's Standing Halo?": v1.3 10.5281/zenodo.24465082
- "One Field, One State": 10.5281/zenodo.24464123
- The energy ledger of the conversion: v1.1 10.5281/zenodo.24410498
- The mutation search of 23,806 switch keys: 10.5281/zenodo.24410422
- The closure note on early black holes, the second law and the amount wall: v1.2 10.5281/zenodo.24406486
- "Form B in One Lean File" (86 machine-checked theorems; mathematics, not physics): 10.5281/zenodo.24405901
- **The no-go note, "A No-Go for the Counted-Once Halo of a Conserved Cold Field": v1.2 10.5281/zenodo.24651726**
  (concept DOI 10.5281/zenodo.24504172)

kappa = 1/2 FITTED. Rule 5 and rule 6 are rules, not solutions of the action. Not theory closed.
