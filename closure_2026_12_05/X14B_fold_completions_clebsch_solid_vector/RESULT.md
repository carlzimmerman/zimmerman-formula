# X14B RESULT: every pasted fold completion FAILS in the form graded (2026-12-05)

A grading lane. It adopts nothing, changes no gate word and is not a derivation of rule 6. kappa = 1/2 and 5.41
FITTED. Footings never pooled: every word below is the same on canonical and alt; numbers that differ are given as
canonical / alt. Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field component, never a particle.

- Order on record: INVENTORY.md (cc54baccb3); FROZEN_CRITERIA.md alone (55cc483580); DEPARTURES D1 alone (bdc806de9d);
  code (e068c9b7af); graded outputs (02930b65d7); a wording-only rerun (9180e3f7ec).
- Run: `PYTHONHASHSEED=0 OMP_NUM_THREADS=1 nice -n 17 python3 x14b_grade.py`: 20 / 20 checks, exit 0, 9 s, 0.11 GB.
- Machinery: X14's `disp`, `to_Mth`, `chi`, `exponent_table`, `aqual_point` and C1 window, copied with line provenance
  (importing X14 runs it and overwrites its outputs).

## Known answers, twin and mutations (all hold)

| check | result |
|---|---|
| KA1 X3 B1-S (X14 R0) | residual 0 on both sides of the switch |
| KA2 X14 C1 window | beta_min 1.9935e-6 / 2.1976e-6; beta_max 1.0049e-5 (0.1 per Mpc), 1.1168e-4 (0.03): equal to X14's JSON |
| KA3 X14 C3 row | same grades; Mach_min 311.4 / 280.0; q_K 0.01657 / 0.01648 |
| KA4 X14 C5 row | omega^2 = rho0 (k^2/chi - K) + nu^2 k^4/4, residual 0; n = 4 both signs; Q_nu = nu^2/(8 z^2); same grades |
| KA5 X14 C7 row | same grades; c_T^2 = 1/(1 - c13) re-derived: the aether terms on a TT wave are exactly (c1 + c3) K_ij K^ij |
| T1 twin, a planted 100 km/s isothermal pressure (Jeans length 593 kpc at the 156 kpc phantom) | n = 2 both signs, subsonic at all five fold locations: it halts the fold in FT; N-web 100 > 13 km/s: N FAILS. As required |
| M1 a sourced Clebsch alpha | vorticity generated from alpha = 0: K bites |
| M2 C1 at 0.1 per Mpc | window non-empty (X14), empty at P9 |

## The extended class table

Columns as X14 (`rebuild_2026_10_22/X14_caustic_completion/README.md:39-49`), plus F, K, N. "Sym" means planar and
spherical flows, which have zero curl for every class (check K-sym), so no vorticity mechanism can act in X14's FT folds.

| class | new constant | P1 | P2 | P3 large-k omega^2 | P4 DOF | P5 GW | P6 health | FT | F slicing | K vorticity | N window | word |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **C10** Clebsch clock | none (alpha, beta only inside n) | PASS | PASS | n = 0 as the adopted action; Clebsch modes omega = 0 | **4 (FAIL)**: (beta, alpha) is one extra canonical pair ({pi_alpha, pi_beta - alpha pi_tau} = pi_tau) | PASS | PASS in the vorticity-free sector | **FAIL** (n = 0; vorticity is zero before the fold) | SLICING WHILE IRROTATIONAL: V ^ dV = d tau ^ d alpha ^ d beta | **NEVER BEFORE A FOLD**: alpha, beta are carried by the conserved current, so d alpha ^ d beta = 0 is transported | PASS (no constant) | **FAILS (P4; FT)** |
| **C11** label triplet (solid) | c_T (mu_s = 3/4 rho c_T^2) | PASS-WITH-BOUND | PASS-WITH-BOUND | n = 2, c_L^2 = 4/3 c_T^2 > 0 both signs | **5 (FAIL)** | **FAIL as frozen**: shear gives the graviton a mass (m_g^2 = 32 pi G mu_s s2 / c^2, s2 = 2/3), so the group speed goes to 0 as k -> 0; at the N-gal edge m_g = 3.9e-37 eV, \|c_T/c - 1\| at 100 Hz = 4.5e-49 | PASS | COND; window empty | NO SLICING once it rotates (J ^ dJ = -2 Omega for rotating labels); then I1 applies: ILL-POSED WHERE n TWISTS | **GENERATED BEFORE A FOLD** by shear (second order, exact counterexample); fluid limit NEVER; zero in Sym | **FAIL**: needs c_T >= 64.78 km/s at the folds, allows <= 11.26 km/s on the z 2 web | **FAILS (P4; P5; F; N)** |
| **C7'** Maxwell unit vector | c_omega | PASS-WITH-BOUND | PASS-WITH-BOUND | - (as C7) | **5 (FAIL)**, spin-0 degenerate (c123 = 0) | PASS, exactly (F = du is metric-free and zero on u = -dt) | FAIL: degenerate spin-0; stiffness on a twisting frame | **FAIL** for the claimed spin-up (zero in Sym) | SLICING WHILE IRROTATIONAL; K drives the twist, so **ILL-POSED WHERE n TWISTS** | **GENERATED BEFORE A FOLD**: the u-equation's curl is sourced by d_t curl P, and the law's P has a curl off symmetry | one constant; not evaluated (P4 and FT first) | **FAILS (P4; P6; FT; F)** |
| **C5'** Mexican-hat complex clock | m (phase scale, D1), lambda_Phi rho_0^4 / mu_K^2, rho_0 | PASS-WITH-BOUND after mu_K -> mu_K/2 | PASS-WITH-BOUND | n = 2, coefficient about varepsilon/2 (the dust charge); a k^4 band only for m^2 << k^2 << m^2/sigma; all vanish at zero charge | **4 (FAIL)** | PASS | **FAIL**: the quadratic form is proportional to the dust charge (degenerate at 0, ghost below); gradient-unstable unless lambda_Phi > 2 mu_K^2 (1 + varepsilon)/(K rho_0^4 s^2) | **FAIL** (zero-charge fold F2 untouched) | SLICING where rho > 0 (n is a phase gradient); none at nodes and current reversals | NEVER while rho > 0; only at amplitude zeros | **FAIL**: every speed <= c sqrt(varepsilon); at the folds varepsilon = 2.5e-23 to 5.1e-21, c_eff <= 0.02 m/s, for every value of the constants | **FAILS (P4; P6; FT; N)** |
| **C1 at P9** (= C1-free) | beta | PASS | PASS | n = 2, B(M_theta - 1) > 0 | 3 | PASS | **FAIL at P6(c)**: beta_max(P9) = 1.005e-25 | COND; window **empty** | SLICING | NEVER (a gradient) | **FAIL**: [2.0e-6 / 2.2e-6, 1.0e-25] empty; a window needs mu_K <= 0.2245 / 0.2138 per Mpc | **FAILS (P6; FT; N)** |
| **C1-L** (a) alpha theta^2 | the partner D that makes alpha from gamma_L, and its number | PASS | PASS | as C1 | 3 | PASS | FAIL at P6(c) for beta = 2 and for 2 K rho_DE L*^2 | COND; window empty; see beta below | SLICING | NEVER | **FAIL** (a choice of D enters; window empty) | **FAILS (P6; FT; N)** |
| **C1-L** (b) gamma_L F(Pi + c theta) | c (the coefficient of theta) | **FAIL**: the clock is sourced by -gamma_L c d^2 F'(Pi) inside the screen | FAIL (Cassini, planets, 21.7 / 22.9 pc floor NOT CHECKED) | beta_eff = (c K L*)^2 f''(Pi/b): zero at P = 0 | 3 | PASS | quadratic-branch values below beta_max only for the rho_DE^2 reading | COND; window empty | SLICING | NEVER | **FAIL** | **FAILS (P1; FT; N)** |

**C1-L's beta, by reading (L* = 25 pc; canonical / alt):**

| reading | beta | subsonic at all folds? | IR band at P9? | min Mach at the folds |
|---|---|---|---|---|
| (a-i) D = 1/(K L*)^2 (L* drops out) | 2 | yes | no (25 orders over) | 4.0e-4 / 4.3e-4 |
| (a-ii) D = rho_DE / K | 6.5e-17 / 9.5e-17 | no | no | 3.5e4 / 3.1e4 |
| (b) quadratic branch, c = a0/(K c^2) | 6.5e-19 / 9.4e-19 | no | no | 3.5e5 / 3.1e5 |
| (b) quadratic branch, c = rho_DE L* | 1.1e-33 / 2.2e-33 | no | yes | 8.8e12 / 6.4e12 |

At the 21.7 / 22.9 pc floors the betas scale as L*^2 or L*^4 and nothing changes. No reading lands in a window, because
at P9 there is none.

## The three new tests, one line per class

- **F (slicing).** C10, C11, C7': a slicing only while the flow is irrotational; where it twists, I1's tilted-slice
  algebra holds unchanged (discriminant (1 - B w^2)^2 - 4 A kappa^2 w^2 - 4 A M^2 w^4, residual 0), so the stiffness is
  ill-posed there. C5': a slicing wherever the amplitude is non-zero. C1 classes: always a slicing.
- **K (vorticity before a fold).** C10: never (Lie transport by the conserved current, until that current stops being a
  forward flow, at a fold or a zero of the charge). C11: generated by shear at second order; the fluid limit keeps
  Kelvin. C7': generated at linear order by the law's own polarisation in moving non-symmetric systems. C5': only at
  amplitude zeros. C1 classes: never. In X14's planar and spherical folds, never, for every class.
- **N (no new scale).** C10 is the only class with no constant, and it does nothing at the fold. C11 (c_T), C7'
  (c_omega), C5' (m, lambda_Phi, rho_0) and C1 (beta, or C1-L's partner D) each add one or more. Every window computed
  is empty. A pressure with c^2 proportional to rho^(gamma - 1) opens a window only for gamma >= 2.12 / 2.08, which is
  stiffer than the stiffness's own rho^2 law (gamma = 2): the record's "one length" line, as a family.

## Coordinator items

- **C1-free (i) "no extra degrees of freedom": holds.** One omega^2 root plus two tensor modes, 3, matching DOF1's count
  for the adopted action. The scalar's Minkowski omega = 0 Jordan pair becomes, at zero charge,
  omega^2 = B k^2 [(M_theta - 1) k^2 - M_theta mu_K^2] / (k^2 + M_theta mu_K^2). At M_theta = 1 this is
  -B k^2 mu_K^2 / (k^2 + mu_K^2): an unstable band with rate up to sqrt(B) mu_K. That is X14's IR band, and at P9 it is
  what empties the window. There is no k^4 branch: the term is acoustic (n = 2), not dispersive.
- **C1-free (ii) "a smooth virialized core": NOT DECIDED.** X14 graded this class's fold removal as linear and subsonic
  (COND). No nonlinear planar or spherical solver of L1 plus the C1 term exists on the record, and none was built here.
  It would take a 1-D Lagrangian solver of X3's L1 with the -(B/2K)(lap sigma)^2 term at X14's F2 sheet fold, run on a
  resolution ladder with SHK1-type known answers, at a beta inside a window. At P9 there is no such beta, so the
  summary word does not depend on it.
- **"Does the existing gamma_L F(Pi) already supply it?"** X14 found the stiffness to be a genuinely nonlinear pressure
  at Mach >= 311 / 280 at the fold locations (`rebuild_2026_10_22/X14_caustic_completion/README.md:20`, :91-97). SHK1
  ran the stiffness-only flow through breaking and found shocks whose continuation needs a jump rule the action does not
  fix (`closure_2026_12_05/SHK1_blend_post_breaking_shock_capturing/RESULT.md:225`, :229-231). The pasted C1-L differs
  from what they tested: it puts the clock's expansion theta into the stiffness. Graded here, it is X14's C1 with a
  coefficient that needs a dimensional partner. Reading (b) also disturbs the static screen.
- **C3 at P9 (information).** At mu_K = 1e9 per Mpc, X14's q_K is 2.5e7 / 2.4e7, so the scale condition now holds. But
  the K(Q) pressure's speed at the fold locations is at most 0.014 / 0.015 m/s. It still does not act at the fold.

## Per class, in plain sentences

**C10, the Clebsch clock.**
- The claim: let the clock's normal be d tau + alpha d beta, so that vorticity can halt the fold with no new scale.
- What the tests found: in the form graded, alpha and beta enter only through that combination, so their equations
  make them ride with the clock's conserved current, and zero vorticity is carried along unchanged. The vorticity
  therefore stays exactly zero until the current stops being a forward flow, which happens at the fold the mechanism is
  meant to prevent, or where the sign-indefinite charge passes through zero. Before that the class is the adopted
  theory with one extra canonical pair (4 degrees of freedom, against DOF1's 3), and its fold is X14's fold.
- Cuts for it: it is the only class with no new constant; it reduces exactly to the irrotational clock in linear
  cosmology; and it keeps the slicing wherever it matters before the fold.
- Cuts against it, at equal strength: it cannot act before the fold, and it adds a degree of freedom.
- Graded form only: a Clebsch sector with its own kinetic term, or with alpha sourced by something, is a different class
  (M1 shows a source generates vorticity at once), and it would add constants.
- What could be worth a lane: the charge-zero surfaces, where the transport argument stops. Whether vorticity can be
  born there without a fold is not decided here.

**C11, the comoving-label triplet.**
- The claim: let three comoving scalars define the frame, giving the cold component vorticity and a tiny shear modulus
  that halts folds.
- What the tests found:
  - A shear modulus does generate circulation before any crossing, at second order. The fluid limit does not.
  - In X14's planar and spherical folds the modulus acts only as a pressure, with c_L^2 = 4/3 c_T^2. To halt the folds
    it needs c_T >= 64.8 km/s; the z 2 forest line allows at most 11.3. The window is empty.
  - The class has 5 degrees of freedom.
  - Its shear gives the graviton a small mass, which fails X14's P5 line as frozen. In size it is harmless: 4.5e-49 at
    100 Hz.
  - Once the medium rotates, the law's stiffness sits on a twisting frame, where I1's ill-posedness applies.
- Cuts for it: it is the one class here that really does make vorticity before a fold.
- Cuts against it, at equal strength: the vorticity it makes switches off the law's well-posedness, and the pressure
  that comes with it cannot be strong in galaxies and weak on the web at once.
- What could be worth a lane: a shear speed whose square rises with density faster than rho^1.12 (gamma >= 2.12 / 2.08). That is a
  new constant and a new function, and it would face the same twist problem.

**C7', the Maxwell unit vector.**
- The claim: replace the clock gradient by a unit vector with a Maxwell term, so the collapsing cold component can spin
  up and virialize.
- What the tests found:
  - It is X14's C7 class, Einstein-aether at c1 = -c3 and c2 = c4 = 0.
  - Two graded properties differ. The tensor speed is exactly c, not merely bounded. The spin-0 aether mode is
    degenerate (c123 = 0; the speed formulas used are literature formulas quoted from memory, unverified here).
  - The vector's curl is sourced at linear order by the time change of the curl of the law's own polarisation, which is
    non-zero off symmetry. So in any moving, non-symmetric system the frame twists before any fold, and the law's
    stiffness then lives on a twisting frame (I1: ill-posed).
  - In X14's symmetric folds there is no twist, so the spin-up cannot act there.
  - 5 degrees of freedom.
- Cuts for it: c_T = c with no tuning, and the twist really is generated.
- Cuts against it, at equal strength: the same twist breaks the stiffness's well-posedness; this is the v4 trap of M1's
  trilemma in a new coat.
- What could be worth a lane: the multiplier current lambda u is conserved by construction and acts as a self-charged
  dust (its Gauss law ties its density to the frame's acceleration). Whether that self-interaction stops a symmetric fold
  was not computed. It is a different mechanism from the pasted one.

**C5', the Mexican-hat complex clock.**
- The claim: a complex clock Phi = rho e^{i tau} with a Mexican-hat potential, with |grad Phi|^2 / rho_0^2 in place of Q
  in the dust term.
- What the tests found:
  - As pasted, the form needs a phase scale m to be dimensionally consistent (D1). So it has three constants, not none.
  - With that term as the only kinetic term, the amplitude's quadratic gradient term is weighted by the dust charge
    (Qt - 1). The whole quadratic form vanishes at zero charge and becomes a ghost below it.
  - A healing length exists only on the positive-charge branch. It shrinks to zero with the charge, and the light branch
    is gradient-unstable unless lambda_Phi exceeds about 2 mu_K^2 / (K rho_0^4).
  - Every speed is at most c sqrt(varepsilon). At P9 that is 0.02 m/s at the fold locations, for any value of the
    constants.
- Cuts for it: the slicing survives wherever the amplitude is non-zero.
- Cuts against it, at equal strength: X14's C5 failures (an extra degree of freedom, a positive-only density) remain,
  and the quartic coupling removes the dispersion that made C5 interesting.
- Graded form only: with a canonical kinetic term added, this is X14's C5 and the wave_clock lane, whose mass window is
  empty on the record's Jeans line (JCL1 [E11]).

**C1 at P9, C1-free and C1-L.**
- The claim: an extrinsic-curvature term alpha (nabla n)^2, free (C1-free) or fixed by the 25 pc stiffness (C1-L).
- What the tests found:
  - X14's own formulas give beta_max = 1.0e-25 at mu_K = 1e9 per Mpc, against beta_min = 2.0e-6 / 2.2e-6. The window
    is empty, and it exists only for mu_K <= 0.2245 / 0.2138 per Mpc (CPF1's A3 line, reproduced).
  - "No extra degrees of freedom" holds.
  - C1-L does not fix beta: alpha needs a dimensional partner for gamma_L. The natural choices give beta = 2 (L* drops
    out), 6.5e-17, 6.5e-19 or 1.1e-33. None sits in a window, and the small ones leave the folds at Mach 3e4 to 9e12:
    neither halted nor delayed measurably.
  - Reading (b) also feeds the clock inside the Solar-System screen.
- Cuts for it: a healthy count, a static limit untouched in reading (a), c_T = c.
- Cuts against it, at equal strength: at P9 no value of beta both halts the folds and keeps the cosmic band slower than
  H0.
- What could be worth a lane: none at P9 within X14's tests. A beta that runs with scale (an EFT cutoff between galaxy
  and web scales) would be a new posit, not a reading of the pasted term.

## What this does not show

- No nonlinear 2D or 3D run of any class. FT is X14's: linear and exponent-based, with the subsonic condition at X14's
  five fold locations and densities (a 6e10 Msun AQUAL point mass, ILLUSTRATIVE).
- The N-web line is FLH1's forest line (R13's sound-speed form at the mean cold density, the loosest pairing there),
  read for a constant or power-law speed. The N-gal line is X14's subsonic line.
- C7's spin-0 and spin-1 speed formulas are literature formulas quoted from memory, unverified here. C7' P6 is not
  re-derived beyond the degenerate spin-0 and the twist.
- C11's graviton mass uses the invariant 3 tr(B^2)/(tr B)^2 - 1 as the shear term. Other shear invariants change s2 by
  O(1) factors.
- The C10 transport result is exact. It holds only while the conserved current is a forward flow, so it says nothing
  about charge-zero surfaces.
- A class that fails here fails only in the form graded. Each form is stated in FROZEN_CRITERIA.md section 1 and D1.

## Departures

- D1 (bdc806de9d): C5' graded with a phase scale m (dimensional consistency). A development run used it before the entry
  was written (disclosed in the entry).
- After the scored outputs, one commit (9180e3f7ec) changed a single line of printed text, and the rerun reproduced
  every number. It is not a criteria change.

## Files

| file | contents |
|---|---|
| `INVENTORY.md` | the record on each class, path:line |
| `FROZEN_CRITERIA.md` | classes, tests, lines, words, known answers |
| `DEPARTURES.md` | D1 |
| `x14b_grade.py` | the grading script (X14 machinery copied with provenance) |
| `x14b_grade.out`, `x14b_results.json` | the scored run |
