**FPC1 A6 words: C5 (khronon-QUMOND, ZBS2 / A4's carrier): TILT SIGN SLIP IN ZBS2. Action (A) / v3s (form B's carrier): RECORD COMPOSITE ATTRACTIVE AS USED.**

# FPC1 addendum A6 RESULT: the clock composite's sign

2026-12-10. Carl's decision (2026-12-10). Criteria `FROZEN_CRITERIA_A6.md`, committed alone first (98d2bdb1ad).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED. No footing is used.
The cold component is cold dark energy. Sympy and Lean only; no data, no solver, no network.

Files: `fpc1_a6_expand.py` -> `fpc1_a6_expand.out` (Parts A-D); `FPC1_A6.lean` (56 theorems, exit 0, no warnings);
`fpc1_a6_axioms.out` (every theorem [propext, Classical.choice, Quot.sound], no sorryAx); `mutate/FPC1_A6_MUTATE_M1.lean`,
`mutate/FPC1_A6_MUTATE_M2.lean` (each exit 1, `fpc1_a6_mutate.out`).

## 1. The question

An outside review asked: with ZBS2's composite psi = Phi - xi_t - |grad xi|^2/2 (`zbs2_q1.py` line 67; the 3+1 check
`psi3` a few lines below carries the same sign), used by A4, does a positive charge N fall into wells or get pushed
out? Write psi = Phi + s_t xi_t + s_q |grad xi|^2/2. The record's composite is (s_t, s_q) = (-1, -1).

## 2. Where the composite comes from

| source | what it says | (s_t, s_q) |
|---|---|---|
| QX17 section 1 (action (A)'s definitions) | Q = sqrt(-g^{mn} d_m tau d_n tau); n_m = -d_m tau/Q future; A_m = -h_m^n d_n ln Q | defines the scalar |
| TWA1 C5 / GMA1 (C5 = khronon-QUMOND, MUT2's carrier) | C5 = [R - 2 Lambda + 2 mu_K^2 (Q-1)^2]/(4K) + (1/2K)[\|A - D chi\|^2 + S W_Q]: the clock enters only through Q and A | the same scalar |
| GMA1_CRITERIA lines 29-30; ZBS2_CRITERIA lines 19-22 | psi = Phi - xi-dot, plus a separate tilt term -(1/2) Pi \|grad xi\|^2 "from Q's -\|grad xi\|^2/2" | (-1, +1) (see section 4) |
| `zbs2_q1.py` line 67 (and its 3+1 `psi3`) | the tilt folded into psi as -xi_x^2/2 | (-1, -1) |
| A4, SPINE3 (H-CARRIER), OCS1 F1, DSC1 clue, MUK_CENSUS criteria, DERIVE_LEAN Part D | copy the script's composite | (-1, -1) |
| SFR1 addendum A2 criteria | the charge multiplies (xi-dot - \|grad xi\|^2/2) | (-1, +1) |
| v3s reductions: FLH1 L2, JSS1, SMF1 (Madelung form) | Y = theta_t + theta_x^2/2 + Phi, A = d_x Y | (+1, +1) in theta; (-1, +1) with theta = -xi |

The first appearance of the (-1, -1) form in the repo is `zbs2_q1.py` line 67 (git grep over *.md and *.py). ZBS2's
own criteria and GMA1 carry the tilt with the other sign.

## 3. The covariant expansion (Part A of `fpc1_a6_expand.out`)

Record definitions: metric ds^2 = -(1 + 2 Phi) dt^2 + (1 - 2 Psi) dx_i^2, tau = t + xi, n future-pointing (QX17).
NR counting Phi, Psi, xi_t ~ e^2, xi_x ~ e, each time derivative one more e. Sympy, 1+1 and 3+1:

    Q = 1 - Phi + xi_t - |grad xi|^2/2 + O(e^4),     -ln Q = Phi - xi_t + |grad xi|^2/2,
    n^x / n^t = -xi_x,     A_x = d_x(Phi - xi_t + xi_x^2/2)  (projector terms are O(e^3)).

So the covariant composite is psi = -ln Q = Phi - xi_t + |grad xi|^2/2: (s_t, s_q) = (-1, +1). The tilt has the sign of
Phi, opposite to xi_t. No choice of signature or time orientation changes s_q: xi -> -xi flips s_t only, and the
timelike norm always loses |grad tau|^2. The record composite differs from -ln Q by exactly |grad xi|^2.

Poisson sign per carrier (Part B). For every (s_t, s_q), EL_Phi = Lap Phi/K - rho_b - N with N = A4's charge
(Lap(psi - chi) - mu_K^2 psi)/K: the gravitating density is +N. The Noether charge dL/dxi_t - d_x dL/dxi_tx equals
-s_t N, so ZBS2 D1's sigma is -s_t: sigma = +1 for C5 with tau = t + xi; sigma = -1 for v3s in theta (tau = t - theta).
In both, the physical density is N = rho_Q (QX17 E3 at leading order: mu_K^2 (Q - 1)/K + D.P).

## 4. Dust limit and dispersion (Parts B, C)

- Charge equation (G2): EL_xi = s_t d_t N + s_q d_x(xi_x N). On shell the charge moves with v = s_t s_q xi_x.
  The covariant composite gives v = -xi_x, the leaf normal's own velocity (Part A). The record composite gives
  v = +xi_x, against the normal that QX17 (E3) carries the charge along.
- Euler (G1, kinematic): v_t + v v_x = s_q (psi_x - Phi_x). With psi_x = A_x (the clock's acceleration):
  s_q = +1 gives v_t + v v_x = A_x - Phi_x, so free fall (A = 0) is -Phi_x and the charge falls into wells.
  s_q = -1 gives v_t + v v_x = Phi_x - A_x: the charge accelerates up the potential.
- Linear dispersion about a uniform N0 (physical density N0 > 0, Jeans swindle), from the Lagrangian:

| limit | (-1,-1) record | (-1,+1) covariant | (+1,+1) | (+1,-1) |
|---|---|---|---|---|
| (i) law term kept, chi frozen (A^2/2K) | +K N0 mu^2/(k^2+mu^2): oscillates | -K N0 mu^2/(k^2+mu^2): grows | grows | oscillates |
| (ii) law term absent (n = 1 polytrope) | -K N0 (k^2-mu^2)/mu^2: unstable at every k > mu, rate unbounded | K N0 (k^2-mu^2)/mu^2: Jeans below mu | Jeans below mu | unstable for k > mu |

The record's dispersions are the s_q = +1 column: KD1 / QX3's n = 1 polytrope omega^2 = K rho (k^2/mu^2 - 1) and
JCL1 result 2 ("Jeans wavenumber exactly mu_K", FBR1 G0B_AT_P9 by W4c-b0: k_c r_M = 38.59 vs mu_K r_M = 38.6); PIK2
KA4 and SMF1 KA2 omega^2 = -K n mu^2/(mu^2 + k^2); FBR1 D2's W4c-b0 omega^2 = rho_0 (k^2/chi - K) -> -rho_0 K at
small k. None of these used the (-1, -1) composite.

## 5. The words

- **C5: TILT SIGN SLIP IN ZBS2.** The covariant clock scalar of C5 gives psi = Phi - xi_t + |grad xi|^2/2. The slip is
  in `zbs2_q1.py` (line 67 and the 3+1 `psi3`) when the tilt term of ZBS2's own criteria, -(1/2) Pi |grad xi|^2, was
  folded into psi: the folded form makes the tilt term +(1/2) N |grad xi|^2. With the slipped composite, C5's charge
  would repel itself (law kept: stable oscillation; law absent: unstable at every short wavelength), and it would
  move against the leaf normal. With the corrected composite the charge falls into wells and is Jeans-unstable at
  scale mu_K, as the record's dust is. C5 does not genuinely repel its charge.
- **Action (A) / v3s: RECORD COMPOSITE ATTRACTIVE AS USED.** The v3s reductions in the record (FLH1, JSS1, SMF1) carry
  Y = theta_t + theta_x^2/2 + Phi with theta = -xi (tau = t - theta). That is s_q = +1. The theta-Noether charge enters
  Poisson with sigma = -1, so the physical density is -N_theta = rho_Q > 0, and it falls into wells. ZBS2's KJ control
  used this form and is unaffected.

## 6. What A4's theorem does and does not say

A4 proved, for the (-1, -1) Lagrangian, d_t N + d_x(xi_x N) + EL_xi = 0 and Lap Phi = K(rho_b + N). Both are correct
identities of that Lagrangian; A6 reproduces the first as `xi_conservation_record` (case of `xi_EL_general`). They
are not the covariant C5's. For the covariant composite (-1, +1): EL_xi = -d_t N + d_x(xi_x N), i.e.
d_t N + d_x(-xi_x N) + EL_xi = 0 (`xi_conservation_covariant`). A4's twin A4-M1 (flux -xi_x N), which fails for the
record Lagrangian, is the correct flux of the covariant one. The Poisson identity (A4 C2) holds for every (s_t, s_q)
(`phi_source_general`). A4 says nothing about direction of motion, so it is not wrong; it is attached to the
slipped composite.

## 7. Does any graded number depend on the sign?

None found. Checked:
- ZBS2: its Q1 rows are X = sigma N and (law part of N) - phantom = EL_chi. Both hold for every (s_t, s_q) (Part B,
  `phi_source_general`), so Q1 PHANTOM IS THE CHARGE stands. Q2 was not run; D_3 and 8.28 x are ZBS1 / G0B_DERIVE2
  numbers, with no khronon tilt in them.
- A4: identities only (above). SPINE3: identities and a jet-transcription residual; no number. DERIVE_LEAN Part D:
  the Poisson identity, s_q-free. OCS1: F1's IN CLASS word rests on the same Noether / Poisson structure, which is
  s_q-free (Part B); OCS1 was not re-run. MUK_CENSUS: criteria only so far (it cites the composite for A5).
- GMA1 (C5 global modes) uses the correct sign (-(1/2) rho~ |grad xi|^2, V = integral rho~ |grad xi|^2 >= 0 for
  rho~ >= 0); its words are unaffected. MUT2 grades static fits with no tilt.
- Searched: git grep for the composite in *.md, *.py, *.lean across closure_2026_12_0*, closure_2026_12_10 and
  deepseek_push/AGENTS_2026_12_1*, plus the record's dust-dispersion lanes (KD1, PIK2, SMF1, FBR1 D2, JCL1).

## 8. The parent's checks

The checks were right in every place but one:
- v = s_t s_q xi_x and v_t + v v_x = s_q (psi_x - Phi_x): right; this needs s_t^2 = 1 (sympy residual
  s_q^2 (s_t^2 - 1) xi_x xi_xx).
- omega^2 = +/- K N0 mu^2/(k^2 + mu^2): right for limit (i). Limit (ii) is added above.
- 1 - Q = Phi - xi_t + |grad xi|^2/2: right.
- **G2 as briefed** (d_t(s_t N) + d_x(s_q xi_x N) + EL_xi = 0) has the wrong sign on EL_xi in A4's normalisation. The
  correct identity, proved, is EL_xi = d_t(s_t N) + d_x(s_q xi_x N). It agrees on shell. A4's C1 is the
  (-1, -1) case of the correct form, not of the briefed form.
- G3's sigma: omega^2 (k^2 + mu^2) = -s_q sigma K N0 mu^2 holds when sigma is a normalisation of N, so it flips the
  Poisson source and the constitutive relation together. That is what the Lagrangians give. Flipping the Poisson
  sign alone does not come from any member of the family.

## 9. Lean status

| target | status | theorems |
|---|---|---|
| G1 `dust_euler` | PROVED (smooth xi, Phi; s_t^2 = 1) | `dust_euler`, `dust_euler_record` (v_t + v v_x = Phi_x - psi_x), `dust_euler_sq_plus`, `dust_euler_theta`, `vel_record`, `vel_covariant` |
| G2 conservation, general composite | PROVED for all real (s_t, s_q), EL from `HasDerivAt` jet partials (A4's discipline, copied) | `xi_EL_general`, `phi_source_general`, `charge_velocity`, `xi_conservation_covariant`, `xi_conservation_record`, `f0_covariant` |
| G3 dispersion sign | PROVED (over C, amplitude equations stated in `LinSys`) | `disp_iff`, `disp_law_kept`, `disp_law_absent`, `jeans_iff_sq_plus`, `polytrope_sign` |

Cited, not formalised: the covariant expansion of Q (sympy Part A) and the linearisation that produces `LinSys` from
the Lagrangian (sympy Part C agrees with `disp_law_kept` / `disp_law_absent` in all eight cases).
Twins: A6-M1 (the attractive Euler equation claimed for the record composite) exit 1; A6-M2 (the covariant composite
with the record's flux +xi_x N) exit 1.

## ERRATUM CANDIDATE, awaits Carl's decision

Proposed forward text, not applied. No file of ZBS2, SPINE3, A4, OCS1, MUK_CENSUS, DSC1 or DERIVE_LEAN is edited.

> ZBS2 `zbs2_q1.py` (line 67 and the 3+1 `psi3`): the C5 composite is psi = -ln Q = Phi - xi_t + |grad xi|^2/2
> (QX17's Q, tau = t + xi; FPC1 A6 Part A), not Phi - xi_t - |grad xi|^2/2. The tilt term of ZBS2's own criteria,
> -(1/2) Pi |grad xi|^2, was folded into psi with the wrong sign. With the corrected composite, the khronon charge moves
> with v = -xi_x (the leaf normal), its conservation law reads d_t N + div(-grad xi N) = 0, and it falls into wells
> (Jeans scale mu_K). ZBS2's Q1 identities (Lap Phi = K(rho_b + N); law part of N = phantom on the chi equation) do not
> depend on this sign and stand. FPC1 A4's C1 is an identity of the slipped Lagrangian; the covariant one is FPC1 A6
> `xi_conservation_covariant`. Lanes that copied the composite (SPINE3 H-CARRIER, OCS1 F1, DSC1 clue, MUK_CENSUS
> criteria, DERIVE_LEAN Part D) carry the same slip; no graded number found depends on it.

## Unresolved

- The 3+1 form of G2 for general (s_t, s_q) is not formalised (A4 C3 covers (-1, -1) only). Sympy Part A covers the
  3+1 expansion.
- The covariant reduction of C5 to the NR Lagrangian (the projector terms, the Psi slot, the order of the cross terms
  Phi xi_t) is checked to O(e^2) by sympy, not formalised.
- OCS1's F1 row was not re-run with the corrected composite. The argument is that the class test is s_q-free.
- JSS1 writes "S = Q - 1" where S = -(Q - 1) with QX17's Q (S = N - 1 with N = 1/Q the lapse). This is notation only,
  and nothing is graded on it.

Information only. Adopts nothing. Changes no gate word.
