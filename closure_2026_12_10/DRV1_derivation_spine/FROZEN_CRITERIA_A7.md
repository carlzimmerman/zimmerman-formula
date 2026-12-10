# DRV1 addendum A7: frozen criteria (QUMOND's own action; which static functional form B has)

Carl's decision (2026-12-10). Written before any proof of A7. Information only: adopts nothing, changes no gate word.
kappa = 1/2, X = 5.41 and L* stay FITTED. Footings never pooled.

## 1. Question

A6 showed that the action's own 3-D equation (S2b, from P1's F) is AQUAL's div(mu grad phi) = 4 pi G rho, while the
scorecard computes QUMOND. Two questions:
(a) RECORD: is form B's adopted action, in its static weak limit, AQUAL, Milgrom's bi-potential QUMOND, or ambiguous?
(b) PROOF: does the bi-potential action's first variation give exactly QUMOND's two Poisson equations, and does it
    reduce to nu(y) = 1/2 + sqrt(1/4 + 1/y) in spherical symmetry?

## 2. Record reading (done before any proof; quoted by file, not adopted)

- `closure_2026_11_13/CJ1_candidate_completion/COMPLETED_FORM.md` rule 1: form B's action is lane QX17's action (A).
- `closure_2026_11_06/QX17_covariant_field_equations/RESULT.md`: action (A)'s static, weak, gamma_L = 0 limit is
  div[mu(|grad Phi|/a0) grad Phi] + mu_K^2 Phi = 4 pi G rho_b, phi = psi. That is AQUAL's operator (plus the dust
  mass term).
- `closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md` [R28]: the same equation,
  with mu from the Legendre map, mu(x) = x/(1 + x).
- `closure_2026_12_08/SFR1_filter_relativistic_lift/SFR1_ADDENDUM_A3_CRITERIA.md`: "form B's carrier (v3s, not C5)".
- `closure_2026_12_08/TWA1_tidal_screen_action/RESULT.md` C5 (khronon-QUMOND, chi with W_Q, Q' = nu(sqrt z)): a
  CANDIDATE action of that lane; its NR limit is QUMOND.
- `closure_2026_12_09/ASG1_action_grammar_search/RESULT.md` carrier Q is labelled "C5, form B's carrier v3s + ...":
  a label that conflates C5 with v3s.
- `L297_complete_action.lean`: algebraic identities of a k-essence clock sector (Y = |grad phi|^2 type), no static
  functional stated; PAPER72 and A83 state no static functional.
Reading: **the record's adopted carrier is AQUAL (v3s / action (A)); QUMOND is C5, a candidate, never adopted.** The
only ambiguity is ASG1's label. P1 was therefore NOT mis-transcribed and is not changed. HLZ1 already bounds the
AQUAL-vs-QUMOND difference where graded (disc grid max 0.012 dex; G16 K_z band edge +0.0003 / +0.0004 dex; G10a is
already graded on the exact AQUAL field through QX8).

## 3. Proof targets (module DRV1/BiPotential.lean, imports ELV1.Domain3 read-only; R^(n+1), bounded open U)

Convention check: with L = -(1/(8 pi G)) [2 grad Phi . grad psi - a0^2 Q(|grad psi|^2/a0^2)] + rho Phi as written,
varying Phi gives lap psi = -4 pi G rho (psi = -Phi_N). Milgrom's 2010 sign is - rho Phi; A7 uses that:
L = -(1/(8 pi G)) [2 grad Phi . grad psi - a0^2 Q(|grad psi|^2/a0^2)] - rho Phi.

- B1 first variation in Phi: d/dt S[Phi + t eta, psi] at 0 = integral_U eta (lap psi/(4 pi G) - rho).
- B2 first variation in psi (Q C^1 with Q' continuous): = integral_U eta div[(grad Phi - Q'(|grad psi|^2/a0^2) grad
  psi)/(4 pi G)] (sign as the proof gives it).
- B3 stationary in both <=> lap psi = 4 pi G rho and lap Phi = div(Q'(|grad psi|^2/a0^2) grad psi) at every point of U
  (fundamental lemma; Phi, psi C^2, rho continuous on closure U).
- B4 record's Q: Q'(z) = nu(sqrt z) for z > 0, so Q' grad psi = nu(|grad psi|/a0) grad psi off nulls of grad psi;
  B3 holds with the record's Q' on any U where |grad psi| >= a0 sqrt(eps) > 0 (a C^1 Q_eps equal to the record's Q'
  on [eps, infinity)).
- B5 spherical: d/dr[r^2 (g - nu(g_N/a0) g_N)] = 0 with regularity at 0 gives g = nu(g_N/a0) g_N, hence
  g^2/(g + a0) = g_N (DRV1.Law's muB_inv_iff).

## 4. Words

- If section 2 holds: **RECORD AQUAL.** S10c-disc stays PROVED (PARTIAL); its residual stays AQUAL 3-D existence
  (monotone operator / direct method; no Sobolev spaces in Mathlib). The bi-potential result is recorded as a
  CARRIER-ALTERNATIVE row (C5's static limit derived and solvable: B1-B5 + A3 + A6), not as a spine row; counts
  unchanged 26 / 5 / 2 / 1.
- If B1-B5 close: the bi-potential EL system is QUMOND's, PROVED (null-free regions for the record's Q; nulls of
  g_N are the residual for the record's Q, where Q' is singular and only Q' grad psi is continuous).

## 5. MUTATE (predictions written in the script before the run)

- M1: drop the factor 2 on the cross term (L uses grad Phi . grad psi): B1's stated derivative fails, and B3.
- M2: flip the source sign (+ rho Phi): B1 and B3 fail.
Control: unmutated copy, nothing fails.

## 6. Hygiene

LEAN_NUM_THREADS=2, peak RSS under 6 GB; no sorry; axioms only propext, Classical.choice, Quot.sound; ELV1's files
read-only; never ChainCert; lakefile.toml not committed; explicit-path commits; push by replay.
