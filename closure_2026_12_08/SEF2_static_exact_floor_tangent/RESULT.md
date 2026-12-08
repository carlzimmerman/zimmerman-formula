# SEF2 RESULT: a static-exact floor with the phantom's secant and tangent kept apart

Criteria 9b5b3173b2, frozen before any script or number. Information only: adopts nothing and changes no gate word (G8
stays as recorded). kappa = 1/2, 5.41 and ell FITTED. Footings never pooled. Not blind. No fetch.

## Words

| stage | canonical | alt |
|---|---|---|
| A: (S2), (K), (H) with secant and tangent apart | **A STATIC-EXACT FLOOR EXISTS** | same (stage A is footing-free) |
| B/C, JPK1's rows | **A JOINT WINDOW EXISTS**: 660 of 2,300 cells | **A JOINT WINDOW EXISTS**: 660 of 2,300 cells |

The by-hand guess (NO STATIC-EXACT FLOOR) is wrong.

## The member

The simplest member is a bare cross term between the clock's acceleration and the C5 field:

    q = 2u P chi  =  2u A . D chi

It contains no E, so the tangent cannot enter. Each field appears linearly in the other's equation:
- **Static law:** Phi = (1 + F m F) phi_N / (1 - u)^2, exactly, for every F^2, every m and every direction c. This is a
  constant G rescale.
- **Kinetic symbol:** K_kin / k^2 = (w F^2 + 2u - u^2) / (1 - u)^2 = K0 + (1 + K0) w F^2. The floor is
  K0 = kappa / (1 - kappa), with kappa = 2u - u^2. There is no ghost for 0 < u < 1.
- **At F = 0**, after chi is eliminated, the member is JPK1's khronometric form with delta_alpha = kappa, and the G
  rescale 1/(1 - u)^2 = 1/(1 - kappa) matches ROUTE3's.
- **Map check:** the script's map check passes.

The solver returns 13 branches, with the degenerate cases u5 = 0, u1 = 0 and u3 = 0 solved apart. They give seven
distinct members, and every member that passes reduces to the same K0 + (1 + K0) w F^2 with s0 = 1 + K0:
- **The first family:** u0 = u3^2/u5, u1 = -u3/u5 and u5 free, that is (u3 P + u5 E)^2/u5 - 2(u3/u5) P chi, with
  filtered v parts tied to u5.
- **The u5 = -1 family.**
- **The bare cross term.**
- **E^2 alone:** it gives K0 = 0, so no floor.

**SEF1's solver missed this member.** SEF1 solved only the F = 0 slice and divided by u_PP and u_PE, so 2u P chi
alone lies on a branch it never reached. SEF1's post hoc bend belonged to a non-minimal member, 2u chi (P + E). KT2
here confirms that member still bends once the tangent is used.

## Stage B/C (kappa grid, JPK1's rows, S1 strict)

Both footings give the same numbers as JPK1's post hoc reading and SEF1's member:
- **Stage B:** 1,530 cells. **Every row:** 660 cells, with kappa from 1e-12 to 1e-5 and lambda_s from 1e-12 to
  1.8e-4.
- **With the pulsar alpha_2 line:** 424 cells. **With Cherenkov:** 508 cells.

The window now needs no S1 waiver. The member keeps SFA1's law exactly in the frozen static model, with the secant and
tangent apart.

## Post hoc: the nonlinear phantom (`sef2_posthoc.py`, labelled; no word)

The frozen static model is linear per Fourier mode. To check the member beyond it, I used the full nonlinear radial
equations: spherical, unfiltered, GMA1's dW/dg = 2g(nu - 1). A linear filter commutes with the scalings used.
- **Equations:** (1 - u) chi' = g_N, and (1 - u) Phi' = chi' nu(chi'/a0).
- **Field:** g = g_N nu(g_N / ((1 - u) a0)) / (1 - u)^2. That is SFA1's law exactly, with G' = G/(1 - u)^2 and
  a0' = a0/(1 - u). Checked by sympy; the numeric spot check gives a spread of 0.0 for u up to 1e-2.
- **a0 from dark energy:** with a0 = (1/2) c sqrt(G rho_DE), evaluating a0 at G' gives exactly a0/(1 - u). If a0 is
  tied to dark energy through the same G that Newton's law measures, the member leaves SFA1's law and its a0
  relation exactly as they are. The only trace is G_bare = (1 - kappa) G_N, the khronometric rescale.
- **Not settled here:** which G the a0 relation uses (bare or observed). If it uses the bare G, the trace is a
  constant a0 shift of relative size kappa/2, at most 5e-6 in the window.

## Controls, information, MUTATE, Lean

- **KT1 to KT5 pass:**
  - KT1: SEF1's branch at the secant is exact.
  - KT2: SEF1's simplest member at c = 1 reproduces SEF1's post hoc ratio with w_t.
  - KT3: E^2 is exact for every c.
  - KT4: P^2 gives JPK1's A3.
  - KT5: the w_t identity holds to 2.3e-12.
- **Information** (pre-registered, not graded): the smallest bend of SEF1's tuned branch under the tangent on the
  stated grid.
  - At kappa = 1e-5 it is 5.0e-6 (about kappa/2 as a max-min spread over F^2 up to 1). JPK1's P^2 member gives
    1.0e-3 at y = 1e-4.
  - At kappa = 1e-9 the grid's best is 9.9e-8. That is a grid artefact: the grid's u_PE is at least 1e-5 there, much
    larger than kappa, and SEF1's own first-order bend is about kappa/4. The new member makes this line moot.
- **MUTATE** ((S2) at c = 0 only, `sef2_MUTATE.*`): reads A STATIC-EXACT FLOOR EXISTS. The main word is also a yes,
  so the mutant does not discriminate here. The criteria foresaw this only for a NONE main word.
- **Lean:** `SEF2.lean` exits 0 and `SEF2_MUTATE.lean` exits 1. The certificate re-derives each word from its count:
  1 member, and 660 cells per footing.

## Limits

- **Frozen-Fourier per direction for (S2).** The nonlinear check is spherical and unfiltered only.
- **The cross term couples the clock to matter.** The background clock charge gains about u x 4 pi G rho. This is not
  modelled (as in SEF1), and it is far below |rho~| in the local ISM.
- **Stage C uses the khronometric map at F = 0**, scalar sector only. The planets' moving-Sun field is not computed.
- **No nonlinear covariant action is written**, beyond the term u A . D chi.
- **n >= 1 is inferred** from SEF1's c = 0 case (criteria section 3), not recomputed.
