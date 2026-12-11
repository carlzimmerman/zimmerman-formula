# FXG11 FROZEN CRITERIA: routes to a G11a pass that keep the 10 passing gates (2026-12-10)

Carl's decision (2026-12-10): fix the gates; work all lanes; frozen data tests decide; the answer is what is certified
in Lean from first principles; nothing is fixed and the law may vary, but every change must keep the 10 passing gates.
This file is committed alone, before any FXG11 script exists or any FXG11 number is computed.
**Information only: adopts nothing, changes no gate word.** kappa = 1/2, 5.41 and L* FITTED. Footings canonical
(a0 = 9.3603e-11) and alt (1.1312e-10 m/s^2), never pooled. Cold dark energy is a gravitating field component. No network.

## 0. The record this starts from (checked before writing)

- Registered grade: KRR1 grade, B21 data and covariance, CENTRAL corner (rule 6 layout C0 = R6cX, a1 with ISO1's W10
  recount, c_F 0.013), as G11R1 W1 / ISO1. chi2 **199.1117588282 / 195.8266541520** (K0, rel <= 1e-9). Pass = every
  group (G100, G200, G300, G1M, G3M) inside 2 sigma AND p >= 0.01 (chi2 <= 73.68 on 48 points).
- G11R1: no non-negative M_b-scaled added shell mass at 0.3-3 Mpc (or 0.3-3 r_ta) passes (best 98.7 / 113.1).
- GPC1: covariance (C-AUG), Eddington bias, hot CGM, isolation, photo-z, Sigma_crit, boost, m, IA, M* level: none passes.
- GLX1: forced C5 (region baryons between R_set and r_ta) 151.8; two-halo C4 157-220; bare law 113.7 / 126.8.
- CCB1 / PA22: infall cusp at fixed charge, G11a worse (285 / 273). BFG1: clock split does not split groups.
- SHELL1 (DeepSeek, untrusted, read as a pointer only): at the late stiffness the cold energy constraint has no real
  static root over most of the formed charge; the only transport channel is inward free fall.

What the record has NOT graded, and what this lane grades: (a) the whole class of non-static cold layouts that
inward-only transport plus a bounded infall excess can reach (not only non-negative additions, not only one cusp);
(b) the hosted-contamination fraction c_F that G11a would need, and miscentring; (c) a law variation that changes
group-scale lensing and not SPARC.

## 1. Harness (shared by all arms)

G11R1's harness, loaded exactly as `g11r1.py` loads it (GLX1's prefix of ISO1's KRR1 build), chain W1, layout C0,
CENTRAL, a1, c_F 0.013, B21 data and covariance, grade `NS["grade"]` on the LIN reduction. The model is patched only
through `NS["M3_formB"]` (as G11R1 does), so every body the harness builds (lens, neighbours outside r_ta, host) gets
the same change at its own scale. Unit responses must be linear (rel <= 1e-9) or the arm reads NOT EVALUABLE.

## 2. Arm (a): the non-static cold halo

**Class A(beta).** The time-averaged cold layout of a region whose charge cannot be held static, with transport
inward only (SHELL1's E3 reading of the record's `charge_source` and `eom_linear`), plus an external infall excess.
Parametrised self-similarly (r_ta-scaled, every body at its own r_ta from the node `xta * rM`):
- edges e = (0.12, 0.2, 0.3, 0.42, 0.6, 0.8, 1.0, 1.3, 1.7, 2.2, 3.0, 4.0) x r_ta; u_i = change of the enclosed mass at
  e_i, in units of the body's region cold charge X M_b; u(0.12 r_ta) = 0 (nothing changes inside 0.12 r_ta, which
  contains R_set for every bin: rule 6 and SPARC untouched); shells are uniform between edges.
- constraints, per footing:
  - (A1) inward only + positive infall excess: u_i >= 0 at every edge;
  - (A2) budget: u_i <= (1 - c0(e_i)) + (1 + 1/5.41) beta for e_i < r_ta, and u_i <= (1 + 1/5.41) beta for e_i >= r_ta,
    with c0 = the record's C0 cold charge enclosed / X;
  - (A3) density stays non-negative: c0(e_i) + u_i >= c0(e_{i-1}) + u_{i-1}, for each of the four G11a bins' lens nodes.
- **beta (frozen primary) = the spherical-collapse infall excess, EdS, point seed**: excess mass beyond r_ta rises from
  Delta_ta M(r_ta) to delta_ta (1 + Delta_ta) M(r_ta), so beta = (1 + Delta_ta) delta_ta / Delta_ta - 1, with
  1 + Delta_ta = 9 pi^2 / 16 and delta_ta = (3/5)(3 pi / 4)^(2/3): **beta = 0.2958** (Lean bounds required).
  Brackets beside, in no word: beta = 1.0, and beta = infinity (A1 and A3 only).
- **Grade.** Minimise chi2 (48 points, B21 covariance) over A(beta): a convex quadratic programme on a linear model, so
  its minimum is the class minimum. If min chi2 > 73.68 no member passes. Otherwise search the class for a member with
  all five groups inside 2 sigma (SLSQP, G11R1's constraint form, 20 seeded starts) and regrade it through the full
  harness.
- **Keep-gates for a passing member:** G10a unchanged by construction (u = 0 inside 0.12 r_ta; stated); G11c: model ESD
  ratio at the graded radii R <= 0.31 Mpc (B21 diagonal weights, all bins), A_new = A_rec x old/new, must stay within
  2 sigma of 1 (A_rec 1.129 +- 0.206 canonical, 1.035 +- 0.187 alt); G14: total added <= the region's cosmic infall
  budget (true for beta = 0.2958 by construction; flagged for the brackets); G13a printed beside (it FAILS today, not a
  keep-gate) through G11R1's `g13_shells` machinery at the same r_ta-scaled edges.
- **Words (per footing):** **ROUTE FOUND** (a member of A(0.2958) passes G11a and keeps G11c and G14);
  **PASSES, BREAKS <gate>**; **CLASS CLOSED** (no member of A(0.2958) passes G11a). Bracket results are information.

## 3. Arm (b): the grader and data side

- (b1) **Hosted contamination.** Scan c_F in [0, 0.5] (step 0.001) with everything else CENTRAL. c_F* = the smallest
  c_F at which G11a passes. Words: **DATA ROUTE** if c_F* <= 0.024 (the SLS3/SLS4 bracket top that KRR1 froze);
  **OUTSIDE BRACKET (c_F* = ...)** if it exists above 0.024; **NO c_F** if none in [0, 0.5] passes. The G11c shift at
  c_F* is printed.
- (b2) **Miscentring.** Exact statement, Lean (algebra): the azimuthally averaged tangential ESD at R is
  Sigma_bar(<R) - Sigma_bar(R); for a lens whose mass lies inside r_ta and an offset d with d + r_ta <= R, the
  enclosed projected mass is the total mass and Sigma_bar(R) = 0, so ESD(R) = M / (pi R^2), independent of d.
  Miscentring cannot change G3M for R >= r_ta + d and can only lower the model inside. Word: **CANNOT RAISE** if the
  record's G1M / G3M deficits are positive (model low), which they are (+0.185 / +0.273).
- (b3) The ledger items GPC1 graded are not re-graded.

## 4. Arm (c): a law variation at group scale that leaves SPARC alone

- (c1) **nu-only variation.** Under rule 6 the C0 layout is min(Mph, X) inside x_set and the forced tail outside, with
  the enclosed charge fixed at X by the region's cosmic share. A change of nu(y) confined to y below SPARC's range
  changes no layout inside x_set, and the tail and X do not involve nu. Lean (structural): the layout's value at
  every x >= x_set and the total are independent of nu. Word: **CANNOT MOVE** G11a at R >= R_set if so.
- (c2) **Lensing slip keyed to the lens's own Newtonian y** (a law variation that dynamics never sees, so SPARC, G2,
  G10c are unchanged exactly): every body's light-reading enclosed mass becomes M(<r) (1 + eps S(y / y_c)),
  y = (r_M / r)^2 (each body's own), S(u) = 1 / (1 + u^2). Grid y_c in {1e-5, 3e-5, 1e-4, 3e-4, 1e-3}; the model is
  linear in eps, so eps >= 0 is the chi2 minimiser (closed form, clipped), then any eps in [0, 20] passing the groups
  is searched (step 0.01). Keep-gates: G11c as in arm (a); G10a / G2 / G10c unchanged (dynamics untouched);
  CMB lensing and G13a NOT EVALUABLE here (the keyed variable is not defined for linear modes; stated).
  Words: **ROUTE FOUND** (passes G11a, keeps G11c; with CMB lensing NOT EVALUABLE named); **PASSES, BREAKS G11c**;
  **DOES NOT PASS** (no y_c, eps passes G11a).

## 5. Controls

- K0: zero member reproduces 199.1117588282 / 195.8266541520 (rel <= 1e-9) in every arm.
- K1 (a): plant a feasible u* (u = 0.15 at e >= 1.0 r_ta, zero inside), take its harness model as data, the QP must
  return chi2 <= 1e-6 and recover u* within 1e-4. K1 (c2): plant eps = 1 at y_c = 1e-4, recover eps within 1e-6.
- Linearity of every unit response <= 1e-9.
- MUTATE (a): drop A1 and A3 (any sign, outward transport allowed): the class minimum must fall (bites); its value is
  reported, in no word. MUTATE (c2): S -> 1 (unkeyed slip) must change the result.
- Lean: `FXG11.lean` (beta bounds 0.29 < beta < 0.30 from pi bounds; the miscentring / point-mass identity; the nu-only
  structural lemma; printed numbers -> words, `decide`), standard axioms only, zero sorry; `FXG11_MUTATE.lean` with one
  word flag flipped must fail (exit 1).

## 6. Rules

Peak RSS <= 6 GB, nice 15, one thread. Every graded number from a committed script. Departures go to DEPARTURES.md
and do not change a word silently. No gate word is changed by this lane.
