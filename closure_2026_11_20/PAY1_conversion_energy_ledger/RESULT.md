# PAY1 result: the energy ledger of the dust-to-halo conversion

kappa = 1/2 FITTED; not theory closed. Adopts nothing. A theory ledger, not a data test: it grades no data row and
changes no label, scorecard word, count or row list. Untracked lane (commit freeze); nothing committed or pushed.
Cold dark energy is a gravitating field component, never a particle. Footings canonical / alt, never pooled.

Owner, 2026-11-20: "now figure out the dust to halo conversion".

## Verdict

**No conversion mechanism is found, and none is supplied.**

- **Frozen word: NO VERDICT.** Two of the six known answers the lead froze were wrong as written (KA2's premise,
  KA4's run cannot exist). The criteria's section 3 says a failed known answer is NO VERDICT, and that stands.
- **Amended word (AMENDMENT_A1, post hoc, no blind standing): ENDOTHERMIC BEYOND X_0**, X_0 = 2.3668 M_b. Same
  rule, with the two known answers replaced by checks of what they were meant to check.

Both words are reported; the first is the lane's. Neither is a pass or a fail of the theory.

Under the amended (post hoc) reading only: **the conversion is an energy-supply problem, not only a transport
problem.** Held charge is not bound by its own gravity (U_rep > 0; E_H grows only like a logarithm), so bound dust
holds less energy than the halo it would have to become. The halo that reaches 60 r_M (59.5 M_b) costs
+27.27 M_b v_f^2 against the same profile as settled dust, and +10.04 to +23.54 against the loosest dust the age
of the universe allows today (four masses, both footings). None of the payers the criteria list covers that at
every mass. This lane does not examine whether any term of the action could supply it.

## 1. The model and its energy

FROZEN_CRITERIA.md section 1: held charge at rest feels the Newtonian field of everything plus a support
A = g_h / (1 - g_h / a0), g_h the Newtonian field of the held charge alone (equation (E2) with K P = g_h).

- Balance of held charge is the law with everything not held as its source (check C1; Lean T1, T2).
- The held charge's own pull and its support leave an OUTWARD term of second order, g_h^2 / (a0 - g_h) (T3).
  Held charge does not bind itself: U_rep = E_W + E_hhN > 0 (T5).
- The energy. The action's static law sector is L = Int [ - |grad Phi|^2 / (8 pi G) - rho_b Phi + P . grad Phi
  - W(K|P|) ]. Varying Phi gives Poisson's equation with source rho_b + div P; varying P gives (E2). Its energy
  - L is the Newtonian energy of all mass plus Int W dV (this needs only the Phi equation), which is
  E_bh + E_hhN + E_W up to the baryons' own self-energy: the action's energy functional evaluated on this
  configuration. This derivation is the lead's, confirmed by the reviewer, and is not certified in Lean. The blind twin derived the same functional
  from the force law alone, shell by shell, and the two forms agree to 2.94e-22.

In closed form (the twin's; Lean T14 to T16 certify its derivative and algebra, and its identification with the
quadrature is numerical, 8.05e-23), with X the held charge in M_b and energies in
eps0 = G M_b^2 / r_M = M_b v_f^2:

    E_H(X)   = (2/3) X^(3/2) asinh(1/sqrt X) - (2/3) sqrt(X (1 + X)) - (4/3) asinh(sqrt X)
    D_vir(X) = (2/3) X^(3/2) asinh(1/sqrt X) - (1/6) sqrt(X (1 + X)) - (5/6) asinh(sqrt X)

E_H grows only like a logarithm; D_vir grows like X / 2 (0.4731 per unit at X = 100, 0.4963 at 1000).

## 2. The ledger (point-mass baryons; units M_b v_f^2)

| X_s (M_b) | edge x_t (r_M) | E_H held | E_F same profile, settled dust | D_fix | D_vir | word | f_vac |
|---|---|---|---|---|---|---|---|
| 0.5 | 0.8660 | -1.1852 | -0.7623 | 0.3393 | -0.4229 | RELEASES | |
| 1 | 1.4142 | -1.5304 | -1.1478 | 0.7652 | -0.3826 | RELEASES | |
| 2 | 2.4495 | -1.9196 | -1.7979 | 1.6761 | -0.1218 | RELEASES | |
| 3 | 3.4641 | -2.1625 | -2.3905 | 2.6186 | +0.2280 | ABSORBS | 3.274e-04 |
| 5.41 (the share) | 5.8888 | -2.5294 | -3.7347 | 4.9400 | +1.2053 | ABSORBS | 3.523e-04 |
| 20.96 | 21.4542 | -3.4065 | -11.8402 | 20.2739 | +8.4337 | ABSORBS | 5.097e-05 |
| 59.5 (to 60 r_M) | 59.9979 | -4.0960 | -31.3691 | 58.6423 | +27.2731 | ABSORBS | 7.537e-06 |
| 100 | 100.4988 | -4.4407 | -51.7485 | 99.0562 | +47.3077 | ABSORBS | 2.782e-06 |

- D_fix: the same charge at the same places, free against held. D_vir (primary): against the same profile as
  ordinary matter in virial equilibrium. f_vac: D_vir over the dark energy inside the edge at kappa = 1/2.
- **X_0 = 2.366767551578**: the one root of D_vir on (0, 100]; negative below, positive above. Lean T17 checks the
  sign change of the closed form between 2 and 3.
- X_marg = 0.576704100174: where the last unit of held charge has the energy of a free particle on a circular
  orbit at the edge.
- In SI at log M_b = 10.45: canonical r_M = 6.479 kpc, v_f = 136.8 km/s, D_vir(59.5) = 2.8609e+52 J;
  alt r_M = 5.894 kpc, v_f = 143.4 km/s, D_vir(59.5) = 3.1451e+52 J.

## 3. The history bound D-ta (reported, no label)

The dust least bound that can have collapsed by the epoch t (uniform sphere, turnaround at t / 2, with the cosmic
share of baryons). A lower bound on the payment with respect to the turnaround epoch only, inside this
bookkeeping: a top-hat model, a cosmic baryon share (11 M_b at 59.5) that is not the end state's 1 M_b, and half
the cold-baryon cross term charged to the cold charge. 16 cases: four masses, two epochs, two footings.

| | t = 13.8 Gyr | t = 2.6 Gyr |
|---|---|---|
| D_ta at 59.5 M_b | +10.04 to +23.54 | +38.91 to +79.98 |
| D_ta at 20.96 M_b | -0.92 to +1.45 | +4.15 to +11.37 |
| D_ta at 5.41 M_b | -2.27 to -2.02 | -1.74 to -0.98 |
| X_ta, the largest charge the infall itself could pay for | 16.47 to 25.96 M_b | 7.64 to 12.16 M_b |

The two comparisons do not bracket the answer: D_vir is a separate reference, not an upper bound, and earlier
turnarounds (2.6 Gyr) cost more than D_vir. For the halo to 60 r_M every comparison is positive: +27.27
(settled, same profile) and +10.04 to +23.54 today (loosest history). For the share-sized halo of rule 5
(5.41 M_b, edge at 5.89 r_M) they disagree in sign, +1.21 against -2.27 to -0.98: energy-neutral within about
2 M_b v_f^2, not decided by this lane.

## 4. Who could pay for the halo to 60 r_M (frozen payers, four masses, both footings)

| payer | share of D_vir(59.5) | word |
|---|---|---|
| the baryons' own binding, r_M / R_d = 2 | 0.0216 | SHORT (x 46.4) |
| the baryons' own binding, r_M / R_d = 10 | 0.1078 | SHORT (x 9.28) |
| supernovae at full coupling, every baryon counted as stars (1e44 J per 100 Msun, FROM MEMORY, PROVISIONAL) | 0.534 to 3.300 | SHORT (x 1.87) |

Supernovae could at most cover the need at log M_b 9.4 (3.30 canonical, 3.00 alt) and fall short above it (0.985 / 0.896 at
10.45, 0.739 / 0.672 at 10.7, 0.587 / 0.534 at 10.9); this payer is an upper bound, and the lane does not
examine how energy could pass to the cold charge. For information, not a frozen payer: the dark energy inside the edge is 1.327e+05 times D_vir(59.5),
and the support's energy density is 1.066e-04, 3.843e-03 and 2.790e-02 of rho_DE c^2 at w = 0.1, 0.5 and 0.9. In
the action as written the vacuum term is a constant; whether any coupling could draw on it is not examined here.

## 5. Brackets and stage S

- BR-b, baryons a Plummer sphere (well depth only): b = 0.3 r_M moves the roots to 0.0522 and 0.8681 (absorbs,
  releases, absorbs) with D_vir(59.5) = 27.6956; b = 1.0 r_M leaves no root, D_vir is positive at every amount,
  D_vir(59.5) = 28.1557. The frozen FRAGILE clause is not triggered. The release below X_0 is a feature of the
  point-mass well: with extended baryons the conversion absorbs from a smaller amount, or from the start.
- BR-k: f_vac scales as kappa^2; reported at 1/2 only.
- Stage S, 175 SPARC galaxies: the last measured radius lies beyond x_t(X_0) = 2.8228 r_M in 139 (canonical) and
  142 (alt) with the record's loader (median x_last 3.96 and 4.35 r_M, largest 10.60 and 11.66), and in 139 and
  147 with the criteria's literal reading (0.5 at 3.6 micron for all stars, 1.33 x M_HI). The record's loader uses
  0.7 for bulges and SPARC's gas curves; the criteria's wording did not match it, so both are given.

## 6. Checks

- Stage A (builder) against stage B (blind twin: given the force law and the list of quantities to compute,
  none of the lane's energy formulas or numbers; its brief is `stage_B/BRIEF.md`): 56 numbers both computed, worst
  relative difference 4.68e-11 (the twin's printed digits); gate 1e-5. The lead's own quadrature of section 2's
  definitions against the twin's closed forms: 8.05e-23.
- Lead re-run of every stage A script from a copy: outputs identical apart from timing lines. Stage B's scripts
  re-run by the lead into `stage_B/`. One row of the SI chain recomputed by hand (log M_b 10.45, canonical,
  59.5 M_b: r_M, v_f, eps0, the vacuum energy, D_ta = 19.15).
- Known answers as frozen: KA1, KA3, KA5, KA6 pass; KA2 and KA4 fail. Amended: KA2-A1 passes (small charge:
  E_W / |E_hhN| - (1/2) ln(1/X_s) -> 1/3 + ln 2, residual 3.22e-08 at 1e-8; weak field: U_rep - (2/3) asinh(sqrt X)
  -> -4/9, residual 1.33e-07 at 1e6); KA4-A1 passes (the energy drifts by at most 3.31e-10 while the motion is
  defined, against 6.31e-05 or more with the Newtonian self-energy in its place).
- Mutation arms M1 to M4 all bite (M2 and M3 turn the pattern into EXOTHERMIC). The amendment's self-test: 5 of 5.
- Lean: `PAY1.lean`, 18 theorems and one helper lemma, exit 0 with no output; twin 19 mutants, each fails;
  axioms propext, Classical.choice, Quot.sound only; `pay1_lean_audit.py` 11 of 11. See LEAN_NOTE.md.

## 7. Two findings the criteria did not foresee

1. A small held charge is the STRONG end of the support, not the weak end: inside x_t ~ sqrt(X_s) the held field
   sits at the cap, g_h -> a0. KA2 assumed the opposite.
2. The model has no usable dynamics for the inner held charge. The innermost shell reaches g_h = a0, where the
   support's barrier is finite, within t = 0.01 to 0.05, and shells cross before the outer shell completes one
   period. Only the statics and the energy are used here.

## 8. What this lane cannot say

- That a conversion happens, by what equation, or that the standing state is counted-once charge at all.
- Which reference the dust really starts from. The same-profile comparison assumes dust already as compact as the
  halo; collisionless dust need not be. The history bound is a top-hat model and bounds only the turnaround epoch. Neither is the
  answer for a real infall history.
- Anything about a second law that supplies the outer field in some way other than by holding more cold charge:
  the ledger prices held charge only.
- It assumes the dust's energy is Newtonian, the charge is conserved through the conversion, one isolated
  spherical galaxy, no external field.
- The support field beyond the edge. With the charge read as div P, Gauss's law fixes K P = g_h outside the edge,
  where no held charge sits and the balance equation (E2) is not imposed (there A / g = 0.991 at 1.5 x_t). That
  region carries 14.86 of D_vir(59.5) = 27.27, 54 per cent. A rule that set P differently outside the charge would
  change the ledger. Answered by lane PAY2 (same day): at fixed charge the Gauss field is the unique minimum of
  the support energy (GAUSS FORCED), so no charge-conserving rule lowers this part.

## 9. Where it touches the record (nothing is changed)

- THEORY_ASSEMBLED section 4 item 3 ("It disposes of the infall energy, or carries it as heat"): by this ledger
  there is energy to dispose of only up to X_ta (7.64 to 25.96 M_b by the loosest bound) or X_0 (2.37 M_b,
  settled dust); beyond that the sign is the other way.
- SLR1's wall W2 (59.5 M_b to 60 r_M against the share 5.41): the amount the infall could pay for today,
  X_ta = 7.6 to 26 M_b, lies between the share and the wall. A candidate requirement row, for form B's support
  holding more charge only (another second law has its own end-state energy): it must bring at least D_ta under
  this bookkeeping. Not added to the sealed sheet.
- Lanes that assume settling releases heat should read sections 2 and 3 for the sign and the size at their amount.

## Files

`FROZEN_CRITERIA.md`, `SEAL.md`; `AMENDMENT_A1.md`, `SEAL_A1.md`; stage A: `pay1_ledger.py`, `pay1_dynamics.py`,
`pay1_payers.py`, `pay1_sparc.py` with `.json`, `.out`, `run_*.txt` and the four `pay1_ledger_MUTATE_M*`;
`pay1_amend_A1.py` with its `.json`, `.out` and `_MUTATE` pair; `stage_B/` (the twin's `calc.py`, `quadchk.py`,
`sim2.py`, its report, and the lead's re-run outputs); `PAY1.lean`, `PAY1_MUTATE.lean`, `PAY1_AXIOMS.lean`,
`compile*.txt`, `pay1_lean_build.py`, `pay1_lean_audit.py`, `LEAN_NOTE.md`; `pay1_result_audit.py`.

Reviewed by an independent Opus reader before release: nine findings, all folded in (the bracket claim withdrawn,
the verdict's reading tied to the amendment, the support beyond the edge added to section 8, the history bound's
bookkeeping stated, the supernova payer called an upper bound); three numbers recomputed by the reader agree.
