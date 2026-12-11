# FXG13 RESULT: G13a has room to pass, but no route derived from the record closes it (2026-12-10)

Spec: `FROZEN_CRITERIA.md` (committed alone first: 427fb9886e). Departure D1 (a text-pattern typo, before any
number) in `DEPARTURES.md`. Carl's decision (2026-12-10): fix the gates; frozen data tests decide.
**Information only: adopts nothing, changes no gate word.** kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.
Cold dark energy is a gravitating field component. Run: 203 s, peak RSS 1.72 GB, one thread, no network.

## Verdict

1. **(a) NO GRADER ARTEFACT.** The frozen G13a is ZN4's line read in four cells (f* 0.034 / 0.0615 x h 0.672 /
   0.686): a key passes when |Z| <= 2 in both h cells at an f* (GTL1 `LEDGER.md` line 80; OTA1 criteria line 27).
   - "+4.41 / +4.07" is the h 0.672 / h 0.686 pair of cells. In ZN1's "fs" mode the KiDS prediction does not take the
     footing (OTA1 `RESULT.md` line 41), so both footings read the same pair to 0.004.
   - The exact-shell "+2.005 / +1.950" is **not** another estimator of the record. It is VG13's (e2) shell
     counterfactual at A = 0.390 / 0.350, which is infeasible under JLS1's frozen budget (A_max 0.175).
   - From VG13's stored responses, Z(A) = Z0 - A k reads +4.408134 / +4.073681 at A = 0 on every route (floor,
     signed, own_mis, own_exact). It reads +2.004670 / +1.949916 (own_exact) only at A_dec.
   - The at_bins floor moves the A = 0 word by at most 0.0020 / 0.0019 in Z.
   - The certified ledger number is OTA1's counted-once rule: 3.64 / 3.31 / 3.39 / 3.08, with ZN4's base 4.41 beside
     it.
   - Lean (Mathlib, reals) proves the shell algebra (`cum_branch`, `cum_total`, `branches_meet`, `bug_excess`):
     dropping -r1^3 over-counts the shell's mass at R = r2 by C/3 r1^3 > 0. `z_at_zero` and `z_strict_anti` prove
     the linear Z algebra.
2. **Size of the gap.** The outer amplitude must rise by L_req = (meas - 2 s) / pred. On ZN4's cells that is
   1.273 / 1.247 (f* 0.034) and 1.234 / 1.209 (f* 0.0615). On OTA1's counted-once cells it is 1.171 / 1.144 and
   1.142 / 1.114.
3. **(b) The cold layout: CLOSES G13a ONLY BY A LAYOUT NOT DERIVED, on both footings. With the same layout on
   galaxies, G11a gets much worse.**
   - **b0, derived physics (READ).** The falling cold component is pressureless dust (rule 3). Its self-similar infall
     (eps = 1) reads +3.350 / +3.166 (K0 reproduces CCB1). "Not yet relaxed" in this family means faster accretion,
     eps < 1, and that reads worse: +4.73 to +8.25 (CCB1).
   - **b1, unrelaxed power law** (rho ~ lambda^-s between a 0.1 core and the first caustic 0.364, m(caustic) kept).
     **No member closes.** The shallower the profile, the worse it reads:
     - s = 0: G-OUT-M3 +9.99 / +9.27;
     - s = 2.25: +5.83 / +5.41;
     - s = 3: +4.13 / +3.85.

     Moving mass outward lowers DeltaSigma at R < r. Lean `b1_none_closes_M3`.
   - **b2, every counted-once layout (linear programme, 161 shells, mass inside r_ta = 5.41 M_b, beyond r_ta the
     derived single-stream branch). FEASIBLE with a wide margin.**
     - Any non-negative density: t* = +1.018, so all 15 keys sit inside |Z| <= 0.98 on both h cells.
     - Density falling outward (variant M): t* = +0.921. The worst key is at 1.08 (G-OUT-M3 -1.08 / -1.02,
       G-OUT-Mall +0.76 / +1.08, G-IN-Mall +1.08 / +0.86, G-MID-T3 +0.68 / +0.98).
     - All 15 keys also pass at f* 0.0615.

     The variant M layout puts m(0.1) = 0.17 and m(0.2) = 0.76 of the share inside 0.2 r_ta (about 1.5 Mpc for M3), in
     a nearly flat core. Between 0.2 and 1 r_ta the density is near 1.4 x the cosmic mean.
     **This is a fit of about 160 shell masses, not a derivation.** Nothing in action (A) or rules 1-6 is known to
     give it. Ten of the 15 keys are PROXY (the Mall band response put on the T / b / all cells), as in CCB1.
   - **G11a** (G11R1 harness, W1 CENTRAL KRR1; galaxy layout E7 carries the same shape to galaxies; the record reads
     199.1 / 195.8):

     | layout | chi2 canonical | chi2 alt |
     |---|---|---|
     | eps = 1 | 285.0 | 272.8 |
     | b1 s = 3 | 206.9 | 207.6 |
     | LP P | 440.5 | 423.0 |
     | LP M | 571.4 | 588.5 |

     The trap holds: the layouts that close G13a pull mass out of 0.3-3 Mpc around galaxies. If the layout were keyed
     to hot systems only (faster than v*, as rule 6 already splits them), groups would keep the record's layout and
     G11a would be untouched. That is ARGUED, not graded.
4. **(c1) A nu(y) variation keyed on y only: NO-GO, on both footings.** Cluster baryons sit at the following y
   (M3, 3-D, at the bins):
   - outer: y 0.029 canonical / 0.023 alt;
   - inner: y 0.093 / 0.076.

   At those y SPARC holds nu to form B's: the median residual is -0.003 / +0.017 (canonical) and -0.043 / -0.018
   (alt), against G10a's 0.066 line. Clusters would need the following shifts:

   | band | canonical | alt |
   |---|---|---|
   | inner | +0.225 dex (D > allowed 0.083) | +0.187 dex (D > allowed 0.084) |
   | outer | +0.103 dex (D > allowed 0.069) | +0.050 (inside the allowed 0.109) |

   So any y-only change that lifts clusters moves SPARC at the same y. Lean `c1_*` checks each inequality on the
   stored numbers.
5. **(c2) An amplitude lift keyed on v* (hot systems only): CLOSES ALL 15 KEYS WITH ONE FITTED L.**
   - Window: L in [1.273, 1.561] at f* 0.034 and [1.234, 1.527] at f* 0.0615, so a common L in [1.273, 1.527] passes
     all 15 keys in all four cells. The lower edge is set by G-OUT-M3 (h 0.672) and the upper by G-IN-Mall.
   - On OTA1's counted-once cells (M3, Mall, M2, M1): [1.171, 1.581] / [1.142, 1.541].
   - Lean `lift_window` (the iff), `c2_window_*`.

   It is not derived. Its three possible carriers are:
   - **(i) More cold per baryon in hot systems** (X_hot ~ 5.41 x 1.27 at matched layout). This breaks rule 5's
     counted-once share and CCB1's mass conservation. It moves X-COP's model mass by +0.105 dex against a 0.05 line
     (ARGUED; it applies if X-COP's line compares total masses).
   - **(ii) A lensing-only slip in hot systems**, (Phi + Psi) / 2 Phi = L ~ 1.27-1.53. Dynamics, X-COP, SPARC, wide
     binaries and the Solar System are untouched by construction. But PNX1 derives gamma = 1 from action (A) where
     screened, so this is a postulate, and CMB lensing is NOT GRADED (the deciding test). JLS1's universal slip broke
     CMB lensing by > 10.7 sigma. A v*-keyed slip acts only inside collapsed hot halos, and its size there is not
     computed.
   - **(iii) The gas scale (data side).** L_req = 1.27 is the 0.10 dex between GS4's measured gas (+0.005) and
     X-COP's (+0.111), and ZN4 passes 15 / 15 on X-COP's gas. RAW13 / RAW13b's raw eRASS1 photons read +0.09 to
     +0.12, but those are NOT EVALUABLE (the slope plant fails).
6. **The card does not change.** Carl's decision (2026-12-10) tally: form B **10 PASSES / 4 FAILS (G2, G10c, G11a,
   G13a) / 2 NOT DECIDED / 1 NO-GO (G0b)**. FXG13 shows where G13a has room:
   - a hot-system cold layout concentrated inside 0.2 r_ta;
   - or a hot-system lensing amplitude of 1.27-1.53;
   - or a gas scale 0.1 dex higher.

   None of the three is derived or measured on the record. The first fails G11a if galaxies share it.

## What would make it a fix (not done here)

- A derivation, from action (A) with the hot branch, of a cold layout in hot systems with about 0.75 of the
  counted-once share inside 0.2 r_ta, keyed to v* so groups keep theirs. Then grade G-OUT-M3 on ZN4's own chain (not
  the S1 linear response), G11a and X-COP.
- Or CMB lensing for a v*-keyed slip, plus the hot systems' dynamics-to-lensing mass ratio (X-COP hydrostatic against
  KiDS lensing) as a direct test of L.
- Or an evaluable raw gas scale for the M3 clusters (RAW13's open item: the outer slope plant).

## Controls

| control | result |
|---|---|
| K0 ZN4 at A = 0 (a2) | +4.408134 / +4.073681 exact: PASS |
| K0 VG13 own_mis (e2) via (a2) | +2.008716 / +1.962479: PASS |
| a2: exact shell is the (e2) at A_dec | +2.004670 / +1.949916: PASS |
| K0 CCB1 primary through my copy of the grader | +3.3503 / +3.1662: PASS |
| K0 G11a base W1 | 199.1118 / 195.8267 exact: PASS |
| K-LP: LP optimum regraded directly | P \|d\| 7e-15, M 1e-14: PASS |
| MUTATE M1 sign flip (separate run) | +5.466 / +4.981, above ZN4: PASS |
| MUTATE M2 L = 1 returns ZN4 | every key, both f*: PASS |
| MUTATE M3 LP with the M3 line at 0.5 | t* 1.018 -> 0.500 (bites): PASS |
| Lean `FXG13.lean` | exit 0; axioms propext, Classical.choice, Quot.sound only (or none); 0 sorry |
| Lean `FXG13_MUTATE.lean` (LP flag and c2 window reversed) | exit 1 (`decide` disproves): PASS |

## By-hand guess against the outcome

**Right:**
- (a) NO GRADER ARTEFACT, with L_req 1.27 / 1.25 and 1.17 / 1.14.
- b1 shallower is worse.
- LP P is feasible.
- G11a gets worse for inward layouts.
- (c1) NO-GO.
- The (c2) window is OPEN, and its upper edge is near my 1.6 (1.56).

**Wrong or learned:**
- LP M (monotone) is feasible too, with a margin near 0.9. I guessed it might be infeasible.
- b1 at s = 3 is still +4.1. Even the steep end fails, because m(caustic) is fixed.
- On alt, the outer y band alone is not excluded by SPARC (D 0.050 < 0.109). The NO-GO on alt rests on the inner
  band.

## Files

`FROZEN_CRITERIA.md` (427fb9886e), `DEPARTURES.md` (D1), `fxg13.py` -> `fxg13.json` / `fxg13.out` (log
`run_main.txt`, stderr `run_main_err.txt` empty), MUTATE run `fxg13_MUTATE.json` / `.out` (`run_mutate.txt`),
`fxg13_make_lean.py` -> `FXG13.lean` / `FXG13_MUTATE.lean` / `*_lean.out` (built with
`lake env lean` from `fable_independent_2026/lean_2026`; lakefile untouched). It reads CCB1's basis cache
(`particle_path_a/PA22_CCB1_cluster_cold_budget/cache/basis_*.npz`, sha256 printed; not committed). No raw data, no
home paths, no names.
