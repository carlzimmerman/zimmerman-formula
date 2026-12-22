# LCK SYNTHESIS: LOCK-ADDS-NOTHING

2026-12-21. Lanes LCK1 to LCK4, criteria `FROZEN_CRITERIA.md` committed alone before any script or number (local 23f5b0d6da). Information only: no gate word moves, nothing is adopted, README and STANDING are untouched. kappa = 1/2 FITTED; footings canonical (dark-energy density) and alt (critical density, H0 67.4) never pooled.

**The verdict in plain words.** Reading kappa as a measured coupling, with the fixed ratio of dark energy to a0^2 as the prediction, adds nothing the record does not already have. Where the ratio locks by itself, its value is a coupling: that is now a theorem for the adopted action and for every SHO33 escape whose second use of the law's scale carries a free coefficient. A lock that has forgotten its start simply follows its target, so its only observable is how a0 moves with redshift. For a cosmological constant the canonical lock predicts a flat a0, exactly the fixed-Lambda law. For evolving dark energy it predicts a0 following sqrt(rho_DE). That prediction has been in the record since 2026-10-06, and A0ZB5 found every sample in hand UNPOWERED for it; here the record's DESI DR2 fits sit at most 0.30 sigma from flat on any sample. On the critical-density footing the lock would make a0 follow H(z), the record's old rival branch. A0ZB3's primary row already places that branch outside its 95 % interval (row-dependent; 1.48 sigma with A0ZB5's systematic). The datum that would test the lock is already registered in the record: a baryon-mass-controlled a0 from z ~0.45 to z >= 2.5 with redshift-dependent bias below about 0.05 dex (A0ZB5's registration; README's z ~ 2.5 zero-point test, DOI 10.5281/zenodo.22563139), together with an evolving dark-energy density. No new search is proposed. The measured values agree with each other: SPARC, the Milky Way, weak lensing, MIGHTEE-HI and WALLABY give one kappa within their stated errors on both footings (p 0.32). That is not agreement with 1/2: the alt mean lies 2.8 sigma below it. The pair furthest apart is SPARC against WALLABY at 1.96 sigma, which is consistent with the record's ladder-against-flow distance split; the split depends on the route, so it is not shown to be the cause. With statistical errors alone the five read TENSION, and rows with statistical errors alone (WBY1, Z08) would break the agreement. The reading itself is not new either: README's standing rev. 8 (2026-09-06) already called kappa "an empirical boundary condition this class of actions cannot derive".

## 1. The lock (LCK1, word THEOREM-IN-CLASS)
- **Adopted action:** a0 and Lambda are separate constants (AZT1). Nothing locks; the ratio is the ratio of two inputs, and one history serves every kappa (SHO33 T2).
- **SHO33's healthy cases that forget their start:**
  - Those that lock to an end value (D1, D5, D6, D8, E6, E8, G1, G3) all end in de Sitter with a0 constant.
  - Rates derived with sympy: D1 deviation eigenvalues -3H/2 +- sqrt(9H^2/4 - M^2), so a^(-3/2) for M > 3H/2 and M^2/(3H) for M << H. D5 as D1 with mass sqrt(2) mu. D6 3 per e-fold. E6 6 per e-fold. D3 approaches its end as (1+z)^3, and today its ratio is still 0.685 of the end value.
  - In the cases where a0 moves, either the tie is an identity or the case is a lagging attractor toward H. D2 ties a0^2 to rho_DE by construction, and D3 and E3 tie a0 to H. F6 and G2 are lagging attractors toward H, the setting of L2.
  - The table with condition, basin, rate and what sets r is in `LCK1_lock/RESULT.md`.
- **What the locked value depends on:** always a coupling (U0/(m p0)^2, 1/s^2, 1/(3 alpha^2), V0/a1^2, tau, B0/(g f) and p, ...). Where the coefficient is fixed by choice, r is a pure number, and every one tested misses: kappa 5.01, 8.68, 4.34, 2.89, against SHO15's measured window of 0.452 to 0.628 at 68 % and 0.386 to 0.735 at 95 % (canonical; r 64 to 123 and 47 to 169).
- **Lean, `LCK1.lean`** (9 theorems; standard axioms only; 9 wrong twins all fail):
  - L1, if the background sees the scale s only through c_i s^(p_i) with free c_i: the orbit (l s, c_i l^(-p_i)) keeps the history and divides r by l^2 (`orbit_same_background`, `orbit_scales_ratio`); every r > 0 is reached (`every_ratio_reached`); no pure number is locked (`no_pure_number`). With the coefficient held fixed a pure number can be locked (`fixed_coefficient_can_lock`): the freedom is the coefficient's. n = 0 is SHO33's T2 class.
  - L2: for a linear lock, the start is forgotten and a lag v/Gamma remains (`lag_limit`). If at most m of the start is left at t0, the lag is at most |v| t0/ln(1/m) (`lag_bound`).
- **Not covered:**
  - escapes with no free coefficient (pure numbers, all miss);
  - D8, E8 and G1 as SHO33 wrote them (beta = 1, with the freedom in B0/(g f) and p);
  - D9 and F3, whose r follows the amount of structure;
  - D4, which remembers its start;
  - G3's depth.
- The word rests on a declared reading: "an escape that carries a free coefficient" means one whose second use of s carries one, so D8, E8 and G1 enter via theta/(beta a) with beta free. The step from an action to L1's premise is in words, as in SHO33.

## 2. a0(z) (LCK2, words EXISTING DATA DO NOT SEPARATE, canonical and alt)

| case | a0(z)/a0(0) at z 1 / 2 / 3 |
|---|---|
| canonical lock, Lambda (= fixed-Lambda law) | 1 / 1 / 1 |
| canonical lock, DES5 (w0 -0.752, wa -0.86) | 1.009 / 0.862 / 0.737 |
| canonical lock, Pan / Uni | 0.989 / 0.874 / 0.775; 1.031 / 0.854 / 0.706 |
| alt lock, Lambda (a0 ~ H) | 1.791 / 3.033 / 4.568 |
| alt lock, DES5 | 1.794 / 3.004 / 4.533 |

- Lambda against each evolving case, in units of the datum's total error, on A0ZB5's four samples (MUSE-DARK per galaxy, MUSE-DARK bins, RC100, MSA-3D): at most 0.30 sigma canonical and 0.12 sigma alt. With statistical errors only: at most 1.60. On A0ZB5's other reading of S2, with bars as 95 % and no systematics, the gaps are 2.76 (DES5, A0ZB5's own number), 2.32 (Pan) and 3.13 (Uni); this is information only. Each sample's own estimator S stands in for rule 2.1's slope. On alt, "Lambda" is read as the alt lock with Lambda; read as flat, the largest pair is 1.40, and the word is the same.
- Information: flat against a0 ~ H is at most 1.41 sigma_tot (7.4 stat-only on the MUSE-DARK bins, whose systematic carries it). On A0ZB3's read slope, a0 ~ H lies outside the 95 % interval (pull 2.27 on the interval, 1.48 with systematics), flat and the CPL cases inside.
- Every canonical number equals A0ZB5's (relative difference 3e-15). The a0 ~ H lever on RC100 equals RCR1's own exactly.

## 3. One coupling, several measurements (LCK3, words CONSISTENT, canonical and alt)

| data set | row | kappa canonical | kappa alt | stat / sys (canonical) | assumes |
|---|---|---|---|---|---|
| SPARC rotation curves | SHO15 | 0.533 +- 0.087 | 0.441 +- 0.072 | 0.039 / 0.078 | law x/(1+x), round relation, mass-to-light marginalised, H0 67.4 |
| Milky Way, Gaia DR4 | SHO36 L2 | 0.545 -0.115 +0.156 | 0.453 -0.097 +0.128 | 68 % 0.462-0.639; rest is the baryon envelope | full field in the true disc geometry, baryon census |
| KiDS-1000 lensing | W4-06 | 0.520 +- 0.252 | 0.430 +- 0.209 | 0.091 / 0.235 | isolated blue lenses, nu_simple, lens M* +- 0.2 dex |
| MIGHTEE-HI | CFG493 P2 | 0.444 +- 0.154 | 0.367 +- 0.128 | 0.034 / 0.150 | HI widths, width recipe, flux tie |
| WALLABY DR2 | CFG493 P3 | 0.266 +- 0.105 | 0.220 +- 0.087 | 0.064 / 0.083 | gas points, Hubble-flow distances |
| clusters (ceiling) | SHO32 B18 | < 1.41 | < 1.17 | one-sided | cluster masses at R500 |

| footing | mean | chi2 / dof | p | word | largest pair |
|---|---|---|---|---|---|
| canonical | 0.456 +- 0.053 | 4.72 / 4 | 0.317 | CONSISTENT (and with the ceiling) | SPARC vs WALLABY 1.96 sigma |
| alt | 0.377 +- 0.044 | 4.72 / 4 | 0.317 | CONSISTENT (and with the ceiling) | SPARC vs WALLABY 1.95 sigma |

- **Why that pair:** the gap is consistent with distances, but they are not shown to be the cause. WALLABY rests on Hubble-flow distances, and its a0 moves by +2.28 in log for each log of distance.
  - Some routes inside SPARC split the same way: ladder 0.567 against flow 0.343 (SHO15 route A), and 0.587 against 0.368 (SHO23 (a), a relabelling chance of 5.1 %).
  - Others split much less: SHO15 route B gives 0.569 against 0.524, and SHO23 (b) 0.535 against 0.447 (35 %).
  - MIGHTEE also rests on flow distances and sits at 0.444.
  - Without WALLABY the other four give p 0.96.
- Pulls of 1/2: 0.8 sigma from the canonical mean, 2.8 sigma from the alt mean; WALLABY alone 2.2 sigma (canonical) and 3.2 sigma (alt).
- SPARC, the Milky Way and lensing agree to 0.1 sigma as the rows stand. The Milky Way row carries SHO36's own caveats:
  - both halves of the curve want more: 0.803 inside 12 kpc, 0.615 outside;
  - the full range without the shared 3 % level term gives 0.733;
  - halo-free star counts push it higher.
  With 0.733, T-A reads p 0.053 on the row's envelope errors, p 0.12 with errors scaled in proportion, and INCONSISTENT on SHO36's own +- 0.025. The word holds on the frozen representative but is fragile to that level term.
- Rows outside the frozen rule (statistical errors only, or the row does not determine kappa) are named in LCK3 RESULT section 3. At their stated errors, WBY1 (0.695), Z08 ATLAS3D (1.010) or Z08 all-542 (0.907) alone would make T-A INCONSISTENT.
- With statistical errors only: TENSION (p 0.006), largest pair 3.6 sigma. The agreement rests on the systematic errors.
- Swapping in other rows keeps the word: KGD1 L1 for the lensing row gives p 0.12; SHO23, K558-A or SHO15-cautious for SPARC give p 0.36 to 0.46.
- This cannot tell the coupling reading from "kappa = 1/2 fitted": both need one a0 everywhere. CFG493 (p 0.366), FTG1 and KGD1 compared parts of this before.

## 4. Wording (LCK4, information only, applied nowhere)

Draft:

> kappa is a measured coupling, not a derived number: the value used is 1/2, and the law's own fits measure it (SPARC 0.533 +- 0.087 on the dark-energy footing, 0.441 +- 0.072 on the critical-density footing), with the Milky Way, weak lensing and two HI surveys agreeing with each other within their errors (their mean lies 0.8 sigma below 1/2 on the first footing and 2.8 sigma below on the second). Read this way, the testable content is the lock: the ratio of the dark-energy density to a0^2 stays fixed, so a0 is constant for a cosmological constant and follows the square root of the dark-energy density if that evolves; no sample in hand can tell the two apart. No derivation of the number is claimed or promised.

Places that promise or imply a derivation (full list `LCK4_wording/PLACES.md`):
- README: 7 places in current text, 48 in dated history.
- STANDING: none in Revision 13, 6 in history.
- Flagship v1.21: 4 PROMISE, 19 IMPLIES.
- Most prominent: the flagship's title and abstract ("a thermal-vector derivation", "gives the complete derivation", conditional on its postulates TVP-1 and TVP-T); README line 113 ("derived inside one completion"); README line 11 ("set by the dark-energy density"); README line 717 ("horizon-derived a₀").
- a0(z): STANDING 112-113 and README 511 still call an evolving a0 a prediction or "derived", which the adopted action does not give (AZT1).

## 5. Against the verdict, stated as hard as for it
- A different reading could make the lock new: a dynamical mechanism whose target is neither constant, sqrt(rho_DE) nor H, or whose lag is measurable. None exists in the record's classes. L2 bounds the lag by |v| t0/ln(1/m), for example at most 0.067 dex for 10 % memory with the DES5 target. Its size is one more free rate, and at z = 0 it is absorbed into the measured kappa.
- The pressure mapping a0^2 ~ -p_Q (README rev. 23, L273/L274) is a different lock target. It is not computed here because it is not in the criteria. It is in the record.
- LCK3 treats SPARC, MIGHTEE and WALLABY as independent although CFG493 shows they share systematic terms. CFG493's correlated GLS also reads consistent.

## Files and checks
- `FROZEN_CRITERIA.md`.
- `LCK1_lock/`: RESULT, `LCK1.lean`, `compile.txt` (exit 0), `LCK1_MUTATE.lean`, `compile_MUTATE.txt` (exit 1, 9 twins fail), `lck1.py`, `lck1.out` (6/6), `lck1_MUTATE.out` (fails).
- `LCK2_a0z/`: RESULT, `lck2.py`, `.out`, `.json` (5/5), `_MUTATE` (K1 and K4 fail, exit 1).
- `LCK3_kappa_consistency/`: RESULT, SWEEP, DEPARTURES, `lck3_inputs.json`, `lck3.py`, `.out`, `.json` (4/4), `_MUTATE` (K2 and K3 fail, exit 1).
- `LCK4_wording/`: RESULT, PLACES.
- `LCK_WORDS.lean`, `compile_words.txt` (exit 0; the LCK2, LCK3 and synthesis rules by `decide`, with `#print axioms`). `no_separable_lock_prediction` covers only the within-footing pairs of rule 2.4; the footing contrast (at most 1.41 sigma_tot) is information and is not in it. `LCK_WORDS_MUTATE.lean`, `compile_words_MUTATE.txt` (exit 1, 5 twins fail).
- `AUDIT.md`: independent Opus audit, word CONFIRMED WITH CORRECTIONS.

## Audit corrections applied
All ten of the audit's corrections are applied to the RESULT files and to this one. None changes a word.
1. SHO15's window replaces the old 0.47 to 0.71.
2. LCK1's reading is declared, and D8, E8 and G1 at beta = 1 are listed as not covered.
3. F6 and G2 are called lagging attractors.
4. The off-band rows are named, recomputed here.
5. "explains" became "is consistent with", with SHO15 route B and SHO23 (b) cited.
6. The Milky Way caveats are added. The p for 0.733 depends on the error assumed: 0.053, 0.12, or INCONSISTENT; the audit gave 0.12 alone.
7. The draft says "agree with each other" and gives the pulls of 1/2.
8. LCK2 declares S and the alt Lambda reading, and gives the bars-as-95 % numbers.
9. The scope of `no_separable_lock_prediction` is stated, and `#print axioms` is added.
10. "Row-dependent, 1.48 sigma" is added, and the registered datum is named.
Not fixable after the fact: the order of DEPARTURES and T-A (audit (g)) cannot be checked from the files, and LCK3 says so.
