# DR4BR1 FROZEN CRITERIA: an outcome-complete branch registry for Gaia DR4 wide binaries

Written 2026-11-25 and committed alone, before any DR4BR1 code exists and before any number of this lane is computed.
Gaia DR4 data do not exist (release 2026-12-02 per ESA). Owner's go in chat, 2026-11-25, to the lead's plan: "yes"
(after: "we need to have unique predictions for all possible outcomes so we have it registered however it lands and
the best theory for each and need to publish a zenodo paper on it"). Offline; nothing downloaded. kappa = 1/2 FITTED;
footings never pooled; not theory closed. Nothing here says the data favour the framework.

## 0. What this lane is, and what it is not

- It assigns, before the data, one named theory to every outcome the registered release-day scoring can print, and
  registers for each branch theory predictions the headline wide-binary number does not already fix. The aim is
  that wherever DR4 lands, the next theory and its next tests are already dated.
- **It changes no scoring.** The pre-registration and its 22 amendments, the D2 rows, the decisions of 2026-11-05 to
  2026-11-24b, the R rule and every scorer stay as frozen. Form B stays the adopted theory and the only headline. A
  branch theory is a registered successor, not a second headline. **No branch outcome is ever reported as a success
  for the framework**: a branch assignment says which registered theory the data point to and what it must show next.
- **The anti-hedging rule.** A branch counts only through its follow-on predictions. If a branch's follow-on tests
  fail, that branch is dead too; nothing here lets every outcome be called a win.

## 1. The branches (per footing; the footing results are never pooled)

Inputs on the day: the per-footing label of `dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py` (frozen order),
gamma-hat and its sigma, and Amendment 14(d)'s chain reading (ceiling 1.0725 / 1.0900; falsified at >= 1.157 / 1.174
when the frozen stability requirements pass).

| id | outcome on that footing | branch theory, registered now |
|---|---|---|
| X0 | GUARD_ZONE (> 1.23), SUB_NEWTON_NO_VERDICT, UNDECIDED_GATE | none: no physics claim on that footing |
| BN | LAW_FIRST_EXCLUDED (Newton side) | form B (v3s, screened): wide binaries Newtonian |
| BS | SCREENED_EXCLUDED with gamma-hat at or below the chain's ceiling | the derivation chain's law (Amendment 14(b)) at the xi read from the data |
| BM | SCREENED_EXCLUDED with gamma-hat above the chain's ceiling and below its falsification line | the chain's law at its floor, in tension (not killed, Amendment 14(d)); no registered theory sits here; named a gap |
| BL | gamma-hat at or above the chain's falsification line and at or below 1.23, stability passing | the bare a0 law with the Galactic external field (Arm A's reading), with a Solar-System completion it does not have (a registered liability) |
| BU | UNDECIDED, UNDECIDED_ROBUSTNESS, BOTH_EXCLUDED | assigned by the profile rule of section 2; if that is unresolved, none |

If the footings land in different branches, both are reported as a split, with no single branch.

## 2. The profile rule (the follow-on statistic every branch is scored on)

Amendment 14(c)'s separation-resolved statistic, as DP8 runs it on the day (`dp8_sepbins.py`, report-only): r_b per
s_proj bin [2, 3, 5, 7, 10, 15, 20, 30] kAU with bootstrap errors sigma_b. Three templates, computed now (section 3):
- **T_N, Newton / form B:** r_b = 0 in every bin.
- **T_S(xi), the chain's law:** XR22's committed `sepbins` at each xi on its grid (`XR22_prereg_statistic_results.json`,
  numbers.sepbins), linear in ln xi between grid points; xi free in [floor, 100 pc].
- **T_L, the bare law:** computed by this lane (section 3), no free parameter.

chi^2_X = sum_b ((r_b - T_X,b) / sigma_b)^2 (T_S minimised over xi). A template is **preferred** if its chi^2 is lower
than each other's by >= 9; **rejected** if its p-value at 8 bins (7 for T_S) is < 0.0027. Read per footing.
- BN requires T_N not rejected; BS requires T_S not rejected and T_N rejected or not preferred; BL requires T_L not
  rejected. **A branch whose own template is rejected is dead on that footing** whatever gamma-hat says.
- For BU: the preferred template names the branch (T_N -> BN, T_S -> BS, T_L -> BL); if none is preferred, BU stays
  unassigned.
- The profile reads hidden triples as a rise at wide separation (Amendment 14(e)): a BS or BL assignment from the
  profile stands only if the NSS-off rung leaves r_b at 20-30 kAU within 1 sigma_b. Otherwise "contamination-limited".

## 3. What this lane computes before the data

- **C-L1 the bare law per pair.** For the frozen estimator's mirrored population (XR22_common's
  `make_population_full`, the frozen seed), each system's radial boost B = g / g_N from the algebraic law with the
  external field: g = nu(|g_N r + g_e e| / a0)(g_N r + g_e e) - nu(g_e / a0) g_e e, radial component, nu(y) =
  1/(1 - exp(-sqrt y)), g_e = 1.778e-10 m/s^2 (the pre-registration's primary field), at each system's true mass,
  3-D separation and angle to the field. Both footings.
- **C-L2 its gamma-hat** through the frozen estimator (XR22's registered path), with the anchored kappa; reported
  against Arm A's band (1.1614-1.1814 / 1.1917-1.2267) and CW1 (1.149 / 1.208). If kappa falls outside [0.95, 1.05]
  that is reported; no change of model.
- **C-L3 T_L:** its r_b per bin with XR22's `sepbins` recipe.
- **C-S1 T_S** read from XR22's committed JSON (not recomputed); **C-S2** the half-boost separation s_1/2 per xi.
- **C-M mass split.** r_b per bin in the two halves of the population at its median total mass, for T_L and for T_S at
  the floor: the bare law's boost depends on mass at fixed s (through y), the chain's onset is nearly mass-independent
  (XR22: s_1/2 = 2.2-2.4 xi for 1-2 Msun). The registered follow-on: the difference (low-mass minus high-mass) r_b in
  5-30 kAU, with its expected sign and size per branch.
- **C-P power.** For DR4's expected N (about 8,000 pairs; DP2) and N = 30,000, the expected chi^2 separations of the
  three templates with sigma_b scaled from XR22's bootstrap sigma by sqrt(N_XR22 / N).

## 4. Follow-on predictions registered per branch (beyond gamma-hat)

- **BN (form B):** r_b consistent with 0 in all bins; no mass difference; the Milky Way rows sealed 2026-11-24b; the
  Solar System as now. Dead if T_N is rejected.
- **BS (the chain's law at xi-hat):** r_b near 0 below about 2 xi-hat and rising beyond; s_1/2 = 2.2-2.4 xi-hat at both
  mass halves; xi-hat >= the Solar-System floor (a xi-hat below the floor kills it); galaxies unchanged (xi << kpc).
  Dead if T_S is rejected or the best-fit xi sits at the floor with r_b at 2-5 kAU above T_S(floor) by >= 3 sigma.
- **BL (the bare law):** r_b already non-zero at 2-5 kAU; the mass split with the sign C-M finds; Arm A's band in
  gamma-hat. Liability stated now: the bare law fails the Cassini bound by a factor of 4-5 (Amendment 11), so BL
  requires a Solar-System completion that switches off between about 1 AU and 2 kAU; the record has none. Dead if
  T_L is rejected.
- **BM:** no theory claims it. It is reported as the record's gap, with the nearest template by chi^2.

## 5. Checks (each PASS / FAIL; exit 1 if a load-bearing check fails)

- K1 (load-bearing) the population mirror is bit-identical to the frozen make_population (XR22's S3 control).
- K2 (load-bearing) T_S at the canonical floor read from the JSON equals XR22's printed L1 values (2-3: +0.0020,
  3-5: +0.0063, 20-30: +0.0599) to 1e-4.
- K3 (load-bearing) C-L1 in the Newtonian limit (a0 -> 1e-30) returns B = 1 to 1e-9; with g_e -> 0 and y -> 0 it
  returns B -> sqrt(1 / y) to 1 %.
- K4 (load-bearing) the profile rule on synthetic data: drawn from T_N, T_S(floor), T_L with N = 30,000 errors, each
  names its own branch.
- K5 (reported) C-L2's gamma-hat lies in [1.13, 1.23] (Arm A / CW1's region). Failing it is a finding, not a stop.
- MUTATE (`DR4BR1_MUTATE=1`): T_L replaced by T_S(floor); K4 must fail.

## 6. Outputs and what follows

`dr4br1.py`, `.out`, `_results.json`, the MUTATE output, `README.md`, a Lean file for the branch map and the profile
rule's logic with a twin, then the paper (one Zenodo record, on the owner's final go), which folds in the fallback
decision of 2026-11-24 and the Milky Way seal of 2026-11-24b. Committed locally; not pushed (owner's freeze).
