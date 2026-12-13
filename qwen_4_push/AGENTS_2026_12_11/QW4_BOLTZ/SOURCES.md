# QW4_BOLTZ SOURCES — every record file read, with its last commit pin

All paths repo-relative. Nothing outside the repository was read; no network.

| file | pin | what was taken |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | (wave file) | house style, lane rules, deliverables |
| `astra_63_push/CLOSURE.md` | 6d19b7f2a9 | section 3 line: "Complete the lattice limit and Boltzmann step." |
| `closure_2026_12_10/DRV1_derivation_spine/SPINE.md` | d1ed594f3e | S13d's row and residual; P17's frozen statement with 0.018/0.026/0.019 and the 0.1 line |
| `closure_2026_12_10/DRV1_derivation_spine/FROZEN_CRITERIA_A10.md` | 2977c6d16a | section 2: the C_l check's exact formulas, settings and line |
| `closure_2026_12_10/DRV1_derivation_spine/drv1_a10_camb.out` | e10557be76 | the record's measured C_l values 0.018 / 0.026 / 0.019 |
| `closure_2026_12_10/DRV1_derivation_spine/FROZEN_CRITERIA_A2.md` | 7d275f824f | section 2's COMPLETE-WITH-NUMERICS bar; S13d's target |
| `fable_independent_2026/lean_2026/DRV1/Perturb.lean` | 6bc1039b28 | `dDelta`, `dTheta`, `csClock`, `cdm_reduction` (implemented verbatim, L4a) |
| `fable_independent_2026/lean_2026/DRV1/Hierarchy.lean` | 87d1a22274 | `hierDelta`, `hierTheta`, `hierRHS`, `vClock`, `cold_reduction`, `cold_moments_frozen` (L4b-L4e) |
| `closure_2026_11_07/F1A_primary_cmb_audit/parts/fit_B2_canonical_cold.json` | 215ea5a09c | the B2 canonical cold fit used for every number |
| `closure_2026_11_09/CO1_form_b_cosmology_computed/RESULT.md` and `FROZEN_CRITERIA.md` | (context only) | the CO1/CLASS lane's use of CLASS and its disclosures; no number taken |

## External software used (installed in the local Python, no network)

- numpy 1.26.4, scipy 1.14.1, sympy (version as installed).
- camb 1.6.6 — used **only** for (a) C0, the re-run of the record's own frozen check, and
  (b) the known-answer comparison of zstar/rstar/thetastar. The from-scratch code does not call
  CAMB: its evolution, recombination and projection are pure numpy.

## Equations and published forms used (cited, not read from the record)

- Ma & Bertschinger 1995 (astro-ph/9506072): the conformal-Newtonian scalar hierarchy form.
- Peebles 1968 / Seager, Sasselov & Scott 1999-2000: the three-level recombination equation and
  the case-B coefficient used in `qw4_boltz_recomb.py` (with the choices in DEPARTURES D2).
- Zaldarriaga & Seljak 1997: the E-mode line-of-sight form (used, not validated: K-E NOT
  EVALUATED).
- The Einstein sector is **not** cited: it is derived in `qw4_boltz_einstein.py`.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
