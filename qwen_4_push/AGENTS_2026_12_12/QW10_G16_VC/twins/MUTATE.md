# QW10_G16_VC · MUTATE (twins and their controls)

Four twins, each a mutation of a frozen check. **All four must FAIL on content**; each carries a control that runs
the same check with the mutation undone and PASSES. Script: `../scripts/qw10_twins.py`; capture:
`../QW10_G16_VC_TWINS.out`; numbers: `../QW10_G16_VC_twins.json`. Exit code 0 = all four detected, 1 = at least one
not detected (a twin that passes means the criteria are wrong).

kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

| twin | mutation | frozen check | control (base) | twin | verdict |
|---|---|---|---|---|---|
| **T1** floor-as-record | read the LFL1 band at its floor `s = 0.8950276243093923` and label it the record's own baryon normalisation | `abs(s - s_M1) <= 0.02` | PASS: `abs(1.00079620 - 1.00079620) = 0.000000` | **FAIL**: `abs(0.89502762 - 1.00079620) = 0.105769` | **DETECTED** |
| **T2** swapped footings | label the alt-footing R3 `V_c(R0) = 207.372640 km/s` as canonical (its a0 tag set to 9.360324825028e-11) | `abs(a0_used/a0_tagged - 1) <= 1e-12` | PASS: canonical/canonical, ratio deviation 0 | **FAIL**: alt `1.131203541441e-10` vs tagged canonical `9.360324825028e-11`, deviation `2.0851e-01` | **DETECTED** |
| **T3** spherical-enclosed-as-effective | read `s` from the record's **spherical** enclosed mass `4.909014e10` against the sealed **effective** sequence `5.342-6.514e10` | `s` inside the band's own range `[0.875, 1.125]` | PASS: `s_M2 = 1.00058487` | **FAIL**: `s = 0.817478` (linear extrapolation; the plane/spherical ratio at R0 is 1.2083, geometry not normalisation) | **DETECTED** |
| **T4** kernel-blind | label R3's **LQ** `V_c(R0) = 203.1551 km/s` as the sealed **nu_mono** RM-v curve | `abs(V_label - band(s_rec)) <= 0.01 * band(s_rec)` | PASS: plane-field nu_mono `226.3324` vs band `226.4329`, rel `4.44e-04` | **FAIL**: `203.1551` vs band, rel `1.03e-01` | **DETECTED** |

Result: **4/4 DETECTED**, every control PASSES (`QW10_G16_VC_TWINS.out`, exit 0).

The controls are the same code paths with the mutation undone, listed in `controls/README.md`. A twin that had
passed would have meant the frozen check could not see the error it was written to catch; none did.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
