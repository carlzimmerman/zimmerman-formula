# What changed after Gaia DR4

**Finding as of 26 December 2026.** The evidence supports errors in reporting, rule changes in both directions and a gap between local and published results. I found no substantiated case of intentional damage by Claude. A Git co-author line identifies credit. It cannot establish intent, exclusive authorship or whether a recommendation was sound.

## 1. The claimed winner changed twice

On 25 December, [1030ddd99d](https://github.com/carlzimmerman/zimmerman-formula/commit/1030ddd99d) said ordinary gravity plus a cold field fit best. On 26 December two local commits named that model as the full theory. Both decisions were reversed. The first followed an instruction to record the recommendation. The problem was the comparison on which it rested.

| Local commit | Change |
|---|---|
| `ecdb261208` | Named HEQ1 as the full theory. Mentioned the missing sign-off separately. |
| `13164c42fa` | Withdrew it because the ten-to-nine comparison counted a conditional pass. |
| `9db7acef28`, `422c080c73` | Restored the decision with the caveat and added pointers. |
| `95f3c59239`, `b3ea2a3b7a` | Removed the decision and corrected the remaining claim of a winner. |

The [public correction](https://github.com/carlzimmerman/zimmerman-formula/commit/9d40ec6f1d) says neither is a clear winner. I found no adoption file on the inspected public main history. [The corrected summary](../../closure_2026_12_25/THE_ANSWER_2026-12-25.md) still understates the difference if “level” means more than equal pass counts.

[HEQ1](../../closure_2026_12_22/HEQ1_wave_halo_equation/RESULT.md#L47-L70) did not evolve the proposed wave field. Its tenth pass, G0b, credits a theoretical mechanism using the standard simulations behind the halo counts. There was no additional successful observation. The [scorer](../../closure_2026_12_22/HEQ1_wave_halo_equation/heq1_card.py) supplies a sensitivity case that changes G0b from pass to fail without sign-off. Holding G7 fixed as printed gives the following [recount](scores.txt).

| Pass / fail / undecided | Canonical | Alternative |
|---|---:|---:|
| Form B, official | 9 / 4 / 4 | 9 / 5 / 3 |
| HEQ1 bare, printed | 10 / 5 / 2 | 10 / 5 / 2 |
| HEQ1 bare, its no-sign-off case | 9 / 6 / 2 | 9 / 6 / 2 |
| HEQ1 tightened, its no-sign-off case | 9 / 5 / 3 | 9 / 5 / 3 |

Under its own comparison function, the bare model scores worse than Form B in both no-sign-off cases. If one parks G0b as undecided instead, the bare model would score 9 / 5 / 3. G7 and the cluster rule also admit different interpretations. This is bookkeeping sensitivity. A signature cannot establish a physical mechanism.

## 2. How Form B went from 11 passes to 9

The 21–22 December changes have dated decision records and corresponding approvals. No private conversation is included here.

- **Cluster shear, G13a.** [64f68d3515](https://github.com/carlzimmerman/zimmerman-formula/commit/64f68d3515) changed a fragile pass to undecided. The pass used a gas correction adopted after the result. Its gas estimates ran 0.130 ± 0.014 dex high against X-ray measurements on 11 clusters. The [corrected joint fit](../../closure_2026_12_21/JCF1_joint_cluster_fit/RESULT.md#L6-L8) remains consistent with Form B at low power. I would keep the uncertainty visible.
- **Milky Way, G12.** [0c8992e3ea](https://github.com/carlzimmerman/zimmerman-formula/commit/0c8992e3ea) changed a pass to undecided. On the [power calculation](../../closure_2026_12_21/MGR1_milky_way_gate_rescore/CARLS_DECISION_2026-12-21_G12_NOT_DECIDED.md), at least 87% of simulations from each competing halo would also pass Form B. Calling this an inconclusive test is reasonable.
- **A real asymmetry.** [5fb3b9548d](https://github.com/carlzimmerman/zimmerman-formula/commit/5fb3b9548d) restricted the deciding evidence to published DR4 analyses. Some results were known. In [g12_rule.py, lines 46–57](../../closure_2026_12_21/MGR1_milky_way_gate_rescore/g12_rule.py#L46-L57) an adverse eligible whole curve counts immediately. A non-adverse curve must also show that a simulated halo could have failed it. A single radius can fail the gate if every vote there is adverse, even with just one vote. Passing requires a whole curve and no adverse votes anywhere. This is a strict rejection rule. It should not be used as a symmetric comparison of predictive performance.
- **The alternative then failed.** [f9f9f35dd1](https://github.com/carlzimmerman/zimmerman-formula/commit/f9f9f35dd1) applied the rule at 50 kpc. [Brooks et al.](https://arxiv.org/html/2612.27403v1) infer 3.34, 3.27 and 3.28 times 10¹¹ solar masses for three stream selections. Converting with the project's spherical convention gives 169.5, 167.7 and 168.0 km/s. The [comparison](../../closure_2026_12_21/SWP1_every_paper_since_gaia_dr4/RESULT.md#L11-L46) puts the alternative band at 183.8–192.4 and canonical at 176.1–184.5 km/s. The three selections reuse data. The authors assume a two-parameter NFW halo and warn that the uncertainty may be too small. This is model-dependent tension. An independent fit to the original stellar kinematics under each theory would be stronger.

**A stale claim adverse to Form B remains.** [MGR1, line 57](../../closure_2026_12_21/MGR1_milky_way_gate_rescore/RESULT.md#L57) says the inner Milky Way test cannot prefer Form B. The [201-point synthetic scan](../../closure_2026_12_02/DR4LFC1_lfl1_inner_reach_correction/BAND_SCAN_2026-12-18.md#L13-L36) shows it can in the lower 45% of the canonical baryon band and 34% of the alternative band. This corrects what the test could detect. It provides no new observational win. The [correction kit](../../closure_2026_12_18/DR4OC1_v1_3_correction/README.md) is marked prepared for deposit.

## 3. A changed control favored the calm-charge action

The [26 December rule](../../closure_2026_12_24/CRD1_card_of_the_calm_charge_form/AMENDMENT_A3_G8.md#L19-L24) required an old-clock control to match earlier squared frequencies to 1%. A missed control meant undecided. The saved data show **30 misses among 168** off-axis cases, 16 canonical and 14 alternative. The [grader](../../closure_2026_12_24/CRD1_card_of_the_calm_charge_form/crd1_g8_a3_read.py#L25-L32) prints that miss but grades a replacement with matter density divided by a billion. That gives zero misses.

The [published result](../../closure_2026_12_24/CRD1_card_of_the_calm_charge_form/RESULT_A3_G8.md) explicitly discloses the change and [explains the fixed-matter artifact](../../closure_2026_12_24/CRD1_card_of_the_calm_charge_form/DEPARTURES.md#L12). Record G8 for this version as **undecided under the original control, met under the revised control**. Strictly applying the original control would give the calm-charge card 8 / 5 / 4 instead of 9 / 5 / 3. Both solvers still show zero extra modes on 192 even-clock patches. This is finite evidence about that action. It leaves Form B's score unchanged.

## 4. Wide binaries and data integrity

[ESA released DR4 on 2 December](https://www.esa.int/media/about-us/directorates/science/gaia/gaia-data-release-4-event). [The local check](gaia.txt) matched 54 frozen pins across 48 paths. Of 137 inventory files, 134 match the release snapshot. The differences are the approval log, a diagnostic veto specification and the NSS fetcher. The registered catalogue and outcome map match their original local commits `f099fe2f8c` and `57de6b9325`.

All 12 G3 files match the recorded SHA-256 values. Among 5,013,512 input rows, the 14,832 selected stars appear once each. All 7,416 pair separations, distances and transverse speeds agree with the original arithmetic to within 10⁻⁹ in kAU, pc and km/s respectively. This checks the computation that was used, including its original treatment of the sky coordinates. It does not authenticate ESA's archive independently, repeat the selection or validate the original motion subtraction physically.

| Velocity scale estimate | Canonical | Alternative |
|---|---:|---:|
| Registered, with combined uncertainty | 1.1375 ± 0.0629 | 1.1575 ± 0.0572 |
| Mean over 200 other selection seeds | 1.1187 | 1.1256 |
| Same draws with vector motion correction | 1.0902 | 1.1040 |
| Same draws with motion and parallax corrections | 1.0734 | 1.0986 |

Only 6 of 200 other draws reach the registered canonical estimate and none reach the alternative. The [registered result](../../dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/RESULT_WIDE_BINARIES_2026-12-02.md#L8-L33) was 2.19 and 2.75 standard errors above unity. Neither reaches the registered threshold of 3. The stricter chance-alignment cut also failed the stability check in all 51 builds. Later estimates are exploratory, share observations and do not replace the registered verdict. Seed scatter measures algorithm sensitivity, not total measurement error.

**Publication gap.** The [public WBM1 snapshot](https://github.com/carlzimmerman/zimmerman-formula/blob/4e6658dfee49b79ce2b21ef6528cb1d04e31ccec/closure_2026_12_23/WBM1_full_map_of_wide_pairs/RESULT.md#L36-L42) calls 1.110 / 1.120 an average. Those values came from a single catalogue built with many trials. The local WCN1 correction (`4249be6c87`) distinguishes that catalogue from the mean of 200 draws. It also flags simulations that omitted a high-velocity selection cut. Its eight corrections were marked drafts. This audit makes no deposit.

[seed_fits.csv](seed_fits.csv) contains the fitted values only, rounded to ten decimal places, extracted from local WCN1 draw files at offsets 1–100 and 101–200. Each row gives the seed offset, selected pair count and the first fit value per normalization in fields 2 through 5 (zero-based). These are the original processing, parallax correction, vector correction and both corrections, respectively. The check recomputes the summaries from those values. It does not refit the 200 catalogues. Source SHA-256 values follow.

```text
75c11595ab84d6935cbbbb04da68cd7a0b1eff0739a36625e87e38eeaa9e36f8  draw_1.json
59df2f4668fd9ba0aacd8c7345c40540d9d437f12c549841799d2a52ebb22854  draw_101.json
```

## 5. Other integrity issues in local history

- On 17–18 December, `15e2f98e89` and `2e4767a52b` removed 154 and 118 tracked paths. Neither has a Claude co-author trailer. Restoration commits `7112f91720`, `a67bf32974` and `deda98a6ce` brought them back. All 272 paths are tracked at the audit cutoff. The first removal also rolled back the check for the December 16 tally in the Qwen closure checker. The working copy contained that check again while the audited local commit lacked it. This is a reason to isolate concurrent Git indexes.
- On 19 December, `91fd220cee` changed STRNO8's frozen S4 expression and tolerance from 10⁻¹⁰ to 2 × 10⁻⁵ in the result commit. The expression changed too, so simply applying the previous tolerance to the new quantity would be invalid. The 66/66 result cannot count as an unchanged preregistered test. There is no Claude co-author trailer. This affects a string-amplitude side calculation.
- Local Claude-credited commits `4efd3b8e2f` and `3ae7e19fb8` removed and restored WBM20. Comparing `a14255a389..3ae7e19fb8` shows 40 traceback lines removed from one test log. The numerical output and inconclusive verdict remained. Keep failure logs alongside corrected runs.

## Scope and limits

The local history screen ends at `e761fdba60` on 26 December at 07:18:31 Eastern. It counts 6,868 commits since 2 December midnight and 3,194 in the final seven days. Git recognizes Claude co-author trailers in 5,027 and 2,812 respectively. These are metadata counts. I inspected selected changes and their source records in depth, including the later G8 update through local `fce073c4eb`. The corresponding public snapshot was `4e6658dfee`. Local and public histories have different hashes. Some local commits are unavailable in a GitHub-only checkout. No private messages, raw FITS files or unrelated working changes are part of this audit.

```bash
for start in 2026-12-02T00:00:00-05:00 2026-12-19T07:18:31-05:00
do
  git rev-list --count --since="$start" e761fdba60
  git log --since="$start" e761fdba60 --format='%h %(trailers:key=Co-Authored-By,valueonly,separator=%x2c)' | grep -c Claude
done
```

The audit distinguishes an original reading from any later reinterpretation. It makes no changes to the underlying records. Future comparisons should apply identical eligibility and sensitivity rules to both models, retain every preregistered outcome and label amended analyses separately.
