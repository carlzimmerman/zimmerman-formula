# Wins since the last flagship, and what to publish

2026-12-21, about 21:10. Covers everything after flagship v1.21 (2026-12-20). Information only: adopts nothing, moves no gate
word, deposits nothing. kappa = 1/2, 5.41 and L* are FITTED. The two versions of a0 (canonical / alt) are never pooled.

**No breakthrough.** kappa = 1/2 is still not derived, and no healthy complete theory was found. Several solid results are new
and unpublished. Four live Zenodo records need a correction first.

## 1. Fix first: four live records

| record | what is wrong | what it should say |
|---|---|---|
| 262 companion stars, 10.5281/zenodo.25397900 | Zimmerman 55, 70 and 170 were already in published wide-pair catalogues | 259 |
| 98 companion stars, 10.5281/zenodo.25400156 | 11 were already catalogued; 97 of the 98 Gaia DR3 ids in `WBC16_new.csv` are rounded and unusable (the DR4 ids are exact) | 87, with exact ids |
| Gaia DR4 first measurements, 10.5281/zenodo.24808043 | prints the Milky Way's speed at the Sun from Cepheids as 240.2 +- 7.2 km/s; 991 of the stars lie far outside the Milky Way, most in the Andromeda and Triangulum fields | about 227 to 228 km/s; its verdict labels do not change ([OCR1C](../OCR1C_corrected_parallax_gate/RESULT.md)) |
| Flagship v1.21, 10.5281/zenodo.25466771 | see below | version 1.22 |

**Why the stars slipped through.** The novelty check compared DR4 ids with catalogues that use older Gaia ids. All 14 were found
again in the original catalogues, 13 with the same partner star ([table](win1_duplicates_14.csv)). They are real companions,
just not new. The journal draft and the e-mail draft to the Washington Double Star catalogue (neither sent) use the old 262 list.

**Flagship v1.21:**
- Gate card: prints 11 pass / 4 fail / 2 undecided. It is 10 / 4 / 3 since Carl's decision of 2026-12-21 on the cluster row.
- "Reachable maximum 14/17" should be 13/17 ([RHOC2](../RHOC2_all_rows_swing/RESULT.md)).
- Four references are wrong. "Relativistic MOND theory and cosmology" (Blanchet and Skordis, PRD 106, 044041) is not at that page;
  the likely intended paper is their JCAP 11 (2024) 040. Lelli 2017 has the wrong title and authors. McGaugh 2016 has a wrong
  title and author initial. Elliott 2005 has wrong initials.
- The lower end of the gravity cut-off range, 5 meV, is now 12.2 meV, a sensitivity marker and not a bound
  ([CUT2](../../closure_2026_12_20/CUT2_lab_floor_regrade/CUT2_RESULT.md)).

## 2. New and unpublished

| result | what it says | state |
|---|---|---|
| **A limit on invisible media** ([NWT1](../NWT_new_ways_to_a_theory/NWT1_response_bound/RESULT.md)) | If the extra pull in galaxies is the weight of a passive medium that matter pulls into shape, the medium needs a minimum density to keep up with a moving galaxy. At the average cosmic density it is at least 2,900 times too thin to keep 90 % of the pull, and 1,600 times to keep half | Proved on paper, partly machine-checked, blind-reviewed. A web search found no gravity version. Optics has the same argument (Shim, Monticone and Miller 2021, arXiv:2103.15697), which needs credit. **Ready for a short note** |
| **Moving galaxies keep the law** ([MBF1](../MBF_moving_body_form_b/MBF1_solution/RESULT.md)) | In form B an isolated galaxy moving at constant speed with its halo keeps at least 96.6 % of the extra pull (1 to 100 kpc, up to 600 km/s, 10 Gyr). It follows from an exact symmetry | Key step re-derived here, controls behave. Two independent computer checks are still running. Does not cover satellites or the Sun inside the Galaxy. **Flagship, once checked** |
| **The action allows every kappa or none** ([SHO32](../SHO_shutoff_swing/SHO32_two_sided_bounds/RESULT.md)) | Changing kappa is the same as rescaling the masses, so the action's own slow, weak-field equations can never pick 1/2 | Machine-checked. **Flagship** |
| **Up to 179 more companion stars** | 185 audited stars were never published; 179 pass the parallax rule of the published lists, and 64 of the 67 with velocities agree with their hosts | Still need the Pan-STARRS, SIMBAD, literature and decoy checks |
| **Velocity test of the published companions** ([WBC17](../../closure_2026_12_20/WBC17_rv_3d_check/README.md)) | Without the 14, 48 of the 49 testable stars move with their hosts; Zimmerman 266 stays flagged | Goes into the corrected star records |
| **Isolated-galaxy lensing** ([LIP1](../../closure_2026_12_16/LIP1_li_isolated_profile_test/RESULT.md), [LIP4](../../closure_2026_12_20/LIP4_li_isolated_profile_lcdm_second_mock/LIP4_RESULT.md)) | Form B, nothing fitted to these data, gives data / model 1.00 +- 0.09 at 0.5 to 1.1 Mpc. Two standard-model simulations predict 1.14 and 1.34 times the signal | Form B misses at 0.15 to 0.25 Mpc, the main KiDS lensing test still fails, and the two simulations disagree. **Wait for NWT12**, which compares the two lens samples |
| **Wide star pairs, second search** ([PAIR2](../../deepseek_push/AGENTS_2026_12_21_DR4_SWING10/PAIR2_independent_repairing_raw/RESULT.md)) | An independent search finds 7,410 of the 7,416 registered pairs again and, with the same cuts, the same excess: 1.125 / 1.140 against 1.1375 / 1.1575 | Not a sign of new gravity: the excess is 2 to 3 sigma, does not follow the law's shape and depends on two cuts and on data quality. An update to the December notes at most |

A near miss: [HBI1](../HBI1_horizon_bandwidth_inertia/RESULT.md) gives kappa 0.48 to 0.59 with nothing fitted and passes the galaxy
data, but its mechanism fails on the universe's age, the Sun's motion and lensing.

## 3. Against us since the last flagship

- **Outer Milky Way** ([GAX1](../GAX1_giant_distances/RESULT.md)): Cepheids and giants, with separate distances, both run faster than
  form B at 12 to 17 kpc. Taken together +10.4 +- 1.8 km/s (canonical) and +8.7 +- 1.8 (alt), found after the fact.
- **Clusters**: the outer-shear row went from a fragile pass to undecided. All cluster data together do not exclude form B, but the
  test is weak ([JCF1](../JCF1_joint_cluster_fit/RESULT.md)).
- **kappa**: 37 lanes and 415 counted values gave no derivation ([summary](../SHO_shutoff_swing/SWING_SUMMARY.md)).
- **Theory**: no healthy completion was found that keeps form B's passes ([HSX](../HSX_healthy_screen_model_a/SYNTHESIS.md)).
- **Satellites**: at linear order form B loses the law for a small satellite moving fast through its host's halo (NWT1).

## 4. Names that sound like wins and are not

- "Independent excess, 4.7 and 6.5 sigma" (PAIR2): carried by fast pairs that a looser cut lets in.
- "Exact form found" for 5.41 (SHARE4): 44 equally simple formulas fit as well, which is chance level.
- "One law, exponent kappa" (STATE4): not blind, and it needs an extra factor of one half.
- "New decisive" (DR4LIT9): the follow-up on that paper, GSE1, read NEITHER.

## 5. Proposed order

1. Corrected versions of the four records.
2. Flagship v1.22: the corrections, the every-kappa-or-none theorem, and the moving-galaxy result if its two checks agree.
3. A short note on the limit for invisible media.
4. The next companion list, after its checks.
5. The lens note, after NWT12.

Hold the outer Milky Way and the clusters until the lanes now running on them finish. Every deposit needs Carl's yes.

## 6. How this was checked

- Star counts: [win1_counts.py](win1_counts.py), no network. It returns the published verdict for all 304 stars of the first list, and
  its mutated twin fails. Gaia values were fetched from the ESA archive on 2026-12-21.
- The 14 stars: looked up one by one at the Harvard copy of VizieR. References: every journal reference in the flagship against
  Crossref; arXiv numbers were not checked.
- Live records: the versions and file checksums on Zenodo match the local files read here.
- Not re-run here: the lanes' own numbers. The wide-pair overlap (7,410 of 7,416) was recounted from the raw pair list. The lanes
  under `deepseek_push/` have had no separate review.
- The audit behind section 1 (`closure_2026_12_18/WBC_VER1_independent_verification/`) is not in git yet and exists only locally.
