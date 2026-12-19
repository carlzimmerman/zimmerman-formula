# D7 — cluster sign reversal (P4): can it be tested from data now?

**Answer: no.** The record's 153-galaxy baseline contains exactly **one** dense-environment
sample — Ursa Major, n = 26 — and the three clusters D7 names as the replication target
(Virgo, Fornax, A1367) contribute **n = 0, 0, 0**. The UMa slope is reproduced exactly
(`-0.0832 +- 0.0584`, record row `-0.083 +- 0.059`) and is **not** a 3-sigma reversal
(`-1.42 sigma`). What the data *do* support is a narrower claim: the UMa slope differs from
the field slope by `-0.245 +- 0.070` (`-3.48 sigma`). That is a statement about a difference
between two environments in one sample, not a 3-sigma reversal, and it is not the datum D7
asked for. D7 stays OPEN; the datum needed is named at the end.

*Information only; adopts nothing; moves no gate word. Footings are never pooled (here the
estimator is footing-blind by construction — see §2).*

---

## 1. What D7 asks

Door D7 (DOOR_LEDGER_2026_12_18 §3.7) records the one dense-environment subsample, UMa
(n = 26), at `-0.083 +- 0.059` (record row) / `-0.040 +- 0.074` (P1 fixed-Upsilon, n = 21) /
`-0.100 +- 0.072` (n = 26, independent errors) — reversed, not significant — and states:

> "A `>=3 sigma` replication of the UMa reversal in a larger cluster sample (A1367, Virgo,
> Fornax) discriminates the two surviving readings [signed clock D3 vs environment-coupled]
> and would be the first evidence that the second argument is environment-*signed*."

So the door needs a *negative slope at 3 sigma in a second dense environment*.

## 2. Estimator and its exact reproduction

Form-B, identical to R1/R3, one point per galaxy:

```
y = yN = gbar/a0,  R = gobs/g_B,  nu = (1 + sqrt(1 + 4/y))/2
a0_eff/a0 = y R nu (R nu - 1) = (gobs^2 - gbar^2)/(gbar a0)
slope = d log10(a0_eff) / d log10(SBeff)
```

`d7_slopes.py` reproduces the record to the last digit on the same 153 rows:

| quantity | record (R1 / SB4) | this script |
|---|---|---|
| all 153 | `+0.1312 +- 0.0345` | `+0.1312 +- 0.0345` |
| UMa (n = 26) | `-0.083 +- 0.059` | `-0.0832 +- 0.0584` |
| exclude UMa (n = 127) | `+0.162 +- 0.039` | `+0.1622 +- 0.0389` |

**Footings.** `a0_eff` is a data-only quantity; the canonical and alt footings differ only in
the unit `a0`. Multiplying by each footing and differencing gives a maximum relative
disagreement of `4.8e-7` (rounding in the pinned file), so every slope below is identical on
both footings to machine precision. Nothing is pooled.

## 3. Step 1 — environment census of the 153

`d7_membership.py` writes `d7_membership.csv` (153 rows, one `source` string per row). No
membership is inferred from the rotation-curve data; each row is a flag carried by SPARC
Table 1 or an entry in a published catalogue.

| class | n | basis (per-row source string) |
|---|---|---|
| `uma_cluster` | **26** | SPARC Table 1 `f_D = 4` — Lelli, McGaugh & Schombert 2016, AJ 152, 157, Table 1 note 2: "4 = Ursa Major Cluster of Galaxies" |
| `uma_cloud` | 5 | Tully 1988 group code beginning `12` (UMa complex) but `f_D != 4`: NGC3992 (f_D=5, 23.7 Mpc), UGC06446 (12.0), UGC02953 (16.5), UGC03580 (20.7), UGC07125 (19.8) |
| `virgo` | **0** | VCC (Binggeli, Sandage & Tammann 1985, AJ 90, 1681): zero name matches against the 153, and zero 3-arcmin positional matches of the 61 NGC/IC rows against VCC positions (B1950 precessed to J2000) |
| `fornax` | **0** | FCC (Ferguson 1989, AJ 98, 367): no FCC galaxy in the 153; none of the 153 lies within 6 deg of NGC 1399 |
| `a1367_outskirt` | 1 | UGC06614 — 2.97 deg from the A1367 centre, cz 6359 km/s (NED); ~4.8 Mpc in projection at 92 Mpc, i.e. **outside R200** |
| `coma_outskirt` | 1 | IC4202 — 3.82 deg from the Coma centre, cz 7123 km/s (NED); ~6.6 Mpc in projection at 100 Mpc, **outside R200** |
| `group` | 56 | Tully 1988 Nearby Galaxies Catalog group id (VizieR VII/145/groups), any group code not beginning `12` |
| `field` | 64 | no Tully 1988 group entry |

Three cross-checks worth stating plainly:

* `f_D = 4` (26) is a strict subset of Tully 1988's UMa complex (`12 -1` = 28 galaxies, plus
  three more with codes `12 -0`, `12 -6 +1`, `12+15+15` = 31). The five extra galaxies are not
  in the record's UMa sample because SPARC gives them `f_D = 1` (their distances are Hubble-flow
  values of 12.0-23.7 Mpc, not the 18.0 Mpc cluster distance). **This matters**: the reversal is
  present in the 26 distance-coherent galaxies and absent in the 31-galaxy complex (§4).
* The SPARC 175 (master file) contains **no Virgo Cluster Catalog entry at all**, so the
  exclusion is a property of the sample, not of the 153-row cut. The record has never held a
  Virgo, Fornax or A1367 rotation curve.
* **Naming trap, checked.** A naive coordinate match flags `UGC07399` against VCC 437 (a Virgo
  dE5,N at cz 1474 km/s). It is a false positive from the UGC addendum entry *UGC 7399A*
  (12h18.3m, +17 46 B1950). The SPARC object is the main UGC 7399 (12h18.2m, +46 35 B1950,
  i.e. J2000 ~12h20m +46.3), in the same ~8 Mpc CVn field as NGC 4288 (cz 531 km/s); its
  103 km/s rotation curve and 8.43 +- 2.53 Mpc flow distance (`f_D = 1`) exclude Virgo.
  Virgo count stays 0.

## 4. Step 2 — slopes by environment

`d7_slopes.py` → `d7_results.json`. OLS on `log10 a0_eff` vs `log10 SBeff`; `boot95` is a
4000-draw bootstrap of the slope.

| sample | n | slope | se | sigma | boot95 |
|---|---|---|---|---|---|
| all 153 | 153 | `+0.1312` | 0.0345 | +3.80 | `[+0.063, +0.198]` |
| **UMa (f_D = 4)** | **26** | **`-0.0832`** | **0.0584** | **-1.42** | `[-0.208, +0.027]` |
| UMa, Q = 1 | 14 | `-0.1518` | 0.0689 | -2.20 | `[-0.290, -0.018]` |
| UMa complex (all `12*` codes, mixed distances) | 31 | `+0.0353` | 0.0711 | +0.50 | `[-0.121, +0.214]` |
| UMa + 2 cluster outskirts | 28 | `-0.0762` | 0.0556 | -1.37 | `[-0.184, +0.025]` |
| Virgo | **0** | — | — | — | not computable |
| Fornax | **0** | — | — | — | not computable |
| A1367 (outskirt only) | 1 | — | — | — | not computable |
| Coma (outskirt only) | 1 | — | — | — | not computable |
| Tully groups, not UMa | 56 | `+0.1547` | 0.0554 | +2.79 | `[+0.054, +0.267]` |
| field (no group) | 64 | `+0.1822` | 0.0560 | +3.25 | `[+0.068, +0.300]` |
| exclude UMa (record cut) | 127 | `+0.1622` | 0.0389 | +4.18 | `[+0.086, +0.238]` |

**No cluster subsample reaches 3 sigma.** The largest negative significance anywhere is
`-2.20 sigma`, and that cell is a post-hoc cut (UMa ∩ Q = 1, n = 14) selected *because* it is
the most negative — it is not evidence at its face value.

### 4.1 The number that is significant, and what it does not say

```
slope(UMa) - slope(non-UMa) = -0.0832 - 0.1622 = -0.2450 +- 0.0704   (-3.48 sigma)
(using the 26-vs-127 cut; against the 122 non-UMa-complex galaxies: -0.2366 +- 0.0705, -3.36 sigma)
```

This says UMa's slope differs from the field's. It does **not** say UMa's slope is negative at
3 sigma — that is `-1.42 sigma`. The two statements are compatible: a slope can be
indistinguishable from zero and still be inconsistent with `+0.16` at 3.5 sigma. D7's criterion
is the first kind of statement, and it fails.

The same contrast survives the obvious range control. UMa sits at high SBeff
(`log SBeff` 1.17–3.28, median 2.40) where the field relation is shallower, so:

| same SBeff window [1.17, 3.28] | n | slope | se |
|---|---|---|---|
| field in window | 50 | `+0.1356` | 0.0730 |
| group galaxies in window | 45 | `+0.1484` | 0.0716 |
| UMa | 26 | `-0.0832` | 0.0584 |

So the sign difference is not a SBeff-range artefact.

### 4.2 It is a rotation, not a level shift

Fitting a common slope plus a UMa offset:

```
slope = +0.1356 +- 0.0349 ;  UMa offset = -0.0612 +- 0.0708 dex  (-0.86 sigma)
```

UMa is **not** significantly offset from the field relation at fixed SBeff. The reversal is a
change of *slope* pivoting near the UMa mean, not an amplitude shift. That matters for the
environment-coupled reading: a simple "a0 is boosted/suppressed in dense regions" model
predicts an offset, and there is none at 1 sigma.

### 4.3 Robustness

* **Leave-one-out inside UMa:** slope stays in `[-0.1038 (UGC07089), -0.0400 (UGC06667)]`.
  No single galaxy drives the sign.
* **The reversal lives in the distance-coherent subset.** Widening UMa from the 26 `f_D = 4`
  galaxies to Tully's 31-galaxy UMa complex — adding five galaxies whose SPARC distances are
  Hubble-flow values (12.0-23.7 Mpc) rather than the 18.0 Mpc cluster distance — moves the slope
  from `-0.0832 +- 0.0584` to `+0.0353 +- 0.0711`. Either the reversal is specific to the
  galaxies whose distance is the cluster distance, or the five added galaxies carry distance
  errors of `-0.18` to `+0.12` dex in `a0_eff` that scramble them. The data in hand cannot
  separate those two readings.
* **Permutation:** only `p = 0.0041` of random 26-galaxy draws give a slope as negative as
  UMa's. Read this as "UMa is an unusual 26-subsample", not as a formal detection: the
  random-draw slope distribution is narrower than the OLS error of a fixed 26-sample.
* **A coherent distance error cannot manufacture it.** All 26 UMa galaxies carry the single cluster
  distance 18.0 Mpc (`f_D = 4`). A coherent distance error scales every `a0_eff` by `1/lambda`,
  i.e. shifts `log10 a0_eff` by a constant `-log10 lambda` — a pure intercept shift, zero effect
  on the slope. Cluster depth does add differential scatter: +-1 Mpc at 18 Mpc is
  `+-0.023 dex`, against `0.179 dex` observed scatter inside UMa.
* **But M/L freedom does matter.** The record's own P1 fixed-Upsilon re-fit gives
  `-0.040 +- 0.074` (n = 21): freezing the mass-to-light ratio halves the reversal. The UMa
  signal is partly carried by the M/L freedom, which is exactly the exposure D5 names.
* **Within UMa there is no radial trend.** Spearman(residual, cluster-centric radius)
  `rho = +0.08`, `p = 0.69` (n = 26); inner half residual `-0.102` dex vs outer half `-0.036`.
  A dense-core origin is not visible, but n = 26 cannot exclude one.

### 4.4 How far from 3 sigma this is

At n = 26 and the observed UMa scatter, the 3-sigma detection floor is `|slope| >= 0.175` —
2.1x the observed `0.083`. Holding the slope and scatter fixed, a 3-sigma *reversal* needs
**n ~ 115** UMa-like galaxies, i.e. 4.4x the only dense sample in existence.

## 5. Step 3 — what the 2025–2026 literature has

Searched 2026-12-19 (arXiv API + web). **No paper found in these searches tests the a0–SBeff
slope in a cluster galaxy sample, and none reports the UMa reversal or a cluster sign flip.**
The nearest items:

| work | date | what it says | bearing on D7 |
|---|---|---|---|
| *Deviations from the RAR in the central galaxies of clusters, subclusters, and groups*, A&A **708**, A258 (arXiv:2603.23591) | 13 Apr 2026 | 17 early-type galaxies, GC Jeans modelling: cluster/subcluster/group **centrals** show enhanced accelerations tracing the cluster RAR; **"isolated and non-central galaxies adhere to the standard RAR"** | closest published test; cuts against a universal environment-signed a0 for non-central cluster galaxies, but it measures RAR *shape* in ETGs, not the SBeff slope in disks |
| Da Silva, *One acceleration scale under correlated rotation-curve noise: hierarchical inference from SPARC*, arXiv:2612.25635 | 15 Dec 2026 | 153 SPARC galaxies, GP-correlated noise: intrinsic scatter of `log a0` falls 0.41 → 0.19 dex; `a0` **increases with surface brightness, beta = +0.15 +- 0.03 dex/dex (3.8 sigma)**, driven by galaxies fainter than ~30 Lsun/pc^2 | independent confirmation of the record's baseline slope (`+0.1312 +- 0.0345`); **no environment split** |
| Da Silva, *Cusps, cores, and one acceleration … full SPARC sample*, arXiv:2610.05871 | 5 Oct 2026 | full 175-galaxy SPARC: `a0 = (1.13 +- 0.02)e-10 m/s^2`, scatter 0.14 dex | a0 normalisation, not environment |
| Urueña Palomo, *Machian MOND: a variable a0 in galaxy clusters*, IJMPD (arXiv:2608.04894) | 5 Aug 2026 | `a0` promoted to a variable set by mass external to the enclosed region; reproduces the cluster boost | a worked "environment-coupled a0" model — the reading D7 would test, still without a galaxy-scale test |
| Dantas, Ribeiro & Capelato, *The RAR in Galaxies and Clusters from a Two-component, Virial-motivated Framework*, ApJ (arXiv:2607.29314) | 31 Jul 2026 | joint galaxy+cluster RAR in a virial framework | theory |
| Combes, *MOND and galaxy clusters*, arXiv:2611.08702 | 5 Nov 2026 | review: MOND fits rotation curves, clusters remain the challenge | context |
| Haubner et al., *Apertif: HI rotation curves for 568 galaxies*, A&A **714**, A250 (arXiv:2610.20718) | 2026 | 568 homogenised HI rotation curves, wide-field | data engine for a future cluster sample (Apertif's fields do not target Virgo or Fornax) |
| *A Unified HI Rotation Curve Corpus … SPARC, THINGS, LITTLE THINGS, WALLABY DR2*, arXiv:2604.13489 | 15 Apr 2026 | 423–438 galaxies, one format | WALLABY DR2 is the first corpus with cluster-field galaxies |
| BIG-SPARC (Schombert, Pisano et al., IAU Proc.) | 2026 | ~4000 galaxies with HI datacubes (APERTIF, ASKAP, ATCA, GMRT, MeerKAT, VLA, WSRT) + WISE photometry, homogeneous RCs and mass models | the survey that can actually deliver D7 |

Background worth keeping: Sanders & Verheijen (1998, ApJ 497, 222) fitted the Verheijen UMa
Hα sample in MOND — UMa has been a MOND test-bed for 28 years, and the record's reversal is the
first claim that its a0–SBeff slope is *negative*.

## 6. Step 4 — verdict

**D7 cannot be closed, and it cannot be moved.** Three independent reasons, any one sufficient:

1. **No replication sample exists in the record.** Virgo n = 0, Fornax n = 0, A1367 n = 0
   (virial); the two cluster-region galaxies present (IC4202 in the Coma infall region,
   UGC06614 near A1367) are single objects 5–7 Mpc in projection outside R200.
2. **The one dense sample is 1.4 sigma, not 3 sigma**, and needs ~115 galaxies to reach 3 sigma
   at its own slope and scatter. It also loses half its amplitude when Upsilon is frozen, and it
   disappears entirely (`+0.035 +- 0.071`) if the sample is widened to the 31-galaxy UMa complex
   with its mixed Hubble-flow distances.
3. **No external dataset supplies the datum either.** The 2026 literature contains no
   cluster-galaxy a0–SBeff measurement; the closest work (A&A 708, A258) measures RAR *shape*
   for cluster centrals and finds non-centrals consistent with the standard RAR.

**What is true and worth keeping** (none of it a gate word):

* The record's baseline result is independently confirmed in 2026: `+0.1312 +- 0.0345` here,
  `beta = +0.15 +- 0.03` in arXiv:2612.25635.
* The UMa reversal is real *as a difference*: `-3.48 sigma` against the field slope, robust to
  leave-one-out, to the Q = 1 cut, and to matching the SBeff range. It is not a level shift
  (`-0.9 sigma` offset).
* It is confined to the one environment where every galaxy carries the same cluster distance
  (`f_D = 4`, 18.0 Mpc). A coherent distance error there moves the intercept only (§4.3) and
  cannot generate the slope; what stays unmodelled is the cluster's internal depth
  (`+-1 Mpc` -> `+-0.023 dex`, small against the 0.179 dex UMa scatter) and any UMa-specific
  M/L–SBeff trend, which the fixed-Upsilon re-fit shows is not negligible.

**The datum still needed** (unchanged in kind from the ledger, now quantified): resolved
rotation curves plus homogeneous 3.6-um (or WISE W1) surface photometry for **>= 100 disk
galaxies in at least two clusters**, with per-galaxy distances good to ~10% and independent
M/L information, so that the a0–SBeff slope can be measured to `+-0.05` in each cluster.

**Can a near-term survey supply it?** Yes, plausibly within 2–4 years, for the first time:

* **MeerKAT Fornax Survey** (Serra et al. 2023, A&A 673, A146; papers I–VI through 2026) —
  deep HI in Fornax, kinematics for cluster dwarfs and spirals.
* **WALLABY / ASKAP** DR2–DR3 — the Fornax and Hydra fields are WALLABY science fields; the
  first rotation curves are already in the unified corpus (arXiv:2604.13489).
* **VIVA** (VLA Imaging of Virgo in Atomic gas, Chung et al. 2009) — HI imaging of ~50 Virgo
  spirals; rotation curves exist but were never assembled into a RAR sample.
* **BIG-SPARC** (~4000 galaxies from APERTIF/ASKAP/ATCA/GMRT/MeerKAT/VLA/WSRT + WISE) — the
  homogenisation step that would make a Virgo/Fornax subsample analysable in the same form-B
  estimator used here.

Until one of those produces >= 100 cluster rotation curves with per-galaxy distances, D7 is
**OPEN — named datum, not in hand**, and the UMa row stays what the ledger already says it is:
reversed, not significant.

## 7. Sources

**Record / data**
* `deepseek_push/AGENTS_2026_12_18_DOOR_LEDGER/DOOR_LEDGER_2026_12_18.md` §3.7 (D7), §1 (G15/G16).
* `qwen_4_push/AGENTS_2026_12_12/QW11_MONKEY_REPIN/pinned/data_v3.json` (153 SPARC rows, canonical + alt).
* `closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc/SPARC_Lelli2016c.mrt` + `rotmod/`.
* `deepseek_push/AGENTS_2026_12_18_R1_ROBUSTNESS/r1_robustness.py` (estimator, baseline numbers).

**Catalogues used for membership (all queried 2026-12-19)**
* Lelli, McGaugh & Schombert 2016, AJ 152, 157 — SPARC Table 1, `f_D` column and note 2.
  https://doi.org/10.3847/0004-6256/152/6/157
* Tully 1988, *Nearby Galaxies Catalog* (Cambridge UP) — group ids via VizieR VII/145/groups.
  https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=VII/145
* Binggeli, Sandage & Tammann 1985, AJ 90, 1681 (VCC) — VizieR J/AJ/90/1681, `Memb` and `ID`.
  https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/AJ/90/1681
* Ferguson 1989, AJ 98, 367 (Fornax Cluster Catalog, FCC).
* Karachentsev, Makarov & Kaisina 2013, AJ 145, 101 (UNGC) — cross-check of nearby dwarfs.
  https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/AJ/145/101
* NED object pages for cz: IC 4202 (`7123 km/s`), UGC 06614 (`6359 km/s`).
  https://ned.ipac.caltech.edu/

**2025–2026 literature (URLs, retrieved 2026-12-19)**
* A&A 708, A258 (2026): https://www.aanda.org/articles/aa/full_html/2026/04/aa58664-25/aa58664-25.html ; arXiv:2603.23591
* arXiv:2612.25635 — https://arxiv.org/abs/2612.25635
* arXiv:2610.05871 — https://arxiv.org/abs/2610.05871
* arXiv:2608.04894 — https://arxiv.org/abs/2608.04894
* arXiv:2607.29314 — https://arxiv.org/abs/2607.29314
* arXiv:2611.08702 — https://arxiv.org/abs/2611.08702
* arXiv:2610.20718 / A&A 714, A250 (2026) — https://arxiv.org/abs/2610.20718
* arXiv:2604.13489 — https://arxiv.org/abs/2604.13489
* Sanders & Verheijen 1998, ApJ 497, 222 — https://iopscience.iop.org/article/10.1086/305986
* MeerKAT Fornax Survey (Serra et al. 2023) — https://sites.google.com/inaf.it/meerkatfornaxsurvey

**Files in this directory**
* `d7_membership.py` → `d7_membership.csv` (153 rows, per-row provenance)
* `d7_slopes.py` → `d7_results.json` (all slopes, bootstraps, contrasts, power numbers) and
  `d7_pergalaxy.csv` (per-galaxy `a0_eff` and `log SBeff`)
* `D7_memo.md` (this file), `README.md`
