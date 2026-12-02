# ARA3 gate G6: outer globular clusters, recomputed for Arm A's kernel

The word and the reasons are in `RESULT.md` (first line). This file covers what D10 did, what this lane changed,
the files, and how to rerun everything.

> The Gaia DR4 wide-binary fit carried no registered label when this was written. kappa = 1/2 FITTED. Footings never
> pooled. Rule 6 stays ADOPTED. This lane adopts nothing and commits nothing. Literature reads are PROVISIONAL.

## 1. What the record's row (D10) computed

All paths are relative to the repository root. D10 is `doors_push_2026_10_22/D10_native_Lstar/` (frozen e3333cb274,
amendment A1 ecec1ce9e7, result 3ac0573063). Its inputs were unchanged in the working tree when this lane ran.

| item | what D10 did | where |
|---|---|---|
| clusters | NGC 2419, Pal 3, Pal 4, Pal 14. The primary set is NGC 2419, Pal 4 and Pal 14 (as in CFG820). Pal 3 is reported only | `d10_native_lstar.py:51`; `d10_native_lstar.out:4-7` |
| dispersions | One RV bin per cluster from Baumgardt's profile table (retrieved 2026-09-03): Pal 4 0.88 (+0.20/-0.17) km/s, N 23, R 26.71"; Pal 14 0.71 (+0.18/-0.14), N 16, R 77.12"; Pal 3 1.70, N 22. For NGC 2419, CFG332 interpolates its three bins to r_h,l in log-log: 4.771 +- 0.481, N 62. The quoted error is the mean of the up and down errors | `real_research/data/globular_clusters/baumgardt_gc_veldisp_profiles.tsv`; `campaign_fresh_gravity/CFG332_globulars_three_routes/cfg332_globulars.py:53-62`; `d10_native_lstar.py:32-50` |
| light, size, distance | L_V comes from apparent V, E(B-V) and Baumgardt's distance. Plummer a = r_h,l, and the mass follows the light (no segregation) | `cfg332_globulars.py:55`; D10 `FROZEN_CRITERIA.md:34-35` |
| law | The C4-literal stiffened sector (gamma_F = 0), solved as two scalar equations. **At L* = 0 it is AQUAL with form B's simple mu = x/(1+x)**; as L* goes to infinity it is Newton | D10 `FROZEN_CRITERIA.md:14-25` (line 24); `d10_solver.py:23-26`, `:131-139` |
| external field | The cluster sits in a uniform total Galactic field at its present R_GC. The field is the simple-law field of a Hernquist baryon mass (a_H = 3 kpc; M_b 4e10 / 6e10 / E_hi, where E_hi matches the E2 kinematic total at 8 kpc). The 2D axisymmetric problem is solved nonlinearly. There is no orbit, no tides, no time dependence. x_e = 0.07-0.21 | D10 `FROZEN_CRITERIA.md:24-26, 41-43`; `d10_native_lstar.py:53-59`; `d10_solver.py:142-153`; `d10_native_lstar.out:8-9` |
| dispersion model | Isotropic Jeans on the monopole of the radial field. The projected sigma_p is taken at the RV bin's radius (E-P). E-V (virial) and E-W (Wolf) are variants | D10 `FROZEN_CRITERIA.md:36-40`; `d10_solver.py:222-243` |
| M/L priors | Per cluster. P1 is log-normal SPS 1.6, 0.15 dex. P2/P3 are CFG332 Route 2 MF-slope branches K/S: Pal 4 0.60/0.67, Pal 14 0.87/1.09, NGC 2419 1.02/1.34 (width about 0.16 dex). The likelihood is marginalised over a 15-point grid from 0.1 to 8 | D10 `FROZEN_CRITERIA.md:44-45`; `d10_native_lstar.py:264-273` |
| binaries | CFG334 generator: single epoch, f_b = 0.3 (0 / 0.1 / 0.5 reported), DM91 periods. A per-cluster error e_c is calibrated to eso/so. The likelihood is a KDE of the simulated ln sigma-hat | D10 `FROZEN_CRITERIA.md:47-51`; `d10_native_lstar.py:148-188, 241-262`; `d10_native_lstar.out:42-45` |
| statistic, cells | chi2(L*) = -2 sum ln of the marginal likelihood. The L* grid is AQUAL, 24 values from 2 to 500 pc, and Newton. The 18 cells are 2 footings x P1-P3 x E_lo/E_mid/E_hi, at f_b 0.3 and E-P. "Excluded" means dchi2 > 3.84 against the minimum over the whole grid, Newton included | D10 `FROZEN_CRITERIA.md:52-54`; `d10_native_lstar.py:268-298` |
| numbers | The AQUAL (unscreened law) dchi2 is 4.89-20.93 canonical and 6.19-22.80 alt. That is "excluded in all 18 cells, 4.9-22.8". Newton's dchi2 is 0.05-2.47, so no finite L* beats Newton. Per cluster at the central cell (canonical), AQUAL gives Pal 4 12.78, Pal 14 5.30, NGC 2419 1.36, and Pal 3 prefers AQUAL (1.85 at Newton). Predicted sigma at Ups 1.67 (AQUAL / Newton / observed): Pal 4 2.16 / 0.97 / 0.88; Pal 14 1.41 / 0.56 / 0.71; NGC 2419 5.81 / 4.36 / 4.77 | `d10_native_lstar.out:48-74, 89, 93`; D10 `README.md:18-20`; `covariant_push_2026_10_22/THEORY_V3_DRAFT.md:89` |

**Not stated in the record's row.** Measured against Newton alone, D10's AQUAL is NOT excluded in 2 of the 18 cells:
canonical P2 E_hi gives 2.42 and alt P2 E_hi gives 3.74 (reproduced in `g6_arm_a_globulars.out`, block A3). The
"all 18 cells" wording uses a minimum that includes D10's stiffened L* curve.

## 2. What this lane did

- **`g6_solver.py`** imports D10's grid, Plummer functions and Jeans projection read-only. It generalises only the
  flux law, from p = v/(1+|v|) to p = q(|v|) v with q = 1 - mu, for any kernel. Kernels:
  - D10's simple kernel.
  - Arm A: mu = 1 - exp(-sqrt y(x)), with y(x) found from x mu(x) = y by a monotone Newton iteration.
  - Two reported kernels: mu_2 (standard) and mu_10 (sharp).
  - The planted twin: the argument slip mu(x) = 1 - exp(-sqrt x).

  It also adds a Plummer tracer with its own scale and a Fourier linear route for any kernel.
- **`g6_arm_a_globulars.py`** applies the rule in `G6_CRITERIA.md`, which was written before any Arm A number.
  - It reproduces D10 first, with three checks:
    - A1: the simple kernel reproduces D10's stored sigma tables at AQUAL and at Newton, all 24 x 15 x 3, to 2.6e-14.
    - A2: the binary likelihood tables and e_c match exactly when recomputed with D10's seeds.
    - A3: D10's 18-cell table (L*_95, dchi2 AQUAL / Newton, chi2_min) matches exactly.
  - It then checks Arm A's kernel:
    - B1: the inversion.
    - B2: the Jacobian.
    - B3: the isolated 2D solve against the algebraic nu_RAR law, 1.7e-4.
    - B4: the linear external-field solve against the Fourier route, 2.6e-3.
    - B5: convergence, 8.4e-4.
    - B6: the reported kernels.
  - It then solves Arm A in every cell with the MW field from Arm A's own law (D10's field is a variant), applies the
    record's statistic, prints the word and the robustness variants, and reports the rest.
- **`g6_followups.py`** was written after the first run. It is reported only and does not change the word.
  - Mass segregation in three geometries, in all 18 cells:
    - S1: the variant named in the criteria, with the tracer at 0.8 a.
    - S2: the tracer at r_h,l and the mass at 1.25 r_h,l.
    - S3: the mass/light scale from Baumgardt's N-body fits.
  - The M/L Arm A needs for Pal 4, set against the mass in directly counted Pal 4 stars (Frank et al. 2012).
- **`g6_regimes.py`** is context, not a gate. It places the clusters and the wide binaries in Arm A's own variables
  (y_int, x_e).

## 3. Files

| file | what |
|---|---|
| `G6_CRITERIA.md` | the rule, written before any Arm A number. The twin's wording was changed before any number; the reason is in the file |
| `g6_solver.py` | general-kernel AQUAL solver on D10's grid; kernels; tracer Jeans; Fourier route |
| `g6_arm_a_globulars.py`, `.out`, `_results.json` | main run: 10/10 checks PASS, exit 0, 785 s, peak RSS 0.75 GB |
| `g6_arm_a_globulars_TWIN.out`, `_results_TWIN.json` | planted twin: B1, B3 and B4 FAIL, exit 1 (CAUGHT) |
| `g6_followups.py`, `.out`, `_results.json` | segregation geometries and M/L against counted stars. F1 (baseline reproduces the main run) PASS |
| `g6_regimes.py`, `.out` | where the globulars and wide binaries sit in (y_int, x_e). Check PASS |
| `RESULT.md` | the word, the reasons, the literature, the caveats |

## 4. Reproduce (from the repository root)

```
D=closure_2026_12_03/ARA3_action_search_all_gates/gateG6_outer_globulars
OMP_NUM_THREADS=1 nice -n 10 python3 $D/g6_arm_a_globulars.py           # ~13 min; prints A1-A3, B1-B6, the row, the word; exit 0
OMP_NUM_THREADS=1 nice -n 10 python3 $D/g6_arm_a_globulars.py --twin    # ~3 s; planted argument slip; B1/B3/B4 FAIL; exit 1
OMP_NUM_THREADS=1 nice -n 10 python3 $D/g6_followups.py                 # ~5-6 min; needs the main run's json; F1 + reported tables
python3 $D/g6_regimes.py                                                # < 1 s
```

Python 3 with numpy 1.26.4 and scipy 1.14.1. D10's scripts and json are read, never written.
