**Superseded-snapshot notice.** This is the historical lane report written before the
parent corrections. The projected-profile defect flagged below was corrected in `E-01`;
the current statement is in `FALSIFIERS.md`, `FIRST_PRINCIPLES.md`, and `ERRATA.md`.
The arithmetic PASS and local-evidence `NOT TESTABLE` verdict remain current.

# E2 result: edge arithmetic PASS; projected profile in the parent documents is wrong; local lensing products NOT TESTABLE

Lane E2 of `ergo_1_push/EMPIRICAL_CHARTER.md`. Frozen in `FROZEN.md` (with amendment A1,
recorded before the script ran). **Information only; no gate word moves.** Canonical and
alternative footings are never pooled. No other wave-1 lane's result was read.

**Command (from repository root):**

```
python3 -B ergo_1_push/empirical_edge/e2_edge.py
```

Writes `ergo_1_push/empirical_edge/results.json`. Reads no network, edits nothing outside
`ergo_1_push/empirical_edge/`.

## 1. Arithmetic (known-answer check, not a detection) — PASS

`D0 = 0.0741` exactly, so `M_shell/M_b = (1−D0)/D0 = 9259/741 =`

```
12.4952766531713900134952766531713900134...
```

* **Parent's claim confirmed:** `12.49527665317139` is the exact ratio (difference `-1.3e-17`).
* `12.4878` is **not** `(1−D0)/D0` for `D0 = 0.0741`: it is 0.0598 % low and would require
  `D0 = 0.07414108`, i.e. `+4.1e-5` above the frozen `D0`. Verdict on the claim: **PASS**.
* `M_shell/M_b = 1/D0 − 1` (checked); total `M_tot/M_b = 13.49527665317139`.

With `G = 6.67430e-11`, `M_sun = 1.98847e30 kg`, `kpc = 3.0856775814913673e19 m`:

| `M_b` | canonical `a0=9.3603e-11` | alt `a0=1.1312e-10` | record `48/44`, `155/141` kpc | FIRST_PRINCIPLES §6 |
|---|---:|---:|---:|---:|
| `1e10 M_sun` | **50.1107 kpc** | **45.5833 kpc** | +4.40 % / +3.60 % | matches to 4 d.p. |
| `1e11 M_sun` | **158.4641 kpc** | **144.1471 kpc** | +2.23 % / +2.23 % | matches to 4 d.p. |

The rounded `48/44` and `155/141` kpc are **not** the exact values for the frozen constants;
they would need `a0` higher by 9.0 % (`1e10`, canonical, `1.0202e-10`) and 4.5 % (`1e11`,
canonical, `9.7834e-11`), and +7.3 % / +4.5 % on alt (`implied_a0` in `results.json`). They
are comparisons, not fits. Scaling `r_e ∝ sqrt(M_b)` holds exactly (`158.4641/50.1107 = sqrt(10)`).

**Independent algebra gate — PASS.** With sympy, solving the balance equation
`g_N = g²/(a0+g)`, `g = g_N + D0 a0` for `g_N` gives `g_N,edge = a0 D0²/(1−D0)`;
then `r_e² = G M_b/g_N,edge = G M_b/a0 · (1−D0)/D0²`, and `M_shell/M_b = g_c/g_N,edge =
(1−D0)/D0`. All four symbolic residuals are identically zero, and the shell mass at `r_e`
equals the law's enclosed extra mass `mh(r_e)` there.

## 2. Projected thin-shell profile — parent formula is an error (flag to fix)

`ergo_1_push/FALSIFIERS.md` F2 and `FIRST_PRINCIPLES.md` §2.4 print
`Sigma(R) = M_shell/(2 pi sqrt(r_e²−R²))`. That has dimensions of mass per **length**, and
its plane integral is `M_shell * r_e` (confirmed numerically: 50.11, 45.58, 158.46, 144.15
`× M_shell`). The correct profile (used in this lane, recorded in `FROZEN.md` A1) is

```
Sigma(R) = M_shell / (2 pi r_e sqrt(r_e^2 - R^2)),  0 <= R < r_e,  zero outside
Sigma(0) = M_shell / (2 pi r_e^2)
M_proj(<R) = M_shell * (1 - sqrt(r_e^2 - R^2)/r_e)
```

Numerically `∫ 2πR Σ dR / M_shell = 1.00000000` in all four cases. Scale-free result:
`Sigma(0) = 7.92 Msun/pc²` (canonical) / `9.57` (alt) for **both** masses, because
`M_shell ∝ M_b` and `r_e² ∝ M_b`; the profile is self-similar with `R/r_e`. Values:
`9.14 / 13.20 / 25.36 Msun/pc²` at `0.5 / 0.8 / 0.95 r_e` (canonical), with
`M_proj/M_shell = 0.134 / 0.400 / 0.688`. This is the same order as the law's own ESD
(~10–20 `Msun/pc²`) at those radii, so the corrected shell is **not** trivially excluded by a
stacked profile — which is exactly why the mass convention and radial resolution decide
testability. **Action for parent: fix `FALSIFIERS.md` F2 (and `FIRST_PRINCIPLES.md` §2.4).**

## 3. Evidence test — **NOT TESTABLE**

Local products inspected (paths, sizes, hashes in `results.json`):
`_external_data/wls1` (30 files, 1.61 GB), `_external_data/wls1_blind` (117 files, 1.31 GB),
`_external_data/gwp16` (48 `.npz` + `tm.npy` + `runs.log`, 6.3 MB), the lens list
`wls1_blind/lenses.npz` (312,313 lenses; 145,540 new-alone), the disc population
`lsp1_blind/discs.npz` (5,611 discs), and the lane pages that define them (LSP1, WLS1, GWP16,
LBG1, WFI7 `wfi7_lib.py`, `wls1_blind/{common,analysis,reading}.py`).

Pre-registered admissibility (FROZEN.md §2): 5 conditions. Results:

| condition | holds | fact |
|---|---|---|
| 1. calibrated absolute observable | **yes** | `wls1_blind/analysis.py` Data: per-lens sums `[lens,5,10]` in `Msun/pc²` (`T/W` is a signal). But the published WLS1/GWP16 observable is the **ratio** measured/forecast ("light over the law's"). |
| 2. per-lens `M_b` in the shell's convention | **no** | `lenses.npz` columns are `ra, dec, z, logmstar, cls, group, app_mag, flagged_satellite, strictly_alone, on_decade, on_kids, around, ring_edges_kpc` — **no gas mass, no `M_b`**. The source's mass variable is `law_mass(a0)` (ordinary mass that turns each disc under the law): `M_law/M_b` median **0.78** (5–95 % 0.17–1.65). |
| 3. break resolution + `r_e ∝ sqrt(M_b)` scaling | **no** | With `M_b = M_star + M_gas` from the disc population, predicted `r_e` spans 5–95 % = **26.7–154.6 kpc** (median 71.6). Lens-weighted fraction of the break weight per ring: 20–30: 0.000; 30–45: 0.002; 45–65: **0.114**; 65–95: **0.402**; 95–140: **0.377**; 140–205: **0.101**; 205–300: 0.003. **99.4 % of the break sits in four rings**; ring log-widths 0.37–0.43 (radius factor 1.45–1.54). The four exact radii fall at 45.6/50.1 (ring 45–65) and 144.1/158.5 (ring 140–205) kpc. The source's own "edge" is a single **fixed** cut `c` of the smooth truncated law, not the delta shell and not `r_e ∝ sqrt(M_b)`. |
| 4. clean isolated lens sample | **no** | WLS1 RESULT: "far is not the lens's own light alone"; "mass cannot give light below zero"; surroundings must hide ~1.24 of the law's light; blind program: "to save the law, surroundings must hide 1.24 of its light … cannot rule it out from these files". FALSIFIERS F2: a neighbour-contaminated stack does not count. |
| 5. measurement not simulation | **yes for WLS1, no for GWP16** | WLS1 sums are measured shear (KiDS Legacy + DECADE). `gwp16/*.npz` (48 files = 2 footings × 2 masses × 6 supplies × 2 growths) are **GWP14 galaxy simulation runs**; they are forecasts only and are not a detection. |

**Verdict: `NOT TESTABLE`** (conditions 2, 3, 4 fail). No thin-shell forecast was computed and
compared; the frozen rule stops at the admissibility test. WLS1's published fixed-cut fit
("extra mass ends at ~149–164 kpc", chi² 45–51 for 10 rings) was **not** repurposed: it fits a
smooth truncated halo, not a delta shell, and has no `sqrt(M_b)` scaling. GWP16's runs were
not treated as a detection.

**Missing data product (named):** a per-galaxy (or `M_b`-binned) calibrated excess-surface-density
profile for a clean, surroundings-controlled sample of isolated galaxies, each with a measured
baryonic mass `M_b = M_star + M_gas`, with radial bins that resolve `r_e` (bin width well below
the `r_e` range, covering ≈20–250 kpc) and enough S/N in at least two `M_b` bins to test the
fixed coefficient of `r_e ∝ sqrt(M_b)`; equivalently a total-mass measurement at `r_e` in units
of a measured `M_b`. No such product exists in `_external_data` (the WLS1/WLS1-blind lens
product has only DESI star masses and a model-normalised ratio; the GWP16 files are runs).

## 4. Limitations

* The arithmetic and the profile integral are a known-answer check, not an empirical detection
  (charter §9). The evidence verdict says only that the local products cannot perform the test.
* The certificate itself does not derive the lensing response of the calm sector
  (`FIRST_PRINCIPLES.md` §4.4: "no-slip/relativistic lensing is not derived in this folder");
  the thin-shell projection is standard geometry and the mass/radius are the certified parts.
* The predicted shell and the form-B law's EOM have the same enclosed mass at `r_e` (exact), so
  any test of "shell mass" must also fix the mass convention (`M_b` vs the source's `law_mass`),
  which the local lens product cannot do per lens.
* The source's 0.05 systematic on ring ratios and the ring-width smearing are the source's own,
  not re-derived here; no new shear measurement was made.
* `FALSIFIERS.md` F2's mis-normalised profile is a real defect in the parent documents; it does
  not affect `D0`, `a0`, `M_shell/M_b`, or the four radii.

## 5. Files and provenance

* `FROZEN.md` — frozen constants, arithmetic, admissibility rule; amendment A1 (profile fix).
* `e2_edge.py` — runnable; exact rational + double arithmetic, sympy derivation, product
  inventory (sizes/sha256 for files ≤ 60 MB, size+mtime above), admissibility evaluation.
* `results.json` — machine-readable: arithmetic, algebra residuals, profile integrals,
  per-ring break fractions, condition table, provenance.
* `RESULT.md` — this file.

Inputs read: `ergo_1_push/{EMPIRICAL_CHARTER.md (E2), FALSIFIERS.md, FIRST_PRINCIPLES.md}`;
`_external_data/wls1_blind/{lenses.npz, sum_*.npz, ...}`, `_external_data/wls1/all.pkl`,
`_external_data/lsp1_blind/discs.npz`, `_external_data/gwp16/*.npz`;
`closure_2026_12_23/{WLS1_where_light_stops, GWP16_light_of_lone_galaxies, LSP1_light_against_spin}`
and `closure_2026_12_22/WFI7_equal_mass_by_light/wfi7_lib.py`. Later closure lanes (Dec 24)
were consulted for the lensing-product inventory only (LBG1, RGO1, SWI3, EQP1) and are
non-lensing or disc-only. Pre-existing data and results were not modified.

Termination line: E2; NOT TESTABLE for the evidence; arithmetic and algebra PASS; no gate
word moves.
