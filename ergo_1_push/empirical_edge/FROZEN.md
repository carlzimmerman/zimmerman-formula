# ERGO1 E2 — frozen before any result (edge arithmetic and local lensing evidence)

Lane E2 of `ergo_1_push/EMPIRICAL_CHARTER.md`. Written before this lane computes or
inspects anything. Binding on this lane only. No gate word moves; no other lane's
result was read.

**Frozen constants (E2, quoted verbatim).** `D0 = 0.0741`, `G = 6.67430e-11`,
`M_sun = 1.98847e30 kg`, `kpc = 3.0856775814913673e19 m`, canonical
`a0 = 9.3603e-11`, alternative `a0 = 1.1312e-10`. No parameter may move.

## 1. Frozen arithmetic test (known-answer check, not a detection)

Evaluate exactly

```
M_shell/M_b = (1 - D0)/D0
r_e         = sqrt( G M_b / a0 * (1 - D0) / D0^2 )
```

for `M_b = 1e10` and `1e11 M_sun`, on each footing separately (never pooled).
Report the shell ratio, the four radii in kpc, and the fractional difference of each
radius from the record's rounded `48/44` and `155/141 kpc`.

**Independent algebra gate.** Besides the direct formula, re-derive the same two
identities from the balance equation with `g_c = D0 a0` and check them symbolically
and numerically: from `g_N = g^2/(a0 + g)` with `g = g_N + g_c` obtain
`g_N,edge = a0 D0^2/(1-D0)`, hence `r_e^2 = G M_b/g_N,edge` and
`M_shell/M_b = g_c/g_N,edge = (1-D0)/D0`. The two routes must agree to machine
precision; the exact rational value of the ratio is compared with the decimal first.

**Parent's claim to check.** That the exact ratio is `12.49527665317139`, not
`12.4878`. The lane reports the exact value, the decimal comparison, and what `D0`
`12.4878` would require. Verdict vocabulary for this gate: `PASS` if the exact
identities hold and the reported decimals match the exact ones; `FAIL` otherwise.

## 2. Frozen evidence-test protocol

**Products to inspect (read-only, no network, no re-download):**

* `_external_data/wls1/` and `_external_data/wls1_blind/` (WLS1 sums, lens list,
  ring edges, per-lens columns);
* `_external_data/gwp16/` (GWP16 halo runs) and the GWP16 lineage notes;
* the lane pages that define these products and their observables:
  `closure_2026_12_23/WLS1_where_light_stops/`,
  `closure_2026_12_23/GWP16_light_of_lone_galaxies/`,
  `closure_2026_12_23/LSP1_light_against_spin/`,
  `closure_2026_12_24/LBG1_bent_light_by_gas_share/`,
  `closure_2026_12_22/WFI7_equal_mass_by_light/` (units and forecast machinery);
* shared helper code only for the definition of the observable and units
  (`wfi7_lib.py`, `wls1_blind/common.py`, `wls1_blind/analysis.py`).

**What is extracted (facts only, no fitting):** ring edges and radial resolution;
the physical units of the stored signal; whether the stored signal is an absolute
calibrated mass quantity or a ratio to a model; which per-lens mass columns exist;
sample definition and isolation/contamination status; list of stored model families
and what each family is; provenance (path, size, sha256, row count).

**Admissibility test (all five must hold for the products to test the shell mass or
the projected thin-shell break):**

1. **Calibrated, absolute mass-tied observable** — a measured excess surface density
   or total mass in physical units, not only a ratio to a model forecast.
2. **Mass convention of the prediction available** — per-lens baryonic mass `M_b`
   (stars + gas) as the shell formula defines it, or a frozen population mapping to
   it, so that `r_e(M_b) = sqrt(G M_b/a0 (1-D0)/D0^2)` can be evaluated with the
   fixed coefficient on each galaxy.
3. **Resolution of the break and of its scaling** — radial bins narrow enough to
   locate the break, and enough signal in at least two mass bins to test
   `r_e ∝ sqrt(M_b)` (FALSIFIERS F2 kill condition). A single fixed cut `c` fitted to
   a smooth truncated halo is not this test.
4. **Clean isolated-lens sample** — not neighbour-contaminated; FALSIFIERS F2 says a
   neighbour-contaminated stack does not count as a clean test.
5. **A measurement, not a simulation** — simulated halos are forecasts, never
   detections.

**Pre-registered decision rule.**

* If all five hold: freeze the exact statistic *here, before computing it*, in this
  lane's own `FROZEN.md`, in the source's mass convention — namely the ring-binned
  measured profile against the two-component (baryonic point/disc + thin shell at
  `r_e(M_b)`) prediction, as a chi-square on the source's own rings and errors, plus
  the per-mass-bin break location against `r_e ∝ sqrt(M_b)`; then report measured
  value, uncertainty, and `PASS`/`FAIL`/`UNDER-POWERED`.
* If any of the five fails: return **`NOT TESTABLE`**, name the failed condition(s)
  and the missing data product, and say explicitly which local files are
  simulations. No substitution of a model ratio, a simulation, or a fixed-cut fit for
  a shell/edge detection.

**Pre-registered arithmetic fact to report either way:** the four exact radii and the
exact shell ratio, and the comparison of the radii with the ring edges actually
present in the local lensing products (a known-answer check, not evidence).

## 3. Scope and limits stated before the result

* E2 is an arithmetic/known-answer check plus a data-availability audit. It is not a
  detection and not a test of any covariant theory (charter §9).
* The certificate itself states (FIRST_PRINCIPLES §4.4) that spherical mass
  bookkeeping is proved but no-slip/relativistic lensing is not derived in this
  folder; the projected thin-shell profile in FALSIFIERS F2 is standard shell
  geometry. Any lensing test therefore also needs the source's stated map from mass
  to observed shear, which the lane records but does not assume.
* Known-answer tolerances: arithmetic compared at double precision (relative
  tolerance `1e-12` for identity residuals); the record's rounded radii compared to
  the 3-decimal values quoted in FIRST_PRINCIPLES §6.

## 4. Amendment A1 (recorded before this lane ran its script): projected thin-shell profile corrected

The parent `ergo_1_push/FALSIFIERS.md` F2 and `FIRST_PRINCIPLES.md` §2.4 write the projected
thin-shell profile as `Sigma(R) = M_shell/(2 pi sqrt(r_e^2 - R^2))`. That expression has
dimensions of mass per length (not mass per area) and its plane integral is `M_shell * r_e`,
not `M_shell`. The corrected profile, used in this lane and to be flagged to the parent as a
`FALSIFIERS.md` error, is

```
Sigma(R) = M_shell / (2 pi r_e sqrt(r_e^2 - R^2)),   0 <= R < r_e,   zero outside;
Sigma(0) = M_shell / (2 pi r_e^2);
M_proj(<R) = M_shell * (1 - sqrt(r_e^2 - R^2)/r_e).
```

The script checks both integrals numerically (correct profile integrates to `M_shell`;
the parent's printed form integrates to `M_shell r_e`) and reports `Sigma(0)` and
`M_proj(<R)` for each of the four frozen radii. This amendment changes only the projection
normalisation; it does not move `D0`, `a0`, `M_shell/M_b`, `r_e`, or the admissibility test
of §2, and the evidence verdict is unaffected.

Termination line: E2; frozen before reading; no gate word moves.
