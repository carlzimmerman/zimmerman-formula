# DR4LIT6 addendum A1: re-scope to an audit of DeepSeek's Khoperskov exclusion (committed alone, before any audit script or number)

Append-only. The charter (`FROZEN_CRITERIA.md`, origin 527d6ed6c6) is not edited. Information only. Nothing is adopted. No gate word moves. Frozen v3s κ = ½ stays FITTED. The canonical and alt footings are computed separately and never pooled.

## Why the scope changes

Before this lane scored anything, DeepSeek's batches scored the same papers. These are local commits in `deepseek_push/AGENTS_2026_12_21_DR4_SWING2`–`SWING9`:

- **DR4LIT7** scored the third-party DR4 Milky Way rows.
- **DR4LIT8** read the P3 local-density row against form B's spherical equivalent, the angular average of the flattened phantom on r = R₀. It found Khoperskov et al.'s 0.0117 ± 0.0008 M☉ pc⁻³ to be 5.98σ (canonical) and 4.85σ (alt) above it, with the word DR4LIT8-EXCLUSION-SURVIVES.
- **PHAN1** called the exclusion real and like for like. Part of its case uses Khoperskov's V_c(20 kpc) = 224–226 km/s.

Re-scoring the same rows would duplicate that work. Sections 1–4 of the charter (the scan and the MWB1 scoring) are **withdrawn, not run**. This lane instead audits the exclusion on three points named before any audit number:

1. **Disc absorption.** Khoperskov's model has free thin and thick discs. A flattened phantom need not land in their spherical halo.
2. **Errors.** Khoperskov's intervals are statistical only, and the authors say they are likely underestimated.
3. **Extrapolation.** V_c(20 kpc) lies beyond Khoperskov's sample.

The charter's section 5 caveat (spherical halo, q = 1) is the subject of test A.

## Test A (primary): what a Khoperskov-family fit returns if form B is true

**Truth.** Form B's flattened field PD: CFG553's full QUMOND field on the McMillan17 census baryons. It is built exactly as DR4LIT8 builds it, by read-only execution of CFG514's committed head and CFG516's lines 100–234, unedited. It is built at the census scale s = 1 and at the four other census variants of DR4LIT8's S_LIST, on both footings.

**Fitting family**, an axisymmetric proxy of Khoperskov et al. Sect. 3.1. Each component's Newtonian field is computed on the record's grid by CFG516's `Base`.
- **Fixed:** the census gas and the census bulge. These are McMillan17's non-disc components, standing in for Khoperskov's fixed central components and bar.
- **Free discs:** a thin and a thick disc, each ρ = Σ₀/(2h) · exp(−R/R_d − |z|/h). The amplitudes are linear. R_d and h lie on grids: thin R_d ∈ [1.6, 3.6] kpc, thick R_d ∈ [1.6, 4.4] kpc, thin h ∈ [0.15, 0.45] kpc, thick h ∈ [0.6, 1.6] kpc.
- **Free halo:** a spherical Einasto halo with index n = 5.87 fixed, as in Khoperskov et al. Its amplitude is linear and r₋₂ ∈ [6, 30] kpc lies on a grid.
- **Simplifications, stated:** Khoperskov's central hole and the bar's non-axisymmetry are left out.

**Fit target.** g_R and g_z of the truth on grid points with heliocentric distance ≤ 9.2 kpc (their sample limit) and |z| ≤ 3 kpc.
- **Primary weighting:** each point weighted by the census stellar density, a proxy for where the tracer stars are.
- **Variant:** uniform weights, reported beside the primary.
- **Solution:** the linear amplitudes are solved by non-negative least squares at each nonlinear grid node, and the best node is kept.

**Read-off** from the best fit, Khoperskov's quantities:
- ρ_halo at (8.2 kpc, 0);
- the disc surface density Σ_disc(R₀);
- Σ_tot(|z| < 1.1 kpc) = K_z/2πG of the fitted model at R₀;
- v_c(8.2 kpc).

**Comparison** with Khoperskov et al.'s headline values:

| Quantity | Khoperskov value | σ used |
|---|---|---|
| ρ_DM | 0.0117 | 0.0008 |
| Σ* | 30.5 | 6.1 (mean of +5.4 / −6.8) |
| Σ(1.1) | 66.0 | 4.5 (midpoint and half-width of 61.5–70.5) |
| v_c | 236.8 | 2.1 |

Each distance d is |fit − measured| / σ.

## Words (primary weighting, census s = 1)

- **AUDIT-EXCLUSION-HOLDS:** on both footings, the fitted ρ_halo is d ≥ 3 from 0.0117.
- **AUDIT-EXCLUSION-DISSOLVES:** on at least one footing, the fitted ρ_halo is d ≤ 2 from 0.0117 **and** the fitted Σ_disc is d ≤ 2 from 30.5.
- **AUDIT-EXCLUSION-MOVES:** any other outcome. The rows where the tension then sits are named.
- **NOT EVALUABLE:** the control K0 fails, or the machinery cannot run unedited.

The census variants and the uniform weighting are printed as information. A word that differs between them is stated in the same line.

## Tests B and C (information; no word)

- **B.** d of 0.0117 from DR4LIT8's spherical equivalent and from the test-A fitted value, with an added systematic σ_sys ∈ {0, 0.001, 0.002, 0.003} M☉ pc⁻³ in quadrature.
- **C.** PHAN1's V_c(20 kpc) inputs. Khoperskov's 224–226 km/s does not qualify under the charter's Q5, because their sample reaches about 9.2 kpc from the Sun. Dillamore et al.'s 214.9 ± 3.5 km/s does qualify. For each, report d from the record's self-built DR4 value of 202.5 km/s (as PHAN1 quotes it) and from CFG553's RM-v V20 band, per footing.

## Control and mutations

- **K0:** truth = a member of the fitting family with known parameters, at a grid node. The fit must return ρ_halo and Σ_disc within 2 %.
- **M1:** truth = census baryons with no phantom. The fitted ρ_halo must be below 0.001 M☉ pc⁻³. Exit 1 when the mutation bites.
- **M2:** truth = census baryons plus the round RM-φ cold component, DR4LIT8's spherical equivalent made literally spherical. The fitted ρ_halo must land within 15 % of DR4LIT8's spherical equivalent at the footing.

Each mutation writes separate outputs.

## Lean

Certify the word rule: given the four distances as hypotheses, the word is the one stated. A false twin, with the HOLDS rule's threshold flipped, must fail to build.

## Disclosed before this file

- **Timing smoke only:** the fields build in about 0.02 s, and the PD truth at R₀ evaluates.
- **No audit number has been computed.**
- **DR4LIT8's and PHAN1's results were read** (quoted above), so this audit is not blind to their words.
