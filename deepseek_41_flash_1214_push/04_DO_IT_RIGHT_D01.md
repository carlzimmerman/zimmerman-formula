# 04 — D-01 done right: the exact finite-N two-channel kernel vs SPARC

30 December 2026. **Information only; adopts nothing; moves no gate word.** kappa = 1/2, 5.41 and
L\* are FITTED; the two footings (canonical / alt) are never pooled. Cold dark energy, never a
particle.

This is the first clean test after the audit. D-01 (the two-channel random-mixing model, the
only door that offered a reason for both the law and the two "footings") was first looked at by
Monte Carlo in `s05` and `s09`. `s09` was not a clean test: the MC noise was the same size as
the N-dependence, and a0 was fixed, so a finite N could win by moving the mean. Here the kernel
is exact and a0 is free.

---

## 1. The exact kernel

Model (`s05`; astra_63 day19/THERMAL.md): let

```
A = sqrt(N) b * (u1, u2, u3),   Z = sqrt(N) * (v1, v2, v3),
```

where u and v are independent uniform points on the sphere `S^{3N-1}`; take the two transverse
components `PA = sqrt(A2² + A3²)`, `PZ = sqrt(Z2² + Z3²)`. The readout is

```
s_N(g) = E[ sqrt(PA² + g² PZ²) − PA ] / E[PZ],        b = 1.
```

For a uniform point on `S^{3N-1}`, the sum of two squared coordinates is
`T ~ Beta(1, α)` with `α = (3N−2)/2`. With `T_A, T_Z` independent copies,

```
s_N(g) = [ E sqrt(T_A + g² T_Z) − E sqrt(T_A) ] / E sqrt(T_Z),
```

and `N → ∞` gives exactly `g²/(g+1)` (the calm-charge kernel). The script evaluates the Beta
expectation by Gauss–Legendre quadrature in `u = 1 − (1−t)^α` (uniform); 60, 120 and 240 nodes
agree to `1e-5`, and the `N=1,2,4` numbers agree with a 400,000-draw Monte Carlo to the MC noise.

## 2. Test and criterion

* Data: the CLO1 SPARC cut used in `s01`/`s09` — **153 galaxies, 2,696 points** (inc ≥ 30,
  quality 1–2, errV/V < 10%, `a = Vgas² + 0.5 Vdisk² + 0.7 Vbulge²` over R).
* For each `N ∈ {1,2,4,8,16,32,64,128,256,∞}`, one free parameter `a0` is fitted by minimizing
  the rms of `log10(V² / (g_total a0 R))` over a broad range 5e-11 to 3e-10 m/s².
* Primary criterion: **rms dex** (lower is better). Secondary: mean dex and χ² (uncalibrated,
  relative only). All N are reported.
* A prototype in this session checked the quadrature; the criterion is one sentence and is in the
  script header; this is not a formal preregistration.

## 3. Result

From `outputs/s12_finite_n_exact.out`:

| N | best a0 (m/s²) | a0/canonical | mean dex | rms dex | χ² |
|---:|---:|---:|---:|---:|---:|
| 1 | 8.6817e-11 | 0.9275 | +0.0018 | 0.1334 | 166,977 |
| 2 | 1.0018e-10 | 1.0703 | +0.0003 | 0.1329 | 161,977 |
| 4 | 1.0682e-10 | 1.1412 | −0.0002 | 0.1327 | 160,485 |
| 8 | 1.1020e-10 | 1.1773 | −0.0006 | 0.1327 | 159,836 |
| 16 | 1.1181e-10 | 1.1945 | −0.0007 | 0.1327 | 159,578 |
| 32 | 1.1259e-10 | 1.2028 | −0.0007 | 0.1327 | 159,460 |
| 64 | 1.1297e-10 | 1.2069 | −0.0007 | 0.1327 | 159,406 |
| 128 | 1.1317e-10 | 1.2090 | −0.0008 | 0.1327 | 159,379 |
| 256 | 1.1325e-10 | 1.2099 | −0.0007 | 0.1327 | 159,370 |
| **∞** | **1.1335e-10** | **1.2110** | **−0.0007** | **0.1327** | **159,355** |

* **N = ∞ is the best**: the lowest rms and the lowest χ², with a monotone approach to it as N
  grows. No finite N improves the fit once a0 is free.
* The earlier `s09` result "N=1 is slightly better on canonical" is reproduced (fixed a0
  canonical: N=1 rms 0.1336 vs ∞ 0.1332; χ² 166,113 vs 177,608) but is **a mean shift from
  fixing a0**, not a shape gain: free a0 removes it and N=∞ wins.
* The fixed-footing table (same output) shows the same thing: on canonical small N pulls the
  mean from +0.0275 to −0.010; on alt N≈4–16 pulls the mean to −0.009 … −0.0025, but the rms
  is unchanged at 0.1327 throughout. This is a0 calibration, not finite-N shape.

## 4. What this closes and what it leaves

* **D-01 as a footing explanation is closed on SPARC.** The two footings are not N = 2 versus
  N = ∞. The data prefer the N = ∞ kernel (the calm-charge law) and a common a0; no finite-N
  two-scale kernel is needed or wanted by these discs.
* **The N = ∞ two-channel integral is still exact** (`mixing_integral` in Lean; `s05`), but the
  finite-N extension is disfavoured by SPARC. The door "explain the footings by finite N" is shut
  by these data; it stays shut unless another independent knee (lensing, gas-rich dwarfs) shows
  the finite-N shape.
* **The free a0 lands at 1.1335e-10 m/s² = 1.211 × canonical = 0.20% above alt (1.1312e-10).**
  The SPARC discs alone prefer the alt-like value; that is not a mechanism for the footings and
  does not move any gate word.
* **Caveats:** the CLO1 cut, unweighted rms, no gas, no lensing, errors ~1 km/s against 0.13 dex
  scatter. χ² uses errV and is uncalibrated; only relative numbers are read. The model assumes
  the lossless transverse readout written in `s05`; a different readout would change `s_N`.

## 5. Files and run

```bash
python3 deepseek_41_flash_1214_push/scripts/s12_finite_n_exact.py
# output: deepseek_41_flash_1214_push/outputs/s12_finite_n_exact.out
```

`scripts/s12_finite_n_exact.py` (exact quadrature, free-a0 fit, fixed-footing table);
`outputs/s12_finite_n_exact.out`. Nothing outside `deepseek_41_flash_1214_push/` was written.

Termination line: deepseek_41_flash_1214_push; information only; adopts nothing; moves no gate
word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
