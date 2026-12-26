# DR4LIT7: values, read verbatim from the papers' own text

Lane `deepseek_push/AGENTS_2026_12_21_DR4_SWING2/DR4LIT7_third_party_dr4_mw_score`. Information only.
No value below comes from a model summary. Each was read twice, independently:

- **PDF text**: `https://arxiv.org/pdf/2612.26826` (sha256 `94d15293b820c6b93c808bb5fc5e54c415cceadf241a914a4df954d2cab48019`, 3 033 601 B) and
  `https://arxiv.org/pdf/2612.25297` (sha256 `3b216d8f77e62ae2fd9052999b5e00323e61a66d544fb966aba1b75f4a8c88c8`, 2 143 592 B),
  extracted with `pdftotext -layout`.
- **arXiv HTML v1**: `https://arxiv.org/html/2612.26826v1` (508 182 B) and `https://arxiv.org/html/2612.25297v1` (365 291 B).

Every number scored below appears identically in both reads. Page numbers are the article's own
("Article number, page N" / "MNRAS 000, 1–12 (2026)" pages).

---

## 1. Khoperskov, Kordopatis, van de Ven & Steinmetz, arXiv:2612.26826

Title: *A joint dynamical solution for the Galactic potential, bar pattern speed and solar parameters from Gaia DR4*.
A&A manuscript, submitted 2026-12-16 (PDF dated December 17, 2026). Uses the Gaia DR4 `gaia_source` table
(66 months of data, released 2 December 2026): 273 171 344 stars selected, 217 919 909 in the final sample,
48 313 274 with a radial velocity (§2.1, p. 1–2).

### 1.1 Abstract (p. 1) — the paper's headline values (primary)

> "we place the Sun at $R_0=8.17^{+0.03}_{-0.05}$ kpc and find a flat rotation curve with $v_c=236.8\pm2.1$ km s$^{-1}$,
> a local stellar surface density of $30.5^{+5.4}_{-6.8}$ M$_\odot$ pc$^{-2}$, a thin disc with a scale length of
> $2.11^{+0.10}_{-0.12}$ kpc, a local dark-matter density of $0.0117\pm0.0008$ M$_\odot$ pc$^{-3}$
> ($0.44\pm0.03$ GeV cm$^{-3}$) and $(2.29\pm0.10)\times10^{11}$ M$_\odot$ within 20 kpc, with 68% statistical
> intervals that include the difference between the two bar solutions described below."

Scored (primary):
| row | value | sigma_stat | sigma_sys | location |
|---|---|---|---|---|
| `P3_rho_dark_Msun_pc3` | 0.0117 | 0.0008 | 0 | Abstract, p. 1 — "a local dark-matter density of 0.0117±0.0008 M⊙ pc−3" |
| `P2_Vc_R0` | 236.8 | 2.1 | 0 | Abstract, p. 1 — "a flat rotation curve with vc = 236.8±2.1 km s−1", at R_ref = 8.2 kpc (Table 1 Notes) |

R0 in the JSON = 8.17 kpc (the abstract's own value). Charter §3: a value quoted at a reference radius is used
for the R₀ row with the paper's own R₀. `P1_Kz11_R0` has **no abstract value**; see 1.2.

### 1.2 Table C.1, "Parameters of the two solutions" (p. 17) — both solutions

Verbatim rows (Slow solution | 68% | Fast solution | 68%):

```
Ωb [km s−1 kpc−1]        35.4   33.0–37.2    48.2   46.7–50.5
ρDM (Rref) [M⊙ pc−3]     0.0118 0.0112–0.0125 0.0116 0.0109–0.0123
R0 [kpc]                 8.158  8.120–8.181  8.186  8.157–8.198
vc (Rref) [km s−1]       236.3  234.7–238.1  237.2  235.3–238.9
Σ1.1 [M⊙ pc−2]           64.5   61.5–67.0    68.0   65.4–70.5
M(< 20 kpc) [10^11 M⊙]   2.27   2.19–2.36    2.30   2.22–2.39
```

Table C.1 Notes (p. 17), verbatim: "**Σ1.1 = Kz (1.1 kpc)/2πG; vc at Rref in the axisymmetric part of the potential.**"

Scored (solutions, as information):
| file | row | value | sigma_stat | sigma_sys |
|---|---|---|---|---|
| slow | `P3_rho_dark_Msun_pc3` | 0.0118 | (0.0125−0.0112)/2 = 0.00065 | 0 |
| slow | `P1_Kz11_R0` | 64.5 | (67.0−61.5)/2 = 2.75 | 0 |
| slow | `P2_Vc_R0` | 236.3 | (238.1−234.7)/2 = 1.7 | 0 |
| fast | `P3_rho_dark_Msun_pc3` | 0.0116 | (0.0123−0.0109)/2 = 0.0007 | 0 |
| fast | `P1_Kz11_R0` | 68.0 | (70.5−65.4)/2 = 2.55 | 0 |
| fast | `P2_Vc_R0` | 237.2 | (238.9−235.3)/2 = 1.8 | 0 |

The 68% intervals are symmetrised by their mean half-width (charter §3). **`P1_Kz11_R0` in the primary file
uses the slow-solution value (64.5), the first-listed solution**, because the abstract quotes no Σ1.1; both
solutions give the same label, so the choice does not move the row. This is stated again in RESULT.md.

### 1.3 Errors exclude systematics — verbatim

§4.3, p. 9: "**The formal uncertainties are therefore likely underestimated, above all for the parameters that
trade off within the discs and the bar (Σ⋆, fLB, ϕb, Rd, the scale heights and R0), and they do not include
systematic errors, such as those of the library resolution, the layout of the orbit initial conditions or the
sample selection.**" Hence σ_sys = 0 in every Khoperskov JSON, as MWB1 scores. The abstract also says the 68%
intervals are "statistical".

### 1.4 The halo is spherical — the P3 model-dependence quote

Table 1 Notes, p. 5: "Fixed: the central black hole (4.1 × 10^6 M⊙), nuclear star cluster (6.1 × 10^7 M⊙),
nuclear stellar disc, gas discs and X-shaped bar of H24; the Einasto index n = 5.87; **the halo axis ratio q = 1**;
Rref = 8.2 kpc; z⊙ = 20.8 pc; and the proper motion of Sgr A*, which sets Vtot and W⊙ from R0 (Eq. 1)."
This is the caveat of charter §5: a spherical-halo ρDM(Rref) need not be form B's flattened phantom density.

### 1.5 Sample reach — the Q5 exclusion of the outer rows

§2.4, p. 2: "The stars are binned into 519 fit cells in parallax and position on the sky: **ten shells in ϖc
between 8 and 0.1087 mas (0.125–9.2 kpc)**". The tracers reach ≈ 9.2 kpc from the Sun.

Not scored, with reasons:
- `P2_V20`: Appendix D, p. 17, verbatim: "Their rotation curves differ by less than 2 km s−1 beyond 4 kpc,
  **stay within 232–237 km s−1 between 6 and 12 kpc and decline to 224–226 km s−1 at 20 kpc**". The value exists
  but is the model potential's curve, not a measurement at 20 kpc; the sample stops at ≈ 9.2 kpc. Q5 excludes it.
- `P5_V30`–`P5_V60`, `P5_mean_30_60`: `M(<40 kpc) = 4.00 / 4.21 × 10^11 M⊙` (Table C.2, p. 18) is an
  extrapolation of the same model. Q5 excludes it.
- `P2_slope_15_22`, `P2_slope_15_27.5`: no curve points are tabulated; the only slope quoted is
  `dvc/dR = −0.14 km s−1 kpc−1` at R_ref (Table C.2, p. 18; §4.4, p. 10), which is not the registered window.
  Also outside the sample reach. Not scored.
- `P4_sigz_thin_R0`: no σz value is quoted in text or a table; Fig. D.1 shows σz(R) curves only. No verbatim
  number → not scored (charter §3, S2).
- `P3_rho_tot_mid`: `ρ(z = 0) = 0.105 / 0.113 M⊙ pc−3` (Table C.2, p. 18) is quoted **without an error**, and
  §4.4 (p. 10) gives only "the total midplane density, 0.105–0.113 M⊙ pc−3". No σ_stat → not scored.
- `P3_Sigma11_true`: only the total Σ1.1 is given (already the `P1_Kz11_R0` value); no separate total-column
  decomposition is quoted. `P3_Sigma11_dark`: never quoted. Not scored.

---

## 2. Dillamore, Davies & Hunt, arXiv:2612.25297

Title: *Tuning the Milky Way with bar resonances in Gaia DR4*. MNRAS submitted 2026-12-15, 13 pages.
Uses Gaia DR4: §5, p. 8: "we impose a stricter radial velocity error cut of σlos < 5 km s−1, leaving
**14 963 275 stars**"; §2.2, p. 2: "We select all stars from Gaia DR4 (Gaia Collaboration et al. 2026) with
reliable astrometry, finite radial velocity from the Ra[RVS]…".

### 2.1 Abstract (p. 1)

> "We infer that the bar's pattern speed is Ωb = 30.4^{+1.2}_{-1.1} km s−1 kpc−1, and the Milky Way's mass
> enclosed within a radius of 20 kpc is M(<20 kpc) = (2.06 ± 0.07) × 10^11 M⊙."

M(<20 kpc) is not a registered row; it is not scored (no row). Ωb is not a registered row.

### 2.2 Table 2 "Posteriors of our fit to DR4 data" (p. 8)

```
Parameter                     Median   Uncertainty
Φ_baryon                      Same as Hunter et al. (2024)   N/A
vc (R0) [km s−1]              233.7    +5.5 −5.3
vc (20 kpc) [km s−1]          214.9    +3.4 −3.6
α                             0.31     +0.36 −0.16
Ωb [km s−1 kpc−1]             30.4     +1.2 −1.1
```

And §5.1, p. 9, verbatim: "The rotation curve is best constrained at R ≈ 15−20 kpc, with
**vc(20 kpc) = 214.9^{+3.4}_{-3.6} km s−1**. This uncertainty is smaller than both the prior and posterior on
vc(R0), and Fig. A1 shows that these values are not correlated. The measurement of the circular speed at 20 kpc
is therefore robust against the choice of prior on vc(R0)."

Scored:
| row | value | sigma_stat | sigma_sys | location |
|---|---|---|---|---|
| `P2_V20` | 214.9 | (3.4+3.6)/2 = 3.5 | 0 | Table 2, p. 8; restated §5.1, p. 9 |

R0 in the JSON = 8.277 kpc: §2.1, p. 2, verbatim: "We assume that the Sun lies in the Galactic plane at a
distance **R0 = 8.277 kpc** from the Galactic centre". No systematic error is stated for vc(20 kpc) (the paper's
σ_k,sys values, §4.2.3, p. 7, are systematics on resonance *peak locations* in frequency space, not on vc), so
σ_sys = 0.

### 2.3 Why vc(R0) is not scored — verbatim

§5.1, p. 9: "By contrast, the posterior on vc(R0) itself is very similar to its prior, so **our method is unable
to constrain the local circular speed**." §5.1 summary (p. 10): "The rotation curve is very well constrained at
R ≈ 15−20 kpc, but is **strongly prior-dependent near the Sun** and less well constrained at R ≳ 20 kpc." The
prior is vc(R0) = (234 ± 6) km s−1 (§4.2.3, p. 7). A posterior that returns its prior is not the paper's own
measurement of that quantity, so `P2_Vc_R0` does not qualify (Q4 requires the row's quantity as the paper's own
result; Q5 excludes a value the paper itself says it cannot constrain).

Not scored, with reasons:
- `P2_slope_15_22`, `P2_slope_15_27.5`: no curve is tabulated (Fig. 7 only); §5.1, p. 10: "the rotation curve
  is **poorly constrained beyond R ≈ 20 kpc**… the rotation curve beyond R ≈ 20 kpc relies solely on group 5".
  The 15–27.5 kpc window is outside what the paper constrains; no verbatim numbers. Not scored.
- `P5_V30`–`P5_V60`, `P5_mean_30_60`: §5.1, p. 10: "we caution that this is **an extrapolation of the model
  beyond the maximum apocentre of the resonances**". Q5 excludes them.
- `P1_Kz11_R0`, `P3_*`: no K_z, no Σ1.1, no local dark-matter density anywhere in the paper. Q4 fails.
- `P4_sigz_thin_R0`: no σz value quoted. Q4 fails.

---

## 3. What is verbatim and what is a transformation

Verbatim: every value and every quoted error endpoint above. Transformations applied, all declared by charter §3:
symmetric errors from asymmetric ones by the mean half-width; Σ1.1 = K_z(1.1 kpc)/2πG taken as the paper defines
it; `P2_Vc_R0` for Khoperskov taken at the paper's own R_ref = 8.2 kpc. No unit conversion was needed
(ρ in M⊙ pc−3, Σ in M⊙ pc−2, V in km s−1).
