# SLT1 addendum A1 result: CANNOT BE DECIDED for flattened cores and for diffuse media, on both footings. The isothermal end state is a split into dense layers near 6e4 cm^-3

Written 2026-12-08 at about 12:50 UTC. The criteria `SLT1_A1_CRITERIA.md` were committed alone first (local e61a12a212).
The run order was: `slt1_a1.py` (main, then `--mutate`), the literature read (`SLT1_A1_SOURCES.md`), then
`slt1_a1_grade.py`, then Lean. Setting: n 0.7, T* 4.22e-26, g0 = GEXT. kappa = 1/2, 5.41, n and T* FITTED. Footings
never pooled. **Information for form B-T. Adopts nothing. Changes no gate word.**

## First line

| footing | (i) flattened cores | (ii) diffuse media |
|---|---|---|
| canonical | **CANNOT BE DECIDED WITH DATA IN HAND** | **CANNOT BE DECIDED WITH DATA IN HAND** |
| alt | **CANNOT BE DECIDED WITH DATA IN HAND** | **CANNOT BE DECIDED WITH DATA IN HAND** |

- **(i) Cores.** No graded population is unstable at its medians. Aquila's row reaches the line at the corner of its
  quoted spreads: p 0.4, sigma_NT 0.097 km/s and a 1.4 Myr lifetime give lifetime / 3 t_g = 3.6 (canonical) and 5.5
  (alt).
- **(ii) Diffuse media.** Two HINSA clouds would be unstable if they were sheets, and they have fitted HI -> H2 ages 10
  to 16 times 3 t_g. Their geometry is the one open condition: L1544's envelope on both footings, and the HINSA
  average on alt.

## Checked before grading: a near-miss that was not a contradiction

The first grade read **CORES CONTRADICT** on both footings. That came from a Taurus row built from three things:
- Seo+15's NH3 kinematics, entered as the *mean* sigma_NT of 0.08 km/s;
- Jones+01's oblate p of 0.5;
- the lifetime of Lee & Myers' optical cores at 7e3 cm^-3.

A targeted read of Seo+15's tables then showed three problems with that row:
- The leaves are **prolate**: intrinsic q 0.40 +- 0.11, and oblate does not fit. A prolate jet's largest q is about
  1/2, which is on the stiffened side.
- Their density is about **1.5-2e5 cm^-3** (derived). That is about 20 times the lifetime population's density, so the
  frozen comparability rule (within a factor of 3) fails.
- The median sigma_NT is **0.091** km/s, not 0.08.

The row was rebuilt as P2 below from Seo's own shape, medians and density, with Onishi's Taurus lifetime at a comparable
density. It reads stable.

The old pairing is kept as information row I2, NOT GRADED. It is unstable at the median with lifetime / 3 t_g of 1.7
(canonical) and 2.6 (alt), and 7.7 / 9.2 at the corner.

**What I2 points at:** the low-density (~1e4), oblate-leaning starless cores with number-ratio lifetimes. These are
Lee & Myers' optical cores, which have c/a about 0.3 in Jones+01. No opened source gives their own sigma_NT and T_kin.

## (i) Flattened cores (`slt1_a1.out`, `slt1_a1_grade.out`)

**General jet.** K3 confirms the coordinating session's threshold exactly: q* = 1/(2 - n + 2nu/(1+u)). At n 0.7, q* is
0.763 as tau -> 0, 0.500 at tau = 1 and 0.405 at tau = 10.

**Uniform oblate core at 1e4 cm^-3 (information).** The coordinating session's numbers are confirmed:

| p | q | c* (canonical / alt, km/s) | sigma_NT that stabilises it at 10 K |
|---|---|---|---|
| 0.4 | 0.80 | 0.246 / 0.264 | 0.159 / 0.185 |
| 0.5 | 0.71 | 0.205 / 0.220 | 0.082 / 0.114 |
| 0.6 | 0.62 | 0.139 / 0.149 | stable |
| 0.8 | 0.46 | stiffened | stable |

**Concentrated oblate core (graded jet; rho_c/(1+m^2), cut at m = 3).**
- The maximum of c* sits in the outer midplane at R about 2-3a. There q is about 0.75-0.8 and the local density is
  near 1e4.
- At p 0.5 and a mean of 1e4 cm^-3, c* is 0.199 / 0.214 km/s, against 0.205 / 0.220 for the uniform core. Central
  concentration barely helps, because the outer midplane sits at the window's density.
- At a mean of 4e4, c* is 0.133 / 0.142.

**Population rows (graded at the medians):**

| row | p | T, sigma_NT | n | lifetime | canonical | alt |
|---|---|---|---|---|---|---|
| P1 Perseus (Foster+09; Jones/Tassis; Enoch+08) | 0.5 | 10.55 K, 0.114 | 2e4 | 4.5e5 | stable (+0.023), corner stable | stable (+0.019), corner stable (+0.003) |
| P2 Taurus leaves (Seo+15, prolate; Onishi via JWT07) | 0.40 prolate | 9.63 K, 0.091 | ~1.5e5 | 4e5 | stable (+0.038) | stable (+0.038) |
| P3 Aquila (Konyves+15; Perseus kinematics; Tassis) | 0.5 | 10.55 K, 0.114 | 1e4 | 1.0e6 | stable (+0.011); **corner -0.006, t_g 1.3e5, life / 3 t_g 3.6** | stable (+0.005); **corner -0.013, t_g 8.6e4, life / 3 t_g 5.5** |

Margins are c_s^2 + sigma_NT^2 - c*^2_max, in (km/s)^2.

**Deciding data:**
- the joint (intrinsic p, sigma_NT, T_kin) of starless cores at about 1e4 cm^-3 *in the same population* that carries
  a number-ratio lifetime (Aquila's Herschel cores, or Lee & Myers' optical cores);
- whether those cores are oblate or prolate. The shape family is still open: Lomax+13 finds oblate and prolate
  degenerate, Seo+15 finds Taurus prolate, and Tassis 07 finds Orion oblate.

Oblate cores at p <= 0.5 with sigma_NT <= 0.1 km/s and lifetimes of about 1 Myr at 1e4 cm^-3 would contradict form B-T.

## (ii) Below 1e2 cm^-3 and diffuse media

- **The floor.** T_F = T_host at n_H2 2.8 cm^-3 (n_H 5.7). The sheet's c* peaks at **0.58 / 0.63 km/s near n_H2 10**
  and falls below 0.2 km/s only under about 0.3 cm^-3.
- **Who is safe at low density.** Warm atomic gas is safe: at 100 K (mu 1.27), no density needs non-thermal support.
  Cold molecular gas at 10 K would need sigma_NT of about 0.55 / 0.60 km/s near n_H2 10.
- **CNM sheets (Heiles & Troland 03).** T 48 K, Mach about 3, so sigma_NT about 1.7 km/s. They are **stabilised** by a
  margin of +2.8 (km/s)^2, and no age has been measured.
- **HINSA, average (Li & Goldsmith 03).** n_H2 2.5e3, T 10 K, sigma_NT 0.27 (from C18O).
  - As a sheet: margin +0.001 (canonical, at the line) and -0.015 (alt, unstable, t_g 8.1e4 yr).
  - Fitted age 3.2e6 yr, so age / 3 t_g is 13 on alt.
- **L1544's envelope (Goldsmith & Li 05; Li & Goldsmith 03).** n_H2 4.3e3, 10 K, sigma_NT 0.21.
  - As a sheet: margin -0.009 / -0.022 (unstable, t_g 1.0e5 / 6.6e4 yr).
  - Fitted age >= 10^6.5 yr, so age / 3 t_g is 10 / 16.
  - As a p 0.5 oblate core: stable (+0.020 / +0.011).
- **The open condition** is geometry: the HINSA-bearing envelopes have only projected shapes. A sheet-like (q -> 1)
  envelope at these widths would **contradict** form B-T. A rounder one does not.
- **Caveat on the ages.** They are fits of observed HI fractions to a model that starts fully atomic at constant
  density, and they are lower limits.

## (iii) Nonlinear end state (information; no word)

On a 1D sheet the screen acts as an effective barotropic EOS, dP_eff/drho = c_s^2 - c*^2(rho), at 10 K with mu 2.33.

| jet | spinodal n_H2 | P_eff turns up at high n | Maxwell n1, n2 | mu deficit across the window |
|---|---|---|---|---|
| sheet, canonical | 0.16 to 1.75e4 | yes | n1 about 3e-23 (effectively empty), **n2 5.7e4** | 1.76 (km/s)^2 = 50 c_s^2 |
| sheet, alt | 0.14 to 2.06e4 | yes | n1 about 2e-27, **n2 6.9e4** | 2.08 = 59 c_s^2 |
| uniform p 0.5 core, canonical | 2.0e3 to 1.6e4 | yes | 768, 2.9e4 | 0.014 = 0.4 c_s^2 |
| uniform p 0.5 core, alt | 1.6e3 to 2.1e4 | yes | 486, 4.2e4 | 0.029 = 0.8 c_s^2 |

- **Window-bounded at high density, not a runaway to infinite density.** c*^2 -> 0 above the window, so P_eff turns up
  again.
- **Isothermal sheets.** The window's chemical-potential deficit is 50-60 c_s^2. The coexisting low phase is therefore
  empty, and **all window gas condenses into dense layers at about 6-7e4 cm^-3**. Real gas would warm up long before
  1e-23 cm^-3, so the low phase is not physical. The statement that survives is "condense to n2".
- **Flattened cores.** The split is mild: n1 about 500-800, n2 about 3-4e4. A p 0.5 core whose density sits inside its
  spinodal (2e3 to 2e4) would move toward 3-4e4 cm^-3 in a few t_g, leaving the window. That is where Enoch's (> 2e4) and
  Konyves' (median 4e4) prestellar cores sit, but **no claim** is made.
- **What this does to the lifetime test.** In this end state, "lifetime" is not "time to destruction". The observable
  is **how long a smooth structure sits inside the spinodal window without having split into dense layers at n2**.
  SLT1 and the grades above assumed linear growth to destruction. A structure found inside the window with a smooth
  profile for more than about 3 t_g is the contradiction. A structure seen at n2 with a layered sub-structure is not.
  Observed axis ratios (about 0.5) are not tested against the flattening the short-axis mode would cause; that needs a
  2D or 3D nonlinear run.

**Information, one line, no claim:** T*/(4 pi G) = n_H2 1.07e4 cm^-3, close to the usual dense-gas threshold for star
formation. That threshold is conventionally explained by the critical line mass of filaments.

## Controls

| control | result |
|---|---|
| K1 | general N at q = 1 reproduces SLT1's sheet c*: 2.2e-16 |
| K2 | homoeoid quadrature: A_i vs BT closed form 4e-14; uniform sphere H = (4 pi G rho/3) I to 1e-16; tr H = 4 pi G rho on the concentrated oblate core 6e-16, and on the prolate core 2e-16 |
| K3 | q* closed form exact (0.0 relative) |
| KP | Planted sphere (p = 1, uniform): stiffened, c* -0.254 / -0.273. Thin limit (canonical, 1e4 cm^-3): p 0.05 gives 0.247, 0.01 gives 0.236, 0.001 gives 0.2333, against the sheet's 0.2330, so it converges, linearly in p. Not monotone: p 0.3 gives 0.268, above the sheet, because a smaller T_F raises S'' faster than the lower q cuts N |
| MUTATE | S_T flipped changes the p 0.5 core c* by 0.165 km/s |
| Lean | `SLT1_A1.lean`: no core row and no diffuse row meets its contradiction condition, and the EOS orderings (spinodal_low < spinodal_high < n2; n1 < spinodals < n2) hold, on both footings: exit 0. `SLT1_A1_MUTATE.lean` (core n2 claimed below its spinodal): exit 1 |

## Departures

- **The Taurus row was rebuilt after a targeted read of Seo+15** (above). The first build used a mean, an assumed
  oblate shape and a density about 20 times too low. It is kept as I2 and not graded.
- **A bug the prolate check found.** Adding a tr H check for the prolate core showed a wrong prefactor (p instead of
  p^2). It was fixed before the prolate row was graded. Oblate rows were not affected.
- **The sheet's Maxwell construction** needed the density grid widened to 1e-40 to 1e12 cm^-3, because the low phase
  is essentially empty.
- **The corner rows** use the quoted IQRs, or sigma = 0.1 for p, and the upper end of the quoted lifetime ranges.
- **The criteria's spread rule** was applied as: median stable, corner unstable with lifetime above 3 t_g, gives
  CANNOT BE DECIDED.

## Files

`SLT1_A1_CRITERIA.md`, `slt1_a1.py`, `slt1_a1.out`, `slt1_a1.json`, `slt1_a1_MUTATE.out`, `slt1_a1_MUTATE.json`,
`slt1_a1_grade.py`, `slt1_a1_grade.out`, `slt1_a1_grade.json`, `SLT1_A1_SOURCES.md`, `SLT1_A1.lean`,
`SLT1_A1_MUTATE.lean`, `SLT1_A1_lean.out`, `SLT1_A1_MUTATE_lean.out`, `RESULT_A1.md`.
