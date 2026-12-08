# SLT1 result: PREDICTION NOT CONTRADICTED on both footings. No sheet in the window has a measured age; Musca is the one structure that could decide it

Written 2026-12-08 at about 12:20 UTC. The criteria `SLT1_CRITERIA.md` were committed alone first (local 8f00237cc0). The
run order was `slt1.py` (main, then `--mutate`), the literature read (`SLT1_SOURCES.md`), `slt1_grade.py`, and finally
Lean. Setting: form B-T at n 0.7, T* 4.22e-26 s^-2. kappa = 1/2, 5.41, n and T* are FITTED. Footings are never pooled.
**This is information for form B-T's rows. It adopts nothing and changes no gate word.**

## First line

| footing | word (as frozen) |
|---|---|
| canonical | **PREDICTION NOT CONTRADICTED** |
| alt | **PREDICTION NOT CONTRADICTED** |

Every quiet structure on record in the window is one of three things: not sheet-like (a filament or core), stabilised
by its measured support, or a sheet claim with no measured lifetime. The one candidate that is not failed, Musca's
striated sheet in Tritsis & Tassis's 2018 reading, has three conditions open: its geometry is contested, its own
sigma_NT is not measured, and its age is only modelled. The frozen precedence sends "CANNOT BE DECIDED" only when one
condition is open, so the word is NOT CONTRADICTED. Beside the word: **Musca is where this prediction lives or dies.**

## Stage A: the instability at form B-T's setting (`slt1.out`)

Sheet jet as in GQS1: g0 2.32e-10, 10 K, k = 10/(0.1 pc), B along the normal (equal to the unmagnetised case).

| footing | n_H2 frozen (T*/4 pi G) | c* | sigma_NT that stabilises it (10 K) | t_g | t_ff |
|---|---|---|---|---|---|
| canonical | 10,700 cm^-3 | 0.227 km/s | 0.128 km/s | 7.7e4 yr | 3.0e5 yr |
| alt | 10,700 | 0.244 | 0.155 | 6.3e4 | 3.0e5 |
| info: canonical, T* 5.62e-26 | 14,300 | 0.197 | 0.059 | 1.7e5 | 2.6e5 |
| info: alt, T* 5.62e-26 | 14,300 | 0.211 | 0.096 | 1.0e5 | 2.6e5 |

- **Compared with GQS1 at n = 1,** c* is lower by about 14 % at the frozen density. The by-hand estimate was 12 %, about
  0.23 km/s.
- **The window moves to lower density.** For n < 1, S'' grows like x^(n-2), so c*^2 ~ rho^(n-1) until T_host takes over.
  - The 10 K window is n_H2 <= 1e2 (the grid's edge) up to 1.6e4 cm^-3 (canonical) or 2.0e4 (alt). At 15 K it ends at
    1.0e4 or 1.1e4.
  - At 1e3 cm^-3, c* is 0.38 km/s (canonical) or 0.40 (alt). The stabilising sigma_NT is 0.33 or 0.36 km/s, and t_g is
    3.0e4 or 2.7e4 yr. **Diffuse quiet gas is more exposed than dense gas.**
  - At g0 = 3 a0 (information), c* is about 13 % higher on canonical and about 27 % higher on alt.
- **Margin c_s^2 + sigma_NT^2 - c*^2 at the frozen density,** in (km/s)^2 (Lean-certified signs):

  | footing | sigma_NT 0 | 0.1 | 0.2 | 0.5 |
  |---|---|---|---|---|
  | canonical | -0.0163 | -0.0063 | +0.0237 | +0.2337 |
  | alt | -0.0240 | -0.0140 | +0.0160 | +0.2260 |

- **In-plane B (information, A1's method with q = cos^4 phi).**
  - At 30 uG, the mode with k along the normal is protected on both footings.
  - The worst tilted mode at sigma_NT 0 has t_g 5.3e5 yr (canonical) or 3.8e5 yr (alt), slower than t_ff (3.0e5).
  - At 10 uG with sigma_NT 0, alt still grows in 1.1e5 yr.
  - **B along the normal gives no protection**, as in A1.

## Stage B: the record (`slt1_grade.out`; sources in `SLT1_SOURCES.md`)

| structure | n_H2 | sheet? | support vs c* (canonical / alt) | lifetime | row |
|---|---|---|---|---|---|
| **Musca striated sheet** (Tritsis & Tassis 2018; Tritsis+2022) | ~1e3 (sheet reading) | **contested**: normal modes and 3D extinction give depth 6-15 pc; Zucker+2021, Bonne+2020b and Kaminsky+2023 read a cylinder | sheet's own sigma_NT **not measured**; T 10-15 K. If the crest's sigma_NT <= c_s held in the sheet, margin is -0.071 / -0.092 (10 K) and -0.035 / -0.056 (15 K), t_g 3.7-5.2e4 yr: **inside the unstable regime** | 2.7 Myr simulation snapshot, **MODELLED** | open on 3 conditions |
| Musca strands (Bonne+2020b) | ~1e3 | contested | sigma_NT not given; 15 K | none | open on 3 |
| Musca crest | ~1e4 | **no**: cylinder (Bonne, Kainulainen) | subsonic; margin +0.017 / +0.008 at sigma_NT = c_s | "few tenths of a Myr", "several crossing times": MODELLED | fails geometry |
| Taurus B211 crest (Palmeirim+13) | 4.5e4 | no (filament) | stabilised (+0.035) | 1-2 Myr build time, MODELLED | fails |
| Taurus ambient sheet (Shimajiri+19) | assumed | depth 0.3-0.7 pc vs > 10 pc, but density ASSUMED | no sigma_NT; B relative to the sheet not known | none | fails / open |
| B5 coherent core and filaments (Pineda+10; Schmiedeke+21) | ~1.5e6 | no (cylinders assumed; core) | above the window: c* <= 0.014 km/s, stabilised | none | fails |
| Prestellar cores by number ratio (Enoch+08; Konyves+15) | 1e4-4e4 | **no** (cores, q < 1) | at >~ 1e4 with sigma_NT 0.1 (**assumed, not from an opened source**): margin -0.009 / -0.017, t_g 1.0e5 / 7.5e4 yr | **MEASURED** 0.45-1.4 Myr | fails geometry |

**The cores are the warning row.** Könyves+2015's lifetime of about 1.4 Myr for cores at >~ 1e4 cm^-3 is 4.5 times
3 t_g (canonical) and 6.2 times (alt), using the assumed sigma_NT of 0.1. Had those cores been sheets, the row would read
CONTRADICTED. They are not. GQS1 found that spheres and filaments are stiffened, and an oblate core's q lies between
1/2 and 1. A core lifetime therefore says nothing about the sheet mode. Whether a *flattened* starless core with
q near 1 is exposed is not computed here.

## The deciding observations

1. **Musca's striations.** The decisive numbers are:
   - the sheet's own non-thermal width (a sigma_NT measured in the striations, not the crest);
   - any measured age of the striated gas, such as a deuteration or ortho-para clock, or a dynamical age.

   With the crest's line width there, form B-T makes the sheet grow in 3-5e4 yr. Any measured age above about
   1-1.5e5 yr would then read CONTRADICTED, provided the sheet geometry stands.
2. **Musca's geometry.** Is it a sheet or a cylinder (the Tritsis versus Zucker/Bonne/Kaminsky dispute)? A
   line-of-sight B would settle B's orientation relative to the sheet normal; today that orientation is a model
   inference.
3. **Any face-on quiet sheet with a clock.** Arzoumanian+2023's L1495A-B10 (seen only in a snippet, not opened) is a
   candidate to read next.

## Controls

| control | result |
|---|---|
| K1 | n = 1 reproduces GQS1's M1 sheet c* and t_g on all four (footing, T*) rows to 4.4e-16 |
| K2 | generalised S' and S'' match sympy at 5 random (x, n) to 6.7e-16 |
| KP | a planted sheet at sigma_NT 0.5 km/s is stable; 40 K sheets are stable; a planted c* = 2 c_s gives t_g = 1/(k sqrt3 c_s) exactly |
| MUTATE | W_Q -> -W_Q leaves no density with c* > 0 |
| Lean | `SLT1.lean` proves the 8 margin signs and that no structure row meets the contradiction condition on either footing: exit 0. `SLT1_MUTATE.lean` (canonical margin at sigma_NT 0.2 claimed negative): exit 1 |

## Departures and limits

- **Musca's sigma_NT.** The frozen criteria said the strands would be read at sigma_NT <= c_s. The grade instead treats
  the sheet's own sigma_NT as not measured, because the sources give the crest's line width only. That is stricter,
  and the "<= c_s" margins are printed as information.
- **Above the grid.** For n above 1e6, the c*^2 at 1e6 is used as an upper bound (c* falls with density).
- **Sources not opened.** Goodman+1998, Brünken+2014 and the other unopened sources carry no row.
- **The window's lower edge** is the grid's edge (1e2 cm^-3). It was not followed lower.

## Files

`SLT1_CRITERIA.md`, `slt1.py`, `slt1.out`, `slt1.json`, `slt1_MUTATE.out`, `slt1_MUTATE.json`, `slt1_grade.py`,
`slt1_grade.out`, `slt1_grade.json`, `SLT1_SOURCES.md`, `SLT1.lean`, `SLT1_MUTATE.lean`, `SLT1_lean.out`,
`SLT1_MUTATE_lean.out`, `RESULT.md`.
