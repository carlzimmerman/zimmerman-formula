# RDS1: report of the independent second program

Written from `BRIEF.md` alone. No file, page, output or git log of the earlier lanes was opened, and nothing else in the RDS1 folder.
**Not fully blind:** the notes loaded automatically at the start of the session (an index of past lanes and recent commit titles) carried one-line summaries of the earlier disc tests, among them "4.7 / 5.0 errors", "16.8 / 17.7 are wrong" and "disc sizes too large". They were seen before the program was written. No choice below was made to match them. From `bend.npz` only the key names and `ob` were read.

## Numbers

| | canonical | alt |
|---|---|---|
| median w1 per 1e-12 m/s^2, rigid | 2.16e-3 | 2.02e-3 |
| median w1 per 1e-12 m/s^2, live | 4.24e-4 | 3.95e-4 |
| live over rigid, 16 / 50 / 84 per cent | 0.044 / 0.196 / 0.316 | 0.043 / 0.196 / 0.316 |
| discs kept, of 3,968 | 3,915 | 3,908 |
| **A, rigid** | **-0.010 +- 0.019** | **-0.014 +- 0.019** |
| **A, live** | **-0.047 +- 0.055** | **-0.055 +- 0.051** |
| share of a true A = 1 still found, rigid | 0.66 | 0.66 |
| share of a true A = 1 still found, live | 0.44 | 0.45 |

(w1 is before the loss by seeing, `ob`; the fits include it.) **TH50/R_d = 1.656** (Sersic index 0.65, axis ratio 0.164).

No sign of the forecast bend in either footing. Before chance errors, A = 1 lies about 53 and 54 errors away (rigid), 19 and 21 (live). With the share and its run-to-run scatter (live 0.05 and 0.10) added in, the live distance falls to about 6 (canonical) and 4 to 5 (alt); rigid about 22 and 14.

## How

- **Disc.** Quadratic finite elements in (R, z), 23 rings, second change of the energy for Newton's field and for the extra field, W linearised about the flat disc's own field.
- **Live halo.** Change of the cold halo = rho'/Phi' times (its own change + the lifted rings' l = 1 pull + the frame term a_sys r). The rings' pull is included. The frame term is held at a_sys.
- **Fit.** Core width free to change with forecast strength, outliers free (came out 6 per cent), draws enter as A^2 s^2. Error = larger of likelihood and 1,000 sign flips.
- **Chance errors.** True bends from the tables as given, true pull = one draw; the fit then sees tables with every listed error added (pull 0.3 dex about the truth), bends recomputed, real measured values with random signs as noise. 12 rounds.

## Checks

- Stiffness symmetric to 1e-15. A shift costs 1e-5 to 6e-5 of the parts, then set to exactly zero. Halving the mesh or the rings changes w1 by about 1e-4 or less.
- A halo that only shifts returns the rigid bend (to 2e-13). Mean halo pull balances dA - a_sys (to 1e-15); this one follows from the equations, so it is a weak check.
- Radial mesh of the live halo: 160 points were too few (live 1.3 per cent high in the median, 3 to 4 at the low end). Final bends use 320; 640 moves the median by 0.3 per cent more. The chance-error runs still use 160 for the tables with errors.
- **Pinning the shift: FAILED for some recipes.** With the disc taken as round, a shift of disc plus halo is no longer exactly free. Pinning it by "the halo's change exerts no mean pull on the disc" gave live/rigid -0.15 with a frame term 27 per cent off a_sys; pinning far out gave 2.0 and was worse. Pinning at the centre gave 0.25 with the frame term within about 10 per cent; holding the frame at a_sys gave 0.20 and was used.
- **Settled with a flat disc.** For 10 discs the halo was solved in 2-D in the real flat disc's pull (cusp softened at 0.1 R_d). In the 7 that converged the frame term equals a_sys to 6e-4 and the pin does not matter; live/rigid is 0.010 to 0.464, against 0.012 to 0.430 for the recipe used. So the recipe reads 6 to 13 per cent low in six of them and 11 per cent high in the one with the smallest ratio. In the three that did not converge fully it reads 14 to 17 per cent low. The flattened halo also raises the rigid bend itself, by 0 to 14 per cent. None of this is put into the table above.
- Made-up data (60 each): A = 0 returns within 0.01 of 0. A = 1 returns 1.04 to 1.05 (rigid) and 1.08 to 1.09 (live): **a small upward bias**, not corrected.
- Without the 50 strongest discs: rigid -0.007 +- 0.025 and -0.009 +- 0.025; live -0.017 +- 0.107 and +0.018 +- 0.109.

## Least sure of

1. **The share from chance errors.** It depends on how the 0.3 dex is read. If the draws also move the table: live 0.44 and 0.33. If the truth scatters about the table instead: 0.52 and 0.63 (3 rounds each). It is the largest lever on the live result.
2. **The live halo.** It takes away four fifths of the bend, and the fit then leans on few discs: 50 hold three quarters of the live weight.
3. **TH50/R_d.** 1.656 compares an unblurred model with a blurred image, as the brief reads. Blurring the model too gives 1.57; no blur 1.50; giving bright pixels more noise 1.69 to 1.74. At 1.57 with R_d held fixed the live w1 falls 4 per cent; the change of R_d itself was not run.
4. Heights are taken as small. Discs whose pull is near the cut may not obey that.

Programs: `b1_ratio.py` (size), `b2_disc.py` (stiffness), `b3_bend.py`, `b6_run.py` (bends), `b4_try.py`, `b5_flat.py`, `b9_radial.py`, `b10_more.py` (checks), `b7_fit.py` (fit, made-up data), `b8_errors.py` (chance errors); outputs beside them. The made-up data were run with the 160-point bends, before the real fit.
