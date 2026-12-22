# NWT26 addendum A1: the lenses are farther away than assumed

2026-12-21, post hoc, UNREVIEWED. Changes no word: the frozen word stays FAILS AT discs, the evidence word stays provisional, now with less room. Information only;
kappa = 1/2, 5.41 and L* FITTED; footings canonical / alt, never pooled. Script `lens_redshift_check.py` (exit 0; MUTATE, lenses at redshift 0, exit 1, word changes), outputs
`lens_redshift_*.out`. It returns NWT26R's own window widths at the frozen setting.

**Finding.** The "lenses" test took one galaxy of 1e11 Msun of baryons at redshift 0.2. The review listed the KiDS lens redshift as not checked. In the lens catalogue KRR1 reads,
the mean redshift weighted by lensing signal is **0.27** (plain median 0.31), and 0.21 / 0.27 / 0.31 / 0.34 in the four mass bins. The reach shrinks into the past, so this costs room.

Width of the window in xi, per cent (negative = shut), 90 per cent of the extra pull kept at 1 Mpc, lambda's growth as in NWT26R:

| case | n 6 | n 8 | n 10 |
|---|---|---|---|
| frozen: 1e11 at 0.2 | +10 / -5 | +90 / +66 | +190 / +150 |
| 1e11 at 0.27 | -14 / -25 | +39 / +21 | +96 / +69 |
| bin 4 (8.8e10 at 0.34) | -37 / -45 | -7 / -19 | +20 / +4 |
| bin 3 (5.9e10 at 0.31) | -42 / -49 | -10 / -22 | +21 / +5 |
| bin 2 (3.7e10 at 0.27) | -48 / -55 | -17 / -27 | +17 / +1 |
| bin 1 (1.3e10 at 0.21) | -63 / -67 | -36 / -44 | -4 / -17 |
| all four bins together | -63 / -67 | -36 / -44 | **-4 / -17** |

With 80 per cent kept instead of 90, all four bins together leave n = 8 (+69 / +47) and n = 10 (+154 / +119) open.

**How to read it.** Asking every bin for 90 per cent at 1 Mpc is stricter than the frozen test, which asked it of one galaxy. The light bin decides, because the reach grows with mass. So this is
not a clean fail: the 90 per cent line is a rule of thumb. What would settle it is the member's own weakened pull put through the lensing harness (chi-square on KRR and RAW11), which has not been done.

**Limits.** The source redshift distribution is an assumed smooth one (median 0.67; 0.55 changes the means by less than 0.01). Bin means stand for whole bins. I did not check that the catalogue is
exactly the isolated subset of the graded stack. Reach at powers other than 6, 8, 10 not run.
