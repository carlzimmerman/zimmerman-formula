# MIN1 departures (POST RESULT: every number of the first grade had been seen when these were written)

Committed alone, before any use. The frozen words of MIN1_CRITERIA.md stay as they are and are printed beside the
words read through these departures.

## D1 (POST RESULT): the ladder control guards each g_Nz row separately; tilt gaps compared on the 0.01 grid
What happened. The first grade (`min1.out`) passed KM1 (Kuzmin: exact vs g_BM 0.0047; radial-only 0.1456), KQ1 (0),
KQ2, KQ4 (2.3e-14 / 0) and KB1 on both footings, and failed KL: max |dT_BM| over the 12-galaxy ladder subset was 0.2131
for row S and 0.0031 for row Z, against 0.005. As frozen, KL guards all of part A, so every part-A word read GRADER FAILED.

Diagnosis (by hand, numbers in this file only). Row S's Sigma_gas comes from QX8's NNLS annulus weights. NNLS
reproduces V_gas, but the weight of a single annulus is not determined by it: between 160x48 and 240x72 the
per-annulus Sigma_gas changes by factors up to 1e13 (CamB, NGC3917, UGC11455), and by x34 on UGC06787, which carries the
0.2131. Row Z uses the vertical field at z = z_d, which averages over the annuli and is stable (0.0031).

D1(a). KL is applied per row: a row whose own ladder passes is trusted for its words (with KM1, KQ1, KQ4, KQ2 as frozen).
Under D1(a) row S is NOT TRUSTED (2 pi G Sigma_gas from QX8's annuli is not a resolved quantity) and row Z is trusted.

D1(b). The tilts are differences of medians of U on a grid of step 0.01. The REPRODUCES test |t_BM - t_exact| <= 0.030
is applied to the gap rounded to 1e-9, so floating-point residue (2.7e-17 on alt row Z) does not decide a word. Seen before
writing this: alt row Z has t_BM +0.120 against the exact +0.090, a gap of 0.030 on the grid. Under D1(b) that reads
REPRODUCES, AT THE LINE (a tie, not robust); the unrounded float comparison read DOES NOT REPRODUCE. Both are printed.

Nothing else changes: the share and tilt statistics, the lines, the rows and the data are as frozen. Adopts nothing.
