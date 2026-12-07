# RKZ2 FROZEN CRITERIA: form B's vertical bracket on halo-free baryons, against star motions

Written 2026-12-07 at about 22:55 UTC (clock read first) and committed alone, before any code of this lane exists and
before any number of it is computed. Opened on the owner's "keep all lanes cranking" (shortly before 22:41 UTC), after
the scope note `closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/G16_SCOPE_NOTE_2026-12-07.md`.
kappa = 1/2 FITTED. Canonical / alt, never pooled. Form B, rule 6 and P9 stay adopted. No new data is fetched.
Changes no gate word: RKZ and G16 stay as they read. Adopts nothing.

## 1. Question

PSR1 graded one reading of the law off the plane (the exact field, whose extra pull lies in the disc) and the frozen
table's row RKZ graded the same family on halo-fitted baryons. The owner's decision 2026-11-24b scores form B's
vertical rows kill-only on a **bracket** of readings, two of them round. On the same four halo-free census rows PSR1
used:

1. Where do the round reading and the exact-field reading put the vertical force at the Sun?
2. Does the record's star-motion measurement of that force exclude the bracket, or one reading alone?
3. Post-result, information only: how does the round reading sit against the pulsar values PSR1 graded?

## 2. Inputs (all on disk and committed; nothing is fetched)

- PSR1's field tables `closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/psr1_fields/` (sha256 in its
  manifest), read through `psr1_eval.py`: N (Newton on baryons), L_canonical / L_alt (the exact field), H_M085, H_M101,
  H_M117, H_M138 (LFL1's predicted halo), Hfit. Graded rows: R_Lian_F_Lia, R_Lian_F_Val, R_APO_L_Lia, R_APO_L_Val.
  Row `mcm` (McMillan, halo-fitted) is control and information only.
- The census densities, by read-only import of `psr1_field.py` (`census_density`).
- The record's Gaia DR4 vertical-force measurement, lane KZD1 (`closure_2026_12_02/KZD1_vertical_force_self_built/
  kzd1_dr4.json`): the scalars `Kz11_R0`, `Kz20_R0` and `H_Kz20_over_Kz11`, each with its total error
  sigma_m = sqrt(stat^2 + sum of the squared systematic shifts), rebuilt from that file's `scalars` and `systematics`
  blocks as KZD1's criteria section 4 define it. Self-built by this record; not independent of the theory's author.
- The published value the frozen table's row RKZ carries: K_z(1.1 kpc)/(2 pi G) = 66.4 +- 2.2 Msun/pc^2.
- For section 6 only: PSR1's unsealed pulsar values and positions (`psr1_measured.csv`, `psr1_positions.csv`).

What the author already knows (not blind): the published value above; that KZD1's own labels read LEVEL / NO VERDICT on
halo-fitted baryons; PSR1's result. Not yet read in this lane: KZD1's measured numbers and every model number below.

## 3. The readings

R0 = 8.122 kpc. K(z) = -g_z(R0, z) / (2 pi G) in Msun/pc^2, with 2 pi G = 27.0234 (km/s)^2 kpc^-1 per Msun pc^-2
(KZD1's constant), at z = 1.1 and 2.0 kpc; and the ratio K(2.0) / K(1.1).

- **EF, the exact field:** PSR1's L tables, unchanged.
- **RM-v, the round reading (form B's in-plane reading):** CFG553's construction
  (`campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/cfg553_predict.py` line 124 and its field sum), on each
  census row:
  M_c(<r) = r^2 g_law(g_Np(r)) / G - M_b(<r),
  with g_Np(r) = |g_R| of the row's N table at (r, 0), M_b(<r) the row's census density integrated over the sphere, and
  the field = the N table's field + G M_c(<r) / r^2 toward the centre. r from 0.5 to 17.5 kpc; M_c is not clipped.
  **One stated difference from the sealed RM-v:** g_law is the record's law, g^2 / (a0 + g) = g_N (as in PSR1), not
  CFG553's `nu_mono` kernel 1 / (1 - exp(-sqrt y)).
- **RM-phi is not built.** It needs the exact field's flux through spheres to 17.5 kpc and the tables stop at
  |z| = 5.6 kpc. On McMillan baryons its sealed band sits about 3.5 Msun/pc^2 below RM-v's at 1.1 kpc, so the bracket
  here may be slightly too narrow on its low side. This is printed beside every bracket word.
- **Halo:** the four H tables (no mass picked). Hfit and N are printed beside, information.

Bands, per footing: band_X = [min, max] of K over the four graded rows, X in {RM-v, EF}. **Bracket** = the union of
the two bands. **Halo band** = the hull over four rows x four masses.

## 4. Controls (stage 1, before any measured value is read)

- **K1** EF on `mcm` against KZD1's sealed PD at B1_s1 (`kzd1_predictions.json`): K(1.1) and K(2.0) within 10 %, both
  footings. (Two different codes for the disc-hugging reading; PD used the other kernel.)
- **K2** H_M117 on `mcm` against KZD1's LCDM_predicted M200 1.17e12 at B1_s1, R = 6 to 14 kpc, z = 1.1 and 2.0:
  every |deviation| <= 5 %.
- **K3** this lane's RM-v code run with CFG553's kernel on `mcm` against KZD1's sealed RM-v at B1_s1, K(1.1) and K(2.0)
  at R0, both footings: within 3 %. (Checks the construction. The shift from the kernel is printed beside.)
- **K4** M_b(<r) by density integration against the Gauss flux of the N table at r = 2, 4 and 5.5 kpc, all five rows:
  within 2 %.
- **MUTATE** (`--mutate`): heights taken as 0.11 and 0.20 kpc (a decimal slip). K2 must fail.
If K1, K2, K3 or K4 fails, or MUTATE does not bite, the word is NOT READY and the numbers are diagnostics only.

Stage 1 also prints every band and, using only the measurements' sigma_m (not their values), the gap between bands in
sigma_m. Stage 1's outputs are committed before stage 2 runs.

## 5. Rules and words (stage 2, run once), per footing and per measurement, never pooled

Measurements: **M1** = KZD1 K(1.1); **M2** = KZD1 K(2.0); **P** = the published 66.4 +- 2.2 at 1.1 kpc. KZD1's ratio
is printed against the ratio bands as information, with no word.
d(m, B) = 0 if m lies in B, else the distance to B's nearest edge in units of sigma_m (KZD1 criteria section 6).

- **W1, kill-only (decision 2026-11-24b):** EXCLUDED (vertical) if d(m, bracket) >= 3; else NO VERDICT for form B.
- **W2, like for like (LFL1's scalar rule), F = the bracket, H = the halo band:** BOTH EXCLUDED if d_F >= 3 and
  d_H >= 3; FORM B PREFERRED if d_F <= 2 and d_H >= 3; PREDICTED HALO PREFERRED if d_H <= 2 and d_F >= 3; else LEVEL.
- **W3, each reading alone:** W1 and W2 with F = RM-v's band, and with F = EF's band. The EF line is row RKZ's
  reading on halo-free baryons.
- **W4, census dependence:** for each reading and each row, z = (K - m) / sigma_m; the count of rows with |z| >= 3.
- Beside W2 and W3: CANNOT PREFER if the gap between F and the halo band is under 1 sigma_m (then no value of m can
  read a preference).

The words at M1 are the lane's first line (the record's own DR4 measurement); M2 and P are printed beside it.

## 6. Pulsars: post-result information only, no word

PSR1 has been graded once; its frozen grade is not re-run and nothing here changes it. With PSR1's kept set, values
and errors unchanged, RM-v's line-of-sight prediction (same geometry as `psr1_eval.delta_a`) is set beside EF and H:
chi2 per pulsar; S between RM-v and H and between RM-v and EF (as PSR1's gate defines S); chi2_H - chi2_RMv; the same
with PSR1's two outliers removed and with pulls capped at 3 sigma (as `psr1_post.py`). Printed as information.

## 7. Stated in advance

By hand, before any number: on the halo-free rows EF's K(1.1) should be about 75 to 100 and the halo's and RM-v's
about 60 to 80, near each other. So the expected reading is: the bracket NOT excluded (the round reading survives), EF
alone excluded on most rows, RM-v and the halo not separable (CANNOT PREFER). If RM-v and the halo cannot be separated
by the pulsars either, the honest statement for G16 is that it grades the exact-field reading only. The author could
be wrong about any of this, as he was in PSR1; the numbers are reported whatever they say.

## 8. Not covered

RM-phi (section 3). KZD1's measurement assumes a steady, axisymmetric disc. No pooled word over measurements or
footings. Nothing here is a registered label of the sealed Milky Way rows, and nothing is said for LCDM.
