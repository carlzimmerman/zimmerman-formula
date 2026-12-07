# RKZ3 FROZEN CRITERIA: form B's vertical bracket at the settled local column

Written 2026-12-07 at about 23:05 UTC (clock read first) and committed alone, before any code of this lane exists and
before any of its numbers is computed. Opened under the owner's "keep all lanes cranking" (shortly before 22:41 UTC),
as the follow-on RKZ2 named. kappa = 1/2 FITTED. Canonical / alt, never pooled. Form B, rule 6 and P9 stay adopted.
**Changes no gate word** (RKZ, G16 and G12 stay as they read). Adopts nothing.

## 1. Question

RKZ2 found the local vertical force and the baryon census tied together: on MWC1's four rows the round readings match
the published K_z only where the local column is large, the exact field only where it is small. Lane MWH1 has since
settled the local stellar column from two halo-free sources: 33.06 +- 2.10 Msun/pc^2. On MWH1's three corners (same
local column, different inner Galaxy and disc shape):

1. Where do the three readings of decision 2026-11-24b (RM-v, RM-phi, the exact field) and the predicted halo put
   K_z(R0, 1.1 kpc)?
2. Does the published value exclude the bracket, a reading alone, or the halo?

## 2. Inputs

- MWH1's corners H1 (L shape + Lian bulge), H2 (L + Valenti), H3 (E + Valenti):
  `closure_2026_12_07/MWH1_halo_free_mw_census/run/` (`mwh1_inputs.json`, `tab_H*.json`), read-only.
- Each corner at three local columns: the disc stars scaled by s = 1 - 2.10/33.06, 1, 1 + 2.10/33.06 (the census's own
  1 sigma), bulge and gas unchanged. Nine census variants.
- The exact field: PSR1's solver (`psr1_field.py`), imported read-only, on each variant and footing. Newton on the
  same density. Tables saved as PSR1's, but out to |z| = 18 kpc and in to the solver's innermost cell if it allows.
- RM-v: RKZ2's construction (`rkz2.py`, CFG553 line 124 with the record's law).
- RM-phi: CFG553 line 121's construction: M_c(<r) = [flux of the exact field through the sphere of radius r] / (4 pi G)
  - M_b(<r), the field = Newton's + G M_c(<r)/r^2 toward the centre. Built only if the tables cover the spheres to
  r = 9 kpc; if not, that is stated and the bracket is RM-v with the exact field, as in RKZ2.
- The predicted halo: LFL1's, four masses, from each corner's own tab (as PSR1 built H). At s different from 1 the
  halo's dark mass is held at the corner's s = 1 profile and only the baryons change (stated approximation).
- R0 = 8.122 kpc. If MWH1's corners are defined at another R0, the lane stops and says so.

Measurements of K_z(R0, 1.1 kpc)/(2 pi G), Msun/pc^2, never pooled:
- **P** = 66.4 +- 2.2, as the frozen row RKZ carries it (the record's October fit to Bovy & Rix 2013, arXiv:1309.0809).
- **Pa** = 67.55 +- 2.04, the record's own later refit of the same 43 rows
  (`rebuild_2026_10_22/DA1_definition_audit/README.md:34`).
- **P2** = the value and 1 sigma error that the paper's own abstract states for the vertical force at 1.1 kpc at the
  solar radius. It is read from the public abstract page **after** this file is committed. If the abstract states
  none, P2 is not graded.
- KZD1's DR4 value 72.00 +- 14.10 (already read in RKZ2) is printed as information; it has no power.
Already known to the author: RKZ2's numbers on MWC1's rows, and P, Pa. Not known: every model number on MWH1's corners.

## 3. Bands and words (per footing and per measurement)

K(z) = -g_z(R0, z)/(2 pi G), 2 pi G = 27.0234 (km/s)^2 kpc^-1 per Msun pc^-2, at z = 1.1 kpc.
band_X = [min, max] of K over the nine variants, X in {RM-v, RM-phi, exact field}. **Bracket** = the union of the
bands. **Halo band** = the hull over nine variants x four masses. d(m, B) = 0 inside B, else the distance to its
nearest edge in units of the measurement's error.

- **W1, kill-only (decision 2026-11-24b):** EXCLUDED (vertical) if d(m, bracket) >= 3; else NO VERDICT for form B.
- **W2, like for like (LFL1's scalar rule), F = the bracket, H = the halo band:** BOTH EXCLUDED if d_F >= 3 and
  d_H >= 3; FORM B PREFERRED if d_F <= 2 and d_H >= 3; PREDICTED HALO PREFERRED if d_H <= 2 and d_F >= 3; else LEVEL.
  CANNOT PREFER is printed beside it if the gap between F and the halo band is under 1 error.
- **W3, each reading alone:** W1 and W2 with F = each reading's own band.
- **W4, by corner at s = 1:** z = (K - m)/error for each reading and each corner.
The lane's first line is the pair of W1 words at P (the frozen row's number); Pa and P2 are printed beside it. A word
that differs between P, Pa and P2 is reported as **DEPENDS ON THE ERROR ADOPTED**, not resolved here.

## 4. Controls (before any word is computed)

- **C1** the lane's field code re-solves one committed PSR1 row (R_APO_L_Lia: Newton and the exact field, canonical)
  and reproduces the committed tables' g_R and g_z at R0, z = 0.2, 0.5, 1.0 kpc to 0.1 %.
- **C2** each corner's density reproduces MWH1's stored mass (1e-6 relative on MWC1's grid-mass formula) and its
  stellar column at R0, integrated over all z, equals 33.06 x s within 1 %.
- **C3** PSR1's K0(f) on every exact-field table: the flux of mu g equals the flux of Newton's g to 1 %, and the
  circulation is under 1 %.
- **C4** RM-v's and RM-phi's construction on PSR1's `mcm` row against KZD1's sealed RM-v and RM-phi at B1_s1, run with
  CFG553's kernel where the sealed reading used it: K(1.1) within 3 % (RM-v: RKZ2's K3, already 0.06 %; RM-phi: new).
- **MUTATE** (`--mutate`): heights 0.11 kpc instead of 1.1. C4 must fail.
If a control fails or MUTATE does not bite: NOT READY, numbers are diagnostics only.

## 5. Stated in advance

By hand: at the settled column the round readings and the halo should sit near 53 to 63 and the exact field near 72
to 82. The published 66.4 +- 2.2 may then fall in the gap between the round bands and the exact-field band, and the
bracket could read EXCLUDED (vertical) at P while a larger published error reads NO VERDICT. The author's by-hand
ranges were too high for the lower rows in RKZ2 and may be wrong here. Whatever comes out is reported, a fail as
plainly as a pass.

## 6. Not covered

The radial run K_z(R, 1.1 kpc) (a vector row); heights other than 1.1 kpc; the measurement's own model dependence
(the record's audit notes the source's scale length assumes a disc plus halo); pulsars (RKZ2's block is not
repeated). Nothing here is a registered label of the sealed Milky Way rows, and nothing is said for LCDM.
