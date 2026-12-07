# EIM3 frozen criteria: do other published X-ray mass analyses reproduce the elliptical row's observed mass at the grading radii?

Committed alone, before any look-up result is read and before any script. Opened under the owner's word of
2026-12-07 about 20:21 UTC, "keep all lanes cranking", inside the look-up scope of his decision 12-07j ("other
published X-ray profiles of the same seven galaxies", public pages, anonymous, no file downloaded to disk).
NOT BLIND to EIM1 / EIM2. kappa = 1/2 FITTED. Canonical / alt, never pooled. Form B, rule 6 and P9 stay ADOPTED.
Adopts nothing. The gate word G10d (FAILS) is not changed by this lane.

## Why

EIM2: the outward growth of the elliptical row is in the measured X-ray data, and the 8 Re mean is carried by NGC 720,
NGC 4472 and NGC 1407 (the carriers). Every number of the row rests on ONE analysis (Humphrey et al. 2006, H06): its
hydrostatic NFW + stars fit is M_obs. The owner's standing rule is to red-team the data behind a failing row. This
lane asks one thing: does a second published X-ray analysis give the same enclosed mass at the same radius?

## Set-up

- M_H06(< r): as QX18 / EIM1, from `real_research/data/humphrey2006_ellipticals.tsv`:
  (Mvir - ups_fit L_K) m(r / rs) / m(c) + ups_fit L_K r^2 / (r + a)^2, m(x) = ln(1 + x) - x / (1 + x), a = Re / 1.8153.
- Grading radii r = 2, 4, 8 Re at the record's distance D_rec (the table's).
- An OTHER source for a galaxy: a published X-ray hydrostatic mass analysis that is not H06, giving the enclosed total
  gravitating mass as (T) values at stated radii in text or a table, (P) fitted model parameters with stated
  definitions (overdensity, H0, what the virial mass includes), or (F) a figure. Tier T > P > F; F only if no T or P
  source covers 8 Re for a carrier, read by pixel as in EIM2 and labelled FIGURE-READ.
- Distance: masses are compared at the same angle. M_other,rec(r) = (D_rec / D_S) M_S(r D_S / D_rec), D_S the source's
  distance. (For a hydrostatic mass rising about as r this barely moves the ratio; the size of the move is printed.)
- Coverage: a grading radius is COVERED if it lies inside the source's stated X-ray data range (T: inside the stated
  radii, or within 20 % beyond the outermost one; P, F: inside the stated or plotted data range). No extrapolation.
  T values are interpolated linearly in log M against log r.
- PRIMARY source per galaxy, frozen order: (1) covers 8 Re; (2) OTHER TEAM (no author shared with H06) before SAME
  TEAM; (3) tier T > P > F; (4) newest. Every other source found is listed and its numbers printed beside, not graded.
  Each source is labelled OTHER TEAM / SAME TEAM and NEW DATA / SAME DATA (same observations as H06).
- Statistic: Delta(m) = log10[ M_other,rec(m Re) / M_H06(m Re) ].
- Out of scope (12-07j covers X-ray profiles only): masses from globular clusters, planetary nebulae, stellar dynamics
  or lensing are not searched for. One quoted inside an in-scope source is listed verbatim, not graded.

## Words (frozen)

- Per galaxy at 8 Re: REPRODUCED if |Delta| <= 0.10 dex; LOWER if Delta < -0.10; HIGHER if Delta > +0.10; NOT COVERED.
- **Lane word, on the three carriers (NGC 720, 4472, 1407) at 8 Re:**
  REPRODUCED: at least two are covered and every covered one reads REPRODUCED;
  NOT REPRODUCED: at least two covered carriers read LOWER or HIGHER;
  MIXED: at least two covered and exactly one reads LOWER or HIGHER;
  NOT EVALUABLE: fewer than two carriers are covered at 8 Re.
- Information, not a gate word: the 8 Re mean offset D_8 of the row with M_H06 replaced by the primary source, over the
  galaxies covered at 8 Re, beside the H06 mean over the same galaxies; rows K (Kroupa) and C (EIM1's measured
  gradients, as D_C + Delta from `eim2.json`), both footings, against the 0.15 line. The same at 2 and 4 Re.
- If a source gives its own stellar-population M*/L_K for a Kroupa-like mass function, the row is also printed with
  that value in place of the table's `ups_krou` (information). A dynamically FITTED stellar M*/L is printed, labelled
  FITTED, and never used as a stellar-population value.

## Controls (designed against the size of the effect)

- K0 known answer: own code reproduces EIM2's stored row K means at 2 / 4 / 8 Re (`eim2.json`, canonical and alt,
  `K|none`, all seven galaxies) to 1e-4.
- K1 planted: H06's own parameters passed through the source path at D_S = D_rec give Delta = 0 to 1e-6 at all 21
  points; with the total mass times 10^0.2 every galaxy reads HIGHER by 0.200 and the lane word reads NOT REPRODUCED.
- MUTATE (separate outputs, must fail): (a) the NFW mass function without its - x / (1 + x) term must fail K0;
  (b) the word test inverted (|Delta| > 0.10 reads REPRODUCED) must fail K1.
  A distance mutant is NOT used: inverting D_rec / D_S moves a mass that rises as r by about 1.44^(1 - gamma), under
  0.05 dex for a 20 % distance error, which is below the 0.10 line and could not bite.
- Lean: the count and word logic on the integer table (|Delta| x 1000 against 100), `decide`; a planted false count
  must fail.

## Stated expectation (so it can be wrong)

Hydrostatic masses from different X-ray analyses of the same galaxy usually agree to about 0.1 dex inside the region
with good data; the coordinator expects REPRODUCED or MIXED, with NGC 4472 (gas disturbed outside 25.7 kpc by H06's
own words) the likeliest to move. A lower mass for the carriers would lower the row; a reproduced one leaves the
outward growth standing on two analyses instead of one.
