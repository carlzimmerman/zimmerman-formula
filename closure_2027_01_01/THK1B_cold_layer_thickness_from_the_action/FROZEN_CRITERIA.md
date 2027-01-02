# THK1B frozen criteria: what sets the thickness of the cold layer near the Sun, and what is the smallest addition that makes the near-Sun field meet the measurements?

2027-01-01. Committed alone, before any program of this lane is written and before any number of it is computed.
Lane id THK1 is taken (closure_2026_12_07/THK1_disc_thickness_tilt), so this lane is THK1B.
**INFORMATION ONLY:** every measurement used is public and was seen by the project (MPD1, MPD2, MPD4, FLT1). This lane
moves no gate word and adopts nothing. How G16-P treats ODF1's flattened shape is Carl's decision.
kappa = 1/2, cold share 5.41 and L* are FITTED. Footings canonical (a0 = 9.3603e-11 m/s^2) and alt (a0 = 1.1312e-10 m/s^2),
every number printed on each, never pooled. Cold dark energy, never a particle.

## 0. Seen before this page (declared)

- ODF1 RESULT (the action on record at rest gives div[mu(|g|/a0) g] = -4 pi G rho_b; the total field is unique, PROVED
  monotonicity in Lean, integration by parts by hand; cold density near the Sun 0.058 Msun/pc^3 on McMillan's row,
  canonical). MPD2 RESULT: ODF1's Phi400 on 25 counts 376.1 to 484.2 (canonical), 397.7 to 511.6 (alt); baryons alone
  209 to 308. MPD4 RESULT: Bienayme 2014 K_z/(2 pi G) at 0.35 kpc = 44.2 (+2.3 / -2.9) Msun/pc^2; ODF1 52 to 67 there;
  on MPD4's model (middle1, McKee, whole galaxy) canonical / alt: P(0.4) 389.9 / 413.9, KZ0.35 51.9 / 55.0. FLT1 RESULT.
  RSV1 page (variants of the rest solve; its run is another lane's, not used here).
- THE_WHOLE_THEORY sections 2 to 7 (the action; the law of meetings K = 500 cm^2/g, q = 0.15, w_b = 900 km/s; warmth u
  enters only the mass M = m(1 + u); W depends on |P| alone); the decision files of 26 December and 1 January.
- The writer's expectation before any run (not a number of this lane): near the plane at the Sun |g| ~ 2 a0, so any
  at-rest balance of the law's form raises g_z by about 1/mu ~ 1.5 whatever the layer's thickness; so the action at rest
  cannot thicken the layer, and an addition must break the local at-rest balance. A smoothing length of order 1 kpc is
  guessed to be needed on the lighter counts; McMillan's own count (baryons alone 308.0) leaves almost no room.

## 1. Step 1: what in the action sets the thickness (analysis, tagged)

The page asks, term by term, whether each of these can hold calm charge off the AQUAL rest shape near the Sun:
(a) the push's energy W(|P|) (gradient energy?); (b) warmth u (pressure?); (c) velocity dispersion of calm charge
(kept by what, damped by touches how fast?); (d) the even clock's helper Lam^m and its kinetic part; (e) free charge.
For (c) the damping time of a dispersion by touches near the Sun is COMPUTED from K, q and ODF1's density, and compared
with the time needed to pump it (the stellar disc's heating time, order 1 Gyr, quoted, not fitted).
Word of step 1 (no vote on data): **THE ACTION THICKENS IT** (name the term and the scale height it implies) or
**THE ACTION FIXES ODF1's THICKNESS** (if no term holds charge off the rest shape).

## 2. Step 3: the one addition tried (POSTULATED, its one number FITTED)

**Stiffness of calm charge (Yukawa smoothing).** The rest distribution of calm charge is ODF1's cold density rho_ph
smoothed by the Green function of (1 - l^2 lap):  (1 - l^2 lap) rho_s = rho_ph,  charge conserved; the stars feel Newton
of rho_b + rho_s. This is the linear response of a gradient energy (l^2/2)|grad rho_c|^2 of the charge; it is NOT
derived from the action and is tagged POSTULATED; l is FITTED. It is not barotropic (no pressure as a function of
density), not a switch, not a screen, not a change of kappa or of the cold share: no closed door is reopened.
Scan: l = 0 (ODF1 itself), 0.25, 0.5, 0.75, 1.0, 1.5, 2, 3, 4, 6, 8 kpc, on the 25 counts of MPD2 (five rows; each own, and
rescaled to McKee 0.084 / Holmberg-Flynn 0.095 globally and in the solar annulus, MPD2's `rescaled`), both footings,
ODF1's solver (grid f = 1), Phi400 exactly as MPD2's `phi400`, K_z(0.35)/(2 pi G) as MPD4.
Numerics: the Helmholtz operator on ODF1's spherical grid (same face matrix as its Poisson operator), symmetric at the
plane and the pole, rho_s = 0 at the outer sphere.

## 3. Lines (per footing; a count passes a line when):

- **P-line:** 289.8 <= Phi400 <= 313.8 km^2/s^2 (W-A = 301.8 +- 6.0, within 2 sigma, both sides).
- **K-line:** 38.4 <= K_z(0.35)/(2 pi G) <= 48.8 Msun/pc^2 (Bienayme 2014, 44.2 +2.3/-2.9, within 2 sigma).
- **Target:** P-line on >= 13 of 25 counts AND K-line on >= 13 of 25 counts, at one l.

## 4. Words, per footing

- **WORKS FROM THE ACTION** if step 1 finds a term of the action that thickens the layer and the action's own thickness
  meets the target. (l = 0 is ODF1, known to fail the P-line on 25 of 25 counts; so this word needs a step-1 mechanism.)
- **WORKS WITH ONE ADDITION (stiffness length l, POSTULATED, l FITTED)** if some l of the scan meets the target; the
  smallest such l is named, and the whole range of l that meets it.
- **DOES NOT WORK** if no l of the scan meets the target.
- **NOT EVALUABLE** if a known answer fails or a sabotage passes.

Then, for the smallest working l, **the cost** (words fixed now):
- **KEEPS GALAXIES** if, on SPARC (quality 1-2, inclination >= 30 deg, Upsilon_disc 0.5, Upsilon_bulge 0.7), the fraction
  of points whose pull with smoothing departs from the law's by more than 0.1 dex is <= 10 % AND the rms of
  log g_obs - log g_model rises by <= 0.02 dex; **BREAKS GALAXIES** otherwise. Spherical estimate (the law's cold mass
  inside r from V_bar, smoothed with the same kernel in three dimensions); tagged ESTIMATE.
- Printed with no vote: the Milky Way's circular speed change at R = 4, 8, 12, 16 kpc (full axisymmetric solve);
  the loss of pull at the half-light radius for isolated dwarfs and ultra-diffuse galaxies of rounded literature sizes
  (Draco, Sculptor, Fornax, Crater 2, Antlia 2, a DF44-like and a gas-rich UDG); the same SPARC numbers for every l.

## 5. Known answers (both footings; all must hold, else NOT EVALUABLE)

- K1 l = 0 reproduces MPD2's way-S Phi400 on McMillan own (460.0 / 482.9) and high-McKee-glob (376.1 / 397.7) within 0.2 %,
  and MPD4's KZ0.35 on middle1-McKee-glob (51.9 / 55.0) within 0.5 %.
- K2 Newton on McMillan own: Phi400 308.0 within 0.2 %.
- K3 smoothing of a point-like Plummer (1e10 Msun, b = 0.01 kpc) at l = 1 kpc: enclosed mass against the Yukawa answer
  M[1 - (1 + r/l) e^(-r/l)] at r = 1, 2, 5 kpc within 1 %; total mass kept to 1e-3.
- K4 cold mass inside r = 30 kpc kept by the smoothing to 2 % on McMillan's row at l = 2 kpc (the kernel moves some
  beyond 30 kpc; printed).
- K5 the spherical SPARC smoother at l -> 0 (l = 1e-3 kpc) gives the law's pull to 1e-3 dex on every point.

**Sabotages that must be seen to fail:** S1 the smoothed density doubled, rho_s -> 2 rho_s (K1 and K3 fail); S2 Phi400 integrated to 40 pc (K1, K2 fail); S3 a0 doubled
(K1 fails); S4 the spherical smoother's kernel normalised wrong by a factor 2 (K5 fails).

## 6. Deliverables and limits

`thk1b.py` (analysis numbers of step 1, scan, checks, sabotages, costs), `thk1b.out`, `thk1b_results.json`, sabotage
outputs, RESULT.md with this file's sha256, DEPARTURES.md for anything after a number is seen (POST_HOC, cannot turn a
word). Single-threaded, sequential; ODF1's and MPD2's programs imported read-only. One program; if the word hangs on it,
a second check is named in the RESULT as owed. No Lean file unless a theorem is claimed.
