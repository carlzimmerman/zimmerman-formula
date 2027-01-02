# RSV1 frozen criteria: is ODF1's potential 400 pc above the plane forced by the action on record at rest, or does a sound reading of the same action move it?

2027-01-01. Committed alone, before any program of this lane is written and before any number of it is computed.
**INFORMATION ONLY:** the measurement (Widmark et al. 2021) is public and was seen by the project (MPD1, MPD2); this lane
moves no gate word and adopts nothing. How G16-P treats ODF1's flattened shape is Carl's decision.
kappa = 1/2, cold share 5.41 and L* are FITTED. Footings canonical (a0 = 9.3603e-11 m/s^2) and alt (a0 = 1.1312e-10 m/s^2),
every number printed on each, never pooled. Cold dark energy, never a particle.

## 0. Seen before this page (declared)

- ODF1 (page 2c6212a8cc; RESULT, DEPARTURES D1 to D3, `odf1_solver.py`), MPD2 (page bddf3f30ad; RESULT, `mpd2.py`,
  `mpd2.out`): Phi400 of ODF1 on McMillan's own row 460.0 / 482.9 (canonical / alt, grid f = 1), Newton of the same row
  308.0; the smallest of MPD2's 25 counts is the "high" row rescaled to McKee's midplane count over the whole galaxy,
  376.1 / 397.7 (Newton 225.8). ODF1's own check: eps = 0 moves its table by 0.43 / 0.45 % at most; outer radius doubled
  1.3e-4; grid twice as fine 9.4e-3 at worst (in the gas layer beyond 12 kpc), 0.15 % on Phi400 (MPD2 K4).
- The writer's estimate before any run (not a number of this lane): near the plane at the Sun the field is mostly radial,
  |g| ~ 2 a0, so the law raises the vertical pull there by about 1/mu(|g|/a0) ~ 1.4 to 1.5 whatever the shape of the
  layers; the interpolating function is therefore expected to be the strongest knob. The record cites Lisanti et al. 2019
  (arXiv:1812.08169) on MOND-like laws and vertical motions; its numbers are not used here.
- THE_WHOLE_THEORY sections 3 and 4; LCC8 RESULT (V5, V7, V8, V9); the decision files of 26 December and of 1 January.

## 1. The quantity and the lines

Phi400 = integral from 0 to 0.4 kpc of -g_z(R0, z) dz (km^2/s^2), R0 = 8.122 kpc, Sun in the plane, computed exactly as
MPD2's `phi400` (801 points on the solved field). Measurements as in MPD2: **W-A = 301.8 +- 6.0**, W-B = 312.9 +- 11.2
(Widmark+2021 sec. 6, eqs. 29 to 31). Within 2 sigma: **Phi400 <= 313.8 (W-A) or Phi400 <= 335.3 (W-B)**. Either one counts
(the looser choice is taken, so that the choice of sample cannot make robustness).

## 2. ODF1's choices and the variants (classified here, before any number)

Classes: **A = the action's own reading** (follows from the action on record, or is a numerical choice that any correct
solve of it may make); **D = data within published ranges** (ordinary matter and the Galaxy's surroundings; not the action,
but a sound input); **H = by hand, tagged POSTULATED** (changes the action or its function; printed as information, can never
make SHAPE SOFT). The word below counts classes A and D only.

**(1) Form of the rest limit.** The action's push part is P^m (D_m y + y a_m) - W(|P|). At rest (a_m = D_m ln N, helper zero,
LCC12) varying P gives D_m(N y)/N = W'(|P|) P_m/|P|: the gradient of one potential is a given increasing function of the flux,
so the flux is a nonlinear function of a gradient, P = F(|grad y~|) grad y~ / |grad y~|, and it is NOT required to be
curl-free. Varying y gives div P = calm charge (V7). At rest the pull on calm charge is balanced by the push along
grad y~ (V8, V9: X'' = -grad Phi - f grad y). With div g = -4 pi G (rho_b + rho_c) this is div[ mu(|g|/a0) g ] = -4 pi G rho_b:
**AQUAL's form (class A).** QUMOND's form (grad Phi equal to a nonlinear function of a curl-free Newtonian field) would need
the Legendre-dual action, with the push's potential a function of a curl-free flux; that is another action: **class H.**
This step is by hand from the action's terms as written in THE_WHOLE_THEORY section 3 and LCC8 V5/V7/V8; not re-proved here.

**(2) mu and eps.** The action's one function W is given by dW/d|P| = a0 E(D), max(D0, E/(1+E)) + eps E = D, eps = 0.003.
Over the threshold this fixes mu(x) = x/(1+x) - eps exactly. So: mu = x/(1+x) - 0.003 (ODF1's form; its taper acts only below
0.08 a0) is **A**; the action's exact form without the taper is **A** (printed; same in the box); eps = 0 is **H** (printed);
any other function (x/sqrt(1+x^2), the n-family x/(1+x^n)^(1/n) for n = 1.5, 2, 3, McGaugh's RAR function in QUMOND form)
is **H**.

**(3) Grid, box, boundary (all A).** N1 grid twice as fine (f = 2); N2 first latitude step halved near the plane (8 pc at R0)
at f = 1; N3 outer radius 8000 kpc; N4 outer sphere at 150 kpc (about the threshold edge of THE_WHOLE_THEORY, beyond which the
push lets go; Phi constant there) in place of 4000 kpc; N5 Phi400 read with 3201 points.

**(4) Layer thicknesses (D)**, surface densities held fixed (what the rotation curve fixes), on McMillan's row:
B1 thinner: thin disc z_d 0.25 kpc, thick 0.72, HI 0.06, H2 0.03; B2 thicker: thin 0.35, thick 1.08, HI 0.15, H2 0.08
(thin and thick from Bland-Hawthorn and Gerhard 2016, 300 +- 50 and 900 +- 180 pc; gas ranges from the HI and H2 literature
around McMillan's 85 / 45 pc); B3, B4 each stellar change alone (thin disc 0.25, 0.35). Also MPD2's 25 counts stand as
data variants already (MPD2's numbers, not re-run, except the smallest).

**(5) The Milky Way's external field (D), actual-field reading** (Carl's decision 2026-11-12): e_N = 0.000160 / 0.000110 in
the kernel, i.e. actual e = 1.191e-12 m/s^2; and, to bracket, the MOND literature's 0.03 a0. The axisymmetric solver cannot
hold a uniform outside field in the plane, so it is brought in as a bracket: E1 mu(sqrt(|g|^2 + e^2)/a0) (field across),
E2 mu((|g| + e)/a0) (field along, an overestimate of its effect); each at e = 1.191e-12 m/s^2 and at 0.03 a0. Tagged
ESTIMATE (a bracket, not the full three-dimensional solve).

**(6) Combined.** The most favourable class-A and class-D settings together, on MPD2's smallest count ("high" row, McKee,
whole galaxy) and on McMillan's row: thicker layers B2 (McMillan only, since the census rows are built elsewhere), N4, the
larger external-field bracket, f = 1 and f = 2.

Each variant is solved on McMillan's row and on MPD2's smallest count, both footings; Delta = variant minus base printed.

## 3. Known answers (all must hold on both footings, else NOT EVALUABLE)

- K1 base reproduces ODF1 / MPD2: McMillan own 460.0 / 482.9, high-McKee-glob 376.1 / 397.7, within 0.2 %.
- K2 Newton on McMillan 308.0 within 0.2 % (MPD2 K3).
- K3 QUMOND program: Plummer 1e10 Msun (b 0.3 kpc), |g/g_law - 1| <= 1 % at r 1 to 50 kpc; thin Kuzmin disc (5e10, a 3 kpc),
  exact curl-free answer within 2 % (R 2 to 20, z 0.3 to 5), as ODF1's K1 and K2.
- K4 the layer harness at McMillan's own thicknesses equals PSR1's rho_stars_mcm + rho_gas to 1e-12 relative at 2000 points;
  the external-field and mu-family harnesses at e = 0, n = 1 reproduce the base Phi400 to 1e-9 relative.

**Sabotages that must be seen to fail:** S1 mu -> 1 in the base harness (K1 fails: it gives Newton); S2 QUMOND with nu -> 1
(K3 fails); S3 Phi400 to 40 pc (K1, K2 fail); S4 thin disc z_d doubled inside the "nominal" layer harness (K4 fails).

## 4. Words, per footing

- **SHAPE ROBUST** if no class-A or class-D variant, alone or in the combined case, brings Phi400 to 313.8 or below (W-A)
  or 335.3 or below (W-B), on McMillan's row or on MPD2's smallest count.
- **SHAPE SOFT** if one does: it is named, with its Phi400.
- **NOT EVALUABLE** if a known answer fails or a sabotage passes.

Printed with no vote: the class-H variants, the knob that moves Phi400 most, and, for the mu family, the value at which
Phi400 reaches 313.8.

## 5. Deliverables and limits

`rsv1.py` (variants, checks, sabotages), `rsv1.out`, `rsv1_results.json`, sabotage outputs, RESULT.md with this file's
sha256, DEPARTURES.md for anything after a number is seen (POST_HOC, cannot turn a word). No Lean file unless a theorem is
claimed. Jobs single-threaded, sequential. ODF1's solver is imported read-only.
