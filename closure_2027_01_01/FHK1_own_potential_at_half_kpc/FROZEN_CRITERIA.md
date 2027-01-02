# FHK1 frozen criteria: our own Gaia DR4 potential 0.5 kpc above the plane at the Sun, from PSP1's phase spiral and NSJ1's wave-aware Jeans, extended to 0.5 kpc; who is right at 0.5 kpc, Li & Widrow 2021 or the Widmark-tuned stiffness candidate

2027-01-02. Committed alone, before any program of this lane is written, before any mock of this lane is drawn, and
before any Gaia row is read by this lane. **INFORMATION ONLY.** DR4 is public, MPD6, PSP1 and NSJ1 already measured
these rows at 0.4 kpc, and the measurer is the theory's author: not blind under G16-P; moves no gate word; adopts
nothing. The stiffness term is POSTULATED and its length FITTED (STF1B); kappa = 1/2, cold share 5.41 and L* are
FITTED. Footings canonical (a0 = 9.3603e-11 m/s^2) and alt (a0 = 1.1312e-10 m/s^2), every model number on each, never
pooled. Cold dark energy, never a particle. Self-built.

## 0. Seen before this page (declared)

- PSP1 in full (page 9ca443fbc3, result 6180483c76): Phi(0.4) = 307.9 +- 7.6 (stat) +- 49.0 (total); giants only 351.3;
  inner / outer halves 433.3 / 295.4 (both on the time bound 0.1 Gyr); fitted centre dz0 = -40 pc; the velocity-window
  variants (35, 55 km/s) and the even-degree-4 variant on bounds; per-fit run times 77 to 294 s.
- NSJ1 in full (page 0b41dfe894): J1-Full Phi(0.4) = 261.6 +- 37.0, J2-Full 257.5 +- 37.9, J1-Seg 238.2, J2-Seg 231.3;
  its calibrated bending wave t_w = 0.3 Gyr, V0 = 4 km/s; its slice table to 0.8 kpc (every slice below 0.775 kpc valid
  in both hemispheres, about 3,500 to 4,300 stars per 25-pc slice near the plane).
- STC1 (result d9cda8bdde): the candidate's Phi(0.5) on its eight working layout-footings, program 2 (STC1) / program 1
  (STF1B's solver): canonical 448.9 / 448.7, 437.8 / 437.6, 440.5 / 440.4, 443.5 / 443.4; alt 455.5 / 455.3,
  457.8 / 457.6, 446.7 / 446.5, 449.3 / 449.2 km^2/s^2. Their Phi(0.4): 298.9 to 312.7.
- NPL1 (results on record): ODF1's Phi(0.5) on the 25 counts (most generous 527.0 / 557.1; McMillan's own 650.5 /
  682.9), baryons alone (McMillan's own 436.1, McKee-glob McMillan 342.0, most generous count's 316.9), RM-v (seen in
  part: McMillan own 476.2 canonical, McKee-glob McMillan 378.1 canonical, most generous count 350.5 / 354.3). The full
  RM-v list at 0.5 kpc is read from `npl1_results.json` unchanged.
- Literature: Li & Widrow 2021 (2101.07080, Table 2) Phi(0.5) = 376.1 +- 4.6 (NPL1: their own profile gives about 258 at
  0.4 kpc); Widmark+2021 Phi(0.4) = 301.8 +- 6.0 (no Phi(0.5) printed).
- **Not seen:** any Phi(0.5) from our own data, by any estimator.

## 1. The reference values (fixed now)

- **LW** = 376.1 +- 4.6 (Li & Widrow 2021).
- **WC** (Widmark-candidate) = **437.8**, the lowest Phi(0.5) of the stiffness candidate over all 16 layout-footings of
  STC1's two programs' printed values rounded as above (program 2, canonical (2.15, 1.15, 1.0)); the candidate meets
  Widmark's Phi(0.4) (298.9 to 312.7 against 301.8 +- 6.0), so WC stands for "Widmark's near-plane potential carried
  to 0.5 kpc by a model that meets it". No error is given to WC. Midpoint LW-WC = 407.0.
- **Candidate per footing:** program 2's four values per footing (above), quoted from STC1's committed outputs
  (`stc1_main_{canonical,alt}_none.out`, sha256 in STC1's SHA256SUMS); program 1's printed beside. Not recomputed
  (the programs are unchanged and their outputs committed).
- **ODF1** and **RM-v** per footing: `P0.5` of NPL1's `npl1_results.json` (`odf`, `rmv`; 25 counts each), unchanged.
  Baryons alone (`newton`, footing-free) printed as information.

## 2. Data (both programs)

MPD6's 24 range files in `_external_data/mpd6_dr4/` beside the repo, MPD6's K2 check (24 sha256 against
`mpd6_fetch.log`, no duplicate source_id, total = logged COUNT 554,390). Failing K2 makes the lane NOT EVALUABLE; then,
and only then, an anonymous ESA TAP refetch by MPD6's own `mpd6_fetch.py`. Frame, RV veto and corrections as the two
parent programs (KZD1's `prepare` / `galactocentric`, MPD6's `tracer` and `fine_volume`, all imported unchanged).

## 3. Program P: PSP1's phase spiral extended to 0.5 kpc (`fhk1_psp.py`, a copy of `psp1.py` with only these changes)

- **Scored quantity:** Phi500 = Phi(0.5) - Phi(0) of the fitted potential (Phi400 printed beside).
- **Cylinder and window:** in-plane heliocentric distance d cos b <= **R_c = 0.4 kpc**, Galactic **|z| <= 0.7 kpc**
  (farthest point 0.824 kpc from the Sun, inside the query's 0.833 kpc); z bins 25 pc (56), **w window |w| <= 45 km/s**
  (unchanged; stars reaching 0.6 kpc cross the plane at about 35 km/s), bins 2 km/s. Bulk scales z/0.7 and w/45.
- **Spiral bumps:** c_k = 0.1, 0.2, 0.3, 0.4, 0.5, **0.6** kpc (six; 24 spiral coefficients). Potential form, bulk terms,
  m = 1, 2 unchanged. Time bound 0.1 to 1.5 Gyr unchanged. **Centre offsets free within +-0.08 kpc** (was +-0.05:
  PSP1's base sat at -40 pc) and +-4 km/s. Starts: t = 0.3, 0.6 Gyr x Phi500 = 380, 460 (same fixed shape).
- Numerical settings as PSP1 (NGL 24, Newton 30, Nelder-Mead 1200 evaluations, tolerance 0.02); threads 1.
- **Count-only step** after this page (positions only): stars in the base cylinder -> mock size N (rounded to 10,000).
- **Statistical:** 20 Poisson resamples (seed 1) refitted from the best point; their standard deviation.
- **Systematics** (absolute shift from the base, larger of a pair, in quadrature; a variant not evaluable is printed and
  left out, except (i) and (k), which always enter):
  (a) multistart minima within 9 of the best; (b) R_c = 0.3 kpc; (c) |w| <= 40 and <= 50 km/s; (d) R_c = 0.5 kpc with
  |z| <= 0.6 kpc (PSP1's window; scale z/0.6); (e) z_sun 0 and 27 pc; (f) bulk even degree 8; (h) parallax-bias multiplier
  0 and 2; (j) m = 1 only;
  **(i) giants, noise separated (PSP1 open item 1):** Phi_g from MPD6's giants in the base window, and five random
  subsamples of the base stars (seeds 21 to 25) of exactly the giants' size, each fitted with the same four starts;
  s_sub = rms of (Phi_sub - Phi_base); **(i) = sqrt(max(0, (Phi_g - Phi_base)^2 - s_sub^2))**; printed: the raw shift, s_sub,
  and (Phi_g - Phi_base) / s_sub;
  **(k) two cells (PSP1 open item 2):** the base window split at R = R0 into an inner and an outer cell, each fitted
  (four starts); **(k) = |Phi_in - Phi_out| / 2**, entered whether or not the cells are on a bound (bounds printed).
  PSP1's (g) coarse bins (1.3 there) is dropped to save compute.
- **Estimator floor:** the largest |mean bias| over the gate families, times the value.
- sigma_tot = sqrt(stat^2 + sum sys^2 + floor^2).
- **Evaluable:** Delta >= 25, best point on no bound, >= 30,000 stars.

**Mock gate P (before the data):** truth Phi(z) = K (sqrt(z^2 + D^2) - D) + F z^2, D = 0.2 kpc, F = 2 pi G x 0.01
Msun/pc^3, families **L** (Phi500 = 376, Li & Widrow-like; t_true 0.5 Gyr), **H** (Phi500 = 450, Widmark-candidate-like;
t_true 0.4 Gyr), **Lns** (L with the density times 1 + 0.15 tanh(z/0.2 kpc), the north/south wave). PSP1's mock
otherwise (three isothermal populations, +4 km/s kick, 1D leapfrog 0.5 Myr, midplane +10 pc, velocity zero +1 km/s,
MPD6's dust layer with A <= 2.5, 1.5 % distance and 1 km/s velocity errors), in the new cylinder R_c = 0.4, |z| <= 0.7.
Seeds 11 to 15. **Gate line:** each family's mean Phi500 within **7 %** of truth, the spiral seen (Delta >= 25) in every
mock, mean H minus mean L > **40** (truth 74). Otherwise program P is **NOT SOUND** for this lane (numbers printed, no
word). Known answers: K1 the estimator form least-squares fitted to each truth on [0, 0.8] kpc gives Phi500 within 2 %;
K2 harmonic angles and frequency within 1e-3; K3 MPD6's file check. **Sabotages** (seed 11, L and H; each must bite: a
family beyond 7 % or spiral not seen): S1 w -> -w; S2 v x 1.2; S3 z x 0.8.

## 4. Program J: NSJ1's wave-aware north + south Jeans extended to 0.5 kpc (`fhk1_nsj.py`, a copy of `nsj1.py` with only these changes)

- **Quantities:** **Full = Phi(0.5) - Phi(0)** (a = 0, b = 0.5) and **Seg = Phi(0.5) - Phi(0.1)** (a = 0.1, b = 0.5).
  J1 (hemisphere-joint) and J2 (one global fit in signed z), as NSJ1.
- **Fit ranges moved up by 0.1 kpc:** sigma^2 fitted to u <= **0.7**; ln nu over 0.025 <= u <= b + 0.075 = **0.575**
  (Seg, cubic) and u <= 0.575 (Full, quartic); m1 and the tilt fit to u <= **0.7**; J2: ln nu degree 6 over |z| <= 0.575,
  sigma^2 quartic over |z| <= 0.7, vbar cubic over |z| <= 0.7. Slices 25 pc to 0.8 kpc, MPD6's tracer and fine volume.
- **Evaluable:** in each hemisphere at least 8 valid slices with u_mid < 0.5, the lowest valid u_mid <= 0.05, and a valid
  slice with u_mid >= 0.6625. Otherwise NOT EVALUABLE.
- Errors as NSJ1 (200-star bootstrap, seed 1; systematics a to m; breathing W_b with omega_b = 161 km/s/kpc over [a, b];
  mock floor), with (f) the sigma^2 fit to 0.6 and 0.775 kpc and (l) d <= 0.7 kpc (0.6 would not reach the fit range).
- **Mocks J (before the data):** NSJ1's construction (2,000,000 stars, three isothermal populations, observed in MPD6's
  geometry, 300,000 kept, no errors), truths set by Phi500: **L0** (376, D = 0.2), **H0** (450, D = 0.2), **C0** (415,
  D = 0.1), no wave; **Lw, Hw, Cw** the bending wave with **NSJ1's calibrated pair t_w = 0.3 Gyr, V0 = 4 km/s** (not
  re-calibrated; the north/south ratio it gives on L is printed); **Lb** breathing (v_z x 1.10, 0.3 Gyr). Seeds 11 to 15.
  **Bias line:** for J1 and J2, Seg and Full, every family's mean bias within **10 %**; Full H0 minus L0 > **40** in J1 and
  J2 (truth 74). **Coverage line** on Lb for J1-Seg and J2-Seg: |mean error| <= max(0.10 truth, mean W_b). Otherwise
  program J is **NOT SOUND** for this lane. **Sabotages** (seed 11; each must bite, one family beyond 10 % on J1-Full):
  S1 sigma^2 difference dropped, S2 no volume, S3 velocities x 1.2 (L0, H0, C0); S5 north half alone (Lw, Hw, Cw).
- **Program J's word** on each comparison is J1-Full's word if J2-Full gives the same word, else CANNOT TELL (split inside
  J). Seg is printed with its own n against LW-free quantities only (information: no team or model prints Seg).

## 5. Words (each program; then the headline)

With M the program's Full Phi(0.5) and sigma its sigma_tot:

**Teams** (footing-free): n_LW = (M - 376.1) / sqrt(sigma^2 + 4.6^2), n_WC = (437.8 - M) / sigma.
- **SIDES WITH LI & WIDROW**: |n_LW| < 2 and n_WC >= 3.
- **SIDES WITH WIDMARK-CANDIDATE**: -3 < n_WC < 2 and n_LW >= 3.
- **BETWEEN**: n_LW >= 3 and n_WC >= 3.
- **BELOW BOTH**: n_LW <= -3. **ABOVE BOTH**: n_WC <= -3.
- **CANNOT TELL**: every other case.

**Models, per footing** (n = (model - M) / sigma on each layout or count):
- **Candidate** (four layouts): **EXCLUDES** if |n| >= 3 on all four; **ALLOWS** if |n| < 2 on at least one; else
  **CANNOT TELL**.
- **ODF1** and **RM-v** (25 counts each): the same rule over the 25 counts; counts with n >= 3 and n <= -3 listed.

**Headline rule (the word must not hang on one program):** for each comparison, if P and J give the same word, that is
the headline; if they differ, **CANNOT TELL (programs differ)**, both printed; if one program is NOT SOUND or NOT
EVALUABLE, **CANNOT TELL (one program)**, with the other's word printed.

Printed beside, information: program P's Phi400 against Widmark+2021 and PSP1; baryons alone on the 25 counts;
NSJ1's 0.4-kpc values; the inner and outer cells; J's Seg.

## 6. Compute and files

One core per program (the machine is loaded); P and J may run side by side. Files: `fhk1_psp.py`, `fhk1_nsj.py`,
`fhk1_grade.py` (reads the two programs' JSON and the quoted model values; writes the words), their `.out` / `.json`,
RESULT.md, DEPARTURES.md, SHA256SUMS. Departures go in DEPARTURES.md: PRE-GATE (numerical only, before gate mocks),
POST_HOC (after any data number; cannot turn a word).

## 7. Tags

COMPUTED (scripts + sha256); POSTULATED (the stiffness term; omega_b); FITTED (l_MW, kappa, 5.41, L*); quoted (Li &
Widrow 2021; Widmark+2021; STC1, NPL1, PSP1, NSJ1, MPD6 numbers). No theorem claimed; no Lean file.
