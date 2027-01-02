# STF1B frozen criteria: the stiffness length of calm charge, solved self-consistently, near the Sun, in SPARC, in small galaxies and in the satellites

2027-01-01. Committed alone, before any program of this lane is written and before any number of it is computed.
Lane id STF1 is taken (closure_2026_12_03/STF1_stiffness_point_repair, form B's stiffness point), so this lane is STF1B.
**INFORMATION ONLY:** every measurement used is public and was seen by the project (MPD2, MPD4, THK1B, FLS1). Not blind:
THK1B's after-the-fact scan and its POST_HOC size-tied reading (D2) were read before this page. This lane moves no gate
word and adopts nothing. kappa = 1/2, cold share 5.41 and L* are FITTED. Footings canonical (a0 = 9.3603e-11 m/s^2) and
alt (a0 = 1.1312e-10 m/s^2), every number printed on each, never pooled. Cold dark energy, never a particle.

## 0. Seen before this page (declared)

- THK1B RESULT, FROZEN_CRITERIA, DEPARTURES, thk1b.py, thk1b_posthoc.py and their outputs: nothing in the action on record
  thickens the calm layer near the Sun; a smoothing (1 - l^2 lap) rho_s = rho_ph applied AFTER the rest solve, with
  l = 1.0 kpc, puts 12 (canonical) / 11 (alt) of MPD2's 25 counts on the P-line; no count-blind cold part that adds the
  same Phi400 on every count can put more than 11 of 25 on the P-line; a fixed l breaks SPARC (15.6 % of points moved
  by > 0.1 dex) and the small galaxies; the size-tied l = l_MW sqrt(M_b/M_MW) keeps SPARC (1.4 / 1.6 %) and the isolated
  small galaxies (after the fact, spherical).
- THK1B's stars-and-gas Phi400 per count ("N" column of thk1b.out), 209.3 to 308.0 km^2/s^2. Three counts have
  N >= 290: McMillan own 308.0, R_APO_L_Val own 302.1, R_APO_L_Lia own 294.1.
- FLS1 RESULT and fls1.json: 31 satellites (SDR1's 26 with five more, Crater 2 and Antlia 2 among them); the record's
  rule B (the push's rest balance with its floor, no end): alt G = +0.084, 5 of 31 off (the 26: +0.078, 3 off);
  canonical G = +0.121, 6 of 31 off (the 26: +0.117, 4 off). LSS1 (the letter: far too light). ODF1, MPD2, MPD4 results.
- THE_WHOLE_THEORY sections 2 to 4 and the decision file of 26 December (the action on record: STA1's push with the
  even clock; at rest div[mu(|g|/a0) g] = -4 pi G rho_b, mu(x) = x/(1 + x) - eps, eps = 0.003; threshold D0 = 0.0741).

## 1. The stiffness term (analysis; tags fixed now)

**1a. The term.** Add to the action a gradient energy of the calm charge density n_c on a slice,

    - Int sqrt(-g) (beta/2) h^mn D_m n_c D_n n_c ,

and let the rest balance of calm charge be soft rather than exact: its rest density departs from the balance density
rho_ph[Phi] = (1/(4 pi G)) div[(1 - mu(|grad Phi|/a0)) grad Phi] at an energy cost (1/(2C)) (rho_c - rho_ph)^2. Minimising
at fixed Phi gives the slow equations solved here, with l^2 = beta C:

    lap Phi = 4 pi G (rho_b + rho_c),        rho_c - div( l^2 grad rho_c ) = rho_ph[Phi],        charge kept.

At l = 0 they are the action on record at rest (AQUAL's equation with ordinary matter as the only source). **Tag:
POSTULATED** (not derived from the action on record: THK1B step 1); its length is **FITTED**. It is not barotropic,
not a switch, not a screen, changes neither kappa nor the cold share; no closed door is reopened. Unlike THK1B, rho_ph is
computed from the TOTAL field of the smoothed solution (self-consistent), not from ODF1's unsmoothed field.

**1b. What sets l. Two candidates, both frozen here.**

- **Candidate M (the brief's, primary):** l = l_MW sqrt(M_b / M_MW), l_MW = **1.0 kpc** on both footings (THK1B's
  value), M_MW = 6.646e10 Msun (McMillan's stars and gas on ODF1's grid, THK1B's number). M_b is the body's own stars and
  gas: on each of MPD2's 25 counts its own total on the grid (so l differs a little from count to count); in SPARC
  g_N r^2/G at the last point; for the small galaxies their tabulated stellar mass. Since r_M = sqrt(G M_b / a0),
  l = eps_M r_M with eps_M = l_MW / r_M(M_MW), the one number (printed on each footing; near 0.10 canonical, 0.11 alt).
  Under M the sqrt(M_b) growth is put in by hand (POSTULATED), and l needs the body's total mass: not local.
- **Candidate L (local, second):** l(x) = eps_M |g|^2 / (4 pi G a0 rho_c), with rho_c the calm density of the solution
  itself (self-consistent) and eps_M as above on each footing. Analysis to be checked by known answer K6: in the
  deep-law region round an isolated body of ordinary mass M, |g| = sqrt(G M a0)/r and 4 pi G rho_c = sqrt(G M a0)/r^2, so
  l = eps_M sqrt(G M/a0) = eps_M r_M at every radius. **So the sqrt(M_b) growth of candidate M FOLLOWS from the local
  form L** (for isolated bodies in the deep-law region); L itself is POSTULATED with the same one number. It needs no
  body mass, and it settles the satellite question by construction (a satellite's l is set by the local field and
  local calm density). Numerical guards fixed now: l capped at 10 kpc; where rho_c <= 0, l = 10 kpc. The share of cells
  (2D) or points (1D) at the cap is printed.
- **Symmetry.** Milgrom's scale invariance of the deep-law equations (x -> lambda x, t -> lambda t) admits no length;
  any stiffness length breaks it, r_M too. So no symmetry of the action fixes l or its growth; the page says so.

## 2. Computations (COMPUTED, one program `stf1b.py`)

**2a. Near the Sun (2D, self-consistent).** ODF1's spherical grid (f = 1), ODF1's mu_record, MPD2's 25 counts (five rows;
each own and rescaled to McKee 0.084 / Holmberg-Flynn 0.095, globally and in the solar annulus), both footings. Start
from the AQUAL solution; iterate: rho_ph from the current field (face matrix with coefficients 1 - mu at the faces),
smooth (Helmholtz with l^2, charge kept, rho_c = 0 at the outer sphere as THK1B), Newton of rho_b + rho_c, damped update.
Converged when Phi400 and KZ0.35 change by < 1e-5 (relative) between iterations and the largest relative change of |g|
inside 40 kpc is < 1e-4; at most 400 iterations; a count that does not converge fails its lines and is named.
Phi400 exactly as MPD2 (integral of -g_z from 0 to 0.4 kpc at R0 = 8.122), KZ0.35 = |g_z|/(2 pi G) in Msun/pc^2 as MPD4.
Candidates M (per-count l) and L. Also the Milky Way's v_c at R = 4, 8, 12, 16 kpc on McMillan's own count (printed).

**2b. SPARC (1D spherical, self-consistent; ESTIMATE).** Quality 1-2, inclination >= 30 deg, Upsilon_disc 0.5,
Upsilon_bulge 0.7 (THK1B's selection, 3166 points). Enclosed baryon mass M_b(r) from g_N r^2/G, PCHIP in log-log through the
data radii, inner power law, constant beyond the last point. Self-consistent: Y = M_b + S_l[M_raw(Y)], with
M_raw = r^2 g (1 - mu(g/a0))/G, g = G Y/r^2, S_l the spherical Helmholtz smoother (finite volumes on a log grid, charge
kept, zero flux at the outer edge). At l = 0 this is the law exactly.

**2c. Isolated small galaxies (1D, self-consistent; ESTIMATE).** THK1B's seven: Draco, Sculptor, Fornax, Crater 2,
Antlia 2, a DF44-like and a gas-rich UDG (Plummer stars, THK1B's masses and radii); pull at 4/3 R_e over the law's.

**2d. Satellites (1D, self-consistent; ESTIMATE, at rest).** FLS1's 31 bodies with FLS1's and SSP1's stars (Sersic, round
radius, 2 Msun per unit of light), spreads by SSP1's LS.spread; the cold rule is the record's rule B (the push's rest
balance with its floor, no end): g_c(g) = a0 max(D0, x/(1+x)) + eps g, x = g/a0, smoothed self-consistently as in 2b.
Three readings: **M-own** (l from the body's own stars), **M-host** (l = the host's l_MW = 1.0 kpc for every satellite),
**L** (local l, with the host's pull added in quadrature to |g| and the host's calm density at the body's distance added
to rho_c; host = FLS1's 6.6e10 Msun point with the same rule B). Grade as FLS1: G = median log10(measured/predicted),
number off by FLS1's fw.grade. Printed for the 31, for the 28 (SDR1's 26 with Crater 2 and Antlia 2) and for the 26.

## 3. Lines (per footing)

- **P-line:** 289.8 <= Phi400 <= 313.8 km^2/s^2 (Widmark et al. 2021: 301.8 +- 6.0, 2 sigma). **K-line:** 38.4 <=
  KZ0.35 <= 48.8 Msun/pc^2 (Bienayme et al. 2014: 44.2 +2.3/-2.9, 2 sigma).
- **Near-Sun target (T):** a count passes when it is on BOTH lines. The candidate meets T when **at least 11 of 25 counts
  pass AND the passing counts come from at least 3 of the 5 baryon rows.** Why 11, stated honestly before any run: the
  counts' own stars and gas span 209 to 308 while the P-line is 24 wide, so no cold part can pass all of them; the three
  counts with N >= 290 (McMillan own, both APO own rows) leave less than one line-width of room and are expected to fail
  for any cold part near the plane; and THK1B D2 showed that a cold part adding the same amount on every count passes at
  most 11. T asks the candidate to do as well as the best count-blind cold part, on counts spread over the rows. It does
  NOT ask it to pass McMillan's own count; the page says so.
- **SPARC line:** at most 10 % of points move by more than 0.1 dex from the law (the l = 0 solution), AND the rms of
  log10(g_obs/g_model) is not worse than the law's by more than 0.01 dex.
- **Small-galaxy line:** each of the seven keeps at least 0.95 of the law's pull at 4/3 R_e.
- **Satellite line (per reading):** on the 31, |G(reading) - G(l = 0, same program)| <= 0.02 dex AND no more bodies off
  than at l = 0. This line asks only that the candidate leave the satellites AS ON RECORD (the record itself does not
  carry them: FLS1, NO RULE HERE CARRIES THEM); it cannot turn that record.

## 4. Words, per footing, for each of M-own, M-host, L

- **WORKS** if T, the SPARC line, the small-galaxy line and the satellite line all hold.
- **WORKS EXCEPT <parts>** if T holds and one or more of the other three fail (named: SPARC / SMALL GALAXIES / SATELLITES).
- **DOES NOT WORK** if T fails (the candidate exists to fix the near-Sun field); the other parts are still printed.
- **NOT EVALUABLE** if a known answer fails or a sabotage passes.

## 5. Known answers (both footings where a footing applies; all must hold)

- K1 l = 0 in the self-consistent 2D solver returns MPD2/MPD4: Phi400 McMillan own 460.0 / 482.9 and high-McKee-glob
  376.1 / 397.7 within 0.2 %; KZ0.35 middle1-McKee-glob 51.9 / 55.0 within 0.5 %.
- K2a the FIRST iterate at fixed l = 1.0 kpc (rho_ph from the unsmoothed AQUAL field, full update) reproduces THK1B's
  after-the-fact Phi400 and KZ0.35 at l = 1.0 on all 25 counts within 0.2 %.
- K2b the self-consistent solution at fixed l = 1.0 kpc is within 6 % of THK1B's after-the-fact Phi400 and KZ0.35 on all
  25 counts (expected from |g| ~ 2 a0 near the Sun, dominated by the in-plane pull, which the smoothing moves by ~1 %;
  the difference itself is printed per count).
- K3 the 1D smoother at constant l = 1 kpc on a point-like Plummer (1e10 Msun, b = 0.01 kpc): enclosed mass against
  M[1 - (1 + r/l) e^(-r/l)] at r = 1, 2, 5 kpc within 1 %; total kept to 1e-3.
- K4 the 1D self-consistent solver at l = 0 gives the law on every SPARC point to 1e-4 dex; its first iterate at constant
  l = 1 kpc agrees with THK1B's shell smoother (smoothed_pull) on every SPARC point within 0.01 dex.
- K5 satellites at l = 0 in this program: G and number off on the 31 as FLS1's rule B (alt +0.084, 5 off; canonical
  +0.121, 6 off), G within 0.003 dex and the same number off.
- K6 candidate L round an isolated point of 1e9 Msun (law, no floor): l / (eps_M r_M) within 1 % at r = 20 r_M and
  50 r_M (the deep-law identity of 1b), both footings.

**Sabotages that must be seen to fail:** S1 the smoothed density doubled in the 2D loop (K1 fails); S2 Phi400 integrated
to 40 pc (K1 fails); S3 a0 doubled (K1 fails); S4 the 1D smoother's face coefficients x 4 (K3 fails); S5 candidate L
with a0^2 in place of a0 (K6 fails).

## 6. Deliverables and limits

`stf1b.py`, `stf1b.out`, `stf1b_results.json`, sabotage outputs, RESULT.md with this file's sha256, DEPARTURES.md for
anything changed after a number is seen (POST_HOC, cannot turn a word), SHA256SUMS. ODF1's, MPD2's, THK1B's, FLS1's and
SSP1's programs imported read-only. One or two cores; jobs of minutes. One program; if a word hangs on it, a second check
is named in the RESULT as owed. No Lean file unless a theorem is claimed. The satellites are at rest and spherical; the
host's tide and motion are not in it.
