# SPS6 frozen criteria: SPS4's satellite price against data

2026-12-27, on Carl's request. Committed alone, before any program of this lane exists and before its data are downloaded. **Information only; adopts nothing; nothing joins the record; no gate word moves.** kappa = 1/2, 5.41 and L* FITTED. Footings canonical (a0 = 9.3603e-11 m/s^2) and alt (a0 = 1.1312e-10 m/s^2), graded apart, never pooled. Cold dark energy, never a particle.

## 0. What is tested

[SPS4](../SPS4_calm_ignores_the_host_halo/RESULT.md), versions a1 (QUMOND type) and a3 (second dark-only potential, eps > 0, gamma = 1 + 1/eps). Its price: stirred cold dark energy ignores calm cold dark energy. So a stirred clump in a calm host feels from the host only Newton's pull of the host's ordinary matter (a3 adds (1 + eps) times the host's stirred matter; a calm host has none). Its stars feel more: the host's law. Stars and stirred halo are pulled apart, and the pair moves through the host as if the host had no dark part.

h(y) = (sqrt(y^2 + 4 a0 y) - y)/2, the law's extra pull at Newtonian pull y. y_b(r) = G M_b / r^2, the host's ordinary pull (point mass).

## 1. Which real systems can be stirred in a calm host (settled from SPS1/SPS4's own rules)

**A1, the positivity rule (SPS1, D8), applied off the round case.** The calm polarisation Pi points along the field the calm part answers, g_Pi (a1: Newton of ordinary matter only, Psi; a3: the calm potential U = phi1 - phi2/sqrt(eps), whose host value is y_b + gamma h(y_b)). Calm density is rho_k = -div(S |Pi| g_Pi/|g_Pi|) = S rho_k0 - |Pi| (g_Pi/|g_Pi|) . grad S. Where S falls to 0 (the edge of a fully stirred clump), the first term vanishes, so calm density stays positive only if g_Pi points INTO the stirred region all over its edge. On the host-facing side the host's field points out of it. So the stirred region must lie inside the last closed surface, round the satellite, on which the satellite's own pull beats the host's: on the host side at the saddle distance

d_eq = sqrt(G M_* / g_host,Pi),  g_host,Pi = y_b(r) (a1);  y_b(r) + gamma h(y_b(r)) (a3).

The stirred halo does not count (it does not source Psi or U). **A satellite can be stirred in a calm host without breaking the action only if d_eq >= r_1/2**, its 3D half-light radius (4/3 of the projected one), so that at least half its stars sit in the stirred region. If it fails A1, SPS1's rule (negative calm density, the kinetic term changes sign) forbids the configuration: **for that satellite the price does not bite** (it is calm, or the action breaks there).
- M_* = 2 L_V, L_V from M_V (M_V,sun = 4.83). r = today's distance from the host's centre (3D). M_b nominal (MW 6.6e10, M31 1.3e11 Msun). Rows: M_b at the low end (MW 5e10, M31 1.0e11) and high end (MW 1.5e11, M31 2.5e11).
- a3 at eps = 0.01, 0.1, 1. Headline eps = 0.1 (SPS4's example).

**A2, the switch's own numbers.** S = S(Q), Q = rho_c/sigma^3 coarse-grained over a scale L; Q_* by hand.
- Q_own of each satellite's halo if stirred (held by its own spread): Q_own = 9/(4 pi G r_1/2^2 sigma), sigma the measured line-of-sight spread (Wolf mass at r_1/2). Units Msun pc^-3 (km/s)^-3.
- Lower edge of Q_*: SPS1/SPS4 make the interior of a 1e12 Msun host stirred out to r_sp = 0.3 Mpc. Isothermal, Q_lo = rho(r_sp)/sigma^3, rho = v^2/(4 pi G r_sp^2), v^2 = G 1e12 Msun / r_sp, sigma = v/sqrt 2. No upper edge is set by SPS1/SPS4 (a calm halo held by the push need not have a spread). So a satellite passing A1 is stirred for any Q_* > Q_own and calm for Q_lo < Q_* < Q_own: **the price CAN bite, and whether it does hangs on Q_* (FRAGILE by construction).**
- L: a stirred region at scale L is at least L across. So the price can bite on satellite i only if L <= d_eq,i. L is varied over 10 pc to 1 Mpc; the range of L that lets any real satellite be stirred is reported.
- **If no satellite of any host passes A1 for a version and footing, the word is DOES NOT BITE.**

## 2. The observable predictions

**B1, orbits (votes).** For a stirred satellite in a calm host the centre of mass feels y_b + s_* f h(y_b), with s_* the stars' share of its mass and f the share of h the stars feel inside the stirred region. Kind to the theory (more binding): f = 1, s_* = min(1, 0.5 M_*/M_1/2), M_1/2 = 3 sigma^2 r_1/2 / G; s_* = 1 where no spread is measured. Effective potential Phi_eff(r) = -G M_b/r + s_* f Phi_h(r), Phi_h' = h(y_b). The orbit is **transient** if its apocentre in Phi_eff exceeds 1 Mpc. Same in a1 and a3 (a calm host holds no stirred matter).
- Milky Way: full 3D from LVDB distance, line-of-sight speed and Gaia proper motions; 1000 draws over the quoted errors (mean of the two sides, Gaussian); p_tr = share of draws transient. Sun at 8.18 kpc, 20.8 pc above the plane, moving (12.9, 245.6, 7.8) km/s.
- Andromeda (line of sight only): speed v = |Delta v_los| - 57 sin(theta) - 2 err (57 km/s M31's sideways speed, theta the angle from M31 on the sky), at r = R_proj, all of it sideways. All three choices kind. Delta v_los = v_sat,GSR - v_M31,GSR cos(theta). M31: RA 10.68471, Dec 41.26875, 776 kpc, -300 km/s heliocentric. p_tr is 0 or 1.
- Host ordinary mass for the vote: the HIGH end (MW 1.5e11, M31 2.5e11; kind). Row: nominal.
- Sample: LVDB tables dwarf_mw.csv and dwarf_m31.csv. Confirmed galaxy; distance, line-of-sight speed (and for MW proper motion) measured; within 300 kpc of the host (MW: Galactocentric; M31: 3D from LVDB distance_host or distance_m31). Left out by name: Sagittarius (being torn by ordinary tides), the Magellanic Clouds (an interacting pair; done by hand beside, not in the vote), M32 and NGC 205 (inside M31's disc region, tides of their own). Then only those passing A1 (at M_b nominal) enter B1.

Per host, version and footing, with N satellites in B1 and U = sum of p_tr:
- **EXCLUDED:** N >= 3, U >= 0.5 N and at least 3 satellites with p_tr >= 0.95.
- **STRAINED:** N >= 3, not EXCLUDED, and U >= 0.25 N or at least 2 with p_tr >= 0.95.
- **ALLOWED:** N >= 3, anything milder.
- **CANNOT TELL:** N < 3, or a known answer or the control fails.
Each host's word holds only if that host is calm (open in SPS1: the Milky Way may have a stirred halo, MWF1's route; then its satellites pay no price).

**B2, stars against halo (votes only on disruption).** Small orbit runs, each satellite ALONE first (stars in its stirred halo, no host), then in its host. Milky Way satellites in B1 with a measured spread. Halo: rigid cored isothermal, core 0.5 r_1/2, mass inside r_1/2 = M_1/2 - M_*/2, cut at d_eq (point mass beyond). Stars: 2000 test bodies, Plummer with the measured r_1/2, speeds from the Jeans equation in the halo. The halo's centre follows the price orbit of B1 (nominal values, Galactocentric start from today's place integrated back 1 Gyr). Stars feel the halo plus the host's y_b + f h(y_b). f: a1 = 2/3 (a sphere with no calm inside a uniformly polarised calm medium, Pi fixed by Psi); row f = 1 (SPS4's own reading). a3: f from the linear sphere-in-medium estimate f = 1 - 1/(3 - 2 gamma/((1 + x)^2 + gamma - 1)), x = law(y_b)/a0, at eps = 0.1 and 1; row f = 2/3.
- **Broken** if after 1 Gyr the stars' half-light radius about their own median centre is more than 2 times that of the alone run at the same time, or fewer than half the stars are within 3 r_1/2 of the halo's centre.
- Observed satellites in B1 are intact (LVDB keeps no torn ones after the cuts). So: broken >= 3 and >= half: EXCLUDED; broken 2: STRAINED; else B2 says nothing (offsets reported, not tested against data: CANNOT TELL on offsets).
- Row: 0.5 Gyr.

**Word per version and footing:** the harsher of B1 (each host) and B2; DOES NOT BITE if no satellite passes A1. **FRAGILE always** (hangs on Q_*), and also if a row (M_b, eps, f, 0.5 Gyr) changes the word.

**Not voted, reported if reached:** satellite velocity dispersions of isolated hosts against the bound limit sqrt(2 G M_b/(3 R)); backsplash galaxies (needs the dark centres of single galaxies just outside a host's splashback: no such data here: CANNOT TELL); the satellite plane and radial spread (not tested).

## 3. Known answers and control

- Kepler: apocentre of a circular orbit returns its radius to 1e-4; energy kept to 1e-6 in the integrator over 1 Gyr.
- M31 itself gives theta = 0, Delta v = 0.
- B2 alone runs: half-light radius and spread within 25 per cent of the start after 1 Gyr, or B2 is CANNOT TELL.
- **Mutation (price off: stirred feels calm too, f s_* -> 1 in B1 and Delta a = 0 between stars and halo in B2), separately named outputs:** must give U_off <= 0.1 N per host and B2 offsets within 0.1 r_1/2 of the alone runs. If not, the program is at fault: CANNOT TELL.
- Caches removed before reruns.

## 4. Second program (blind)

A separate Opus subagent gets only this page, SPS4's RESULT.md and the downloaded data; it writes its own code and does not read this lane's programs or numbers. Its report is not read until this lane's headline is committed with a neutral message. **Tolerance:** per host, version and footing, N within 1, U within max(1.5, 0.15 N), same word. If a word differs, the milder word stands, marked "two programs disagree".

## 5. Data

Downloads into a new empty directory outside the repo (`_external_data/sps6/`), read with python -I. Local Volume Database (Pace 2024, arXiv:2411.07424), raw.githubusercontent.com/apace7/local_volume_database/main/data/dwarf_mw.csv and dwarf_m31.csv; sha256 recorded. Published measurements compiled by the team (distances, speeds, Gaia EDR3/DR3 proper motions, spreads); framework-neutral.

Red-team owed on any fail and any pass: distances, membership, binaries inflating spreads (they raise M_1/2, lower s_* and Q_own), proper-motion systematics, the host's ordinary mass (hot gas), first infall.

Termination line: SPS6 FROZEN; information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
