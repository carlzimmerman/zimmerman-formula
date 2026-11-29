# TSD4 RESULT: can a tidal history by NGC 1035 bring DF4 into agreement with form B?

**Word (canonical / alt): NO VERDICT, FRAGILE / NO VERDICT, FRAGILE.** Under the record's own form B (reading R1: the cold
component is a conserved, collisionless field component whose law profile is set before infall and which tides can
remove), the best tidal history reaches the fiducial 2-sigma line only at the edge: +0.036 / -0.002 dex at the best
snapshot, -0.021 / -0.059 at the median of the remnant's quasi-equilibrium plateau. The central residual stays at about
-0.65 dex (the baseline gap is -0.94). Under reading R2 (the boost a local function of present baryons) **tides cannot
reach**. Row 36 stays FAILS as CJ1 has it.

2026-11-19. TEST lane, criteria `TIDAL_CRITERIA.md`, written before any script or number. Adopts nothing, relabels
nothing. kappa = 1/2 FITTED; not theory closed. Cold dark energy is a gravitating field component, never a particle.
Footings never pooled. Literature inputs are PROVISIONAL look-ups (NGC 1035: Montes et al. 2020, arXiv 2010.09719,
quoting Truong et al. 2017's M_dyn 1.9e10 at 17 Mpc; 2MASS K 9.13).

## 1. What "stripped" means in form B (frozen, section 1 of the criteria)

The record defines form B's cold component as one conserved dust on the plain metric (PD1 criteria l.10-11), its law
profile "a phenomenological closure put in by hand" (PD1 RESULT l.163), and RB2 (criteria l.10-13) as "real mass that
fell in with it ... Tides strip the cold component outside r_J". So in the record's form B (R1) the cold component has its
own extent, tides remove it, and nothing regrows it. R2 (closure imposed at each instant on present baryons) is reported.

## 2. Numbers (tsd4_analytic.out, tsd4_grade.out)

- **Baselines (KA1 PASS):** B isolated 18.65 / 19.49 km/s, Newton 7.10. Fiducial 6.3 +2.5 -1.6 gives R -0.943 / -0.981
  (R+2s -0.25 / -0.29). B is consistent at 2 sigma only if sigma_pred <= 11.3 km/s: a suppression S <= -0.44 / -0.47 dex
  (KCWI stars 8.0: S <= -0.34; 7 GCs 4.2: already R+2s > 0, as RT36).
- **Jacobi radius (form B host = law field of NGC 1035's baryons, 0.5 / 1.5 / 3e10, V_f 89 / 117 / 139 km/s):** r_J =
  r_1/2 needs d <= 9-20 kpc (k 2 to 4); r_J = 0.5 r_1/2 needs 6-14 kpc. At today's projected 21.5 kpc r_J / r_1/2 is
  1.1 to 2.9.
- **Instantaneous cut (RB2's rule):** B reaches the fiducial line only at r_J <= 0.6 r_1/2, which would put 75-97 % of
  the Plummer stars outside r_J. Observed: 7 +- 1 % of the light in tails (Montes 2020, a lower limit on loss). The
  instantaneous cut is not a consistent history.
- **Impulse (Spitzer + Gnedin-Ostriker adiabatic factor):** one passage at b 8 kpc gives dE/K 0.6 to 2 (V 300 to 150
  km/s): reaching sigma about 11 needs a shock near the disruption threshold. The distant-tide formula is not valid at
  b about 4 r_1/2, so the N-body decides.
- **R2 (local closure):** the deep-regime sigma^4 = (4/81) G M_b a0 does not depend on radius, so inflation does not
  help. Losing 7 / 50 / 90 % of the stars gives sigma 18.3 / 15.5 / 10.2: reach only after 90 % loss. **CANNOT REACH.**
- **N-body under R1** (2e4 stars + 4e4 cold particles, Eddington ICs, Newtonian monopole self-gravity, host law field,
  5 Gyr, about 140-200 s each; KA2 isolated drift 0.5 %, sigma 18.50 vs 18.65 analytic; KA3 Newton 7.09 vs 7.10; PASS):

| run (Mb_h 1.5e10 unless noted) | speed at 21.5 kpc | best ok snapshot: f*, f_cold, R_e, sigma, S | fiducial R+2s best / plateau median |
|---|---|---|---|
| peri 8, apo 100 (canonical) | 212 | 0.68, 0.40, 2.17, 11.9, -0.29 | **+0.036** / -0.021 |
| peri 8, apo 100 (alt; added after the first grade) | 221 | 0.69, 0.41, 2.19, 12.5, -0.29 | -0.002 / -0.059 |
| peri 12, apo 100 | 213 | 0.81, 0.56, 2.00, 13.6, -0.21 | -0.041 / -0.101 |
| peri 5, apo 100 | 211 | 0.56, 0.28, 1.93, 14.6, -0.06 | -0.190 / -0.283 |
| peri 8, apo 40 (canonical / alt) | 143 / 149 | 0.52, 0.26, 2.14, 11.5, -0.26 | +0.007 / -0.070 (medians -0.20 / -0.24) |
| peri 8, apo 40, r_t 20 kpc | 143 | 0.56, 0.11, 2.19, 11.7, -0.26 | +0.002 / -0.210 |
| peri 12, apo 40 | 148 | 0.64, 0.34, 1.88, 12.3, -0.24 | -0.009 / -0.090 |
| peri 5 apo 40; host 3e10 (peri 5 or 8, apo 40) | 139-173 | none with f* >= 0.5: disrupted in 1-1.6 Gyr | - |

- The only orbits that match the 207 km/s line-of-sight offset are the fast ones (apo 100). The best of them, a pericentre
  of about 8-10 kpc, leaves a remnant that holds sigma 11.5-12.5 for about 1.9 Gyr between pericentres. It has lost 32 %
  of its stars (progenitor 2.2e8 Msun) and 60 % of its cold component; the cold mass inside r_1/2 drops from 4.3e8 to
  1.7e8 Msun.
- **Equal footing with the data:** losing 32 % of the stars against an observed 7 % in tails needs most of the stripped
  light (about 7e7 Msun) to sit below the 29.1 mag/arcsec^2 limit. A stream that length would reach roughly 28.5
  mag/arcsec^2, so the needed loss is in tension with the deep imaging. This is a hand estimate, not graded.
- **MUTATE:** host x 30 destroys DF4 in 0.3 Gyr (f* 0.006): bites. Host x 0 is the isolated control (KA2).

## 3. Why NO VERDICT, FRAGILE

Reach comes only on canonical, at peri about 8 kpc, and at the best snapshot. Alt, the plateau median, peri 12 or 5, and
the 3e10 host each flip it. The margins (+0.04 to -0.06 dex) are inside the snapshot noise of about 0.03 dex. The KCWI-star
bracket is equally marginal (+0.05 / +0.02). The GC bracket reaches everywhere, as it did without tides.
NH2's "TIDES CANNOT REACH" (NGC 1052) is not touched: NGC 1035 is a different host, and RT36 already ruled NGC 1052 out.

## 4. LCDM, equal scrutiny

LCDM needs the halo inside r_1/2 cut from about 1e9 (a normal halo; Shen 2023 predict about 30 km/s) to at most
about 1.1e8 Msun: at least 90 % removed while keeping most of the stars. Published tidal tracks get there only after losing
about 99 % of the halo (literature, not computed here). Form B needs about 60-75 % of its cold mass inside r_1/2 removed.
That is a milder strip than LCDM's, but it is still at the edge, and only for one orbit family.

## Limits

Monopole self-gravity (tails feel the dwarf as spherical); a fixed host with no dynamical friction (DF4's cold mass inside
20 kpc is about 2e9, so friction would shrink the orbit and make it more destructive); the host is a law field of a
Plummer baryon mass, not NGC 1035's measured curve; the cold component starts in the full isolated-law profile tapered at
8 or 20 kpc (not PD1's share truncation, which would make DF4 lighter from the start; not graded). The sigma is the
line-of-sight dispersion of bound stars inside the projected R_e (mean of three axes), not a mock KCWI aperture. The NGC
1035 distance is not tied to DF4's: at about 15 Mpc no tide acts.

## Files

TIDAL_CRITERIA.md; tsd4_analytic.py (.out, .json); tsd4_nbody.py with run_all.sh, which writes runs/*.json and *.log;
tsd4_grade.py (.out, .json). Run: `python3 -I tsd4_analytic.py`; `./run_all.sh` (about 12 min, three at a time, RSS
under 0.5 GB each); `python3 -I tsd4_nbody.py p8_a100_alt`; `python3 -I tsd4_grade.py`. Nothing is committed (lane rule).
