# LDR1 FROZEN CRITERIA: does what lone red galaxies need under the law keep up with what they hold, from small to huge, and where does it stop?

2026-12-22. Committed alone, before any script of this lane, before any companion speed outside log star mass 10.6 to 11.3 and before any weighed star mass outside 10.8 to 11.4 was read. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2) graded separately, never pooled. "Cold" always means cold dark energy, never a particle.

## Question
KND1: at log star mass 10.9 to 11.3 lone red galaxies need 3.07 / 2.58 star masses under the law; their stars weigh 2.05 / 1.96 by their own motions, and about one star mass of gas is known. FLP1: X-ray groups hold about twice too much cold for the law already inside its radius. So somewhere between, the law on baryons alone stops working.
1. Up to which star mass do weighed stars, companions' stars and known gas cover the need?
2. Does the need grow in step with the held baryons (the law: slope 1, no offset), or faster?
Both use no number fitted here.

## Not blind to
KND1, RBS1 (red 10.6 to 10.9: need 2.45 / 2.05), LVM1, HGR1, FSK1. GAP1's lensing ladder of all galaxies, not lone and with stars at their light's word: 2.1, 3.2, 3.8, 5.5, 3.4 star masses at 10.6-10.9-11.1-11.3-11.5-11.7 (canonical). From the literature, from memory: stars weigh more than their light says in galaxies with faster centres; halo mass climbs steeply with star mass above 10^11, so standard cosmology expects the need to run ahead of the baryons.
Seen before freezing: counts only (measured galaxies at z 0.02 to 0.16 and MaNGA galaxies per 0.1 dex).

## Data, all on disk
DESI DR1 BGS group catalogue v1.0 (its groups and halo masses not used), SDSS central speeds (Wisconsin catalogue), MaNGA DR17 DynPop JAM. Hosts, pairs, the speed fit, the Jeans step and the weighing are RBS1's, LVM1's and KND1's code, extended in mass.
- **Hosts:** red (QUIESCENT 1), lone (no measured galaxy brighter than host + 1 mag within 1 Mpc and 1500 km/s, no unmeasured target that bright within 300 kpc), z 0.02 to 0.16, with a central speed. Pairs at 30 to 300 kpc, |dv| < 2000 km/s, each host counts once.
- **Six bins of log star mass:** 10.3, 10.6, 10.9, 11.1, 11.3, 11.5, 11.8. Blue ones reported in the first five, no word.

## Measured in each bin
- **N**: star masses (DESI scale) that the companions' speeds need under the law, point mass, isotropic orbits, measured number profile of the bin, no outside pull. 200 bootstrap draws of the hosts.
- **W**: stars weighed by the motions inside over DESI's star mass (KND1's W). ln W of red MaNGA galaxies, log star mass 10.2 to 11.9, fitted as a quadratic in log Sigma_Re and log star mass and averaged over the bin's hosts; Sigma_Re of a host from its SDSS speed by a fit on the same MaNGA galaxies. Corrected for the difference of the DESI star-mass scale between MaNGA galaxies and hosts, each against Wisconsin's, in that bin.
- **C**: stars of the companions inside 150 kpc (floor taken off), over the host's star mass.
- **G**: hot gas inside 250 kpc: 0.9 star masses (HGR1: 0.91 at 11.1, 1.00 at 11.35), with +-0.3 common to all bins and +-0.3 of each bin's own.
- **H = W + C + G**, held. **R = N - W - C**, left for gas. Most gas allowed: 1.5 star masses in the first five bins (HGR1), 2.0 in the top bin (X-ray groups).

## Word 1, per footing: up to which mass
A bin is SHORT if R - 2 sigma is above the most allowed, TOO HEAVY if R + 2 sigma < 0, COVERED if neither and sigma of R is below 0.75, else OPEN.
- **COVERED ALL THE WAY:** all six COVERED.
- **COVERED UP TO m:** the bins below m COVERED (at most one OPEN), every bin above m SHORT.
- **NOT COVERED:** two or more SHORT or TOO HEAVY bins with a COVERED one above them, or the lowest bin SHORT.
- **CANNOT TELL** otherwise.

## Word 2, per footing: in step or faster
Straight line ln(N M) = a + b ln(H M) through the six bins, at the middle of the range; errors from the draws, the calibration of W redrawn, and G as above.
- **IN STEP:** |b - 1| <= 2 sigma and |a| <= 2 sigma (sigma of a includes 0.10 for orbits).
- **NEED OUTRUNS:** b - 1 > 2 sigma. **NEED LAGS:** b - 1 < -2 sigma. **IN STEP, WRONG LEVEL:** slope good, level not.
- Power line: if sigma of b is above 0.12 the word is CANNOT TELL.

**FRAGILE** if a stress row changes the word. Rows: hosts without the demand of a central speed; pairs weighted; pairs 30 to 200 kpc; z below 0.1 and above; lone by star mass (0.5 dex); orbits beta +0.25 and -0.25; the law's two-body force; W without the scale correction; W from the bin's own MaNGA galaxies without central speed; JAM table 2 and 5; Wisconsin star masses throughout; G rising from 0.5 to 1.5 over the range.

## The rival, on the same ground
UniverseMachine DR1 (z 0.19, star masses put on DESI's scale by number per volume, WFI2's code): quiescent lone hosts by star mass, companions, the same fit, the same six bins: N_halo, the star masses the law would seem to need if ordinary halos made the speeds. Its line b_halo is printed. **It decides whether word 2 can tell the two apart:** if b_halo and 1 differ by less than 3 sigma of the measured b, IN STEP is marked DOES NOT SEPARATE and says nothing for the law against ordinary halos. Chi-square of the six measured N against H and against N_halo (0.10 in ln for each model, common) is printed.

## Known answers and twins, before any real speed of a new bin is read
- KA1: KND1's bin and weights in this code give its N 3.07 / 2.58 within 0.05 and its uncorrected W 2.05 / 1.96 within 0.05.
- KA2: mocks on the real hosts and pair places with planted N per bin: back within 5 per cent on average in every bin, errors cover 55 to 80 per cent.
- KA3: hosts moved by +6000 km/s: no companions, share of the Gaussian zero within 3 errors in every bin.
- KA4: star-mass scale, MaNGA less hosts, below 0.10 dex in every bin.
- Twins: truth N = H reads IN STEP, and truth N = N_halo reads NEED OUTRUNS, each in at least 70 per cent of tries; else the word is marked WEAK TEST.

## Reported, no word
Thirds of central speed in the bins above 10.9 (N, W, R). Blue galaxies. Hosts that are only the brightest within 1 Mpc. The same ratio N / H for Lovisari's groups and X-COP from FLP1's stored numbers, stars of the central galaxy weighed the same way, so that galaxies and groups stand on one axis. An outside pull of 0.008 a0. Law speeds of each bin in km/s.

## What may be said
- COVERED + IN STEP, and separated from the rival: the law on baryons that are seen or weighed holds for lone red galaxies over that range with no number fitted, where ordinary halos expect the need to run ahead. That would be support for the law among galaxies; clusters stay as they are.
- IN STEP but not separated: consistent, no support.
- NEED OUTRUNS: the extra mass of red galaxies grows faster than their baryons, as ordinary halos expect; under form B big lone galaxies would already hold cold dark energy beyond the law. The bin where R passes the line is the flip.
- Colour and gas: G is measured only at 11.1 and 11.35; elsewhere it is carried over, and this is said.

**Second program:** if word 2 is IN STEP or NEED OUTRUNS, an agent that sees this file and the catalogues, not this lane's code or numbers, repeats N, W and both words before anything is claimed.

**Expected, written now:** word 1 COVERED UP TO 11.3 or 11.5 0.45, COVERED ALL THE WAY 0.2, CANNOT TELL 0.25, NOT COVERED 0.1. Word 2 NEED OUTRUNS 0.55, IN STEP 0.35, other 0.1.

Termination line: LDR1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
