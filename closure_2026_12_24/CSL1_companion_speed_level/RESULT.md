# CSL1 result: the overall speed of the companions CANNOT TELL the theory from the law or from halos. A SETTING FITS BOTH the level and the gas-share slope

2026-12-24. TEST lane of GPN1. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt, never pooled. Cold dark energy, a calm charge, never a particle. One program, no second one.

**Order of events, plainly: the rules were NOT on record before the reading.** The page was written at 10:49:33. Its commit failed on a lock file at 10:49:37, the reading was already sent off behind it, and the commit landed at 10:51:31 (d6d91340c8), after the numbers were out. The page was not changed in between, but only the file's time says so. Treat the words as graded by a page that was not committed first. The sky's level was known from CGS1 anyway.

## Words, the same on both footings; none of 13 rows changes one
| model | reads at log mass 9.9 / 10.3 / 10.7 / 11.1 | misses together, errors | word |
|---|---|---|---|
| **the sky** | **1.11 / 1.05 / 1.05 / 1.09** (counts alone 0.06 to 0.03) | | |
| law at rest everywhere | 1.27 1.26 1.19 1.12 / alt 1.30 1.29 1.23 1.16 | 0.5 / 0.7 | HOLDS |
| calm charge, eta 2 | 0.89 0.82 0.78 0.78 | 0.9 / 0.8 | HOLDS |
| eta 4 | 0.94 0.90 0.90 0.91 | 0.3 / 0.2 | HOLDS |
| eta 7 | 0.99 0.99 1.02 1.05 | 0.0 / 0.0 | HOLDS |
| halos by star mass: lensing / Moster / Behroozi | 0.99 to 0.93 / 0.99 to 1.17 / 1.05 to 1.15 | 0.2 / 0.2 / 0.0 | HOLD |

Errors of what a model should read: 0.13 to 0.21, shared between the steps.

## The combined question: A SETTING FITS BOTH
- Every setting that the light allows (eta 2 to 6.5 / 2.1 to 8.1, growth 0.5 to 1) is within 2 errors of the level and of the slope -0.059 +- 0.017.
- **Allowed region:** eta 1.5 to about 16 at every growth from 0.35 to 1.4 (lam 0). The slope sets it; the level alone only shuts out eta below 0.5. Do not lean on the upper end: the theory's runs stop at a supply of 60, so above eta 10 the supply is held there.
- Best inside the light's window: eta 6.5 / 8, slope read -0.047 against -0.059.

## What it means for the puzzle
1. **A perfect law does not read 1.** On four simulated skies it reads 1.27 / 1.26 / 1.19 / 1.12, because strangers falling in are counted. CGS1's pointer, an even level like the law's and a theory too slow round light discs, falls away. Turned back, the sky's true level is about 0.7 / 0.7 / 0.8 / 0.95 of the law's, too loosely known to grade.
2. **Companions' trend:** the theory gives this share of the way from the law's forecast to the seen slope: 58 per cent at eta 2, 73 at eta 4, 84 at eta 6.5 (each +- about 29, the error of the gap).
3. **Discs: nothing new here.** GWP17 stands: a sixth to a third at eta 2, and the discs prefer eta below 1. So the companions and the light want eta 2 or more, the discs want less. That clash is not eased.
4. No win for the theory: ordinary halos by star mass fit as well.

## Attack
- **Low power.** On made-up skies the planted model held in 20 of 20, but a wrong one was refused in only 30 of 80. HOLDS here means "not refused".
- **Words lean on many shared errors.** After the fact, with one overall level in place of four steps (`csl1_after.out`): eta 2 is 2.0 / 1.9 errors too slow, the law 1.4 / 1.7 too fast, eta 4 1.3 / 1.2, eta 7 0.5 / 0.4. So eta 2 is the weakest setting; still no refusal beyond the line.
- **The way of grading was changed once, on made-up skies,** before the page: the first way failed its check (17 of 20, one break). The error floor (0.03 dex) and the halved cross terms were my choice then.
- **Four skies are few,** TNG100 and TNG300 share their physics, Simba and EAGLE sit at redshift 0.19 and 0.18, companions there are heavier than the real ones. TNG and EAGLE hosts have no hydrogen in our files, so red hosts are among them; the lighter half of halos gives the same words.
- **The infall is that of ordinary simulations.** The theory's own infall was not run.
- Two checks with other companions agree: inside 190 kpc, and lone out to 1 Mpc, sky and simulations cut alike, give the same words.

## What would settle it
The error is not counts (0.01 to 0.02 dex) but strangers (0.05 to 0.06 dex). Simulated skies with DESI's own depth, hydrogen hosts and redshift 0.03, or a reading that measures the infall on the sky itself from companions 500 kpc to 2 Mpc out, would cut it. More companions would not.

Files: `FROZEN_CRITERIA.md`, `DEPARTURES.md`, `csl1_lib.py`, `csl1_curve` (read-through), `csl1_grade` (checks, forecast, word), `csl1_after`; big files in `_external_data/csl1/`.
CSL1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
