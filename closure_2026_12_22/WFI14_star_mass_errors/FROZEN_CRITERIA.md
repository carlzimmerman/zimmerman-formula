# WFI14 FROZEN CRITERIA: how large are the errors of DESI's star masses, and do they remove the misfit between light, speeds and companion numbers?

2026-12-22. Committed alone, before any scatter between two star masses was computed in this lane. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. No footing enters. "Cold" means cold dark energy, never a particle.

## Not blind

- RBC1: DESI less Wisconsin scatters by 0.117 dex (red), 0.165 (blue); weighed masses (MaNGA) side with Wisconsin.
- WFI13: chi-square for 5 at 0 / 0.1 / 0.2 / 0.3 dex of extra Gaussian noise: 28.9 / 23.2 / 17.6 / 12.7 (DESI), 21.6 / 18.1 / 12.9 / 8.9 (fresh). The share lines below were drawn knowing this.
- Inventory of this lane, no scatter read: the group catalogue's star mass **is** FastSpecFit v3.0's (99.8 per cent within 0.001 dex), so FastSpecFit is not a second opinion. The simulation's masses carry a Gaussian error of 0.082 dex, no offset. DESI's own redshifts (flag 0) shared with: Wisconsin 126,235; GAMA (KiDS and VIKING light, field G09) 29,804; NSA 7,262; MaNGA dynamical models (Qual 1 and better) 853; GAMA and Wisconsin both 1,970.

## Step 1: the error, two brackets

Names: A = DESI, B = Wisconsin (SDSS spectra), C = GAMA (KiDS and VIKING light), N = NSA (SDSS light), J = weighed mass (light times mass over light inside Re, MaNGA JAM).
- Classes by the mean of the masses in play, red and blue by DESI's label, z below 0.30. Differences are taken off their running median with mass and redshift, per colour.
- **LOW**: A, B, C with independent errors, each a core plus a wide part (two Gaussians), fitted together by greatest likelihood to all galaxies with two or three of the masses. It gives DESI's own error with its tails, and Wisconsin's.
- Shared errors of A, B, C lower it. Bound: the same with N for B; four masses at once.
- **HIGH**: LOW plus the part A and B share against J: c^2 = (V_AJ + V_BJ - V_AB) / 2 less J's own error, which is taken at its smallest (difference of its two model families over root 2). Differing dark matter inside Re and real differences of the star mix count here as error, so HIGH is generous.
- Shown, no word: tails (share beyond 0.3 and 0.5 dex), dependence on colour, star mass, redshift, size; lone hosts against the rest; offset blue against red by J.

## Step 2: the fit

Simulated true masses (column `sm`, not the noisy one) get errors drawn from LOW or HIGH, by class and colour, matched by number again; then WFI10's and WFI13's joint fit unchanged. DESI's sky and all light take DESI's error; **the fresh sky takes Wisconsin's**, since its masses are Wisconsin's. Share explained s = (chi-square without extra error less chi-square with it) / (chi-square without less 5).

| result of one bracket | when |
|---|---|
| E | chance at least 0.05 on both skies |
| P | not E, and s at least 0.25 on DESI's sky |
| N | the rest |

| word | when |
|---|---|
| **STAR MASS ERRORS EXPLAIN IT** | LOW and HIGH both E |
| **A PART** (share given) | both P, or one P and one N |
| **DO NOT EXPLAIN IT** | both N |
| **CANNOT TELL** | one E and the other not, or a check of step 3 fails |

**FRAGILE** if a row changes the word: light from DECADE; light without 60 to 95 kpc; speeds within 1000 km/s; common errors halved; Gaussian errors of equal rms instead of the measured shape; N for B in LOW; DESI's error on both skies.

## Step 3: checks with a planted answer, before the reading

- (a) Simulated masses with planted errors (A 0.10 core, 0.35 wide, 8 per cent; B 0.06; C 0.09; shared 0.08; J 0.05), given the real sample's counts and redshifts, through the same program: rms of A back within 0.015 dex, share beyond 0.3 dex within a third, shared part within 0.03.
- (b) The new box program with a Gaussian 0.082 dex on the true masses must give WFI10's box back: light, speeds, numbers within 0.03 in ln.
- (c) The box with LOW errors taken as the sky, fitted without them: how much chi-square the measured error can make at all.

## Step 4: a test that needs no error model (own word, does not enter the main one)

Lone hosts with both A and B. Number of companions and bent light as a function of (1 - w) A + w B, w free. If B's extra information is real, w = varA / (varA + varB) of LOW; the box with planted LOW errors goes through the same program. And: company per host and light of the heavy class picked by the joined mass, over the same picked by A alone, at equal number.

**HALOS CONFIRM THE LOW ERROR** if w from companions agrees with the box's within 2 errors and is above 0 by 3; **HALOS DENY IT** if it differs by 3; else CANNOT TELL. Errors shared by A and B cannot be seen by this.

**Expected, written now:** A PART 0.60, DO NOT EXPLAIN IT 0.18, CANNOT TELL 0.14, EXPLAIN IT 0.08. DESI's rms: LOW 0.11 red, 0.16 blue; HIGH 0.17.

## What may be said

Errors act on the simulated side only; whatever comes out is no win for the law. EXPLAIN means bookkeeping. A PART gives the share, by class, to be added to the other lanes' shares.

Termination line: WFI14; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
