# PKW4 RESULT: is the peaked-window law sound?

**Canonical: FAILS AT Q4 (disc break-up). Alt: FAILS AT Q4 (disc break-up).** m = 3 decides; m = 4 gives the same word. The line missed is this lane's own, set before any number: a disc must
not need more than 1.25 times the random speed it needs under the plain algebraic law; at the Sun's place it needs 2.0 / 2.1 times.
**Everything else that was asked holds** for the action without a clock wave (W3), with premises. Without that one line the word would have been HEALTHY AT A PRICE. Unreviewed.

Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings canonical / alt, never pooled.

## In plain words

- **No scale has repulsive gravity.** Newton plus the extra pull stays at least 95 per cent of Newton's for any ripple on any arrangement of matter. That is proved, given the function e(u).
- **No runaway.** At a fixed mass the energy has a floor, whatever the shape: breaking into lumps, threads or rings gains something, never without end.
- **Discs clump more easily than under the plain law.** A flat disc sees its own patch as if it stood alone in weak gravity. So the stars at the Sun would need 15 to 17 km/s of random motion, not 8. They have about 35, and with real stars and gas together
  all three discs tried still hold. It is a real difference, not a disaster.
- **A thin, even fog weakens the law.** This was not expected. If the windows see the full density of the universe, ordinary matter alone, spread evenly, takes half of the extra pull from a 1e10 Msun galaxy at 300 kpc.
- **Relativity works as for the plain soft windows**, best in the version whose time has no wave of its own.

## Numbers (canonical / alt; one number where the footing drops out)

| row | outcome |
|---|---|
| Q0 e(u) | solved again by a transform: 1.721/sqrt(u) thin, 0.2716/u dense; one point gives the law to 3e-5. peak.py agrees to 2e-5 up to u = 100, is 0.2 per cent off at 1e3 and 20 per cent at 1e4 (harmless in galaxies) |
| Q1 Newton + extra | **positive everywhere**: S >= -0.048 on every background (m = 4: -0.059) |
| Q2 extra part alone | **positive on average in every place tried**, but not proved: the window-by-window test fails for u from 0.12 to 5.2 (m = 4: 0.10 to 2.0). Missed as frozen; bars W1 only |
| Q3 energy | floor at fixed mass; a round gas ball breathes stably (0.51; Newton 0.50) |
| Q4 discs, speed needed over the algebraic law's | faint 1.73 / 1.68, **the Sun's place 2.01 / 2.05**, bright inner 1.13 / 1.15. m = 4 at the Sun 1.39. The plain soft window (m = 0) is worse: 17.7 / 19.3 km/s against 15.2 / 16.5 |
| Q5 near bodies | small-ripple S falls as k^-1.44; with the cut, extra over Newton 4e-12 / 5e-12 at 100 AU and 2.4e-19 / 2.7e-19 m/s^2 at Saturn |
| Q6 actions | static limit exact, no slip, waves at c, moving galaxy within 0.8 / 0.9 per cent (W1) or 4e-6 (W3), alpha2 -4e-15, even universe untouched |

**Growth of the worst ripple in a disc with no random speed**, over the algebraic law's: 0.95 (faint), 1.19 / 1.20 (Sun), 1.00 (bright). So the rate is nearly the same; it is the short wavelengths, 0.15 to 0.5 kpc, that pull harder.
**With real speeds** (added after the numbers; below 1 the disc holds): faint 0.78 / 0.85, Sun 0.66 / 0.70, bright 0.67 / 0.68; Newton 0.22, 0.41, 0.62.

## 1. The second variation

In each window the extra energy is W(rho, p) = rho^2 e(u)(p/rho)^3, p = -s Lap(rho_s)/3. Both arguments are linear in the matter, so the second variation is a sum of 2 x 2 forms, one per window. The cross and Lap-Lap terms are not small, but
they combine: det = 6 e^2 c^4 Q(u), with one function Q of e alone (Lean `det_eq`). Where Q >= 0 a window can only help. Q is negative, at worst -0.10, in the band of u where the law passes from thin to dense.

- Even medium: S = 0 exactly at every wavelength (Lean `even_medium`). Any m >= 3 does this; m = 2 does not.
- Sheet and thread, in-plane ripples, thickness 1: S positive at every k, from 2.0 (thin sheet) and 10 (thin thread) down to 5e-4 (dense); vertical ripples too. Threads feel more than sheets, so beading is favoured, at a finite rate.
- Lone lump, core and surroundings together: least S from 2.7 (thin) to 5e-4 (dense).
- 160 random backgrounds, 11 ripple shapes each: none negative. Reason: a ripple cannot live in one window size only, and spreading it costs more than the band gives.
- Second route: the energy of a rippled sheet summed directly agrees to 0.2 per cent.

## 2. The surroundings change the extra pull

Small ripples lose the extra force at short range, as hoped. But a body's **own** extra pull at distance d is weakened by an even medium of density b M/d^3 by 4 per cent at b = 1e-4, 16 at 1e-3 and 46 at 1e-2 (at g_N = a0), because wide windows count.
Newton's part never changes, so this is not a change of G; with the 24 pc cut nothing is left of it in the Solar System.

| extra pull lost in today's mean density, at 30, 100, 300 kpc | 1e9 Msun | 1e10 | 1e11 |
|---|---|---|---|
| windows read ordinary matter (6.7 Msun/kpc^3), W4 | 4, 31, 91 % | 1, 9, 48 % | 0, 2, 16 % |
| windows read all matter (43), W1 and W3 | 13, 65, 102 % | 3, 26, 84 % | 1, 7, 40 % |

The same on both footings. In the past the mean was denser and the loss larger. **For PKW3 and any lensing lane: "a lone lump gives the law" is true only in an empty world.**

## 3. The actions

- **The windows cannot read Lap phi alone**, as BLW5's do. That is the contrast with the mean, which passes through zero in voids; there c has no limit and the energy blows up as (contrast)^(-3/2). They must read the full density, which adds the slice mean
  as one more global quantity and brings in the table above. For positive matter c <= 1 always (Lean `c_le_one`).
- **W3** (all mass, no clock wave): all rows but Q4. **W4** (ordinary matter only; post hoc in BLW5): the same. **W1** (clock wave): needs S >= 0, not proved, and its wave could push the density read below zero in empty places. In an even world its wave has no ordinary small form.
- Without the 24 pc cut every action fails on alpha2: -1.4e-6 / -1.7e-6 against 4e-7.

## 4. What it costs in simplicity

The plain window law had one function, fixed by the law, and one length. This one also has: the quantity c (a second derivative of the smoothed matter), a power m = 3 chosen by hand, a sharp rule that negative c counts as zero, and in a relativistic action the slice
mean of the density. m >= 3 has a reason (even matter must feel nothing at second order); m = 3 and not 4 has none but taste. It was built to cure one misfit at the Sun. It is a recipe, not a principle.

## Not done, and doubts

- **Biggest doubt: the discs are flat endless sheets** with a disc's numbers, and the algebraic law's ripple response is the simple local one at the midplane. The ratio 2 at the Sun could move by some tens of per cent, hardly to 1.25.
- S >= 0 for the extra part has no proof. The search used Gaussian shapes.
- The number of modes with windows rests on linear order, as in BLW5. W3's nonlinear count is not done.
- The mean-density table takes perfectly even matter around one point; real surroundings are lumpy.
- No disc was run in time; no ring was run by itself (the energy floor covers it).

## Checks

`pkw4.py` exit 0, 0 FAIL. MUTATE (weight's power 1 with e for 3): Q0 breaks, exit 1. MUTATE2 (steeper e): Q0 breaks, and the search then does find S below zero, -7e-4, so it can see a failure, exit 1. `PKW4.lean` 6 theorems, exit 0, no sorry, standard axioms; twin: all 3 altered statements fail and each is proved false, exit 1.
Expected beforehand: HEALTHY AT A PRICE 0.5, FAILS AT Q4 0.3. Files: `CANDIDATES.md` (7903c1b37b, alone), `DEPARTURES.md`, `pkw4.py`, `pkw4*.out`, `PKW4.lean`, `PKW4_MUTATE.lean`, `compile.sh`, `compile*.txt`.

Termination line: PKW4; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
