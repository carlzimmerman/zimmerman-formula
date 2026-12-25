# LOV1 result: do discs that turn faster also have faster companions? CANNOT TELL, both footings, FRAGILE

2026-12-25. TEST lane. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt, never pooled. Cold dark energy, never a particle. Rules committed alone first (65dfd63d46); programs, forecasts, checks and notes before the reading (ecf3b19cfa); one reading.

**In plain words.** Take lone discs of the same ordinary mass. Some turn a little faster than the law says. If a halo does that, the same halo must also hurry their companions 30 to 300 kpc out. If only ordinary matter pulls, the extra speed is mostly measuring error and the companions should hardly notice. The sky lies between the two answers and refuses neither.

| | canonical | alt |
|---|---|---|
| **slope b**, companions' log speed on the disc's leftover log speed | **+0.30 +- 0.21** | **+0.31 +- 0.20** |
| ordinary halos, four simulated boxes | +0.65 +- 0.17, missed by 1.3 | +0.64 +- 0.17, missed by 1.3 |
| the law on ordinary matter alone | +0.15 +- 0.10, missed by 0.6 | +0.15 +- 0.10, missed by 0.7 |
| **word** | **CANNOT TELL, FRAGILE** | **CANNOT TELL, FRAGILE** |
| **second program, blind: b** | **+0.48 +- 0.30** | **+0.43 +- 0.29** |
| its halos / its law | +0.53 +- 0.19 / +0.17 +- 0.11, missed by 0.2 / 1.0 | +0.53 +- 0.19 / +0.16 +- 0.11, missed by 0.3 / 0.9 |
| **its word** | **CANNOT TELL, FRAGILE** | **CANNOT TELL, FRAGILE** |

4,213 companions round 2,724 hosts (second program 4,143 round 2,682). The law's forecast is not zero because errors in star and gas mass move the disc's forecast and its companions' forecast together.

## Rows
- 20 counted rows, b from -0.05 to +0.60. **Two change the word on canonical, one on alt, all to THE DISC DOES NOT KNOW IT:** companions farther than 5 arcmin (-0.05 +- 0.28, both footings) and line width at half height (+0.11 +- 0.20, canonical; alt stays at +0.10 +- 0.22 by a hair). No row leans to halos against the law.
- Halos are missed by 1 to 2 errors on the low side in most rows. The rows share data, so this is one lean, not many.

- **The second program's one tipping row goes the other way:** companions 30 to 200 kpc out, +1.18 +- 0.37 / +1.16 +- 0.35, THE DISC KNOWS ITS HALO. Ours reads +0.59 +- 0.29 / +0.60 +- 0.25 there, CANNOT TELL. Its rows for far companions (+0.21 +- 0.39 beyond 5 arcmin) and half height (+0.45 +- 0.30) stay CANNOT TELL.
- **So the two programs share the word and not the lean:** ours tips towards the law, the second towards halos. Neither tip may be quoted alone. With RFS1's leftover speeds in its own reading the second program gives +0.36 +- 0.20, so most of the difference is how each weighs a disc's error.

## After the fact, no vote
- **Is the link faked by companions' gas in the radio beam?** This is the second writer's strongest doubt: their link sits at 3 to 4 arcmin (+1.57 +- 0.46) and is gone beyond 5. Gas of a companion at the beam's edge would widen the disc's line, the more the faster it moves. We looked for the widening itself. Neighbours within 1.5 arcmin make the line *narrower*, by 0.008 +- 0.004 dex at a fifth of the peak and 0.022 +- 0.004 at half height; at 3 to 5 arcmin there is nothing (+0.002 +- 0.002). By a rough estimate (`lov1_after_fake.py`) that leaves room for a false b of about +0.05 +- 0.08 in all. So the beam does not make a strong link, but a small part of b could be its work.
- Half height and far companions together: b -0.14 +- 0.30 (4 arcmin), -0.29 +- 0.37 (5 arcmin). Picked after seeing the rows; not evidence.

## Doubts
1. **The test was weaker than its rules page said.** The page claimed 2.9 errors between the worlds. It had left out the forecasts' own errors; with them it is 1.9. This was written down before the reading (`NOTES_BEFORE_READING.md`).
2. **Halos that differ less from disc to disc would slip through.** Real discs of one mass scatter by 0.048 dex in all. In the boxes, halos and the errors of star and gas mass together already use up 0.039 to 0.043 of that, so little is left for tilt, line noise and turbulence. If those need more, the halos' forecast comes down towards the law's. The second writer met the same wall: 15 to 47 per cent of simulated hosts scatter more than a real one, and with them shrunk the halos' forecast moves from 0.53 to 0.63.
3. **The boxes stand in for the sky.** TNG and EAGLE give the peak of the curve and no gas; Simba the speed at 30 kpc. In the law world the strangers still fall in as in ordinary simulations.
4. **A theory whose cold dark energy differs from galaxy to galaxy** could show a link as well. It gave no forecast and gets no word.

5. **The second program had even less power,** about 1 error between the worlds, since it gives discs of low mass larger errors.
6. **The smallest hosts pull the other way** in the second program: -2.4 +- 1.0 from 256 companions below 10^9.6 suns, against +0.58 +- 0.22 above. Seen after the reading; no cause known.

## What would settle it
More hosts alone will not. With four times as many the reading's error falls to 0.10, but the halos' forecast stays at +- 0.17. It comes mostly from how well star masses are known and from how the boxes differ. Star masses good to 0.05 dex, or boxes read with real hydrogen lines, must come first.

## Looked at on the way, so that nobody starts it again
Close pairs of equal galaxies, where halos simply add and the law does not: already done here. Speeds in CFG30 (does not discriminate), light in SUP1 and SUP2 (1.13 +- 0.13 of the sum: pairs add up).

Files: `FROZEN_CRITERIA.md`, `NOTES_BEFORE_READING.md`, `lov1_lib.py`, `lov1_discs.py`, `lov1_sky.py` with `sky/` (made-up skies), `lov1.py` (checks, word, rows), `lov1_after.py`, `lov1_after_fake.py`, `second_program/` (its page: `PAGE.md`). Large files in `_external_data/lov1/`, not committed.

LOV1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
