# TRN1B: can calm charge turn, and can a galaxy's gas turn it? The blind second way

2026-12-26. Rules: `RULES_B.md`, seal: `SEAL.json` (07:48, before the final numbers). The first way's folder and commit were not opened. Information only; adopts nothing; moves no gate word. kappa = 1/2 and 5.41 are FITTED. Canonical / alt are never averaged. No measured speeds were read. No win for the law or for halos.

## The words

| footing | word | slope at the last ring, all together (asked for: -0.045; line for "enough" -0.030, for "a part" -0.011) |
|---|---|---|
| canonical | **IT CAN TURN, BUT NOTHING KNOWN TURNS IT ENOUGH: TOO WEAK** | **-0.0027** (gas drives alone -0.0003) |
| alt | **IT CAN TURN, BUT NOTHING KNOWN TURNS IT ENOUGH: TOO WEAK** | **-0.0029** (gas drives alone -0.0003) |

**Not fragile by the rules' letter: none of the ten rows, one change at a time, turns the word** (largest: twice the usual spin, -0.0077 / -0.0084). Two changes at once can make it A PART, and four at once ENOUGH (below).

**Why, in one line:** at the last ring the gas has 3 to 8 per cent of the calm charge's mass. If it gives half of its turning, the charge gets b of 0.015 (gas-poor) to 0.039 / 0.035 (gas-rich), where 0.15 to 0.35 is asked, and the speed lost goes with b squared.

## Q1. Does the action let it turn? Yes (`q1_kept.py`)
- **Kept, exactly, in any metric.** A stream's equation is that of a charge in a potential psi n_m, psi = f y + kap. So the sum of pi_m = p_m + m psi n_m round a loop of bits of one stream does not change. On a slice of the clock n_m has no part along the loop, so there it is the sum of p_m alone: **the push drops out. It can neither make nor stop a whirl.** The reason is that n_m is the slope of a clock. Test in an uneven, changing metric: -0.4446918442 before and after. Planted wrong push (not the slope of a clock): the sum of p moved by 5 per cent, as it must.
- **One leak:** warmth that is uneven along the loop. Formula and test agree (2.04e-5 each). In a galaxy it gives b of about 1e-5.
- **Each bit** keeps its own L in a field that is even round the axis, with push and with dragging of frames (test: 1e-10).
- **Touches** keep charge, energy with warmth, momentum, and L about any axis (both bits are at one place). They take away motion of one bit against the other, and nothing else. Charge that turns all together has none, so turning is not damped. Breakings change no motion.
- **From a smooth young universe:** each stream starts without whirl and keeps none. A halo can still end up turning. The neighbours' tides give an uneven lump a turning as a whole, the streams cross, and touches melt many streams into one, whose mean motion does whirl. The programs put that turning in by the usual spin; they do not derive it.
- **Shape.** Cold settled charge needs (v.grad) v = pull + push, and both are slopes. So **the turning rate cannot depend on height**: it is one number on each upright cylinder, Om(R), free in R. In the flat run charge 0.3 to 1 radius up turns 1.2 to 1.5 times as fast as near the plane at the last ring (1.15 to 1.41 at twice the spin): near one, not one, because it is not quite cold there.

## Q2. What halos hand it (`flat_b.c` leads, `spin_b.c` checks)
Spin is put in shell by shell from J = sqrt(2) lam M V R of the growing halo, and measured again inside R200 at the end: 0.028 to 0.032 for 0.035 put in, 0.059 to 0.064 for 0.07.

| disc, footing | last ring | b at usual spin | speed lost, run / round formula | b at twice | speed lost, run / formula |
|---|---|---|---|---|---|
| 3e9, canonical | 9.7 kpc | 0.034 | -0.0004 / -0.0004 dex | 0.066 | -0.0030 / -0.0016 |
| 3e9, alt | 9.7 | 0.030 | -0.0011 / -0.0004 | 0.090 | -0.0047 / -0.0033 |
| 3e10, canonical | 31.1 | 0.055 | -0.0013 / -0.0011 | 0.094 | -0.0040 / -0.0033 |
| 3e10, alt | 31.1 | 0.047 | 0.0000 / -0.0009 | 0.109 | -0.0058 / -0.0049 |

- No spin: b between -0.003 and +0.007 at the last ring (that is the noise), and speeds within 0.5 per cent of the law's. The speeds lost are known to about 0.001 dex. At twice the spin the runs lose 1.2 to 1.9 times what the round formula says; the flat-field row allows for more than that.
- The second program (round pull and push) gives more: 0.105 / 0.118 as shell mean and 0.083 / 0.092 near the plane for 3e10, 0.108 / 0.104 and 0.075 / 0.074 for 3e9; twice the spin 0.23 / 0.24 and 0.17, with -0.011 / -0.013 dex lost.
- By hand (what falls in first ends inside and keeps its own turning): 0.12 to 0.16. The runs give less: bits with little turning sink first, and touches pass turning outward. Two to four last rings out b is 0.12 to 0.20.
- So **b is about 0.03 to 0.10 at the usual spin and it costs 0.000 to 0.001 dex in the flat runs, at most about 0.007 by the round formula at the largest b**. It is more where the last ring lies farther out.
- **The answer hangs on how the sideways pushes are spread.** With every push of one length, as in the theory's own program, the settled charge turns the wrong way (b = -0.12 at the last ring, `spin_b_2.out`): the bits pushed against the spin have the least motion and sink first. The flat program does the same (-0.095). In both cases the size is about a tenth, only the sign is lost.

## Q3. Is there a speed of sound? No (`ripples.py`)
Small ripples of the slow equations, with h = push/a0 and c = cos(angle between wave and push):

    w^2 = 4 pi G rho_c (1/m - 1),   m = c^2/(1+h)^2 + (1 - c^2)/(1+h)

from 4 pi G rho_c h (across the push) to 4 pi G rho_c (2h + h^2) (along it). A solve of the whole push law with a planted bump gives the formula to 1e-5, for 7 waves at 3 strengths. **The wave's length is not in it.** So no speed divides gas that drags from gas that does not. A clump feels the usual friction, 4 pi G^2 M^2 rho lnLam/V^2, stronger for slower gas, down to V about (ripple rate) x (clump size), 1 to 5 km/s here; below that it fades. The ripples do set one thing: the reach in lnLam, V over the lowest rate. A steady pattern is felt if it shakes the charge at a rate inside the band. In the round part of the halo the band is 0.45 to 0.66 of V/R; close to the disc, where the charge is denser, it is 0.7 to 3.

## Q4. Drives (`drives.py`; 25 model discs a footing, 1e9 to 1e11 Msun, gas/stars 0.1 to 10; 10 billion years)
b at the last ring, mean of five masses, before the brake; then the slope after it. Canonical / alt.

| drive | b, gas-poor (0.1) | b, gas-rich (10) | slope |
|---|---|---|---|
| gravity of clumps, 5e6 Msun | 0.021 / 0.019 (after the brake 0.008 / 0.007) | 0.017 / 0.015 (0.014 / 0.013) | -0.0001 / -0.0001 |
| gravity of arms | 0.002 / 0.001 | up to the brake (0.010 / 0.009) | -0.0001 / -0.0001 |
| lopsided gas | 0.001 / 0.001 | 0.011 / 0.012 | -0.0001 / 0.0000 |
| bubbles and blow-outs | 0.004 / 0.004 | 0.003 / 0.003 | 0.0000 |
| lumps in falling gas | 0.001 / 0.001 | 0.002 / 0.002 | 0.0000 |
| contact force at the published limit | 0.0005 / 0.0005 | 0.0004 / 0.0004 | 0.0000 |
| dragging of frames; uneven warmth | 1e-7 to 1e-6; 3e-5 | the same; 1e-5 | 0.0000 |
| bar and inner arms | too fast for the charge out there | the same (taken as nil, not computed) | 0.0000 |
| **gas drives together, gas keeps half** | 0.011 / 0.009 | 0.031 / 0.030 | **-0.0003 / -0.0003** |
| brake filled to the brim | 0.015 / 0.013 | 0.039 / 0.035 | -0.0004 / -0.0004 |
| inherited, usual spin, same for all | 0.027 / 0.019 | 0.070 / 0.070 | -0.0013 / -0.0014 |
| **all together** | | | **-0.0027 / -0.0029** |

- **Contact:** the largest sigma/m allowed at the gas's speed, over all powers of speed, is 5.6e-3 cm^2/g at 100 km/s (Dvorkin and others 2014, 1311.2937, table I). Clumps act like 0.28 cm^2/g, fifty times that. Satellites allow ten times less for a fixed cross-section (1904.10000).
- **Light discs, 1e9 Msun, are dragged best** (b up to 0.05 to 0.07 before the brake), the gas-poor ones among them most of all: before the brake, clumps alone have the wrong run with gas share.

## Rows, slope of all together
| one change at a time (these vote) | canonical | alt |
|---|---|---|
| clumps ten times heavier | -0.0029 | -0.0031 |
| gas at the edge replaced four times | -0.0058 | -0.0039 |
| gas gives all its turning | -0.0037 | -0.0038 |
| twice the usual spin | -0.0077 | -0.0084 |
| only charge within a quarter radius of the plane has to turn | -0.0042 | -0.0043 |
| arms slow enough for the ripples to answer | -0.0031 | -0.0032 |
| last ring at 1.3 gas sizes | -0.0042 | -0.0052 |
| flat field in place of the round formula | -0.0073 | -0.0077 |
| no inherited part | -0.0003 | -0.0003 |
| inherited spin in step with the disc's own | -0.0038 | -0.0041 |

| several at once (no vote) | canonical | alt |
|---|---|---|
| heavier clumps + gas replaced | -0.013 A PART | -0.011 A PART |
| slow arms + gas replaced | -0.013 A PART | -0.014 A PART |
| gas replaced + twice the spin | -0.012 A PART | -0.010 TOO WEAK |
| heavier clumps + gas replaced + only a quarter radius | -0.031 ENOUGH | -0.026 A PART |
| the same, and the gas gives all | -0.066 ENOUGH | -0.045 ENOUGH |
| inherited by hand count, nothing passed outward, + gas drives (`after3.py`) | -0.008 | -0.010, close to the line |

**What it would take** (`after.py`): with drives of any strength the gas at the edge must give ALL its turning 3.3 / 3.4 times over for -0.030, or 1.7 times for -0.011, inherited part included. Gas that gives half away every 2.5 billion years drifts inward at 1.5, 5 and 15 km/s in gas-rich discs of 1e9, 1e10 and 1e11 Msun. Radial flows measured in 54 spirals are a few km/s either way, with 0.1 Msun a year in the outskirts (Di Teodoro and Peek 2021, 2110.01618, abstract). So the refill rows are hard to have in heavy discs and not excluded in light ones.

## Checks of my own formulas
Planted or known answers: Q1 above; ripples 21 of 21; friction grows by ln 3 as it must; round body in the flat solver, speeds within 0.5 per cent of the law, two grids agree; a planted slope of -0.045 is read as -0.0450; no spin gives no b; total L kept to 1e-6 (round program), and twice the spin gives 2.0 times the L (flat program); planted b of 0.2 in `spin_b` read as 0.24 at the start by hand, 0.30 at the last ring and 0.07 to 0.14 further in a billion years later (it passes turning outward too fast: a fault of that program). The task's own b of 0.15 to 0.35 gives -0.032 / -0.035 in my discs, not -0.045, so my discs are a little less touchy.

## Slips
1. `flat.py` did not settle at first (step too long); caught by the known answer.
2. Sideways pushes of one length made the charge turn backward; changed before the seal (see Q2).
3. The rules said arms that turn with the gas cannot be answered by ripples. True far from the plane; near the plane of heavy discs the band reaches 2 V/R and they are. There the arms' formula runs away (b of 2 in one disc). The brake caps it, so the word does not move; read "arms, gas-rich" as "up to the brake". Where the brake is loosened (gas replaced), part of canonical's lead over alt comes from this fault.
4. `after.py` first doubled the inherited part in one column; mended. It has no vote.
5. For a few minutes five of my processes ran at once, not four; one was held back.
6. **The seal is not clean for one case.** `RULES_B.md` says no size of a final run had been seen. That is wrong: the round program's runs for 3e10, canonical, usual spin and no spin, had been seen (b 0.105 and -0.010) seven minutes before. Q1 and Q3 had been run too, as the seal says. The flat runs that lead were started before the seal and first seen after it.
7. `drives.py` ran on an `inherited.json` made by a short script with the rule of `inherit.py`, which was still waiting for runs; `inherit.py` later wrote the same file, byte for byte. All `after*.py` were written after the numbers and have no vote.
8. Not done, for time: the flat program with slower growth, other random numbers and twice the bits. Slower growth was run in the round program only.
9. The flat-field row lets the turning reach all heights and far out. The runs lose less than half of that and stand near the round formula, so that row is on the kind side.

## Doubts
- The inherited b is known to a factor of about 3 (0.03 to 0.05 in the flat program, 0.08 to 0.12 in the round one, 0.12 to 0.16 by hand). None of these changes the word, but alt comes near the line by hand count. With a third of the bits the round program gives the same (0.100 for 0.105); slower growth gives 0.118. Whether the flat program changes with more bits was not tested.
- Clump mass, share of gas in clumps and arm strength are round numbers. The brake does not know them: with the gas of today it holds b at 0.04 or less whatever they are.
- One gas layout for all, today's gas for 10 billion years. Gas that was once blown out or used up could have given turning too; that is the refill row.
- Turning given near the plane must spread over the whole cylinder to be steady (Q1). How fast, and whether a turning sheet could float on charge at rest for long, was not run.
- Limits on contact are for a heavy cold part that scatters on protons; a force of another kind is not covered.
