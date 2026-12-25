# RSG1 frozen criteria: do the ripples around a galaxy stop growing once they are large?

2026-12-25, on Carl's request. Committed alone, before any program of this lane. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED. Footings canonical (a0 = 9.3603e-11 m/s^2) and alt (1.1312e-10), never pooled. Cold dark energy, never a particle. No data are read.

## 1. Why

[EWG1](../../closure_2026_12_24/EWG1_extra_wave_around_a_galaxy/RESULT.md): in the relativistic action on record ([RFM3](../../closure_2026_12_23/RFM3_relativistic_form_with_a_carried_state/FROZEN_CRITERIA.md)) a small ripple of push and clock grows round every galaxy at rest. It says nothing about large ripples. If they stopped at some small size, a galaxy could live with them.

**Not blind.** I worked the equations below out by hand before writing this page, and the argument of section 3 too. The second program (section 5) is written by someone who does not see this page.

## 2. The equations of large ripples

At lam = 0.001 a 10 kpc ripple moves 4e5 times faster than light can answer. So when the clock's rate N is changed by its whole self, the slices are still tilted by 1e-5 or less, the metric answers with a part lam of the ripple, and matter has no time to move. What is left of the action, with nothing assumed small in N or in the slope of y:

    T = clock's reading against place, N = dT/dt, theta = lap T, F the push's function (dF/ds = P), rho the calm charge
    S = Int N [ F(|grad y|) - rho y - lam theta^2/(16 pi G) ]
    div(N P) + rho N = 0,    d theta/dt = lap N,    div( N P dy/dt + (lam/8 pi G) N^2 grad theta ) = 0

For a ripple that runs in one direction z, at any angle to the flux, in a stretch short against the galaxy, with s = dy/dz and P_z its flux: N P_z = Q, the same everywhere, and

    ds/dt = -(lam/(8 pi G Q)) d/dz( N^2 d theta/dz ),    d theta/dt = d^2 N/dz^2

**Claim A, to be checked by computer algebra** against the exact action of a clock in flat space-time (tilt kept), and in numbers: the sizes of all that is left out, at the end of every run.

## 3. A quantity that can only rise

**Claim B.** For these ripples, on a ring of any length: Int s and Int theta stay, Int(F - lam theta^2/(16 pi G)) stays, and

    d/dt Int theta s = Int [ -(dN/dz)(ds/dz) + (lam/(8 pi G Q)) N^2 (d theta/dz)^2 ] >= 0

because N = Q/P_z(s) falls when s rises. It is zero only at rest. So no ripple can ring or stand still at any size: a motion that comes back would need this quantity to come back. On a grid of n cells, with N^2 between two cells taken as the product of theirs, all four statements hold exactly, s and theta are bounded, and the quantity (counted from its mean) rises at least like an exponential. Then **a start with a positive value cannot last for ever: the equations must break in a finite time.** Checked: the algebra by computer; each statement in every run; the bound on the time against the runs.

## 4. Runs

**R1, smooth starts,** many digits, so that rounding does not feed short ripples. Pulls 0.3, 1 and 10 a0; 0, 45 and 80 degrees to the flux; start s = s0 (1 + 0.01 cos kz) with theta that of the growing small ripple; 8, 16 and 24 cells to a wave. Printed: time from the start to the end in growth times of the small ripple, and in days for 10 kpc on both footings; the largest and smallest N, s and tilt on the way; what ends the run.

**R2, rough starts,** ordinary digits: 200 random starts of size 1e-3 on 8, 16 and 32 cells, at 0.3 and 1 a0, 0 and 45 degrees. Counted: how many last 100 growth times of the longest ripple.

**R3, a whole round galaxy,** 1e10 and 1e11 Msun, both footings: the round equations with the calm charge in place, the resting galaxy of EWG1, out to where the pull is 0.08 a0. Start: the slowest growing ripple at 1 per cent, both signs.

**What ends a run:** (i) N passes 1e4 and the time to the end shrinks as it rises (N runs to infinity); (ii) s reaches 0 along the flux, the push lets go, and no N satisfies the equations of that cell any more; (iii) the run reaches 100 growth times. Only (iii) counts as going on.

**Known answers,** each must come out, else no word: (a) small ripples of the program grow at EWG1's rates: formula within 2 per cent at 24 cells at 0, 45 and 80 degrees, and 1.35 / 1.34 years for the slowest of 1e11 Msun within 5 per cent; (b) the three kept quantities stay to 1e-6 until N passes 100; (c) time to the end at 16 and 24 cells within 5 per cent; (d) the integrator with half the step gives the same end to 1 per cent.

**Control, must be able to say "they do not grow":** the same program with lam = -0.001. There small ripples ring. All R1 starts must then last 100 times 1/omega and stay under three times their first size.

## 5. A second way

One agent on Opus gets the action, EWG1's public rates, and the question, and not sections 2 to 4 or my expectation. Agreement is asked on: do they stop; the time to the end for the start of R1 at 0.3 a0, 0 and 45 degrees, within 10 per cent; what ends it. If we disagree, the reason is found before any word is given.

## 6. Words, on each footing, at lam = 0.001

- **THEY STOP:** the smooth and the rough starts last 100 growth times at a bounded size.
- **THEY DO NOT STOP:** claims A and B hold, every R1 and R3 run ends by (i) or (ii), and no rough start lasts.
- **SOME STOP:** anything between, with the list.
- **CANNOT TELL:** a known answer, the control or the agreement is missed.

**What a bad word means.** The action on record then has no future for a galaxy at rest that is touched: the ripple does not turn into something harmless. The static law and its Lean proofs stay. The record already says "at rest only; the action is not stable"; no word of it changes by this lane. **What a good word means:** galaxies on this action would carry a standing noise of push and clock, whose size would have to be held against what is seen.

**Not covered either way:** lam = 0 and lam so small that the density terms count; ripples that run in many directions at once; what an action with one more term (CCT1) does; form B, whose action is another one.

**Expected, written now:** THEY DO NOT STOP on both footings (0.9). Along the flux the push lets go where the clock runs fastest; at an angle N runs to infinity.

Termination line: RSG1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
