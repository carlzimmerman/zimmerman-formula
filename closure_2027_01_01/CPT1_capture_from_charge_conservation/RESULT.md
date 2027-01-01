# CPT1 result: capture follows from the action, and it pays. CAPTURE DERIVED, AND IT PAYS

1 January 2027. [Page](FROZEN_CRITERIA.md) 8f71478973, committed alone before any program. [Program](cpt1.py), [output](cpt1.out), [Lean](CPT1.lean) ([build](build.out)), [departures](DEPARTURES.md). **Information only; adopts nothing; moves no gate word.** kappa = 1/2, 5.41 and L\* are FITTED. Footings never pooled. Cold dark energy, never a particle. One program, not blind: I knew MTL1's numbers and words.

**In plain words.** MTL1 took a rule for how much cold charge each body holds: 5.41 times all the ordinary matter that ever fell in. The metals of the small satellites pay for it. Until now the rule was written down, not derived. Here it comes out of the action on record in three steps, with one condition that can be checked and that holds with a wide margin:

1. **Charge stays with its bits.** In the action each bit's charge is a constant on its path. Charge leaves a body only if bits leave it.
2. **Below the threshold the cold field falls like gas.** Loose cold field feels its own push only where its pull passes the threshold (0.074 a0, times H(z)/H0). Below that it feels gravity alone, as pressureless gas does. So from the same start the two fall together, and every patch keeps the cosmic ratio.
3. **Pressure only keeps gas out.** So a body holds 5.41 times the ordinary matter of the patch it grew from, **at least** 5.41 times what got in. The metals count a least amount of what got in, so they give a least amount of cold charge.

**The condition.** Is the loose field still below the threshold when a satellite's patch turns round? At most 0.006 of the threshold on alt and 0.007 on canonical. The largest case is Fornax, whose 1.6e9 Msun patch turns round at redshift 5.4. Every satellite is two or three powers of ten below.

**Keeping it.** Gas blown out takes at most 16 per cent of a body's mass. Bits at rest cannot be unbound by that, and circular orbits only by a loss of a half or more (both proved in Lean). In the harshest case taken, with every bit orbiting and the loss sudden, 95 to 96 per cent stays. The grade does not move: G +0.086, 3 far off, THE WEIGHT COMES OUT, the same as MTL1's main row.

## The vote (alt)

| part | needed | found | |
|---|---|---|---|
| D1 to D3 | DERIVED, Lean clean | 8 theorems, no `sorry`, the three standard axioms | yes |
| T1, loose pull over the threshold at turnaround, 26 satellites, MTL1's patch | below 1 on both footings | largest 0.0057 alt, 0.0068 canonical (Fornax); smallest 0.0004 | yes |
| T2, SSP1's grade, worst-case kept share (isothermal) | THE WEIGHT COMES OUT, G within 0.02 of +0.078 | G +0.086 (1.22), 3 far off, THE WEIGHT COMES OUT | yes |

**Word: CAPTURE DERIVED, AND IT PAYS.** Not FRAGILE. At 10 times the need T1 is at most 0.0078. With a Hernquist sphere in place of the isothermal one T2 gives the same G (+0.086, 3 far off). The page expected this word at 0.75 and FRAGILE at 0.25.

## How each step stands

| step | status | what carries it |
|---|---|---|
| D1 charge per bit | **DERIVED** | the streams part of the action: m multiplies the path's terms, and no equation changes it |
| D2 same path | **DERIVED**, given the start | below the threshold E = 0, so y_0 = 0 and loose bits feel g alone (K2 by numbers). In Lean: the same Lipschitz equation with the same start gives the same path (`same_path`); one flow keeps proportional measures proportional in every region (`same_flow_ratio`, `same_flow_region`). The start is the record's cosmology: a nearly even mixture in the ratio of 5.41, good to about 1e-3 at decoupling. The baryons' lag and drift after decoupling enter in D3. |
| D3 where they part | **DERIVED**, with one input from the gas's own physics | `patch_bound` in Lean. As the page says, the one input is the sign: no force on gas outside the body pulls it in harder than gravity. Pressure pushes out, drift gives gas extra energy, and cooling acts only on gas already bound. K3 checks a run of shells: with a pressure on the gas, every cold patch holds at least 5.4100 times the gas inside it. |
| D4 threshold | **checked** (T1) | holds for every body of MTL1 and FLS1, the Milky Way and lone galaxies by two powers of ten. It comes nearest in heavy clusters: 0.34 alt, 0.41 canonical at turnaround. LPT1's late crossing, inside a cluster already formed, is a different matter. |
| D5 keeping it | **DERIVED** for bits at rest and circular orbits (Lean); worst case by numbers | `rest_stays_bound`, `circular_unbound_iff`, `largest_loss`, `record_share` (the largest share is below 0.157, under a half) |

Why turnaround is enough: before it, the pull at the patch's edge is lower than at turnaround. A smaller lump that turns round earlier has a ratio that scales as its mass^(1/3) x (1 + z)^(1/2) (pull ∝ m^(1/3)(1+z)^2, threshold ∝ (1+z)^(3/2) in the matter era). So smaller and earlier lumps lie further below, not nearer.

## Shown, no vote

- **Canonical:** T1 below 1 everywhere (at most 0.0068). T2 TOO LIGHT, G +0.117, 4 far off, the same as with no loss at all. As in MTL1, no amount helps canonical.
- **FLS1's 31:** T1 at most 0.0057 (alt). T2 with the worst case gives 1.26 (G +0.099), 5 far off, does not carry, the same as MTL1 with nothing lost.
- **Crater 2 and Antlia 2:** capture gives them at least 412 and 194 (worst case); their stars ask for 7 and 29. D5 says gas blown out cannot take charge away. Only tides could ([WSM1](../WSM1_the_two_wide_satellites_in_motion/)).
- **Milky Way:** T1 0.028 to 0.043; a share lost of 0.04 to 0.10, with 97 to 99 per cent kept. Capture gives at least 7.2 to 15.1 (MTL1); 11.9 to 23.2 is allowed.
- **Cluster like X-COP's, 1e15 Msun:** T1 0.34 (alt), 0.41 (canonical) at turnaround, below 1. Capture gives 5.41 with nothing lost; 5.1 (4.2 to 7.9) is measured.
- **Gas-rich ultra-diffuse galaxies:** T1 0.016. Capture gives at least 5.41, they measure 2.1 (1.1 to 3.6). **Broken.** Capture says gas loss cannot explain a shortfall; only tides, or tilts that are wrong ([DFE1](../../closure_2026_12_25/DFE1_do_diffuse_galaxies_lie_on_the_line/RESULT.md)), could.

## Checks

- K1: the top hat turns round at 5.5517 times the background, at 0.5000 of the collapse time.
- K2: y_0's source is exactly zero below the threshold and 1.71 above.
- K3: cold and gas shells with one pull stay together to 4.7e-11. With a pressure the ratio never falls below 5.41.
- K4: a circular orbit is unbound exactly at a loss of a half; a bit at rest is never unbound.
- K5: kept share 1 gives back MTL1's main row.
- Sabotages: S1 (threshold zero) gives CAPTURE NOT DERIVED, as it must. S2 (share lost 0.9) gives TOO LIGHT, as it must, but only just (G +0.103 against a line of 0.10). **T2 tests little:** the metals' amounts are so far above the need that only a loss near 90 per cent shows (departure 2).
- One check failed in the first run because of a fault in my program (shells at the same radius were counted in an arbitrary order). It was mended and everything run again. Every other number came back digit for digit (departure 1).

## What it means, and what it does not

- **The amount per body now has a derivation at rest, with no new number:** each body holds the cosmic ratio times the ordinary matter of its patch. That is a lower bound of 5.41 times what got in, and the metals count what got in. What makes bodies differ is only what each lost: clusters nothing, large galaxies about two thirds, small satellites 83 to 99.8 per cent.
- **5.41 is not derived.** Capture carries the cosmic ratio into each body, whatever that ratio is. Its value stays FITTED to the microwave background, like kappa.
- **Gas that never got in is not counted.** So for lone galaxies and the Milky Way this gives a least amount. That they hold 14 to 23 still has to be shown by counting gas kept outside.
- **The gas-rich ultra-diffuse galaxies break it,** and now more firmly: no history of the gas can lower their charge. Tides, or wrong tilts, are what is left.
- **Nothing here is about motion:** satellites in orbit, tides, galaxies in clusters. Capture says how much charge a body starts with, not what happens to it later.
- **No win over ordinary halos.** Cold matter of the usual kind is captured the same way, for the same reason (it feels gravity alone), and the same metals pay for it. The candidate only now reaches what ordinary halos had.
- Adopting the rule, with this derivation, is Carl's.

CPT1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
