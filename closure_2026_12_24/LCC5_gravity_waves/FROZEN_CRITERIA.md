# LCC5 frozen criteria: do gravity waves move at the speed of light, from the relativistic action?

2026-12-24, on Carl's request to prove the gravity waves next, after [LCC4](../LCC4_small_ripples/RESULT.md). Committed alone with [LCC5_Statement.lean](LCC5_Statement.lean), before any proof. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0 and a0 > 0, so for both footings alike, never pooled. Cold dark energy, never a particle. No data are read.

## 1. The question

[RFM3](../../closure_2026_12_23/RFM3_relativistic_form_with_a_carried_state/RESULT.md)'s claim C5 says that gravity waves travel at the speed of light, the push's terms in the check. It was checked there by computer algebra for one wave shape along one direction. Here it is to be derived from the whole action in Lean, for waves of any shape in any universe of the theory, with every field varied at every place and time.

## 2. The targets, in words

H = a'/a. A gravity wave gam bends the shape of space alone, g_ij = a^2 (delta_ij + gam_ij), with trace 0 and divergence 0. "Allowed" means what it meant in LCC4: to first order in the height of the wave the action stays stationary under every change of every field, all ten parts of the metric among them, at any place and time.

| | statement |
|---|---|
| **W1** | the equation, from the action: on an expanding universe, alone or together with any density ripple the action allows, a wave of any shape is allowed if and only if gam'' + 3H gam' = lap gam / a^2. lam, the push, the clock and the charge do not stand in it. And such a wave changes nothing for density ripples |
| W2 | it is the wave equation of the metric itself (box gam = 0), the one light rays belong to |
| **W3** | never faster than light, in every universe of the theory and for every shape: where there is no wave within a distance R, there is none later within R less what light has covered |
| **W4** | exactly light's speed: a packet of any shape moves at speed 1 in still empty space and at no other; in a universe of Lambda alone and in one of cold matter alone it stands at every time where light has come, with nothing trailing behind |
| W5 | waves h(t) cos(q x) obey h'' + 3H h' + q^2 h/a^2 = 0; there is one for every wave number and every start, for some time before and after; and while the universe grows, h'^2 + q^2 h^2/a^2 never grows |

## 3. What counts

- **PROVED:** W1 to W5 as frozen, no `sorry`, only Lean's three standard axioms, everything (LCC1 to LCC4 too) compiled again from source at the end.
- **PART PROVED,** with the names of those that are missing. A statement found false is said to be false and is not quietly changed; a corrected one stands beside it under a new name.
- **Altered statements, each to be proved false in Lean:** (F1) W1 with lam in the wave's speed, speed^2 = 1 + lam; (F2) W1 with lam in the friction, 3(1 + lam) H; (F3) W1 with matter weighing on the wave, 4 pi G rho gam added on the left; (F4) W1 without the condition of divergence 0; (F5) W3 with half of light's reach.

## 4. Done before this page was committed

- The second change of the action was worked out by computer algebra for a wave of any shape. The clock's equation and the shift's got nothing, and lam cancelled once the equations of the expansion were used.
- [lcc5_known.py](lcc5_known.py) holds the frozen equations against known answers by other routes: Ricci's curvature for waves along one direction and in three dimensions, the metric's own operator, the packets, and direct integration of a wave in a universe of matter and Lambda. 17 of 17 pass ([output](lcc5_known.out)); with two wrong numbers put in, 8 of 17 fail ([output](lcc5_known_MUTATE.out)).
- In its first run one line failed: 2e-6 of the wave's height ahead of light, against a line of 1e-6. The line now runs three grids, and the part ahead of light falls from 8e-5 to 2e-6 to 2e-8, so it is the grid's error. No statement was changed for it.

This shows the statements to be likely true. It proves nothing.

## 5. What no word here says

- Not that the theory is right, and nothing about kappa, 5.41, the threshold, eps, K, q or 900 km/s.
- **Nothing new comes out.** These are the gravity waves of ordinary gravity. The lane can only show that the push, the clock, lam and the calm charge leave them as they are. Many other actions do not: GW170817 ruled out a class of them for this reason. That test is passed by the action, not predicted by it.
- **Small means infinitely small,** to first order in the wave's height. A wave meets the push and moving matter at higher order, and that is not computed here.
- **How waves are made is not touched,** nor their polarisations beyond the two that trace 0 and divergence 0 leave. Whether there are any other waves (RFM3's C6) is not proved; swirls of the metric are left out.
- **The universe is uniform** apart from ripples of first order. Waves through a galaxy, a cluster or past a black hole are not covered, nor is their bending by lenses.
- **Matter is dust** without random motion, and there is no radiation.
- The equation, its friction and its speed are textbook, and that a term lam theta^2 leaves the speed alone is known from khronometric gravity.

Expected, written now: W1 0.9, W2 0.95, W3 0.85, W4 0.9, W5 0.95.

Termination line: LCC5; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
