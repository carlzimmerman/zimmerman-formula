# LCC27 frozen criteria: a singular end that can be seen from far stops the even clock, in Lean

2027-01-01. Written before any Lean file of this lane. **Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.** Cold dark energy, never a particle. No data are read.

## The question

[LCC24](../LCC24_one_even_slice_at_a_singular_point/RESULT.md) bounds the far time at which the even clock meets a singular point that light can leave, but it leans on a named hypothesis (the clock's rate falls off as 1 - a/r with a <= 4M). Can that hypothesis go?

**Setting** (G = c = 1). A round body of any stuff, moving as it likes, energy density rho >= 0, around it empty space (Schwarzschild, mass M). One even slice (trace of its bending zero) with a smooth centre crosses the body's surface at the radius R_b > 2M at the time t_b; its far time is T. s is the length along the slice, R(s) its area radius, diag(-2k, k, k) its bending, C its pull outside as LCC24 defines it (`pullS`).

## Targets

| | statement |
|---|---|
| T1 | R' <= 1 all along the slice |
| T2 | C^2 <= 2 M R_b^3 |
| T3 | abs(T - t_b) <= sqrt(2 M R_b) / (1 - 2M/R_b)^(3/2) |
| T4 | if every slice has to cross the surface no later than t0 at a radius between R_0 and R_max, R_0 > 2M, then T <= T\* = t0 + sqrt(2 M R_max)/(1 - 2M/R_0)^(3/2); there is none with T > T\* |
| T5 | examples that meet every hypothesis: flat space; a ball of even density at the moment of rest; one with C not zero |
| T6 | altered statements proved false: without rho >= 0; without a smooth centre; with a smaller constant or a wrong power; if time allows, without R_b > 2M |

rho may jump at countably many places (R' stays continuous there). "Even outside" is LCC24's own `StaticEven` / `pullS` or is tied to it by a proof. Nothing may be asked of the momentum.

**Extras; no target fails for want of them:** thin shells (R' drops); the light ray written out; a slice given as a curve; a better bound if the momentum is held by the energy; values for the Sun and the Earth (a script, not Lean); light going out around the body.

## What counts

- **PROVED:** the statement above, about objects written out in the file, with no hypothesis that the words do not name, and with examples that meet them all. Axioms: propext, Classical.choice, Quot.sound only.
- **REPAIRED:** a statement or a step as given is wrong; the fault is named with a counterexample and the mended statement is proved.
- **WEAKENED:** proved only for fewer slices, with one more hypothesis or a larger number. Named as such.
- **REFUTED:** a counterexample and no repair. It counts as much as a proof.
- A target without a proof is reported as not proved. Every change after this page goes to DEPARTURES.md.

**Not blind.** The proof was given on paper with the question, and its author tried T2 and T3 on 400 random slices. By hand, before this page, I went through its steps and found no fault. I also expect two things: the constants in T2 and T3 cannot be made smaller as long as nothing is asked of the momentum; and with the momentum held by the energy, abs(C) <= M R_b.

**Odds of PROVED as stated:** T1 0.99, T2 0.97, T3 0.97, T4 0.97, T5 0.93, T6 0.90 (its last part 0.6). Extras: shells 0.9, light ray 0.8, curve 0.85, momentum 0.75, light going out 0.2.

## What a full pass does not mean

It is mathematics about round bodies with empty space around them. It does not show that nature makes such ends, that the even clock is nature's, that the theory is complete, or that a next slice exists. It closes none of the failures on record.

Termination line: LCC27; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
