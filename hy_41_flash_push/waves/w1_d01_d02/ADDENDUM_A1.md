# W1 / D01+D02 addendum A1: the frame in which the leaf label is defined

**Written 2026-12-30, after `FROZEN_CRITERIA.md` (sha256 fa89dcc1…) and after the setup /
known-answer checks only; before any graded case number was computed in this folder.**
It fixes a *definition*, not a threshold; no pass condition, mass, profile or tolerance of
the frozen page changes. Its own sha256 is recorded in the run JSON.

**Information only; adopts nothing; moves no gate word.** κ = ½, 5.41 and L\* FITTED;
footings never pooled.

## Why an addendum is needed

The frozen page defines the label on "a static potential". That is exact for a radial
encounter (C1, C2), where the pair frame is inertial up to the slow inward acceleration.
It is **not** exact for a satellite or a galaxy on an orbit (C3, C4): a bit of the satellite
carries the satellite's centre-of-mass velocity, which in the pair frame is hundreds of km/s
and would put every bit above the saddle even when the satellite is plainly a bound object.
The classical statement of the same criterion is the **Hill / Jacobi** one: in the frame
rotating with the orbit the effective potential is static and the Jacobi energy is conserved
exactly (the Coriolis force does no work). The label is then defined, and conserved, in that
frame.

## What is fixed here

1. **The effective potential of a pair in the rotating frame** at orbital frequency `Ω`:

       Phi_J(x) = Phi(x) - (1/2) Omega^2 R_perp^2 ,   R_perp^2 = y^2 + (x - x_cm)^2

   (orbit in the z = 0 plane, line of centres along x, `x_cm` the pair's barycentre). The
   Hessian in this frame is `H_J = H_Phi - diag(Ω², Ω², 0)`; the L1 neck saddle is the
   index-1 critical point of `Phi_J`, and the Hill radius is its distance from the satellite.
2. **The label** is the connected component of `{Phi_J < E_J}` containing the bit, with
   `E_J = ½|v_rel|² + Phi_J(x)` and `v_rel` the bit's velocity **in the rotating frame**.
   It is conserved along the flow between Morse bifurcations of `Phi_J`.
3. **The satellite test** is `½ u0² + Phi_J(sat centre) < Phi_J(L1)` where `u0` is the
   record's own internal velocity scale of the satellite (`SDR1`'s `u0 = 1.1 √(G Ms a0s)`),
   i.e. a bit moving at the satellite's internal speed, not its orbital speed.
   `Ω² = G M_host(<d)/d³` at the satellite's present distance; for an eccentric orbit the
   test is run at both pericentre and apocentre (`Ω = h/r²`, `h` from the record's own
   peri/apo) and the worst case votes.
4. **The merger test** (C1, C2) stays the frozen one: the pair frame is inertial, the
   Morse fold `Φ_s = Φ_A(d) + Φ_B(0)` is frame-independent, and `Ω = 0`.
5. **The cluster test** (C4) is the Jacobi one with `Ω = h/r²` from the orbit, evaluated at
   the pericentre and apocentre of each of GIC3's six orbits; the galaxy's leaf must contain
   `4/3 R_e` at both.
6. **Controls reported beside the vote:** the same numbers with `Ω = 0` (the frozen static
   reading). The static reading is what `FROZEN_CRITERIA §3` literally wrote; it is reported
   in full so nothing is hidden, and it does **not** vote, because its applicability
   condition (a static potential) is violated by an orbiting body. If the static and Jacobi
   readings differ, the difference is reported case by case with its size.

Termination line: W1/D01+D02 addendum A1; information only; adopts nothing; moves no gate
word; κ = ½, 5.41 and L\* FITTED; footings never pooled; cold dark energy, never a particle.
