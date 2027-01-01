# LCC25 frozen criteria: no shared push can keep a small satellite, proved in full in Lean

2026-12-31. Written before any Lean file of this lane. **Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.** Cold dark energy, never a particle. No data are read, no program of another lane is run.

## 1. What is open

[VN5](../../von_neumann_push/findings/VN5_no_shared_push.md) says: if all calm charge shares one push, and a big galaxy is at rest under it, then a small satellite inside loses the galaxy's pull on its cold part, whatever the formula of the push. In Lean there is only its algebra at one point. Not in Lean: the integral over a far surface, the dying away of the second order, and so the statement itself.

**The question here:** can the whole statement be proved in Lean, with the fields, the integral over space and every energy of the class in it?

## 2. The setting, in words

Space is R^3, one moment in time. `Psi` is the energy of the push, a function of the flux `P` (three numbers at each place). The push is `H(x) = grad Psi(P(x))`. Field equations: `div P = rho`, where `rho` is the satellite's calm charge, and `H` is a pure slope, `d_i H_j = d_j H_i`. Far from the satellite the flux is the host's, an even field `P0`, up to `K/|x|^2`. `h0 = grad Psi(P0)` is the host's push, `g0` the host's pull, `q` the whole of `rho`.

## 3. The targets

| | what must be proved | what it will NOT mean |
|---|---|---|
| **T1** `stress_divergence` | For `T_ij = H_i P_j - delta_ij (H.P - Psi(P))`: the sum over j of `d_j T_ij` is `rho H_i`, at every place where the fields have slopes and `H` is a pure slope | nothing about a push that is no slope, or has no energy |
| **T2** `remainder_bound` | Take from `T` its value at `P0`, then `h0_i p_j`, then the part linear in `H - h0`. What is left is at most `K' \|P - P0\|^2` near `P0`, if `Psi` is twice continuously differentiable there. Beside it: with one continuous slope only, what is left is small against `\|P - P0\|` | no number for `K'` in the theory of the record |
| **T3** `net_push` | `Int rho H_i = h0_i Int rho`, for i = 1, 2, 3. First for `rho` of compact support, then for every integrable `rho` | not that the push is the same at every place of the satellite: only the sum is fixed. Not that such fields exist for a given `rho` |
| **T4** `no_shared_push` | For EVERY energy of the class: if the host is at rest, `g0 + h0 = 0`, then (1) pull and push of the host on the satellite's cold part add up to nothing; (2) stars `m` and cold part `q` fall alike only if the cold part pulls the stars with exactly `\|g0\| q/(m+q)` per unit of mass, so if that pull is weaker they part; (3) if they fall alike, they fall with `g0 m/(m+q)` only | not that a given satellite is lost: that needs its own pull. Not a statement about motion over time, only about the forces at one moment |
| **T5** not empty | the hypotheses of T3 and T4 can be met: at least `Psi = \|P\|^2/2`, a host's flux that is not zero and an explicit smooth `rho` with `q > 0`. If found, also an energy that is not quadratic | not that nature, or the theory of the record, has such a satellite |
| **T6** several fluxes | For one energy of n fluxes: the net push on all of the satellite's charge; the net push on charge that is the source of flux k alone; the condition on the energy under which the host's push drops out; and that it does for a sum of separate terms | not that an action with labels exists that also gives the galaxy law |
| **T7** wrong on purpose | in a file of its own: (a) with a push that has a curl, T3 is false; (b) with a flux that falls off only like 1/\|x\|, the surface term does not die; (c) with the wrong sign in `T`, T1 is false. Each as a proof of the negation or a counterexample, not only as a failed compile | |
| **T8** if time allows | (a) the same for a finite cube around the satellite, with a bound on the error, so that the host's field need not be perfectly even; (b) the same for energies with corners, as the threshold on record has one, for which `Psi` has no slope at some values | |

## 4. Seen on paper before the first Lean file

- The three things taken off `T` in T2 are one: what is left is the same stress written for the energy with its value and its slope at `P0` taken off. So a small body in an even field behaves like a lone body under another energy, plus the constant push `h0`. A lone body does not push itself.
- For the limit in T3 one continuous slope of `Psi` is enough when the flux falls off like `1/|x|^2`. Two slopes give the speed at which the error dies.
- VN5 takes the energy as smooth. The threshold on record makes a corner in it. T1 to T4 then do not cover a satellite around which the flux crosses the threshold. That is why T8 (b) is here.
- In T7 (b) the charge is not integrable. For the quadratic energy no counterexample with integrable charge is expected.

## 5. What counts as a failure

- A target that is not proved is reported as not proved; a target that turns out false is reported as false.
- A statement that is true only because its hypotheses contradict each other, or because of how a word was defined, does not count. T5 is there to rule out the first.
- No `sorry`, no axiom beyond `propext`, `Classical.choice`, `Quot.sound`, no `native_decide`.
- A change of a target after this page is written goes to DEPARTURES.md with its reason.

## 6. What is not said, whatever comes out

- **The idealisations stay.** The host's field is taken as even across the satellite, the satellite's charge as calm, the host as at rest, the fields as those of one moment.
- **Pushes with a label,** one for each halo, are not touched. T6 says what the label must achieve, not how it comes about.
- Pushes that depend on motion, or on more than the flux at the same place, are not touched.
- It is mathematics. It says nothing about nature, and nothing about any run of satellites.
- It is not looked up in the literature whether the theorem is known.

LCC25; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
