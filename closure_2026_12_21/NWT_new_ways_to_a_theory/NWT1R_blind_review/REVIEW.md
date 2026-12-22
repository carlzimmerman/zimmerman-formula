CONFIRMED WITH CORRECTIONS

Blind review of NWT1. Steps 1 to 3 were done from `CANDIDATES.md` alone; `RESULT.md`, `DEPARTURES.md` and the outputs were
opened afterwards. Numbers: `review_check.py` / `.out` (4 s). Information only; no gate word moves; kappa = 1/2, 5.41 and L*
FITTED; footings never pooled.

## 1. Own derivation

Write V = W^2, U = W0^2, u = w^2, and average chi over 0 < u < U with weight h = (2/(pi U)) sqrt((U-u)/u), which integrates to 1.
The average of 1/(V-u) is exactly 2/U for 0 < V < U and (2/U)(1 - sqrt((V-U)/V)) < 2/U above. With a positive spectral
weight of total S this gives (1-eps) chi(0) <= 2S/U. The constant 2 is sharp: the weight sqrt(V/(U-V))/pi gives a flat chi.
For (1-eps) it is a supremum: a thin weight, flat in V down to very small V, raises chi(0) alone at vanishing cost in S.

- **From chi to density.** The static response to the baryon potential Phi gives
  chi(0) = (nu-1) int|grad Phi|^2/(4 pi G) for constant nu, and S = rho_0 int|grad Phi|^2. The shape cancels, so
  rho_0 >= (1-eps)(nu-1) W0^2/(8 pi G). With W0 = w k this is the claim.
- **External or total potential.** chi must be the response to the baryons' (external) potential, with self-gravity inside chi.
  P2, P6 and the use of nu are consistent with that.
- **f-sum.** Exact for any stationary state, thermal or not, with or without self-gravity: the medium's own gravity first
  enters chi at order w^-4. Workless velocity-dependent forces (v x B type) leave it unchanged too.
- **Positivity is a separate assumption.** For a collisionless F(J) without self-gravity the weight at m.Omega is
  -(m.dF/dJ)(m.Omega)|f_m|^2. It is positive for F(E) decreasing, and stays so with self-gravity if the system is stable
  (Antonov form). It is not guaranteed for F(E,L), rotating or non-monotonic systems, even stable ones.
- **Refinement.** The kernel is exactly 2/U inside the band, so negative weight there does no harm. Positivity is needed only
  above W0.
- **Law linearised about a host.** The step holds if nu is the linear-response coefficient (radial and transverse separate),
  not the host's ratio g/g_N.

## 2. Attempts to break it

| medium | result |
|---|---|
| Stable, at rest, conserved, positive kinetic energy, gyroscopically held (v x B on an unstable hill) | **beats the bound**: ratio 2.0 to 8.7, rising without limit towards marginal stability; S exact, no growing mode. It breaks only the word "passive" in P4 (it has a negative-energy mode) |
| Homogeneous streams, any F(v) >= 0, no self-gravity | bound holds for every F, monotonic or not: the average is int F d(vG)/dv <= 2 rho/w^2 (G = the kernel above at V = v^2) |
| Same with self-gravity, 6169 stable random cases | largest ratio 0.50; a search, not a proof |
| Narrow resonances | cannot beat it if chi is kept at every frequency; isolated speeds break P7 |
| Two components | S adds; a charge/inertia ratio other than 1 breaks P2 |
| Forces that make mass flux differ from momentum density | break P3 |

No medium that meets every premise, with "passive" read as non-negative absorption at every frequency, was found or can exist.

## 3. Reading (log M_b 10.45, 30 kpc, 100 km/s, mean 2.28e-27 kg/m^3)

Needed density / cosmic mean, eps = 0.1, k = 1/r:

| a0 (m/s^2) | nu transverse / radial | transverse | radial |
|---|---|---|---|
| 9.36e-11 | 5.16 / 2.86 | **1.14e4** | 5.1e3 |
| 1.13e-10 | 5.61 / 3.08 | **1.27e4** | 5.7e3 |

With k = 2/r it is 4 x more: 4.6e4 / 2.0e4 and 5.1e4 / 2.3e4. The lane's l = 2 values (3.3e4 / 3.7e4) lie between, as they
should. So the medium is excluded as a **linear** responder. For the galaxy itself the response is not linear (the halo is
about 1e4 x the ambient density). There the exclusion holds for a medium that must obey the law for weak probes too; a galaxy
that gathers its own halo is outside the bound (P5, P8).

## 4. Corrections to RESULT.md

1. "(i) ... gives a total weight S_f exactly, around any equilibrium, however inhomogeneous". True for the total weight, but the
   proof then uses positive weight without saying so. **Fix:** add "P4 is used here as non-negative absorption at every
   frequency above W0. Stability alone is not enough (gyroscopic counterexample, NWT1R). It holds for stable F(E) decreasing;
   it must be shown for rotating or anisotropic systems."
2. "We worked out the least density it needs, whatever it is made of." **Fix:** "for any passive medium whose own Newtonian
   weight gives the extra pull, and for disturbances small enough to be linear". The closing "must either travel with the
   galaxy ... or it must not be a medium of this kind" needs the same condition.
3. "Form B's held clock charge meets P1 to P6 ... at linear order" (opening note). The conditions mu_K = 0 and no L* appear only in
   the table. **Fix:** put them in the note, with "held, at rest, rho_tau > 0". P4 is asserted there from the local mode only.
   It can be shown globally: the hold energy (1/8piG) int grad Xi.N.grad Xi, N = 1/(1+x)^2 radial and 1/(1+x) transverse, is
   at least the self-gravity (1/8piG) int|grad phi|^2 for the same density change, because N < 1. So the form is positive.
   This is not shown for mu_K > 0 or with L*.
4. "for a body moving through that charge faster than about sqrt(G M_b / r). This is about satellites". That speed is the
   ceiling for an l = 2 disturbance of size r, not for a satellite. The limit scales with the disturbance's size: the lane's own
   section 6 (90 to 270 x too thin at 200 km/s) means 12 to 21 km/s for 1 kpc at 30 kpc in a log M_b 11.5 host. It is also only a
   ceiling: the direct solution at 10.45, 30 kpc has already changed sign at 50 km/s, below the 61 allowed. **Fix:** "at most
   about sqrt(G M_b/r) for disturbances as large as r, and proportionally less for smaller bodies."
5. "It agrees with H5's earlier finding for satellites." H5 agrees in direction (static branch lost, cold wake), but it used v3s
   with L* and found a crossover of at most 0.26 km/s. **Fix:** say the direction agrees and the speed was not compared.
6. "A host-bound medium cannot give them the law's boost in the host's field; they would have to carry their own." This holds
   only where the satellite's pull is a small change to the host's field (P5). Near a satellite its own field can dominate.
   **Fix:** add that limit.
7. "Polarisable medium ... meets all | excluded ... the displacement it needs at 30 kpc is 800 / 910 Mpc". A displacement 2.7e4 x
   the radius is far outside linear response, so "meets all" fails on P5 for the galaxy itself. **Fix:** "excluded as a linear
   responder; for the full galaxy the needed displacement is a separate argument". Also "short by 2.9e3 or more at every cell"
   is for l = 2, eps = 0.1; eps = 0.5 gives 1.6e3.
8. Blanchet and Le Tiec: "their static state is an initial condition, not something a passing galaxy sets up". The first part of
   the row is right: I re-derived from their eqs. 3.3 to 3.6 that the kinetic form is indefinite and that rho = sigma - div Pi
   obeys the free-dust equation at linear order about zero polarisation, and they do give growing modes on 6e10 yr. But they
   present the static state as an exact spherical solution in which internal force balances gravity, with weak clustering as a
   hypothesis; they do not call it an initial condition. **Fix:** mark the sentence as this lane's inference, for a uniform
   unpolarised medium at linear order. The bound itself says nothing about their model.
9. "So a carrier meeting P1 to P4 is either (a) at rest and dense enough at the body, or (b) co-moving". It also needs P5 to P7, and
   the two cases are not exhaustive: a medium may stream through at part of the speed, or be hot. Claim B fixes only the mean
   flow where the density is far above ambient. The Lean theorem `combine` takes this either/or as a hypothesis (`alt`), so
   it certifies the logic only. **Fix:** say so, and call it a premise.
10. "In both cases ... NOGO1 then applies in its own scope only". NOGO1 is about the clock: its static slaving (H3), single carrier
    (H11) and conservation are inputs. For another medium only the supply count (H1, H4, H6, H7) can be carried over. **Fix:**
    "NOGO1's supply leg applies if H1, H4, H6 and H7 are assumed for the medium".
11. "There the demand to turnaround (84 to 232 / 92 to 255 M_b) exceeds the supply". These are isolated-galaxy values. SWE1 on record
    has 63.9-65.4 / 76.1-79.0 in the Milky Way's actual field, and 41.4-41.6 at 0.02 a0, which is **below** the supply.
    **Fix:** quote SWE1 and say the supply leg depends on the external field.
12. "So a theory that carries the law out to KiDS radii must drop at least one of these". The list leaves out P5, P6, P7 and NOGO1's
    H3, H8, H9, H10 and H11, so "must" is not shown. **Fix:** add them, or write "known ways out include".

The word BOUND HOLDS (both footings) stands under the lane's word rule. None of the corrections changes a number in its tables.

Termination line: NWT1R; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
