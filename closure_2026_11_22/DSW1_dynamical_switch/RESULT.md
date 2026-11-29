# DSW1 RESULT: a dynamical switch, prove it or find it (2026-11-22)

Scratch theory lane, untracked (commit freeze until Gaia DR4); nothing committed or pushed; nothing downloaded; no
existing file edited. Criteria `FROZEN_CRITERIA.md`, sha256
f72582a6d76940fe18ab51e168c83f59496523f55585e27dc1fc9bdc0d4ed43a, frozen 2026-11-22T17:42:01Z (UTC) after INVENTORY.md
and before any script or number. No amendments. Cold dark energy is a gravitating field component, never a particle.
Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled; every word below is the same on both footings.

## 1. Words

| class | word (canonical = alt) | other failing tests |
|---|---|---|
| **Lane** | **NO-GO** for a switch carried by an order parameter alone (theorems NG-P, NG-E, NG-L below). D6 **NOT RUN**: no class passes D1-D5 and D2' | |
| C1E Eulerian sigma tilted by a single-stream measure (theta, density, acceleration, offset) | **ALREADY CLOSED** (keys TK1, R33, AKD1 / REL1, MK1) | DOES NOT COUNT (NG-P, location); D3(d) critical bubble; D4(b) |
| C1D Eulerian sigma tilted by velocity dispersion / stream number | **CONSTRUCTIBLE BUT UNHEALTHY** (D3(d): the held region is a critical bubble, 0/16 stable per footing) | BREAKS D4 (D4(b)); DOES NOT COUNT (location). D1, D2, D4(a), D5 pass |
| C1L label-carried counter sigma(q, t), kicked at crossings | **DOES NOT COUNT** (conservative counter fidelity 0/400) | NEEDS A SINK (latent half-spread 1.25-1.49 v_f^2). D1, D2, D4(a), D5 pass; kick term bounded below |
| C2 Lagrangian labels, mu_K(J), mu_K(det dX), mu_K(sign J) | **ALREADY CLOSED** (ACT2 (V) for a step at J = 0; own density R33 for smooth mu(J), since J = rho0/rho) | sign J gives only the parity (NG-P) |
| C3 stream-number functional Int d^3q \|J\| F(sigma) | **CONSTRUCTIBLE BUT UNHEALTHY** (its whole force, -2 F x_qq delta(x_q), sits on the zero-mass caustic set) | D4(a) passes (map-independent on single streams) |
| C4 rate-independent dissipation | **NOT CONSERVATIVE** (baseline only = ACT2 (O) / STP1 friction PC) | |
| MUTATE | M1 BITES (w -> -w: 16/16 stable per footing); M2 BITES (free streaming: no equal-jet pair, 1 sign change); M3 DOES NOT BITE as frozen (damping lifts fidelity 0 -> 95/400 = 0.237, below the 0.5 line; it moves the right way); M4 BITES (explicit gate: energy source (h^2/8K) delta(t - t_k) != 0); Lean twin fails | |

Hand estimate before numbers: lane NO-GO 70 %; every class word came out as estimated.

## 2. The no-go, with its assumptions

**NG-P (parity; Lean P1_no_function, P1_theta).** No function of an element's instantaneous local data equals
Theta(n - k) for k >= 2. Proof: in a harmonic well (a uniform core) the flow x = q cos t + v0(q) sin t is exactly
periodic. Position, velocity, J and every label derivative repeat after 2 pi, while J changes sign twice (sympy:
residuals 0, 2 sign changes). So n grows by 2 at identical local data. Assumption: the count is to be read from
present data. Consequence: a dynamical switch needs a memory variable per element.

**NG-E (Eulerian memory).** Assumptions:
- E1 the action is local and autonomous (D1, D2). sympy: energy, momentum and Noether-N identities have residual 0 for
  any mu_K^2(sigma) and any local coupling g f(sigma) M(h, P, phi_x).
- E2 the memory is a field on space, sigma(x, t), with phases sigma_0 (nothing crossed: the adopted action, D4(a)
  difference 0) and sigma_in (held: the static law inside, D5). A thin wall of tension S >= 0 joins them.
- E3 the held phase costs energy at fixed charge (ACT2 E2), w_sw = (a0^2/K) w(s) + mu_in^2 h^2/(2K) - K N^2/(2 mu_out^2) > 0,
  and w_sw falls outward at the edge. w'(s) = s/(1-s) > 0 and s falls with y, so this holds at every radius for
  point-mass baryons and beyond b/sqrt 2 for Plummer.
- E4 the tilt measure just outside the edge does not fall outward faster than w_sw. Radial infall into a switched zone
  leaves only the single first-infall stream there, so the tilt is zero.

Conclusions:
- (i) Location. mu_K(sigma(x)) is shared by every stream at x, so an n = 0 stream entering the zone switches. The
  switch is not per element.
- (ii) Critical bubble (sympy residual 0; Lean B1_bubble). At equilibrium DeltaV = w_sw(R) + 2S/R - g Df Mext(R), and
  E''(R) = 4 pi R^2 (w_sw' - g Df Mext') - 8 pi S < 0.
  - The static held region is unstable: it either reverts to dust or grows.
  - Equilibrium needs DeltaV > 0, so sigma_in is the lower vacuum where nothing has crossed. A growing region therefore
    converts n = 0 ground (D4(b)).
  - DeltaV_eq / rho_DE c^2 = 2.1e-5 to 1.5e-4 (canonical), 2.5e-5 to 1.9e-4 (alt).
  - E''(R_k) < 0 in 16/16 cells per footing.

**NG-L (label memory).**
- A conservative per-element counter cannot count. After a kick its energy is conserved, so it stays in its well or
  runs over every well (fidelity 0/400 at gamma = 0). Trapping needs an outlet.
- The switch's marginal cost per unit charge is psi_A(r) = Int_r^{R_k} A dr' (sympy; Lean L1_mismatch). No universal
  latent heat matches it:
  - Within each galaxy it spans 0 to 2.50-2.97 v_f^2 over [0.1 R_k, R_k]. Any single lambda misses some elements by
    >= 1.25-1.49 v_f^2.
  - Across cells psi_A(R_k/2) runs 4.0e3-2.4e4 (km/s)^2 (canonical) and 4.4e3-2.6e4 (alt).

**The assumption a future construction must drop.** Two routes stay open:
- Drop E2 and keep the memory per element. Then add an escaping radiation continuum, a further field, that takes at
  least about 1.3 v_f^2 per unit charge at the switch and traps the counter.
- Drop E4: a persistent multi-stream exterior whose tilt falls outward faster than w_sw at R_k. Radial infall into a
  switched zone does not leave one.

Either way the outlet is a sink. STP1's ungraded positive control (a sink) stops the charge but over-fills R_k
(D_k to 1.86). The thin-wall case is proved here; a thick wall (width ~ R_k) is not covered.

## 3. D6 and the baseline

D6 was not run, because no class passed D1-D5 and D2'. The baseline is STP1's ungraded A3 runs (its harness fails KA-C):
- CONTROL does not stop: 0/16, f_osc 0.11-0.31.
- The friction positive control stops 16/16 but holds only 4/16 (D_k to 1.86).

## 4. Counter numbers (`dsw1_counter*.out`)

- Conservative counter (gamma = 0): fidelity **0/400**, DOES NOT COUNT. Below the barrier, sigma oscillates in its own
  well. At or above it, sigma never re-traps: after three kicks at p = p_b it has run 133 wells.
- M3 (gamma = 0.5 omega_0): fidelity **95/400 = 0.237**. It is still DOES NOT COUNT, so M3 does not bite as frozen.
  - Damping does make counting possible in a band of kick strength. That is the direction NG-L predicts: trapping needs
    an outlet.
  - The frozen grid (p up to 4 p_b, tilt up to 0.9 tau_crit) mostly kicks too hard for one well per kick at this damping.
  - So the conservative 0/400 is the graded result. The rise under damping is supporting only.

## 5. Limits and caveats

- Newtonian order, spherical symmetry, point-mass baryons (as ACT2). The covariant form is not derived.
- NG-E assumes a thin wall (E2) and an exterior tilt at the edge that does not fall outward faster than w_sw (E4).
- The C1L kick term was checked only for energy sign (theta U' - U > 0) and for vanishing on FRW and on static ground.
  Its full dispersion was not derived.
- The counter is one element with impulsive kicks. Label-space coupling between elements was not run.
- Compute: sympy ~1 s; numbers < 1 s; counter ~4 min per arm; Lean ~5 s each. Memory < 0.3 GB. No GPU.
- Lean `DSW1.lean` (B1, B2, P1, P1_theta, L1) compiles (exit 0). `DSW1_MUTATE.lean` (claims E'' > 0 for w' < 0)
  fails, as it must.

Files: INVENTORY.md, FROZEN_CRITERIA.md, FROZEN_SHA256.txt, dsw1_derive.py/.out/.json (+ _MUTATE),
dsw1_numbers.py/.out/.json (+ _MUTATE), dsw1_counter.py/.out/.json (+ _MUTATE), DSW1.lean, DSW1_MUTATE.lean, compile*.txt,
run_commands.txt.

Adopts nothing. Nothing committed. kappa = 1/2 FITTED; not theory closed.
