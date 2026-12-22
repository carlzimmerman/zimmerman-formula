# NWT19 CANDIDATES: relational (Machian) dynamics (committed alone, before any script or number of this lane)

Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings (canonical a0 9.3603e-11, alt 1.1312e-10
m/s^2) never pooled. Criteria: `../FROZEN_CRITERIA_NWT18_21.md`, row NWT19, with sections 2 and 3 of `../FROZEN_CRITERIA_NWT8_17.md`.
The law: g^2/(a0 + g) = g_N, i.e. mu(x) = x/(1 + x), x = g/a0.

## 1. Record check: not ALREADY DONE, but these parts are on record

- `real_research/reviews/mi_machian_frame_routeA_2026.py`, STANDING.md:816-840: a frame dragged by the local baryonic field. If the frame is
  the cosmic one, a0 inherits each galaxy's own motion, about 1 dex. No Lagrangian over all bodies was written there.
- The one-body Lagrangian (v^2/2) f(a/a0) and its circular-orbit law are Milgrom's (1994) and are in the record's action work (STANDING.md:800-815).
- ARA4: every modified inertia fails light (gate L1, about 21 sigma). HBI1: tail on the Sun fails the planets' data. K012: a0 = c^2/R menu.
- Lynden-Bell and Katz, Barbour and Bertotti: no lane on the 17-gate campaign writes either. That is what is new to this lane.
- **A mismatch in the spec, stated now.** G15 is the Gaia DR4 wide-binary label (ARA3 FROZEN_CRITERIA.md:53), not a drift test. For the
  drift this lane reads A0ZB5 (every high-redshift sample UNPOWERED) and STANDING.md:341 (a0 proportional to H(z) survives). G15 is not graded.

## 2. The theories (all sums over all bodies of the universe, M = total mass, v_ij = v_i - v_j, a_ij = a_i - a_j)

- **T1, Lynden-Bell and Katz / Barbour and Bertotti.** L = (1/2) Sum_{i<j} (m_i m_j/M) |v_ij|^2 - V, minimised over a common spin.
  No free function, no new number.
- **T2, pair weight set by relative acceleration.** L = (1/2) Sum_{i<j} (m_i m_j/M) |v_ij|^2 f(|a_ij|/a0) - V, f fixed by the law on circular
  orbits: f + x f'/2 = mu. One function solved backwards from the law (an input) and one number a0.
- **T3, pair weight set by the horizon.** As a balance of pulls: g_N,i = a_i Sum_j p_j w(s a_ij r_ij/c^2), p_j >= 0, Sum p_j = 1,
  w(x) = x/(1 + x). A pair counts for inertia as far as its separation exceeds the distance c^2/a. a0 = c^2/(s <r>). w is an input; s = 1
  is the version with no number put in.
- **T4, Schroedinger 1925 / Treder / Weber type.** T = Sum_{i<j} (gamma G m_i m_j/(c^2 r_ij)) (n_ij . v_ij)^2: inertia is made by the other masses.
  gamma = 3 is fixed by Mercury.
- **T5, T3 with another weight**, w(x) = 1 - exp(-x), which has the same weak-pull law and leaves strong pulls alone. It is NOT the frozen law at
  g above about a0, so at best it is a neighbour; it is here so that a fail of T2 and T3 at step 1 is not blamed on relational inertia as such.
  T5L: in the Lagrangian of T2, with f from this w. T5E: as a balance of pulls.

**One rescue each.** T1, T4: give the pair a weight, which is T2 or T3. T2, T3: use the acceleration averaged over a ball of radius l round the
body (T3R), l larger than the planets' orbits and smaller than a galaxy, so that Sun and planets share one inertia. T5: let s be fitted.

## 3. Steps and lines, in order; a theory stops at its first real fail after its rescue

1. **The Sun and the planets.** (a) extra pull at Mars <= 1.4e-15, at Saturn <= 7.0e-15 m/s^2 (ARA4 S2); (b) the Sun's reflex: extra pull on the Sun alone,
   fitted with starting values and masses free, Earth-Mars distance left <= 1.5 m (HBI1's audit method); (c) equal fall: bodies in the same place;
   (d) a drift of the Solar System's G: |Gdot/G| <= 2e-13 per yr (CFG507 C-GDOT, the record's line). For T4 only the perihelion is checked.
2. **a0.** Is there one; its number at s = 1 for the Hubble radius c/H0 and the particle horizon (67.4 km/s/Mpc, Omega_L 0.6847), against
   each footing; line: within 16.4 per cent (SHO15's error) with no fitted number. Drift: against A0ZB5's power, FAILS only if a sample excludes it.
3. **Shape and v^4 proportional to M_b**, including a galaxy that moves at 300 km/s per axis through the cosmic frame. Line: a0 may scatter by
   at most 0.22 dex (twice the 0.11 dex scatter, the record's own budget).
4. **Anisotropy of inertia toward the Galactic centre**, Hughes-Drever, line 1e-20 on dm/m (weaker than published limits, so a fail is safe).
5. **Light**: lensing mass over dynamical mass, ARA4 L1.

Step 2's number for T3 is worked out even if T3 stops at step 1, as information, because it is the lane's question.

## 4. Controls, breaker, expectation

- Controls: planted tail a0^2/(2 g) must return HBI1's 8.9 m; circular-orbit law of T2 checked from the Euler-Lagrange equation.
- MUTATE: the solver of step 1 is fed T5's weight in place of T3's; T3's word must change and the run must exit 1.
- Lean, exact parts: T1's identity; any mix of distances leaves at least the extra pull of a single distance; a0 >= c^2/R at s = 1; f; the drift. A
  twin file with wrong statements must fail.
- Not blind: orders of magnitude were worked by hand while these theories were chosen. Expected: T1 and T4 have no a0 (step 2). T2 and T3 fail step 1 by about 1e4. T3R
  fails 1(d) by about 1e3. T5E at s = 1 gives a0 2 to 7 times too large; with s fitted T5L fails step 3 and T5E step 5.
- Nothing here is a statement about relational theories outside these classes (general relativity with Machian boundary conditions, shape dynamics,
  inertia nonlocal in time).
