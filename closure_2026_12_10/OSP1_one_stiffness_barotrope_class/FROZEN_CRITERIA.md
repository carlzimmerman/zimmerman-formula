# OSP1 frozen criteria: is any barotropic cold term K(Q) both dust-like for the forest and absent from galaxies?

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay
FITTED. The cold component is cold dark energy, a gravitating field component, never a particle. Footings canonical
a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. c = 1 inside formulas; numbers printed in SI and km/s, kpc, Msun.

## Disclosure (written before any script)
Read before freezing: FLH1 RESULT.md, FROZEN_CRITERIA.md:52 and flh1_numbers.py:118-128, 240-247 (forest line
mu_F = sqrt(4 pi G rho_c(z))/c_s, 13 km/s at z = 2, mean cold density from KD1's footing settings omega_d in
closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json); JCL1 JOINT_CLOSURE_STATEMENT.md section 5; JSS1 MEMBERS.md (LOCK,
out:6-8); FPC1 RESULT_A5.md; QX3 iter3 README; KR1 RESULT.md (head); CODEX mixed_clock RESULT.md; QX12 README;
census_A R13; rebuild_2026_10_22/COLD_SECTOR_SPEC_2026-10-24.md:29-33 and FOREST_KILL_AUDIT.md (head). No script, probe
or numerical run was made before this file was committed. Rough hand arithmetic was done: at n_e = 100 n_2 the uniform
edge density alone fills R3 with mass comparable to X M_b at v = 300 km/s, which would make the planted rigid control
K1 read GATHERS for a reason unrelated to gathering. For that reason (and only that) M_c is defined below as the
EXCESS over the edge density; the total is printed beside. The excess reading is the conservative one for the CLOSED word.

## Physics (frozen)
- Cold term f(Q) -> barotrope: n = f'(Q), c_s^2 = f'/(Q f''), any non-negative function of n. Enthalpy
  h(n) = Int c_s^2 d ln n. Held clock: h(n(r)) - h(n_e) = D(r) = Phi(r_e) - Phi(r). Test fluid in a fixed potential.
- Galaxy: flat curve v from r_in to r_e = R3 = (1 + X) v^2/a0, X = 5.41 (FITTED); D(r) = v^2 ln(R3/r) for r_in <= r <= R3;
  inside r_in a harmonic (uniform-density) core, D(r) = v^2 [ln(R3/r_in) + (1 - r^2/r_in^2)/2]. M_b = v^4/(G a0),
  M_ph = X M_b. Primary r_in = 1 kpc (if r_in >= R3 the cell is printed as n/a); beside: r_in = 0.1 R3.
- n_2 = mean cold density at z = 2 = 27 omega_d 3 (100 km/s/Mpc)^2/(8 pi G), per footing from KD1's settings.
  nbar(z) = n_2 ((1+z)/3)^3. Forest cap (RECORD): c_s(n_2) <= c0 = 13 km/s.
- ASSUMPTION H (this lane's extension): fixed comoving Jeans wavenumber back to z_max, c_cap(n) = c0 (n/n_2)^(1/6) for
  n_2 <= n <= n_max = nbar(z_max). Primary z_max = 1100; beside 30 and 3400. Above n_max no cap: the member most
  favourable to "absent" is rigid there (n never exceeds n_max).
- ASSUMPTION L (scenario, printed apart): for 0 <= z < 2 the cold part clusters on comoving k = 1 per Mpc:
  c_L(n) = sqrt(4 pi G n) / [(1 + z(n)) x 1 per Mpc], 1 + z(n) = 3 (n/n_2)^(1/3), for n_0 = n_2/27 <= n < n_2.
- ASSUMPTION F (formation, printed apart): dust-like at assembly, so mass X M_b sits inside R3.
- Cap-saturating fluid, n_e >= n_2: n(r) = n_2 [(n_e/n_2)^(1/3) + D(r)/(3 c0^2)]^3, capped at n_max.
- M_c = Int_0^R3 4 pi r^2 (n(r) - n_e) dr (excess; total printed beside). Cell word GATHERS iff M_c/M_ph > eta, else
  ABSENT; eta = 0.1 primary, 1 beside.

## Envelope lemma (to be proved in RESULT.md, checked numerically)
At fixed n_e and D(r) >= 0, c_a^2 >= c_b^2 pointwise implies n_a(r) <= n_b(r) pointwise. Numerical check: >= 200 random
pairs of sound-speed functions; pass iff no violation beyond 1e-9 relative. Hence the cap-saturating fluid is the member
of the class under the cap most favourable to ABSENT.

## Tests (both footings, by script)
- T1: v in {30, 50, 80, 120, 190, 300} km/s x n_e in {n_2, 10 n_2, 100 n_2}: n(0), M_c, M_ph, M_c/M_ph, words at eta
  0.1 and 1; primary r_in = 1 kpc, z_max = 1100; beside r_in = 0.1 R3 and z_max 30 / 3400.
- T2: v_crit(n_e, eta) by bisection on v in [10, 3000] km/s after a 200-point monotonicity scan (crossings reported).
- T3 (static loophole): fluid with edge n_e = n_0 (mean today; beside n_2/8, mean at z = 1), stiff below n_2, cap-
  saturating above. (a) c_min = sqrt(D_max/ln(n_2/n_e)): least constant c_s on [n_e, n_2] that keeps n <= n_2 everywhere
  (sufficient for ABSENT), for v = 300 km/s (D_max = D(0)) and for the cluster depth (1000 km/s)^2 ln 50; (b) the least
  constant c_s on [n_e, n_2] for which M_c/M_ph = 0.1 exactly, v = 300 km/s and a cluster model (v = 1000 km/s,
  r_in = R3/50); (c) the Jeans length 2 pi / k_J, k_J = sqrt(4 pi G n)/c_min, physical and comoving, at n_0 and at z = 1;
  (d) under L: M_c/M_ph at v = 300 km/s and the cluster model with the L cap below n_2 and H above, edge n_0; L CLOSES
  the loophole iff both read GATHERS at eta = 0.1. T3's member for the loophole word: c_s = 1e4 km/s on [n_e, n_2],
  H cap above, edge n_0; read at v = 300 km/s and the cluster model at eta = 0.1. Beside only (not graded): c_min against
  the record's R7 line "cosmic c_s today <= 270-330 km/s" (COLD_SECTOR_SPEC_2026-10-24.md:33).
- T4 (formation, under F): n_trap = X M_b/(4 pi R3^3/3), ratio = c_cap(n_trap)/(v/sqrt 2) (n_trap < n_2: "no cap under
  H"; > n_max: rigid, ratio inf). Profile n(r) = X M_b/(4 pi R3 r^2) inside R3: radius r_* where c_cap(n(r)) = v/sqrt 2;
  the shell r_* < r < R3 is unsupported (its mass fraction 1 - r_*/R3 printed).

## Controls (any failure -> NOT EVALUABLE)
- K0: the record's quadratic c_s^2 = 4 pi G n/mu^2 through the GENERAL enthalpy solver reproduces FLH1's
  n = mu^2 (Phi_ref - Phi)/(4 pi G) and JSS1's 6.9e13 (MEMBERS.md:37-38, out:6-8: flat 200 km/s, zero point at 2r,
  10 kpc, mu = 1e9 per Mpc, in units of the law's own density v^2/(4 pi G r^2)) within 1 %. K0b: the forest line
  mu_F(z = 2, 13 km/s) reproduces FLH1's 17.0 per Mpc (flh1_numbers.out:33) within 1 %. K0c: closed form vs general solver
  on every T1 primary cell within 1e-3 relative in M_c.
- K1: planted rigid fluid c_s = 1e4 km/s at every density reads ABSENT in every T1 cell (eta = 0.1 and 1).
- MUTATE (`--mutate`, outputs osp1_MUTATE.*): c0 x 100. Must change at least one T1 word; the mutant run prints the
  changed cells and exits 1.
- SI check: a second script, sharing no code, recomputes two T1 cells in SI; agreement within 1e-3 relative.

## The word (frozen)
BAROTROPIC CLASS CLOSED (conditional on H and F) iff, on both footings, the cap-saturating fluid GATHERS at eta = 0.1
for every v >= 80 km/s at n_e = n_2 (primary r_in, primary z_max), AND T4's ratio is below 1 for every v >= 80 km/s.
STATIC LOOPHOLE NAMED is added iff T3's member reads ABSENT under H alone. Otherwise OPEN, with the cells that pass.
RESULT.md carries the fixed paragraph (scope: cold terms that are functions of the cold density alone on one held clock;
rests on the record's forest number, on H, and for the formation half on F; does not cover a second variable, a phase
change, or a clock that is not static; derives nothing about rule 6, which stays an input; kappa = 1/2, 5.41 and L*
stay FITTED).
