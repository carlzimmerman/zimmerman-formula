# SHO6 candidates, round 1 (registered before any amplitude is evaluated by script)

Information only. kappa = 1/2 and 5.41 are FITTED. Footings never pooled. This file is not edited after it is written.

**Blindness, stated.** The required numbers (Q_req 3.5583 / 4.4898; C_law(R_3)/M_b 8.9683 / 9.8998) were known before
this file. While reading the record three rough hand estimates were made: A1 inside R_3 is of order 1e-3 M_b; A5 gives
5.41 per retained baryon; the integers nearest C_law are 9 and 10 (A6). The other five had no estimate. A hand estimate
was also made for a later variant of A1 (vacuum energy inside the largest turnaround radius is half the enclosed mass);
that variant is not in this round and will carry this disclosure if it is registered.

## Notation

- tau: the clock (called theta in the earlier lanes). Q = sqrt(-(d tau)^2). J^m = the clock's conserved current; J^0 = N.
- Adopted clock term: L = c_K (Q-1)^2/2, c_K = mu_K^2/K. It depends on tau only through d tau, so div J = 0.
- Q_c(t) = cold charge inside the surface, in mass units. "Amplitude" = charge carried through the R_3 surface.
- Required: Q_c = C_law(R_3) M_b, or the shortfall Q_req = (C_law/M_b - 5.41) M_b.

## Tests applied to each (in this order)

1. Vary the added term; write the current equation. 2. Flux through R_3 over the age. 3. List every number that enters:
action data, baryon data, or a new constant. 4. Health: tensor speed, ghost, Solar System, background expansion, local
mass conservation. 5. Only then compare with the requirement, each footing alone. 6. Does it follow C_law(R_3)/M_b over
baryon mass (record: 28.4 at log M_b 8 down to 7.2 at 11.5, canonical, z 0)?

| id | added term | reason that has nothing to do with the amplitude |
|---|---|---|
| **A1** vacuum potential | -sqrt(-g) V(tau), V slowly falling, so div J = -V'(tau) | the lowest-derivative scalar one can write for a clock; without a symmetry argument it is generic. A falling vacuum term would feed the charge |
| **A2** expansion coupling | sqrt(-g) f(tau) type coupling giving div J = eps (div u) N | the clock's rate and the slice expansion div u are both first-order scalars of the foliation; mixing them is the lowest-order dissipative-looking term |
| **A3** surface term | - closed-surface Int d^3y sqrt(h) tau J^n on the moving turnaround surface | a variational principle on a region with a moving edge needs a boundary term that says what is held fixed there |
| **A4** gravitational anomaly | (k hbar / 32 pi^2) tau_hat E_4 (Euler density; the parity-odd R R-dual vanishes in spherical symmetry), k integer, tau_hat = tau / T_0 | a shift symmetry of a quantum field can be anomalous; anomaly coefficients are integers, so nothing continuous is added |
| **A5** baryon-locked current | chi_m (J^m - s J_b^m), chi_m a multiplier | the cold charge and the baryons enter the turnaround region in the same fall; the term states that they move together |
| **A6** Chern-Simons level | (k / 4 pi) Int a da on the 2+1-dimensional world-volume of the surface, a coupled to the charge and to the baryon current | the surface is a 2+1-dimensional world-volume; the lowest gauge-invariant term there has a quantised coefficient and attaches flux to charge |
| **A7** polarisation current | zeta sqrt(-g) B^m d_m tau, B^m = D_n (n^m P^n - n^n P^m), an identically conserved current | the action already carries a polarisation P with charge div P; its bound current is the natural partner of the clock's current |
| **A8** gauged clock | tau charged under a U(1) with field strength -F^2/4; baryon number carries charge q_b, cold charge q_c | gauging the shift symmetry is the standard way to turn a global charge into one with a Gauss law |
