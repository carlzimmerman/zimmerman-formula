# NWT1 CANDIDATES (committed alone, before any script or graded number)

Lane rules: `../FROZEN_CRITERIA.md`. Information only. kappa = 1/2, 5.41 and L* FITTED. Footings canonical 9.3603e-11 /
alt 1.1312e-10 m/s^2, never pooled.

Prior use on record (grep "f-sum", "Kramers", "passivity", "spectral weight"): no density bound of this kind. Nearest:
CFG773 A1 (a passive medium with static response can only screen an electric field, and only boost a gravitational one),
rebuild UX1 T-A (positive spectral weight, Lorentz-invariant linear kernels), K790. This lane takes CFG773's sign as given
and adds the first-moment sum rule.

Hand work already done before this file (disclosed, not blind): the dual weight and the extremal spectrum below, giving the
constant 2; V3_FULL_PICTURE line 55's dispersion read as a single mode; rough sizes (cosmic mean density is short of a
30 kpc halo's by about 1e4).

## Statement to be proved

F_f = integral of rho_m f, f any real function. dmu_f(W) >= 0 its spectral measure. chi_f(w) = P int dmu_f / (W^2 - w^2).
f-sum: int dmu_f = S_f = int rho_0 |grad f|^2.
**Claim A.** If Re chi_f(w) >= (1 - eps) chi_f(0) for all |w| <= W0, then chi_f(0) <= 2 S_f / ((1 - eps) W0^2), and 2 is the
best constant. If the medium also absorbs nothing below W0, the constant is 1.
**Claim B (kinematic, non-linear).** A steady density pattern rho(x - w t) of a conserved medium needs
div(rho u) = w . grad rho; where rho >> ambient the medium moves with the body.

## Premises, one by one, with a theory on record that breaks each

| id | premise | broken by |
|---|---|---|
| P1 | the extra pull is the Newtonian gravity of the medium's own mass density (no direct force on baryons) | superfluid's phonon force (BK 2015); AQUAL / AeST scalar |
| P2 | baryons act on the medium only through rho_m Phi_b, with gravitational = inertial mass | a two-charge medium with charge/inertia not 1; BIMOND twin matter |
| P3 | rho_m is conserved and its flux is its momentum density (Newtonian order) | VCC1-type creation; a preferred-frame field whose kinetic coefficient is not a density (SHO30's lambda clock); a constraint field (NWT3) |
| P4 | without the probe the medium is in a stable equilibrium at rest (no growing mode, passive) | model A's unstable clock at lambda = 0; SHO4-type driven media |
| P5 | linear response about that equilibrium, for the probe; the background may be inhomogeneous and non-linear | a galaxy that brings its own halo |
| P6 | the static response is the law's: AQUAL with g^2/(a0+g) = g_N linearised about the host (radial and transverse parts separate) | a normal halo; LCDM |
| P7 | the static response is kept, to 1 - eps, at every speed up to w (all directions, in a uniform medium) | a medium tuned to isolated speeds |
| P8 | the medium is at rest relative to the host while the probe moves (it does not travel with the probe) | any bound, co-moving halo |

## Media

Known answers: K1 cold gas with self-gravity (Jeans); K2 electron plasma (Vlasov, static Debye screening, f-sum with
opposite sign of the force); K3 ideal gas at rest (Vlasov). Plus K4 the extremal spectrum (tests that 2 is sharp).
Applied: M1 dipolar medium (Blanchet and Le Tiec) at cosmic mean density; M2 superfluid phonon law; M3 form B's clock charge
(dispersion of V3_FULL_PICTURE section 2); M4 normal collisionless halo.

## Grid

- Baryons: point mass, log M_b = 9.4, 10.45, 11.5 (NOGO1's cells). r = 10, 30, 100 kpc. w = 100, 200, 600 km/s.
- Probe: a thin shell perturbation of radius r with angular order l; W0 = l w / r. Primary l = 2; l = 3, 5, 10 printed.
  l = 1 is left out (it contains a uniform push). eps = 0.1 primary, 0.5 printed.
- Two background densities: uniform (gives rho_req) and the law's own halo (gives the factor B by which that halo would have
  to be denser).
- Cosmic mean of cold dark energy today: omega_c = 5.41 x 0.0224, h-free, 2.28e-27 kg/m^3.
- Local (plane-wave) formula printed beside, k = 1/r and k = l/r, radial and transverse.
- Satellite information row: size 1 kpc at 30 and 100 kpc.

## Word rule for this lane

BOUND HOLDS needs: Claim A proved with its constant; K1 to K4 agree with it; and class "a medium that stays near the cosmic
mean density and at rest" short by more than 3 x at 30 kpc for every mass, w >= 100 km/s, both footings, eps = 0.5
included. BOUND EMPTY if it is not. BOUND FAILS if a medium meeting P1 to P8 beats the bound.
Counterexample hunt: 1e4 random spectra; a linear program for the best constant; low-frequency weight; isolated speeds;
two components; a hot atmosphere that collects a halo from a thin ambient medium; velocity-dependent internal forces.
MUTATE: drop the f-sum normalisation (S x 1e6); must exit 1 and change the word.

Termination line: NWT1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
