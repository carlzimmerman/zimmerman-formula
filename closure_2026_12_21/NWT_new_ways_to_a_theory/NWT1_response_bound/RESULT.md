# NWT1 result

**Form B note first.** Form B's held clock charge meets P1 to P6 of this bound at linear order, so inside a host galaxy it does
not keep the law's extra pull for a body moving through that charge faster than about sqrt(G M_b / r). This is about
satellites and other perturbers, not about a galaxy's own rotation curve. It agrees with H5's earlier finding for satellites.
Whether a whole galaxy keeps its law in motion is not decided here (NWT2, MBF).

## Word: BOUND HOLDS (canonical) / BOUND HOLDS (alt)

Not yet independently reviewed; under the lane rules it is not a result until a blind reader has derived it.

**In plain words.** Suppose the extra gravity in galaxies comes from some invisible medium that ordinary matter pulls into
shape. A medium has inertia: it needs time to respond. If a body moves quickly, a thin medium cannot keep up. We worked out
the least density it needs, whatever it is made of. Spread out at the average cosmic density it is too thin by a factor of
thousands or more. Even as dense as the halo it stands in for, it keeps up only with bodies slower than roughly the speed the
visible matter alone would give to an orbit. So the medium must either travel with the galaxy, which means each galaxy has to
collect and own it, or it must not be a medium of this kind.

## The bound

For any real f, let S_f = integral of rho_0 |grad f|^2 and chi_f the response of the medium's mass to the potential f.

**If Re chi_f(omega) >= (1 - eps) chi_f(0) for all |omega| <= W0, then chi_f(0) <= 2 S_f / ((1 - eps) W0^2).**

Proof. (i) The coupling is rho_m f and mass flux equals momentum density, so the double commutator gives a total weight S_f
exactly, around any equilibrium, however inhomogeneous, with any internal force that depends on positions only (the medium's
own gravity included; chi is the response to the baryons' potential, not to the total). (ii) Average chi over the band with
weight (2/pi) sqrt(1 - x^2), x = omega/W0. A mode at Omega contributes exactly 2/W0^2 if it lies inside the band, less if
outside, and a negative amount if Omega^2 < 0. (iii) Hence the average is at most 2 S_f / W0^2.

- **2 is the best constant.** The spectrum 2 x^2 / (pi sqrt(1 - x^2)) reaches it. If nothing is absorbed below W0 it is 1.
- The trap named in the brief is real: low-frequency weight does help, but by no more than this factor 2.
- Uniform medium, plane wave: **rho_m >= (1 - eps)(nu - 1) w^2 k^2 / (8 pi G)**. One speed is enough there, because the
  directions of k already fill the band.
- Shell probe of order l at radius r in any spherical host (exact, no plane-wave step), uniform medium:
  rho_m >= (1 - eps)(nu_l - 1)(l w / r)^2 / (8 pi G), with nu_l from the linearised law. Its radial and transverse
  coefficients are kept apart: (x^2 + 2x)/(1 + x)^2 and x/(1 + x), x = g/a0.

**The lead's estimate** nu - 1 <= 4 pi G rho_m / omega_min^2 is right when there is a true gap (a cold gas meets it with
equality). Without a gap the needed density is half as large. Two parts of its reading were wrong:
- "About as heavy as the halo" misses the factor (nu - 1). In the weak-field regime the need is well above the halo.
- The density is the one where the body is, not the ambient one. A hot atmosphere can pile up a dense halo from a thin
  surrounding medium and travel with the body. That beats the ambient wording but not the bound (it breaks P5 and P8). Filling
  such a halo out from the cosmic mean takes about 32 Gyr of sound crossing.

## Known media (all agree)

| medium | static kept up to (units of k sigma) | bound ratio (must be <= 1) |
|---|---|---|
| K1 cold gas with self-gravity (Jeans) | 0.775 | 0.450 |
| K1b self-gravitating Maxwellian gas | 0.178 | 0.024 |
| K2 electron plasma, k lambda_D = 0.5 | 2.622 | 0.619 |
| K3 ideal gas at rest | 0.322 | 0.047 |
| K4 extremal spectrum | whole band | 1 (sharp) |

The f-sum comes back as 1.0000 for K1b, K2, K3. Hunt: 10000 random passive spectra reach 0.990 of the limit, none passes it. A
linear program falls towards the exact least weight 0.5 (0.756, 0.632, 0.569 as its smoothing is halved).

## Numbers (l = 2, eps = 0.1; ranges run over log M_b 11.5, 10.45, 9.4)

**Needed uniform density / cosmic mean (2.28e-27 kg/m^3).** 200 km/s is 4 x the first column, 600 km/s is 36 x.

| r | w = 100, canonical | w = 100, alt |
|---|---|---|
| 10 kpc | 1.1e4, 7.7e4, 3.4e5 | 1.3e4, 8.8e4, 3.7e5 |
| 30 kpc | 7.5e3, 3.3e4, 1.2e5 | 8.5e3, 3.7e4, 1.3e5 |
| 100 kpc | 2.9e3, 1.1e4, 3.7e4 | 3.3e3, 1.2e4, 4.1e4 |

With eps = 0.5 the smallest shortfall at 30 kpc is 4150 / 4720.

**The law's own halo as the medium, at rest: factor by which it is too thin (below 1 is allowed).**

| r | w = 100, canonical | w = 100, alt | w = 200, canonical | w = 200, alt |
|---|---|---|---|---|
| 10 kpc | 0.05, 0.74, 9.9 | 0.05, 0.75, 10 | 0.19, 2.9, 40 | 0.20, 3.0, 40 |
| 30 kpc | 0.20, 2.7, 33 | 0.20, 2.7, 33 | 0.79, 11, 131 | 0.81, 11, 131 |
| 100 kpc | 0.78, 9.4, 108 | 0.78, 9.4, 108 | 3.1, 38, 433 | 3.1, 38, 434 |

At 600 km/s it fails in every cell (1.7 to 3.9e3). The largest allowed speed is 0.92 to 1.24 x sqrt(G M_b / r) in every
cell: 225 / 223 km/s at 30 kpc for log M_b 11.5, 18 / 17 km/s for 9.4. Finer probes do worse (l = 5 needs about 6 x more).

## The media asked about

| medium | premises | what the bound says |
|---|---|---|
| Polarisable medium with positive kinetic energy, at rest, at the cosmic mean | meets all | **excluded**: short by 2.9e3 or more at every cell. Separately, the displacement it needs at 30 kpc is 800 / 910 Mpc |
| Dipolar medium as published (Blanchet and Le Tiec 2009) | **breaks P4** | not covered by the bound. From their eq. 3.3 the kinetic form is indefinite; at linear order in a uniform medium the density then responds like free dust, which has no static response (derived here, unreviewed). Their text gives growing modes on 6e10 yr, so their static state is an initial condition, not something a passing galaxy sets up |
| Superfluid phonon law | **breaks P1** (direct force on baryons) | no density bound; the matching condition is w below the phonon speed. The paper quotes about 220 km/s for 1e12 Msun: 100 kept roughly (up to 26 % change), 200 marginal, 600 lost. PROVISIONAL |
| Form B's clock charge | meets P1 to P6 (mu_K = 0, no L*) | its local mode meets the gap bound with equality. Solved directly: at 30 kpc and 100 km/s it keeps 1.25 / 1.26 of the extra pull for log M_b 11.5, and about -0.2 and -0.01 for 10.45 and 9.4; at 600 km/s nothing is left (-0.07 to 0) |
| Normal collisionless halo | breaks P6 | it does not carry the law as a response at all; the table above is what it would need |

A single-fluid medium that stays near the mean density fails before any motion, because it has too little mass to be the
halo. The bound says something new for polarisable media, whose charges cancel, and for bodies moving through a halo.

Satellites 1 kpc in size at 200 km/s in a log M_b 11.5 host need 90 to 270 x the host halo's density at 30 kpc and 5e3 to
1.2e4 x at 100 kpc. A host-bound medium cannot give them the law's boost in the host's field; they would have to carry their own.

## With NOGO1: what a surviving theory must drop

**Claim B (mass conservation only).** A steady pattern rho(x - w t) needs div(rho u) = w . grad rho. Where rho is far above the
ambient density the medium must, on average, move with the body. So a carrier meeting P1 to P4 is either
(a) at rest and dense enough at the body, or (b) co-moving, a body of conserved mass that belongs to the galaxy.
In both cases the halo is the medium's own conserved mass. NOGO1 then applies **in its own scope only**: Newtonian order,
spherical, single-stream held state, the record's cells, its list of keys and outlets. There the demand to turnaround
(84 to 232 / 92 to 255 M_b) exceeds the supply (59.49 / 59.50 M_b). NOGO1 is about the clock's charge; carrying its supply
count over to another cold medium assumes the same 5.41 and the same baryon retention.

So a theory that carries the law out to KiDS radii must drop at least one of these:

1. **P1**: the extra pull is a direct force on baryons or a change of gravity itself, not the medium's weight (superfluid,
   AQUAL / AeST type). It then needs its waves faster than the body.
2. **P2**: gravitational and inertial mass differ in the medium. The needed inertial density falls as 1/q^2.
3. **P3 / NOGO1 H2**: the medium's mass is not conserved, or its inertia is not a mass density (preferred-frame field), or it has no
   wave of its own (NWT3's class).
4. **P4**: the medium is not passive.
5. **NOGO1's own H4, H5, H6 or H12**: reach, negative charge, supply, or its scope (multi-stream or non-spherical halo).

This is a list of doors, not a proof that no theory exists.

## Limits

- P5 is real: the bound is about small disturbances of a medium in equilibrium with its host. It does not treat a galaxy that
  arrives with its own halo, nor the first build-up of one.
- For the shell probe P7 asks for every speed from 0 to w. A medium tuned to isolated speeds escapes. Real galaxies do not
  sit at isolated speeds.
- P6 uses the AQUAL form of the law for non-spherical disturbances. The static response differs in QUMOND.
- Baryons are point masses; the host medium does not rotate. Form B was solved at mu_K = 0 with 5 % damping, so values near
  resonance (those above 1 or strongly negative) are rough.
- Literature numbers are PROVISIONAL.

## Files

`CANDIDATES.md`, `DEPARTURES.md`, `nwt1.py` (3 s, exit 0, 19/19 checks), `nwt1.out/.json`, `nwt1_FIRSTRUN.out` (13/16),
`nwt1_MUTATE.out/.json` (f-sum x 1e6: exit 1, word BOUND EMPTY), `NWT1.lean` (7 theorems, exit 0, no sorry, standard
axioms), `NWT1_MUTATE.lean` (all 7 altered statements fail), `compile.txt`, `compile_MUTATE.txt`. The principal-value
integral is checked numerically and by closed form, not in Lean.

Termination line: NWT1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
