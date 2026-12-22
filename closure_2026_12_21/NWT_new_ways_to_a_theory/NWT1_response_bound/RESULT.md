# NWT1 result

**Form B note first.** Take form B's clock charge held at rest, rho_tau > 0, with mu_K = 0 and no L*. It then meets P1 to P6 of
this bound at linear order, so inside a host galaxy it does not keep the law's extra pull for a fast-moving disturbance. The
speed ceiling is at most about sqrt(G M_b / r) for a disturbance as large as r, and proportionally less for a smaller body:
12 to 21 km/s for a 1 kpc satellite at 30 kpc in a log M_b 11.5 host. It is a ceiling only; the direct solution can lose the
pull earlier (log M_b 10.45, 30 kpc: already the wrong sign at 50 km/s). This agrees with H5 in direction only (H5 used v3s
with L*; the speeds were not compared). It is about satellites and other perturbers, not about a galaxy's own rotation curve.
P4 holds for all such modes, not only the local one: the hold energy is at least the self-gravity (NWT1R, correction 3). That
is not shown for mu_K > 0 or with L*. Whether a whole galaxy keeps its law in motion is not decided here (NWT2, MBF).

## Word: BOUND HOLDS (canonical) / BOUND HOLDS (alt)

Blind-reviewed: CONFIRMED WITH CORRECTIONS, `../NWT1R_blind_review/REVIEW.md` (c33f14a3d3). Its 12 corrections are folded in below.

**In plain words.** Suppose the extra gravity in galaxies comes from some invisible medium that ordinary matter pulls into
shape. A medium has inertia: it needs time to respond. If a body moves quickly, a thin medium cannot keep up. We worked out
the least density it needs. This covers any passive medium (one that only absorbs energy) whose own Newtonian weight gives the
extra pull, and, separately, only disturbances small enough for the medium to respond in proportion. Spread out at the average
cosmic density such a medium is too thin by a factor of thousands. Even as dense as the halo it stands in for, it keeps up
only with disturbances slower than roughly the speed the visible matter alone would give to an orbit. Under those two
conditions the medium has to travel with the body it serves, or be something else.

## The bound

For any real f, let S_f = integral of rho_0 |grad f|^2 and chi_f the response of the medium's mass to the potential f.

**If Re chi_f(omega) >= (1 - eps) chi_f(0) for all |omega| <= W0, then chi_f(0) <= 2 S_f / ((1 - eps) W0^2).**

Proof. (i) The coupling is rho_m f and mass flux equals momentum density, so the double commutator gives a total weight S_f
exactly, around any equilibrium, however inhomogeneous, with any internal force that depends on positions only (the medium's
own gravity included; chi is the response to the baryons' potential, not to the total). The weight must also be positive: P4 is
used here as non-negative absorption at every frequency above W0. Stability alone is not enough (gyroscopic counterexample,
NWT1R: 2.0 to 8.7 x the limit with no growing mode). It holds for stable F(E) decreasing; it must be shown for rotating or
anisotropic systems. Linearity (P5) is a separate condition. (ii) Average chi over the band with
weight (2/pi) sqrt(1 - x^2), x = omega/W0. A mode at Omega contributes exactly 2/W0^2 if it lies inside the band, less if
outside, and a negative amount if Omega^2 < 0. (iii) Hence the average is at most 2 S_f / W0^2.

- **2 is the best constant.** The spectrum 2 x^2 / (pi sqrt(1 - x^2)) reaches it at eps = 0; for eps > 0 it is a
  supremum. If nothing is absorbed below W0 it is 1.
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
| Polarisable medium with positive kinetic energy, at rest, at the cosmic mean | meets P1 to P4 and P6 to P8 as posed; P5 only for weak disturbances | **excluded as a linear responder**: short by 2.9e3 or more at every cell (l = 2, eps = 0.1; 1.6e3 at eps = 0.5). For the full galaxy P5 fails and the bound does not apply; the displacement needed there, 800 / 910 Mpc at 30 kpc (2.7e4 / 3.0e4 x r), is a separate argument |
| Dipolar medium as published (Blanchet and Le Tiec 2009) | **breaks P4** | not covered by the bound. From their eq. 3.3 the kinetic form is indefinite; at linear order in a uniform medium the density then responds like free dust, which has no static response (derived here, re-derived in NWT1R). Their text gives growing modes on 6e10 yr. They present the static state as an exact spherical solution, with weak clustering as a hypothesis. **This lane's inference**, for a uniform unpolarised medium at linear order only: that state would be an initial condition, not something a passing galaxy sets up |
| Superfluid phonon law | **breaks P1** (direct force on baryons) | no density bound; the matching condition is w below the phonon speed. The paper quotes about 220 km/s for 1e12 Msun: 100 kept roughly (up to 26 % change), 200 marginal, 600 lost. PROVISIONAL |
| Form B's clock charge | meets P1 to P6 (mu_K = 0, no L*) | its local mode meets the gap bound with equality. Solved directly: at 30 kpc and 100 km/s it keeps 1.25 / 1.26 of the extra pull for log M_b 11.5, and about -0.2 and -0.01 for 10.45 and 9.4; at 600 km/s nothing is left (-0.07 to 0) |
| Normal collisionless halo | breaks P6 | it does not carry the law as a response at all; the table above is what it would need |

A single-fluid medium that stays near the mean density fails before any motion, because it has too little mass to be the
halo. The bound says something new for polarisable media, whose charges cancel, and for bodies moving through a halo.

Satellites 1 kpc in size at 200 km/s in a log M_b 11.5 host need 90 to 270 x the host halo's density at 30 kpc and 5e3 to
1.2e4 x at 100 kpc. Where the satellite's pull is a small change to the host's field (P5), a host-bound medium cannot give it the law's boost.
Close to the satellite its own field can dominate, and there the bound does not apply.

## With NOGO1: known ways out

**Claim B (mass conservation only).** A steady pattern rho(x - w t) needs div(rho u) = w . grad rho. Where rho is far above the
ambient density the medium must, on average, move with the body. It fixes only that mean flow.

**Premise, not a result:** a carrier meeting P1 to P7 is either (a) at rest and dense enough at the body, or (b) co-moving.
These cases are not exhaustive: a medium may stream through at part of the speed, or be hot. The Lean theorem `combine` takes this
either/or as its hypothesis `alt`, so it certifies the logic only.

**Only NOGO1's supply leg carries over**, and only if H1 (counted once), H4 (reach), H6 (supply) and H7 (the law's demand) are
assumed for the medium. NOGO1's other steps are about the clock and are not used. The demand to turnaround against a supply of
59.49 / 59.50 M_b depends on the external field (SWE1, `closure_2026_12_08/SWE1_supply_wall_external_field/RESULT.md:23-24`):

| galaxy | demand, canonical / alt (M_b) | against the supply |
|---|---|---|
| isolated (NOGO1) | 84-232 / 92-255 | over |
| in the Milky Way's actual field | 63.9-65.4 / 76.1-79.0 | over by 7.5-9.9 % / 28-33 % |
| in a field of 0.02 a0 | 41.4-41.6 / 41.5-41.6 | **under**: no supply problem |

What is shown: under P1 to P8 the medium needs the densities tabulated above; and where the demand is over the supply, a
co-moving halo that meets H1, H4, H6 and H7 cannot be filled. Known ways out include:

- **P1**: the extra pull is a direct force on baryons or a change of gravity itself (superfluid, AQUAL / AeST type). It then needs
  its waves faster than the body.
- **P2**: gravitational and inertial mass differ in the medium. The needed inertial density falls as 1/q^2.
- **P3 / H2**: the medium's mass is not conserved, its inertia is not a mass density, or it has no wave of its own (NWT3's class).
- **P4**: the medium is not passive, which includes stable but gyroscopic or rotating media.
- **P5, P8**: the response is not small, or the halo travels with the galaxy. **P6, P7**: another law off spherical symmetry, or
  isolated speeds.
- **H1, H4, H6, H7**, or a strong enough external field, for the supply leg.

This is a list of doors, not a proof that one of them must be used, nor that no theory exists.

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
axioms; `combine` assumes its either/or), `NWT1_MUTATE.lean` (all 7 altered statements fail), `compile.txt`, `compile_MUTATE.txt`. The principal-value
integral is checked numerically and by closed form, not in Lean.

Termination line: NWT1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
