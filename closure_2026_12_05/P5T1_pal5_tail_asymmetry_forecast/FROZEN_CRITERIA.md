# P5T1 frozen criteria: does form B make Pal 5's two tidal escape points lopsided? (stage 1 of the Pal 5 lane)

Frozen 2026-12-05 on the owner's word ("Yes, start Pal 5"). Written and committed alone, before any P5T1 script exists
or runs. kappa = 1/2 and 5.41 FITTED. Footings canonical (a0 = 9.3603e-11 m/s^2) / alt (1.1312e-10 m/s^2), graded
separately, never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. Cold dark energy is a gravitating field
component, not a particle. No line here says the data confirm, support or rule out a theory.

## Why this lane, and what it is

DRX1's survey (`closure_2026_12_02/DRX1_dr4_reframing_search/SURVEY.md`, row 10) named the Pal 5 tidal tails as the one
Gaia DR4 target where form B is unscreened at the scale that carries the signal (tidal radius 50 pc, above the L*
floor) and could differ from Newton (= LCDM's own prediction for a cluster: no dark matter in it) in kind, not by a few
per cent: MOND-like gravity in an external field is expected to make the two tails unequal. It added: "not computable
today: no frozen form-B N-body code".

Building that N-body code is several sessions of work. **P5T1 is the cheap first stage that decides whether it is
worth building.** It computes, with form B's own static field equation, how unequal the two escape points of Pal 5
(the inner and outer Lagrange saddles) come out, against Newton with the same Galaxy. If form B's saddles are no more
lopsided than Newton's, the tails cannot separate the two by this mechanism and the N-body is not built on this
basis.

**No Pal 5 tail data are read** by this lane (no star counts, no tail map, no published asymmetry). Disclosure: the
lead has a vague memory that Pal 5's observed tails are unequal and that the literature attributes this to the bar;
no number from that memory enters anything here.

**Scope of the reading.** CQ2 states two readings for a small moving system. P5T1 computes the REST reading (the static
field of a cluster at rest in the Galaxy's field, as D10 and CFG820 used for globulars). Under the MOVE reading a moving
cluster carries no hedgehog and form B is exactly Newton: the forecast asymmetry difference is then zero by
construction. Choosing between REST and MOVE stays the owner's decision CQ2.

## Inputs (fixed now)

- Pal 5 from `real_research/data/globular_clusters/baumgardt_gc_parameters.tsv` only: R_GC 17.27 kpc, mass 1.34e4
  Msun, rh_l 20.42 pc (structural columns; Baumgardt's r_t 49.73 pc is printed for comparison only).
- Cluster: Plummer sphere with scale a = rh_l, mass follows light, as D10 (`doors_push_2026_10_22/D10_native_Lstar/`).
- Milky Way: D10's spherical Hernquist law model `g_mw(R, M_b, a0)` (scale 3 kpc), with D10's bracket E_lo / E_mid /
  E_hi (M_b 4e10, 6e10, and E2's kinematic total at 8 kpc) per footing. E_mid is primary. The Galaxy's field at Pal 5
  is that model's field there (the owner's 11-12 actual-field reading).
- L* grid per footing: D10's floor (21.68 canonical / 22.85 alt), 30, 40, 50, 70, 90 pc (the [20, 90] pc window).
- Circular orbit at R_GC (Omega^2 = g_MW(R_GC) / R_GC). Pal 5's eccentric orbit is not modelled here (stage 2).

## The computation

**Form B's cluster field.** D10's 2D axisymmetric finite-volume solver of the C4-literal stiffened equations (imported
unedited from `d10_solver.py`), with one change: the background is not D10's uniform external field but the Milky Way
model's own field, radial from a Galactic centre placed on the symmetry axis at distance R_GC (the Galaxy is
spherical in this model, so the problem stays axisymmetric about the line from the Galactic centre to Pal 5). The
background's own stiffness term (L*^2 grad div p of the Galactic field, of relative size (L* / R_GC)^2, about 1e-6) is
dropped and stated. The outer boundary sits at 200 a (4.1 kpc), well inside R_GC (846 a). The solver returns the
cluster's perturbation potential psi; form B's cluster potential is Phi_cl = Phi_Plummer + psi.

**Effective potential on the axis** (rotating frame of the circular orbit; z along the axis, the Galactic centre at
z = -R_GC):

Phi_eff(z) = Phi_cl(z) + Phi_MW(R_GC + z) - (1/2) Omega^2 (R_GC + z)^2,

with Phi_MW the same law model for both theories (form B's Galaxy is the law; LCDM's halo is tuned to the same
rotation curve, so the Galactic term is held equal and the comparison isolates the cluster). Newton uses Phi_cl =
Phi_Plummer. On the axis Phi_cl is read in the polar cells nearest theta = 0 and theta = pi (offset half a cell,
stated).

**Saddles and asymmetry.** L1 (inner, toward the Galactic centre, feeding the leading tail) and L2 (outer, trailing
tail) are the maxima of Phi_eff on either side of the centre. Depths d1, d2 = Phi_eff(L) - Phi_eff(0), mean depth d.
Saddle asymmetry Delta = (d2 - d1) / d (positive: L1 is lower, the leading side leaks more).

**Escape proxy.** Escapers carry Jacobi energies just above the saddle; with their spread taken as a fraction eps of
the depth, the leak ratio through L1 against L2 is exp(Delta / eps), and the tail number asymmetry is

A(eps) = (N_lead - N_trail) / (N_lead + N_trail) = tanh(Delta / (2 eps)).

eps = 0.1 is primary; 0.05 and 0.2 are printed. This proxy is a forecast device, not a tail model: it ignores
Coriolis deflection, the eccentric orbit, disc shocks and the bar, all of which stage 2 would carry.

**The deciding number** per footing and L*: dA = A_B - A_N at eps = 0.1, E_mid, Baumgardt's mass.

## Decision rule (stage 2 = the form-B N-body for the Pal 5 tails)

The thresholds come from Poisson counting on a few hundred DR4 members per tail: 0.035 is about 1 sigma for 400 stars
per tail and 0.10 about 3 sigma. They are a forecast heuristic, chosen now, before any number.

- **GO**: |dA| >= 0.10 at the L* floor on both footings. Stage 2 is worth building.
- **MARGINAL**: not GO, but |dA| >= 0.035 at some L* of the window on either footing. Stage 2 could be built for a weak
  test, and this is printed with the L* range where it holds.
- **NO-GO**: |dA| < 0.035 at every L* on both footings. By the saddle mechanism, form B's Pal 5 tails are forecast
  indistinguishable from Newton's with DR4. Stage 2 is not built on this basis.
- **NOT EVALUABLE**: any gate below fails.

The word is per footing, then combined as above (GO needs both). Its sign (which tail form B makes richer) is printed.

## Gates (all must pass)

- K1 (Newton limit): at L* = 1e4 a, |psi| on the axis within 4 a is below 1e-4 of |Phi_Plummer| and |dA| < 1e-3.
- K2 (uniform limit): with the Galactic centre moved to 1e7 a, the modified solver's field equals D10's unedited
  uniform-field Solver2D (same x_e) to 1e-5 relative at r = a and r = 3 a on the axis.
- K3 (no numerical lopsidedness): in a uniform field with y = 1e-4 x_e, the front-back difference of the cluster's
  axis field at r = 3 a is below 1e-4 of the field (a uniform field with a weak source is symmetric at linear order).
- K4 (convergence): grid nper 17 -> 24, Nt 16 -> 32, and outer boundary 100 a -> 200 a each change dA by less than
  0.01 at the L* floor (canonical, E_mid).
- K5 (Newton saddles): the Newton saddle radii equal the analytic tidal radius (G M / (Omega^2 - dg/dR))^(1/3) of a point
  mass to within 5 % (Plummer at 2-3 a is within a few per cent of a point mass), and Newton's own Delta has the sign
  and order of its third-order Galactic term.
- MUTATE (separate outputs): the Galactic centre placed on the other side (z = +R_GC). The form-B cluster term must flip
  sign (dA changes sign, magnitude within 10 %). A run that does not flip fails the mutation and the lane.

## Variants (information; never change a word)

- V1: mass x 0.7 and x 1.3.
- V2: E_lo and E_hi.
- V3: eps 0.05 and 0.2.
- V4: Newton with a flat-rotation-curve Galaxy (logarithmic potential, same V_c at R_GC) for Phi_MW in the Newton
  column only (shows how much of A_N is the Galactic third-order term).

## What this does not do

It reads no Pal 5 tail data and fetches nothing. It does not build or run the N-body (stage 2), does not model the
bar, subhalos, Coriolis, disc shocks or the eccentric orbit, does not choose REST or MOVE (CQ2), and does not score
form B against LCDM. A GO says only that the N-body is worth building; the test itself would be frozen in stage 2,
before any tail data are read.

## Review

An independent Opus review reads these criteria and the script before the first full run; every change it causes is
a dated departure, committed before the run.
