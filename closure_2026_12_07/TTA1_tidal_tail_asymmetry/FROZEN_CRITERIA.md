# TTA1 frozen criteria: does the leading/trailing tidal-tail asymmetry of star clusters switch on across form B's L*?

Frozen 2026-12-07, written and committed alone before any TTA1 script exists or runs and before any TTA1 number is
computed. The question comes from the outside model Neon (the "L* pivot" plan the owner pasted) and is graded here, not
assumed. kappa = 1/2 and 5.41 FITTED. Footings canonical (a0 = 9.3603e-11 m/s^2) / alt (1.1312e-10 m/s^2), graded
separately, never pooled. L* = 25 pc stays ADOPTED whatever this lane prints; the L* sweep is information only.
Adopts nothing. Cold dark energy is a gravitating field component, not a particle. No line here says the data
confirm, support or rule out a theory.

## The question, as Neon put it

Form B's screen has a length, L* = 25 pc. Below it the stiffness gamma_L F(Pi) suppresses the law's phantom charge, so
the field is Newton's; above it the law acts. Neon's split:
- open clusters with tidal radius r_t about 8-14 pc < L* (Hyades, Praesepe, Coma Berenices, NGC 752): form B predicts
  screened, near-symmetric tails; unscreened MOND predicts asymmetric tails (Kroupa et al. 2022's Hyades claim);
  LCDM (= Newton for a cluster, no dark matter in it) predicts symmetric tails;
- halo globulars with r_t >= L* (Pal 5, NGC 5466, NGC 288): unscreened under form B, so asymmetric.

No lane has tested L* directly. This lane asks whether that switch exists in form B's own static field at a size the
published Gaia tail counts could see, and then reads those counts.

## What the record already says (read before writing this)

- **P5T1** (`closure_2026_12_05/P5T1_pal5_tail_asymmetry_forecast/`, frozen word NOT EVALUABLE by its own K6
  tolerance; under its post-hoc Amendment A1, NO-GO on both footings). With D10's stiffened solver in the Milky Way's
  radial field, form B's Pal 5 saddle asymmetry exceeds Newton's by dA = +0.0015 / +0.0017 at the L* floor and at most
  0.0020 over L* 22-90 pc, against a 1-sigma line of 0.035. Its mechanism statement: the even part (a deeper well,
  x1.7) is large, the odd part is what a cluster field of about 1 % of the Galaxy's field makes nonlinearly at the
  tidal radius, i.e. tiny. K6 failed on a tolerance (the angular truncation of a 16-cell grid), not on the physics.
  TTA1 reuses P5T1's machinery and therefore inherits its gates, with K6's tolerance set to the grid's truncation
  (stated below, before any number).
- **Cassini / planets / wide binaries vs L*** (C6, `covariant_push_2026_10_22/C6_literal_cassini/README.md`): form B's
  Cassini quadrupole Q2 = 1.04-1.86e-34 (canonical) / 0.93-1.58e-34 (alt) s^-2 at 24 pc, 1.15-2.05e-35 at 50 pc,
  1.96-3.52e-36 at 90 pc (about L*^-3); Route N's lower bound L*_C <= 0.069 / 0.063 pc. The planets see the hedgehog
  G M / L*^2: Mars 0.173, Saturn 0.035, Earth 0.028 of their bounds at 24 pc (L*^-2). Wide binary (1.5 Msun, 20 kAU):
  gamma_v - 1 = 8.1e-6 (24 pc), 1.87e-6 (50 pc), 5.8e-7 (90 pc) (about L*^-2). CQ2X1's Cassini line is 9.0e-27 s^-2.
  The record's DR4 wide-binary label is UNDECIDED on both footings (WBN1); there is no wide-binary measurement for
  form B to "pass", only its prediction (Newtonian) to keep.
- **External field:** the owner's 11-12 actual-field reading. For a cluster inside the Milky Way the field is the
  Galaxy's own field at the cluster's position (as P5T1 and D10 used it).
- **CQ2:** REST reading (the static field of a cluster at rest in the Galaxy's field). Under CQ2's MOVE reading a moving
  cluster carries no hedgehog and form B is Newton exactly (dA = 0 by construction); TTA1 computes REST only.

## By-hand expectations (written before any number)

For a weak cluster in a uniform external field the law linearised about the background is parity-even: the linear
response makes the well deeper and anisotropic but not lopsided front-to-back. Lopsidedness comes only from (i) the
Galaxy's field gradient across the cluster (relative size r_t / R_GC) and (ii) the law's second-order coupling of the
cluster field to the external field, relative size about |dln nu / dln y| x g_cl(r_t) / g_e ~ 0.2 x 3 r_t / R_GC at
x_e ~ 2. At the solar circle (R_0 = 8.2 kpc, x_e about 1.8-2.2) both are about 1e-3 at r_t = 10 pc. Expected:
- Newton: Delta_N about +2e-4 at r_t = 10 pc, rising roughly as r_t; A_N(0.1) about +0.001 at 10 pc, about +0.015 at
  150 pc (the Galaxy's third-order tidal term; P5T1's Pal 5 value scaled by r_t / R_GC).
- unscreened law (L* = 0): A_U - A_N about +0.001 to +0.005 at r_t = 10 pc, about +0.01 to +0.05 at 150 pc, same sign
  as P5T1 (the leading, inner tail richer).
- form B (L* = 25 pc): A_B - A_N close to 0 for r_t << L* and approaching A_U - A_N for r_t >> L*; so a switch-on
  across L* in SHAPE, but with an AMPLITUDE in the open-cluster class (r_t 8-14 pc) well below the 0.035 line.
- So the expected stage-1 word for the open-cluster class is NO POWER; a large published asymmetry (q far from 1)
  would then be described by none of the three static predictions.
These are expectations, not lines. The words below are decided by the numbers only.

## Stage 1: the prediction (form B's static field; no data)

**Machinery.** P5T1's `RadialSolver` (D10's 2D axisymmetric solver of the stiffened equations, imported unedited, with
the Milky Way's radial law field as the background, Galactic centre on the symmetry axis), its axis-potential
extrapolation (P5T1 D6), its self-force removal (P5T1 D1), its saddle finder and its escape proxy, imported from
P5T1's files unedited. The three theories on the same Galaxy term:
- **N (Newton = LCDM for a cluster):** Plummer potential only.
- **U (unscreened law):** the same solver with L* = 0 (lam2 = 0: AQUAL with mu = x / (1 + x), the record's law).
- **B (form B):** L* = 25 pc (adopted), and the footing's D10 floor (21.68 / 22.85 pc) printed beside.

**The Galaxy at the solar circle.** P5T1's spherical Hernquist law model g_mw(R, M_b, a0) at R_0 = 8.2 kpc. Primary:
E_hi (M_b from E2's kinematic total 2.0592e-10 m/s^2 at 8 kpc, i.e. the actual field near the Sun, x_e about 2.2 / 1.8
canonical / alt). Variant E_mid (M_b 6e10). The Galactic term Phi_MW(R_0 + z) - (1/2) Omega^2 (R_0 + z)^2 is the
same for all three theories (circular orbit). The vertical (disc) tide is not modelled (axisymmetric about the
centre-cluster line), stated.

**The cluster grid.** r_t = 5, 7, 10, 14, 20, 25, 30, 40, 50, 70, 100, 150 pc, where r_t is the Newton point-mass
Jacobi radius (G M / (Omega^2 - dg/dR))^(1/3) on the primary Galaxy; M follows from r_t. Plummer scale a = r_t / 4
(primary); a = r_t / 3 and r_t / 5 are variants.

**Numbers per (footing, r_t, theory):** saddle radii r_L1 (inner, toward the Galactic centre, leading tail), r_L2;
depths d1, d2; Delta = (d2 - d1) / mean depth (the normalised L1/L2 barrier asymmetry Delta_Phi_12; positive: L1
lower, leading tail richer); A(eps) = tanh(Delta / (2 eps)) for eps 0.05, 0.1 (primary), 0.2; and the switch fraction
s(r_t) = (A_B - A_N) / (A_U - A_N) at eps 0.1 (printed only where |A_U - A_N| >= 1e-4).

**The L* sweep (information; L* stays adopted).** L* = 0.5, 1, 2, 5, 10, 15, 20, 25, 30, 40, 50 pc, for r_t = 10 pc
(open-cluster class) and r_t = 50 pc, both footings, primary Galaxy: A_B - A_N at eps 0.1. At each L* the marks are
computed from C6's printed numbers only (no new solve), by log-log interpolation in L* between C6's 24 / 50 / 90 pc rows
and by the fitted power law below 24 pc:
- **Cassini:** max Q2 (C6's upper value per footing) < 9.0e-27 s^-2 (CQ2X1's line) -> PASSES; also printed: C6's Route N
  bound (passes for L* >= 0.069 / 0.063 pc).
- **Planets:** Mars ratio 0.173 (24 / L*)^2 < 1 and Saturn ratio 0.035 (24 / L*)^2 < 1 -> PASSES (printed beside;
  the brief did not ask for it, but it bounds L* more tightly than Cassini).
- **Wide binaries:** gamma_v - 1 = 8.1e-6 (24 / L*)^2 at 20 kAU; mark NEWTONIAN KEPT if < 1e-3 (a line chosen now, a
  factor of about 400 below the unscreened boost gamma_v - 1 of about 0.4 that DR4 lanes target). The L*^-2 law needs
  L* >> 20 kAU (0.1 pc); below L* = 2 pc it is printed as EXTRAPOLATED.

**Stage-1 words (per footing; primary Galaxy, a = r_t / 4, eps 0.1):**
- Open-cluster class = r_t in {7, 10, 14} pc. Halo class = r_t in {50, 70, 100} pc.
- **SPLIT VISIBLE** for a class if max over the class of |A_U - A_B| >= 0.035 (P5T1's 1-sigma line for about 400 stars
  per tail); else **NO POWER (STATIC PROXY)**.
- **SWITCH ACROSS L*** (shape): s <= 0.25 at every r_t <= 10 pc and s >= 0.75 at every r_t >= 70 pc; **NO SWITCH**
  otherwise; **NO SWITCH TO SEE** if |A_U - A_N| < 1e-4 at every r_t.
- **SIGN:** LEADING RICHER if A_U - A_N > 0 at r_t = 10 pc, else TRAILING RICHER (form B's sign printed beside).
- **Halo globulars at their own R_GC (information, feeds stage 2):** Pal 5, NGC 5466, NGC 288 from
  `real_research/data/globular_clusters/baumgardt_gc_parameters.tsv` (R_GC, mass, rh_l = a, Baumgardt r_t printed),
  Galaxy E_mid as P5T1, L* 25 pc and floor; N / U / B as above.

## Stage 2: the data (published Gaia tail counts only)

**Inputs.** Disclosure: the criteria text above this line and the word rules were written before the literature
report arrived; `TTA1_INPUTS.md` (which catalogue is primary, which is the C-SEL second) was written after the lead had
read the published counts, before any TTA1 number. Only published leading/trailing star counts (or a published ratio with its uncertainty) from Gaia-based
tail-membership papers, listed with their reading level (FULL TEXT or ABSTRACT, PROVISIONAL) in `TTA1_INPUTS.md`,
written from the literature reading and committed with these criteria, before any TTA1 number. Small public tables may
be fetched (each fetch logged with URL, size, md5). Nothing is read from a figure by eye.

**Per cluster:** A_obs = (n_l - n_t) / (n_l + n_t) with Poisson sigma = sqrt((1 - A_obs^2) / (n_l + n_t)); if only
q = n_l / n_t +- sigma_q is published, A = (q - 1)/(q + 1) with sigma propagated. A published Newtonian model spread
(e.g. epicyclic-overdensity scatter from the authors' own Newtonian N-body runs) is added in quadrature as sigma_mod
where it exists; otherwise sigma_mod = 0 and the word carries "no model scatter".

**Predictions graded:** the record's own stage-1 proxy A_N, A_U, A_B at each cluster's r_t (the open clusters at the
solar circle, the globulars at their own R_GC), eps 0.1 primary. A published MOND N-body asymmetry (another team's code
and interpolation, not the record's law) is printed beside as U-lit, never in the word.

**chi2 per class and theory:** chi2_X = sum over clusters of (A_obs - A_X)^2 / (sigma^2 + sigma_mod^2), p from chi2
with N_clusters dof.

**Words per cluster class (per footing):**
- **NOT EVALUABLE (NO DATA):** fewer than 2 clusters in the class have usable published counts.
- **NOT EVALUABLE (NO POWER):** max |A_U - A_B| over the class's clusters < 1 sigma of the most precise cluster in the
  class (the data cannot split the screened and unscreened predictions), whatever the fit.
- **NOT EVALUABLE (NEITHER DESCRIBES THE DATA):** p < 0.05 for N, U and B alike.
- **UNSCREENED PREFERRED:** chi2_B - chi2_U >= 3.84, p_U >= 0.05, and the sign of A_obs - A_N agrees with the sign of
  A_U - A_N in at least 3 of 4 (or 2 of 3) clusters (a law effect has one sign; encounters give random signs).
- **SYMMETRIC (NEWTON-LIKE):** p_N >= 0.05 and chi2_U - chi2_N >= 3.84 (the data prefer Newton's symmetry over the
  unscreened law).
- **FORM B CONSISTENT:** p_B >= 0.05 and neither of the two words above. In the open-cluster class form B is close to
  Newton by construction; the word then carries "(form B and Newton do not split here)" if |A_B - A_N| < 0.2 sigma.
- Precedence: NO DATA, NEITHER, NO POWER, UNSCREENED PREFERRED, SYMMETRIC, FORM B CONSISTENT (a class that no
  prediction describes is said so first, even when the predictions cannot split each other).

**Systematics, stated before the data as controls (each prints; FRAGILE if it changes the word):**
- **C-SEL (selection):** the membership methods (e.g. the compact convergent point) and parallax completeness differ
  between a tail pointing towards the Sun and one pointing away. Control: add sigma_sel = 0.05 in A in quadrature to
  every cluster; and where two independent published tail catalogues exist for one cluster, use their A difference as
  sigma_sel instead. FRAGILE if the word changes.
- **C-EXT (extinction):** nearby clusters (< 200 pc for three of four) have small extinction; a cluster whose source
  paper names extinction or crowding as limiting its tail counts is dropped (cluster NOT EVALUABLE), stated.
- **C-AGE (tail length vs age):** the count window must lie inside the tail length the cluster can have built (drift
  speed of order 1 km/s ~ 1 pc/Myr times age); a window longer than that is flagged; ages printed.
- **C-GMC / BAR (non-gravitational-law asymmetry):** GMC or massive-object encounters (e.g. the encounter proposed for
  the Hyades) and the Galactic bar / spiral arms can make tails unequal under any law. The lane cannot compute them.
  The sign-coherence requirement in UNSCREENED PREFERRED is the only guard; any UNSCREENED PREFERRED or NEITHER word
  carries "an encounter / bar origin is not excluded by this lane".
- **C-EPS (proxy calibration):** the words are re-graded at eps 0.05 and 0.2. FRAGILE if the word changes.

## Gates (all must pass, else stage 1's word is NOT EVALUABLE)

- **K1 (Newton limit):** B with L* = 1e4 a reproduces N: |A_B - A_N| < 1e-3 at r_t = 10 and 100 pc.
- **K2 (P5T1 reproduction):** TTA1's import of P5T1's machinery reproduces P5T1's printed Pal 5 canonical E_mid floor
  numbers Delta_N +6.441e-04 (to 1e-6) and dA(0.1) +0.0015 (to 5e-5).
- **K3 (self-force from the gradient, P5T1 D4):** U with the centre at 1e7 a (uniform field) gives |F| below 5 % of F
  in the real radial field at r_t = 10 and 100 pc (AQUAL conserves momentum, so a uniform field exerts no extra
  self-force; F comes from the gradient, not from the grid). Information beside it: Delta_U in the uniform field (the
  law's second-order odd term, which a uniform field does allow, since |g_e + g_cl| is not even in z), so the
  gradient and nonlinear parts of the asymmetry are separated.
- **K4 (convergence):** nper 17 -> 24 and Nt 16 -> 32 each change A_U - A_N and A_B - A_N by < 0.002 at r_t = 10 and
  100 pc (canonical, primary).
- **K5 (Newton saddles):** the N saddles equal the Plummer tidal root to 1 % (P5T1 D2), and Delta_N has the sign of the
  third-order Galactic term with ratio in [0.5, 2] to its estimate.
- **K6 (background vector):** the background's face components equal finite differences of Phi_MW inside 10 a to
  2 x (pi / Nt)^2 / 24 x_e (the angular truncation of the central difference, the value P5T1's A1 identified), and the
  r faces alone to 1e-4 x_e.
- **K7 (mirror):** the solve with the Galactic centre on the other side is the exact mirror (1e-8), F flips (1e-6).
- **K8 (convergence of every solve):** scaled residual < 1e-10 for every solve (P5T1 D5).

## MUTATE (separate outputs `*_MUTATE.*`; must flip a word, exit 1)

- **M1 (stage 1):** the Galactic centre is placed on the +z side in the U and B cluster solves while the L1 / L2 labels
  are kept: the SIGN word must flip (LEADING RICHER <-> TRAILING RICHER).
- **M2 (stage 2, the grader):** two planted data sets at each open cluster's published total n_l + n_t:
  (a) A = A_B (form B's own prediction) for every cluster: the class word must be one of NO POWER, FORM B CONSISTENT,
  SYMMETRIC; (b) A = +0.30 for every cluster: the word must be NEITHER DESCRIBES THE DATA or UNSCREENED PREFERRED.
  The two sets map to disjoint words, so at least one differs from the real-data word: that one is the flip.
A MUTATE run that does not flip fails the lane.

## Lean

`TTA1.lean`: the printed deciding numbers (as rationals from the outputs) and the lines; the stage-1 and stage-2 words
by `decide`. Exit 0 on the real numbers; a MUTATE twin with one planted wrong number (or one flipped word) must exit 1.

## What this does not do

No N-body, no Coriolis, no eccentric or vertical orbit, no disc shocks, no bar, no GMCs; no MOVE reading; no re-fit of
L* (the sweep is information); no change to any frozen file; no score of form B against LCDM beyond the words above. A
proxy NO POWER says that by this mechanism the tails cannot see L*; it does not say tails cannot test gravity.

## Review

An independent Opus review reads these criteria and the script before the first full run; every change it causes is a
dated departure in `DEPARTURES.md`, committed before the run.
