# CLOSURE BRIEF: the four open problems of form B, for an independent attempt

## 0. What this file is

Written 2026-12-09 02:27 UTC. A self-contained brief for a reader who has not seen the repository's work since October 2026.
Its purpose is to let that reader look for the missing mechanisms without re-proposing ideas the record has already tried
and shut. Every number is copied from a committed result file; the lane id (the record's short name for one frozen,
graded computation) stands beside it, and section 11 gives each lane's folder. Paths are relative to the repository root.

**Status: information for the reader's own attempt. Nothing here is adopted. No gate word changes.** The constants
kappa = 1/2 and the cold share 5.41 are FITTED, not derived. The two footings (two values of a0) are never pooled.
Conventions match this folder's LOOP_CONDUCTOR.md: pre-registered gates and kill conditions stated before any number,
honest fails kept verbatim, and a result is banked only if it is machine-checked (a script with a stated exit code, or a
Lean file that compiles, with a deliberately wrong twin that must fail).

## 1. The theory in one screen

**The law** (CLOSURE_SHEET of lane FRZ1, the record freeze of 2026-12-08): g^2/(a0 + g) = g_N, that is g = nu(y) g_N with
nu(y) = 1/2 + sqrt(1/4 + 1/y) and y = g_N/a0. Here g_N is the Newtonian acceleration of the baryons and g the true one.
a0 = kappa c sqrt(G rho_DE) with kappa = 1/2 FITTED, rho_DE the dark-energy density. Two footings, never pooled:
canonical a0 = 9.3603e-11 m/s^2 and alt a0 = 1.1312e-10 m/s^2. The cosmic cold share is 5.41 times the baryons, FITTED
to the cosmic microwave background (the row G14 passes by construction).

**The action** (covariant_push_2026_10_22/V3_FULL_PICTURE.md, section 1; it builds on the khronon action of Blanchet and
Skordis, arXiv:2404.06584, "in its literal healthy form"):

    S = (c^3/16 pi G) Int sqrt(-g) [ R - 2 J(Y) + 2 K(Q) ]  -  (gamma_L/2) Int sqrt(-g) (D_i P^i)^2  +  S_m[g, matter]

- tau is the preferred slicing (the khronon, here called "the clock"), A_mu its acceleration, Y = A.A/c^4. P is an
  independent spatial covector on the slices (the "polarization").
- J = J_x = Lambda - 2 a_geo^2 [u - ln(1 + u)], a_geo = a0/c^2, u = sqrt(Y)/a_geo. POSTULATED.
- K(Q) = mu_K^2 (Q - 1)^2 is the dust sector. mu_K is the stiffness scale of that dust.
- The stiffness gamma_L = K Lstar^2/2 exists only to screen the Solar System. The adopted form is the switched stiffness
  -(gamma_L/2)[max(D.P, 0)]^2 ("v3s", adopted 2026-10-23), with the adopted screen length Lstar = 25 pc (FRZ1);
  the outer globular clusters require Lstar >= 21.7 / 22.9 pc (lane D10).
- In the static, isolated, spherical limit with mu_K = 0 and no screening, the field equation is
  div[mu(|grad psi|/a0) grad psi] + mu_K^2 psi = 4 pi G rho_b with mu(x) = x/(1 + x), which gives exactly the law above
  (the "simple-mu" law). It does NOT give g^2 = g_N^2 + a0 g_N; the two laws are different and are not interchangeable.
- "v3 has one cold field, and it is the same field that carries the law" (V3_FULL_PICTURE section 4.1). The clock's
  coupling weight is fixed at 1 by kinematics; weight 1 gives the law exactly, weight below 1 an acceleration floor,
  weight above 1 never the deep law (Lean-certified there).

**The clock's two jobs.** Where the clock falls freely with the expansion, its conserved charge is cold dust: this is the
record's "cold dark energy", a gravitating field component, not a particle. Where the clock stands still in a galaxy, the
same charge carries the law's extra pull (the "phantom" mass).

**The six rules of form B** (closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md):
1. Fields: the metric, one clock field that picks a slicing, and a polarization on its slices; matter couples to the metric only.
2. One conserved charge: the clock equation is a conserved current; the universe carries 5.41 units per unit of baryons.
3. Falling clock: where the clock free-falls with the expansion the charge is cold dust (w = 0).
4. Standing clock: the law, with a0 = kappa c sqrt(G rho_DE), kappa = 1/2 FITTED.
5. Counted once: a halo is made of the charge its region brought; a hot system holds 5.41 times the baryons that fell in. A rule, not a solution.
6. The joint: in a system slower than v*(z) (v*(0) = 668.5 / 807.9 km/s) the cold component is the law's own halo, unscaled, inside the third caustic R_3 of the clock's infall; outside R_3 the reference layout; faster systems keep the reference layout everywhere. A rule, not a solution.

## 2. Scoreboard: 10 PASSES / 5 FAILS / 2 NOT DECIDED on each footing (FRZ1)

| gate | what it tests | which way the model misses | size (canonical / alt) | LCDM (like-for-like ledger LFX1) | the record's "single thing that would change it" |
|---|---|---|---|---|---|
| G0b | rule 6 derived from the action | rule 6 is put in by hand | the clock's own flow gives 1-7 % (2-12 % seeded) of rule 6's charge | no rival analogue (a derivation gate) | "rule 6's charge derived from the action's own clock flow" |
| G2 | wide binaries in the registered boost band | form B is Newtonian at 20 kAU | gamma_v - 1 = 8.1e-6 against a band of 1.1614-1.1814 / 1.1917-1.2267 | SHARED FAIL (both predict 1.000) | "a screen that is healthy and meets every line", adopted in place of form B's; "none on record" |
| G10c | low-surface-brightness discs: AGC 114905 and 105 gas-rich ultra-diffuse galaxies (HUDs) | the law predicts too much acceleration | AGC 114905 -0.727 / -0.765 dex; HUD median -0.647 / -0.686 dex | SHARED FAIL (LCDM -0.60 to -0.68) | measured inclinations and distances that lift the offset above the line |
| G11a | weak lensing around galaxies (KiDS) at 0.5-1.1 Mpc | the model is short of the data | +0.142 dex (+6.2 sigma) / +0.139 (+6.0 sigma) on the gate's own sample; around host-free lenses only a soft miss (+0.085 / +0.082 dex, 2.4 / 2.3 sigma, on the newer shear; section 6) | SHARED FAIL (unfitted LCDM fails worse) | about +0.14 dex more lensing at 0.5-1.1 Mpc "from the completion itself" (radial shape, not level) |
| G13a | outer shear around the heaviest clusters | the model is short of the data | Z = +4.41 statistics only (+3.0 to +3.5 with systematics), line Z <= 2 | FORM B ONLY, but FRAGILE on LCDM's side | "an outer-shear re-analysis reading Z <= 2" |

The two NOT DECIDED rows: G15 (the registered wide-binary label, undecided with gamma-hat 1.1375 / 1.1575) and G16 (Milky
Way vertical field and pulsar accelerations, NOT DECIDED by Carl's decision of 12-07; the exact-field reading alone fails).

## 3. PROBLEM 1: the joint (G0b)

**What a solution must do.**
- Supply the amount. The law's enclosed charge at radius x r_M is X(x) = (sqrt(1 + 4x^2) - 1)/2 baryon masses M_b
  (NOGO1, the no-go assembly of 2026-11-24, hypothesis H7). Inside the radius R_k it needs 5.78-21.41 / 6.39-23.58 M_b,
  while a seeded patch with the law on turns around 2.0 M_b (lane CSD1, quoted in SWE1). Out to turnaround an isolated
  galaxy needs 83.6-231.8 / 91.9-254.9 M_b.
- Act where rule 6 says: inside R_3 = 0.535 R_fold today (R_fold being the clock's fold caustic), for systems slower than v*(z).
- Close the gap between 1-7 % (2-12 % seeded) and 100 % of rule 6's charge (FRZ1, G0 row).
- Count once. The Poisson source is rho_b + N_tot, where N_tot is the total conserved charge of the clock, "not div P
  alone and not the quadratic field energy" (NOGO1 H1). A halo may not be counted as charge and again as a field.

**The proven walls.** Each holds under stated assumptions; a proposal must say which assumption it drops.
1. NG-P, parity (DSW1, the dynamical-switch lane): "No function of an element's instantaneous local data equals
   Theta(n - k) for k >= 2." In a harmonic core the flow is exactly periodic while the stream count n grows by 2 per period.
   Assumption: the count is read from present data. Consequence: a switch needs a memory variable per element.
2. NG-E, memory as a field on space (DSW1): the switch is shared by every stream at a point, so it is not per element,
   and the held region is a critical bubble (unstable in 16 of 16 cells per footing). Assumes a local autonomous action,
   a thin wall, and an exterior tilt that does not fall outward faster than the held phase's energy cost.
3. NG-L, memory carried per element (DSW1): a conservative counter cannot count (fidelity 0/400); no single latent heat
   fits, any one misses some elements by at least 1.25-1.49 v_f^2 (v_f the flat rotation speed).
4. Cost lemma U1 (CKC1, the count-carrier lane): switching the stiffness at fixed charge costs (K n/2)(mu_in^-2 - mu_out^-2)
   per unit charge "whatever carries the switch". That is 5.65-128.6 times (canonical) and 10.6-241.5 times (alt) the
   largest infall energy, payable in 0 of 16 cells. The dust-to-held move must land on the law's layout within
   0.0087-0.0353 / 0.0066-0.0269.
5. The amount wall (SLR2a, action-level keys): charge inside the turnaround radius cannot exceed what turned around:
   Q_ta/M_b <= 1.121 (one-Gyr ramp) and 1.584 (switched on at once), both footings, against 59.49 / 59.50 needed.
   "It gathers about one baryon mass, whatever happens at the fold." With self-gravity the bound moves to 1.727.
6. The supply depends on the external field (SWE1): the no-go's supply leg (the patch supplies 59.49 / 59.50 M_b) holds
   in 0 of 12 cells at 0.01 a0 and at the Milky Way's own field (0.012724 / 0.010529 a0), and fails in 12 of 12 at
   0.02 a0. The crossing is e* = 0.013988 / 0.013986 a0 for the whole halo. This removes route C2 at high field only;
   "G0b is not moved", since delivery (route C3), the key and the switch cost are untouched.
7. "Take the law off the clock and it has no source" (JCL1, the joint closure statement, section 5, from lane FLH1).
8. One length: the dust's Jeans wavenumber is exactly mu_K at any density (JCL1). The stiffness must be >= 198 per Mpc
   by redshift 3400 and >= 8.89e6 per Mpc at nucleosynthesis, but <= 1.00 / 0.77 per Mpc in host-free KiDS wells (NOGO1 H10).
9. No outlet: the polarization and screening sectors carry zero energy flux at any front speed (JCL1, lane OUT1).
10. No bounded static halo: an edge where the field falls to zero forces negative dust (NOGO1 route C1).

**Routes the record leaves open** (DSW1 section 2). (a) Keep the memory per element and add an escaping radiation
continuum, a further field, "that takes at least about 1.3 v_f^2 per unit charge at the switch and traps the counter".
(b) A persistent multi-stream exterior whose tilt falls outward faster than the held phase's cost at R_k. "Either way the
outlet is a sink." A friction sink tried as a control stopped the charge but over-filled R_k. JCL1 section 9 asks for a
term outside the family that sources the law without the conserved charge, holds two lengths, pays the switch and
carries energy away. The nearest miss on record (AEK1, kinetic terms on the law's frame) folds at its centre in 12 of 12
cells, and the law's own term sits exactly on a pole, so its remaining healthy choice is a tuning.

**Not computed** (JCL1 section 7, DSW1 section 5, SWE1): a relativistic moving-front solution; a non-spherical collapse
of the frame; a thick wall (width about R_k); label-space coupling between elements; where the 17.9 M_b left over at
0.02 a0 sits; the turnaround radius in an ambient field; whether the clock stands out to turnaround in that field.

## 4. PROBLEM 2: the screen (G2 against G6)

**The trade.** A screen short enough to let wide binaries (2-30 kAU) feel the boost leaves the outer globular cluster
Pal 4 (half-light radius about 23 pc) unscreened, and Pal 4 then prefers Newton (RGT2, the re-grade of a filtered form).
"On this record G2 and G6 cannot both pass with a single length." ALT1 (screen alternation) shows that with the Solar
System kept, every local variable (size, density, tidal strength, internal acceleration) needs at least 3 switches or has
no screen, because Pal 4 sits between the binaries and the galaxies on every ordering. A two-variable screen (for
example size and external field) is not excluded. JGS1 swept 1,509,789 completions per footing: "NO MEMBER PASSES";
form B itself has the best tally; "no step screen in this family passes G2's letter" (best bins chi2 19.85 / 23.03,
line 14.07). "The binaries' 2-30 kAU profile asks for a smooth turn-on, not a step."

**The data, at equal strength.** The registered pipeline on Gaia DR4 gives gamma-hat = 1.1375 +- 0.0475 (canonical) and
1.1575 +- 0.0487 (alt), fit errors only (closure_2026_12_02/CLOSURE_STATEMENT_GAIA_DR4_2026-12-02.md); with the total
error 0.0629 / 0.0572 the label is UNDECIDED (FRZ1, G15). Independent public DR4 analyses, not peer reviewed, lean
Newtonian once companions are purged (scan DR4LIT5). The registered estimator run on one such analysis's own pairs gives
1.1700 +- 0.0500 / 1.1625 +- 0.0525 (DLC1), so the difference sits in the estimator or in pairs outside 2-30 kAU. On
planted mocks that analysis's binned statistic does not mask a planted boost (EBM1). The bins also fit "Newton plus a flat
offset" better (chi2 5.14) than the best filter row (RGT2), and "the excess may be contamination" (SFA1).

**Carriers tried and why each fails** (FRZ1 section 3): the khronon screen C5 is a ghost on both footings (GMA1);
generalised QUMOND is unstable in coherent near-thermal cold sheets, stabilised only for non-thermal dispersion >= 0.5 km/s
(GQS1); the field-value key is healthy but its screen edge is about 17 AU, so it cannot reach kAU (HSK1). The filtered
potential action (SFA1) is healthy non-relativistically, and its Gaussian member meets every line on canonical at one
grid length (6.49 kAU) and on no length for alt; RGT2 grades it at 6.978 kAU: G2 passes "AT THE EDGE" and "POST HOC",
G6 FAILS (Pal 4 Newton preferred by Delta >= 15.05 / 17.04). Its relativistic lift (lane SFR1) is UNSTABLE:
"unfiltered negative charge grows as exp(k^2 ell^2/2)". The tidal screen swap (form B-T, RGT1) reads 4 / 7 / 2 / 4.

**The floor result (SEF2).** A bare cross term q = 2u A.D chi between the clock's acceleration A and the filter field chi
keeps the static law exact up to a constant rescale of G; the kinetic floor is K0 = kappa/(1 - kappa) with
kappa = 2u - u^2 (here kappa is a coupling, not the a0 constant), with no ghost for 0 < u < 1. A joint window of 660 of
2,300 cells exists on both footings (kappa from 1e-12 to 1e-5, the coupling lambda_s from 1e-12 to 1.8e-4). Limits: frozen
per-mode Fourier model; no nonlinear covariant action beyond this one term; the cross term's coupling to matter is not modelled.

**The moving-Sun test (MSP1).** The Sun moves at about 370 km/s through the preferred frame. On SEF2's window the planets'
lines are met in 637 of 660 cells (canonical) and 590 of 660 (alt); the failures sit where the band khronon's speed is near
v (a resonance). Frozen-Fourier estimate, not a field solve.

**The moving-system boost (MSB1; its RESULT file is on record).** The boost survives motion for binaries at 370 km/s and
galaxies at 600 km/s only in 92 of 660 cells on each footing, exactly the cells with lambda_s >= 3.16e-5; all 92 also
pass MSP1. Galaxies set the cut. Information only.

**Not computed** (JGS1, SFA1): a smooth two-variable screen (size and external field) graded on every row; a local
kernel between the two SFA1 members; a finer length grid for alt; G6 graded for the filter action; any action for a template.

## 5. PROBLEM 3: the faint gas-rich galaxies (G10c)

The law predicts more acceleration than these galaxies show: AGC 114905 by -0.727 / -0.765 dex and the median of 105 HUDs
by -0.647 / -0.686 dex (RTG10, the red team of the G10 rows). The radii are far beyond any screen length, so it is the law
itself that misses (JGS1). LCDM on the same chain also fails, -0.60 to -0.68 dex (LFX1). Newton on baryons alone gives
+0.459 at the corner below, and 23 of 105 HUDs sit below baryons-only Newton on the central chain (HCR1).

**The corner.** HCR1 combined every justified correction in one chain: median -0.422 [-0.502, -0.285] canonical and
-0.459 [-0.540, -0.323] alt, against a line of -0.10. LCDM on the same corner: -0.361 [-0.495, -0.265] (primary), every
combination FAILS LOW. The joint gain is +0.225 / +0.227, less than the sum of single gains.

**Causes tested** (HCR1, best single gain from the central chain, canonical): inclination +0.144; rotation-curve shape
+0.060; HI turbulence (4-10 km/s, acting jointly with asymmetric drift) +0.016; asymmetric drift is on in the central
chain (no separate size is given); distance scale +0.024; stellar mass-to-light +0.028; external field at 0.01 and
0.05 a0: corner unchanged (-0.422). AGC 114905 would need its inclination 7.5-9.4 sigma below the measured 31 +- 2 deg;
the HUDs would need a population-wide inclination error of 2.4-2.5 times the record's (RTG10).

## 6. PROBLEM 4: the amounts (G11a lensing and G13a clusters)

**Lensing.** On the gate's own sample the 0.5-1.1 Mpc group is short by +0.142 / +0.139 dex (FBR1, via FRZ1); on the
isolated-lens chain it is +0.185 / +0.181 (LFX1). Around host-free lenses on KiDS-1000 the outer groups fit (+0.034 /
+0.031 dex) and the row fails on the innermost group (HFG1, via EHS1). On the newer KiDS-Legacy shear the same stack
reads FAILS, FRAGILE: the 0.5-1.1 Mpc group is +0.085 / +0.082 dex (2.41 / 2.32 sigma), chi2 63.3 / 59.8 passes its
line, and the additive form of the data passes (KLG1). The external field does not supply the shortfall (EFG1).

**Clusters.** ZN4's outer key reads Z = +4.41 (line Z <= 2). Moving every named systematic by its stated error leaves
+2.69 / +2.65, and +2.18 / +2.15 in the easiest cell (RTG13). Applied jointly at the generous corner it reaches the
line in one f* cell (+1.751 / +1.739 at h 0.672), but the frozen word is NOT EVALUABLE and the strict corner stands at
+3.98 to +3.37 (CSC1). LCDM passes only because its halo is 1.8-1.9 times form B's fair-share mass, and fails with a
20 % hydrostatic bias (LFX1). LFX1's question: can the rule-6 layout let a cluster's cold charge exceed 5.41 times the
baryons it still holds?

**Edges and shells, and why neither ties the two together.** One edge r_e = f r_ta (EHS1): on the gate sample no edge
fits (canonical), because any halo big enough to fill 0.5-1.1 Mpc overshoots 1.3-2.7 Mpc. Around host-free lenses (alt)
one edge fits all five groups at f 0.4-0.6, but it exceeds the supply (68.7 / 75.6 against 59.49 / 59.50 M_b). For
clusters an edge moves the outer band by about 0.04 dex at most. A gravitating shell at turnaround (TAS1) fits clusters
only (post hoc; frozen word NOT EVALUABLE) at 0.075 r_ta with a tenth of the turnaround mass (Z +1.77 / +1.60). Applied
to the lenses it breaks the inner groups (5-7 sigma over, chi2 441.3 / 463.6). Its profile falls outward while the
observed excess rises.

## 7. Already tried and shut (do not re-propose without dropping a named assumption)

| idea | lane | why it is shut |
|---|---|---|
| switch keyed on local data (offset, expansion rate, acceleration, own density) | DSW1 C1E, NOGO1 H10 | already closed; NG-P parity |
| switch keyed on velocity dispersion or stream number | DSW1 C1D | held region is a critical bubble, 0/16 stable |
| per-element counter kicked at crossings | DSW1 C1L | conservative counter fidelity 0/400; needs a sink |
| stream-number functional | DSW1 C3 | its whole force sits on the zero-mass caustic set |
| rate-independent dissipation | DSW1 C4 | not conservative |
| entropy of a two-constituent medium | CKC1 (a) | cost lemma U1; needs compression >= 13-18 |
| geometric or label carriers | CKC1 (b) | a single-valued label passes a crossing only through the fold itself |
| hysteresis, two-branch free function | CKC1 (c) | ill-posed; carries one bit only |
| tidal (curvature) key for the stiffness | TDK1 via NOGO1 C5 | early value above every galaxy value, +3.92 / +3.88 dex at z 3400 |
| multi-stream clock with one shared law sector | SLR2a K1(a1) | no stiffness meets the early and held-well lines |
| one action copy per stream | SLR2a K1(a2) | charges never merge; law floor +0.15 dex at two streams |
| regularising curvature term | SLR2a K1(b) | window needs mu <= 0.2245 / 0.2138 |
| dissipative or viscous clock | SLR2a K1(c) | cannot carry two crossing halos (Bullet cluster) |
| smooth gates on the dust | SLR2a K5-A, K5-B | ghost on the expanding background |
| clamped flat gate | SLR2a K5-C | PARTIAL, FRAGILE; gives no amount |
| law moved off the clock | FLH1 via JCL1 | never switches on from a smooth universe |
| kinetic terms on the law's frame | AEK1 via JCL1 | folds at its centre in 12 of 12 cells; healthy choice is a tuning |
| tensor cone matched to the photon cone | TCM1 via JCL1 | engineered relation; edge still demands about 1 M_b beyond supply |
| an outlet inside the action | OUT1 via JCL1 | zero energy flux; momentum share at most 1.22e-6 / 1.35e-6 |
| creating charge from dark energy | JCL1 H2 | excluded by DESI |
| negative charge at the edge | NOGO1 H5 | exterior 5-28 % of the law at 100 kpc |
| truncated halo, re-read lensing | KRR1 via JCL1 | short by 0.68-0.77 dex at 0.5-1 Mpc |
| khronon screen C5 | GMA1 | ghost on both footings |
| generalised QUMOND screen | GQS1 | unstable in cold sheets |
| field-value screen key | HSK1 | screen edge about 17 AU |
| tidal screen swap (form B-T) | RGT1 | 4 / 7 / 2 / 4, worse than form B |
| two-length and tidal step screens | JGS1 | no step fits the binary bins |
| Gaussian filter action | SFA1, RGT2, SFR1 | G2 at the edge, G6 fails; relativistic lift unstable |
| changing the interpolating kernel | ARA3 family K | fails Cassini or planets; the one that passes fails G6 and G2 |
| modified inertia | ARA3 family B | lensing, 21 sigma |
| isotropic external field | ARA3 family A | gamma_v 1.23-1.33, above the band |
| distance screens (galileon, k-mouflage) | ARA3 family E | Cassini, or no action |
| two fields (relativistic MOND limits) | ARA3 family F | Cassini 6.13 times rising to 22-27; health |
| a light fermion as extra cold matter | PA18, PA21 | mixed cold amount fails the forest line under rule D1 |
| external field on lensing | EFG1 | does not help G11a |
| one edge on the halo; a shell at turnaround | EHS1, TAS1 | section 6 |

## 8. Causes tested against each fail

| cause | G0b | G2 | G10c | G11a | G13a |
|---|---|---|---|---|---|
| not in equilibrium | no route from infall to the static law (NOGO1 C3) | moving khronon: Newtonian in motion, health fails (ARA3 family N) | NOT TESTED | NOT TESTED | NOT TESTED |
| pressure support | dust pressure needs 533-1621 / 576-1756 km/s sound speed (OUT1) | NOT TESTED | asymmetric drift on; turbulence +0.016 (HCR1) | NOT TESTED | NOT TESTED |
| external field or host | supply leg depends on the field (SWE1) | isotropic field above the band (ARA3 A); two-variable screen NOT TESTED | corner unchanged at 0.01 and 0.05 a0 (HCR1) | does not help (EFG1) | NOT TESTED |
| motion through the preferred frame | NOT TESTED | boost kept in 92 of 660 window cells (MSB1) | NOT TESTED | NOT TESTED | NOT TESTED |

"NOT TESTED" means no result for that cell was found in the files read for this brief.

## 9. What a useful answer looks like

- An explicit term in the action, or an explicit rule, with every symbol defined and its units stated.
- A check against each numbered wall of sections 3 to 6, saying which assumption it drops and why the wall then fails.
- The numbers it must hit, on both footings: the amounts of section 3, the band and bins of section 4, the -0.10 line
  of section 5, and the lensing and cluster lines of section 6.
- A kill condition stated before any number.
- Machine-checkable where possible (a script with an exit code; a Lean file with a failing twin). Write "not computed"
  wherever nothing was computed.
- It will be graded by the record's own graders on both footings before anything is said about it.

## 10. Ground rules

- Never present a fitted constant as derived: kappa = 1/2 and 5.41 are FITTED.
- Form B assumes no dark-matter particle. A particle or medium proposal is allowed only with a checked reason it has not
  been detected, and is kept apart from form B.
- A halo is a comparison model only.
- Do not use a different interpolating function: the law is nu(y) = 1/2 + sqrt(1/4 + 1/y).
- Do not claim a pass. A template that meets data lines is not an action.

## 11. Lane folders (all read-only)

FRZ1 closure_2026_12_08/FRZ1_record_freeze; JCL1 closure_2026_11_28/JCL1_joint_closure_statement; DSW1
closure_2026_11_22/DSW1_dynamical_switch; CKC1 closure_2026_11_28/CKC1_count_key_carrier; SLR2a
closure_2026_11_20/SLR2a_action_level_keys; NOGO1 closure_2026_11_24/NOGO1_counted_once_halo_no_go; SWE1, JGS1, ALT1,
RGT2, SFA1, SEF2, MSP1, MSB1, LFX1, HCR1, KLG1, EHS1, TAS1, CSC1 under closure_2026_12_08/; RTG10 and RTG13 under
closure_2026_12_03/; ARA3 families in closure_2026_12_03/CLOSING_STATEMENT.md.

## 12. Not confirmed in the files

- The adopted stiffness blend ("Pi^6 blend", P9) is named in FRZ1 but its formula was not read for this brief.
- The meaning of lambda_s and the "band khronon" in SEF2 / MSP1 / MSB1 is defined in JPK1's criteria, not read here.
- G10c's line: HCR1 states -0.10; RTG10 and LFX1 grade against 0. Both are reported above where used.
- LFX1 writes G13a as "+4.41 / +4.07" under a canonical / alt heading; CSC1 shows these are two h cells of one footing
  (alt reads +4.407). Only the +4.41 value is used above.
- CKC1 gives the switch cost as 5.65-128.6 / 10.6-241.5 (prose "5.7 to 241"); JCL1 rounds it to "5.7-242".
