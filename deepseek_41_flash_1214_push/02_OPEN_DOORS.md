# Open doors — new ways to finish the theory, 30 December 2026

**Information only; adopts nothing; moves no gate word.** kappa = 1/2, 5.41 and L\* are FITTED;
footings never pooled. Cold dark energy, never a particle.

This file is a catalogue, not a claim. Each door names: the failing part it attacks, the foreign
idea imported, the first computation (script in `scripts/`, output in `outputs/`), and a kill
line. The first section lists the doors the record itself already names, so they are not lost.
Section 2 is new. Section 3 ranks what I would run first. Section 4 lists what not to reopen.

A door is written to be killable. If a reader cannot say what result would shut it, it is not a
door but a mood.

---

## 1. Doors the record already names (28 December hand-off, still open)

From `deepseek_push/HANDOFF_2026_12_28_TO_CLOSURE/JOBS.md` and `OPEN_PROBLEMS.md`:

| job | what | closes | state on 30 Dec |
|---|---|---|---|
| J-1 | a joining rule that tells a merger from a visit | parts 16, 21, 22 (the knot) | LTS3/LTF1's H1/H2 pass galaxies-in-clusters on alt; H3 (mergers) untested; satellites untested |
| J-2 | blind second program for part 1 | part 16 | done as LTF1's second program, but it was not blind |
| J-3 | the surface-weighing clock on the full card | one line outside the 18 sets | not started as a card |
| J-4 | one supply rule for the three gas-rich dwarfs | parts 1b, 2, 3, 4 | open; bench `evp1_lib.supply` |
| J-5 | second program for "no set passes" | the word | open |
| J-6 | grown clusters, then the Milky Way, for a surviving set | 13, 14, 8 | only after a pass at part 1 |

Doors D-05..D-08 below are four principled ways to do J-1; D-02/D-07 touch J-4; D-12 touches the
"why these numbers" problem (J-7 in the open-problems list).

---

## 2. New doors

### D-01 — Two-channel random mixing: the law, kappa, and a finite-N two-scale family

**Blockers:** the origin of the law's shape and of kappa = 1/2; the two footings (F-09).
**Foreign field:** random matrices / statistics of quadratic norms (the "random orthogonal
mixing" model of `astra_63_push/day19/THERMAL.md`, 19 Dec).
**Idea.** Two independent blocks of N three-vectors; a drive of length g is mixed by a random
orthogonal map in 3N dimensions with an independent vacuum block of norm N b^2; the readout is
the excess of two transverse channels. In the many-channel limit the exact integral is
`g_bar = g^2/(g+b)` — the simple-mu law itself — and the Gaussian moment plus
`E|A| = cH_Lambda/(2 pi)` gives b = a0 and kappa = 1/2. At finite N the same model predicts
**two** transition scales, `a_high/a_deep = 1 - 1/(3N)`.
**First computation.** `s05_two_channel_mixing.py` checks the exact integral to 1e-9, confirms by
Monte Carlo that N = 1, 2, 4 deviate from the limit by up to 18% (N = 1) and N = 64 matches it to
0.1%, and prints the ratios. `s09_finite_n_sparc.py` fits the finite-N kernel to the 153 SPARC
discs: with a0 fixed, N = 1 improves chi2 on canonical (165,172 vs 179,456) but shifts the mean
from +0.029 to -0.008 dex, while on alt N = 8 marginally beats N = infinity (159,302 vs 159,805).
No decisive preference; a fit with a0 free is the next step.
**Kill line.** If a0-free SPARC (or a second sample) prefers N = infinity over N = 1-4 by more than
the MC noise, the finite-N route to the footings is closed. If it prefers a finite N, the two
footings become a prediction and must be re-run with N fixed.

**Done, 30 Dec (`04_DO_IT_RIGHT_D01.md`, `s12_finite_n_exact.py`).** Exact Beta(1,(3N-2)/2)
kernel, a0 free: N = infinity is the best fit (rms 0.1327, chi2 159,355) and every finite N is
worse or equal; best a0 = 1.1335e-10 m/s^2 = 1.211 x canonical, 0.20% above alt. The s09 N=1
gain was a fixed-a0 mean shift, not a shape gain. **D-01 as a footing explanation is closed on
SPARC.**
**Odds.** The exact integral is solid (it is a theorem); the thermal step and the mixing model are
postulates. The finite-N footnote is a real, cheap test; the kappa claim is conditional on a
single unproved identification. Low-moderate that it survives as a derivation.

### D-02 — The hard-rod (Tonks) gas as the microscopic content of the push

**Blockers:** the origin of W(D) and its odd |P|^3 term; the "size" 16 pi; the nature of the medium.
**Foreign field:** 1D classical statistical mechanics — Tonks hard rods / lattice gas / M/M/1 queue.
**Idea.** The record's push energy is `U(D) = -D - ln(1-D)`, `E(D)=D/(1-D)`. That is exactly the
Helmholtz free energy of a 1D gas of hard rods with packing fraction D (Tonks 1936): p = n kT/(1-D),
E = p l/(kT). The same algebra is the M/M/1 queue mean wait. So the push is the excluded-volume
pressure of 1D rods. This supplies the |P|^3 term that the kappa_1000 seven tests said a smooth
local action cannot make (U = D^2/2 + D^3/3 + ...), without a new field.
**First computation.** `s04_tonks_gas.py`: derivative identity, Taylor coefficients 1/2, 1/3, ...,
the Tonks pressure to machine precision, D0 = 2/27 (a packing fraction of 7.4%), b/D0 = 1.015,
and the "size" ratio rho_Lambda c^2/(a0^2/(4 pi G)) = 4 pi/kappa^2 = 16 pi = 50.27.
**What it would take.** Identify the rods: flux strings, vortex lines, or 1D domain walls of a
medium; a 3D gas of lines has a line density and a stiffness. If the packing fraction today is
fixed by the rod network's formation, 5.41 and kappa might follow from a network counting problem.
**Kill line.** Show that no 3D gas of lines can have the D = 2/27 threshold and the 5.41 abundance
with a single line tension (two numbers, one parameter). Then the 1D picture is an analogy only.
**Odds.** The identity is exact; the read-off of D0/b is numerology unless a line network fixes
it. Worth a week, not a month.

### D-03 — The geometry of the a0-line is special relativity; and the knee chooses the kernel

**Blockers:** which interpolation is "the law" (F-04); the meaning of the knee; the G2/G15 bands.
**Foreign field:** 1+1D special relativity (rapidity), and Josephson junction I-V curves.
**Idea.** The a0-line `g_obs^2 - g_bar^2 = a0 g_bar` is exactly the mass shell
`g_obs = (a0/2) sinh u`, `g_bar = (a0/2)(cosh u - 1)`: g_obs is a momentum, g_bar a kinetic energy,
a0/2 a rest energy. The RSJ Josephson junction has the identical hyperbola
`I^2 - (V/R)^2 = I_c^2`. The calm-charge law `g_bar = g_obs^2/(a0+g_obs)` is a different curve; it
is the one the field equations actually derive and the one SPARC prefers.
**First computation.** `s01_kernel_sparc.py`: exact identity to 1e-13; three kernels table
(a0-line 4.6-15% low near the knee); SPARC means/rms and uncalibrated chi2 for all three; the
exact SPARC cut.
**What to run.** A proper likelihood with M/L free and a0 free (not done here) to set the
confidence on the kernel; then recompute the wide-pair G2/G15 bands with the chosen kernel (QW8
found they were computed with the RAR kernel while the theory's field equation uses simple-mu).
**Kill line.** If a0-free fits show the three kernels statistically indistinguishable on every
existing dataset, the kernel is not testable now and the summaries still must pick one by
definition (the action's).
**Odds.** The identity is a fact; the acute question is bookkeeping, not discovery. High value per
hour because it cannot fail.

### D-04 — eps and G: pick a convention and state it

**Blockers:** unstated 0.3% renormalisation of Newton's constant; two eps rules in code (F-05).
**Idea.** `g_N = g^2/(a0+g) - eps g` (balance) vs `(1-eps) g^2/(a0+g)` (AQUAL) differ by up to
3.85% near the edge; the large-g limit is `g_N = (1-eps) g`, so whichever convention is used, the
measured G differs from the action's G by 0.3% (sqrt(1-eps) on a0).
**First computation.** `s02_eps_audit.py`.
**Action.** Define the theory with one formula; say once whether G is the measured constant; put
the 0.30% and the 0.15% a0 shift in the "numbers by hand" table. This is a cleanup door, not a
discovery, and it should be shut before any precision claim.
**Kill line.** none needed.

### D-05 — Halo membership as the ground state of an assignment energy (Potts / min-cut)

**Blockers:** the knot, parts 16, 21, 22 (J-1).
**Foreign field:** statistical mechanics of the Ising/Potts model; graph cuts; nucleation theory.
**Idea.** The record's T4 "go over if its own height falls" is greedy coordinate descent on an
energy F that depends on the whole assignment of bits to halos. The principled replacement is
the **global** minimum of F (a 1D Ising with fields is exactly solvable by dynamic programming in
O(N); in 3D the binary submodular case is a min-cut). A domain of bits can lower F only as a
block (interface cost 2J per droplet); greedy cannot start, the global rule can — and the critical
droplet size is set by the field times the droplet volume against 2J, not by "1/400 of all bits".
**First computation.** `s08_potts_assignment.py`: a 20-site favourable block where greedy stays at
0 and the exact ground state puts 20 sites in halo 1 (F = -14); the critical length
L* > 2J/h; a two-centre toy where greedy and exact differ by whole droplets. It also states the
gap: GRH6's "wall" is local in D and supplies no interface cost J (F-07).
**What is needed.** A real J (from D-06 or D-07) and the actual fields H_k. Then rerun LTS3's H1
vs the global rule on the six orbits.
**Kill line.** If with a physical J the global ground state assigns to the cluster bits LTS3's
"held" rule keeps (or vice versa) and the wrong one passes GIC3's line, the criterion is wrong.
**Odds.** The variational principle is standard and probably right in spirit; the outcome depends
on J, which the record does not have. Medium.

### D-06 — A real interface: Ginzburg-Landau free energy for the calm order parameter

**Blockers:** the "wall" (F-07); the thresholds D0, b; the healing/joining rules; the knots.
**Foreign field:** phase-field models, Allen-Cahn / Cahn-Hilliard, classical nucleation theory.
**Idea.** Treat "calm" as a condensate order parameter phi (0 broken .. 1 calm) with a double-well
free energy plus a gradient term. Then (i) the interface has a surface tension sigma and a width
xi; (ii) a halo is a droplet; its wall energy scales as area (as a wall should); (iii) merging or
not is a droplet-collision problem with a known dimensionless number; (iv) breaking is a
nucleation event with a barrier; (v) D0 and b become read-offs of the potential, not inputs.
**First computation.** `s06_wall_vs_interface.py` solves the 1D quartic kink numerically:
sigma = sqrt(kappa lambda)/(6 sqrt 2) = 0.1186 at kappa = lambda = 1, width ~ 5 sqrt(kappa/lambda);
matching the record's b needs sqrt(kappa lambda) = 0.634. It also shows the record's smoothstep is
a bulk term (wall/push = 8.7, scaling r^3).
**What to run.** Fit a two-parameter potential to the record's S(D) and b, extract sigma, and
compute the critical droplet and the merger critical speed for the P/J runs. If a single
(kappa, lambda) reproduces b, D0 and the 1/6 rest line, that is a derivation of three hand
numbers.
**Kill line.** If no kappa>0, lambda>0 reproduces b and D0 together with a positive surface tension,
the double-well model is out; if it does but predicts a critical speed > c or a width > the halo,
out.
**Odds.** Standard, doable, likely to give relations among b, D0, and the wall width. Moderate.

### D-07 — Two-fluid / superfluid reading: sound speed, rotons, phase coherence

**Blockers:** the breaking speed w_b (F-06); "which halo"; healing; the drag q, K.
**Foreign field:** Landau's two-fluid hydrodynamics, Gross-Pitaevskii, superfluid helium.
**Idea.** "Calm" = superfluid component, "broken" = normal component; the push is the chemical
potential gradient; w_b is a Landau critical velocity (not the sound speed, which is superluminal
here: F-06); the "touch" drag q = 0.15 is mutual friction; the "wall" is the condensate's binding;
"phase coherence" (one condensate phase per halo) is a natural "which halo" label, with a
Josephson coupling that merges two condensates slowly and lets a fast visitor pass.
**First computation.** `s07_medium_numbers.py`: c_s^2/c^2 = 1/(1-D) = 1+g/a0 >= 1; w_b/c = 2.5e-3,
w_b/c_s = 2.4e-3; the thresholds in units of v_c and sigma. `s05` gives the mixing-model shape of
the same law. The next step is to write a 1D/3D GP equation with a roton minimum and ask whether
v_L = Delta/p_roton can be 750 km/s while c_s > c (it can: a roton gap far below the chemical
potential).
**Kill line.** If no gapless-plus-roton (or vortex) spectrum has both c_s >= c and v_L = 750 km/s
for any macroscopic density, the superfluid analogy cannot supply w_b.
**Odds.** The mapping of concepts is clean; actually deriving K, q, w_b is a research programme.
Low-moderate.

### D-08 — Geometric membership: Roche lobes / basins of the effective potential

**Blockers:** the knot; the "held" radius; tidal stripping in clusters.
**Foreign field:** celestial mechanics (Roche lobes, Hill spheres, catastrophe theory).
**Idea.** In a two-centre potential the set of points whose flow ends on a given centre is its
basin; the separatrix passes through the L1 saddle. That is a parameter-free geometric definition
of "belongs to" (no hand rest line). Merger = the saddle between the two minima annihilates;
visit = it persists. The MOND version of the Hill radius for a galaxy of mass m at R in a cluster
of mass M is r_H ~ R (m/M)^{1/4}/sqrt(2) (flat-curve tide). For the LTS3 cluster and the 1e11
galaxy at 500 kpc it is ~55 kpc (`s10_roche_mond.py`) — far outside 4/3 Re (6.7 kpc), so tides do
not touch the inner mass, consistent with GIC3; it is ~4x smaller than LTS3's "held" radius
(205 kpc, which is a binding radius, not a tidal one).
**First computation.** `s10_roche_mond.py` gives the MOND Hill/Roche radii for the LTS3 setup.
Not scripted here: a 2-centre field with the record's force law, a grid, gradient-flow basins,
then vary separation. (The 2D grid is a 100-line addition; the Hill formula is exact.) This is
the door I would pair with D-05.
**Kill line.** In AQUAL the field is not a superposition, so the naive two-centre potential may
not be the true solution; if the true nonlinear field has no saddle at the relevant masses, the
basin definition is empty. First verify with a small AQUAL solver.
**Odds.** The geometry is exact; whether the AQUAL field has the saddle is the question. Medium.

### D-09 — The knee as an observable: stop calling interpolations equivalent

**Blockers:** F-04; G2/G15; far-light predictions.
**Idea.** The three kernels differ by 5-15% at y ~ 0.03-3, which is exactly where wide binaries
(y ~ 0.01-0.1) and the outer parts of discs live. A 10% change in nu changes the predicted
velocity boost by ~5%; the wide-pair G2 band is a band of 16-23% boosts. The RAR kernel is not
the action's kernel, so the record's G2/G15 bands are not the theory's own.
**First computation.** `s01` (SPARC numbers). Next: recompute G2's and G15's bands with simple-mu
and with the a0-line; check whether any gate word changes. This is a few hours and may move a gate.
**Kill line.** If the band width from hidden stars dominates the 5% kernel difference, the knee is
not testable with existing wide pairs (record WPS1/WBM31 hint this).
**Odds.** High that it matters for bookkeeping; moderate that it changes a gate word.

### D-10 — The supply of cold charge: one rule from a galaxy's own history

**Blockers:** parts 1b, 2, 3, 4 (gas-rich dwarfs); the "law needs charge" edge.
**Idea.** At rest the law requires M_c(<r) = (a0/g(r)) M_b(<r): the medium is *demanded* by the
field. If a galaxy brought in X times its ordinary mass, the law holds only where g >= a0/X,
which is the origin of the edge R ~ sqrt(M). The three dwarfs need X = 15.7, 6.3, 0.4 (quoted in
EVP1), which mass and gas share cannot supply. Two live possibilities: a galaxy's own past
(how much it lost) or a second trait. A new one worth trying: let X be fixed by the *baryon
fraction locked in stars at the last crossing* (the same event that sets the shape), i.e. use the
star-formation history rather than today's gas share.
**First computation.** The bench exists: `evp1_lib.supply(M, s, P)` with parts 1, 1b, 2, 3, 4; a
new two-parameter rule can be swept over the 20,000-set search in minutes. Nothing new is needed
from me except the idea to tie X to a history variable rather than to a present-day ratio.
**Kill line.** No rule on either a0 that fits the three and keeps parts 1, 1b, 5, 6, 8, 19: then it
is the data (gas maps, tilts) that must decide.
**Odds.** The record has tried many; a genuinely new variable (history) is plausible but not
likely. Medium-low.

### D-11 — The far light: a neighbour-corrected stack, not a new theory

**Blockers:** part 7 (the one failure no theory escapes, ours or LCDM).
**Idea.** ENV2 found 81-85 of 100 "isolated" lenses have a neighbour of >= 1/10 mass within 3 Mpc
and 500 km/s. That is a *selection* statement: the gate's observable is contaminated. The door is
not theoretical: define a neighbour-corrected estimator on the existing catalogue, or wait for
Euclid/DESI lone lenses. The record already says "nothing to run"; I agree, and list it so no one
spends a week re-discovering it. (This is a data door, not a math door.)
**Kill line.** none; it waits for data.
**Odds.** n/a.

### D-12 — One field for rho_Lambda and a0: the 16 pi target

**Blockers:** the "numbers by hand"; the two-dark-components problem (F-08).
**Idea.** The record's two scales differ by rho_Lambda c^2/(a0^2/(4 pi G)) = 16 pi. If one field is
both the vacuum energy and the medium, a mechanism has to produce 16 pi. That is a concrete
number, unlike "why 1/2". Candidate sources: a 4D solid angle (4 pi) times a factor 4 from a
Dirac/fermion trace, or 8 pi from Einstein times 2 from the two transverse channels of D-01.
**First computation.** `s04_tonks_gas.py` prints 16 pi; `s05` prints the two-channel kappa. No
derivation yet. The door is to write the most general one-field action with a shift symmetry and
see whether the ratio of the vev's potential to the gradient energy is quantised.
**Kill line.** If the only way to get 16 pi is to choose the field's normalization, it is not a
derivation.
**Odds.** Low; but it is the only target I can name for "why the push matches the weight".

### D-13 — A causal completion: the medium is acausal (c_s > c), so what is the UV?

**Blockers:** F-06; the "health" gate G8; the action's status as an effective theory.
**Idea.** W(D) is fixed by the law and gives c_s^2 = c^2(1+g/a0) > c^2 at every g >= 0. Any
Lorentz-invariant UV completion of a fluid with that equation of state is impossible (a fluid
with c_s > c violates causality in the hydrodynamic regime). The record's escape is a preferred
clock: "with one clock for all that is no contradiction". That is a real choice with consequences
(micro-causality that singles out the clock frame). This door is to make the choice explicit: write
the action in a **khronon/khronometric** form with the clock's lapse N and ask whether a
causal completion exists in which c_s > c only for the clock-frame modes, like a Lifshitz
z > 1 sector. The known khronometric parameters (alpha_1, alpha_2) might be forced by the same
inequality that gives the law.
**First computation.** `s07_medium_numbers.py` gives c_s(D); the algebra is one line
(dp/deps = 1/(1-D)). A next step is to add the leading Lorentz-violating term k_ij k^ij and see
whether the dispersion of the push field can have c_s > c at low k while all signal speeds stay
<= c (a Lifshitz-like relaxation). That is a real calculation, not a script here.
**Kill line.** Show that a c_s > c hydrodynamic mode plus a single preferred foliation is
unstable at any nonzero coupling (like a ghost), or that the UV requires a new scale that
destroys the law.
**Odds.** This is a foundational worry more than a door; but a specialist will ask it. Low-moderate
that it yields a prediction.

### D-14 — Put the surface-weighing clock on the full card (record's own J-3), with a kill line

**Blockers:** the one line outside CLO1's 18 sets that passes clusters and discs-in-clusters.
**Idea.** The `kappa_1000/the_medium/one_pull/settled/kick/weigh/local/` line is the record's only
other candidate. Its "reach 100 kpc" passes clusters and discs inside them at a price
(non-local surface weighing, two hand lengths). It was never run in motion or on the 23-row card.
**First computation.** The record's own bench. The door is just to run it: write the law as one
page, go through EVP1's 22 parts, run the cheap at-rest rows first, then GIC3's orbits.
**Kill line.** The first part it fails that data cannot excuse; named weak spots: small galaxies
in clusters lose the law sooner, bunching of matter STRAINED (0.72 at worst, FAIL above 1), and
the reach was chosen after the small discs in Virgo were read.
**Odds.** The record says "at a price"; my guess is low, but it is the only non-rule-set theory
candidate and is cheap to card.

### D-15 — Re-count the askings (statistical bookkeeping as a door)

**Blockers:** F-03, F-10, F-11.
**Idea.** Not physics, but it decides how much any word is worth. The record's own pre-registration
culture is strong on numbers and weak on model versions. A "trial count" page — every version of a
rule, every re-asked known answer, every excluded check, with the resulting number of chances —
would let a reader price the LTF1 PASS honestly and would stop "CLEAN PASS" titles.
**First computation.** No script; a table. `01_WHERE_WE_WENT_WRONG.md` F-03 is the first entry.
**Kill line.** none; it is a method door.
**Odds.** High that it improves every future claim; not physics.

---

## 3. What I would run first (cheapest information per hour)

1. **D-03/D-09 kernel decision.** `s01_kernel_sparc.py` already gives the numbers; a short lane
   with a0 and M/L free would fix the confidence and then recompute G2/G15's bands with the
   action's kernel. This can only help; it may move a gate word, and it fixes F-04/F-09's
   bookkeeping.
2. ~~**D-01 finite-N fit** with a0 free on SPARC (`s05`, `s09`).~~ **Done 30 Dec, closed**: exact
   finite-N kernel, a0 free, N = infinity is best (`04_DO_IT_RIGHT_D01.md`, `s12`).
3. **D-06 + D-05 interface + ground state.** The joining rule (the knot) is the biggest blocker;
   both doors replace a hand rule by a standard variational object. Even a negative result
   ("no kappa, lambda fits b and D0") is a real theorem about the rule-set.
4. **D-02/D-12 Tonks and the 16 pi target.** Low odds, but it is the only "why these numbers"
   path that is not kappa numerology; the identity is exact, so a week of work has a clear target.
5. **D-14 surface-weighing clock** — because it is the record's own only alternative and cheap to
   put through EVP1; the hand-off asked for it.
6. **D-04 eps/G cleanup** — an afternoon, and it removes an unstated 0.3%.

J-2/J-5 (blind second programs) are not doors I would run before the above; the record already
has the right instincts there.

---

## 4. What not to reopen

* **More routes to kappa.** `kappa_1000` records 1,000 attempts (plus 1,052 earlier), all dead:
  394 fail a quick test, 594 leave something open, 12 pass all seven and are dead too; no formula
  is in the 116 written that is near 1/2. The seven tests (size, odd power, bending, every a0,
  field-or-scale, does it last, where is c) should be applied to any new kappa idea before a lane
  is opened.
* **The 18 changed rule sets of CLO1.** They were counted, not re-derived; do not re-list them.
* **The DBI / Blanchet-Skordis "bounded K(Q)" route.** Withdrawn (12-20) and misattributed.
* **More disc speeds to choose the law over halos, the photometric lens list (ENV3), WALLABY maps
  read by our own program (WCP2), the WBC13 sweep.** The hand-off says no; I agree.
* **The wish for a smooth local covariant action for the simple-mu law.** NCC1's `odd_push` proves
  no smooth Q between 0 and s gives the law at weak field; the record's own action is non-smooth
  at D0. A smooth completion must change the law or add a clock; do not spend a lane trying to
  evade this theorem without a new idea.

---

## 5. Numbers that look like reasons (do not quote them as evidence)

Writing these down so a later reader can see which coincidences have already been noticed and
not mistake them for derivations.

| number | value | status |
|---|---|---|
| a0 / (c H_Lambda) | 1/Z = 0.17275, with Z = 2 sqrt(8 pi/3) = 5.7888 | definition of kappa = 1/2 on rho_Lambda |
| c H_Lambda / (2 pi) | 0.15915 c H_Lambda | 8.5% below 1/Z; would be kappa = Z/(4 pi) = 0.46066 (the KCL1 "thermal" value), not 1/2 |
| a0 / (c H_0) | also 1/Z = 0.17275 | alt = the same a0 = c H/Z with H_0 instead of H_Lambda; ratio 1/sqrt(Omega_Lambda) = 1.2085 |
| rho_Lambda c^2 / (a0^2/(4 pi G)) | 4 pi/kappa^2 = 16 pi = 50.265 (computed 50.29 with H0 = 67.4) | the kappa_1000 "size" target; no mechanism |
| D0 | 0.08/1.08 = 2/27 exactly | a convention for 0.08 = 2/25 |
| E(D0) | 0.08 | the edge push |
| b / D0 | 0.0752/0.074074 = 1.0152 | 1.5% coincidence; no derivation |
| alt / canonical a0 | 1.2085 | = 1/sqrt(Omega_Lambda); N = 2 of D-01 gives 1.200 (0.7% off) |
| 5.41 | Omega_c/Omega_b = 5.36-5.38 | 0.9-1.6% above the Planck-like ratio; fitted to the CMB |
| a0 / (c sqrt(G rho_b)) | ~2.4 canonical | 5.41 is not the same 1/2 because rho_b is not rho_Lambda |
| 5.41 vs 16 pi | 5.41^2 = 29.3; 3 pi^2 = 29.6; 16 pi = 50.3 | unrelated; do not combine |

The one exact geometry found in this pass is the a0-line's rapidity parametrisation
(`s01_kernel_sparc.py`): `g_obs = (a0/2) sinh u`, `g_bar = (a0/2) (cosh u - 1)`. That is real
algebra, but the a0-line is not the calm-charge kernel and SPARC disfavours it (F-04), so it is a
fact about a rejected curve -- unless a later theory is built on it (D-03).

---

Termination line: deepseek_41_flash_1214_push doors; information only; adopts nothing; moves no
gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
