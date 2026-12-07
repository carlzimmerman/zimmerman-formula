PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA14 criteria: dark-medium halos from the medium's own formation physics, not from LCDM relations

Frozen and committed alone before any galaxy number of this lane. Never edited after; departures go in separate dated
files, labelled PRE- or POST-RESULT. Not blind: PA7, PA8, PA10, PA12 and PA13 numbers are known. kappa = 1/2 and
5.41 FITTED. Footings never pooled. Form B, rule 6 and P9 stay ADOPTED. Adopts nothing. Inside this folder the extra
component is the dark medium.

Lane id PA14 checked free on 2026-12-07: `ls particle_path_a/` lists PA1 to PA13 only; `git log --all --oneline | grep PA14`
is empty.

## 0. The question and why

Coordinating session, 2026-12-07, relaying the owner ("we need to open all lanes to see if we can get closure", then
"open the Path A halo formation lane too"): every Path A halo so far takes its mass from LCDM abundance matching
(Moster 2013, Behroozi 2013), its concentration from LCDM c(M) (Dutton & Maccio 2014, Duffy 2008) and h = 0.674
(PA7 CRITERIA.md section 3; PA8, PA10, PA12, PA13 import that compiler). PA12 RESULT.md shows these inputs set the
level (c +0.3 dex moves the rms 53.7 %, abundance +0.3 dex 37.5 %). This lane builds each halo from the dark medium's
own formation physics, with no LCDM relation, and regrades through PA12's joint gate G*.

## 1. Which classes are live, and the one picked

From `particle_path_a/README.md` and the RESULT files:

| class | lane | state | formation physics writable without a new free function? |
|---|---|---|---|
| two-phase medium, one phase rule | PA3 | NO RULE IN THIS FAMILY SORTS THEM | not live as a class |
| Pauli-limited fermion | PA5 | GALAXIES AND CLUSTERS PULL APART | not live at one m_f |
| superfluid scale = dark-energy scale | PA4 | postulate checked against record numbers | the thermal envelope needs an outer halo profile from elsewhere (an LCDM NFW in every outside model): no |
| occupation-number response | PA11 | LOW-ACCELERATION LIMIT ONLY | a response function, not a halo |
| exothermic two-state | PA13 | NOT EVALUABLE | starts from PA7's LCDM halos; its own formation (cold birth + kicks) needs a new depletion history: no |
| self-interacting (DS) | PA8, PA10, PA12 | NOT EVALUABLE (grader not trusted, T6) | needs a gravothermal history and an outer profile: not without new ingredients |
| **collisionless, pressureless (D)** | PA7 | FAILS only with the LCDM inputs ("for these relations") | **yes: cold, w = 0, gravity only; secondary infall is its own formation calculation** |

**Picked: class D, the collisionless pressureless dark medium.** Its equation of state is w = 0 (no pressure), so its
own formation calculation is gravitational secondary infall onto a seed. That is written down below with no new free
function. The condensate and two-phase classes are not picked because each is already failed as a class (PA3, PA5) or
needs an outer profile from elsewhere (PA4).

## 2. The formation calculation (frozen)

Self-similar collisionless secondary infall: Fillmore & Goldreich 1984, Bertschinger 1985 (ApJS 58, 39), case
epsilon = 1 (a point-like seed in an Einstein-de Sitter background, delta M / M proportional to M^-1). The turnaround
radius grows as r_ta ~ t^(8/9) and the turnaround mass as M_ta ~ t^(2/3). Radial orbits.

- Scaled variables: a shell turning around at t_s has s = r / r_ta(t_s), tau = t / t_s. Equation of motion
  d^2 s / d tau^2 = -(pi^2 / 8) tau^(2/3) M(lambda) / s^2, lambda = s / tau^(8/9), with s(1) = 1, ds/dtau(1) = 0.
  (pi^2 / 8 is G M_ta / r_ta^3 x t^2 at turnaround in EdS.)
- The mass profile in units of M_ta: M(lambda) = integral over tau from 1 to infinity of (2/3) tau^(-5/3)
  H(lambda - lambda(tau)) dtau. So M(1) = 1.
- Solved by iteration, DOP853 with rtol 1e-10, samples uniform in ln tau, stop when the largest change in ln M is below
  2e-3. First solve: tau_max = 3e3, 300000 samples, cold start M = lambda^(3/4), damping 0.5 for 4 steps then 0.9, at most
  40 iterations. Main solve: tau_max = 1e4, 600000 samples, started from the first solve's M, damping 0.9, at most 12
  iterations.
  A radial orbit passes through the centre; it is reflected at s = 1e-5 x its last apocentre. Shells beyond tau_max
  (mass tau_max^(-2/3)) are added inside their reach. Below lambda_a = 3 x the largest lambda reached in the last e-fold
  of tau, M is continued as lambda^(3/4), the analytic asymptote of this solution (stated; it is the textbook result,
  not a fit). Table: 301 points, lambda 1e-5 to 1, log spaced.
- The infall solution is for the total mass. The medium is its share: M_med(r) = X / (1 + X) x M_ta x M(r / r_ta), with
  X = 5.41 (form B rule 2's share, FITTED to the CMB). The galaxy's baryons are replaced by its observed rotmod baryons
  (no baryon response: the medium keeps its infall profile).

**The background (the record's own, no H0).** rho_b,0 = omega_b x 3 (100 km/s/Mpc)^2 / (8 pi G), omega_b = 0.0223081 (the
record's native value, `rebuild_2026_10_22/GC3_infall_halo_outskirts`, X76). rho_m,0 = (1 + X) rho_b,0. Turnaround today
in EdS: M_ta = (4 pi / 3) (9 pi^2 / 16) rho_m,0 r_ta^3. This needs no h. Stated approximation: the self-similar solution
exists only in EdS, so the late-time Lambda of the background is left out of the infall. The effect of Lambda on the
turnaround density is inferred, not computed.

## 3. What sets each galaxy's halo mass (a modelling choice, said plainly)

No abundance matching. The halo is made of the medium its region brought (form B rule 5, "counted once", applied here
to a galaxy). M_b(Upsilon) = Upsilon x L36 + 1.33 MHI (PA7's convention: the disc Upsilon on the total 3.6 micron
luminosity, the bulge's 1.4 not split). Two registered rows, both reported:

- **TA:** the galaxy's observed baryons are all the baryons of its turned-around region: M_ta = (1 + X) M_b.
- **C1:** they are the baryons inside the first caustic (splashback): (1 + X) M_b = M(lambda_1) M_ta.

This is a modelling choice. It assumes the observed stars and cold gas are the whole baryon budget of the region; no
missing baryons are counted. Choosing between TA and C1 after the result is SELECTION and is labelled so. The halo
is recomputed directly on all 91 Upsilon values (no interpolation). The formation model has no halo-to-halo scatter,
so there is one pass (zero scatter) and no Monte Carlo.

## 4. Grading

PA12's G*, imported read-only from `PA12_self_interacting_grader_second_repair/pa12.py` (`gstar`, `gstar_formB`, which
use PA5's `fit_mean` / `pool`): T2.SPARC (free Upsilon 0.30-1.20: pooled rms <= 0.0660 and 0.50 <= U_median <= 0.80)
AND rms at fixed Upsilon 0.5 (bulge 0.7) <= 0.0660. SPARC half A, 89 galaxies (PA5 host hash). Half B stays unread
whatever happens; a pass stops the lane and goes to the coordinating session.

Footings: the halo rows use no a0, so each halo row's number is the same on both footings. Each is printed in a
canonical and an alt column beside form B on that footing, never pooled. Form B's G* on half A (PA12): canonical free
0.050746 (U 0.57), fixed 0.1195, G* FAILS; alt free 0.051658 (U 0.52), fixed 0.1056, G* FAILS. Its fixed part fails, so
a halo row that fails G* only on the fixed part fails it as form B does; the lane prints which part fails.

## 5. Known-answer controls (all before any row word; a miss makes the lane NOT EVALUABLE)

- **K0, PA7 through this harness with the LCDM inputs.** PA7's `d_rows` (imported) for D M-DM, M-Du, B-DM, B-Du (none,
  zero scatter) through G*'s free part reproduce `PA7_forward_halo_compiler_sparc/pa7_A.json` (0.11147253770, 0.09557398575,
  0.11803730531, 0.10124169845; U 0.41, 0.54, 0.39, 0.53) to 1e-9, and `gstar_formB` reproduces PA12's form B numbers
  above to 1e-9.
- **K1, textbook self-similar profile in the pressureless limit** (main solve). (a) the local slope d ln M / d ln lambda,
  fitted in the windows [lambda_a, 3 lambda_a], [3 lambda_a, 1e-2], [1e-2, 3e-2], rises inward (strictly) and the innermost
  reads 0.75 +- 0.04 (the density slope tends to -9/4, Bertschinger 1985); (b) the outermost caustic (the largest lambda of
  a shell's first apocentre after collapse) at 0.364 +- 0.010 (Bertschinger 1985; the record uses 0.364 in GC3);
  (c) M(1) = 1 to 1e-12 and the iteration converged (largest change < 2e-3).
- **K2, resolution.** The first solve (tau_max 3e3) and the main solve (1e4) agree to <= 0.01 dex in M on lambda from
  the first solve's lambda_a to 1.
- **Disclosed, solver only, before freezing (no galaxy touched).** Solves at tau_max 1e3 and 3e3 in the scratchpad gave
  the first caustic at 0.3638 / 0.3637, M(0.364) 0.676, M(1e-2) 0.0623 / 0.0633 (0.007 dex apart), and local slopes on the
  3e3 solve of 0.712 (4.6e-3 to 1e-2), 0.696 (1e-2 to 3e-2), 0.681 (2e-2 to 5e-2): the slope approaches 3/4 slowly. A
  first freeze draft asked 0.75 +- 0.02 on [lambda_a, 1e-2] and 0.004 dex for K2; seeing these solver numbers, K1 (a)
  and K2 were rewritten as above and the main solve deepened to 1e4, before any galaxy number.
- **K3, compiler identities.** M_med(< r_ta) = X M_b to 1e-9 relative; r_ta from the closed form to 1e-12; for TA vs C1,
  the C1 halo mass inside its first caustic equals X M_b to 1e-9.
- **K4, planted pass and planted fail through G*.** Mock curves = the TA halo plus baryons at Upsilon 0.5 on half A's
  real baryon profiles, Gaussian velocity noise eV (seed 1414). Graded with the true TA model: G* must PASS. Graded with
  the TA halo mass x 10^0.5: G* must FAIL.
- **Twins on real half A (TA row).** X x 2; omega_b x 4 (moves r_ta); halos shuffled between galaxies (seed 11). Each must
  move the free-Upsilon rms by >= 5 % or flip the G* word. A twin that does not bite is reported; at least two of three
  must bite, else NOT EVALUABLE.
- **MUTATE twin** (`pa14.py MUTATE`, outputs `*_MUTATE.*`, separate): the solver with the turnaround radius growing as
  t^1 instead of t^(8/9) (lambda = s / tau), one solve at tau_max 1e3. It must fail K1 and the script must exit 1.
  Disclosed: this mutation was tried on the solver alone before freezing (caustic 0.329, slope 0.655 on 7.5e-3 to
  1e-2); no galaxy was touched.

## 6. By-hand expectations (before any galaxy number; toy galaxies, not SPARC)

From the solver-only solves above (no galaxy): M(lambda) is about 2 lambda^(3/4) near lambda 1e-2 and M(0.364) about
0.68. A Milky-Way-like M_b = 6e10 Msun gives M_ta 3.85e11, r_ta about 750 kpc, and the medium gives about
107 km/s at 8 kpc. A dwarf with M_b = 1e9 gives r_ta about 190 kpc and about 24 km/s at 5 kpc, while a dwarf of that
mass shows about 45-50 km/s with baryons near 25-30 km/s: the medium is short by a factor of about 2-3 in inner mass. X76
found the same direction in route E (fair-share halos 0.2-0.3 dex lighter than SPARC's relation). The medium's curve is
nearly flat (V ~ r^(-1/8)), with no core. **Expected: TA and C1 FAIL G*, on both parts, both footings; the free part fails
by U_median above 0.80 or by rms (dwarfs need Upsilon at the grid top).** C1 is 1.48 x heavier than TA and should read
somewhat better.

## 7. Words (per row; each word printed under both footings, never pooled)

- Per row: **PASSES G*** / **FAILS G*** (printed with which part fails: free rms, U window, fixed rms) / **NOT EVALUABLE**
  (a control in section 5 fails). The free-only T2.SPARC word is printed beside.
- Lane word: **A MEDIUM-FORMED ROW PASSES G* ON HALF A** / **NO REGISTERED MEDIUM-FORMED ROW PASSES G* ON HALF A** /
  **NOT EVALUABLE**.
- A FAIL is for this class, this infall solution, this background and this mass rule; it is not a statement about dark
  media in general. A pass is not an adoption.

## 8. Information only (POST HOC where marked, never a word)

- The g_b < 0.1 a0 subset for each row, per footing.
- X = 5.27 (the record's native ratio, (Omega_m - Omega_b) / Omega_b of the native background) for TA.
- POST HOC: the global multiplier k on M_ta (grid 10^0 to 10^2, step 0.02 dex) that minimises the free rms, and the G*
  numbers there: how many times the observed baryon budget the medium would need (X76 needed 7-17 x for satellites).
- PA7's D M-Du none (LCDM inputs) on the same galaxies, beside.

## 9. House rules

One script `pa14.py` (stages cached in `cache/`), `nice -n 15`, `OMP_NUM_THREADS=1`, `python3 -I -B`, preemptible by stage.
Lean `PA14.lean` (`decide`, exit 0) and `PA14_MUTATE.lean` (must fail), compiled from `fable_independent_2026/lean_2026`.
Never confirms, supports, rules out, proves, favours, closes, derives. kappa = 1/2 and 5.41 FITTED. Footings never
pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
