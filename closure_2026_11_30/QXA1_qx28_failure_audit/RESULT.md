# QXA1 RESULT: QX28's remaining failures are not the X^(3/2) equation of state

Read-only audit of `closure_2026_11_06/QX28_superfluid_two_phase/` on a question from Gemini's Neon. Criteria:
CRITERIA.md (sha256 in CRITERIA_SHA256.txt), committed alone before any script or number. Builds nothing, adopts
nothing, proposes no action; not a Path A lane. "Dark matter" appears only as BK's own word for their component; the
record's cold component is cold dark energy, a gravitating field component. Footings canonical 9.3603e-11 / alt
1.1312e-10 m/s^2, side by side, never pooled. kappa = 1/2 and 5.41 FITTED.

## Verdict table

### Part A: Neon's numbers

| # | Neon's claim | Check | Source |
|---|---|---|---|
| A1 | G6b old Delta chi^2 140.1 / 70.0, FAIL | **MATCHES** (140.099 / 70.015) | `QX28.../qx28_growth.out:7,12`; PAPER70 tex line 221 |
| A2 | G6b 0.006 / 0.004, PASS after the k^-4 Limber erratum in PAPER70 | **MATCHES** (erratum PAPER70 Sec. "Erratum to v1.0", lines 198-199; owner accepted 2026-11-07) | PAPER70 tex line 221; `closure_2026_11_07/GL3_kernel_reread_web/logs/qx28_growth_new.txt:7,12` |
| A3 | X-COP +0.120 dex, rms 0.139, still FAIL | **MATCHES** (+0.1204 / 0.1393, same on both footings; KA here reproduces it) | `QX28.../qx28.out:17,25`; README line 52 |
| A4 | groups still FAIL | **MATCHES** (band [+0.129, +0.430]; strict 0-1 / 20) | `qx28.out:17,25`; README line 53 |
| A5 | ellipticals still FAIL | **MATCHES** (D -0.161 / -0.172 against 0.15) | `qx28.out:17,25`; README line 51 |
| A6 | "the kernel-free growth gate G6a" still FAILS | **MATCHES on the label and on "kernel-free"; the word "growth" is loose**: G6a is the T1 sound-speed / Jeans-length gate at z = 10, 100, 1089 (4.21e5 / 3.34e5 Mpc at 1089 against 0.646), not the growth ODE (that is G6b) | QX28 FROZEN_CRITERIA.md line 98; `qx28_growth.out:6,11`; PAPER70 line 221 ("G6 still FAILS on the kernel-free G6a") |
| A7 | that list is the remaining set of fails | **INCOMPLETE**: G8 (Cassini, inherited from AX1) also FAILS on both footings and is not in Neon's list; G9 is NOT EVALUABLE | README lines 1, 56, 59 |

### Part B: what drives each remaining fail

| Gate | Class (primary; secondary) | Driver, from QX28's own code and outputs |
|---|---|---|
| G4 X-COP | **STRUCTURAL**; condensed branch UNDETERMINED | Under the frozen phase rule every X-COP host (M_b >= 9.99e13) is in the normal phase, where the sector is Newtonian (1 + R) M_b(<r) and K is never read (`qx28.py` `Phase.host`/`Mpred`). D1: +0.1204 / 0.1393 at every K from 1e-8 to 1e4, spread 0. The EOS cannot enter. The deficit is larger inside (inner half +0.144, outer half +0.104). With every host condensed, QX28's own EOS fails at every galaxy-allowed K (mean -0.207 to +0.467, rms never below 0.245 / 0.243 against 0.10; near K = 1e-5 the mean reaches about 0 but the rms stays 0.24-0.25). Whether another EOS could fit the condensed branch is open: the per-point need is 0.015-0.46 of R M_b,tot and rises with r in 6 of 7 clusters (A644 does not). |
| G5 groups | **STRUCTURAL**; INPUT/SYSTEMATIC | All 40 group cases are normal phase under the rule; EOS-free (D1 spread 0). When condensed with QX28's own EOS at K_min, the groups pass ([-0.188, +0.006] / [-0.235, -0.038]; M1). So the fail comes from the phase rule putting groups in the normal phase, plus the normal phase's baryon-tracing prescription. The provisional group masses (UA1) are a red-team item. |
| G3 ellipticals | **INPUT/SYSTEMATIC**; STRUCTURAL at the frozen M_c | At the frozen split (the 3 lightest condensed), the any-EOS envelope is [-0.468, -0.158] / [-0.470, -0.169]. No EOS can pass there, but the margin is 0.008 / 0.019 dex. The fail rests on where M_c sits. Galaxies allow any M_c >= 2.689e11. With QX28's own EOS at K_min, G3 PASSES when M_c sits in [2.75e11, 3.41e11) (4, 5 or 6 condensed: D -0.069 / +0.023 / +0.117 canonical, -0.082 / +0.007 / +0.098 alt) and fails at k = 3 and k = 7. The frozen rule took the lowest allowed M_c, 2.2 % below the next elliptical. The EOS barely matters: at K_min the condensate shifts a condensed elliptical by <= 0.011 dex. |
| G6a T1 | **STRUCTURAL** (the premise that one condensed EOS holds at the cosmic mean); INPUT/SYSTEMATIC | D4 (a scaling check, not a model): P ~ X^n gives P = K rho^gamma with gamma = n/(n-1), and the comoving Jeans length scales as (1+z)^((3 gamma - 4)/2). Each gamma's K was set to keep QX28's galactic Jeans length at rho_g. The G6a verdict does not flip for any n in {1.25, 1.5, 2, 3, 4, 5, 6, 10}, at any of the three rho_g brackets, on either footing. n = 3/2 fails by about 6 dex at z = 1089; n >= 4 flattens or reverses the growth into the past but stays at 1-200 Mpc against 0.646. G6c (forest) passes only for n <= 1.5. Whether the condensed EOS applies at the cosmic mean before recombination is the lane's own frozen modelling choice. |
| G8 Cassini | **STRUCTURAL** (given the law) | The condensed force is glaw(g_N,b) + G M_X/r^2 (`qx28.py` line 107), so the phonon part is the law on the baryons and carries no K and no exponent. Any EOS built to give this law in the static limit inherits AX1's AQUAL grade (Q2 2.44-4.55x Hees). The grade is inherited and was not recomputed; no screen is derived. |
| G6b, G6c | pass | G6b passes after the erratum (A2). G6c: 0.344 / 0.273 Mpc, pass. |
| G9 | NOT EVALUABLE | Needs a merger run (QX28 README). |

Known answer (KA): QX28's own functions reproduce its printed G3 / G4 / G5 / C2 on both footings to <= 4.5e-4, which
is rounding of the printed digits. The gamma = 3 row of D4 reproduces QX28's printed lambda_J at z = 3, 10, 100 and
1089 on both footings. Twins: MT1 (a planted K-dependence in the normal phase) moves X-COP by 11 dex across the K
range, so D1 can see a change; MT2 (the wrong map gamma = n) fails D4's known answer (41.8 against 4.21e5 Mpc at
z = 1089). Both BITE.

## Said plainly

Neon's numbers are right. Its list leaves out G8, and G6a is a sound-speed gate, not a growth gate.

The failures that remain are mostly not about P ~ X^(3/2):

- **X-COP and the groups never see the equation of state.** QX28's phase rule puts every group and cluster in the
  normal phase. There the sector is just Newtonian mass, 5.56 times the baryons and tracing them, so changing P(X)
  changes nothing. The groups pass the moment they are condensed. X-COP fails either way: too little mass in the
  normal phase, and the wrong profile (rms >= 0.24) in the condensed phase with this EOS at every K galaxies allow.
  Whether some other EOS could fit a condensed X-COP is open.
- **The ellipticals' fail is a threshold placement, not physics of the EOS.** The rule takes the lowest phase mass
  galaxies allow, and that puts the four heaviest ellipticals in the normal phase, where they are over-massed. With
  QX28's own EOS, G3 passes when the threshold sits anywhere from 2.75e11 to 3.41e11 Msun, which galaxies equally
  allow.
- **The early-universe gate fails at every exponent tried.** Once the galaxy cores fix the fluid's stiffness, the
  same fluid at the cosmic mean is too stiff for any n tried. What fails is the premise that one condensed EOS holds
  in galaxies and at the cosmic mean.
- **Cassini fails whatever the EOS**, because the static force is the law itself.

One correction to QX28's README, with no label changed. Its lines 82-84 have the two phases swapped. Condensed
ellipticals carry almost no condensate inside 8 Re (<= 0.14 M_b) and keep the law's deficit (+0.20 / +0.18; that is
the "other phase" number in its line 51). The normal-phase ellipticals are the over-massed ones (the four heaviest at -0.25 to -0.64 each,
-0.401 all normal). I had suspected this before any number and wrote it in CRITERIA section 1; D2 confirms it.

## POST HOC (decided after seeing the numbers; kept apart, no label rests on it)

- The one-line reason G6a cannot be rescued by the exponent alone: anchored at rho_g, every power-law EOS passes
  through the same comoving Jeans length, (1 + z_g) times the galactic one (15 Mpc canonical, 14 alt), at the
  redshift z_g where the cosmic mean equals rho_g (z_g about 17 / 19). G6a's points z = 10 and 100 bracket it, so a monotone power law makes
  one of them at least that large. A non-power-law P(rho) could dodge the three graded points; that is not tested.
- The G3 margin at the frozen split (0.008 / 0.019 dex) and the 2.2 % gap between M_c and the next elliptical were
  read off D2's table, not frozen as lines.
- The G3 and G4/G5 readings point in opposite directions: G3 passes only with M_c in [2.75e11, 3.41e11), and the
  groups pass only above 1.35e12. So, with QX28's own EOS, no single M_c passes G3 and G5 together, and X-COP fails
  at every M_c.

## Limits

- D2's envelope is crude. It uses no condensate (the plain law) as one end and the whole R M_b inside 2 Re as the
  other. It does not ask whether an EOS reaching an interior value also keeps C1 (SPARC M_X(<R_opt) <= 0.3 M_b) and
  C2. The needed M_X in the heavier condensed ellipticals is up to 1-6 M_b inside 8 Re, far above what C1 lets
  spirals hold. So "EOS-dependent at that split" is not "passable".
- D4 anchors each gamma at one galactic density (the central density of the 1e11 Msun host, brackets x0.1 and x10).
  It does not re-solve the Thomas-Fermi cores and C1/C2 for each gamma.
  - **What would decide it:** a TF solve with P = K rho^gamma on the C1/C2 hosts to re-set K per gamma, then G6a
    and G6c at the cosmic mean.
  - The same solve on the 7 X-COP hosts, with every host condensed, decides G4's condensed branch.
  - None of this is run here. Running it would build a model.
- Inputs, flagged and not re-graded:
  - R = omega_d/omega_b = 5.562 comes from QX3 iter2's worst corner. That corner is a fit to raw PR4 lensing
    bandpowers on the footing background (QX3 iter2 README), not an LCDM-processed number. The record's own caveat
    (PAPER70) is that the CMB leg is a fit, not independent evidence.
  - X-COP masses are hydrostatic, and the group masses are provisional (UA1). A non-thermal-pressure correction is a
    red-team item that was not graded.
  - No QX28 gate was found to use an LCDM-processed number as raw data. The PR4 reconstruction normalisation and the
    KiDS ESD distances carry fiducial-cosmology processing; that is the record's standing use, not checked here.
- QX28's README line 89 ("growth passes only for K <= 1e-7") is superseded by GL3 (1e-6 with the corrected kernel;
  GL3 log line 24). Its K = 1e3 control drops from 656.7 to 20.4 and still bites. The frozen QX28 files are not
  edited.
- BK's own cosmological treatment of their phase was not looked up. G6a grades QX28's construction as frozen.

## Files

- `CRITERIA.md`, `CRITERIA_SHA256.txt`: frozen first and committed alone.
- `qxa1_audit.py`: imports `qx28.py` read-only. It writes nothing into QX28's folder; `git status` of
  `closure_2026_11_06/QX28_superfluid_two_phase/` is clean after both runs.
- `qxa1_audit.json`, `qxa1_audit.out`: main run, 2 min 4 s single-thread.
- `qxa1_audit_MUTATE.json`, `qxa1_audit_MUTATE.out`: twins MT1 and MT2, 2 min 10 s.
- The run logs (`run_main.log`, `run_MUTATE.log`, with the timings) are git-ignored and stay local; their text is the .out files.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Not theory closed. Adopts nothing.
