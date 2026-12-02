# ARA2 — FROZEN CRITERIA: one covariant action for the bare law (Arm A), checked against every constraint

> **The Gaia DR4 wide-binary fit carried NO registered label when this file was written.** The registered primary fit
> of 2026-12-02 (gamma-hat 1.1375 +- 0.0475 canonical, 1.1575 +- 0.0487 alt, 7,416 pairs, statistical error only;
> DOI 10.5281/zenodo.24760341) has no sigma_sys(b), no seed label, no NSS-off rung, no R result and no label on either
> footing. Contamination by unseen companions can only raise the ratio. Nothing in this lane scores the fit as a pass or
> a fail. kappa = 1/2 FITTED; the share 5.41 FITTED; footings never pooled; rule 6 stays ADOPTED; form B stays the form
> the record closes on; this lane adopts nothing.

Owner decision: `prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02l_ARM_A_RELATIVISTIC_PAPER.md` (6d275b778c).
Committed ALONE, before anything in this lane is derived or computed. A needed change after that is a dated departure
in `DEPARTURES.md` in this folder, with its reason; nothing here is edited.

## 1. The five limits, fixed before the action is written

The action is ONE covariant action S[g, fields, matter]. It must have, by derivation (not assertion):

- **(a) GR limit.** Where the acceleration is far above a0, the field equations are those of general relativity with
  the cosmological constant; every deviation is quantified at 1 AU and at Saturn's orbit, in SI.
- **(b) The Arm A kernel.** In the slow-motion, weak-field limit the static equation is the one Amendment 10 registered:
  one-field AQUAL, div[ mu(|grad Phi|/a0) grad Phi ] = 4 pi G rho_b, with mu the AQUAL form of
  nu(y) = 1/(1 - exp(-sqrt y)) (that is, x mu(x) = y and mu = 1 - exp(-sqrt y)), and no coherence length, screening
  radius, frequency gate or ownership rule. a0 = kappa c sqrt(G rho), kappa = 1/2 FITTED and called fitted: canonical
  rho = rho_DE (a0 = 9.3603e-11 m/s^2), alt rho = the critical density (a0 = 1.1312e-10 m/s^2); the frozen pipeline
  rounds them to 9.36e-11 and 1.13e-10. "a0 tracks the dark-energy density" is met if the action's acceleration scale is
  set by the same constant that sets the dark-energy density; whatever the action cannot do here (an evolving rho_DE;
  the alt footing's critical density) is stated, not hidden.
- **(c) Tensor waves at c.** c_T = c exactly on Minkowski, on FRW and on the static weak-field background with
  |grad Phi| about a0, derived from the quadratic action.
- **(d) Lensing.** Light is deflected by the same potential that moves matter: PPN gamma = 1 in the GR regime and
  Phi = Psi at first post-Newtonian order in the MOND regime, derived.
- **(e) No dark-matter particle.** No particle species, no dust term, no cold dark energy term (that would be form B,
  not the bare law); `particle_path_a/` is not used.

**Starting point.** The construction starts from the row of the ARA1 inventory (tables A and B) that reaches (a), (c),
(d) and (e) as published or recorded and whose weak-field limit is AQUAL or QUMOND with a free function, so that (b) is
reached by choosing that function; among such rows, the one needing the fewest changes; a tie goes to the record's own
action. The paper names the starting action and lists every change. No new field is added unless the inventory shows
that no row reaches (a), (c), (d) and (e).

## 2. The constraint rows and their words

Every row gets exactly one of **PASSES**, **FAILS**, **NOT EVALUATED**, with its calculation (a committed script and its
output line) or its source (`path:line` at a pinned commit, or a reference). A FAILS row is printed as plainly as a
PASSES row. A row that was not computed is NOT EVALUATED and says why; nothing is implied.

| row | constraint | rule |
|---|---|---|
| W | Wide binaries: the registered band and the fit lines of 2026-12-02 | **NOT EVALUATED by rule**: the fit has no registered label, so no word but NOT EVALUATED is allowed today. The row prints the construction's prediction (Amendment 10's band, which is the construction's by (b)), the fit lines, and the distances the frozen pipeline itself printed, copied verbatim from the committed fit lines. No sigma is added, no verdict word is used. |
| S1 | PPN gamma and beta in the Solar System | PASSES iff \|gamma - 1\| and \|beta - 1\| from the action are below 2.3e-5 and 1e-4 at 1 AU. |
| S2 | Planetary anomalous acceleration (the "tail") | PASSES iff the static anomalous radial acceleration is below 1.4e-15 m/s^2 at Mars and 7.0e-15 m/s^2 at Saturn (`prep_2026/planetary_doors/BOUNDS.md`), on both footings. |
| S3 | **External-field quadrupole Q2** (Cassini, ephemerides) | Computed here for this kernel and both a0 footings, for a point Sun in a uniform Galactic field, by a NEW axisymmetric AQUAL solver and checked by an independent second calculation (section 3). External fields: the prereg's primary 1.778e-10 and alt 2.078e-10 m/s^2, and 2.32e-10 m/s^2 (the record's total-field convention) beside them. Convention: anomalous potential near the Sun 1/2 Q_ij x^i x^j with Q_ij = Q2 (e_i e_j - delta_ij / 3). **PASSES iff \|Q2\| <= 5.2e-27 s^-2** (Park et al. 2026, 2 sigma) on both footings at the primary field; FAILS otherwise. Hees et al. 2014 (9.0e-27, 2 sigma) is printed beside. |
| S4 | PPN preferred-frame alpha1, alpha2 | PASSES or FAILS only if computed from the action for this kernel; otherwise NOT EVALUATED, with the record's nearest computation quoted. |
| M | The Milky Way curve measured on Gaia DR4 (SB1 self-built, 2026-12-02) | The registered scorers (MWB1, LFL1) are run on the construction's curve only if they take the law as an input without any edit of their code; then their label maps: LEVEL / NOT DIAGNOSTIC -> NOT EVALUATED (no decision), a rival preferred -> FAILS, form preferred -> PASSES. Otherwise NOT EVALUATED with the reason. No new scoring rule is written. |
| R | Galaxy rotation curves and the RAR | From the record's committed SPARC results for this kernel at the framework's a0 (both footings), by the record's own label; otherwise NOT EVALUATED. |
| L1 | Lensing structure | PASSES iff (d) is derived. |
| L2 | Galaxy-galaxy lensing data | From the record's scored rows for this kernel; a row scored only for a different kernel is quoted and the cell is NOT EVALUATED unless a computed bound shows the kernel difference cannot change the word. |
| G | Gravitational-wave speed | PASSES iff c_T = c is derived on the three backgrounds of (c) (GW170817: c_T/c - 1 in [-3e-15, 7e-16]). |
| H1 | No ghost | From the quadratic action of every new field on Minkowski and FRW: PASSES iff no kinetic term has the wrong sign. |
| H2 | No gradient instability | PASSES iff the operator of every new field's constraint or wave equation is elliptic / has positive gradient energy on Minkowski, FRW and the static MOND background (for the constraint: strict convexity, i.e. d(x mu)/dx > 0 for all x > 0). |
| H3 | Causality (instantaneous modes) | PASSES or FAILS only if computed; otherwise NOT EVALUATED with the record's nearest result quoted. |
| C | Clusters (X-COP, Bullet) | From the record's scored rows for the bare law; transferred to this kernel only through a computed bound on nu_RAR / nu_law over the clusters' acceleration range; otherwise NOT EVALUATED. |
| B | CMB-era (peaks; growth) | From the record's scored rows for the bare law with no cold component; the construction carries no dust term by (e). |

## 3. Independent verification in SI (a second calculation, never a re-run)

Every number that enters the paper is produced by one script and checked by a second, independent calculation:
- a0 on both footings: from kappa c sqrt(G rho) with the record's cosmological inputs, and again from c^2 sqrt(Lambda / 32 pi)
  (canonical) and c H0 / sqrt(32 pi / 3) (alt);
- the kernel: x(mu) = [ln(1 - mu)]^2 / mu in closed form, and again by numerical inversion of y nu(y);
- the static limit: symbolic (sympy) 1 + J_Y = mu, and again by finite differences of the action's J;
- the GR-limit deviations at 1 AU and Saturn: closed form, and again by direct evaluation in SI;
- Q2: the new AQUAL solver, and again (i) the record's own committed AQUAL solver (`hunt_2026/f24_aqual_quadrupole_rar_kernel.py`
  and the solver it imports), an independent code, and (ii) a QUMOND integral computed two ways (phantom-divergence form
  and integration by parts), which must sit below the AQUAL value for this kernel as the record reports (AQUAL 24-30 %
  above QUMOND). The new solver must reproduce, before it is trusted: Q2 = 0 for mu = 1 (Newton) to 1e-6 of a0/r_M; the
  record's f24 values |q_zz| 0.3398 (AQUAL) and 0.2748 (QUMOND) at eta = 2.479, canonical, within 3 %; and a
  half-resolution run within 2 %;
- cluster and other transferred rows: the bound on nu_RAR / nu_law computed on a grid and again at the endpoints in closed form.

## 4. Twins (planted errors that the checks must catch)

- **T1 wrong sign in the action:** the acceleration term enters with the opposite sign. The static-limit check
  (1 + J_Y = mu) and the GR-limit check must both fail.
- **T2 wrong interpolation limit:** mu replaced by one whose high-acceleration limit is wrong (mu -> 1/2, and,
  separately, the slow 1/x approach of the simple mu). The kernel-equality check and the planetary-tail check must fail.
- **T3 solver twin:** the Q2 solver run with a wrong sign in the external field's linear response (mu' term dropped):
  its known-answer check against f24 must fail.
- **T4 Lean twin:** a `_MUTATE` Lean file with one arithmetic identity altered must fail to compile.
Done only if every twin fails its check, the clean run passes, and the outputs are committed.

## 5. Lean certificate

A Lean 4 file certifies the paper's arithmetic identities (for example: kappa = 1/2 and rho_DE = Lambda c^2 / (8 pi G)
give a0^2 = c^4 Lambda / (32 pi); the closed form of the kernel inverts y nu(y); the static-limit identity for the
chosen J at the level of the algebra used). It certifies mathematics only, not physics; it compiles, and its twin fails.

## 6. The paper and the deposit

- Easy to read; page one in plain language: what was measured on 2026-12-02 (the fit lines above, statistical error
  only, no registered label, contamination can only raise the ratio); the theory in one paragraph; what it gets right;
  what it gets wrong; what nobody has checked. Page one says it is a construction written the night the first number
  came in, before the systematic error and the label exist; that form B stays the adopted form unless the owner says
  otherwise; and that the paper adopts nothing. No sentence says or implies that the data confirm the theory.
- Then: the action and where it came from (starting row and every change), the five limits with derivations, the
  constraint table of section 2 (every row's word, number and source), and what would falsify it.
- If any row in S1-S3, G, H1, H2, C or B reads FAILS, the title or the first sentence says the construction fails it.
- **Gates, in order; any failure stops the deposit and is reported:** build passes; audit passes (every number in the
  paper traced to a script output line or a source line; no claim stronger than its table cell; the page-one sentences
  of this section present; no home path, personal e-mail or personal communication); twins bite; Lean compiles and its
  twin fails; the owner confirms the publish step in this session's chat. Then a NEW Zenodo record (never a version of
  10.5281/zenodo.24760341), through the repository's existing deposit pattern; the token is never printed, typed or stored.

## 7. Standing rules carried

No home paths, personal names or e-mail addresses in any file. Commit with explicit paths only. Never rewrite history.
Never touch `project_apeiron`. Never run `dr4_release_day.sh`; never write into `closure_2026_12_02/` or
`dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/`. Every subagent on Opus. No dark-matter particle.
