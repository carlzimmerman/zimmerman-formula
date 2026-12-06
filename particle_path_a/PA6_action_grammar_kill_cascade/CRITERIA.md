PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA6 criteria: a typed action grammar pushed through a tiered kill cascade

Frozen before any PA6 script or number. Lane id PA6 (checked free: `ls particle_path_a/`, `git log -5 -- particle_path_a`,
last PA commit c1215e871f). Folder `particle_path_a/PA6_action_grammar_kill_cascade/`. Written 2026-12-06 (freezing
started 21:05 UTC) on local main at e619912f85. kappa = 1/2 and 5.41 FITTED. Footings canonical a0 = 9.3603e-11 and alt
a0 = 1.1312e-10 m/s^2, graded separately, never pooled. POST HOC throughout: every data set used here was seen by
earlier lanes (QX8, QX28, PA2, PA3, PA5), so every word is information only and no gate word of the framework changes.
A pass is not an adoption. Nothing here is "derived". Form B, rule 6 and P9 stay adopted. Inside this folder the extra
cold component is called the dark medium.

## 0. The owner's words and the proposal's status

The owner pasted a third-party proposal into the coordinating chat and wrote, verbatim (2026-12-06, about 20:55 UTC):
"also launch a lane on this please rigorously..". The proposal is unverified and not the record's. Its idea: search over
typed covariant actions, each compiled to predictions and pushed through lexicographic tiers (Tier 0 symbolic health,
Tier 1 linear cosmology, Tier 2 forward astrophysics with a frozen hold-out, Tier 3 nonlinear), with twins, a MAP-Elites
archive and four seed families. Owner's condition for any particle genome
(`closure_2026_12_06/OWNER_DECISION_2026-12-06b_PARTICLE_RULE_AND_UNLIKE_BARYONS.md`:17-19, binding reading :31-34): not
standard-model baryons, not in the baryon density, no electromagnetic or strong interaction, not a mirror copy of
ordinary matter.

### 0.1 The proposal's claims against the record (written before any number)

| claim in the proposal | in the record? | where |
|---|---|---|
| form B fails G0 because a single shift-symmetric clock's conserved current forces caustics | PARTLY. G0 FAILS for form B because rules 5 and 6 are not solutions of its action (G0b, NOT CONSTRUCTIBLE, JCL1). The conserved-charge obstruction is NOGO1 / CPF1, proved for the record's v3s clock under H1-H12 (Newtonian order, spherical, counted once, supply, no particle). Neither is a theorem about every shift-symmetric clock | `closure_2026_12_04/GTL1_gate_table_in_lean/LEDGER.md`:28-33; `closure_2026_11_24/NOGO1_counted_once_halo_no_go/THEOREM.md`:18-23 and table rows H1-H12; `closure_2026_11_21/CPF1_clock_past_the_fold/RESULT.md`:25-36 |
| a separate light metric fails gravitational-wave timing | YES, at PA3's scope (one halo, Phi 4.45e-7, L 100 kpc): factor 5.4e6 | `particle_path_a/PA3_two_phase_day_one_gates/RESULT.md`:224-229 |
| a conformal-only extra force leaves lensing short | YES, at PA3's scope (KiDS lens radii, f = 1): 0.91 / 0.93 dex | same file :215-223 |
| two-field AeST / TeVeS-limit completions fail | YES, at ARA3's scope (family F): G1 for every healthy member, G8 at f_G >= 0.96755 | `closure_2026_12_03/ARA3_action_search_all_gates/RESULT.md`:21 |
| Weyl-tensor infrared non-local operators are untested | PARTLY TRUE. A Weyl / tidal SWITCH KEY (E_ij E^ij against (G rho_DE)^2) was killed as an enclosed-density key; no Weyl operator in the action was graded | `closure_2026_11_07/FA2_local_action_search/IDEAS.md`:98-99 |
| LCDM's grades on the same gates | YES: 7 PASSES / 5 FAILS / 1 NOT DECIDED / 3 NOT IN THE RECORD (G0, G8, G9) | `closure_2026_12_05/LCG1_lcdm_on_the_same_gates/RESULT.md`:15, 39-40 |
| "c_s at recombination and in the forest", "Delta N_eff" lines | the record's lines are PA2's Jeans line 0.646 Mpc at z 10 and 1089 and PA5's Delta N_eff 0.3 | `particle_path_a/PA5_pauli_limited_fermion_medium/CRITERIA.md`:149-150, 164-168 |
| any number in the proposal (MAP-Elites sizes, a 50 % split, penalties) | design choices, not physics; used only as below | - |

## 1. The grammar (small, typed, every class with its compilers named)

A genome = (metric content, extra fields, operator, coupling to matter, constants). Classes supported (and nothing
else; a family not listed is NOT IN THE GRAMMAR, not NOT EVALUABLE):

| class | content | new constants beyond G, c, Lambda (counted) | seed family |
|---|---|---|---|
| N | GR + Lambda + baryons | 0 | control |
| D | GR + a cold collisionless dark medium, gravity only | 1 (omega_d) | 3 |
| DS | D with self-scattering sigma/m | 2 | 3 |
| DB | D with velocity-dependent scattering on baryons | 3 | 3 |
| F(xi) | GR + a fermion dark medium (g_f 2), Fermi-Dirac shape at temperature ratio xi, mass set by omega_d | 2 (m_f, xi) | 3 |
| LF(n, s, xi) | form B's law sector (nu_n at a0 x s) + the fermion medium F | 3 (a0 scale, m_f, xi) | 1 + 3 (PA5's class at n 1, s 1, xi 1) |
| K(n, s) | a conformally coupled k-essence scalar (AQUAL type) whose static limit is g = nu_n(g_N / (s a0)) g_N | 1 (a0 scale) | 1 |
| KD(n, s) | K plus a disformal light metric so that light feels the scalar | 2 | 1 |
| W(A, l, branch) | GR + a quadratic-in-Weyl infrared operator C f(box) C changing the spin-2 propagator; A = long-range spin-2 strength relative to GR, l the length | 2 | 4 |
| S(c_L, c_T) | GR + a three-scalar solid dark medium with longitudinal / transverse sound speeds | 3 (omega_d, c_L, c_T) | 2 |
| TF | two-field AeST / TeVeS limit (ARA3 family F) | per ARA3 | 1 |
| FB | the adopted form B (record words) | per the record | record |

nu_n(y) = (1/2 + sqrt(1/4 + y^-n))^(1/n); n = 1 is the record's nu (QX8 `qx8.py`:34-35).

## 2. Tiers and gates (every threshold the record's, pinned)

**Tier 0 (symbolic, sympy where a computation exists).**
- T0.ghost: positive kinetic energy of every propagating mode on Minkowski (scalar P_X > 0; spin-2 propagator a sum of
  poles with positive residues). Record line: ARA2 H1 "no wrong-sign kinetic term" (GTL1 LEDGER.md:50).
- T0.speed: every characteristic speed real and at most c (c_s^2 in (0, 1]). Record: ARA2 H2 / H3 (LEDGER.md:52, :54).
- T0.cT: gravitational-wave speed inside V3W's window [-3e-15, 7e-16] (LEDGER.md:40); a separate light metric graded
  by PA3's delay construction (2 |Phi| L / c against 1.7 s, PA3 RESULT.md:228-229).
- T0.ppn: |gamma - 1| < 2.3e-5 and |beta - 1| < 1e-4 at 1 AU (ARA2 FROZEN_CRITERIA.md:50; LEDGER.md:38).
- T0.lens: the extra pull acts through the metric light sees. FAILS by rule for a conformal-only extra force at PA3's
  scope (PA3 RESULT.md:215-223).
- T0.G0: the action is written and every graded prediction follows from it with no added rule (LEDGER.md:28-33). FB:
  FAILS (record). Others: PASSES if this lane's compilers use only the action; NOT EVALUABLE where the record has not
  graded whether the class needs a rule.
- T0.owner: the owner's condition (section 0) for any genome with a particle.

**Tier 1 (linear cosmology).**
- T1.cold: a pressureless component at z = 1100 whose still Weyl potential is at least 0.5 of the dust's at R 5.41
  (`closure_2026_11_07/CMB2_prerecombination_dof/RESULT.md`:10-11). A genome with no cold component gives 0 (FAILS).
  The amount, where present, is the record's fitted share (omega_d 0.1196, PA5 CRITERIA.md:146), counted as a fitted
  constant.
- T1.jeans: comoving Jeans length at z = 10 and 1089 at most 0.646 Mpc (PA5 CRITERIA.md:164-168, PA2's line and corner).
- T1.neff: Delta N_eff at most 0.3 (PA5 CRITERIA.md:149-150).

**Tier 2 (forward, no per-object parameter, training half only).**
- T2.SPARC: pooled weighted rms <= 0.0660 and 0.50 <= U_median <= 0.80 (PA5 CRITERIA.md:74-75; PA3 P5's grader).
- T2.dSph: median shift <= 0.05 dex (PA5 CRITERIA.md:88-89); applies only where the law is the base (LF); else
  NOT EVALUABLE (the dSph "observed" mass on disk is the law's, PA5 CRITERIA.md:66).
- T2.EL: |mean| <= 0.15 dex at 2, 4, 8 R_e (PA5 CRITERIA.md:114, G3).
- T2.XCOP: |mean| <= 0.05 and rms <= 0.10 dex (PA5 CRITERIA.md:96, G4).
- T2.GR: groups, lo <= 0.05 and hi >= -0.05 over the f* = 0 / 1 means (PA5 CRITERIA.md:114, G5).
- T2.SS: planetary anomalous radial acceleration below 1.4e-15 m/s^2 at Mars and 7.0e-15 at Saturn (ARA2
  FROZEN_CRITERIA.md:51); Mars 1.524 AU, Saturn 9.537 AU, M_sun G = 1.32712440018e20 (stated values).
- T2.LSB (gas-rich low-surface-brightness discs, G10c), T2.KiDS (beyond 0.5 Mpc, G11a), T2.WB (wide binaries, G2 /
  G15): NO COMPILER in this lane for any class; NOT EVALUABLE for every genome. Consequence, stated before any number:
  **no genome can clear Tier 2 in this lane, so the positive word is unreachable here; the lane's yield is the kill
  map, the frontier and the NOT EVALUABLE count.**

**Tier 3 (collapse / shock, full CMB, mutation-twin audit):** not run in any case (section 7).

## 3. Compilers and the semantics of a computed word

- Algebraic static compiler (K, the law part of LF and FB, N with nu = 1): g = nu_n(g_N / (s a0)) g_N, exact for
  spherical sources in AQUAL-type theories and the form the record's graders use. For FB at n 1, s 1 the exact-field
  term T of QX8 is added (as PA3 P5 and PA5 do); for every other (n, s) T is not added (T belongs to the record's law
  only) and this is printed.
- Medium compilers (F, LF): PA5's (ceiling rho_max = g m^4 sigma^3 / (2 (2 pi)^(3/2) hbar^3) scaled by the occupancy
  of the xi history, PA5 CRITERIA.md:51-53, :151-157; sigma = V_c / sqrt(2)). These are CAPACITY compilers: they give
  the most mass the medium can hold, not a forward halo. Hence:
  - galaxies (LF): PASSES only if the gate passes both with no medium and with the medium filled to the ceiling (profile
    U); FAILS only if it fails both; otherwise NOT EVALUABLE (bracket);
  - hot systems (F, LF): the best profile the ceiling allows (PA5 CRITERIA.md:101-105) has one free shell mass per data
    point, which breaks rule "zero per-object parameters". So a hot gate that FAILS there is a trusted FAIL (even the
    most the ceiling allows misses); one that passes reads NOT EVALUABLE (CAPACITY ALLOWS), never PASSES.
  - galaxies with the medium alone (F, D, DS, DB, S): a forward halo needs inputs not in the record (formation,
    concentration). NOT EVALUABLE, except a capacity FAIL of the same one-sided kind (SPARC with the ceiling filled
    and no law, if it still fails, is a trusted FAIL).
- Tier 1 compilers: PA5's thermal sigma, lamJ (PA2) and m_abund; for xi != 1, m_f = m_abund(xi = 1) / xi^3, sigma
  scales as xi / m_f, Delta N_eff = xi^4 (g_f 2), occupancy of the ceiling scales so that the frozen-convention
  ceiling-equivalent mass is m_eq = m_abund (Delta N_eff)^(-3/4) (PA5's identity, PA5 CRITERIA.md:151-157). D: no
  pressure (Jeans 0), Delta N_eff 0 (non-thermal cold relic, a stated property of the class). S: Jeans with c_s = c_L.
  DB: NOT EVALUABLE (needs a baryon-heating compiler not in the record).
- Weyl compiler (W): the static linear potentials of a point mass from spin projectors, Phi = (4/3) G2 - (1/3) G0,
  Psi = (2/3) G2 + (1/3) G0 (Stelle's decomposition), with G0 the GR spin-0 part and G2(k) = 1 / (k^2 Pi2(k)); sympy
  checks GR (Pi2 = 1) gives Phi = Psi = GM / r. Branches: healthy (Pi2 from a positive spectral sum), ghost (negative
  residue). Details in `WEYL_NONLOCAL_AUDIT.md`, written before the cascade's run.
- A grader that needs an input not in the record is labelled PROVISIONAL; nothing graded through it carries more than
  "PROVISIONAL" before its word. Planned PROVISIONAL inputs: none (a needed one is a departure).
- A word is one of PASSES / FAILS / NOT EVALUABLE / NOT TRUSTED. FAILS by rule (a record word at its scope, section 0.1)
  and FAILS by computation are counted apart.

## 4. Known answers (run before any search; a grader that misses its word is NOT TRUSTED and passes nothing)

| id | candidate | grader | the record's word / number | tolerance |
|---|---|---|---|---|
| KA0a | GR | T0.ghost, T0.speed, T0.cT, T0.ppn | healthy, c_T = c, gamma = beta = 1 | exact |
| KA0b | GR with a wrong-sign scalar | T0.ghost | ghost | exact |
| KA0c | a separate light metric (PA3's numbers) | T0.cT | FAILS, factor 5.4e6 (PA3 RESULT.md:229) | 2 % |
| KA0d | k-essence P = X + X^2 / (2 M^4) | T0.speed | c_s^2 = (1 + X / M^4) / (1 + 3 X / M^4) (textbook form, checked by hand before freezing) | sympy-exact |
| KA2a | FB law only, full sample, with T | T2.SPARC | rms 0.0560 canonical (PA3 `pa3_p56.out`:7) and PA3 alt row; U 0.58 canonical | 1e-4 rms |
| KA2b | FB law only, ellipticals, reading (i), no medium | T2.EL | +0.210 / +0.189 (LEDGER.md:66-67; reproduced in PA5, commit 814b48375d), FAILS | 2e-3 |
| KA2c | PA5's class (LF at n 1, s 1, xi 1) on the full sample | SPARC tolerance, hot thresholds | m_high 8.79 / 8.56; X-COP 4.52 / 4.40; ellipticals 10.5 / 9.49; groups 3.59 / 3.32 eV (PA5 RESULT.md:18-20, 35-41) | one grid step |
| KA1a | PA5's thermal species | T1.neff, T1.jeans | Delta N_eff 1, EXCEEDED BY 3.33; Jeans FAILS BY 70 (PA5 RESULT.md:24, 46-48) | 1 % |
| KA1b | FB | T1.cold | G14 PASSES (by construction, LEDGER.md:88) | word |
| KAc | FB Tier 0 / Tier 2 words not recomputed | carried | G0 FAILS, G3 G4 G5 G8 PASS (G8 by decision), G11 G13 FAIL (LEDGER; LCG1 RESULT.md:39-40) | carried, marked "carried" |
| KAd | LCDM (= class D at omega_d 0.1196) | Tier 0, Tier 1; Tier 2 | LCG1: G10a cannot be graded without a halo recipe (LCG1 RESULT.md:69) -> this lane must return NOT EVALUABLE on SPARC for D | word |
| KAe | PA3's two-phase medium | T0.lens, T0.cT | LENSING FALLS SHORT 0.91 / 0.93 dex; GW timing 5.4e6 | carried (lensing), recomputed (GW) |
| KAf | PA4 | - | CONTRADICTED / CONTRADICTED (PA4 RESULT.md:13) | carried; not a genome of this grammar |
| KAn | N (Newtonian on baryons alone) | every computable gate | the record holds no frozen word for Newtonian on SPARC that this lane found; its numbers are reported, not used as a known answer | - |

LCG1's LCDM words G10, G11, G13 FAILS are reported beside class D and NOT used as kills: LCG1 itself marks its LCDM G11a
comparator crude and limited, and its G10c LCDM cell rests on literature (LCG1 RESULT.md:39-48, :69-77).

## 5. Twins (rule 6)

- Tier 1 and Tier 2: every tier pass triggers three twins: the key operator dropped (the medium, or the law), its sign
  flipped (negative medium density, or the extra force reversed), and its scale moved by 2 (omega_d, a0 scale s, or m_f,
  whichever is the class's scale). If any twin still clears that tier, the grader is flagged NOT DISCRIMINATING and the
  pass is withdrawn (the genome's tier reads PASS WITHDRAWN).
- Tier 0 reading (stated, flagged to the coordinator): a health check is not a fit; dropping an operator or doubling a
  scale leaves a healthy action healthy (GR without the medium is GR). The three Tier 0 twins are therefore the sign of
  the kinetic term flipped (T0.ghost must fail), a separate light metric inserted (T0.cT must fail) and a conformal
  coupling raised to beta^2 = 1e-4 (gamma - 1 = -2 beta^2 / (1 + beta^2), T0.ppn must fail). If one does not fail, that
  grader is NOT TRUSTED.
- Computed-gate twins for each Tier 2 grader (run once, on the known answers): the law at s 2 and the law dropped must
  move T2.SPARC's word for FB.

## 6. Hold-out, footings, budget

- Halves: PA5's host hash (PA5 CRITERIA.md:133-134): half A (int(sha256(name), 16) % 2 == 0) is the TRAINING half,
  half B the HELD-OUT half. The search reads half A only. A Tier 2 survivor (none possible, section 2) would be scored
  once on half B. Known answers use the full sample, as the record's numbers do (stated; they are not searched).
- Both footings separately; zero per-object parameters; every new constant counted and printed.
- Search grid (frozen): K and the law part of LF: n in {0.5, 1, 1.5, 2, 3, 4}, s = geomspace(0.25, 4, 13); LF: xi in
  {1, 0.74, 0.5, 0.345, 0.2} at n 1, s 1 and at the best-SPARC (n, s) of K; F: xi as LF; W: A in {0.5, 0.8, 1.25, 2,
  5}, l in {1, 3, 10, 30} kpc, both branches; S: c_L in {1e-6, 1e-5, 1e-4, 1e-3, 1e-2} c, c_T = c_L / 2; D, DS, DB,
  N, KD, TF, FB: one genome each (DS at sigma/m 1 cm^2/g, DB at a placeholder strength; both NOT EVALUABLE where
  stated). Budget: at most 3000 genome evaluations per footing, at most 60 minutes wall clock in all, at most 4
  processes, one thread, nice 17.
- MAP-Elites archive: cells (class, number of constants, worst failing gate); per cell the elite is ordered
  lexicographically by (highest tier cleared, fewest FAILS, fewest constants, smallest worst-fail ratio); never a
  weighted sum.
- Frontier: for each pair of computed gates, whether the grid point that passes one fails the other, with the numbers
  (best value of each gate over the grid and its value at the other's best point).

## 7. Lane words (frozen, two-sided, per footing)

- **A GENOME CLEARS TIER 2 ON THE HELD-OUT HALF**: unreachable in this lane (section 2). If any genome were to clear
  Tier 2 on the training half: STOP, no Tier 3, no word, report the genome and every number to the coordinator.
- **NO GENOME IN THIS GRAMMAR CLEARS TIER 2 (frontier mapped)**: every genome of the grammar has at least one FAILS
  (by rule or by computation, from a trusted grader) in Tier 0, 1 or 2.
- **NOT DECIDED (compilers missing or graders not trusted)**: some genome has no FAILS and is held only by NOT
  EVALUABLE or NOT TRUSTED cells; the blocking cells are listed.
- The lane word is the per-footing word if both agree, NOT DECIDED (FOOTINGS DIFFER) otherwise.
- The negative word speaks only for this grammar and these compilers. It is not a proof about theories in general.
- Counts printed: kills by rule, kills by computation, NOT EVALUABLE cells, NOT TRUSTED graders.

## 8. Method and house rules

- `WEYL_NONLOCAL_AUDIT.md` (+ `weyl_audit.py`, sympy) first, committed as soon as it stands. Then `pa6_tier0.py`
  (sympy), `pa6_cascade.py` (Tier 1-2, known answers, search, archive). PA5's `pa5.py` and `pa2_lib.py` are imported
  read-only from PA5's folder; nothing outside this folder is edited.
- Lean: `PA6.lean` (threshold comparisons and counts the result rests on) exit 0; `PA6_MUTATE.lean` must fail to compile;
  one compile at a time.
- Disk >= 158 GB free and memory pressure checked before each batch. No web access, no fetch.
- Departures append-only in `DEPARTURES.md`, each committed alone before use.
- Wording: never confirms, supports, rules out, proves, favours, closes, derived.

kappa = 1/2 and 5.41 FITTED. Form B, rule 6 and P9 stay ADOPTED. A pass is not an adoption. Adopts nothing.
