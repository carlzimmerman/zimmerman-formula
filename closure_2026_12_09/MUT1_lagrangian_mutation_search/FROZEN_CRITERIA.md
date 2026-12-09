# MUT1 FROZEN CRITERIA: an evolutionary / mutation search over actions, extending ASG1, with the gates as fitness

> Committed ALONE, before any script of this lane, any run and any number of this lane. Changes after this commit go
> in an append-only `DEPARTURES.md`, each entry committed alone before it is used, saying which numbers had been seen.
>
> **Every output of this lane carries these lines:** a null applies only to this grammar, these operators, these
> budgets and these graders. A member that reads well is a member of a grammar, not a theory. kappa = 1/2 and 5.41
> FITTED. a0 = c H0 / 5.79 on both footings (canonical 9.3603e-11, alt 1.1312e-10 m s^-2), never pooled. Form B, rule
> 6 and P9 stay ADOPTED. Adopts nothing; changes no gate word (that is Carl's decision). No network fetch of any kind.

Lane folder F = `closure_2026_12_09/MUT1_lagrangian_mutation_search/`. Lane id checked free 2026-12-09 (`ls
closure_2026_12_09`, `git log --oneline --all | grep MUT1`, grep of every `*.md`: no MUT1). Opened at the request of
the session that runs Carl's MECH_SYNTH ask (wave 11 brief, `deepseek_push/AGENTS_2026_12_10/WAVE11_BRIEF.md`):
symbolic combinations and mutations, at several tolerances, toward one action that passes every gate.

## 0. Question, and what is already on the record (not blind)

Starting from ASG1's grammar (37,491,750 members per footing; word TIES; best Q-carrier 10 / 5 / 2 / 0; erratum and
the Ls-provisional rerun in `closure_2026_12_09/VFR1_speed_free_regrade/asg1_ls_check/`, word unchanged), does an
evolutionary search that also mutates in NEW term families find a member that reads better than form B (10 PASSES /
5 FAILS / 2 NOT DECIDED / 0 NOT GRADED per footing), and how close does the best member come to passing every gate?

Read before writing, and NOT repeated here: ASG1 (RESULT, ERRATUM, code), NOGO2 (theorems 1-3 and the counting
lemma; its scope note C: a key outside the three classes of its A7 is not excluded), JGS1 (two-length steps; no step
screen passes G2's letter; the bins ask for a smooth turn-on), RGT1 / RGT2 (the solar S-prime term; the Gaussian
filter trades G2 for G6), TWR1 / TWS1 / TSS1, MASTER_SCREEN (41,664 tide-keyed shapes, best 7 / 10 cells, no
single-valued S(T) passes the bins with G1 and Pal 4's central cell), MASTER_CHARGE (compensated cluster charge
profiles: 0 pass G11a, 0 pass G13a), DeepSeek's `CLOSURE_AND_EXPLANATIONS_2026_12_09.md` (the three fitted things:
the screen shape for G2, the share 5.41 for G0b, the cluster-outskirt charge for G11a / G13a; its section 13: the
G10c "live positive" withdrawn by BPL1), RAW10, BPL1, VSG1, RAW13 (G13a with raw eROSITA gas reads +1.32 / +1.14 in
its V1 reading, frozen word NOT EVALUABLE; information only here, never a grader).

**What is new here** (beyond ASG1, JGS1, MASTER_SCREEN, MASTER_CHARGE):
1. **Body-keyed smooth screens.** The screen multiplies the law's phantom by S(x), with x built from the distance r
   to each body and that body's mass M: x = r / (L (M / Msun)^gamma). gamma = 0 is a pure length (form B's key made
   smooth); gamma = 1/3 is a matter-built tide; gamma = 1/2 is r over the forced MOND radius r_M = sqrt(G M / a0).
   The key reads the matter, not the field's Hessian, so it is outside NOGO2's A7 classes (the record treats form
   B's own step this way).
2. **New shapes** for every key: smooth step in log (erf), power-law turn-on, compact soft edge, double power law,
   log-kernel ramp, the Gaussian-kernel form, a compact-support C1 cubic box, and the sharp step.
3. **Multi-key products and field-switched screens:** S = S1 x S2 (two factors, any keys), and a switch on the
   external field g_e at g* choosing a high-field and a low-field screen (JGS1's two-length family generalised to
   any shapes).
4. **Charge-selection and charge-profile terms:** a Mexican-hat quartic that selects the share, a topological /
   winding / boundary selection, a second scalar at 5.0732 GeV, MASTER_CHARGE's compensated profiles, and an
   environment-keyed UNcompensated positive lobe (a charge source coupled to the baryon current inside a region).
5. **Search by evolution,** not enumeration: point mutation, crossover, term insertion / deletion, constant
   perturbation; plus a mutated-null population of random-constant members for look-elsewhere.

**By-hand guess, written before any code:** NO MEMBER BEATS FORM B on both footings. Reasons expected: (a) G0b fails
for every member whose share is not derived with zero fitted constants, and no family here derives it (the hat
renames 5.41 into a quartic and breaks the CMB line; winding is scale-free; the 5.07 GeV scalar fails G7); (b) G10c
fails for every member that keeps the law on the galaxy test set; (c) G11a / G13a need more cluster-outskirt charge
than any healthy, CMB-clean term gives. The one place I expect movement is **G2**: a smooth body-keyed screen has no
S-prime term at the Sun, so G1 reads the template alone, and the field switch can keep Pal 4 Newtonian. If that
works, a member could read 11 / 4 / 2, with G4, G5, G9 and G0a carried from form B's carrier (labelled). I do not
know whether the bins, Arm A, the EXT populations, G1 and G3 meet at one (L, shape); that is the first thing the
search answers.

## 1. The genome (frozen)

A member is one value on every block. Blocks that do not apply take `na`.

**A. Carrier block (ASG1's axes and values, unchanged):** C in {K, D, Q, A, N}; F in {simple, standard, exp, deep,
flipped}; E in {even, odd, newton} for K and D; W = (c13, c14) in {0, 1e-3} x {0, 1e-6, 1e-3} for Q and A;
s in {+1, -1}.

**B. Screen block.** Either one screen S, or a field switch (g*, S_hi, S_lo): S_hi where the body's external field
g_e >= g*, S_lo below. g* in JGS1's ten values {1e-12, 3e-12, 1e-11, 1.5e-11, 2e-11, 3e-11, 5e-11, 1e-10, 1.5e-10,
1e-9} m s^-2. Each screen is `none` or a product of one or two factors. A factor is (key, shape, constants):

| key | what x is (x large = law on, x small = screened) | class |
|---|---|---|
| Tf | T* / T, T = 2 G M(<r) / r^3 + T_host (the field tide, TSS1 / NOGO2's key) | field Hessian |
| Rho | T* / (4 pi G rho) | matter-local density (NOGO2 theorem 2) |
| Gf | g* / \|g\|, \|g\| = sqrt(g_self^2 + g_e^2) | field gradient |
| V | r / (r_M sqrt(alpha / 2)), alpha in {1e-7, 1e-6, 1e-5} | value of an auxiliary field (HSK-A; NOGO2 theorem 3) |
| B | r / (L (M / Msun)^gamma), gamma in {-1/3, -1/6, 0, 1/6, 1/3, 1/2} | body-keyed (matter positions and masses) |

| shape | h(x) |
|---|---|
| step | 1 for x >= 1, else 0 |
| erf | (1 + erf(ln x / w)) / 2 |
| pow | 1 / (1 + x^-m) |
| cedge (compact soft edge) | exp(-x^-m) |
| dpl (double power law) | 1 / (1 + x^-m1 + (x / b)^-m2) |
| logramp (log-kernel) | clip(1/2 + ln(x) / w, 0, 1) |
| gk (Gaussian kernel) | 1 - exp(-x^2 / 2) |
| cbox (compact support, C1 edge) | 0 for x <= x0, 1 for x >= 1, 3 t^2 - 2 t^3 in t = ln(x / x0) / ln(1 / x0) between |

Constant ranges: L from 0.1 kAU to 272.63 pc (JGS1's longest length; log-uniform); T* from 1e-35 to 1e-21 s^-2;
g* for Gf from 1e-12 to 1e-9; m, m1, m2 in [0.2, 12]; w in [0.05, 6]; b in [1, 1e3]; x0 in [1e-3, 0.9].

**C. Charge block X:**

| X | what | fitted constants beyond form B |
|---|---|---|
| none | no cold share | -1 (drops 5.41) |
| rules | share 5.41 x baryons with rules 5 + 6 imposed (form B) | 0 |
| action | share 5.41, action-only layout (ASG1) | 0 |
| hat | rules, with the share selected by a Mexican-hat quartic V = -mu^2 s^2/2 + beta s^4/4 (minimum beta s^2 / mu^2 = 1) | 1 (beta; 5.41 renamed) |
| wind | rules, with the share labelled by a winding / topological / boundary integer (DeepSeek's closure: no selection, R = (n_q/n_b)(m_q/m_p)) | 1 (the integer's mass) |
| sc5 | rules, with a second scalar at 5.0732 GeV carrying the share (MASTER_CHARGE) | 1 |
| comp | rules plus a MASTER_CHARGE compensated profile: family PL / GA / BS on its committed shape grids, amplitude A, deficit B solved by exact neutrality per object | shape constants + A |
| env | rules plus an UNcompensated positive lobe of the same families (a charge source on the baryon current inside r_x), amplitude A | shape constants + A |

**D. Constants.** Forced: G, c, H0, a0 = c H0 / 5.79, T_host (the record's), r_M = sqrt(G M / a0). Fitted: form B's
own (kappa = 1/2, 5.41, L* = 25 pc), plus every continuous constant of the member's screen and charge blocks. N_fit
(extra, beyond form B's three) is counted for every member and printed with every card; a member with N_fit > 8 is
not generated.

## 2. The funnel: ORDERED, cheapest first; a member stops at the first filter it fails

**(i) Static weak-field limit.** ASG1's test set and line, unchanged: Plummer spheres M_b 1e7-1e11 Msun, 40 radii
0.3-100 kpc, no external field (so the low-field screen applies), |g / g_law - 1| <= 1e-3 at every point, both
footings. ASG1's carrier logic is reused (exec'd from its committed source). At the test points: Tf, Rho, Gf, V as
ASG1 evaluates them; B keys with the galaxy as the body (r from its centre, M = M_b). Charge comp / env: the phantom
inside r_x is multiplied by (1 + A pos(r)) (the record's halo IS the charge in Q), the deficit by (1 - B neg(r)).

**(ii) Health.** H1 no ghost, H2 no gradient instability, H3 bounded below (criterion B, the one form B's G8 was graded
on). A member that passes only because a piece is NOT EVALUATED passes "provisionally" and reads G8 NOT GRADED.
- Carrier part: ASG1's `health` logic for (C, F, E) unchanged (PA6's speeds for K and D; records for Q; A provisional;
  N QUMOND well-posedness).
- Tf in Q: GHOST (NOGO2 theorem 1), for every shape (the record's statement; not re-derived per shape).
- Tf, Rho in K, D, A, N and Rho in Q: ASG1's jet engine run on the member's own shape (key "full" for Tf, "trace" for
  Rho) on NOGO2's media, growth if N T*^2 > 1e-9. Steps graded as ASG1's logistic limits.
- Gf: QUMOND well-posedness d(nu_eff y)/dy > 0 on y in [1e-6, 1e8] with the member's own shape (computed); in Q no
  record grades a field-gradient key's khronon symbol, so a passing Gf member passes provisionally.
- V: HSK1 (HEALTHY); its reach is fixed by NOGO2 theorem 3 (S = 1 for r >= r_M sqrt(alpha / 2), 0 inside), so V
  takes no shape.
- B keys in Q: computed. The field energy is E(g) = |g|^2 + S(x) W_Q(|g|) with S read from the matter, so the
  field's kinetic matrix is 2 I + S Hess W_Q. H1-H3 pass iff 0 <= S <= 1 everywhere (checked numerically on the
  shape) and 2 I + S Hess W_Q is positive definite on g / a0 in [1e-6, 1e8] (checked numerically for S in [0, 1]).
  B keys outside Q: NOT EVALUATED (ASG1's rule for length screens), provisional.
- Field switch: well-posed only if the screen never tightens as the field rises: S_hi(x) >= S_lo(x) at every x on a
  1e-4-1e4 log grid for every mass used, AND ASG1's gradient-key test at g* passes. Otherwise stop.
- Charge: comp must be feasible (A Bmax <= 1, MASTER_CHARGE's rule: the deficit share never negative), else stop.
  env is a non-conservation of the cold sector's charge: NOT EVALUATED, provisional. hat, wind, sc5: no new kinetic
  sign (pass).

**(iii) GW speed.** ASG1's `gw_dev`, line |c_T / c - 1| <= 1e-15.

**(iv) CMB / G7 / G14 lines.** A member failing a line stops here (its row is still printed for the controls).
- G14 (CMB, CJ1 / CSA1): share present at recombination at 5.41 (rules, action, comp with net charge 0, wind, sc5)
  PASSES; none FAILS (PA6 T1.cold); hat FAILS (beta s^2 / mu^2 = 1 at the selecting minimum against CJ1's line
  1.333e-6); env: NOT GRADED (no Boltzmann run, no creation history), provisional.
- G7: sc5 FAILS (MASTER_CHARGE: the scalar fixes the share only as 100 % of the cold component); every other member
  PASSES (fields only; cold dark energy, never a particle).

**(v) Gate card**, per footing, every row from a grader already on the record, run on the member:

| row | grader for a member |
|---|---|
| G0 | G0a: ASG1's rule; B keys in Q carry the covariant writing of form B's Lstep (labelled carried). G0b FAILS for every X that imposes or selects the share with a fitted constant (rules, hat, wind, sc5, comp, env); X none / action: nothing to derive (ASG1). G0 = worst. |
| G1 | The Sun (1 Msun, g_e = 2.32e-10, PQ form): CW1's Solver (exec'd from pinned source, as TWR1 builds it) with the phantom forcing multiplied by the member's S at each node instead of CQ1's step; Q2 = q 1.5 a0 / r_M <= Park (5.2e-27 s^-2). For Tf keys the S-prime shell term of RGT1 / MASTER_SCREEN's G1 kernel is added (the key reads the field's Hessian). For Gf keys the analogous dS/dg term is not on record: G1 NOT GRADED unless the template alone FAILS. B, V, Rho keys have no field-derivative term. |
| G2 | Registered reading R (JGS1 / RGT2's rule): DR4's seven bins chi2 <= 14.067 (ARA6's population and template, MASTER_SCREEN's BinsHarness, gamma = 1 + S (gamma_PQ - 1) per pair at the pair's r3d, Mt, g_e = 1.9e-10) AND the pooled gamma on TWR1's 4 PQ populations (S4) in Arm A's band AND on TWR1's 16 EXT populations in the band. Newton reading N beside (information). |
| G3 | TWR1's g3row with the member's S in the Solver: Earth, Mars, Saturn anomalies <= their lines (8.6e-15, 1.40e-15, 6.9e-15 m s^-2), and the Newtonian-limit extra field <= 2.3e-5 of g_N at 1 AU. |
| G4 | (iii)'s number. |
| G5 | ASG1's per-carrier rule; B keys in Q carry V3W's record for Lstep (labelled carried). |
| G6 | Pal 4's central reading (D10's L*_95 at P1 E_mid, 21.68 / 22.85 pc; JGS1's rule for steps): Pal 4 (3e4 Msun, point mass for the key, g_e in ALT1's bracket per footing; a bracket straddling g* is graded on both branches, PASSES only if both pass) is Newtonian iff S <= 0.02 at every r <= L*_95. Tf keys: MASTER_SCREEN's anchor (S <= 0.02 over Pal 4's band 2.512e-29-1.660e-28 s^-2). Rho: ASG1's rule (unscreened). |
| G7 | (iv). |
| G8 | (ii)'s word: PASSES only if H1-H3 computed or recorded; provisional -> NOT GRADED. |
| G9 | ASG1's per-carrier rule. |
| G10 | G10a: SPARC (low-field branch unless g* < SPARC's bracket top) via JGS1's committed class words at the label of the smallest r beyond which S >= 0.99 for M >= 1e7 Msun (mapped down to JGS1's grid, less screening); Tf keys: SGS1 / MASTER_SCREEN's row words (all-SPARC median in CI and rms <= 0.0344). G10c FAILS for every member that passes (i) (ASG1's rule; BPL1 / RAW10 keep the raw row at -0.507 / -0.545); the G10c harness number is printed beside for members with a screen at galaxy tides. G10 = worst. |
| G11 | G11a: rules / action / hat / wind / sc5 / none: FAILS (record; EHS1 B21 K0r6; JGS1 edge words). comp / env: MASTER_CHARGE's exec'd ISO1 / KRR1 harness, model = base + A (U - V) (V = 0 for env), PASSES iff the record baseline B1_FBR1 passes (all groups inside 2 sigma AND chi2 p >= 0.01) on the footing; B2_ISO1 beside. G11b, G11c carried (form B's words). |
| G12 | ASG1: every screen length (where S reaches 0.99) <= 272.63 pc. |
| G13 | G13a: comp / env: MASTER_CHARGE's exec'd cluster stack, but anchored to the record: R(A) = ratio(A) / ratio(0) on the OUTER bins, Z = (meas - pred_ZN4 R(A)) / s on ZN4's G-OUT-M3 cell, PASSES iff \|Z\| <= 2 in both h cells (f* = 0.034, the graded value); A = 0 must give ZN4's +4.41 / +4.07. MID (G-MID-T3) printed beside. Every other X: FAILS (record). G13b-d carried. |
| G14 | (iv). |
| G15 | NOT DECIDED (data label). |
| G16 | ASG1: NOT DECIDED (Carl's decision 12-07n) if every screen length <= 272.63 pc, else NOT GRADED. |

A parent row FAILS if any sub-row FAILS. Tally = (PASSES, FAILS, NOT DECIDED, NOT GRADED). Rows carried from form B's
record (G0a, G5 for B keys in Q; G4 and G9 follow the carrier exactly as ASG1) are labelled "carried" on the card.

## 3. The search

- **Seeds:** form B; ASG1's tying members (one per group); the TSS1 template (Ts n 0.7); RGT2's Gaussian filter; JGS1's
  best two-length step; MASTER_SCREEN's best band and best cubic (as Tf factors); MASTER_CHARGE's best feasible
  profile; plus random members.
- **Operators:** point mutation (any axis value), constant perturbation (log-normal, 0.3 dex on scales, 0.15 dex on
  exponents and widths, 0.3 dex on A), crossover (uniform over the blocks carrier / screen-hi / screen-lo / switch /
  charge), term insertion (add a second factor, a switch, or a charge profile) and deletion.
- **Fitness:** lexicographic: (PASSES, -FAILS, -NOT GRADED) of the card (a member stopped at a filter scores below
  every carded member, ordered by the filter it reached), then minus the sum over failing continuous lines of
  log10(value / line) (distance to the frozen lines). Ties broken by fewer fitted constants.
- **Budget:** per footing, 4 independent runs (seeds 1-4), population 200, 60 generations, elitism 10. Memoised by
  genome; the number of distinct members evaluated is counted and reported.
- **Mutated-null population (look-elsewhere):** per footing, as many distinct members as the evolved runs evaluated,
  drawn from the same genome distribution with random constants and no selection. Reported: the tally histogram of
  both populations, and the surplus (evolved minus null) at every tally >= form B's.
- Footings are run separately; nothing is pooled; a member's word is per footing.

## 4. Tolerance ladder (diagnostic only)

For every carded member and every continuous line (law 1e-3; c_T 1e-15; Park; bins chi2 14.067; Arm A band (half-
width about its centre); EXT band; the three planet lines; Pal 4's 0.02; G10a rms; G11a 2 sigma per group and p;
G13a |Z| 2; CJ1's 1.333e-6): the distance value / line, and the tally that the member WOULD read with every line
loosened by 1.5x, 2x and 3x (bands widened about their centres). **PASS words are given ONLY at the frozen lines.** A
loosened tally is printed as "at 2x: 11 / 4 / 2 / 0" and is never a word. The best member at each tolerance is printed.

## 5. Words (per footing, never pooled)

- **BEATS FORM B:** some member reads PASSES >= 11 with FAILS <= 5 and NOT GRADED = 0 at the frozen lines. Printed
  beside: "(carried)" if any of its PASSES rows is carried from form B's record; "(by deletion)" / "(by addition)" as
  ASG1 defines them.
- **TIES:** no member beats, and some member other than form B itself reads exactly 10 / 5 / 2 / 0.
- **NO MEMBER BEATS FORM B:** otherwise.
- Separate word for the full card: **PASSES EVERY GATE** iff some member reads 17 / 0 / 0 / 0. G15 is a data label and
  G16 is NOT DECIDED by Carl's decision for every member with lengths <= 272.63 pc, so this word is expected
  unreachable by construction; the lane therefore also reports **PASSES EVERY GRADABLE GATE** iff some member reads
  15 / 0 / 2 / 0. Neither is ever given at a loosened tolerance.

The best member on each footing is reported with its exact Lagrangian (written out term by term), its constants,
N_fit, its seventeen words, the distances to every line, and its ladder row.

## 6. Controls (all must pass, else the lane word is NOT EVALUABLE and the reading is printed beside)

- **K0 (ASG1's best members reproduced):** through MUT1's own graders, form B reads FRZ1's seventeen words (10 / 5 / 2
  / 0) on both footings; one ASG1 tying member per group (Lstep 100 pc; two-length L_hi < L_lo) reads 10 / 5 / 2 / 0;
  planted AQUAL reads ASG1's K0-AQUAL card (G1, G3, G5, G14 FAILS; G4 PASSES).
- **K0-graders:** the reused graders reproduce their committed numbers: bins (tr_bins: TSS1 template A4 chi2 8.186896
  / 9.1168, bare law 48.831 / 84.536, all screened 27.672, rel 1e-4); pooled S4 (TWR1: bare 1.146875 / 1.206875, all
  screened 0.9925 / 1.013125, |d| <= 1e-6) and EXT all screened 0.99640625 (JGS1); the Solver with sfun = CQ1's step
  equals TWR1's Screened solver (q, rel 1e-12) and plain Cassini 6.063 / 6.601 x Park, x_s,min 0.732825 / 0.841395
  (cq1, rel 1e-6); G13a at A = 0 gives ZN4's +4.408 / +4.407 (|d| <= 0.01); G11a baseline chi2 B1 319.0077 / 316.8996
  (rel 1e-6); the jet engine reproduces NOGO2's M1 rows (ASG1's K-NOGO2).
- **K1 (planted member recovered):** a hidden member (a B-key smooth screen with a switch and a comp profile, constants
  drawn by a fixed seed) defines a synthetic target vector of its own continuous gate numbers; the same GA, with
  fitness = distance to that vector, must find a member within 2 % of every target number within one run's budget.
- **K-MUTATE (a0 x 10 must flip):** the member's a0 multiplied by 10 while the graders keep the record's a0: K0 form B
  and the lane's best member must each change their card (expected: both stop at (i)). Reported as BITES / DOES NOT
  BITE.
- **Lean:** `MUT1.lean` certifies per footing the best tally, the funnel arithmetic, the word and that no stored member
  beats (or the beating member's tally); `MUT1_MUTATE.lean` (a member planted at 17 / 0 / 0 / 0) must fail (exit 1).

## 7. Compute

One process at a time, `nice -n 17`, `caffeinate -i`, OMP_NUM_THREADS = 1. Checkpoint on SIGTERM (per generation).
Watchdog: pause if free disk < (free disk at start - 5 GB), if free memory < 20 %, or if swap used grows by more
than 2 GB over its start value. Not started while a 1024^3 run is live. Wall budget 10 h. Outputs under F; nothing
large committed; every file grepped for home paths, user names and mail addresses before any commit.

## 8. Rules

Adopts nothing; changes no gate word. Verify a fail as hard as a win: any member that reads BEATS is re-graded from a
fresh process with every grader's committed control re-run, and its carried rows are listed. kappa = 1/2 and 5.41
FITTED; footings never pooled; cold dark energy, never a particle, in form B. No network fetch. "Carl's", never
"owner". Commits with explicit paths only; no history rewrite.

Seen before this commit (disclosed): a timing test of MASTER_SCREEN's BinsHarness and ArmHarness on a TSS1-like
template (T* 3.16e-26, n 0.7: bins chi2 8.96; S4 1.1512 canonical) to size the compute. No member of this lane's
genome was evaluated.
