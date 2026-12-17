# CLOSURE PLAN — 2026-12-14

Scope: the work from 2026-12-02 (Gaia DR4 release day) to 2026-12-14, read off the committed
record (`qwen_4_push/AGENTS_2026_12_12/`). Information only: nothing here is a lane, adopts
nothing, and changes no gate word. Every number is a citation from a committed artifact.

Termination line: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.

---

## 0 · The definition, so the target is not mythical

The record's own definition (`physics-closure-audits` / FINAL_CLOSURE §42): **closure = every
row carries a final word** — PASSES, FAILS, or CANNOT BE DECIDED with the data named — plus the
certified core, the premise ledger and a machine checker. It is NOT "every row passes".

Under that definition the card hit closure on 2026-12-13 (§42) and the landing paper certifies
it: `10 PASSES / 5 FAILS / 2 NOT DECIDED`, every row with a deciding fact, `check_final_closure.py`
PASS 0 failed, `check_landing_paper.py` 12/12.

So this plan is not "reach 17/17". It is: (A) land the one finished lane that supersedes the
pricing, (B) close the two open computations with pre-registered kills, (C) seal the four data
waits, (D) publish the final statement. 17/17 is addressed in §5 and is not reachable inside
the frozen row set.

---

## 1 · The board, after the last two weeks (citations)

**Tally (FINAL_CLOSURE §42; unchanged today):** 10 PASS / 5 FAILS / 2 NOT DECIDED.

| gate | word | deciding fact | the single thing that changes it |
|---|---|---|---|
| G1, G3, G4, G5, G6, G7, G8, G9, G12, G14 | **PASS** | ten frozen passes (Cassini 2.74e7x inside; PPN gamma-1 <= 9.8e-14; c_T to 5.1e-32; slip <= 5.9e-15; L* >= 21.7/22.9 pc; no particle; health H1-H3; alpha1=alpha2=0; DR4 MW curve LFL1 chi2 7.72/7.01 vs 7.24; CMB likelihood 3732.7558 vs 3732.7550) | — |
| G0b | **FAILS — POSTULATED** | boundary datum; symmetry fixes no amplitude (QW11, 32 thm); theta-sector has no period (QW15, 39 thm: `no_period_functional`); now POSTULATE-P declared (QW17) | a measured `A`; the word itself cannot move under its frozen rule |
| G2 | **FAILS (standing) / WAITS (DR5)** | frozen DR4 line cannot decide; z_N 2.19-2.99 never 3; adopted table has no PASS row; K-AQUAL band 1.1614-1.1814 / 1.1892-1.2242, asymptote 1.177377080/1.212800198 BAND-IN, 20-seed 19/20; K-ROUTEA misses by 0.007726/0.000682 (kernel fork) | DR5 (`gamma_hat`, not N) |
| G10c | **FAILS — NO-DATA** | 10/12 strict HUDs (11 permissive); AGC 114905 distance flow-only; N_strict_max = 11 vs floor 12, permanently for 17A-210 (QW10, QW14) | processed VLA 17A-210 + a 12th admissible HUD |
| G11a | **FAILS — UNIVERSAL (NO-GO)** | frozen text 8eea034487; A/F 0.780043 < m_min 0.836789/0.787286; max-flow 56/64 at z=0.3, 64/64 at z=0; min-cut 952.36/7000.34 Mpc^3; owner's v2 TABLE reading also FAILS (1/4: V2-A passes, V2-B/C/D fail) | none in class: measured donor depletion d >= 0.5958 (D1) / 0.3173 (D3), raw ESD D11a |
| G13a | **FAILS** | level +0.239236/+0.251875 dex (Z 8.6/9.1); OFFSET-IRREDUCIBLE over six normalizations (share, member fraction, projection, outer profile, IMF, 2-halo); share as one number fails Planck (Delta chi2 +908.9/+900.2 at X=7) | D13-B |
| G15 | **NOT DECIDED** | no sigma_b at all yields PASS at the filed gamma_hat; alt edge sits on the content the data disfavour by LR 49/79; needs DR5 | DR5 (moving `gamma_hat`) |
| G16 | **NOT DECIDED** | G16-OPEN; every registered shape fires; VC-MISS; D16 datum in-record is unblind (B1 NO) and not independent (B2 NO); R1 excluded both footings | blind independent pulsar-acceleration sample |

**What the DR4 window actually settled (2026-12-02 -> 12-14, ~3,230 commits, 119 lanes in the
12-12 wave alone):**

1. **DR4 landed 12-02 and was processed the same week.** G15 on the record's own 7,416-pair DR4
   catalogue: z_A +0.380/+0.598 vs the 3-sigma line; the sigma_b a PASS needs
   (0.007967/0.011400) sits below the frozen systematic floor 0.020; `unreachable at any N` at
   the filed `gamma_hat` (QW9_G15_DR4_LANDING). DR5: not before end-2030 (ESA scenario).
2. **G2's band was built in the record's own kernel and the asymptote derived**:
   w = <cos^2 psi> = 1/3 -> gamma_v = 1.177377080/1.212800198, BAND-IN (canonical margin
   0.25 sigma_top); kernel fork named (K-AQUAL vs K-ROUTEA); the 0.38 sigma_b claim retracted
   (0/6 cells); the frozen pre-registration returns WAITS (DR5; 19/20 seeds).
3. **G0b closed as a theory door**: the clock-flow term is a boundary datum; the parent
   theta-equation gives every frequency/period, so no record datum can be the window
   (QW11, QW13_ACTION_AMPLITUDE, QW14_CLOCK_PERIOD, QW15_THETA_SECTOR). The theory emits one
   falsifiable number: `A = Q_req/tau* = 0.01692958116` canonical / `0.01853029632` alt, 2.720%.
4. **The owner's two structural moves were spent and tested** (QW17_ONE_SHOT, FROZEN_CRITERIA
   committed alone d5b8a17aa7; result on disk, not yet boarded):
   `POSTULATE-DECLARED` (window P = tau*; G0b's word explicitly does not move),
   `G11A-V2 FAIL` (conjuncts passing 1/4), `HARNESS-SEALED (four specs)` (0 of 4 delivered).
5. **G13a's and G10c's last levers died with numbers**: IMF-NOT-A-LEVER (4.11% of the gap),
   TWOHALO-NOT-A-LEVER (8.1x too small), SHARE-NINE (Planck), VLA17A210 NO-DATA (short by 1),
   HI_ARCHIVE NO-DATA (10/12 strict).
6. **G16's datum audit: D16-IN-RECORD (graded), not NO-DATA** — but unblind (B1 NO) and not
   independent (B2 NO); R1 excluded both footings (chi2/N 11.94-13.35 canonical / 11.96-13.39
   alt, p <= 8.8e-47); shape NO SEPARATION (max S 0.495 vs 2.0).
7. **The theory side is formally exhausted**: 1D depth law dead (t_min 4.807/4.770 S);
   AX-FormB Arm P2 restores 8-family order and closes the 7 non-HUD families (t_min
   1.092/1.534 S <= 2.0), sole obstruction = HUD-G10c vs low-mass SPARC at identical
   |Phi|/c^2 (lp -0.54 R -0.422 vs lp -0.25 R -0.008); 2D LP (u, fg or log sigma_b) admits
   t_min 0.1593/0.5238 S but 12 two-sector covariant models CLICK=False; monkey lab NEGATIVE
   (about 1.1B formulas, about 1.1M parameter-free Lagrangians; the one click m = exp(e^-q) is
   FRAGILE, 37.0% of 200 stratified reseals vs sibling 35.5%/27.5%, flip 5.0%, law 2.5%).
8. **External inputs graded, none adopted**: the 2026-12-14 Lean-completion scaffold NOT ADOPTED
   (superfluid DM breaks ontology; Z_scr re-opens G3/G4 against PHANTOM_HEALTH hard NO-GO; toy
   fails two computed checks); one constraint extracted: the second argument must be a length
   carried by the local environment, not a global scale.

---

## 2 · STEP A — board what is finished (do first; one commit, no new physics)

**A1. Land QW17_ONE_SHOT.** 19 files are on disk untracked; `FROZEN_CRITERIA.md` alone is
committed (d5b8a17aa7). The recorded first build ended `QW17_ONE_SHOT BUILD FAILED` on the axiom
gate (46 lines: 38 exact + 7 subsets + 1 non-standard); a re-run by this audit against the
current audit capture gives `QW17_ONE_SHOT BUILD OK`: 61 theorems, non-standard 0, 0 sorry,
twins 8/8 rejected on content, controls 6/6 compile, `results ok=True`. The first run read a
stale line (the capture was rewritten at 21:42, after the 21:41 gate read). **Retry the build
once before treating a gate as broken.**

Words to board: `POSTULATE-DECLARED`, `G11A-V2 FAIL` (1/4), `HARNESS-SEALED (four specs)`.

**A2. Repair the shared index first.** 7 staged deletions are index-only: for each,
`git hash-object <path>` equals `git rev-parse HEAD:<path>` (verified: QW13_TWO_INVARIANT set,
QW17 FROZEN_CRITERIA). Pathspec-limited reset or a private-index commit; nothing is lost.

**A3. Append §49 to FINAL_CLOSURE and re-issue the pricing.** The QW17 test is the owner's
priced decision, executed under its frozen word rule, and it returns no PASS on either priced
item:
- G0b keeps `FAILS — POSTULATED`; the postulate declares an input and a falsifiable amplitude
  `A = 0.01692958116` / `0.01853029632` (2.720%) — the word moves only to a measured A;
- G11a keeps `FAILS`; the table reading fails V2-B (56/64, 64/64), V2-C (no measured donor
  depletion), V2-D (chi2 199.1118/195.8267 vs 73.68, no D11a).

**Consequence: the 12/17 "today" pricing in §48 is superseded.** Both owner-priced moves were
run as frozen tests and neither buys a row. The board stands `10 PASS / 5 FAILS / 2 NOT
DECIDED`; the witnessed maximum is `10/17`; no priced owner decision remains that buys a row.
Re-run `check_final_closure.py` and `check_landing_paper.py` after the append; update the
landing paper's "what is left" line only through the same supersession.

---

## 3 · STEP B — the two computable closers (optional; no gate word can move)

Both are worth doing only to remove the last open questions; neither can move a gate word under
the record's own rules. Order: B1 then B2.

**B1. QW12_CURVATURE_A0 — grade the last click with the record's own graders.**
- Object (exact, nothing tuned): `F(z,q) = F_B(z m)/m`, `m(q) = exp(e^-q)`, `q = (r_ta/r)^3`,
  `z = |grad Phi|^2/a0^2`; `mu = dF/dz = mu_B(sqrt(z m))`. Galaxy interiors (q >> 1) are
  exactly form B.
- Attacks: `QW12_CA0_LITE` FRAGILE — the click wins 37.0% of 200 stratified reseals (sibling
  `1+e^-q` 35.5%, `exp(e^-q/2)` 27.5%, flip 5.0%, law 2.5%); the projected grader and Lean
  obligations were left OPEN.
- Assumption dropped: the monkey's local `nu` ratio is not the record's statistic — grade the
  projected lens ratio on the record's own G11a and KiDS-ISO graders (QW11_MONKEY_REPIN rows),
  both footings.
- Pre-registered kill / word: `CONFIRMED` only if (i) chi2 on the record's G11a statistic is
  below the law's on both footings, (ii) SPARC chi2/n within 0.01 of the law, (iii) no other
  gate worsens beyond its own frozen tolerance (G10a, G10c, G13a, G16, SLACS, X-COP, Ly-alpha,
  BBN), (iv) the four twins bite (`exp(-e^-q)`, `1+e^-q`, `exp(e^-q/2)`, `m = 1`); plus Lean
  (derive mu, mu > 0, elliptic, mu -> 1 as z -> inf, flip twin breaks one). Expected: FAIL.
- Why it cannot move G11a: V2-B/C/D stand on supply, donor and chi2 independent of `mu`.
- On CONFIRMED only: the successor `QW12_Q_IS_A_FIELD` (write q as an invariant the action
  varies; derive the source term).

**B2. The second invariant at matched u — the one structural change the ceiling owes.**
- Attacks the record's last open theory obstruction: AX-FormB Arm P2 closes 7 of 8 families
  simultaneously (t_min 1.092 / 1.534 S <= 2.0) and the full 8-family LP sits at t_min
  3.0403 / 3.1180 S; dropping EITHER HUD-G10c or low-mass SPARC clears the 2.0 S bar. The
  pair collides at identical |Phi|/c^2 with R -0.422 vs -0.008. The 2D monotone LP
  (u_GR with gas fraction or log sigma_b) admits t_min 0.1593 S can / 0.5238 S alt across
  all 8 families — the class is not empty in the relaxation — but the 12 two-sector covariant
  models built so far give CLICK=False on all 12.
- Assumption dropped: `a_eff` depends on potential depth alone. The new structure: ONE
  `mu(u, s)` with `s` **environment-carried** (local density / gas fraction / local field,
  not a global scale — the 2026-12-14 constraint), zero new free constants beyond the fitted
  set and the 8 premises, Newton-safe `A(X)^2 F_B(Y/(a0^2 A(X)^2))` form.
- Pre-register the degeneration kill-gate FIRST: if the extension relaxes into an unconstrained
  halo / one fit per object, it is the comparison model with extra steps and dies.
- Kills: (i) matched-u separation HUD-G10c vs SPARC dwarfs must exist while the SPARC rms stays
  <= 0.0660 (law) or its frozen guard; (ii) the 7-family non-HUD closure stays <= 2.0 S;
  (iii) no re-opening of G1/G3/G4/G5/G6/G12 and the Cassini self-source stays 1.21e-10 vs
  1.68e-6; (iv) sealed 1/3 hold-out click with the record's law bar. Route: lane.
- Note: even a pass here is a theory-side closure. The gate words G10c and G13a are
  data-decided (D10c, D13-B); a lane result does not move them.

---

## 4 · STEP C — seal the four data waits (the only things that can move a word)

QW17's harness froze one acceptance spec per datum; `HARNESS-SEALED (four specs)`, 0 of 4
delivered. When a delivery lands, run the spec — no new criteria are needed — then the
consuming lane's own frozen grader. A word moves only if both say PASS.

| spec | rows | datum | acceptance bar (frozen) | status today |
|---|---|---|---|---|
| S3 | G2, G15 | Gaia DR5: gamma_hat per footing, sigma_fit, N_pairs, estimator version, sigma_sys(b) | sigma_b < 0.0538 can / 0.0639 alt; abs(z) <= 2 in the registered band 1.1614-1.1814 / 1.1917-1.2267 (QW13_DR5_PREREG §1.5); G2 PASS only SCREENED_EXCLUDED + in band + gamma_hat-1 > 3 sigma_b; G15 PASS only LAW_FIRST_EXCLUDED + abs(z_N) < 2; no (PASS,PASS) cell | absent; not before end-2030 (ESA) |
| S4 | G16 | blind, independent pulsar accelerations (not among the 69 rows; or a K_z from Gaia DR4 not RKZ4's source) | B1 blind = YES and B2 independent = YES, then A1-A4 admissible, then the kill-only grade (d >= 3 scalar / p < 0.0027 vector) | absent; every public sample is Donlon-lineage (DPS1: B1 NO, B2 NO) |
| S2 | G13a | D13-B: outer DeltaSigma_t at 1.42-3 Mpc around the eRASS1 G-OUT-M3 sample, from a survey other than KiDS-1000 | ZN4's G-OUT-M3 grader: abs(Z) <= 2 in both h cells (0.672 / 0.686), each footing | absent; adjacent eRASS:5 x DES-Y3/DECADE fails the A1a same-sample test |
| S1 | G10c | processed VLA 17A-210 calibrated cubes/MSes (+ the ten Gault cubes) | n_admissible >= 12 including AGC 198596; AGC 114905 distance primary (never cz + model); 105-row median upper 95% end >= -0.10 and AGC 114905's +2 sigma end >= -0.10 | absent; 295.2 GB raw SDM un-restored; N_strict_max = 11 vs 12 |

Do **not** re-register G15 now: the alt PASS edge sits on the content the data disfavour by
LR 49/79; that is post hoc. The only honest mover is DR5 moving `gamma_hat`.

---

## 5 · STEP D — publish the closure statement v2, and the honest ceiling

One dated document beside FINAL_CLOSURE, machine-checked (C1-C6 + the landing-paper 12 checks):

1. the 17-row table at `10 PASS / 5 FAILS / 2 NOT DECIDED`;
2. the certificate (26 conjuncts, 8 explicit premises, 0 sorry; `certifiedV4_premise_free`
   shows the conjuncts need no premise — quote both);
3. the premise ledger: `kappa = 1/2`, share `5.41`, `L* = 25 pc` FITTED; `Lambda` INPUT;
   the declared postulate P wins the window;
4. the falsifiers with numbers: the amplitude `A` (2.720%), the wide-binary band, the inner-GC
   flip at R_GC 3.6 kpc, the 0.5535 mm null, dipole null, SLACS knife-edge;
5. the four data waits with their sealed acceptance bars and the DR5 date;
6. the single structural change (B2) with its degeneration gate.

**The ceiling, plainly (what can be said without hedging):**
- **10/17** is the witnessed maximum of the frozen card: no item moves a row without a postulate,
  a datum, or an owner decision. After QW17 the two priced decisions have been spent and
  neither passes.
- **14/17 is the most the frozen card can ever read**, and only with every external datum
  landed: DR5 adds at most ONE of G2/G15 (the frozen DR5 table has no (PASS,PASS) cell),
  D16 adds G16, D13-B adds G13a, D10c adds G10c. G0b and G11a stay FAILS under their frozen
  rules. Nothing in-repo changes any of it.
- **17/17 is not reachable inside the frozen row set**: G0b as frozen is conservation-impossible
  (1.6577x/1.8299x); G11a under its earliest frozen text is unsatisfiable (0.7800433 vs
  0.836789/0.787286); G2's registration has no PASS branch for the framework's own Newton-side
  prediction; G10c's pass line is a datum count (12 strict HUDs) the 17A-210 programme cannot
  reach. Each is a row-registration fact, not a mood — a new registration would be a new
  criterion committed before a number, which is the owner's call and not a lane's.
- **The theory side has no open door.** Every remaining word is a named external datum; the
  only structural idea left (B2) is a theory-closure computation, not a gate-word move.

---

## 6 · Do-not-reopen (each with its number)

| door | the number that closed it |
|---|---|
| G0b as frozen | 1.657726x / 1.829908x over the share; boundary datum; 32 thm |
| G0b clock period | `no_period_functional`; every P > 0 is a period (QW15, 39 thm) |
| G11a universal | 0.7800433013 < 0.836789 / 0.787286; 56/64, 64/64; min-cut 952.36/7000.34 |
| G11a table reading (v2) | 1/4 conjuncts: V2-B/C/D fail (QW17) |
| G2 new-shape family | 672 members, 0 passes; C_M reachable [1, 1.147] misses 1.1614 by 0.0144; 0/5 dynamics witnesses |
| G13a level | six normalizations dead; Planck Delta chi2 +908.9/+900.2 at X=7; conservation line fails |
| G10c carrier/SLACS repair | 55.0x/53.1x; f=1 ceiling 1.444x; aperture 50.31%; SLACS moves the HUD the wrong way (-0.4221 -> -0.6916) |
| 1D depth law | t_min 4.807 S can / 4.770 S alt vs the 2.0 S bar |
| 2D two-sector class as built | 12/12 CLICK=False (sealed 0.944-1.278 vs law 1.540-2.406) |
| monkey-lab click | FRAGILE 37.0% of 200 reseals; sibling 35.5%, exp(e^-q/2) 27.5%, flip 5.0%, law 2.5% |
| external Lean-completion scaffold | NOT ADOPTED: ontology break; PHANTOM_HEALTH hard NO-GO; toy SS theorem vacuous at x = 6.1e5; r_V = 1.394e2 pc -> mu(x=1) = 1.000000 |
| kappa = 1/2 derivation | exhausted ledger; live fork 1/2 vs 0.461; needs a 2.9% a0 measurement (DR4 gives 21%; DR5 <= end-2030) |

---

## 7 · The ordering in one line

Land QW17 (A) -> append §49 and re-run both checkers -> B1 (a1 projected grade, expected FAIL)
-> B2 only if the owner wants the tree's last theoretical question answered -> seal S1-S4 (C) ->
publish closure v2 (D) -> wait on DR5 (<= end-2030), D16, D13-B, D10c.
