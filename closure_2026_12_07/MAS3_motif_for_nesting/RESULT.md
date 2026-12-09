# MAS3 RESULT: which motif gains the most extra acceleration per level of nesting?

Criteria `MAS3_CRITERIA.md` (bbe641ef9d, committed alone before any number). Departure D1 `MAS3_D1.md` (4e639e4df1,
POST RESULT, committed alone before any D1 number). Law: QUMOND nu(y) = 1/2 + sqrt(1/4 + 1/y), UNSCREENED, isolated.
A in a0 units (footing-free). Kappa = 1/2 FITTED. Not blind (MAS2's numbers known). Adopts nothing.

## Words

| | word |
|---|---|
| **Frozen** | **NOT EVALUABLE** (K2 fails on the overall best motif, N 8: \|A - P\| 0.1759 against 0.02) |
| **D1, guard k = 5** | **NO FASTER MOTIF FOUND**: steps +0.6849 then **+0.6095** (line 0.64 on both) |
| **D1, guard k = 3** | **NO FASTER MOTIF FOUND**: steps +0.6749 then **+0.6187** |
| **D1 word** | **NO FASTER MOTIF FOUND** (the two guards agree) |

**Plain statement.** Tuning the motif buys a faster FIRST nesting step (up to +0.68 a0 at N 8, against MAS2's
+0.52 / +0.54), but the gain does not hold: the second step falls back to +0.61 / +0.62, near MAS2's untuned motifs.
Under the unscreened law, nested hierarchies keep growing per level, but no motif found here grows by more than about
0.6 a0 per level once two levels deep. Ten a0 would take about 14-15 levels in all at that rate (beside, not a word).

## Frozen run (`mas3.py`, run_mas3.txt, mas3.json, mas3.out)

- K1: MAS1 motif lambda 0.1 depth 2 reads 2.3691 against MAS2 D3's 2.3691: PASS.
- Search, proxy g = P(2) - P(1): N 3 +0.4787, N 4 +0.5208, N 6 +0.5860, N 8 +0.6777 (overall best).
- Graded steps (lambda 0.1, depth 1 -> 2): N 3 +0.4812 (A 1.4180 -> 1.8992, K2 0.0047); N 4 +0.5219 (1.4986 ->
  2.0205, 0.0011); N 6 +0.5937 (1.7273 -> 2.3210, 0.0012); **N 8 +0.5533 (1.7374 -> 2.2906, K2 0.1759 FAIL)**.
- So the frozen word is NOT EVALUABLE. Beside-rows of the frozen N 8 motif (`mas3_finish.py`; run_mas3_finish.txt and
  run_mas3_finish_resume.txt; mas3_finish.json): lambda 0.1 depth 3 **A 2.8575** (Q4 0.0007, Q7 0.0005; A_out
  2.5265; step from depth 2 +0.567); lambda 0.03 depth 2 **A 2.3745** (Q4 0.0000, Q7 0.0001; A_out 2.0572). Lambda 0.03
  depth 3 (added after the first push): **A 3.0241** (Q4 0.0002, Q7 0.0000; A_out 2.7382). So at lambda 0.03 this
  motif steps +0.6372 then **+0.6496**, both near or above the 0.64 line; at lambda 0.1, +0.5533 then +0.5669. These are
  beside-rows of a NOT EVALUABLE word: they grade nothing. The word line was frozen at lambda 0.1 only, and D1 ran no
  lambda 0.03 rows, so whether a guarded motif clears 0.64 twice at lambda 0.03 is OPEN (MAS2's lambda 0.03 steps were
  already +0.59 / +0.61).
- Mutant (`--proxy-mutant`, mas3_MUTATE.*): the difference proxy reads 2.0366 against 2.3691 -> K2 FAIL, caught, exit 1.

## Diagnosis (`mas3_diag.py`, run_mas3_diag.txt)
The N 8 best motif has a member pair 1.53 eps apart (N 3 / 4 / 6 bests: 7.87 / 12.78 / 4.89 eps). The proxy's top
member (36, of that pair) reads 2.4666, but its member picture moves with the sampling radius (2.7244 / 2.4852 /
2.2771 at 0.3 / 1 / 3 eps), and MAS2 D3's peak search restricted to it reads 2.1886. The proxy failed, not the
grader (member 63 reproduces the graded row, 2.2908 vs 2.2906). The hill-climb walked into overlapping members.

## D1: search only where the proxy is valid (`mas3_d1.py`; run_mas3_d1_k5.txt, run_mas3_d1_k3.txt; mas3_d1_k5.json, mas3_d1_k3.json; `mas3_d1_word.py`)

- K3: the frozen N 8 best (1.53 eps) is rejected at both guards: PASS.

| guard | N 3 | N 4 | N 6 | N 8 (overall best) |
|---|---|---|---|---|
| k = 5: proxy g | +0.4881 | +0.5792 | +0.6451 | +0.6802 (min sep 5.08 eps) |
| k = 5: graded step 1->2 (K2) | +0.4926 (0.0077) | +0.5832 (0.0035) | +0.6440 (0.0096) | **+0.6849** (0.0081) |
| k = 3: proxy g | +0.5058 | +0.5783 | +0.6001 | +0.6652 (min sep 7.50 eps) |
| k = 3: graded step 1->2 (K2) | +0.5130 (0.0103) | +0.5714 (0.0089) | +0.6039 (0.0040) | **+0.6749** (0.0166) |

- Depth 3 (lambda 0.1), graded because step 1 cleared 0.64:
  - k = 5: A 1.7432 -> 2.4281 -> **3.0377** (Q4 / Q7 PASS; A_out 2.5070). Step 2->3 **+0.6095**.
  - k = 3: A 1.7410 -> 2.4159 -> **3.0345** (Q4 0.0004, Q7 0.0002; A_out 2.5784). Step 2->3 **+0.6187**.
- Both below 0.64: NO FASTER MOTIF FOUND at both k; D1 word NO FASTER MOTIF FOUND.
- By-hand expectation (D1, before numbers): 0.55-0.62, NO FASTER at both k. The first steps came out higher (0.67-0.68)
  than expected; the second steps fell inside the expected band.

## Preview (POST RESULT, decides nothing; `mas3_preview_d3.py`, run_mas3_preview_d3.txt, mas3_preview_d3.json)
Written while the depth-3 rows ran: the proxy at depth 3. Check row, MAS1 motif: 2.9100 against MAS2 D3's graded 2.911.
k = 5: P(3) 3.0242 (graded later 3.0377, a 0.014 gap); k = 3: P(3) 3.0155 (graded 3.0345, a 0.019 gap). The preview
called both words before the graded rows; the words come only from the graded rows.

## Process notes (disclosed)
- The first mutant run passed `--mutate`, which also switched on the imported engines' own mutants (mas2's kernel, mas1's
  law); its output is kept as `mas3_MUTATE_flagbug.*` with a note. The MAS3 mutant was rerun with `--proxy-mutant`.
- At 00:34 UTC 2026-12-08 the frozen run (10 workers) was stopped by PID on a machine-load request (run_mas3.txt ends
  exit 143). Its remaining rows ran in `mas3_finish.py` on 3 workers, resuming from saved rows; the rows are the frozen
  plan's, unchanged. D1 ran on 2-3 workers; its first process (run_mas3_d1.txt, both k) was stopped by PID and split
  into one process per k (mas3_d1_k5.json copied from mas3_d1.json, resuming from its saved stages).

## Lean
`MAS3.lean` exit 0 (K1, frozen K2 fail, mutant caught, K3, each guard's two steps against 640, the two words agreeing);
`MAS3_MUTATE.lean` (the frozen 1.53-eps pair admitted at k = 3) exit 1.

## Not covered (as frozen)
Motifs with more than 8 members; lambda other than 0.1 / 0.03; depth beyond 3; non-self-similar hierarchies; the
screened theory (zero in the Solar System); external fields. D1 ran no lambda 0.03 rows (stated in D1).

## D2: the guarded motifs at lambda 0.03 (POST RESULT; `MAS3_D2.md`, 81e348ad13, committed alone first)
Carl's go, 2026-12-08: "Yes, run it". `mas3_d2.py`; run_mas3_d2_k5.txt, run_mas3_d2_k3.txt; mas3_d2_k5.json,
mas3_d2_k3.json. The two D1 best motifs as saved, no new search.

| motif | K4 min sep (eps) | A(1) / A(2) / A(3) | steps | K2 | A_out(3) | word |
|---|---|---|---|---|---|---|
| guard 5, N 8 | 5.08 (PASS) | 1.7432 / 2.4988 / 3.2330 | **+0.7555, +0.7343** | 0.0071 | 2.7440 | **FASTER AT LAMBDA 0.03** |
| guard 3, N 8 | 7.50 (PASS) | 1.7410 / 2.4744 / 3.1859 | **+0.7334, +0.7115** | 0.0178 | 2.7689 | **FASTER AT LAMBDA 0.03** |

- K5 (depth 1 independent of lambda): 1.7432 / 1.7410 equal D1's to 0.0000: PASS. Q4 / Q7 PASS on every row.
- **D2 word: FASTER AT LAMBDA 0.03** (the two motifs agree). Levels for 10 a0 at the second step: 12.2 / 12.6 in all.
- By-hand expectation (before numbers): about +0.72 / +0.66, FASTER at ~60 %. Both steps came out higher.
- Mutant (`--mutant`, run_mas3_d2_MUTATE.txt): with the K2 gate dropped, the frozen N 8 motif reads NOT FASTER (its
  first lambda 0.03 step is +0.6372) against the true NOT EVALUABLE: the words differ, CAUGHT, exit 1. **Disclosed:**
  MAS3_D2.md said the mutant would read FASTER; it reads NOT FASTER (0.6372 < 0.64). The exit rule (the two words must
  differ) was frozen and holds; only the stated mutant word was wrong.
- Lean: `MAS3_D2.lean` exit 0 (both motifs' steps against 640, K2, K4, second steps above their lambda 0.1 values);
  `MAS3_D2_MUTATE.lean` (k 3 second step claimed short) exit 1.

**Plain statement (D2).** The D1 word (NO FASTER MOTIF FOUND at lambda 0.1) stands. With the levels packed tighter
(lambda 0.03) the same guarded motifs DO hold a faster gain two levels deep: +0.73 to +0.76 then +0.71 to +0.73 a0 per
level, against MAS2's untuned +0.59 / +0.61 at lambda 0.03. So the faster hierarchy is a tuned motif AND tight
packing together; at lambda 0.1 the gain fades. Unscreened, isolated, depth <= 3; the motifs were tuned at lambda 0.1,
so a lambda 0.03 search could do better still (not run).
