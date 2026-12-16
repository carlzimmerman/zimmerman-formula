# ACTION MONKEYS: frozen criteria (2026-12-13, before any run of record)

Stage 2 of `instructions_from_claude/05_MONKEY_V2_FOR_17.md`. Engine: `action_engine.py`.

**Genome.** A Lagrangian kinetic function F(z, q) for one static potential, where:
- z = |grad Phi|^2 / a0^2;
- q = (r_ta/r)^3 is local matter curvature over de Sitter turnaround curvature.

Building blocks:
- constants: only {1/2, 1, 2, 3, 4, 1/3, pi, 2 pi, 4 pi};
- operations: sqrt, log(1+.), 1/., exp(-.), + - * /, and ** a constant;
- the wrapper modB(m) = F_B(z m)/m, where F_B = z - 2 sqrt z + 2 log(1 + sqrt z) is form B itself.

No number is fitted, ever.

**Derivation.** mu = dF/dz comes from sympy. The static spherical law is x mu(x^2, q) = y. q is a background set by the baryons and is not varied.

**Walls (automatic kill).** A genome is killed if it fails any of:
- W1: mu > 0 (no ghost).
- W2: mu + 2 z mu_z > 0 (elliptic).
- W3: |mu - 1| < 1e-6 at x = 1e8 for every q on the grid (Newton, G not rescaled). The grid is x in [1e-4, 1e4] (33 points) and q in [1, 1e10] (11 points).
- W4: mu must depend on q. A law of y alone is a single curve, excluded by MMR1 (origin f97f4708a3). W4 genomes are kept only as stepping stones, with a +0.5 penalty, and are never a click.

**Score.** The prediction is log10 R = log10(nu_L / nu_B), with no scaling.
- Per family: chi2/n with sigma^2 = sig^2 + 0.10^2; families weigh equally.
- Complexity: +0.01 per sympy op.
- ONE Lagrangian is scored on BOTH footings; the fitness is the worse footing.
- Sealed third: per family, seed 20261214. Null: R shuffled within each family, with a parallel population of the same size.

**Click.** On EACH footing, all of the following, with no wall:
- sealed < the family-mean bar;
- sealed < the law (R = 1);
- sealed < 0.8 x the null population's sealed score;
- every family's mean residual is within 2 sigma.

A click is a candidate for a frozen lane, not a result.

**Control.** run_config.json must show form_B == law on every target|footing. At freeze: equal to 4 decimals on all 12.

**Lean.** Any genome that beats the law on the sealed third of both footings gets `lean_obligations/<hash>.md`. That file lists the five Lean statements to prove: the field law is the action's derivative, no ghost, ellipticity, the Newton limit, and a failing twin. Proof monkeys (stage 3) or Qwen discharge them. Nothing in an obligation file is proved.

**Known limits, stated now.**
- R for the lens families (SLACS, KiDS) is a projected ratio. nu_L/nu_B is a local 3-D ratio (cf. SLX1: about a factor 2 between the two). The lens rows are graded under that approximation.
- WB-G2 has fewer than 3 rows, so it is never sealed.
- About 3 s per generation per target pair; slow by design (symbolic derivation per genome).

Termination line: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

## Departures (after the run a1 started, 2026-12-13)

- D1: the q health grid is now 161 points (it was 11). A genome with m(q) = 1/3 - 1/(q - 6) has a pole at q = 6, which every system crosses at r = r_ta/6^(1/3). It passed W1-W3 between the grid points and became G2's incumbent. On resume, incumbents are re-checked and dropped if they now hit a wall.
- D2: the Qwen timeout is now 900 s (it was 180). All 10 of a1's first calls timed out while v2 was sharing Ollama.
- D3 (a1 at generation about 570): W5 composite-constant wall.
  - Every constant must be ONE alphabet atom. A variable-free subtree with an operation is walled; G13a's incumbent had stacked atoms into 220 e^-q.
  - In the derived F, any number above 4 pi, or any rational with a denominator above 4, is walled.
  - Each constant atom adds +0.02 to the score.
  - On resume, incumbents that hit W5 are dropped. The G11a near-miss F_B(z(1+e^-q))/(1+e^-q) passes W5.
- D4: memory guard. a1's old process grew to 319 GB while finishing a generation after Ctrl-C, and swap filled the disk. Three limits now apply:
  - genomes above 40 nodes are walled (W6);
  - derived F above 400 sympy ops is walled (W6);
  - a watchdog exits the run when its resident memory passes 4 GB (logged to memory_kill.jsonl; at most 15 s of work lost).
- D4b: W5 now also covers pow. Every exponent must be one alphabet atom. The memory bomb was z^(3^(3^3)) in a G11a null genome, which passed the first W5 because W5 skipped exponents.
- D5 (from Neon's code audit 2026-12-13, each claim checked against the code and data first). Run a1 keeps the code it started with. New runs get these changes:
  - (a) `--phi` adds p = (V_b/c)^2, the baryon potential depth, as a second background invariant (grid 1e-13 to 1e-3). In the data, p orders HUD (log -8.1, R -0.39) < SPARC (-7.6, 0) < SLACS (-6.2, +0.27) < X-COP (-5.5, +0.22), where q does not. KiDS-G11a (-8.6, 0) and WB-G2 (-12.1, 0) break that order, and the record's STV1 failed a velocity (V^2) key in the stiffness lane. p is graded, not assumed.
  - (b) The Newton wall and health grid now run q to 1e20 (1 AU is about 1e16-1e20), so m(q) laws that fail in the Solar System are walled.
  - (c) W5 is checked on the genome tree only. sympy merging separate legal atoms (1/2 + q + 1/3) no longer walls a genome; variable-free operations are still walled.
  - (d) Qwen genomes evolve. A pure sympy genome is wrapped by add / mul / pow / modB instead of being discarded, and a leading `F(z,q) =` is stripped before parsing.
  - Not adopted: a 5-shuffle median null. The null population is evolved on one shuffle, so scoring it on others weakens the bar, which flatters the candidate. G11a's near-miss stands as a near-miss.
  - Not adopted: SLACS-Salpeter target and projected lens grader. These belong to QW11_MONKEY_REPIN and QW12_CURVATURE_A0.
  - Checked: form-B control equals the law on all 12 cells, with and without --phi.
- D6: --phi now uses p = log10(c^2/|Phi_b|) = -2 log10(V_b/c), which is about 5.5 to 12 in the data, grid 2 to 16. With raw (V_b/c)^2 of about 1e-8 to 1e-5, every function of p was numerically a constant: a3's incumbents scored exactly the law, and m = 1/2 - p dodged W4. The 12-generation run a3 is superseded; a new run starts fresh.
- D7 applies to new runs and restarts. a1 and a4 keep their code until restarted.
  - Stacked powers are walled: pow of pow or of sqrt. a4 built exponents such as z^(9/64) and p^(1/72) that way.
  - The q health grid now starts at 1e-3. KiDS-G11a rows reach q = 0.05 (r beyond r_ta), which the grid from 1 never checked.
- D8: a Lagrangian whose derivation takes more than 10 s is walled (W7). a1 hung 28 minutes on one and could not save on Ctrl-C.

## D9 (2026-12-14, frozen before any real run): X-COP radial-profile rows, `--rows xcop`
- **Why.** REDTEAM_MASS1 (origin 79a8a20cf0) left X-COP as the one deficit that the data teams' assumptions do not absorb: +0.22 / +0.18 dex at R500. HIST_ENV1 (origin 2553dc2dc2) found no history or environment signal.
- **Rows.** `build_xcop_profiles.py`: 12 clusters x 10 log-spaced radii in [0.1, 1] R500 (70 rows after the files present).
  - R = M_hydro(M_FORW) / (nu(y) M_b), with M_b = M_gas + M_star (measured).
  - q uses MMR1's r_ta rule.
  - p (`--phi`) = depth -2 log10(V_b/c), or with `--pvar comp`, log10(M_gas/M_star)(<r) (SPARC rows get comp = 3, gas-free-of-stars proxy: a flagged constant).
  - SPARC (MMR1 rows) is kept as the guard family.
- **Target.** One target, XCOP-P = SPARC + XCOP-P. Fitness is the worse footing, as before.
- **Sealing.** By whole cluster, a third of the clusters (4 of 12). SPARC is sealed by row as before. Points from one cluster are never split across halves.
- **Click rule.** Unchanged: on each footing, sealed < family-mean bar, < law, < 0.8 x null-pop sealed, every family |z| <= 2. A click then gets the 200-reseal test of QW12_CA0_LITE before any word.
- **Control (smoke, 2 generations).** The form-B seed reproduces the law on both footings: 10.4554 / 8.9940.
- Walls W1-W7 and D1-D8 unchanged. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

## D10 (2026-12-14): SPARC gets its real gas-to-stars ratio under `--pvar comp`
- **Why.** X2_CLICK_TEST found that run x2's click works for SPARC only near p = 3, the flagged constant D9 gave every SPARC row. At p = 2 or 4 the SPARC family z runs from -17 to +13. The monkeys had tuned to the placeholder.
- **Change.** Each SPARC row now gets p = log10(1.33 M_HI / (0.5 L[3.6])) from SPARC_Lelli2016c.mrt (galaxy totals; range -1.80..1.24, median -0.10).
- **Runs.** Run x2 (D9) is retired. A comp run must restart under a new run name.

## D11 (2026-12-15, frozen before run x5): v4 search, from DeepSeek's suggestions S1-S3 as corrected
- **Why.** x4's best (gen 2429, 105 ops) beats the law about 6x on held-out clusters but fails the click: SPARC alt z -3.15, canonical above the bar. X4_INCUMBENT_TEST: 4/200 reseals, FAILS. The search score (chi^2) did not contain the terms that fail.
- **S1 `--fit click`.** On each footing, on the SEARCH half only:
  - score = chi^2 / family-mean bar + max(0, max family |z| - 1.5)^2;
  - fitness = the worse footing + 0.01 x n_ops.
  - The sealed half is never seen; the click rule and the reseal test are unchanged.
- **S2 `--max-ops N` (wall W8).** A genome above N sympy ops is dead. x5 uses N = 35.
- **S3 (Qwen).**
  - The prompt carries the current incumbent (if under 300 characters) and its failing family z's, asks for one small edit under 30 ops, and adds the ghost/ellipticity self-check and ASCII-only rules.
  - The parser keeps the first line and maps the characters · and × to *, and − and – to -.
  - Format only: no token outside the existing alphabet is admitted.
- **Not adopted.** S6 (x1 and x4 were different variables, not copies). S7 (no per-row satellite quiescence exists for SPARC or X-COP).
- **Smoke.** The form-B control reproduces the law, 10.4554 / 8.9940. The score falls over 3 generations.
- **Run.** x5 = `--rows xcop --phi --pvar comp --fit click --max-ops 35`. x4 is retired once x5 runs.

## D12 (2026-12-15, frozen before runs x7, x8, x9; from the DeepSeek max-ops diagnosis, authorised by Carl's decision): W8 cap raised; x9 warm-starts from x4's saved population
- **Why.** Re-scoring the three incumbents with the engine's own functions on their own state and split (read-only): the D11 click fitness is 246.07 for x5's incumbent (search-half zmax 17.0 / 17.1) and 227.64 for x6's (15.0 / 16.5), but **about 2-3 for x4's champion** (95-105 ops; search-half zmax 1.76 / 2.48). The D11 objective already contains a near-click genome. In x4's entire 6,445-generation run the best genome with <= 35 ops ever found had click fitness 405.7 (gen 54); the first genome with family zmax < 10 had 43 ops; the zmax 2.4-5 region sits at 67-105 ops. The W8 cap of 35 is what fences x5 and x6 out of the basin.
- **Change.** W8 cap (D11 S2) is raised for the new runs: `--max-ops 200` (a genome above 200 sympy ops is dead). Everything else is unchanged: the D11 click fitness, the walls W1-W8, the split and seed, the click rule, the reseal test.
- **Warm start (x9).** A new run may start from another run's saved population: x9 copies `action_runs/x4/state.pkl` (gen 6,445; the 60-member population including the gen-2429 champion) into `action_runs/x9/state.pkl` before launch. Same data, same split (seed 20261214), same target XCOP-P. At copy time the incumbent score stored in the copied state is recomputed under the D11 click fitness (x4's stored 2.66 was a chi score) so that the resume's improvement test compares like with like.
- **Runs.**
  - x7 = `--rows xcop --phi --pvar comp --fit click --max-ops 200` (fresh; same seed);
  - x8 = `--rows xcop --phi --pvar depth --fit click --max-ops 200` (fresh; same seed);
  - x9 = `--rows xcop --phi --pvar comp --fit click --max-ops 200`, resumed from the copied x4 state.
  - x5 and x6 continue (not retired by this D).
- **Smoke.** x9 on resume must print the resume generation (6,445) and its first generation must pass the launch check (process alive, log line written).

## D13 (2026-12-16): derive() trailing-alarm race fix (no rule change)
- **Why.** Run x7 (pid 80300) died at 10:55 EST after ~19 h with an uncaught SlowGenome raised inside the `finally` of `derive()`: the 10 s SIGALRM was delivered at the boundary just after the derivative result existed (traceback in `action_runs/x7.log`); state saved at gen 3,948.
- **Change.** In `derive()`'s finally: wrap `signal.alarm(0); signal.signal(SIGALRM, old)` in `try/except SlowGenome` and retry the same line once. Nothing else changed (walls, fitness, click rule, split untouched). Running processes keep the old code until they restart; resumed and new runs get this.
- **Checks.** derive leaf/add unchanged (n_ops 1 / 5; wall W4); a _derive patched to sleep 10.4 s returns W7 (SlowGenome caught); a fake signal object raising SlowGenome on the finally call returns the result (3 calls).
- **Runs.** x7 restarted 10:57 from state gen 3,948 (pid 95324), log `resuming x7 at generation 3948`.
