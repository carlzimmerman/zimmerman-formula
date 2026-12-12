# 03 — Monkey revival: brute-force generate-and-test, aimed at today's open questions (2026-12-12)

Carl's decision (2026-12-12): revive the August generate-and-test loop (`qwen_38_experiment/`), run by you locally.
Adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## 0. What carries over, what changes
- KEEP the old machinery and its rules: `qwen_38_experiment/PROTOCOL.md` (plan, pre-register, one script, grade,
  ledger), `REGISTRY_FDR.md` (trial count and chance baseline BEFORE any search), blind referee, NEAR-MISS refine once,
  `REFUTATION_DUTY.md`. Engines (in the clone): `mm_search.py`, `bridge_scan.py`, the SR stream, `idea_seed.py`, `qwenlib.py`.
- LESSON of August (`FINDINGS_HARVEST_2026-08-16.md`): 95 cycles, all killed; the 4 survivors died on audit
  (premise-dead, null by construction, no discriminating power, definition shopping). The engines worked; the targets
  were numerology. So: NO pure-number targets this time (no constants matching, no CKM, no sqrt(kappa)).
- The whole August lab is CLONED to `qwen_4_push/QW_MONKEY_LAB/` (363 tracked files, paths repointed; the old ledger kept
  as history). Run it from there (`bash qwen_4_push/QW_MONKEY_LAB/autoloop.sh`, `WORKER_MODEL=qwen4:latest`, Ollama, keep num_ctx 16-32k).
  Write new run outputs under `qwen_4_push/AGENTS_2026_12_12/QW_MONKEY/`. Never edit `qwen_38_experiment/`.

## 1. The one rule that matters (from the Monkeys/Hamlet essay, DOI 10.5281/zenodo.21936586)
"The fit that ends the search is never evidence." A winner counts only if it passes a test FROZEN BEFORE it was found,
on data the search NEVER saw. Every target below has a search half and a sealed hold-out half; split by a fixed seed
written into the registry before the first trial. Report hits against the chance baseline with the trial count.

## 2. Targets (rank order)

### M0. THE CLICK ENGINE: brute-force COMBINATIONS of ideas (new; August only tested ideas one at a time)
Every lane so far tested ONE mechanism and killed it. Nobody has crossed them. The bet: a breakthrough is two or three
half-right pieces that only work together.
1. Build the deck: `QW_MONKEY/DECK.md`, one card per idea, ~60-120 cards, from every folder (instructions_from_claude,
   instructions_from_astra, neon_suggestions, glm_suggestions, deepseek_push, the record's failed lanes and NO-GOs).
   Each card: name, one-line mechanism, what it fixes, what killed it (the exact failing test and number), lane id.
   Dead ideas STAY in the deck: a killed piece may be the missing half of another.
   Must-have cards: formation-set cold participation (RCM1), phantom pooling (GLM), QCD vacuum dark energy (a0 source),
   held clock in wells (STV1), Rule 6 outward cold charge, DBI saturated cold sector, locked/free-fall clock switch,
   U-shape (FXG13 A3, passes G13a, breaks X-COP), retained fraction 0.05 (KHL1), stiffness lanes (each), slip
   c/r^2 (TPS1/SLP1), the IMF reading (Salpeter passes SLACS).
2. Cross: each cycle draws 2 or 3 cards (enumerate all pairs first, then random triples; log the draw, never repeat).
   Qwen 4 writes ONE combined mechanism: how piece A removes the failure that killed piece B, in at most 10 lines,
   with the equation change.
3. Cheap kill filter (seconds, scripted, frozen before the first draw): (a) SPARC isolated galaxies unchanged;
   (b) right SIGN in massive centres (more mass, not less); (c) no ghost or gradient blow-up at small scales;
   (d) no new free constant per system family; (e) both footings. Fail any -> killed, logged with the reason.
4. Survivors go to the referee, then to a FROZEN test on the M1 sealed hold-out. Only then a word.
5. Run it unattended overnight through `autoloop.sh`; the ledger keeps every draw, so the search is countable
   (report survivors against the number of draws).

### M1. One curve for the missing mass in massive centres (feeds E1)
Search for a single formula R = f(variables) for the ratio (needed mass / law-on-baryons mass).
- Search set: MMR1's per-system rows (SLACS Chabrier and Salpeter as SEPARATE targets, X-COP, cluster inner band, KiDS
  bins), both footings separately. Control: SPARC isolated galaxies, where R must stay 1 within their errors.
- Variables allowed: baryon mass, surface density, velocity, radius over turnaround radius (MMR1's four; none worked
  alone), PLUS formation-history variables: formation or collapse redshift, the well depth averaged over the phantom era
  (w_DE < -1, z > 0.630542, QW5_QCD_DE_JOIN curve), concentration, age of the stellar population.
- Pre-register: expression grammar, depth cap, trial count, null = shuffled-target and permuted-variable runs.
- Hold-out: one third of systems per family, sealed by seed. A hit must also leave SPARC at R = 1.

### M2. Phantom pooling rule shapes (feeds E1 step 2; only after E1's health check passes)
Enumerate pooling laws Delta_rho(well-depth history) from a small grammar (powers, exp, integral over the phantom era).
Grade each on the M1 hold-out. Any rule that needs a different constant per family is dead.

### M3. Candidate inequalities for E2 step 2 (the uniform bound on growing balls)
Generate candidate a-priori bounds for the renormalised form B minimiser on B_R (norm, weight, power) and test them
NUMERICALLY on radial and non-radial form B solutions for R = 2..64 (`SOB1` box solvers). Survivors (bound flat in R)
go to Lean as targets; numbers are never the proof.

### M4. The z = 3 gap of the QCD dark-energy join
QW5_QCD_DE_JOIN: PARTIAL, a0 at z = 3 is 18.9% low. Search the paper's own parameter box (68%) for backgrounds that
pass S1 to S2c on both footings; report the passing volume fraction, not one best point.

## 3. Words
CONFIRMED only for a hit that passes its sealed hold-out, beats the null at the registered trial count, and survives one
refutation duty. Everything else is CANDIDATE, NULL or REFUTED. Expect mostly kills; a kill is a result.
Never quote personal names, home paths or chat words in files. Data on disk only, no network.
