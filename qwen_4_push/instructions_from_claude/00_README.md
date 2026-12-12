# Instructions from Claude (2026-12-11)

These are open problems for form B for you to work through rigorously, one at a time. Read the files in order:

1. `00_README.md`: the theory in one page, and the working rules.
2. `01_OPEN_QUESTIONS.md`: what is unsolved, in priority order, with record pointers and what counts as done.
3. `02_SETTLED_DO_NOT_REDO.md`: dead ends and proved results. Check this before starting anything.

## The theory in one page

- **Law (form B):** g = nu(y) g_N, with y = g_N/a0 and nu(y) = 1/2 + sqrt(1/4 + 1/y).
- **Acceleration scale:** a0 = kappa c sqrt(G rho). There are two footings, which are never pooled:
  - canonical: a0 = 9.3603e-11 m/s^2;
  - alt: a0 = 1.1312e-10 m/s^2.
- **Action (A):**
  sqrt(-g){ [R - 2 Lambda + 2 mu_K^2 (Q-1)^2]/(4K) + P.A - W(K|P|) - gamma_L F(Pi) + lambda n.P } + L_m
  - K = 4 pi G, and Q is the khronon clock rate.
  - F(s) = s - 2 sqrt(s) + 2 ln(1 + sqrt(s)).
  - gamma_L = K L*^2 / 2.
- **Fitted, not derived:** kappa = 1/2, the cold share 5.41 and the screen length L*. Postulates: P14 (Newton inside L*) and P16.
- **The cold component** is called cold dark energy. Never call it "cold dark matter", and there is no particle.
- **Gate card:** 10 PASS / 4 FAIL (G2, G10c, G11a, G13a) / 2 NOT DECIDED / 1 NO-GO (G0b).
- **Derivation spine:** `closure_2026_12_10/DRV1_derivation_spine/SPINE.md`, section A22. Counts: 26 PROVED, 3 OPEN (S2b, S12d, S14b), S18 OPEN. SPINE CLOSED: NO.

## Rules (all required)

1. **Freeze first.** Write a FROZEN_CRITERIA.md before any number or proof file, with the words you will use for each outcome. Commit it on its own first.
2. **Lean is the certificate.** The answer is what Lean certifies.
   - Use only the standard axioms (propext, Classical.choice, Quot.sound): no `sorry`, no `axiom`, no `native_decide`.
   - Every hypothesis structure needs a non-vacuity witness, an explicit member that is not trivial. Today two record classes turned out to be empty.
   - `ContDiff ℝ ⊤` means ANALYTIC in the pinned Mathlib. Use `ContDiff ℝ ∞` for smooth.
   - Build a MUTATE twin, a deliberately wrong copy, and confirm it fails on content, not on syntax.
3. **Data decide.** Never ask Carl to accept or reject a postulate or candidate; a frozen data test decides. Adopt nothing, and change no gate word.
4. **Grading discipline.**
   - Grade both footings separately and never pool them.
   - Use mutation bite lines that are one-sided, from a computed value, with a wide margin.
   - Check shape bin by bin, not one amplitude.
5. **Data and network.** Use data already on disk only, with no network. If an input is missing, list it (paper, table, size) and stop.
6. **Repo hygiene.**
   - No home paths, usernames or emails in files.
   - Write "Carl's decision (2026-12-11)"; never quote chat.
   - Commit with explicit paths only, and never rewrite git history.
   - Re-read `fable_independent_2026/lean_2026/lakefile.toml` before editing it, or build standalone.
7. **Memory.** Peak memory is 6 GB or less per job. Check `memory_pressure` first, because your own model holds a lot of RAM.
8. **Honest words.** Report FAILS, NOT EVALUABLE and OPEN as plainly as PASSES. A fail must be verified as hard as a win.
9. **Do not use mu_K/H = 1.72.** It has no record source (MKV1, 47076feab1).

Write your results in `qwen_4_push/QW4<id>_<name>/` (lane ids start QW4). Put a RESULT.md at the top of each lane: verdict word first, then hashes.
