# KTN1 working brief for all ten agents

Read `FROZEN_CRITERIA.md` in this folder first. It rules; this page only says how to work. Paths are relative to the repository root.

## The theory in short

Form B: g^2/(a0 + g) = g_N (g_N from ordinary matter), a0 = kappa c sqrt(G rho). Canonical footing: rho = rho_DE, a0 = 9.3603e-11 m/s^2. Alt footing: rho = rho_crit today, a0 = 1.1312e-10. Never pooled. kappa = 1/2 is FITTED; measured 0.456 +- 0.053 / 0.377 +- 0.044 (LCK3).
Action: Einstein with Lambda, a clock field, a polarization P on its slices with W(p) = p^2/(2K) + p^3/(3 K a0) + ..., K = 4 pi G, a dust term (mu_K^2/2K)(Q - 1)^2, a stiffness length L*.

## Where to look

- Adopted form: `closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md`
- Equations of the action: `closure_2026_11_06/QX17B_adm_lean_solutions/RESULT.md`, `closure_2026_11_07/QX17D_blend_field_equations/RESULT.md`
- Why the action alone gives no number: `closure_2026_12_22/VAC1_energy_of_empty_space/` (FRE, IND, GAP, SBV, HOT and REVIEW_A to REVIEW_D), `closure_2026_12_05/KDL1_kappa_first_principles_long_form/FINAL_SYNTHESIS.md`, `closure_2026_12_18/KR21_kappa_redteam_closure/KR21_REDTEAM_CLOSURE.md`
- The nearest near-misses: `closure_2026_12_22/MGE1_medium_at_the_edge/`, `closure_2026_12_22/FDE1_pressure_must_be_fed/`, `closure_2026_12_22/PGL1_planck_grain_lattice/`, `closure_2026_12_21/HCM1*`, `closure_2026_12_21/HBI1*`
- All attempts: `campaign_fresh_gravity/CFG894_kappa_campaign_ledger/kappa_attempts_register.csv` (grep it before believing an idea is new) and `KAPPA_CAMPAIGN_RULES.md` beside it
- What carries the halos: `closure_2026_12_22/CLR1_closing_rule/FROZEN_CRITERIA.md`, `OPR5*` to `OPR9*`, `CLF1*` to `CLF6*`, `WGH1*`, `OFC1*` in `closure_2026_12_22/`, and the overview `closure_2026_12_21/NWT_new_ways_to_a_theory/SYNTHESIS.md`

Read each RESULT.md from its first line; most answer in the first paragraph. Corrections at the end of a page rule over the text above them.

## Honesty

The wanted answer is 1/2, so be hardest on yourself when you get near it. A clean NO SELECTION or MISS is a full result. Never put the answer in under another name, never pick a factor because it lands, never drop a value you tried. Count and list every value. If your route turns out to be an old register row, say so on your board and take the nearest piece that is still open; keep the first plan on the page.

## Working rules

- Write only in `closure_2026_12_22/KTN1_ten_agents/<NAME>/` and `closure_2026_12_22/KTN1_ten_agents/board/<NAME>.md`. Change no other file in the repository.
- **Do not run git add, commit, push, stash, checkout or fetch.** The lead commits. Reading with `git log` or `git show` is fine, sparingly.
- **The computer is badly overloaded (load above 200 on 16 cores), and other sessions' work must not be hurt.** Before any Python or Lean, look at `uptime`: above 60, go on with reading and paper work, look again later. Then `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice -n 19 python3 -B x.py`, one process at a time, about a minute at most. No simulations, no large grids. Never search the whole repository; name folders. Never stop a process you did not start.
- Lean: from `fable_independent_2026/lean_2026` run `nice -n 19 lake env lean -j1 <file>`; never `lake build` or `lake update`. One compile at a time for all ten: `mkdir closure_2026_12_22/KTN1_ten_agents/board/.lean_lock` takes the lock, `rmdir` gives it back, also when the compile fails. No `sorry`; print the axioms. `ContDiff` with a top exponent means analytic in this Mathlib; smooth is the infinity symbol.
- Every program has a control that must fail (exit 1), written to its own output file.
- Web look-ups are allowed for physics papers. Put no names, mail addresses or project details in a query. Quote no paper at length.
- No home paths, no personal names, no chat words in any file. Plain words, short sentences, no em dashes. Say "Carl's", never "owner". It is a cold dark energy component, never a particle.

## Pages

- `board/<NAME>.md`: PLAN first (premises, near rows, what would refute it, before any number), dated lines after it, FOR <OTHER NAME> notes, at the end `READY FOR REVIEW: <word canonical> / <word alt>`.
- `<NAME>/RESULT.md`: at most about 90 lines. Line 1: the word per footing and one sentence. Then premises, what follows, numbers with units checked in SI, every value tried, the walls of section 4 one by one, one further prediction if there is a number, what is not shown, nearest register rows.
- Final message to the lead: at most 15 lines. Word per footing, the one reason, the weakest step, files.

## Change of the load rule, 20:45 (replaces "above 60, look again later")

The load comes from other sessions and may stay high for hours. Do not wait for it to fall. Instead there is one queue for all ten:

- Python: one program at a time in the whole lane. In one shell call, from the repository root: `L=$PWD/closure_2026_12_22/KTN1_ten_agents/board/.py_lock; until mkdir "$L" 2>/dev/null; do sleep 15; done; trap 'rmdir "$L"' EXIT;` then the program with one thread and `nice -n 19`, small enough for about a minute on a free computer.
- Lean: the same with `board/.lean_lock`, `lean -j1`, `nice -n 19`.
- The trap gives the lock back, also on failure. Never remove a lock you did not take; tell the lead if one is older than 30 minutes.
- The shell itself is slow (a plain command can take a minute). Put several small steps in one call, run it in the background if it may wait, and use the file tools for reading and writing pages.
- Everything else stands: no simulations, no large grids, no search of the whole repository.
