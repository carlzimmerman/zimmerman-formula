# WBM18: the sum that needs no orbit shapes (tools only, no reading)

The sum, its tables, its fit and its tests on made-up skies. **No real pair was read with it here.** Tests showed that its error (0.3 to 0.6 of the law's boost a set) comes mostly from hidden companions it has to guess. WBM20 (`../WBM20_companion_census/`) counts companions instead, uses this sum, and holds the frozen rules, the reading and the second program. `DRAFT_RULES_never_frozen.md` and `second_program/DRAFT_BRIEF_never_used.md` are the plan before that.

- `wbm18_theorem_*`: the sum is right for any orbit shapes, both laws. `wbm18_lib.py`, `wbm18_tables.py`, `wbm18_fit.py`: orbits, comparison tables, fit. `known_all.out`: made-up skies with known answers.
- One fault found on the way: the smoother of the fast pairs' share ran away in one of 24 tables (solved, slow, alt); mended in `wbm18_fit.py`, table redone. `known_all.out` was made before that: its rows "solved alt" (law skies, slow kick) carry it.

Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED; canonical and alt are never pooled.
