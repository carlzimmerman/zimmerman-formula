# Brief for the blind repeat of SYN23

Question: how fast does the Milky Way's disc drift against its far halo stars today, because of the Magellanic Clouds, if each galaxy carries form B's halo of cold dark energy?
Rules: `../../FROZEN_CRITERIA_SYN23.md` (read all of it). Do NOT read anything else in `SYN23_drift_with_halo/` (no program, no log, no result), nor any commit message that mentions a SYN23 result. The lead's numbers are not told to you.

Write your own program with a method of your own (for example a particle mesh with nested grids, or a tree; the lead uses multipoles about each galaxy). Do both readings:
- **S:** halos of tracers that can bend and be stripped, settled at the start.
- **H:** each halo one stiff ball. (Mind the path: equal and opposite forces between two extended balls.)

Canonical footing first and completely; alt after that. Rows: main, and as many side versions of the frozen list as time allows, the ones you find most dangerous first.

Inputs you may take from the record: the adopted halo masses inside each radius from the functions `halo` and `profile_E(..., "k3")` in `closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/xj1_lens3.py` (used as in `closure_2026_12_22/FHS1_far_halo_star_speeds/fhs1_field.py`); check them by hand against the rule: the law's halo g^2/(a0+g) = g_N inside R_3, the reference shape outside. Ordinary matter and today's place and speed of the Clouds: `closure_2026_11_12/RFX1_lmc_reflex_momentum_bound/`. The measurement (stars, fit) is described in the rules and in `../../SYN22_moving/RESULT.md`; `../../SYN22_moving/repeat/` holds an earlier blind repeat whose star and fit code you may reuse.

Report: the drift (whole velocity and line of sight), by bins of distance, direction, z against 32 +- 4 and against the nearest other average, your word per reading and footing by the frozen rule, your checks (galaxy alone stays still, momentum, fewer tracers), and an attack: what in the frozen set-up would most easily turn the word round? Say plainly where the set-up is unphysical or favours the theory.

House rules: cold dark energy, never "cold dark matter", never a particle (your tracers follow a field component). Footings never pooled. No home paths, user names or e-mail addresses in any file. The computer is shared and very busy: at most 3 processes, one thread each. Do not commit or push. Write into `repeat/` only: `REPEAT.md` (short, plain), programs `rp_*`, small outputs. Large files go to a scratch folder outside the repository.
