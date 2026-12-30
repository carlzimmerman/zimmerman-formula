# hy_41_flash_push — findings and open doors, 30 December 2026

Single-thread audit of 7,359 commits since 2 December 2026, now extended with Lean certification
and wave-1 subagent door swings. Everything read across the repo; **all writes are inside this
folder only**. No gate word moved, nothing adopted,
κ = ½, 5.41 and L\* FITTED; footings canonical / alt never pooled.

## Lean-certified first-principles chain (new, 30 Dec)

**[FIRST_PRINCIPLES.md](FIRST_PRINCIPLES.md)** — four named first principles (P1 cubic free
energy, P2 threshold, P3 horizon-length principle, P4 spherical edge bookkeeping, plus P5
Morse-saddle separation) and **20 Lean-certified theorems**, zero `sorry`, standard axioms
only, 5/5 premise-relevance mutations rejected. Proves the exact galaxy law, BTFR with
correction, the free-boundary shell `(1−D0)/D0 = 12.495277 M_b`, `r_e ∝ √M_b`, `κ = 1/2`
from a length principle, the SdS no-go showing P3 is a new law, and halo-leaf conservation.

```sh
python3 -B hy_41_flash_push/lean/build.py mutate
python3 -B hy_41_flash_push/verify_chain.py
```

Also in this folder: **[ROUTE_CENSUS.md](ROUTE_CENSUS.md)** (full-repo check that all 12 doors
are untried as executed routes; Caffarelli/JKO/Monge–Ampère were only *named* in H051/SYN7)
and `waves/` (wave-1 subagent results, arriving).

## Read these first

1. **[OPEN_DOORS.md](OPEN_DOORS.md)** — 12 ranked open doors (synthesis, geometric closure,
   reframing), each with why it is open, a test recipe, a pre-registered kill line, and a
   script. Plus the explicit "do not reopen" list.
2. **[FINDINGS_WHERE_WE_WENT_WRONG.md](FINDINGS_WHERE_WE_WENT_WRONG.md)** — ten structural
   root causes and a dated error ledger from 2 to 30 December, with file:line and commits.
3. **[NEW_RESULTS.md](NEW_RESULTS.md)** — eight fresh quantitative results computed from the
   record's own data and caches (all reproducible in seconds).
4. **[DOOR_REGISTER.json](DOOR_REGISTER.json)** — machine-readable ledger of all 12 doors.

## Top line

The programme is stuck for a *structural* reason, not for lack of runs: the action's
`W(|P|)` was chosen to reproduce the law (`FTC2 §3`), so "deriving the law from the action"
is circular; and one push shared by all calm charge is mathematically incompatible with
both small satellites (`s ≥ 0.2`) and merged equal halos (`s < 0.83`) (`CLO1 §2`). Four
versions of a local joining rule, 18 rule sets, and 58 outside equations could not cross
that gap. What is missing is a **geometric/topological selection principle** — a free
boundary, a level-set/Reeb invariant, or a variational inequality — not a fifth threshold.

Two new results point the way:
- **The static halo edge is an obstacle free boundary** whose exact shell mass is
  `(1−D0)/D0 = 12.4878 M_b` and whose radii reproduce FTC2's recorded 48/44 and 155/141 kpc
  to 2–3% (`door02_obstacle_edge.py`). That gives a sharp, neighbour-independent lensing-ring
  falsifier (D03/D11).
- **EVP1's real bottleneck is p7 vs p6 (far light vs our lone galaxies' light)**, min worst
  ratio 1.547 canonical / 1.486 alt, far tighter than p7 vs any gas-rich dwarf row
  (≤ 1.221). That reframes the failed G11a campaign as a missing *environmental pair term*
  in the lens response (D05), and reproduces the 30 Dec audit's two saved parameter sets
  exactly (9.6517 / 9.4958 canonical; 8.8233 / 8.5111 alt).
- **HFA1 + even clock (D04)** is the highest-leverage untried synthesis: HFA1's own page
  says its candidate has no cure for the energy-maximum instability and superluminal ripple,
  while the even clock is exactly the cure on the action on record.

## Run the prepared scripts

```sh
python3 -B hy_41_flash_push/scripts/run_all_smoke.py
```

9/9 smoke checks passed on 30 Dec (~8.7 s total); outputs in `hy_41_flash_push/runs/`.
Each script's `--smoke` mode is a setup / known-answer check, **not** a physical verdict.
Full tests are left for later as requested.

| script | doors | smoke result |
|---|---|---|
| `door01_membership_reeb.py` | D01, D02 | merger / satellite / visitor separated by one local saddle criterion |
| `door02_obstacle_edge.py` | D03, D11 | r_edge = 50.09/45.57 kpc (1e10), 158.41/144.10 kpc (1e11); shell 12.4878 M_b |
| `door03_hfa1_even_clock.py` | D04 | exact HFA1 algebra, curvature signs, ripple speed², derivative-term ratio |
| `door04_evp1_frontier.py` | D05, D06 | p7↔p6 frontier; audit's two saved sets reproduced exactly |
| `door05_quadrature_disc.py` | D07 | lenticular half-thickness h\* = 2.819 kpc ≈ R_d |
| `door06_jko_relaxation.py` | D08 | mass conserved to 1.3e−16; residual decreases |
| `door07_kinetic_numbers.py` | D09 | w_b²/v_law² = 8.392/7.634 at group threshold; K dimensional no-go |
| `door08_dwarf_supply.py` | D10 | compactness, Σ, t_dyn fail all 3 dwarf ranges; V/M_b/s fit (overfit risk) |
| `door09_fixed_ml_control.py` | D12 | G0/P1 reproduced; low-SB half carries the slope |

`_raw_commits_since_dec2.txt` holds all 7,359 commit lines for further census work.
