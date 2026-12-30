# qwen_4_new_push — open-door survey and error audit (30 December 2026)

Written by the qwen4 session on Carl's request of 30 December 2026. **Single thread, no subagents.**
Reads anywhere in the repository; **writes only inside this folder.** Nothing here is adopted,
nothing is deposited, no gate word moves. kappa = 1/2, 5.41 and L* stay FITTED; the two footings
(canonical / alt) are never pooled.

## The ask

To look for anything that went wrong since 2 December 2026, and for open doors to finish the theory in a
new way: by synthesis, by geometric closure, or by reframing existing mathematics from any field. To
record every finding, to write the Python scripts needed to test each one, and to identify the open
doors now so that they can be run later.

## What is in this folder

| file | what it is |
|---|---|
| `00_STATE_OF_THE_THEORY.md` | Where the program actually stands on 30 December, grounded in the record. The honest baseline before any "open door." |
| `01_OPEN_DOORS.md` | **The core deliverable.** Every open / undecided / never-run door in the record, each with its status, what would close it, its cost, and the file that says so. |
| `02_WENT_WRONG_SINCE_DEC2.md` | The error audit: what went wrong between 2 and 30 December — the retraction storm, the 30 December framework audit, the words-vs-rules census, the grading inconsistencies. |
| `03_NOVEL_DIRECTIONS.md` | Synthesis / geometric-closure / reframing hypotheses. Each is labelled a **hypothesis with a kill condition**, never a result. Grounded in what the record has and has not closed. |
| `04_DEEPER_DOORS.md` | The deeper sweep: doors the first pass under-covered — kappa_1000's 16 FREE routes, galaxy_spin_1000's 513 "now" ideas, the DR4 distance profile (no power), the staged astra_63 audit (a pointer, uncommitted), and the **FINAL3 probe run** (a concrete result). |
| `05_SYNTHESIS_DEEP.md` | The ultrathink synthesis: kappa, the share and the push's locality are three faces of **one** free normalisation; making locality structural (a bundle) might fix all three. Hypothesis H6 with kill conditions K1–K5 pre-registered. |
| `scripts/` | Ready-to-run probe scripts for the doors that are testable now, plus `probe_final3_output.txt` (the FINAL3 probe run of 30 December). Run them later; none is run as part of writing this survey. |

## The one-paragraph honest answer

The program is not stuck because of a missing calculation. It is stuck because **three numbers are
fitted, not derived** (kappa = 1/2, the cold share 5.41, the screening length L*), and because the
**calm-charge form breaks in three places** that no set of rules on record has yet repaired
(small satellites, the Milky Way's disc, galaxies inside clusters). kappa_1000 closed 1,000 routes
to kappa and 1,052 earlier attempts; the derivation spine has 28 of 35 rows proved and 3 open;
CLO1 and EVP1 both say no complete theory is on record. The genuinely open doors are listed in
`01_OPEN_DOORS.md`. The "finish it by synthesis / geometry / reframing" directions are in
`03_NOVEL_DIRECTIONS.md`, and they are hypotheses with kill conditions, not results — the record
has closed a great many of the obvious ones, and this survey says which.

## How to use the scripts

Each script in `scripts/` prints `PASS`/`FAIL` per check with the measured value and the threshold
separate, and ends with a one-line verdict. They are probes for the doors in `01_OPEN_DOORS.md`;
the door each one tests is named in the script's docstring. Run from the repository root:

```bash
python3 -B qwen_4_new_push/scripts/<name>.py
```

They read committed files only; none writes outside this folder and none touches the network.
