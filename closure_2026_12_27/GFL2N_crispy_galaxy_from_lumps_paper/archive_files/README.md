# Archive to "Crispy Lumps, Calm Charge: a Lone Galaxy Grown out of Lumps Settles on the Law of Galaxies, in the Slow Limit"

**`python3 -B check.py`** compares every file with its checksum and works tables 1 to 3 of the paper out again from the stored readings (Python 3 and numpy; a few seconds).

| folder | what it is |
|---|---|
| `closure_2026_12_24/GFL2_galaxy_from_lumps_again` | first program: rules fixed beforehand, programs, known answers, grade, departures, result |
| `closure_2026_12_24/GFL2B_blind_galaxy_from_lumps` | second program, written blind: plan, programs, known answers, grade, result |
| `closure_2026_12_27/GFL2C_why_the_softening_row_failed` | why the second program's softening row failed: rules, runner, grade, result |
| `closure_2026_12_27/GFL2N_crispy_galaxy_from_lumps_paper` | the paper's source, its check, and `gfl2n_readings.json`: cold mass inside eleven radii at each of the 21 readings of the last 1 Gyr, every run of the tables |
| its `lean/` | Lean 4 proofs that the words of tables 1 and 2 and GFL2C's word follow by the rules from the misses of the grade outputs |
| its `lean_formulas/` | Lean 4 proofs of the formulas in sections 1 and 2 of the paper |
| `closure_2026_12_24/LCC1_calm_charge_in_lean` | earlier Lean 4 proofs that the paper cites: what the action for matter at rest gives, and the one answer of the push |
| `closure_2026_12_24/GFL1_galaxy_from_lumps` | the first attempt, which could not be graded: rules, programs, outputs, result; its known answers (a) to (c) serve the first program too |
| `closure_2026_12_22/...` | older files that the first program loads |

`HISTORY.txt` lists the public commits that touch these folders. Commit names inside the pages are those of our local repository and differ from the public ones. The pages link to others that are not in here; those are in the public repository on GitHub, `zimmerman-formula`.

**The Lean files** need Lean v4.34.0-rc2 and Mathlib at commit 85e3a25e006c35636f0e53b0e9296caca2685bc0, already built, which are not in here: `python3 -I build.py <folder with the Lean packages>` in `lean/` and in `lean_formulas/`, `./build.sh <the same folder>` in LCC1. Each `build.out` is what our own build said. They prove mathematics and the arithmetic of the words, not the runs.

**Not in here:** the stored runs themselves (1.3 GB), and so the programs cannot repeat a grade from this archive alone. Running them anew needs an Apple computer with `mlx`, `numpy` and `scipy`, and up to about fourteen hours a run.

Information only; adopts nothing; changes no gate word. kappa = 1/2 and 5.41 are fitted. The two footings are never pooled. AI-assisted; not peer reviewed.
