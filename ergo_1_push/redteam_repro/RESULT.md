# ERGO1 red-team reproduction — RESULT

Baseline: commit `e73f8b897f8f2521d1d01e242e537a81e0e18fc7` ("ERGO1: conditional
first-principles gravity certificate in Lean", 2026-12-30 14:47:42 -0500). All work in
`ergo_1_push/redteam_repro/`; nothing committed; no other lane's results read.

**Verdict: reproduced.** All machine checks pass from a clean run, every number in the docs
recomputes, and the only concrete defect is one last-digit float artifact. The docs carry four
soft overstatements and one undeclared reproduction dependency.

## 1. Reproduction

```
cd <repo>
python3 -B ergo_1_push/run_all.py
```

Exit 0, 3m02s, final line `ERGO1 RUN ALL: PASS`.

| step | exit | result |
|---|---:|---|
| `verify.py` | 0 | 15/15 PASS |
| `verify.py --mutate` | 1 | 14/15, only N3 fails (`b=1.2`, residual 0.04757) |
| `lean/build.py` | 0 | MAIN exit 0, 33/33 captured, 0 bad axioms, 0 forbidden tokens; MUTATE exit 1, 8 errors |
| `audit_premises.py` | 0 | PASS, 22 nodes (12 derived, 2 nonvacuity), acyclic |

Outputs copied to `redteam_repro/orig_run/` (commit) and `redteam_repro/rerun/` (fresh).
`diff -rq` reports 15/17 files byte-identical; the two JSONs differ only in the ephemeral
`temporary_build_dir` string. `ergo_1_push/run/` was restored byte-identical to the commit
after the run (verified by `diff -rq`).

Independent re-parse of `rerun/lean_main.out`: 33 captures, all exactly
`[propext, Classical.choice, Quot.sound]`, no duplicates, no `sorryAx`, no `error:`.
Source declares **34** theorems; the 34th, `calmRoot_zero`, is deliberately not audited.
`lean_build.json` sha256s match the committed `.lean` files.

Commit scope: `git show --name-status e73f8b897f` → 27 × `A`, 0 paths outside `ergo_1_push/`,
and the parent has no `ergo_1_push/`. The claim holds.

## 2. Discrepancies found

**D1 — one wrong digit (FALSIFIERS.md:23, y=10 form B).**
Doc: `11.916079783099615`. Exact: `11.9160797830996160426`, i.e. correctly rounded to the
printed precision `11.916079783099616`. Off by 1.0e-15 (rel. 8.7e-17); it is the float64 value
from `verify.py` N5, not the exact value. The other three rows (0.01, 0.1, 1) and the whole
a0-line column are correct.

**D2 — "Lean certifies (12)–(14)" overstates (FIRST_PRINCIPLES.md:147-148; FALSIFIERS.md:53-54).**
`edge_pulls` certifies (12). (14) comes from `edge_shell_ratio` + `shell_baryon_ratio`, which
assumes the mass-pull relations `Mb = re^2 gN/G`, `Ms = re^2 gc/G` as hypotheses. (13),
`r_e^2 = G M_b/a0*(1-D0)/D0^2`, is **not stated or proved** by any theorem in the file; it is
one rearrangement outside Lean. "the mass and radius are the Lean-certified parts" repeats this.

**D3 — "mutual independence" of P1–P4 is not proved (FIRST_PRINCIPLES.md:182).**
What is proved: P4 ⟺ `kappa=1/2` (both directions, modulo positivity), `CalmCeiling ⟺ b=1`,
a non-negative stationary minimizer for every `b>0`, and two non-vacuity witnesses. No theorem
establishes mutual logical independence of the four premises.

**D4 — "33-theorem certificate" vs 34 declarations (README.md:74).**
The file declares 34 theorems; 33 are captured and axiom-audited. README:7 ("33 captured
theorems") is accurate; the file-map label is off by one.

**D5 — "one-command reproduction" needs an untracked 9.0 GB cache (README.md:49-65).**
`lean/build.py` hard-codes `KIT = fable_independent_2026/lean_2026`. That project is tracked,
but its `.lake/` (9.0 GB) is gitignored and absent from the commit; the elan toolchain is
`v4.34.0-rc2`. `run_all.py` has no `lake exe cache get` step and README does not mention either
prerequisite. A clean clone of the commit cannot complete step 3.

**D6 — unexplained / unverifiable references.**
`FIRST_PRINCIPLES.md:187` "the cold share `5.41`" is never defined or used. The "record" values
`48/44`, `155/141`, `12.4878` and the "smoke note" are not in the commit; the corrective
arithmetic was checked and is right, but their provenance cannot be audited from the commit.

Non-defects worth recording: `run_all.py` enforces only *non-zero* exit for `--mutate`, not
exactly 14/15; N8 is a tautology (`M/(2πr²)` vs `2M/(4πr²)`) and only tests the central
two-layer control, as FIRST_PRINCIPLES discloses; N6 passes at a 5% threshold with a worst
measured 4.397%; N2's tolerance is 1e-9 with measured 3.2e-11.

## 3. Independent numerics (scratch method, `independent_numbers.py`)

60-digit mpmath, exact `Fraction`, sympy; does not import `verify.py`.

* **BTFR** `1+(y+√(y²+4y))/2`: 1.1051249219725039, 1.3701562118716424, 2.6180339887498948,
  11.9160797830996160 — matches the table except D1.
* **Shell ratio** `(1-0.0741)/0.0741 = 9259/741 = 12.495276653171390013`; matches
  `12.49527665317139`. `1/0.0741 - 1` identical.
* **Edge radii** (G=6.67430e-11, M_sun=1.98847e30, kpc=3.0856775814913673e19):
  50.110737 / 45.583322 and 158.464063 / 144.147121 kpc (canonical/alt) → all six printed
  values and all four percentages (+4.397/+3.598, +2.235/+2.232) reproduce.
  `r_e(1e11)/r_e(1e10) = 3.16227766 = √10`.
* **kappa/Z algebra**: P4 ⇒ `r_s = c/√(Gρ)`, `a0 = c√(Gρ)/2`, `kappa = 1/2`; `Z² = 32π/3`;
  `c²H²/Z² = c²Gρ/4 = a0²` under flat Friedmann, so `a0 = cH/Z` holds; `Λ r_s² = 8π`, hence
  the Kottler lapse at `r_s` is `1 − 2GM/(c²r_s) − 8π/3 < 0` for all `M ≥ 0`.
* **Footing consistency** (not claimed, checked): `alt` gives H₀ = 67.4 km/s/Mpc with ρ_crit;
  `canonical = alt·√Ω_Λ` with Ω_Λ = 0.6847, i.e. the ρ_Λ footing at the same H₀. Both are
  mutually consistent with `kappa = 1/2`, and they are kept separate everywhere.
* **Witnesses** (a0=2,b=g_N=g_c=G=M=r=1,v=√2,D0=1/2; c=G=ρ=r_s=1,a0=1/2,H=√(8π/3),Λ=8π):
  balance residual 0, v²=2, a0=cH/Z=1/2.

## 4. Artifacts & commands

```
ergo_1_push/redteam_repro/FROZEN.md
ergo_1_push/redteam_repro/independent_numbers.py
ergo_1_push/redteam_repro/independent_numbers.json
ergo_1_push/redteam_repro/orig_run/    # committed run/ copies
ergo_1_push/redteam_repro/rerun/       # fresh run/ outputs
ergo_1_push/redteam_repro/results.json
ergo_1_push/redteam_repro/RESULT.md
```

```
cd <repo>
git show --name-status e73f8b897f
python3 -B ergo_1_push/run_all.py
python3 -B ergo_1_push/redteam_repro/independent_numbers.py
diff -rq ergo_1_push/redteam_repro/orig_run ergo_1_push/redteam_repro/rerun
```
