**Superseded-snapshot notice.** This report audits first commit `e73f8b897f` (33 captured
theorems and eight false twins). The current tree has 47 captured theorems and 13 false
twins; `ShellLensing.lean` is now proved and axiom-captured. The findings are retained as
history; corrections are indexed in `ERRATA.md` and `final_audit/RESULT.md`.

# Red-team report — ERGO1 Lean certificate

**Target.** `ergo_1_push/lean/GravityFirstPrinciples.lean`, commit `e73f8b897f` (30 Dec 2026 14:47:42 -0500),
sha256 `0a731a92…43fa`; mutation file sha256 `c3bf4a69…badb`.
**Audit workspace.** `ergo_1_push/redteam_lean/` only; original files untouched, nothing committed.

## Headline verdict

**The Lean certificate is mathematically sound and independently rebuilds clean.**
It is *not* a first-principles derivation: every theorem is a correct algebraic consequence of
stated hypotheses, the 33 captured theorems use only Lean's three standard axioms, and all 8 false
twins fail. But the load-bearing framing is overstated in three ways:

1. **Novelty**: the entire `b=1` chain (cubic free energy, gap identity, unique minimiser, exact law,
   exact BTFR, edge pulls, shell ratio, edge radius, `kappa=1/2`, SdS no-go) already existed in
   `hy_41_flash_push/lean/` — untracked, written 14:01–14:43, before ERGO1's file (14:38) and commit
   (14:47). `a0=cH/Z` and `Z=2√(8π/3)` are long-standing (`a0kit`, `neon_push`).
2. **Selection**: `ceiling_iff_b_eq_one` is valid, but it selects a *normalisation*, not an
   independent physical member. Every `b` has natural ceiling `a0/b` (proved by the file's own
   post-commit `CeilingGeneral.lean:21-22`). `b=1` says the ceiling scale and the linear `a0` are
   the same symbol.
3. **Documentation**: the thin-shell projection formula in `FALSIFIERS.md:47` and
   `FIRST_PRINCIPLES.md:147` is dimensionally wrong (missing factor `r_e`); the Python "known-answer"
   check is a tautology; `FIRST_PRINCIPLES.md:147` claims Lean certifies (13)–(14), which it does not.
   The "thin shell" prediction contradicts the repo's own earlier finding that there is no surface
   layer and that `12.4878` is a profile-dependent total, a floor, not a shell.

No theorem is false. No unsatisfiable premise group. No `sorry`, no extra axiom.

## 1. Independent rebuild

`redteam_lean/rebuild.py` (new; does not import `ergo_1_push/lean/build.py`) copied both `.lean`
files, took `LEAN_PATH` from `lake env printenv LEAN_PATH` in
`fable_independent_2026/lean_2026`, and compiled into `redteam_lean/build_tmp`.

| compile | exit | seconds | capture |
|---|---:|---:|---|
| `GravityFirstPrinciples.lean` | 0 | 79.5 | `capture/lean_main.out` |
| `GravityMUTATE.lean` | 1 | 45.0 | `capture/lean_mutate.out` |

Lean 4.34.0-rc2. Main has 22 warning lines (unused `ha0` at 105, 170; unused `hgN` at 419, 500;
unused/unreachable tactic lints elsewhere) and no errors.
Axiom capture: 33 lines, **all** `[propext, Classical.choice, Quot.sound]`; `sorryAx` absent.
Mutant: 8 errors, each a genuine failure (type mismatch/linarith/unsolved goals), one per twin.

Count: the file has **34** `theorem` declarations; 33 are in the `#print axioms` block.
`calmRoot_zero` (L131) is the only uncaptured one and is absent from `build.py`'s `EXPECTED` list.
So "33 captured theorems" is literally true; "33-theorem certificate" (`README.md:7,74`) is loose.

Independent symbolic/numeric checks: `redteam_lean/audit_checks.py` → `numeric_checks.json`
(26/26 pass), `doc_checks.py` → `doc_checks.json`.

## 2. Is the mathematics right?

Yes. Re-derived independently:

* `dF_b/dx = x² + b g_N x − a0 g_N` (A1); `6(F(x)−F(c)) = (x−c)²(2x+4c+3b g_N)` on the balance
  surface (A2); `calmRoot` solves the balance (A3, residual 2.2e−16).
* Ceiling: `calmRoot → a0/b` as `g_N→∞` (B2); for `b<1`, `g_N=2a0/[b(1−b)]` gives root `>a0` (B3);
  for `b>1` the root stays `<a0` numerically (B4). The proof's two contradiction witnesses are in the
  correct domain; no hidden continuity/limit argument.
* `b=1` balance ⇒ `g² = g_N(a0+g)` (C1); form B and a0-line share no positive solution (C2, C3).
* Edge: `g_N=a0D0²/(1−D0)`, `g=a0D0/(1−D0)`, `g_c/g_N=(1−D0)/D0` (D1–D3).
* Vacuum: P4 ⇒ `kappa=1/2` (F1, F2); `c√(Gρ)/2 = cH/Z` with `Z²=32π/3` (F3, F4); Kottler lapse at
  `r_s` is `1−8π/3−2GM/(c²r_s)<0` (F5). Witnesses verified directly (G1, G2).
* Arithmetic: `(1−0.0741)/0.0741 = 12.49527665317139`; radii `50.1107/45.5833` and
  `158.4641/144.1471` kpc; fractional differences `+4.40%/+3.60%`, `+2.23%/+2.23%` (E1–E4).
  The two `22` cases are 2.23%, not "2–3%"; ERGO1's correction of that blanket phrase is right.
* One behavioural consequence worth stating (not a defect): at `b=1` the calm pull tends to `a0`, so
  `g − g_N → a0` at high acceleration (H1: 0.990, 0.9999, 0.999999, 1.0 at `g_N/a0 = 10²…10⁸`). This
  is the "simple μ" asymptote; the one-scale ceiling *is* that asymptote stated as a law.

## 3. Findings, severity-ranked

### RT-01 (high) — most of the chain is prior work

`hy_41_flash_push/lean/FP1_Principles.lean:16-17` already has the `b=1` cubic free energy;
`:35-37` has `HorizonLengthPrinciple` identical to P4; `:43-50` has the spherical edge bookkeeping.
`FP2_StaticLaw.lean:10-16` is the gap identity, `:45-52` the exact law, `:63-73` the closed form,
`:79-92` exact BTFR, `:96-104` the `1+g/a0` correction. `FP3_ObstacleEdge.lean:13-34` is `edge_pulls`,
`:39-59` `shell_mass_ratio`, `:64-75` `edge_radius_sqrt`. `FP4_KappaNoGo.lean:13-39` is
`kappa=1/2`, `:51-97` a stronger SdS no-horizon theorem. `FP6_Master.lean:26-47` bundles the chain.
File mtimes: 14:01–14:43 (untracked); ERGO1 `GravityFirstPrinciples.lean` 14:38, docs 14:44–14:45,
commit 14:47. So of the four "new laws/readings" in `FIRST_PRINCIPLES.md:11-12`, P3 and P4 existed,
P1's `b=1` member existed, and only the `b`-family plus P2 as a named selection are new. The docs do
not say this; "the selection theorem is the non-tautological part" (`README.md:21`) is the right
instinct but does not disclose how much was already proved.

### RT-02 (high) — the selection is a normalisation

`ceiling_iff_b_eq_one` (`GravityFirstPrinciples.lean:236-304`) is true. But put `A = a0/b`:
`F_b = x³/3 + b g_N x²/2 − A b g_N x`, whose root has ceiling `A` for every `b>0`. This is exactly
what the post-commit `CeilingGeneral.lean:21-22` proves (`CeilingValue (a0/b) a0 b`), and
`:52-59` says the ERGO1 ceiling is the `A=a0` member. So:

* If P2's `a0` means the asymptotic ceiling, P2 holds for **all** `b`; no selection.
* If P2's `a0` means P1's linear coefficient, then `b=1` says those two numbers are the same.
  Relabel `a0′ = a0/b` and the ceiling property is automatic for any `b`.
* The family was built with `b=1` as the record's cubic (`hy_41 FP1:16-17`), so the theorem selects
  the member put in by construction. It is not evidence for P1.

The only route to make `b=1` physical is to identify P1's `a0` with the independently anchored P4
scale. No theorem in ERGO1 links the static and vacuum chains (RT-08), so that identification is an
unproved reading, not a result. `CalmCeiling` is also defined (`L49-51`) as a property of `calmRoot a0 b`, the `P1_b` solution:
P2 is not a law independent of the family, it is a constraint on the family's root, parameterised
by `b`. 'No value of `b` occurs in P2' (`FIRST_PRINCIPLES.md:47`) is true only in the narrow sense
that no specific value is named.

Concrete numbers: `b=0.5,a0=1 → 2`; `b=2,a0=1 → 0.5` (B2).
`FIRST_PRINCIPLES.md:97-101` "cannot approach a0" and "contradicts the strict ceiling" are both
correct statements about `calmRoot`; they do not make the selection evidential.

### RT-03 (high) — thin-shell projection is dimensionally wrong

`FALSIFIERS.md:46-48` and `FIRST_PRINCIPLES.md:146-148` print
`Sigma(R) = M_shell/(2 pi sqrt(r_e^2-R^2))`. Units: M/L, not M/L². The disk integral is `M·a`,
not `M`. Standard geometry (confirmed in `doc_checks.json`; derivative of the enclosed mass equals
`2πRΣ`, `0` at `R=0`, `M` at `R=a`):

```
Sigma(R) = M / (2 pi a sqrt(a^2-R^2)),  0 <= R < a
Sigma(0) = M / (2 pi a^2)
M_proj(<R) = M (1 - sqrt(a^2-R^2)/a)
```

`verify.py:174-181` N8 computes `M/(2π a²)` and `2M/(4π a²)` — the same expression — and never
evaluates the printed `Sigma(R)`, so the error passes. `FALSIFIERS.md:53-54` calls the projection
"standard shell geometry"; it is not. (The main Lean certificate does not assert the profile, so
this is a documentation/physics defect, not a Lean error.)

### RT-04 (high) — "Lean certifies (12)–(14)" is false for (13) and (14)

`FIRST_PRINCIPLES.md:147` says "Lean certifies (12)–(14)". `(13) r_e² = G M_b/a0·(1−D0)/D0²` has
**no theorem** in `GravityFirstPrinciples.lean`; `r_e` occurs only as the hypothesis
`hMb : Mb = re^2 * gN / G` in `shell_baryon_ratio:489`. `(14) M_shell/M_b = (1−D0)/D0` is not
standalone: `shell_baryon_ratio:487-496` proves `Ms/Mb = gc/gN` only if both
`Mb=re²gN/G` and `Ms=re²gc/G` are assumed; `edge_shell_ratio:499-508` proves `gc/gN=(1−D0)/D0`.
The Lean-certified content is a pull ratio, not a mass ratio. `FALSIFIERS.md:53-54` repeats "the
mass and radius are the Lean-certified parts" — neither is, in ERGO1.

### RT-05 (medium-high) — the thin-shell/ring prediction was already refuted in-repo

`hy_41_flash_push/waves/w1_d03_d11/RESULT.md:29-33`: "D11's `1/√(R²−r_e²)` ring is wrong, and it
is wrong for a reason that is a theorem"; continuity forces **no surface layer**; a delta shell
would need `M_shell=+12.50 M_b` and `M_interior=−12.50 M_b`; the exact solution puts 1.06% of cold
mass in the outer 1%. `:40-42`: "`12.4878` shell mass is a floor, not a prediction … a **total**
cold mass, not a shell"; `:145-158` gives `f_c = β/δ`, `β=0.99940`, and `+4.94%` at `eps=0.003`.
ERGO1's `FALSIFIERS.md:46-54` re-asserts a thin shell and a "shell mass inconsistent with (14)"
kill condition. `FIRST_PRINCIPLES.md:188` discloses that `D0` is an input, but F2 still calls the
ratio "exact" and the predicted `r_e ∝ √M_b` a "kill condition". This is a regression relative to
the same repository's earlier wave-1 result.

### RT-06 (medium) — unlisted bookkeeping premise, mis-attributed to P5

`premises.json` D8 ("Spherical shell/baryon mass ratio equals the pull ratio") depends on P5
("standard-GR"). The Lean theorem `shell_baryon_ratio:487-490` needs
`M_b=re²gN/G, M_shell=re²gc/G`, which is `hy_41 FP1:43-50`'s `SphericalEdgeBookkeeping` — a
reading, not GR. `audit_premises.py` only checks acyclicity and that cited theorems are captured;
it cannot see this extra hypothesis.

### RT-07 (medium) — P4 "independent new law" is neither independent nor new

`FIRST_PRINCIPLES.md:55` calls P4 "an independent new law"; `:159-160` proves it carries exactly
the same information as `kappa=1/2`. Prior: `hy_41 FP1:35-37` (identical definition),
`a0kit/a0kit.py:39-52` (`a0=cH_Lambda/Z`, `Z=2√(8π/3)`), `neon_push/BRIEF_2026_12_10_CLOSED_CHAIN.md:38`,
`fable_independent_2026/L230_one_number.py:89-93` ("`2 sqrt(8pi/3)` is kappa=1/2 written in horizon
language, not an independent candidate"). The equivalence theorem is correct; the novelty wording
is not.

### RT-08 (medium) — the four principles never form one theorem

`certified_static_chain:514-530` takes no `VacuumLengthLaw`; `certified_vacuum_chain:691-707` takes
no `CalmCeiling`/`CalmBalance`. The shared `a0` is never equated across the two chains. The static
chain also needs P5 (Newtonian source, circular orbit) and P8 (threshold `g_c=D0a0`), which are not
among the four principles. So `FIRST_PRINCIPLES.md:3-8` "a conditional static theory of gravity from
four named principles" is a presentation simplification; formally the conjunction has no theorem.

### RT-09 (medium) — domain and count mismatches

* `FIRST_PRINCIPLES.md:123` lists `g_c² < a0 g_N` without `g_N>0`; at `g_N=0, g_c=0` it is `0<0`.
  The Lean `calm_exact_bounds:357-359` correctly requires `0<g_N`.
* `exists_unique_calm_minimizer:319-328`'s comment says "unique non-negative global minimizer"; the
  formal conclusion gives one minimiser plus uniqueness *among stationary points*. Uniqueness of
  the minimiser follows from the gap identity (as in `stationary_unique_minimizer`) but is not
  stated. `L317-328` overreads the formal content.
* 34 `theorem` declarations vs 33 axiom captures: `calmRoot_zero` (L131) uncaptured, absent from
  `build.py` `EXPECTED`; `README.md:7,74` "33-theorem certificate".

### RT-10 (low) — the 12.4878 correction is right but incomplete

`README.md:86-87` and `FIRST_PRINCIPLES.md:209-215`: `12.49527665317139` is correct at `D0=0.0741`
(E1). `12.4878 = 12.4953 × 0.99940`, the Plummer `β` total cold mass of `hy_41 RESULT.md:155-158`
(also `(1−D0)/D0` at `D0=0.074141`, E2). Calling it "not the exact ratio" is true for the sharp
formula but hides that it was a different, profile-dependent object; the prior work already knew
this and called it a floor.

### RT-11 (low) — test quality

`verify.py --mutate` (`:27-29`) only sets `b_numeric=1.2` in two numeric checks; it does not mutate
the Lean source or premise graph. `verify.py:174-181` N8 is a tautology (RT-03). So
`README.md:59` "proving the test has teeth" is fair for the `b` law check only. The Lean mutation
in `GravityMUTATE.lean` is separate and does have teeth (8 genuine failures).

### RT-12 (info, outside the commit) — live folder has untracked modules

`ergo_1_push/lean/CeilingGeneral.lean` (14:57) compiles (2 theorems, standard axioms) and proves
the general natural ceiling `a0/b`, which supports RT-02. `ergo_1_push/lean/ShellLensing.lean`
(15:02, sha `43dc3b17…`) **fails**: 2 error lines and `sorryAx` in `hasDerivAt_shellEnclosedMass`
and `integral_shellSigma` (`capture/shelllensing_now.out`); its `shellSigma` now includes the
corrected factor `a`, so it is mid-repair. Neither is in commit `e73f8b897f`, in `build.py`, or in
`premises.json`; `run/summary.json` no longer describes the folder. Do not cite `ShellLensing` as
proved.

## 4. Novelty ledger

| element | status | prior evidence |
|---|---|---|
| general-`b` free-energy family `F_b` | **new to repo** | no prior `b·g_N·x` term found |
| `CalmCeiling` / one-scale ceiling as a named selection | **new as selection; ceiling property prior** | `neon_push/REVIEW_2026_12_07_RAW_DATA_LANES.md:1282`; `kappa_1000/TITLES.txt:1397`; `hy_41 FP2:45-52` |
| cubic free energy, gap, minimiser, law, BTFR, edge, shell ratio, edge radius, kappa, SdS | **existed before commit** | `hy_41 FP1:16-17`, `FP2:10-104`, `FP3:13-75`, `FP4:13-97`, `FP6:26-47` (mtimes 14:01–14:43) |
| exact shell ratio `(1−D0)/D0`, 12.4878 / 12.4953 | **existed; already qualified** | `hy_41 FP3:39-59`; `hy_41 README.md:49-55`; `waves/w1_d03_d11/RESULT.md:40-42,145-158`; `closure_2026_12_24/OWH6…/FROZEN_CRITERIA.md:11` |
| P4 vacuum length; `kappa=1/2`; `a0=cH/Z`; `Z` | **existed** | `hy_41 FP1:35-37`; `a0kit/a0kit.py:39-52`; `neon_push/BRIEF_2026_12_10_CLOSED_CHAIN.md:38`; `qwen_38_experiment/targets_zimmerman.py:15`; `fable L230_one_number.py:89-93` |
| a0-line kernel and its BTFR correction | kernel **prior**; Lean `v⁴` form new | `a0kit/a0kit.py` (a0-line); `deepseek_41_flash_1214_push/01_WHERE_WE_WENT_WRONG.md:187`; `scripts/s01_kernel_sparc.py:11` |
| form-B / a0-line no-common-solution exclusion | new Lean theorem, elementary | follows from the two kernels; `gN*gc=0` |
| non-vacuity witness theorems | new as Lean statements | no prior Lean witness found |
| single-file 33-capture certificate, 8 false twins, build harness | new packaging | `hy_41` is a modular sibling |

"New to repo" here is repository priority only; no external-priority claim is made.

## 5. Theorem-by-theorem (34 declarations)

| theorem | line | captured | status | note |
|---|---|---:|---|---|
| freeEnergy_hasDerivAt | 75 | yes | sound | Derivative of F_b is x^2+b gN x-a0 gN; sympy A1 matches. |
| stationary_iff_balance | 87 | yes | sound | deriv = 0 iff CalmBalance; follows from previous. |
| freeEnergy_gap | 94 | yes | sound | Exact gap 6(F(x)-F(c))=(x-c)^2(2x+4c+3b gN); sympy A2 matches. |
| stationary_unique_minimizer | 104 | yes | sound-with-unused-hypothesis | Bridges stationary point to global minimiser on x>=0; proof is sound. |
| calmRoot_zero | 131 | NO | sound-uncaptured | Only theorem of 34 not captured. True. Explains the 33/34 count. |
| calmRoot_nonneg | 135 | yes | sound | Requires a0>0,b>0,gN>=0; fine. |
| calmRoot_pos | 146 | yes | sound | Requires gN>0; fine. |
| calmRoot_balance | 157 | yes | sound | Root solves the balance equation; sympy A3. |
| eq_calmRoot_of_balance | 169 | yes | sound-with-unused-hypothesis | Any nonnegative balance point equals calmRoot; true. |
| calmRoot_lt_inv_mul | 185 | yes | sound | g_c,b<a0/b for gN>0; numeric B2/B4 confirm. |
| inv_mul_lower_bound | 208 | yes | sound | a0 b gN/(a0+b^2 gN)<calmRoot; used for the b=1 approach and b<1 contradiction. |
| ceiling_iff_b_eq_one | 236 | yes | sound-but-normalisation | Both directions verified; contradiction witnesses gN=2a0/(b(1-b)) and eps=a0-a0/b are in the correct domain. |
| family_without_ceiling | 308 | yes | sound | Restates the non-trivial direction; true. |
| exists_unique_calm_minimizer | 319 | yes | sound-with-weak-formal-conclusion | Uniqueness of the minimiser follows from the gap identity but is not stated. |
| formB_of_balance | 336 | yes | sound | gN=g^2/(a0+g) from b=1 balance; sympy C1. |
| formB_cross_multiplied | 346 | yes | sound | g^2=gN(a0+g); true. |
| calm_exact_bounds | 357 | yes | sound | gc^2<a0 gN is false at gN=0; theorem correctly assumes 0<gN. |
| exact_btfr | 381 | yes | sound-conditional | v^4=GM(a0+g); correct. |
| exact_btfr_correction | 402 | yes | sound-conditional | v^4=GM a0(1+g/a0); correct. |
| a0line_btfr_correction | 418 | yes | sound | A0Line g^2=gN^2+a0 gN matches the repo's a0-line; v^4=GM a0(1+gN/a0); correct. |
| formB_not_a0line | 446 | yes | sound | Both kernels imply gN*gc=0, then gN=0; exclusion valid. |
| edge_pulls | 466 | yes | sound | gN=a0D0^2/(1-D0), g=a0D0/(1-D0); sympy D1/D2. |
| shell_baryon_ratio | 487 | yes | sound-but-hidden-premise | Algebra Ms/Mb=gc/gN correct; the mass-to-pull identification is an unproved reading. |
| edge_shell_ratio | 499 | yes | sound-with-unused-hypothesis | gc/gN=(1-D0)/D0; sympy D3. |
| certified_static_chain | 514 | yes | sound-conditional | All conclusions follow; b=1 via ceiling; no false step. |
| static_premises_nonvacuous | 534 | yes | sound | All 12 conjuncts verified numerically (G1). |
| zimmermanZ_pos | 550 | yes | sound | Z=2sqrt(8pi/3)>0. |
| zimmermanZ_sq | 554 | yes | sound | Z^2=32pi/3. |
| kappa_half_of_vacuumLengthLaw | 561 | yes | sound | P4 => kappa=1/2; sympy F1/F2. |
| vacuumLengthLaw_of_kappa_half | 596 | yes | sound | kappa=1/2 => exists rs with P4; correct. |
| a0_eq_cH_div_Z | 619 | yes | sound-conditional | a0=cH/Z under H^2=8piG rho/3; sympy F3. |
| no_sds_horizon_at_vacuum_length | 657 | yes | sound | Lapse at rs = 1-8pi/3-2GM/(c^2 rs)<0; sympy F5. Weaker than prior hy_41 FP4 sds_no_horizon_at_r_s. |
| vacuum_premises_nonvacuous | 678 | yes | sound | Witness verified numerically (G2). |
| certified_vacuum_chain | 691 | yes | sound-conditional | All conjuncts follow. |

Non-vacuity witnesses: static `a0=2,b=1,g_N=g_c=G=M=r=1,v=√2,D0=1/2` satisfies all 12 conjuncts;
vacuum `c=G=ρ=r_s=1,a0=1/2,H=√(8π/3),Λ=8π` satisfies all. Both verified directly (G1, G2).

## 6. Bottom line

The certificate does what it says *as mathematics*: 34 true statements, 33 axiom captures with only
`propext/Classical.choice/Quot.sound`, clean independent compile, 8 genuine mutant failures. It does
not establish a new first-principles chain: the `b=1` chain is prior work in the same repo, the
selection is a scale-naming convention (`CeilingGeneral.lean` concedes every `b` has a natural
ceiling `a0/b`), the "shell" mass is an unlisted bookkeeping premise, and the sharpest falsifier's
projection formula is dimensionally wrong and contradicted by the repo's earlier no-surface-layer
finding. Verdict: **sound certificate, overstated novelty; document/physics errors at
`FALSIFIERS.md:47`, `FIRST_PRINCIPLES.md:123,147`, `verify.py:174-181`.**

Artifacts: `FROZEN.md`, `results.json`, this report; `rebuild.py`, `capture/`, `build_log.json`,
`audit_checks.py` + `numeric_checks.json`, `doc_checks.py` + `doc_checks.json`, `probe/`.
