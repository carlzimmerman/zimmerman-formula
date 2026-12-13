# QW7_G10C_IMF_CEILING · REPORT

Lane `qwen_4_push/AGENTS_2026_12_12/QW7_G10C_IMF_CEILING/`. Frozen criteria: `FROZEN_CRITERIA.md`,
commit `48a280b3f8` (restored byte-for-byte by `d50ab10648`, D1), committed alone before any script,
number or `.out` existed in the folder. Branch `main`; pathspec commits only, through a private index.
Runs of record: `scripts/qw7ic_controls.py` → `QW7IC_CONTROLS.out`; `scripts/qw7ic_ceiling.py` →
`QW7IC_CEILING.out`; `scripts/qw7ic_twins.py` → `QW7IC_TWINS.out`; `scripts/qw7ic_merge.py` →
`QW7IC_MERGE.out` and `QW7_G10C_IMF_CEILING_results.json`. Departures D1–D10 in `DEPARTURES.md`;
inputs pinned in `SOURCES.md`.

Information only: this lane adopts nothing, changes no gate word, edits no record file, edits no sibling
lane. κ = 1/2, the share 5.41 and L* stay FITTED. Footings never pooled, IMFs never pooled, arms never
pooled. No network; no fabricated number; every value below is printed by a committed script.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.

## 1 · The word

**NOT-EXCLUDED** — with the record's quoted margins withdrawn in the same breath.

| | value |
|---|---|
| **Salpeter-space ceiling, record construction at its own deposition scale `1/η`** | **30.214%** canonical / **30.559%** alt — 0.79 / 0.44 points below 31.0% (ratio 1.0260 / 1.0144) |
| **Salpeter-space ceiling, maximum over admissible deposition scales** | **81.898%** canonical / **82.357%** alt — 2.64x / 2.66x the target |
| identity image of the frozen-construction ceiling | 60.122% / 60.320% Chabrier vs 60.5714% — 0.45 / 0.25 points short |
| the record's quoted pair (41.89% Chabrier, 30.19% Salpeter) | residual_A **−0.18225** → **INCONSISTENT**; identity conversion of 41.89% → **−0.01692** (= −1.692%) Salpeter (negative) |
| budget bound (all 5.41 inside `R_E`, any profile) | 84.399% |

So: the record's `1.444x` and `1.203x` are **Chabrier-space** margins and may not be used (they are
withdrawn). In one IMF at a time the ceiling is 30.214/30.559% Salpeter (0.44–0.79 points short, a
knife-edge — §5) and 41.910/42.291% Chabrier (18.59/18.21 points short). And the class maximum over the
construction's one free length is 82%, so **`G10c` is not excluded in-class**: the target is inside the
class's reach and the "proved-impossible" claim falls at this row. What is *not* claimed is that the
target is *hit* — a ceiling above a target is not a match, and the record's own construction still misses.

The decision order is the frozen §4 one: (1) quoted pair INCONSISTENT → its margins withdrawn;
(2) `C_Salpeter >= 0.310` on either footing? **no** for the frozen construction (0.30214/0.30559), so the
frozen-class word is **CEILING-REDONE (KNIFE-EDGE)**; (3) `EXCLUDED` needs both footings more than 1.0
point short — **no** (0.79/0.44); (4) class maximum over admissible deposition scales `>= 0.310`? **yes**
(0.81898/0.82357) → **NOT-EXCLUDED**. Both words are printed in `QW7IC_CEILING.out`; the headline is the
class-maximum word and the report states every reading it uses (D4).

## 2 · The IMF bookkeeping — what was actually mixed

The record's identity `f_Chab = 1 − (1 − f_Salp)/1.75` is **exact in one specific definition of `f_DM` and
not in the other**, and the record's ceiling and its estimator sit on opposite sides of that line.

**DEFINITION A** (the data). `f_DM = 1 − M_*/M_E`: the stellar deficit of the lensing mass (Auger+2009's
`F`). With `M_E` fixed, the dark mass fixed and `M_*,Salp = 1.75 M_*,Chab`, this definition gives the
identity **identically**. The data satisfy it to **0.00071** (`0.605` vs `0.6057142857`).

**DEFINITION B** (the estimator). `f_DM = m2d/(1 + m2d)`: the dark share of the **model's own** aperture
mass, `m2d` in units of `M_b`. This is what `qw6ssi_common.fdm_from_charge` computes **and** what
`astra_63_push/core/test_core.py` computes (`medians = x/(1+x)`). In B the same physical dark mass gives
`1/f_Salp = 1 + 1.75 (1/f_Chab − 1)` — a different relation.

The measured consequences (`QW7IC_CEILING.out`, P3):

| pair | residual_A | residual_B |
|---|---|---|
| **DATA (0.310 / 0.605)** | **−0.00071 CONSISTENT** | −0.15673 INCONSISTENT |
| `f = 1`, c\|canonical (0.30194 / 0.41886) | −0.18225 INCONSISTENT | **+0.01022 CONSISTENT** |
| `f = 1`, c\|alt (0.30544 / 0.42272) | −0.18039 INCONSISTENT | +0.01044 CONSISTENT |
| S n=2.5 canonical (0.19932 / 0.27606) | −0.26641 INCONSISTENT | +0.02041 CONSISTENT |
| S n=2.5 alt (0.22365 / 0.30478) | −0.25160 INCONSISTENT | +0.02333 CONSISTENT |
| AC z=4 canonical (0.25033 / 0.30929) | −0.26233 INCONSISTENT | +0.04659 CONSISTENT |
| AC z=4 alt (0.26913 / 0.32909) | −0.25327 INCONSISTENT | +0.05020 INCONSISTENT (0.0502 vs band 0.05) |

Every **model** pair is A-inconsistent and B-consistent; the **data** pair is the mirror image. So the
SLACS lane's "covariance inconsistency 0.253–0.277" is **definitional, not physical**: it is an A-relation
applied to B-space numbers. The model's dark mass is *nearly* IMF-independent (`M_dark,Salp/M_dark,Chab` = **1.0502** (f = 1
c\|canonical), 1.0510 (c\|alt), 1.1424 (S n = 2.5), 1.3050 (AC z = 4) — against 1.75 for a charge strictly
proportional to `M_b`), which is what the A-identity presumes; the failure is in the fraction's
denominator, not in the charge.

Two consequences the parent needs before quoting any of the record's numbers:

- **The 41.89% is a Chabrier-space number, and converting it by the identity returns a negative fraction.**
  `f_Salp = 1 − 1.75(1 − 0.4189) = −0.01692`. Below the floor `1 − 1/1.75 = 0.4285714`, i.e. it has **no
  non-negative Salpeter partner** and is not a member of the graded pair at all. The same conversion of
  the 50.31% aperture bound gives `+0.13043` — a value 18 points below the Salpeter target, which shows
  the conversion is not a grading either.
- **DEFINITION A cannot be applied to this model at all.** Every arm's `M_pred/M_E` is `0.4406 … 0.8598`
  (QW6 `REPORT.md` §4's committed table), so `f_A − f_B = M_b/M_tot − M_b/M_E > 0`: A would count the mass
  the model *fails to produce* as dark.
  The diagnostic (P6, **not a grading**) reads `1 − (M_pred/M_E)(1−f_B)` = **68.106% / 43.516%** Chabrier/
  Salpeter canonical (`+7.61 / +12.52` points **overshoot**), residual_A `+0.00382` — i.e. a model that
  underproduces `M_E` by a factor 2 would "pass" in A with no dark mass at all. Recorded so that no later
  lane converts to A and calls it a pass.

**How the lane grades instead:** one IMF at a time, exactly as the dispatch asks — model and target in the
same IMF, no cross-IMF conversion used as a number. That is the only reading the frozen estimator supports.

## 3 · (a) The branches, verified against the lane's captures

All four confirmed against `QW6_SLACS_SERSIC_IMF_results.json`, re-computed from `qw6ssi_common` over the
70 lenses (`QW7IC_CONTROLS.out`, K1 — 8/8 rows PASS, `|Δ| <= 5e-5`; the printed values agree to 1e-9):

| arm | footing | Salpeter `f_DM(<R_E)` | Chabrier |
|---|---|---|---|
| S, Sérsic `n = 2.5` (frozen-family best) | canonical | **19.93233%** (committed 19.932%) | 27.60624% |
| S, Sérsic `n = 2.5` | alt | **22.36509%** (committed 22.365%) | 30.47764% |
| AC, `n = 4`, `z_form = 4` | canonical | **25.03323%** (committed 25.033%) | 30.92918% |
| AC, `n = 4`, `z_form = 4` | alt | **26.91284%** (committed 26.913%) | 32.90862% |
| former member `q2 = 0`, point baryon | canonical / alt | 0.6249% / 0.6512% | **1.0964% / 1.1424%** |

K2 reproduces the former member to `<= 1e-6` (4/4). The 19.932/22.365 and 25.033/26.913 in the dispatch are
therefore exactly the committed numbers, and `α = 1.75` is the task's stated normalization (the table's own
`F_s/F_c` median is 1.7664 — unchanged by this lane).

## 4 · (b) The ceiling in one IMF

### 4.1 What `f = 1` means, geometrically

`f = 1` is **not** `f_DM = 1`. It means: **the whole fitted cold-charge share, 5.41 `M_b`, is placed inside
`L = 0.12 x_ta`** (for the 10.75 node: `L = 13.455 r_M` canonical / `14.793 r_M` alt), as a Plummer
cumulative of scale `1/η` normalized at `L`, with the balance `h²u²/(2(u+h)²)` chosen to conserve `Q(L)`.
The charge, the compensating shells and the debit at `u > L` are unchanged, so **the total charge inside `L`
equals `Q_stored(L)` at every `f`** (`14.380` / `15.105` `M_b`): `f = 1` is a **redistribution, not an
addition**. The saturating fraction is the 5.41 share; nothing else saturates.

T2 makes the point on content: the same `f = 1` with the Plummer scale set to `L` (unconcentrated) gives
**4.125%** Salpeter, not 100%; at the record scale `1/η` it gives 30.194%; at `s = 0.07 r_M` it gives
81.898%. The ceiling is a statement about **where inside `L` the charge sits**, and `1/η` is a fixed
physical length (`1/η` in `u` units `= 1/λ = 5.0505 kpc` on both footings, independent of the lens —
printed in P2a) comparable to `R_E` (median **4.070 kpc** over the 70 lenses).

### 4.2 The record's numbers, in the IMF they actually belong to

`astra_63_push/core/results.json` at `f = 1` (reproduced here by re-running its own `test_core.py`
**unchanged**: worst `|fresh − committed| = 0` over 30 cases × 2 IMFs, admissibility flags identical, K3 —
and independently by this lane's own projector: 12/12, worst `4.2e-11`, K4):

| cell | Chabrier | Salpeter | admissible |
|---|---|---|---|
| c\|canonical | **0.41886** | 0.30194 | yes |
| m\|canonical | 0.41910 | 0.30214 | yes |
| p\|canonical | 0.41860 | 0.30173 | yes |
| c\|alt | 0.42272 | 0.30544 | yes |
| m\|alt | 0.42291 | **0.30559** | yes |
| p\|alt | 0.42253 | 0.30528 | yes |

`41.89%` is the **Chabrier** column of `c|canonical`; `42.27%` is `c|alt` Chabrier. The **same scan's
Salpeter column — 30.194 / 30.559% — was never quoted** against the 31.0% target, and it is the only
number in the scan comparable to it.

### 4.3 The single-IMF ceiling `C(IMF, footing)`

`C` = max over the record's own constructions (frozen family arm S best member, arm AC at `z_form = 4`,
`f = 1` at `1/η`, max of the three variants):

| IMF | footing | S | AC z=4 | f=1 | **C** | target | gap | ratio |
|---|---|---|---|---|---|---|---|---|
| Salpeter | canonical | 0.19932 | 0.25033 | 0.30214 | **0.30214** | 0.310 | **−0.786 pts** | 1.0260 |
| Salpeter | alt | 0.22365 | 0.26913 | 0.30559 | **0.30559** | 0.310 | **−0.441 pts** | 1.0144 |
| Chabrier | canonical | 0.27606 | 0.30929 | 0.41910 | **0.41910** | 0.605 | −18.590 pts | 1.4436 |
| Chabrier | alt | 0.30478 | 0.32909 | 0.42291 | **0.42291** | 0.605 | −18.209 pts | 1.4306 |

The identity image of the Salpeter ceiling: `60.122%` (can) / `60.320%` (alt) against `60.5714%` —
**−0.449 / −0.252 points**, ratio `1.0075 / 1.0042`. The canonical Chabrier ratio **1.4436** is the
record's `1.444x`, now with its IMF label attached.

### 4.4 The aperture bound `81/161 = 50.31%`

Its own arithmetic re-done (K5): if the Salpeter median is `<= 0.36` then `m_s <= 9/16`; with the
shared-profile ordering `m(c)/c <= m(s)/s` and `(c/s)^4 = 10` at the shared lens J1644+2625
(`R_E = 3.07`, `log10 M = 11.18 / 11.43`, `Δlog10 M = 0.25`) one gets `m_c <= 81/80` and
`f_c <= 81/161 = 0.5031055900621118`. All arithmetic checks pass at `1e-12`.

What it is and is not:

- It is a **joint** bound on **one shared profile measured in units of the baryon mass** — a
  DEFINITION-B shared-**fraction** assumption. The identity requires a shared **absolute** dark mass;
  applying the bound's own B-relation to the data pair gives `f_Salp = 0.46673`, not 0.310
  (B-residual −0.157). **The premise cannot host the data pair.**
- In DEFINITION A the same conditional reads `f_Salp <= 0.36 → f_Chab <= 1 − 0.64/1.75 = 0.6342857`,
  and `0.605` is **inside** that window: under the identity the bound does not bite at all.
- Its density-ordering hypothesis **holds** for the record's own `f = 1` construction
  (`m_c/c = 17.261 <= m_s/s = 18.277`, canonical; `14.511 <= 15.376`, alt), and the construction sits
  inside the bound (`0.41886 <= 0.50311`). It is therefore consistent with the record — it forbids only a
  joint five-point pass of the two arms, and it says nothing about the class maximum, whose Salpeter value
  (`0.8190`) is far above the bound's `0.36` antecedent.

So `50.31%` is **not** a bound on the class and **not** the second face of the same statement as `41.89%`;
the record's `1.203x` margin rests on a premise the data exclude.

## 5 · The one length the ceiling turns on

The `f = 1` construction has exactly one free geometric quantity: the deposition scale `s` (the record fixes
`s = 1/η`). P2c moves it by ±5% and ±10% at the same budget, same charge outside `L`, same carrier gates:

| factor on `1/η` | canonical Salpeter | alt Salpeter |
|---|---|---|
| ×0.90 | 34.040% (+3.845 pts) | 34.352% (+3.808) |
| ×0.95 | 32.036% (+1.841) | 32.367% (+1.823) |
| **×1.00** | **30.194%** | **30.544%** |
| ×1.05 | 28.503% (−1.691) | 28.870% (−1.674) |
| ×1.10 | 26.949% (−3.245) | 27.332% (−3.212) |
| local slope | −0.3545 pts per 1% | −0.3510 pts per 1% |
| factor at which 31.0% is crossed | **0.9781** (−2.19%) | **0.9875** (−1.25%) |

**A 1.25–2.19% reduction of one construction length closes the 0.44–0.79-point gap.** A ±10% change moves
the ceiling by 3.2–3.8 points, i.e. 7–9x the margin. That is the knife-edge in numbers: the frozen-class
exclusion is not a statement about the theory, it is a statement about `1/η` to 1–2%.

P2b scans the scale over the admissible range (same construction, same 5.41 budget, same gates):

| deposition scale `s` | 0.06 | 0.07 | 0.10 | 0.15 | 0.25 | 0.35 | 0.55 (=1/η) | 0.90 | 1.20 |
|---|---|---|---|---|---|---|---|---|---|
| Salpeter (can) | Newton gate fails | **0.81898** (at `s = 0.07`) | 0.79361 | 0.73793 | 0.60451 | 0.47876 | 0.30313 | 0.16385 | 0.11491 |

The class maximum over admissible points is **81.898%** (can, `m|canonical` at `s = 0.07`) /
**82.357%** (alt, `m|alt` at `s = 0.07`), Chabrier **83.078 / 83.362%**, with `max|p| = 0.9999959 /
0.9999966` — the charge sits hard against the record's `|p| < 1` cap, not against the budget. The budget
bound is `5.41/6.41 = 84.399%`, so the cap binds just below it. Below `s = 0.065` the frozen damped Newton
misses its own `1e-9` residual gate (`1.48e-9`); that is a **solver-tolerance** boundary, not a proof that
no carrier exists, so the class maximum above is a **witnessed lower bound** (D7), not the maximum itself.

## 6 · (c) The verdict, and what the "miss" actually is

**The `4.11/6.00`-point Salpeter miss is the *distance* of one law-charge arm, not the ceiling.** The
committed AC `z_form = 4` medians are `26.91284%` (alt) and `25.03323%` (can) → **4.09 / 5.97 points**
below 31.0% (D5 notes the parent's 4.11/6.00 as the rounded form). The **ceiling** — the maximum over all
three constructions — is `30.214 / 30.559%`, which is **itself below the line by 0.44–0.79 points**.

So both statements are true at once, and neither supports "proved impossible":

1. **At the record's own deposition scale** the ceiling stands at **30.214% (can) / 30.559% (alt)**, a
   `KNIFE-EDGE` miss of **0.44–0.79 points** (ratio 1.0144–1.0260), i.e. a **1.25–2.19% change of one
   length**. Frozen-class word: **CEILING-REDONE**.
2. **Over admissible deposition scales** the same construction family reaches **81.898 / 82.357%**
   Salpeter — `>= 31.0%` — and `83.078 / 83.362%` Chabrier — `>= 60.5714%`. Class-maximum word:
   **NOT-EXCLUDED**.
3. **The record's quoted `1.444x` / `1.203x`** are withdrawn: the first is a Chabrier-space ratio whose
   pair member converts to a **negative** Salpeter fraction; the second rests on a premise (one shared
   profile in units of `M_b`) that cannot host the data pair.
4. **The `0.253–0.277` covariance residual** is a **definitional** artefact (§2), not a prediction of the
   law: the model's pairs are consistent to `+0.010 … +0.047` in the definition its estimator uses.

What falls at this row: the claim that no in-class arrangement reaches the target, and every margin quoted
in mixed IMFs. What stands: the record's construction at `1/η` misses the Salpeter target by 0.44–0.79
points and the Chabrier target by 18.2–18.6 points; the target is reachable but not hit; and the
`|p| < 1` cap, not the 5.41 budget, is what limits the reach.

**Scope, stated in the same ink.** This lane grades the **SLACS half** of `G10c` only. `QW6_GATE_SCOPE`
(`fca8f30938`) recorded `G10c`'s deciding numbers as the **HUD** endpoints (0.185/0.223 dex on the upper
endpoint, 0.322/0.359 medians) and SLACS as "a different test". **No ceiling computed here can move
`G10c`'s word**; what this lane can do — and does — is withdraw the SLACS-half impossibility claim that
`FINAL_CLOSURE` §2 quoted as one of the four reasons the row is unreachable.

## 7 · Controls and twins

`QW7IC_CONTROLS.out` records **32 control rows, 0 failed**; `QW7IC_TWINS.out` records **3/3 twins caught,
4/4 twin controls passing**.

| control | measured | threshold | verdict |
|---|---|---|---|
| K1 QW6 arms reproduced (8 rows) | exact to `<= 1e-9` | 5e-5 | **PASS 8/8** |
| K2 former member (4 rows) | 1.0964 / 1.1424 / 0.6249 / 0.6512% | 1e-6 | **PASS 4/4** |
| K3 astra `test_core.py` re-run unchanged | worst `0` over 30 cases × 2 IMFs, 0 flag mismatches, `matches` identical (`[]`) | 5e-5 | **PASS** |
| K4 lane projector vs astra, `f = 1` | 12/12, worst `4.204e-11` | 1e-5 | **PASS 12/12** |
| K5 aperture arithmetic | `81/161 = 0.5031055900621118`; `(c/s)^4 = 10`; `Δlog10 M = 0.25`; same lens | 1e-15 / 1e-12 | **PASS 4/4** |
| K6 identity | `0.6057142857142858`; data `0.0007142857`; floor `0.4285714285714286` | 1e-15 / 1e-3 (D2) | **PASS 3/3** |
| C7 record reproduction | 41.89/30.19 etc. reproduced **with the IMF label the scan uses** | — | **reproduced** |

Twins, each failing on content:

- **T1 — IMF swapped without the identity.** `f_Salpeter := f_Chabrier = 0.41886`; the **naive** test
  "does the Salpeter arm reach 31.0%?" says **YES** (would credit a pass); the frozen identity check
  returns residual_A `−0.24906` → **INCONSISTENT** → caught (exit 1).
- **T2 — `f = 1` with an unconcentrated profile.** Scale `= L = 13.455` → **4.125%** Salpeter; the claim
  "`f = 1` ⇒ `f_DM = 1`" is refuted → caught (exit 1).
- **T3 — the Chabrier arm 30.478% treated as physical.** `0.304776 < 1 − 1/1.75 = 0.4285714` → below the
  floor; the identity partner is `−0.216641` → caught (exit 1).
- Controls **C8** the identity accepts the true data pair (`−0.00071`); **C9** the B-relation accepts the
  model's `f = 1` pair (`+0.01022`); **C10** the lane reproduces astra to `3.1e-11`; **C11** the budget
  bound `>=` the witnessed class maximum `>=` the target. All four exit 0, so the checks are not rubber
  stamps that reject (or accept) everything.

## 8 · Not claimed

- **No gate word moves and nothing is adopted.** In particular, the NOT-EXCLUDED word is a statement about
  a **ceiling**, not a pass: no member of the family lands on 31.0%/60.5%, and the record's own
  construction misses both targets.
- **No new physics, no new field, no fit.** The 5.41 share, κ = 1/2 and L* stay FITTED; `α = 1.75` is the
  task's stated normalization; `1/η` is the record's own deposition scale.
- **DEFINITION A is not adopted** and no A-space number is graded (§2, P6 diagnostic only).
- No `a0(z)`, no ellipticity, no gas, no finite-aperture correction, no cluster/`X-COP` number, no HUD or
  LSB clause, no SPARC re-run, no Lean, no network (D9).
- The class maximum is a **witnessed lower bound** whose boundary is a solver tolerance (D7); the true
  maximum of the construction family is not established here.
- The `f = 1` construction itself is a **construction** (a record-supplied central charge profile), not a
  derivation from the action; the lane grades its reach, not its motivation.

## 9 · Open steps, named

1. **The `|p| < 1` cap is the binding constraint, and it needs its own lane.** The class maximum sits at
   `max|p| = 0.999996`; a solve that respects the cap exactly (a continuation or a boundary-layer method)
   would replace the witnessed `82.36%` with a proved maximum. The question is whether the record's
   grammar admits a charge concentrated at `s <= 0.065 r_M` at all.
2. **Which definition the record intends.** `G10c`'s estimator is DEFINITION B; its target is DEFINITION
   A. That is an owner-level question, and it decides whether the row is graded on `1 − F` or on
   `m2d/(1+m2d)`. This lane does not answer it.
3. **The deposition scale.** `1/η` is a construction choice (a 5.05 kpc Plummer scale). Either it is
   derived from the action, or the `f = 1` ceiling is a one-parameter statement and must be quoted as
   such.
4. **The `M_pred/M_E` deficit.** Every arm predicts 0.44–0.86 of the lensing mass. That is a separate,
   larger failure than the dark fraction, and it is what makes DEFINITION A unusable here.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
