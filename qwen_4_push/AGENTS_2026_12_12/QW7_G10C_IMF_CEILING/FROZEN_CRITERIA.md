# QW7_G10C_IMF_CEILING · FROZEN CRITERIA

Committed ALONE, before any script, number, capture or `.out` exists in this folder. Lane
`qwen_4_push/AGENTS_2026_12_12/QW7_G10C_IMF_CEILING/`. Nothing below may be changed after this
commit; every deviation lands in `DEPARTURES.md` with the number changed.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.

## 1 · The question

`G10c`'s graded target is a **PAIR**: Salpeter 31.0% and Chabrier 60.5714%, tied by the record's own
identity `f_Chab = 1 - (1 - f_Salp)/1.75` (α_IMF = 1.75). The record's ceilings — `f = 1` **41.89%**
and aperture **50.31%** — are quoted against the 60.5% **Chabrier** target while the model's
Chabrier arm (30.478%) lies BELOW the identity floor `1 - 1/1.75 = 42.857%` for any positive
Salpeter fraction. Recompute the ceiling from the record's own committed outputs and scripts, in
ONE IMF at a time and in the identity-consistent space, and decide whether the row's
"proved-impossible" word stands.

No new physics, no new field, no refit, no new postulate. The charge share 5.41, κ = 1/2 and L* stay
FITTED.

## 2 · Inputs (read-only; pinned by commit and sha256 in `SOURCES.md`)

- `qwen_4_push/AGENTS_2026_12_12/QW6_SLACS_SERSIC_IMF/` — `scripts/qw6ssi_common.py`,
  `scripts/qw6ssi_lens.py`, `QW6_SLACS_SERSIC_IMF_results.json`, `REPORT.md`, `DEPARTURES.md`.
  Imported read-only for (a) and as the estimator of record for the extended-baryon arms.
- `qwen_4_push/AGENTS_2026_12_12/QW5_MEMBER_VS_LENS/` — `scripts/qw5mvl_common.py` (the stored
  member, the record's projection and the `f_DM = m2d/(1+m2d)` estimator) and
  `QW5_MEMBER_VS_LENS_results.json` (the committed 1.096/1.142% member numbers).
- `astra_63_push/core/` — `test_core.py`, `results.json`, `RESULT.md`, `CRITERIA.md`. **This is the
  origin of the record's `f = 1` 41.89% and of the 81/161 aperture bound.**
- `qwen_4_push/AGENTS_2026_12_12/QW5_LENS_Q2/` — the `q2 < 0` member's `f_DM` (context only).
- `real_research/data/slacs_auger2009_lenses.tsv` — the committed Auger+2009 table,
  sha256 `d78d7627d6bbcc0789bde334ca607f760b40b5b7f8a1d04720eae8206f2d7b6d`, N = 70.
- `qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md` §2–§3; `IMPOSSIBILITY_SCOPE_2026_12_13.md`
  §2; `qwen_4_push/neon_suggestions/08_CLOSURE_SYNTHESIS_POST_WAVE6.md` §2 Path C2.
- Footings: canonical `a0 = 9.360324825027975e-11`, alt `a0 = 1.1312035414413022e-10 m/s^2`.
  **Never pooled.** IMF arms **never pooled.** Arms (spherical S / adiabatic contraction AC / `f = 1`
  central redistribution) **never pooled**.

## 3 · Definitions frozen here

**D1 — estimator space (DEFINITION B).** The record's estimator is
`f_DM(<R_E) = m2d(<R_E)/(1 + m2d(<R_E))`, where `m2d` is the projected dark mass inside `R_E` in
units of the total baryon mass `M_b`. Both the QW6 estimator (`qw6ssi_common.fdm_from_charge`) and
the astra core scan (`test_core.py`, `medians = x/(1+x)`) use exactly this. It is the dark share of
the **model's own aperture mass**.

**D2 — data space (DEFINITION A).** The datum is `f_DM,obs = 1 - F`, the stellar deficit of the
lensing mass `M_E` (Auger+2009). It is the dark share of the **observed** aperture mass.

**D3 — the identity.** With fixed `M_E`, fixed physical dark mass and `M_*,Salp = 1.75 M_*,Chab`,
`f_DM = 1 - M_*/M_E` gives `f_Chab = 1 - (1 - f_Salp)/1.75` **exactly**: the identity is a
DEFINITION-A relation. In DEFINITION B the same physical dark mass gives
`1/f_Salp = 1 + 1.75 (1/f_Chab - 1)` instead. Both forms are computed and printed; the frozen
identity is applied only where it is exact, and every conversion of a DEFINITION-B number is
reported as a **diagnosis of the definitional mismatch**, never as a physics number. The lane
adopts no new estimator: all quoted ceilings stay in the space their own script computed them in.

**D4 — what `f = 1` means, geometrically.** The whole fitted charge share **5.41 `M_b`** is placed
inside `L = 0.12 x_ta` as a Plummer cumulative of scale `1/η` normalized at `L`, with the balance
`h^2 u^2/(2(u+h)^2)` chosen to conserve `Q(L)`; the charge, the compensating shells and the debit at
`u > L` are unchanged. `f = 1` is therefore a **redistribution, not an addition**: the total charge
inside `L` equals `Q_stored(L)` at every `f`, and the saturating fraction is the **5.41 `M_b` cold
share** (the whole inner budget), not the aperture mass and not `M_E`. `f = 0` puts the same charge
in the spread-out balance term.

**D5 — the class.** The `f = 1` construction of `astra_63_push/core` over its six cells
(`c/m/p` × canonical/alt, 70 lenses, medians), plus — in the single-IMF ceiling — the record's own
law-charge arms: QW6 arm S (Sérsic `n = 2.5, 4, 6`, Hernquist) and arm AC (`z_form = 2/3/4`).
**Class-exit number (computed, not the ceiling):** if every unit of the 5.41 share sat inside `R_E`
(any profile, any concentration), `f_DM = 5.41/6.41 = 84.399%` — the budget bound. It is reported
beside the class ceiling so that "the ceiling is set by the concentration scale and the `|p| < 1`
cap, not by the charge budget" is a measured statement and not an assertion.

**D6 — the single-IMF ceiling.** For each footing and each IMF separately,
`C(IMF, footing) = max` over the record's own constructions of `f_DM(<R_E)`: max member of arm S,
arm AC at `z_form = 4`, and the `f = 1` ceiling. Targets: Salpeter `0.310`, Chabrier `0.605`,
identity `0.6057142857142858`.

**D7 — the identity floor.** For any `f_Salp >= 0`, `f_Chab >= 1 - 1/1.75 = 0.4285714285714286`.
A Chabrier-space `f_DM` below the floor has no non-negative Salpeter partner and is **not a physical
pair member**.

**D8 — word scale.** `MATCH` if `|gap| <= 0.05`; `GAP` otherwise; `INCONSISTENT` for a pair whose
identity residual exceeds the frozen band `0.05`; `KNIFE-EDGE` when a standing ceiling is below its
target by `<= 1.0` point (the construction's own freedom — frozen here as 1.0 point — exceeds the
margin).

## 4 · The decision rule (frozen from the dispatch)

1. **(a)** Verify the lane's committed Salpeter targets and arms against the captures: 19.932% (can) /
   22.365% (alt) arm S `n = 2.5`; 25.033% / 26.913% arm AC `z_form = 4`; and Chabrier 27.606% /
   30.478%.
2. **(b)** Recompute the maximum reachable `f_DM(<R_E)` in the `f = 1` class **in the same Salpeter
   space**, the aperture bound, and the record's 41.89%/50.31% in **the IMF they actually belong to**;
   if 41.89% is Chabrier-space, convert it by the identity and compare to 31.0%.
3. **(c)** If the Salpeter-space ceiling `>= 31.0%` (or the Chabrier ceiling `>= 60.5714%`
   identity-consistently) → **NOT-EXCLUDED**, and the "proved-impossible" claim falls at this row.
   If `< 31.0%` → the ceiling stands at the computed number and the SLACS miss is the honest distance.

Headline word, in this fixed order:

- **INCONSISTENT** if the record's quoted ceiling pair fails the identity band (|residual| > 0.05):
  the quoted 1.444x/1.203x margins then may not be used to decide the row.
- **NOT-EXCLUDED** if, after the recomputation, `C_Salp >= 0.310` on either footing, or the
  identity image `1 - (1 - C_Salp)/1.75 >= 0.6057142857` on either footing.
- **EXCLUDED** if `C_Salp < 0.310` on **both** footings by **more than 1.0 point**.
- **CEILING-REDONE** if `C_Salp < 0.310` but within 1.0 point (the ceiling stands at the computed
  number; the row's exclusion survives as `KNIFE-EDGE`, and the SLACS miss is the honest distance).

The headline is reported together with the INCONSISTENT finding when both apply: the record's
quote is withdrawn in the same line as the new number.

## 5 · The computations, frozen in order

- **P1 controls** (`scripts/qw7ic_controls.py`): K1–K6 below.
- **P2 `f = 1` ceiling, two independent routes** (`scripts/qw7ic_ceiling.py`):
  (i) re-run `astra_63_push/core/test_core.py` unchanged and compare its JSON with the committed
  `astra_63_push/core/results.json`; (ii) rebuild the same `f = 1` construction in this lane and
  project it with the lane's own projector (`qw5mvl_common.m2d_dim`, a different quadrature path
  from `test_core.py`'s `cylinder`), per IMF and per footing, over the 70 lenses.
- **P3 the identity bookkeeping table**: every ceiling and target converted in both definitions,
  with the residuals and the floors.
- **P4 the aperture bound** (`81/161`): re-derived from its own frozen arithmetic and ranks, and
  re-derived in DEFINITION A; the two answers printed side by side.
- **P5 the verdict**: D6/D8 and §4.
- **P6 twins** (`scripts/qw7ic_twins.py`, `twins/`).

## 6 · Thresholds — fixed before any number is seen

- **K1** QW6 reproduction: `|measured - committed| <= 5e-5` for each of the six medians named in §4(a)
  (they are committed at 5 decimals).
- **K2** member: `|f - 0.010964| <= 1e-6`, `|f - 0.011424| <= 1e-6` (Chabrier can/alt) and
  `|f - 0.006249| <= 1e-6`, `|f - 0.006512| <= 1e-6` (Salpeter can/alt) — committed at 6 decimals.
- **K3** astra reproduction: every `dark` median in `astra_63_push/core/results.json` reproduced to
  `<= 5e-5` absolute, and the `admissible` flag identical for all 30 cases.
- **K4** independent projector: `|own - astra| <= 1e-5` for all 12 (cell × IMF) `f = 1` medians.
- **K5** aperture-bound arithmetic: `81/161 = 0.5031055900621118` to `1e-15`; the rank pair
  (`(c/s)^4 = 10`, same lens name, `Δlog10 M = 0.25`) to `1e-12`.
- **K6** identity: `|1 - (1 - 0.310)/1.75 - 0.6057142857142858| <= 1e-15` and `|0.605 - 0.6057142857142858| <= 1e-6`;
  floor `1 - 1/1.75 = 0.4285714285714286` to `1e-15`.
- Identity band: `0.05` (QW6's frozen band). `f = 1` admissibility: `max|p| < 1`, `min` interior
  density `> 0`, `min dQ >= 0` — the astra frozen gates, reused unchanged.

## 7 · Twins — each MUST fail on content (exit 1 when its gate fires)

- **T1 — swap the IMF without applying the identity.** Feed the consistency check the pair
  `(f_Chab, f_Salp) = (0.3019, 0.4189)` — the two arms with their labels exchanged. The check must
  return `INCONSISTENT`; a naive direct comparison of the two numbers (no identity) must return
  `MATCH`, so the twin fires **because the identity was skipped**, not because of the labels.
- **T2 — `f = 1` with an unconcentrated profile.** Force `f = 1` but set the Plummer scale to `L`
  (the whole inner region, no concentration). The ceiling must be **low** (`<= 0.20` Salpeter), not
  `1.0`, and must be strictly below the concentrated `f = 1` value.
- **T3 — the Chabrier arm 30.478% treated as physical.** The identity-floor check
  (`f >= 0.4285714285714286` for any non-negative Salpeter fraction) must reject it, and the
  identity conversion must return a **negative** Salpeter fraction.

Each twin exits `1` when caught and `0` when it survives; `T0` requires all three to exit `1`.

## 8 · Controls — each MUST pass

- **C1** K1; **C2** K2; **C3** K3; **C4** K4; **C5** K5; **C6** K6.
- **C7** the record's 41.89%/50.31%: reproduced from the astra committed `results.json` and printed
  **with the IMF label the scan actually uses** (Chabrier / Salpeter per column). The control passes
  on reproduction; whether the quoted margin is usable is a **finding** decided in P3, not a control
  failure.
- Every control row is carried into `QW7_G10C_IMF_CEILING_results.json` under `controls`.

## 9 · Pre-registered word possibilities

`CEILING-REDONE`, `NOT-EXCLUDED`, `EXCLUDED`, `INCONSISTENT` — decided only by §4 on numbers
printed by the committed scripts. No word moves a gate word; this lane is information only.

## 10 · Non-claims (frozen)

- This lane grades the **SLACS half** of `G10c` only. `QW6_GATE_SCOPE` (`fca8f30938`) recorded
  `G10c`'s deciding numbers as the **HUD** endpoints (0.185/0.223 dex, 0.322/0.359 medians) and
  SLACS as "a different test"; the LSB clause is untouched here. **No ceiling computed here can
  move `G10c`'s word.** That is stated in every report of this lane.
- No adoption of any estimator, profile, identity reading or ceiling; no record file edited; no
  sibling lane edited; no Lean; no network.
- The DEFINITION A/B mismatch is reported as a finding only; the lane does not adopt A, does not
  re-grade the record in A, and does not claim a pass in A.
- The `f = 1` ceiling is a statement about the frozen construction (its concentration scale `1/η`
  and the `|p| < 1` cap), not about a variational maximum over all charge profiles; the budget bound
  of D5 is printed beside it precisely so the difference is visible.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
