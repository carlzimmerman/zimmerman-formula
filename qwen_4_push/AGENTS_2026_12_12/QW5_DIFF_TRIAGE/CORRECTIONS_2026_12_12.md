# QW5_DIFF_TRIAGE — CORRECTIONS DOSSIER, 2026-12-12

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_DIFF_TRIAGE/`. Protocol frozen alone first at
`94caa046c8` (`FROZEN_CRITERIA.md`, sections 1–7). Inputs: `QW5_VERIFY_NUM/VERIFY_REPORT.md`
and `verify_results.json` (7 DIFFs in 6 findings F1–F6, 5 notes N1–N5). Every owner lane was
read read-only; every rerun was made in a byte-identical scratch copy **outside** the
repository. No owner-lane file, REPORT, capture or results JSON was edited. This dossier is
the correction record; the owner lanes remain append-only.

**Result: ALL SIX CLASSIFIED — 2 TYPO, 2 PRECISION, 1 STALE, 1 REAL. Seven numeric DIFFs
resolved; five notes confirmed. One REAL discrepancy (F4) is flagged for the owner. No gate
word changes: every affected number sits inside its threshold, is a descriptive cell, or is
prose whose FAIL stands.**

| id | lane | reported | authoritative | class |
|---|---|---|---|---|
| F1 | QW4_A4_HUD_JOIN | 63-hex digest `…758233a7cb…` | 64-hex `…7582333a7cb…` | **TYPO** |
| F2 | QW4_LENSING_HALF | 3.14e-12 | 3.150480e-12 (3.15e-12) | **PRECISION** |
| F3 | QW4_LENSING_HALF | -4.643001e-02 | -4.6430001468e-02 (-4.643000e-02) | **PRECISION** |
| F4 | QW4_LENSING_HALF | 8.680050e-11 ; 1.55649834e+08 | **4.9106899387e-11 ; 88058024.4227** | **REAL** |
| F5 | QW4_A1_CENTRES | 4.91e-3 | 4.795651e-3 (4.80e-3) | **TYPO** |
| F6 | QW4_BOLTZ | 8.9 at Nk=60/L=300 | fresh 77.31 at that setting; 76.68 committed | **STALE** |

The classifications in one line: **F1/F5 transcribe the wrong characters; F2/F3 mis-round a
correct measurement; F6 quotes an unbacked, superseded sensitivity figure; F4 is the one
genuine REPORT-vs-run numeric discrepancy** — the REPORT's canonical 30 kpc K4(v) cell has
never been produced by any committed state of the lane.

## 1. Authority rule applied

Primary authority is the owning lane's **committed `.out` capture produced by the committed
script**, plus `<LANE>_results.json`. The REPORT is authoritative only where both are silent.
Every number below is quoted with its file and line/key. All reruns were made from
byte-identical copies; the committed LENSING capture, for example, reproduced with
`diff qw4_lensing_num.out _fresh_num.out` = **0 lines**.

## 2. F1 — QW4_A4_HUD_JOIN, A4-09: TYPO (one hex digit dropped)

**Authoritative value:** `f56e02b827c6dcd06bed96c8fd1afd6092270d14b7582333a7cb1e29f080d049`
(64 hex characters).

- `join_qw4_a4.out:93` prints `sha256(FRD1SET) : f56e02b827c6dcd06bed96c8fd1afd6092270d14b7582333a7cb1e29f080d049 (prefix f56e02b827c6dcd0)`.
- `QW4_A4_HUD_JOIN_results.json:69` stores the same string under `frd1set`; line 70 stores the prefix.
- Independent recomputation: `sha256("FRD1SET:AGC121790,AGC189096,AGC198477,AGC226721,AGC238961,AGC238984,AGC242019,AGC258576")` = the 64-character string above.
- The REPORT's string is **63 characters**. It shares the first 47 characters, then has `a` where the run has `3`: one `3` is missing at position 47 (`…14b758233a7…` vs `…14b7582333a7…`). Every lane scratch log (`_scratch/run1.log:89`, `run3.log:92`, `run4.log:92`) and the verification copy carry the 64-character form.

**Exact correction** — `QW4_A4_HUD_JOIN/REPORT.md` §2, bullet “The frozen matched set” (line 60):

- old: `` `f56e02b827c6dcd06bed96c8fd1afd6092270d14b758233a7cb1e29f080d049` ``
- new: `` `f56e02b827c6dcd06bed96c8fd1afd6092270d14b7582333a7cb1e29f080d049` ``

No join number, threshold or word depends on it; the prefix and the empty-pair hash
(`e3b0c442…`, A4-10) were already correct.

## 3. F2 — QW4_LENSING_HALF, LENS-04: PRECISION (last-digit mis-rounding)

**Authoritative value:** `3.150480e-12` (`K2d_gamma_identity`).

- `qw4_lensing_num.out:48`: `K2d_gamma_identity measured = 3.150480e-12 <= 1.000000e-10 -> PASS`.
- `qw4_lensing_num.json` key `K2d_gamma_identity.measured` = `3.1504798769788067e-12`.

At the REPORT's three significant figures, 3.150480e-12 rounds to **3.15e-12**, not 3.14e-12.
Threshold 1e-10 PASSes either way; no twin or gate uses the printed digits.

**Exact correction** — `QW4_LENSING_HALF/REPORT.md` §2, ray-geometry table, K2d row (line 98):

```text
old: | K2d shear identity | `gamma_t = DeltaSigma/Sigma_crit = Sigma_bar/Sigma_crit - kappa` | 3.14e-12 | <= 1e-10 | PASS |
new: | K2d shear identity | `gamma_t = DeltaSigma/Sigma_crit = Sigma_bar/Sigma_crit - kappa` | 3.15e-12 | <= 1e-10 | PASS |
```

## 4. F3 — QW4_LENSING_HALF, LENS-22: PRECISION (spurious final digit)

**Authoritative value:** `-4.6430001468e-02`, i.e. **-4.643000e-02** at the REPORT's 7
significant figures.

- `qw4_lensing_MUTATE.out:42`: `canonical kappa_exc = -4.6430001468e-02 ; predicted -Lambda_nd D_eff L/3 = -4.6430001468e-02 ; ratio = 1.000000000000`.
- `qw4_lensing_MUTATE.json` `twins/M1b_mismatched_flip_canonical`: measured `-0.04643000146768926`, predicted `-0.046430001467690274`.

Both round to -4.643000e-02; the REPORT prints -4.643001e-02 in **both** numeric columns of
the row. The alt row (-6.781066e-02) matches its capture and is not changed. The twin is
caught against its 2.3e-14 threshold either way.

**Exact correction** — `QW4_LENSING_HALF/REPORT.md` §6, MUTATE table, M1b row (line 245):

```text
old: `-Lambda_nd D_eff L/3` = -4.643001e-02 / -6.781066e-02 | -4.643001e-02 / -6.781066e-02
new: `-Lambda_nd D_eff L/3` = -4.643000e-02 / -6.781066e-02 | -4.643000e-02 / -6.781066e-02
```

The prose in §4 (“the split: `Phi_bg` alone gives `-4.6430e-02`”, line 143) is already at a
coarser precision and is not wrong.

## 5. F4 — QW4_LENSING_HALF, LENS-35/LENS-38: **REAL** (flagged for the owner)

### 5.1 Verdict in one paragraph

The K4(v) block in `qw4_lensing_num.py` computes the record's Λ→0 ESD for the law halo plus
the central point baryon at M_b = 1e11. Its committed capture prints, for canonical R = 30 kpc,
**4.910690e-11 m/s² and 88058024.422708 Msun/kpc²**. The REPORT's §5 Control (3) table prints
**8.680050e-11 and 1.55649834e+08** — a uniform factor **1.767582581759** in both columns.
The rerun is **not** wrong: it reproduces the committed capture byte-for-byte, is stable in
quadrature and projection depth, and agrees with SRH1R's independent model. The REPORT cell is
**not stale in the commit sense either**: the `.out` at every commit that carries it
(b81e486ac3 and 1bf3e351ac, and the 8868a98052 tree) prints 4.910690e-11, and the only script
change between b81e486ac3 and HEAD is the appended termination print. No committed state,
setting, footing, radius or documented profile variant produces 8.680050e-11. **This is a
genuine REPORT-only number — a REAL discrepancy.** It changes no gate word because K4(v) is a
descriptive table cell and no PASS/FAIL check consumes it, but the owner should correct it.

### 5.2 The six rows at full precision (canonical and alt, v never pooled)

| footing v | R (kpc) | 4G DeltaSigma (m/s²) | DeltaSigma (Msun/kpc²) | REPORT | status |
|---|---|---|---|---|---|
| canonical | 30 | 4.9106899386628256e-11 | 88058024.42270793 | 8.680050e-11 ; 1.55649834e+08 | **DIFF, REAL** |
| canonical | 100 | 1.2342982908200522e-11 | 22133319.430779397 | 1.234298e-11 ; 2.21333194e+07 | MATCH |
| canonical | 300 | 3.907653461081925e-12 | 7007166.980799633 | 3.907653e-12 ; 7.00716698e+06 | MATCH |
| alt | 30 | 5.27858173941185e-11 | 94655025.1659666 | 5.278582e-11 ; 9.46550252e+07 | MATCH |
| alt | 100 | 1.3474718042757316e-11 | 24162736.098572023 | 1.347472e-11 ; 2.41627361e+07 | MATCH |
| alt | 300 | 4.285749522424585e-12 | 7685165.238065041 | 4.285750e-12 ; 7.68516524e+06 | MATCH |

Ratio reported/rerun: **1.767582581759** (4G column), **1.767582625438** (DeltaSigma column).
The ratio is identical in both columns, so it is a single amplitude rescale, not two
independent slips.

### 5.3 State dependence on v (footing)

- Both footings were recomputed separately and never pooled. The alt row at 30 kpc is
  5.2785817394e-11 / 94655025.1660, which the REPORT already prints correctly.
- The canonical/alt ratio at 30 kpc is 1.074917, not 1.76758. The reported number is **not** a
  footing mix-up.
- The implied uniform amplitude is **M_b = 1.767582582e11 Msun** (the ESD is exactly linear
  in M_b for this profile+core construction). No hypothesis in the lane uses that mass; H9
  and `MB = 1e11` fix M_b = 1e11.

### 5.4 State dependence on radius

`4G DeltaSigma(R)` on a dense canonical scan:

| R (kpc) | 5 | 10 | 15 | 16 | 17 | 18 | 19 | 20 | 25 | 30 | 40 | 50 | 100 | 300 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 4G (m/s²) | 7.718e-10 | 2.318e-10 | 1.246e-10 | 1.135e-10 | 1.042e-10 | 9.614e-11 | 8.922e-11 | 8.318e-11 | 6.190e-11 | 4.911e-11 | 3.460e-11 | 2.665e-11 | 1.234e-11 | 3.908e-12 |

The reported 8.680050e-11 is reached at **R = 19.384954 kpc**, not at 30 kpc. 19.385 kpc is
not a radius used anywhere in the lane, the freeze or the record's table (the table's grid is
30/100/300 kpc). The nearby values (19 kpc: 8.922e-11; 20 kpc: 8.318e-11) bracket it, so the
report value is not a rounding of a 30 kpc evaluation at any precision.

### 5.5 Other state tests

- **Quadrature n:** 96, 192, 384, 768, 1536 all give 4.910689938663e-11 to 15 digits — not a
  quadrature artifact.
- **Projection depth umax:** 1e2 … 1e7 r_M gives 4.9106749e-11 … 4.91068994e-11 — not a
  truncation artifact.
- **Historical script/capture state:** `git show b81e486ac3:…/qw4_lensing_num.out`,
  `8868a98052:…`, `1bf3e351ac:…` all print 4.910690e-11 / 88058024.422708. The only diff
  b81e486ac3→HEAD in `qw4_lensing_num.py` is the appended termination print; the lib differs
  only by the appended comment. So there is no earlier committed K4(v) that produced
  8.680050e-11.
- **Independent model:** SRH1R's own `srh1r_model.dsig_exact` for
  `layout(1e11, 0.3, "canonical", ("one1", 1e8))` at 30 kpc gives
  **8.80576748e7 Msun/kpc² = 4.910670e-11**, agreeing with the lane's block to ~4e-6 relative.
  The lane's rerun is therefore consistent with the record's own model, not just with itself.
- **Profile variants:** dropping the −1/2, using `sqrt(1+x²)−1`, an NFW-like profile, and the
  SRH1R `set` case at f ∈ {0.3, 0.5, 0.7, 0.8, 0.9, 0.95, 0.99} were tried; none gives
  8.680050e-11 (the `set` case tops out at 6.28e-11 at f = 0.5).
- **Repo-wide occurrence:** the exact values `8.680050e-11` and `1.55649834e+08` occur nowhere
  in the repository except `QW4_LENSING_HALF/REPORT.md:228` (case-sensitive scan over
  .md/.out/.json/.py/.txt). The bare token `8.680050` appears only as a substring of unrelated
  numbers in unrelated result files (e.g. `18.680050420181363` in a 2026-10-22 rebuild JSON),
  never as this quantity.

### 5.6 Exact correction — REPORT §5, Control (3) table, canonical row, 30 kpc cell (line 228)

- old: `| canonical | 4GDeltaSigma = 8.680050e-11 ; DeltaSigma = 1.55649834e+08 | 1.234298e-11 ; 2.21333194e+07 | 3.907653e-12 ; 7.00716698e+06 |`
- new: `| canonical | 4GDeltaSigma = 4.910690e-11 ; DeltaSigma = 8.80580244e+07 | 1.234298e-11 ; 2.21333194e+07 | 3.907653e-12 ; 7.00716698e+06 |`

Full-precision values for any machine-readable record: `4.9106899386628256e-11` and
`88058024.42270793` (`QW4_LENSING_HALF_results.json`
`record_4GDeltaSigma.canonical["30 kpc"]`). The surrounding sentence (“These are the
record's Λ→0 weak-lensing values for this halo”) remains true after the fix; the alt 30 kpc
cell and both other canonical radii are already correct and are not touched.

## 6. F5 — QW4_A1_CENTRES, A1-01: TYPO (wrong row’s digits + exponent)

**Authoritative value:** `4.795651162819992e-3`; the `.out` prints `4.80e-03`.

- `a1_numbers.out:14`: `canonical  X-COP          12     1.6448     1.6400   4.80e-03 PASS` — the maximum of the 16-row C0 table.
- `a1_numbers.json` `C0.rows[4].abs_diff` = `0.004795651162819992` (canonical X-COP).
- The alt SLACS row is `4.91e-04` (`a1_numbers.out:20`; JSON `0.0004905351163446703`) — six times smaller. The REPORT's `4.91e-3` combines that row's digits with the true maximum's exponent.

**Exact correction** — `QW4_A1_CENTRES/REPORT.md` §8, checks table, C0 row (line 212):

- old: `16/16 printed values reproduced; worst \|diff\| 4.91e-3`
- new: `16/16 printed values reproduced; worst \|diff\| 4.80e-3 (4.795651e-3; X-COP canonical)`

Threshold <= 5e-3: C0 still PASSes. The commit message for b81e486ac3 also says “worst
4.9e-3”; commit messages are history and are not edited — the REPORT is the live record.

## 7. F6 — QW4_BOLTZ, BOLTZ-24: STALE (unbacked sensitivity quote)

**Finding:** the sentence “8.9 at Nk=60/L=300” appears in `QW4_BOLTZ/REPORT.md:21` and
`QW4_BOLTZ/DEPARTURES.md:70` (D10). It has no committed capture and no frozen command.

**What the committed code actually does:**

- `checks.out:1` records the committed settings: `prod Nk=80 L=350; high Nk=140 L=500` — the
  `--fast` branch of `qw4_boltz_checks.py` (lines 111–114).
- `checks.out:14` prints `level 9.504e-09 … ratio 76.68 … T0 = -0.239`, so the 76.7 half of
  the REPORT sentence is correct and committed.
- A fresh run of the **committed** solver at the named setting Nk=60/L=300, tcl=2.0,
  dtmax=0.2 gives **L1 ratio 77.3142** (flatness 1.168, level 9.582e-09), not 8.9. The
  committed Nk=80/L=350 run in the same script gives 76.6828 (the control reproduces).
- The pre-D10 sign (scratch-only) gives 83.0953 at Nk=60/L=300 and 82.4195 at Nk=80/L=350 —
  the 82.4 in D10 is reproduced, but 8.9 is not a pre-D10 value either.
- A settings scan tcl ∈ {2.0, 6.0} × dtmax ∈ {0.5, 0.2, 0.1} at Nk=60/L=300 produced no 8.9
  (ratios 76.47–116.5 where finite, and two divergences).
- **No committed `.out` or JSON contains 8.9 for this quantity.**

So the quoted 8.9 is a superseded/unbacked intermediate figure, and the “resolution-dependent”
claim it supports is false at the committed settings (77.31 vs 76.68 is a 0.8% difference,
not a factor 8.6). The L1(b) FAIL itself — 76.7 against the 25% line — is untouched.

**Exact correction** — `QW4_BOLTZ/REPORT.md` “First kill” paragraph (line 21):

- old: `The ratio is also resolution-dependent (8.9 at Nk=60/L=300, 76.7 at Nk=80/L=350), which is itself part of the FAIL.`
- new: `The ratio is 76.68 at the committed setting (Nk=80/L=350, checks.out); a fresh Nk=60/L=300 run of the same committed script gives 77.31, so the previously quoted 8.9 at Nk=60/L=300 is withdrawn (no committed capture; not reproducible).`

And append (do not rewrite) an erratum to `QW4_BOLTZ/DEPARTURES.md` D10 (line 70):

> **D10 erratum (QW5_DIFF_TRIAGE 2026-12-12).** The “8.9 at Nk=60/L=300” figure is not
> reproducible: a fresh run of the committed solver at that setting gives L1(b) ratio 77.31
> (pre-D10 sign: 83.10), and no committed capture contains 8.9. The committed setting
> remains Nk=80/L=350 (`checks.out`, ratio 76.68). The FAIL is unchanged; only the
> resolution-sensitivity sentence is withdrawn.

If the owner wants a resolution table on the record, it must first commit a capture of the
Nk=60/L=300 run; until then the quoted sensitivity figure does not exist on the record.

## 8. The five non-numeric notes (confirmed, no gate word moved)

### N1 — QW4_BOLTZ: invocation ambiguity (`--fast` vs default). CONFIRMED (documentation defect)

`checks.out:1` says `prod Nk=80 L=350; high Nk=140 L=500`, i.e. the `--fast` branch.
`qw4_boltz_checks.py:111–114` sets the **default** to Nk=120/L=500 (high 240/800) and only
`--fast` to 80/350, 140/500. `FROZEN_CRITERIA.md` §9 lists the command **without** the flag,
so the frozen command as written does not reproduce the committed capture (QW5_VERIFY_NUM's
default rerun: C1 177.0, l_peak 234, L1 ratio 76.80, M1 1.40). **Fix:** append a DEPARTURES
D11 / SOURCES note recording `python3 qw4_boltz_checks.py --fast` as the realized command.
No number changes.

### N2 — QW4_HCK1_JUNCTION: C2 print says 16×2×4 = 128. CONFIRMED (script print defect)

`GRID = dict(a=[2], Hl=[2], Ht=[1], gam=[2], P0=[2], A0=[2], Q0=[2])` has 7 keys but `Ht`
carries one value, so the product is **2·2·1·2·2·2·2 = 64 states**; ×2 eta ×4 s-corners =
**512 points**. `qw4_counts.json` confirms: 128 C2 state-eta keys × 4 = **512 points**; the
total 5,580 + 512 + 32 = **6,124** is right. The script's docstring (line 3), the section
banner (line 108) and the summary line (line 124) all say 16/128. **Fix:** line 3
“C2 (16 binary-corner states” → “C2 (64 binary-corner states”; line 108 “== C2: 16
binary-corner states” → “== C2: 64 binary-corner states”; line 124 “states 16 x 2 eta x 4
points = 128” → “states 64 x 2 eta x 4 points = 512”. The REPORT's own C2 row already says
64 states / 512 points and needs no change.

### N3 — QW4_HCK1_JUNCTION: fresh captures lack the termination line. CONFIRMED (capture convention defect)

The six scripts carry the wave line only as a source comment (e.g. `qw4_verify.py:150`).
A fresh scratch run of `qw4_verify.py` ends `done 6.2 s` with no termination line; the
committed `qw4_verify.out` ends with the line (same for `qw4_counts.out`, `qw4_kl.out`,
`qw4_mutate.out`). Byte diffs are confined to the line plus timing. **Fix:** print the line
at the end of each script (a shared constant in `qw4_core.py` called by the four drivers) and
regenerate the `.out` files; or state in `SOURCES.md` that the committed captures were
post-processed to append it. No number affected.

### N4 — QW4_BOLTZ: REPORT open-step 3 says C1 = 233. CONFIRMED (STALE prose)

`checks.out:19` prints `C1 … TT 228.142`; `QW4_BOLTZ_results.json` `C1.TT` =
`228.14231658310962`; `REPORT.md:108` already says 228.1; D10 records 233.2 → 228.1. The
open-step sentence is pre-D10 residue. **Fix:** `REPORT.md` line 144 `C1 = 233 is dominated
by the tau_tc line` → `C1 = 228.1 is dominated by the tau_tc line`. The FAIL stands.

### N5 — QW4_GRID_RATIONALS: interval-width provenance. CONFIRMED (provenance note, no number moved)

The committed results JSON carries 60-digit `lo`/`hi` strings under `six_cases[*].bounds`.
Parsing them at full precision gives a maximum composite width **1.2819193287315497346e-34**
(at `p|canonical`, quantity `h`) and per-case maxima 1.268740e-34 (c canon), 1.256227e-34
(m canon), 1.281919e-34 (p canon), 1.248221e-34 (c alt), 1.239168e-34 (m alt), 1.257116e-34
(p alt). These reproduce the uncommitted `_scratch_widths.out`'s rounded 1.269/1.256/1.282/
1.248/1.239/1.257e-34. The REPORT's “1.3e-34” is therefore correct and supported by the
committed JSON. **Fix (provenance only):** cite the exact `1.281919e-34 (max hi-lo over the
committed results-JSON bounds)` in `REPORT.md` §2 line 52 and, if the per-case table is to be
quoted, commit a small widths-regeneration script/capture. Note: QW5_VERIFY_NUM's N5 text
says “1.253e-34”; **no current committed or scratch value equals 1.253e-34** — the actual
per-case values are those listed above. The substantive point (the table lives only in
uncommitted scratch) stands.

## 9. Adjacent observation (not one of the six)

`QW4_BOLTZ/REPORT.md:17` prints `T0 = -0.231`, while `checks.out:14` and the results JSON
give `T0 = -0.23923311762348484` (and QW5_VERIFY_NUM's BOLTZ-14 rerun matched -0.239). This
looks like an additional last-digit typo/stale value in the same paragraph as F6. It is
flagged to the owner but is **not** counted in the six findings and changes no word.

## 10. What changes, and what does not

- **Changes in the record (recommended, owner-applied):** the F1 hash string; the F2 K2d
  digits; the F3 M1b digits; the F4 canonical 30 kpc cell; the F5 C0 worst-diff digits; the F6
  sentence and D10 erratum; the N1 command note; the N2 print strings; the N3 termination
  print; the N4 open-step C1 value; the N5 width citation.
- **Does not change:** every lane word, every threshold, every PASS/FAIL verdict, every twin
  and control tally, and every gate word. F2 (threshold 1e-10), F3 (twin still caught), F5
  (threshold 5e-3), F6 (L1(b) already FAIL) are all inside their existing outcomes; F1 is a
  quoted handle; F4 is a non-gated descriptive cell. No footing is pooled; no number is
  refitted; kappa = 1/2, 5.41 and L* remain FITTED.
- **No owner file was edited by this lane.** `git status` over the six owner lanes shows no
  tracked change attributable here.

## 11. How to rerun this dossier

- F1: `python3 -c "import hashlib; print(hashlib.sha256(b'FRD1SET:AGC121790,AGC189096,AGC198477,AGC226721,AGC238961,AGC238984,AGC242019,AGC258576').hexdigest())"` and compare with `join_qw4_a4.out:93` and `REPORT.md:60`.
- F2/F3: `python3 qw4_lensing_num.py` and `python3 qw4_lensing_MUTATE.py` in a scratch copy; read `K2d_gamma_identity.measured` and `twins/M1b_mismatched_flip_canonical`.
- F4: `triage_f4_k4v.py` (committed with this dossier) prints the six-row table, the radius scan and the reported/rerun ratio from the owner lane's own lib, read-only.
- F5: `python3 a1_numbers.py` in a scratch copy; read `C0.rows` and take the maximum `abs_diff`.
- F6/N1/N4: `head -1 checks.out`, `grep 'T0\|C1' checks.out`, and `qw4_boltz_checks.py:111–114`; the Nk=60/L=300 rerun is a two-line instrumentation of `qw4_boltz_solve.run_one` plus the L1 block of `qw4_boltz_checks.py` (procedure in §7).
- N2/N3: count `qw4_counts.json` C2 keys ×4; fresh-run any HCK1 driver and inspect the tail.
- N5: parse `six_cases[*].bounds` as Decimal and take max `hi-lo`.

## 12. Sources read (read-only, with commit pins)

| lane | criteria | content / follow-up commits |
|---|---|---|
| QW4_A4_HUD_JOIN | d7b4da9e38 | 5171ce2761, 5aab505633, c6182c0ea7, 10b1fea78a |
| QW4_LENSING_HALF | ffa1ba7e3b | b81e486ac3 (content), 8868a98052 (D11), 1bf3e351ac (formatting) |
| QW4_A1_CENTRES | 50ee7d60ea + 68ce4d20cb | bf55ad6d76, b81e486ac3, c891713b21, 4e3b3e9501, e4cbd3dcf3 |
| QW4_BOLTZ | 5ba9fee1a1 | 849698cc47 (result), 321eb6f521 (D10), a262e77fd9 (wording) |
| QW4_HCK1_JUNCTION | 5bb5e36a80 | 19fd6ec222 (result), c85fac41c6 (reorder), 2f6f6a8837 (V4 addendum) |
| QW4_GRID_RATIONALS | bb63a7af59 | 9196320f9c |

Verification inputs: `QW5_VERIFY_NUM/VERIFY_REPORT.md`, `QW5_VERIFY_NUM/verify_results.json`
(result commit 9c9bde875d, criteria 6ca538438f). This lane's criteria commit: `94caa046c8`.
All reruns and instrumentation are scratch-only (outside the repository); no absolute repo
path appears in this dossier.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
