# RHOC1 — the seventeen-row gate card read on the critical-density footing (frozen criteria)

Date: 2026-12-21. Read-only regrade lane. Committed alone, before any lane-level source number
is pinned and before any script is written. Information only: adopts nothing, changes no gate
word, edits no frozen criterion. κ = ½, the cold share 5.41 and L* = 24 pc are FITTED. The two
footings are never pooled. Nothing here says the data favour the framework.

## 0. What was seen before this file was frozen (disclosure)

Seen: the card's printed words and numbers in `README.md` lines 12-28; `FINAL_CLOSURE_2026_12_12.md`
§1, §2, §42 and §50 (`qwen_4_push/AGENTS_2026_12_12/`); the flagship's Sec. 2.1 footing table and
Sec. 7.2 gate table (`deepseek_push/another_kappa_attempt/paper/kappa_half_flagship_2026.tex`,
lines 225-250 and 984-1033); `README.md` line 290 (route E, alt footing fails the SPARC Υ line,
0.47); `STANDING.md` line 246 (old ρ_crit "P3" footing needs β = 0.21, excluded at ≈ 8σ) and line
574 (footing definitions); the A78 report §3 (`deepseek_push/DS_FINAL_2026_10_21/A78_beta_closure/
report.md`); the one-line subjects of commits A0ZB1 (96469343d8) and JOINTS J1 (912e2cfa81).
Not yet opened: any source lane behind a card row.

## 1. Definitions

- **Critical-density footing (CDF):** a₀ = ½ c √(G ρ_crit), ρ_crit = 3H₀²/(8πG), H₀ = 67.4 km/s/Mpc,
  1 Mpc = 3.0856775814913673e22 m, c = 299 792 458 m/s. G cancels: a₀ = ½ c H₀ √(3/(8π)).
- **Alt footing:** the record's alternative footing as defined in the flagship's footing table
  (Ω_Λ = 1, H_Λ = 2.184285241e-18 s⁻¹, a₀ = 1.131203541e-10 m/s²) and in `STANDING.md` line 574
  ("alternative ρ_total").
- **Canonical footing:** Ω_Λ = 0.6847, a₀ = 9.360324825e-11 m/s².

## 2. Q0 — is the alt footing exactly the CDF?

Computed in SI from §1 alone (no record number used as input). The answer is **YES** iff
|a₀(CDF) / a₀(alt, printed) − 1| ≤ 1e-9 AND the record's own definition of the alt footing sets
ρ = ρ_total = ρ_crit (Ω_Λ = 1, or ρ_DE + ρ_m with Ω_m = 1 − Ω_Λ); otherwise **NO**, with the
difference printed. A cross-check reproduces the canonical value from Ω_Λ = 0.6847 the same way.

## 3. Q1 — per row, the alt number, its frozen line and the word on the alt footing alone

For each of the seventeen rows (G0b, G1, G2, G3, G4, G5, G6, G7, G8, G9, G10c, G11a, G12, G13a,
G14, G15, G16):

1. **Pin** the alt-footing number and the canonical number by file path and line (or JSON key)
   in the source lane the card cites, and pin the frozen line by file path and line of the frozen
   criterion that grades the row.
2. **Word on alt alone:** apply that frozen line to the alt number only. Words: PASS, FAILS,
   NOT DECIDED (the frozen text's own undecided outcome). A row whose graded quantity does not
   contain a₀ (structural rows) gets the same word on both footings, marked FOOTING-FREE, with
   the reason pinned.
3. **Margin:** the signed distance from the frozen line in the row's own units, positive on the
   pass side, per footing; where the frozen line is a ratio or a sigma count, the margin is in
   those units. Where the record prints no per-footing number, the margin cell reads NOT PINNED
   and the row's alt word is the record's printed word only if the record's text states it holds
   on both footings; otherwise the alt word is NOT PINNED.
4. **Authority:** the record's printed per-footing word is taken as given; this lane re-derives it
   from the pinned number and the pinned line and reports any disagreement as a DISCREPANCY. A
   DISCREPANCY changes no word.
5. Read-only: arithmetic on pinned numbers is allowed (margins, ratios); no model is re-run, no
   new datum is read, no download.

**Count:** the number of rows whose alt word is PASS. G13a counts as a PASS only if its alt Z
meets |Z| ≤ 2 in the registered cells; its FRAGILE flag is carried beside the count.

## 4. Q2 — failures on the critical-density footing that are not rows of the card

Search the record (`README.md`, `STANDING.md`, the final closure file, `closure_2026_*/`,
`deepseek_push/`, `qwen_4_push/`, `rebuild_2026_10_22/`, `covariant_push_2026_10_22/`, and any lane
a hit points to) for FAIL / EXCLUDED / excluded words attached to the alt footing, ρ_total, ρ_crit,
Ω_Λ = 1 or "P3". Each hit is listed with file:line, the number, and one class:

- (a) the alt footing as a calibration number inside the current frozen theory (v3s / form B);
- (b) a retired route or superseded theory (for example route E's cold sector, retired 2026-11-01);
- (c) a dynamical reading in which the action's own background must deliver ρ_crit (the A78 "P3"
  reading);
- (d) a₀ tracking ρ_crit(z) in redshift, a different law from a constant alt a₀;
- (e) other (stated).

Required items, whatever the search finds: `README.md` line 290 (SPARC Υ, 0.47), `STANDING.md`
line 246 (P3, ≈ 8σ), A0ZB1 (ρ_crit(z) branch), the flagship's Milky Way joint-fit sentence near
line 1047, and J1 ("a₀ tracks √ρ_Λ, not √ρ_crit"). Only class (a) items count as failures of the
critical-density footing inside the current theory; the others are reported beside it, not added
to the card.

## 5. Output and checks

- `RESULT.md`: Q0 answer with the numbers; one seventeen-row table (row, word canonical, margin
  canonical, word alt, margin alt, alt source file:line, frozen-line file:line); the alt PASS
  count; the Q2 list with classes; DISCREPANCIES, if any.
- `rhoc1_check.py`: recomputes Q0 in SI; checks that every pinned string is present at its pinned
  file (string search, not line-exact); recomputes every margin from the pinned numbers; prints
  PASS/FAIL per check and exits non-zero on any FAIL.
- `RHOC1_MUTATE=1` plants one wrong pinned value and one wrong H₀; the check must exit non-zero.
- Lane word: **REGRADED** if every row has a pinned alt word or a stated NOT PINNED reason;
  **INCOMPLETE** otherwise.

Termination line: RHOC1; information only; changes no gate word; κ = ½, 5.41 and L* FITTED;
footings never pooled.
