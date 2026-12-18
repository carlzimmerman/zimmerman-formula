# SB1 — a quick surface-brightness check on the record's own SPARC rows (2026-12-17)

Information only; no gate word. Checks the survivor claim of arXiv:2612.25635 (da Silva: a0 rises
with surface brightness, β = +0.15 ± 0.03 dex/dex at 3.8σ, faint gas-dominated galaxies) on the
record's MMR1 SPARC rows (`qwen_4_push/AGENTS_2026_12_12/QW11_MONKEY_REPIN/pinned/data_v3.json`,
153 SPARC rows per footing, one row per galaxy).

## Method

The row has R = M_obs/M_B (MMR1: B = form B's law on the baryons alone) and yN = g_bar/a0 (the
footing's a0). With the a0-line g_obs² = g_bar² + a0_eff g_bar one has
g_obs/g_bar = R·√(1 + 1/yN), hence **a0_eff/a0 = R²(1 + yN) − yN** per row. (Sanity: if the
a0-line were exact, R = 1 gives a0_eff/a0 = 1.)

## Numbers

| | canonical | alt |
|---|---|---|
| median a0_eff/a0 | 0.962 | 0.807 (= 0.962 × a0_can/a0_alt) |
| 16–84% | 0.507–1.870 | — |
| scatter log10 | 0.319 dex | 0.319 dex |
| slope log10(a0_eff/a0) vs log10 Σ_b | **+0.073 ± 0.065 (z +1.1)** | +0.071 ± 0.065 (z +1.1) |
| median log10 Σ_b (M⊙/pc²) | 1.12 (range 0.28–2.44) | |

## Reading

- Positive but **1.1σ** (half of da Silva's +0.15) — the record's own rows do not reproduce the
  3.8σ surface-brightness slope; the record's a0_eff scatter is 0.32 dex against their 0.19 dex
  (their GP-noise hierarchical fit; this is a single closed-form proxy per row, no per-galaxy
  fit).
- Caveats: our rows are MMR1 galaxy-level rows, not the raw rotation curves; the proxy assumes
  the a0-line with no per-galaxy freedom and no correlated-noise treatment.
- Next, if wanted: refit the actual SPARC rotation curves (SPARC Lelli 2016 table is on disk)
  with a free a0 and GP covariance exactly as in 2612.25635 and redo this slope — a direct
  replication of their survivor.
