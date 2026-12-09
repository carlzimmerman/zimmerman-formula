# Wave 6 brief (2026-12-09): the self-gravity screen — what separates the wide binary from the dwarf edge

**The question.** DR4's wide binaries at 20 kAU look Newtonian even after the Milky Way's external
field is accounted for. A dwarf's outer edge sits at a similar (even lower) baryonic acceleration
and also looks Newtonian, while the dwarf's inner curves and SPARC's faint quartile show the boost.
What decides which systems feel it? The candidate answer this wave tests:

> **The screen is self-gravity, not acceleration.** A system feels the boost only where its own
> gravitational field dominates the external field at the radius being measured:
> `q = g_self(R)/g_ext(R)`. The wide binary (q ~ 0.1) and the dwarf/105 outer HI (q ~ 0.1-0.3) are
> external-field-dominated and read Newtonian; the dwarf's inner region and SPARC's resolved inner
> curves (q ~ 1-15) are self-gravitating and feel the law.

This is the first criterion that could fit G2 (wide binary Newtonian), G10c (105 outer gas
Newtonian) and SPARC (inner boost) with **one** number. It is a candidate, not an adoption. It must
survive the same bars as every other key: one q* (and at most one slope), the observed medians, and
the measurement errors. The first kill is the q measurement itself — `R_out`, `M_b` and `g_ext` are
each uncertain, and the 105's `R_out = 3 R_HI` is a convention.

**Lane 1 — SELFGRAV** (write in `deepseek_push/AGENTS_2026_12_09_WAVE6/SELFGRAV/`):

- Read `WAVE3_VERDICT_2026_12_09.md`, `WAVE4_VERDICT_2026_12_09.md`, `G10C_KEY/keydata.py`,
  `G10C_BIAS/REPORT.md`, `EXTFIELD/REPORT.md` (the field-galaxy values 0.01-0.02 a0 and the MW
  1.78-2.2e-10 m/s^2), and the SPARC chain. Use only committed data; no network.
- Compute for every 105 row and every SPARC row (all, faint quartile n=17, gas-rich):
  `g_self = G (M_star + M_gas)/R^2` at the measurement radius (`R_out = 3 R_HI` for the 105; the
  SPARC flat-curve radius / R_disk for SPARC), `g_ext` from the record's field value for that
  system, and `q = g_self/g_ext`. State the `g_ext` assumption per sample.
- The wide binary: `g_self = G(1.5 Msun)/(20 kAU)^2 = 2.22e-11`, `g_ext = 1.78-2.2e-10`, q = 0.10-
  0.125. The dwarf inner: `M_b ~ 1e8 Msun`, `R ~ 1 kpc`, q ~ 10-20. The dwarf/105 outer: q ~ 0.1-0.3.
- Fit `S(q) = 1/(1 + (q/q*)^n)` (one q*, one n) to the observed medians: 105 -0.647/-0.686 (S ~ 0),
  SPARC faint -0.068 (S ~ 1), the wide binary Newtonian (S ~ 0), the dwarf inner boost (S ~ 1).
  Acceptance: one q* and one n reproduce all four with SPARC faint inside its CI and the wide
  binary at G2's Newtonian word; report the q-values per row and the separation (AUC q for "is a
  105" vs SPARC faint). If no single (q*, n) works, report the no-go with the numbers.
- Report the first kill: the q measurement error (R_out, M_b, g_ext) and whether the separation
  survives it. Both footings; no gate word; no network; no fabricated numbers.

**Lane 2 — SELFGRAV_LEAN** (write in `deepseek_push/AGENTS_2026_12_09_WAVE6/SELFGRAV_LEAN/`):

- In `fable_independent_2026/lean_2026` (use `lake env lean`, Mathlib available), formalize the
  candidate screen and its arithmetic: `q = g_self/g_ext`, `S(q) = 1/(1+(q/q*)^n)`, the four
  systems' q-values as stated rational/float inputs, and the conditional theorem:
  **given** the q-values and `q* = 0.5, n = 1` (or the lane's fitted values), **then** S(WB) <=
  0.02, S(105 outer) <= 0.02, S(SPARC inner) >= 0.98, S(dwarf inner) >= 0.98, and the resulting
  words (WB Newtonian, 105 Newtonian, SPARC boosted, dwarf inner boosted).
- Zero proof-term sorry; `#print axioms` subset {propext, Classical.choice, Quot.sound}; a mutant
  file with q* flipped (e.g. q* = 0.05) must exit 1. The header must say the theorem is
  **conditional on the q-values** — it certifies the arithmetic and the separation, not the
  physical screen.
- If a step cannot be fully closed, say which and leave it out rather than assume it.

**Standing rules:** own folder only; adopt nothing; change no gate word; no network; footings never
pooled; kappa = 1/2 and 5.41 remain FITTED; fabricate no number; the parent re-runs every script
and recompiles every Lean file.
