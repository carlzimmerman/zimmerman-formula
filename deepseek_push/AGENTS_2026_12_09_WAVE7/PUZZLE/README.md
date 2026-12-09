# PUZZLE: one U(1) modulus + a self-gravity band-pass

Wave 7, lane 6 (2026-12-09).  A candidate, not an adoption; changes no gate word.
kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  No network.

## The one-line result

The modulus's charge is a solution, but the band-pass is a **phenomenological diagnostic**, not a
derived theory: `q1`, `q2`, `n` are three fitted shape parameters and the modulus mass cannot set
them (resonance masses 6.3e-46 / 1.3e-49 eV against K1_CMB's `mu >= 1.06e-24 eV`).  The candidate
resolves G0b and G10c conditionally, leaves G13a/G11a to the profile integral, and **does not resolve
G2 — the load-bearing fail**.  Without G2 the band-pass fits G6 + G10c + SPARC exactly; with G2 no
band-pass does.  G6 also splits on the alt footing.  Best case 13/2/2, not 14/1/2; the record stays
10/5/2.

## Files

| file | what |
|---|---|
| `REPORT.md` | the full synthesis: action, parameter count, covariant q, the Newtonian-limit answer, the five resolutions, the gate table, the first kill |
| `numbers.json` | every number, from `CLN1_facts.json` and the committed keydata chain |
| `gate_table.json` | the 20-row detail table and the three tallies |
| `puzzle_numbers.py` | recomputes `numbers.json` |
| `puzzle_gate_table.py` | reads the seventeen words, writes `gate_table.json` |
| `PUZZLE.lean` | the band-pass + charge-core certificate (zero sorry, axioms subset {propext, Classical.choice, Quot.sound}) |
| `PUZZLE_MUTATE.lean` | the flipped-expectation twin (must exit 1) |
| `puzzle_lean_check.py` | compiles both, checks exit codes / `sorryAx` / the axiom set |

## Run order

From the repository root:

```
python3 -B deepseek_push/AGENTS_2026_12_09_WAVE7/PUZZLE/puzzle_numbers.py
python3 -B deepseek_push/AGENTS_2026_12_09_WAVE7/PUZZLE/puzzle_gate_table.py
python3 -B deepseek_push/AGENTS_2026_12_09_WAVE7/PUZZLE/puzzle_lean_check.py
```

The first two take seconds.  The third compiles two Lean files over cached Mathlib and can take
several minutes per file; run it in the background if the window is short.  It exits 0 only if the
clean file compiles, every axiom line is a subset of the allowed set, no `sorryAx` appears, and the
mutant exits non-zero.

## The headline numbers

- `q(105) = 1.73` (1.30-2.59 over the field bracket) at `R_out = 3 R_HI`; the brief's 0.05-0.15 is the
  value at `12 R_HI`.
- `q(WB) = 0.101-0.125`; `S(WB)` needed 0.103-0.214.
- `q(Pal4) = 0.135-0.347` at the measured 41-49 pc; the brief's 5-15 is the value at `r_h/3`.
- `S(105)` needed 0.036-0.159; the band-pass at `q1 = 1.8-2.3` gives 0.154.
- The parent's `(0.16, 4, 8)` gives S(WB)=0.058, S(Pal4)=0.955, S(105)=0.999, S(SPARC)=0.970:
  three of the four acceleration words fail.
- The first measurement that kills the structure: **D15**, the registered DR4 wide-binary sample
  (a confirmed 8-16 % boost at 20 kAU), or, sooner, a boost at 5-10 kAU where the band-pass predicts
  Newtonian.

Sources: `CLN1_facts.json` (pin c990f88f26), `CLOSURE_SHEET.md`, `SELFGRAV/selfgrav.out`,
`KLC1/RESULT.md`, `FBR1/fbr1_g11a.out`, `RTG10/rtg10_g10c.out`, `CQ2/SEALED_PREDICTION.md`,
`K1_CMB/REPORT.md`, `EXTFIELD/REPORT.md`, `WAVE7_BRIEF.md`, `WAVE7_ADDENDUM_2026_12_09.md`.
