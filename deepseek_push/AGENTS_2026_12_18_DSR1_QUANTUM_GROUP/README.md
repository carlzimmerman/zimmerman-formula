# DSR1 — κ-Poincaré / quantum-dS / noncommutative-dS route (information only)

**Verdict: NO-GO for an exact Λ-fixed DSR derivation of κ = 1/2.** Λ fixes the de Sitter radius
R, not the quantum deformation parameter κ (q): the contraction is κ⁻¹ = R log q, a one-parameter
family at fixed R. The strongest constructive principle, **DSR-KMS** (the κ-Minkowski
noncommutativity scale is the horizon scale; the horizon temperature is the modular temperature),
re-derives **TVP-T exactly** — a_T = cH/(2π), with T = κc²/(d k_B), d = 3, κ = 3ℏH/(2πc²),
q = e^{2π/3} — but not TVP-1. Exact 1/2 still needs the 3D Maxwellian rms/mean √(3π/8).
The Λ-fixed deformation has p_max c = 5.68×10⁻³⁴ eV (4.1×10²⁹ below the CMB photon); the
Planck-κ alternative has 10⁻⁶² corrections and no 2π matching. DSR-KMS is equivalent to TVP-T,
not an independent route.

## Files

| file | contents |
|---|---|
| `DSR1_memo.md` | full derivation, all factors, verdict, prediction, honest limits |
| `DSR1.lean` | 34 theorems, exit 0, axioms {propext, Classical.choice, Quot.sound}, 0 sorry |
| `DSR1_MUTATE.lean` | negated twin (26 conclusions negated; 27 errors, per-theorem check) |
| `dsr1_build.py` | generates and compiles both; ends `BUILD: READY` |
| `compile.txt`, `compile_MUTATE.txt` | build transcripts |
| `DSR1_draft.lean` | hand-written source used by the build |
| `dsr1_factors.py` | factor audit (all numbers in the memo) |
| `dsr1_factors_results.json` | machine-readable audit |
| `qgauss_ratio.py` | exact q-Gaussian Beta-function moments |

## Reproduce

```
python3 dsr1_factors.py     # FACTOR AUDIT: OK
python3 dsr1_build.py       # BUILD: READY (34 theorems; 26 mutated; 27 errors; clean axioms)
```

No gate word; frozen v3s κ = 1/2 FITTED; footings never pooled; no existing file edited; no commit.
