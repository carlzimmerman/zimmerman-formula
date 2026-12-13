# QW5_CAUSTIC_TRANSPORT — SOURCES

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_CAUSTIC_TRANSPORT`, wave 2026-12-12. Every number
in the REPORT is produced by a committed script of this lane or read from a committed file
named below. No network; no device run; no fitted number recomputed.

## 1. Frozen lane documents (committed before any number)

- `qwen_4_push/AGENTS_2026_12_12/QW5_CAUSTIC_TRANSPORT/FROZEN_CRITERIA.md`
- `.../AMENDMENT_A1.md` (P4(b) split, arithmetic of `V(w)`)
- `.../AMENDMENT_A2.md` (configuration C1 / C0 and the fold instant)
- `.../AMENDMENT_A3.md` (the graded P6 quotient is the instantaneous flux)

Read with `qwen_4_push/AGENTS_2026_12_11/BRIEF.md`, `qwen_4_push/AGENTS_2026_12_12/WAVE5.md`
and `WAVE5_STATUS.md` (context only; nothing re-derived from them).

## 2. Committed record files read (read-only, never rewritten)

- `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_SURFACE/QW5_G0B_SURFACE_results.json`
  — `P7_rows` (count ledger, six cells) for P3; `P10_rows` (band ladder, three widths x six
  cells) for P7.  Read by `qw5_ct_record.py`.
- `qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/QW4_G0B_FLUX_results.json`
  — `checks.K4_runs` stored ratios for the P8 reproduction.  Read by `qw5_ct_record.py`.
- `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/runs/csd1_<footing>_M<m>_N2400_A11.3.json`
  — six committed S-cos runs, columns `t_since_start_gyr`, `R_3_kpc`, `D_k3`, `Claw_k3`,
  `Nout_w0.05_k3`, `vout_w0.05_k3`; the P8 positive control.  Read by `qw5_ct_record.py`.
  Footings `canonical` and `alt` are read separately and never pooled.

The record's band ratios at the caustic (4788.6, -14314.8, -2659.3, 5775.9, -3511.2,
-21768.7) are cited from `QW5_G0B_SURFACE`'s REPORT section 10 as read-only inputs; the
lane does not re-measure them.

## 3. This lane's scripts and captures

- `qw5_ct_lib.py` — D1-D8 definitions (shell measure, pairing, enclosed charge, ledger,
  band statistics, analytic fold flow, exact cusp density).
- `qw5_ct_theory.py` / `qw5_ct_theory.out` — P1, P2, P4, P5, P6, P9 (sympy, numpy).
- `qw5_ct_record.py` / `qw5_ct_record.out` — P3, P7, P8 (reads section 2 only).
- `qw5_ct_dist.py` / `qw5_ct_dist.out` — D1-D4 (S2, S3c, ledger correspondence; Fraction,
  sympy, mpmath).
- `qw5_ct_twins.py` / `qw5_ct_twins_py.out` — Python twins T1-T4 (must fail) and controls
  CT1-CT4 (must pass); the controls re-run the committed theory/record scripts.
- `build_qw5ct.py` / `qw5_ct_build.out`, `qw5_ct_axioms.out`, `qw5_ct_twins.out`,
  `qw5_ct_anchors.out` — the Lean build from source outside the repository, the axiom
  report, the Lean twins/controls and the anchor hashes.
- `QW5CT_Core.lean`, `QW5CT_Witness.lean` — the Lean carrier.
- `qw5_ct_merge.py` — assembles `QW5_CAUSTIC_TRANSPORT_results.json` from the above.

`_scratch/` (untracked) holds the JSON used by the merge. `__pycache__/` is untracked.

## 4. Toolchain

- Lean 4.34.0-rc2 (from the record's `fable_independent_2026/lean_2026` lake environment);
  Mathlib revision `85e3a25e006c35636f0e53b0e9296caca2685bc0` (`lake-manifest.json`).
  The record's own lake build folder is taken off `LEAN_PATH` by `build_qw5ct.py`; `--dry`
  prints the module list and the relative repo root.
- Python 3.13.9; numpy 1.26.4; sympy 1.13.1; mpmath 1.3.0.
- `bash`, `git`, `/usr/bin/time -l` (peak RSS), `nice`.

No network access is used anywhere in the lane; the only files read outside the lane folder
are the committed record files of section 2.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
