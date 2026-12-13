# QW5_TC_SWITCH SOURCES — every record file read, with the commit pin

Read-only throughout; this lane writes only inside `qwen_4_push/AGENTS_2026_12_12/QW5_TC_SWITCH/`.
Every file below was read from the worktree at branch `main`; the pin is the last commit that
touched the file at the time of reading (`git log --oneline -1 -- <path>`), or the named commit
where a file was cited through a report.

## The wave

- `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` — the shared wave brief (commit discipline, house style,
  the termination line, the lane words). Pin `393f0a9049` (`git log -1 -- BRIEF.md`).
- `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` — the wave-5 board; the QW5_BOLTZ2 row (PARTIAL,
  the tight-coupling switch named as open step 1). Pin `dfc135a239`.

## The predecessor lane (read-only reference; full folder read)

`qwen_4_push/AGENTS_2026_12_12/QW5_BOLTZ2/` — **criterion commit `0296028457`**, result commit
`7c6a191bd7` (+ `42e33a1632`, `3aae18b8ea`):
- `FROZEN_CRITERIA.md` (the inherited checks, thresholds, settings and words),
- `REPORT.md` (the PARTIAL table; the 366 %/53 % switch measurement; open steps),
- `DEPARTURES.md` (D1-D13: L2's form, the recombination forms, the amplitude rescaling, L3's l_max,
  K3's instrument, L1(b)/L1(c) miscalibration, M1/M2/M3, the convergence instruments, citations),
- `SOURCES.md`,
- `qw5_boltz2_recomb.py` (background + RECFAST-type history; copied into this lane as
  `qw5_tc_recomb.py`),
- `qw5_boltz2_rhs.py` (the hierarchy RHS + the Lean DRV1 reductions; copied as `qw5_tc_rhs_core.py`),
- `qw5_boltz2_solve.py` (solver, projection, `run_one`; copied as `qw5_tc_solve_core.py`),
- `qw5_boltz2_checks.py` (the graded battery; the structure of this lane's `qw5_tc_checks.py`),
- `qw5_boltz2_conv.py`, `conv.out`, `conv2.json` (the convergence instruments),
- `checks2.out`, `QW5_BOLTZ2_results.json` (the PARTIAL check table),
- `sw_cons.out` (the superhorizon instrument T3 copies),
- `recomb2.out`, `rhs2_dump.out`, `camb_ref.out`,
- the stored spectra `qw5_boltz2_{prod,high,L3_dedicated,K1_repeat,M1_sign,M2_nooct,M3_legacy}.json`
  and the sweep captures `qw5_boltz2_conv_{nk60,nk120,nk240,L350,L500,L700}.json`,
- `twins/m3_legacy_recomb.py` (copied as `twins/m3_legacy_recomb.py`, import only),
  `twins/m1_sign.py`, `twins/m2_nooct.py`, `twins/controls/run_controls.py`.

## The QW4 predecessor (the frozen checks' origin)

`qwen_4_push/AGENTS_2026_12_11/QW4_BOLTZ/` — criteria pin `a262e77fd9`, result commit `321eb6f521`
(the pins QW5_BOLTZ2's D12 records; its REPORT's own `5ba9fee1a1` citation is the later path fix-up):
`FROZEN_CRITERIA.md` (the original frozen checks and thresholds, read to confirm that the inherited
lines are the record's own), `REPORT.md`, `DEPARTURES.md`, `qw4_boltz_rhs.py`, `qw4_boltz_solve.py`
(the anti-drag photon Euler sign originates here and is carried unchanged into QW5_BOLTZ2),
`qw4_boltz_recomb.py` (the history reproduced by twin M3), `checks.out`.

## The record's fitted parameters and the Planck-side reference

- `closure_2026_11_07/F1A_primary_cmb_audit/parts/fit_B2_canonical_cold.json` — pin `215ea5a09c`
  (the parameters h, omega_b, omega_c, ln(1e10 A_s), n_s, tau used by every number here).
- CAMB 1.6.6 (local build; **no network**): the reference for R1/R2/L2 (zstar, rstar, thetastar,
  tau_maxvis), for K-REC (Recfast x_e(z)), for C0 (the record's own production vs
  approximations-off check), and for C-KA/K-ISW/K-E/T3's external comparisons. Captured in
  `camb_ref.out`.

## Citations carried, not re-derived

- The record's Boltzmann step: `CLOSURE.md` section 3 and `DRV1 S13d` (cited through QW5_BOLTZ2's
  REPORT; not re-read here).
- The Lean DRV1 CDM reductions (L4) are the predecessor's committed closed forms, re-run unchanged
  from `qw5_tc_rhs_core.lean_reduction_checks` (4096 points, seed 20261211); no Lean build is run in
  this lane (the lane is numeric; the Lean lanes' audits are QW5_VERIFY_LEAN_A/B).

No file outside this lane's folder was edited. No absolute paths appear in the committed outputs.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
