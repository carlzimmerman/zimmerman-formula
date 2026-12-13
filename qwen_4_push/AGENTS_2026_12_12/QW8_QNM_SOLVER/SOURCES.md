# QW8_QNM_SOLVER — SOURCES

Every record file read, with the commit pin obtained from
`git log -1 --format=%h -- <path>` at the time of the run. Nothing was edited.
Paths are repo-relative. Files were opened read-only.

## The question and the house rules

| file | pin | what was used |
|---|---|---|
| `qwen_4_push/neon_suggestions/12_MISSING_SIX_PILLARS.md` | `f6b9c00084` | pillar 28 (`QW8_STRONG_FIELD_AND_LAB`), item 2: the `ell=2, m=2` QNM sub-line |
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` | house rules: words, footings, criteria-first, commit discipline, deliverables |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | `6dfecff195` | wave dispatch and the termination line |

## The anchor target and the failed attempt

| file | pin | what was used |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW8_STRONG_LAB/FROZEN_CRITERIA.md` | `953892737d` | control **C3**: "reproduces `M omega = 0.373672 - 0.088962 i` (`ell=2`, Schwarzschild) to `<= 1e-4` relative"; control C4 (the SdS intercept); §3.5 the frozen QNM method; §2 tier (b) lines |
| `qwen_4_push/AGENTS_2026_12_12/QW8_STRONG_LAB/REPORT.md` | `1e69d0ea1d` | §3.3 the QNM sub-line NOT EVALUATED; the eikonal `domega/omega = -4.5 Lambda M^2` derivation and its "the `ell=2` coefficient is not computed"; §7 OPEN step 1 (the named missing solver) |
| `qwen_4_push/AGENTS_2026_12_12/QW8_STRONG_LAB/DEPARTURES.md` | `9cedbe5fda` | D3: the two failed constructions, with their failure modes, and the named next step (Leaver recurrence / on-shell cancellation) |
| `qwen_4_push/AGENTS_2026_12_12/QW8_STRONG_LAB/scripts/qw8_qnm_attempt.py` | `9cedbe5fda` | the failed attempt itself (outward shooting; the horizon-derivative sign; the two-horizon variant). Analyzed in D5, no number used |

**The anchor's own provenance, stated once.** `M omega = 0.373672 - 0.088962 i`
is the Berti-Cardoso-Will (2009) `ell = 2, n = 0` Schwarzschild tabulation. **No
committed record file contains an independent computation of it**: the only
record copies are the two transcriptions above (`QW8_STRONG_LAB` C3 and §3.3),
both flagged PROVISIONAL ("from memory, no network") in that lane's own
`SOURCES.md`. Providing the independent computation is this lane's job, and the
agreement is at the transcription's six-decimal rounding (D1).

## The record's static form, `Lambda` and the SdS structure

| file | pin | what was used |
|---|---|---|
| `closure_2026_12_10/BHS1_black_hole_solution/bhs1_numbers.py` | `5d86eb3910` | lines 3-6 constants (`G`, `c`, `Msun`, `Mpc`, `H0 = 67.40e3/Mpc`, `OmL = 0.6847`, the two `a0` footings); line 34 `Lam = 3*OmL*H0**2/c**2`; lines 35-36 `M_max` and `Lambda r_g^2 (M87*)` |
| `closure_2026_12_10/BHS1_black_hole_solution/bhs1_numbers.json` | `5d86eb3910` | `SdS: Lambda r_g^2 (M87*) = 1.0045373880144221e-26` (the number K3/K5 reproduce); `r_g(M87*) = 9.59806337146686e12 m`, `r_g(Sgr A*) = 5.906500536287297e9 m`; EHT widths `0.17` (M87*) / `-0.08 +- 0.09` (Sgr A*, VLTI) |
| `closure_2026_12_10/BHS1_black_hole_solution/RESULT.md` | `5d86eb3910` | 5c: the record's QNM row is **OPEN** (unchanged by this lane); 3f: the shadow/photon-sphere lines |
| `qwen_4_push/AGENTS_2026_12_12/QW5_B7_LAMBDA/QW5B7_Lambda.lean` | `17265a3dda` | `fL_eq_record` (the record's `f = 1 - 2M/r - Lambda r^2/3`), `exists_two_roots` (`2M < r_h < 3M < r_c < 3/sqrt(Lambda)`, exactly two positive roots), `kappa_closed` (`|f'|/2 = |3M-r|/r^2`) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_B7_LAMBDA/FROZEN_CRITERIA.md` | `20182c1c0b` | the frozen statement of the SdS root structure used by control K5 |
| `qwen_4_push/AGENTS_2026_12_12/QW5_B7_LAMBDA/REPORT.md` | `51ff441cfd` | the certified numbers (`r_h = 2.027793946151302277684945176711`, `r_c = 16.217354832407434455056755586075` at `M=1, Lam=1/100`; `kappa_i` closed forms) used as the cross-check target of K5 |

## Constants and standing numbers

`G = 6.67430e-11`, `c = 2.99792458e8`, `M_sun = 1.98841e30`,
`Mpc = 3.0856775814913673e22` (all from
`closure_2026_12_10/BHS1_black_hole_solution/bhs1_numbers.py` line 3);
`H0 = 67.40 km/s/Mpc`, `Omega_L = 0.6847` (line 4); `Z = 2 sqrt(8 pi/3) =
5.788810036466141` (the record's registered `Z`, used only in the K6 diagnostic);
the `a0` footings `9.360324825027975e-11` / `1.1312035414413022e-10` (line 6 of
the same file via `bhs1_numbers.json`). **No `a0` enters any physics number of
this lane** (D11).

## External anchors (PROVISIONAL, stated from memory, no network)

- Schwarzschild QNM values: `ell=2` `0.373672 - 0.088962 i` (the frozen C1 target);
  `ell=3` `0.599443 - 0.092703 i`; vector `ell=2` `0.4576 - 0.0950 i`; `ell=1`
  `0.248263 - 0.092488 i`. All are Berti-Cardoso-Will-class tabulations
  transcribed from memory; only the `ell=2` one is a gate, the others are
  diagnostics (C2) and are labelled PROVISIONAL in the results JSON.
- LIGO ringdown frequency precision `0.10` — PROVISIONAL, inherited from
  `QW8_STRONG_LAB` (`953892737d`); the grade is also printed against `1e-6`.

## The lane's own artifacts (committed)

`FROZEN_CRITERIA.md` (`03b96eee97`, alone first), `REPORT.md`, `DEPARTURES.md`,
`SOURCES.md`, `scripts/qw8qnm_core.py`, `scripts/qw8qnm_run.py`,
`scripts/qw8qnm_controls.py`, `scripts/qw8qnm_twins.py`, `run_all.sh`,
`qw8qnm_run.out` + `QW8_QNM_SOLVER_results.json`,
`qw8qnm_controls.out` + `qw8qnm_controls_results.json`,
`qw8qnm_twins.out` + `qw8qnm_twins_results.json`.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
