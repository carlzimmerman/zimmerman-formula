# QW5_WALLOFF2 — SOURCES (every record file read, with commit pin)

Read-only. Nothing in this list is edited, staged or committed by this lane.
Commit pins are `git log -1 --format=%h -- <path>` on `main` at the time of
reading. Adopts nothing; changes no gate word.

## The wave brief and status

| file | commit |
|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` | `9bc6ee4169` |

## QW5_WALLOFF (the lane whose named exact step this lane builds)

| file | commit |
|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW5_WALLOFF/FROZEN_CRITERIA.md` | `4cbb32c802` (amended `aee270c394`, `1bb43d2931`) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_WALLOFF/REPORT.md` | `3a6609d64e` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_WALLOFF/DEPARTURES.md` | `3a6609d64e` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_WALLOFF/qw5_wa_engine.py` | `3a6609d64e` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_WALLOFF/qw5_wa_analyze.py` | `3a6609d64e` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_WALLOFF/qw5_wa_run.sh` | `3a6609d64e` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_WALLOFF/qw5_wa_heavy.out` | `3a6609d64e` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_WALLOFF/QW5_WALLOFF_results.json` | `b7c2bba081` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_WALLOFF/_scratch/run_B_{canonical,alt}_M9.json` | `3a6609d64e` (read-only; control C1's reference) |

Quoted from that lane, unchanged: `V_eff = -Gm/r + (Gm/r_Q) artanh(r_Q/r)`,
`r > r_Q = sqrt(Gm/a0)`; C1 REFUTED (the `W` log branch point at `u = -1`);
M4 at the frozen stop (`r/r_Q = 1.75/1.90`, clip inactive); M3 at the wall
(`r/r_Q = 0.989/0.987`, `np.clip` sets the force); EB M9 arms
(9,280,084 / 9,720,489 steps, 3627 / 3662 s, `stop = None`, 108,583 / 87,875
reflections, barrier book `<= 3.8e-14 / 6.3e-15`, count ledger `2.6e-15 / 6.5e-15`,
label charge `4.4e-16 / 2.2e-16`); heavy-cell failure 1.368e7 / 9.914e7
reflections; `D_3` at the D7 cell 0.02542/0.02541/0.02295 and 0.01846/0.02377/0.02106.

## The device and the law sector

| file | commit |
|---|---|
| `fable52_push/FLD1_fold_reach/fld1_shells.py` (the device: force, `U(y) = a0 y/(a0-\|y\|)`, `np.clip`, the `1.2 r_Q` wall, `ECORR`, the adaptive `dt`) | `0d9227c7d5` |
| `fable52_push/COL1_clock_collapse/col1_lib.py` (`J(s)`, `Jp(s)`, `law_g`, `a0_of`, `Cosmo`, `smoothstep`) | `899241a0f8` |
| `closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json` (both footings' cosmological settings) | `c4008a456c` |
| `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/csd1_shells.py` (the text insertions this lane's engine carries) | `c7b3195af1` |
| `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/runs/csd1_<footing>_M<logMb>_N2400_A11.3.json` (the record's own `R_3(t)` surface, the `Rext` hook) | working tree, read-only |

## QW5_G0B_POST (the D7 stop, the `B`/`MS` arms, and the `D_3` basis)

| file | commit |
|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_POST/FROZEN_CRITERIA.md` | `394e65db34` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_POST/REPORT.md` | `457d703426` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_POST/_scratch/run_B_{canonical,alt}_M9.json` | read-only, the frozen `D_3(end)` 0.04434 / 0.04025 |

## Constants used, with their device sources

- `G = 4.30091e-6` kpc (km/s)^2 / Msun, `KPC_M = 3.0857e19`, `TU = 0.977792` Gyr
  (`col1_lib.py`).
- `a0 = a0_of(footing)`: canonical `9.3603e-11 m/s^2 -> 2888.307771
  (km/s)^2/kpc`; alt `1.1312e-10 -> 3490.543840` (`col1_lib.FOOT`; C2 prints both).
- `eps = 1.0` kpc (Plummer softening), `RS = 0.3` kpc, `FW = 1.2` (`fld1_shells.py`).
- `CSD_A = 11.3`, `N = 2400`, `grid = scaled`, `zi = 10`, `ramp_gyr = 1.0`
  (`csd1_shells.py` / `fld1_shells.py`).
- The frozen `D_3` basis: `0.08570` canonical / `0.07770` alt (QW5_G0B_POST);
  the MOVED band 5 %.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
