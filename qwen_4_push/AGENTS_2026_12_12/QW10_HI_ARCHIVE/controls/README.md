# QW10_HI_ARCHIVE — controls

Two scripts carry every control; each prints its measured value and its threshold separately, and a failed
control stops the word (criteria section 8). Rerun:

    python3 -I -B scripts/qw10_scan.py       -> qw10_scan.out + qw10_scan.json
    python3 -I -B scripts/qw10_reading.py    -> qw10_reading.out + QW10_HI_ARCHIVE_results.json
    python3 -I -B twins/qw10_twins.py        -> twins/qw10_twins.out + twins/qw10_twins.json (exit 0 iff all caught)

## Controls in `scripts/qw10_reading.py` (section 5)

| id | control | threshold | where it prints |
|---|---|---|---|
| K0 | law: max abs(g_l(y)/y - (1/2 + sqrt(1/4 + 1/y))) over log y in [-4, 4] | < 1e-12 | qw10_reading.out K0 |
| K1 | HCR1 reproduction: per-row recomputation vs `hcr1_table.csv`, and medians / 95 % ends vs `hcr1.json` | max abs diff < 1e-4 | K1 lines, both footings |
| K2 | substitution neutrality: the i that reproduces each row's own population V, re-fed through the edit formula | max abs diff < 1e-4 | K2 |
| K3 | count arithmetic: 105 rows; N_strict and N_permissive recomputed from the printed table; shortfall; QW9's 10/11 reproduced | exact | K3 |
| K4 | source identity: FMX1 table vs JSONL (i_med, outer Vc) | < 5e-2 (CSV prints 1 dp) | K4 |
| K5 | AGC 114905 reproduction: central, grid max, s vs HCR1's committed values | < 1e-4 | K5, both footings |
| K6 | pins: sha256 of every input printed and compared with SOURCES.md | exact | qw10_reading.out section K6 |
| K7 | column allow-list: only named columns parsed | subset | K7 |
| K8 | no-fetch: no socket, no urllib | none | K8 |
| K9 | FITS inventory completeness: every FITS in scope header-parsed; unreadable files listed | exact | K9 and qw10_scan.out section 1 |
| K10 | archive-search completeness: every named corpus visited; files scanned printed | exact | K10 and qw10_scan.out section 4 |
| K11 | cube extraction: every HUD cube has >= 2 velocity nodes; an AGC 114905 cube loads | exact | K11 |
| K12 | reproduction of QW9's committed primary R1 (median, both 95 % ends, both footings) | max abs diff < 5e-4 | K12 |

## Twin controls (`twins/qw10_twins.py`)

Each twin plants an erroneous claim and must be REJECTED by the frozen tests (exit 1 if accepted). Each control
feeds the same code path the true state and must read it correctly.

| id | twin (must be rejected) | control (must read true) |
|---|---|---|
| T1 | the 11 Gault cubes counted as 12 resolved objects of the 105 | C1: the cubes give N = 10 of the 105, floor not met |
| T2 | the paper's 12 observed targets counted as 12 admissible objects | C2: a synthetic twelve admissible rows DOES meet the floor (the rule is not always-fail) |
| T3 | DDO 154 / DDO 168 / DDO 87 (LITTLE THINGS) counted as HUDs | C3: a TRGB distance reads MEASURED and the clause PRESENT |
| T4 | the 11 moment-1 PNGs counted as rotation curves | C4: 2 nodes strict-admissible; 1 node permissive only |
| T5 | the flow distance 78.7 Mpc read as a measured distance | C5: AGC 122966 is of the 105; AGC 242019 is not |
| T6 | Mirashi channel-map widths and FRIDA profiles counted as kinematics | C6: a figure with no speeds fails A4; a 2-node table passes |

Result: `twins/qw10_twins.out` prints 6/6 twins caught and 6/6 controls pass, exit 0.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no
gate word.
