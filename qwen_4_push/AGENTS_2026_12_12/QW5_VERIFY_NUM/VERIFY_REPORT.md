# QW5_VERIFY_NUM — independent re-run of the nine numeric lanes

**NUMERIC VERIFICATION: 9/9 lanes re-run; 287 headline numbers checked; 280 MATCH; 7 DIFF.** The 7 DIFFs sit in 6 findings, reported below with the exact reported and rerun values and not repaired. All nine `results.json` files (30 JSON documents counting the phase files) are deep-equal modulo timestamps/paths. Every exit code matched the lane's own declared semantics. The provenance audit passes for all nine lanes: each `FROZEN_CRITERIA.md` was committed alone, touches only itself, and predates the commit(s) that carry the lane's content.

Protocol: `FROZEN_CRITERIA.md`, committed alone at `6ca538438f` before any script, capture or rerun existed in this folder. Method: each lane folder was copied byte-identically to a scratch root outside the repository ($HOME/.hermes/cache/scratch/qw5_verify_num/), the repository's record directories were exposed there read-only, and the lane's own scripts were run in the copy. No lane file was edited; no lane was re-run to pass. This lane writes no physics, adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## 1. Discrepancies (prominent, first)

Seven numbers do not reproduce as printed, in six findings. Four are transcription defects in `REPORT.md` (F1, F2, F3, F5 — the runs are fine); one is a REPORT row that contradicts the lane's own committed capture (F4, two numbers); one is a quoted value with no committed capture at all (F6).

| id | lane | row | reported | rerun | verdict |
|---|---|---|---|---|---|
| F1 | QW4_A4_HUD_JOIN | A4-09 | `f56e02b827c6dcd06bed96c8fd1afd6092270d14b758233a7cb1e29f080d049 (63 hex chars)` | `f56e02b827c6dcd06bed96c8fd1afd6092270d14b7582333a7cb1e29f080d049 (64 hex chars)` | DIFF |
| F2 | QW4_LENSING_HALF | LENS-04 | `3.14e-12` | `3.150480e-12` | DIFF |
| F3 | QW4_LENSING_HALF | LENS-22 | `-4.643001e-02` | `-4.6430001468e-02` | DIFF |
| F4 | QW4_LENSING_HALF | LENS-35, LENS-38 | `4G DeltaSigma = 8.680050e-11 m/s^2 ; DeltaSigma = 1.55649834e+08 Msun/kpc^2` | `4G DeltaSigma = 4.910690e-11 m/s^2 ; DeltaSigma = 88058024.422708 Msun/kpc^2` | DIFF |
| F5 | QW4_A1_CENTRES | A1-01 | `4.91e-3` | `4.795651e-3 (a1_numbers JSON max abs_diff; .out max 4.80e-03)` | DIFF |
| F6 | QW4_BOLTZ | BOLTZ-24 | `8.9 at Nk=60/L=300` | `no committed capture; not reproduced` | DIFF |

**F1 — REPORT hash typo (QW4_A4_HUD_JOIN, A4-09).** The REPORT's frozen matched-set hash drops one '3' at position 47. The run, join_qw4_a4.out and QW4_A4_HUD_JOIN_results.json all print the 64-character digest. The prefix f56e02b827c6dcd0 and sha256('') for the empty pair set are correct; only the quoted full digest is wrong. No join number is affected.

**F2 — transcription (QW4_LENSING_HALF, LENS-04).** K2d shear-identity worst relative residual: the REPORT rounds 3.150480e-12 to 3.14e-12 instead of 3.15e-12. Threshold 1e-10 PASS either way.

**F3 — transcription (QW4_LENSING_HALF, LENS-22).** M1b canonical measured/predicted kappa_exc: at the REPORT's 7 significant figures the value is -4.643000e-02; the REPORT prints -4.643001e-02. The alt row (-6.781066e-02) matches. Twin still caught.

**F4 — numeric (30 kpc canonical row only) (QW4_LENSING_HALF, LENS-35, LENS-38).** K4(v) canonical R=30 kpc row. Ratio reported/rerun = 1.7676 for both columns; the canonical 100 kpc and 300 kpc rows and all three alt rows reproduce exactly. The REPORT's 30 kpc pair is inconsistent with its own committed .out and results JSON.

**F5 — transcription (QW4_A1_CENTRES, A1-01).** C0 worst |diff| over the 16 printed values: the rerun max is 4.795651e-3 (the X-COP canonical row, 4.80e-03). 4.91e-04 is the SLACS-alt row, six times smaller. Threshold <= 5e-3 still PASS.

**F6 — not reproducible as committed (QW4_BOLTZ, BOLTZ-24).** The L1(b) resolution-sensitivity value is quoted in REPORT.md but no committed .out contains it and no frozen command produces it: the committed checks.out is Nk=80/L=350 (production, --fast) and Nk=140/L=500 (high). A dedicated Nk=60/L=300 run is not on the record.

None of the seven changes a lane's word: F2, F3, F5 sit far inside their thresholds; F1 is a quoted hash with the correct prefix and a correct empty-set companion; F4's 30 kpc canonical row is one cell of a descriptive K4(v) table (the alt rows and the other canonical radii match, and no PASS/FAIL gate consumes it); F6 is a quoted sensitivity figure with no captured run. They are still DIFFs.

## 2. Non-numeric findings (protocol-adjacent, no number moved)

**N1 — invocation ambiguity (QW4_BOLTZ).** The committed captures (checks.out, prod/high/M1/M2/K1 JSONs) are produced by `python3 qw4_boltz_checks.py --fast` (Nk=80/L=350; high Nk=140/L=500). Running the script with no flag uses Nk=120/L=500 (high 240/800) and gives different numbers (flatness 1.15, L1 ratio 76.80, l_peak 234, C1 177.0, M1 1.40). The REPORT's reproduction block shows `[--fast]`; the settings are otherwise visible only in the .out header. With --fast the rerun is byte-identical to checks.out.

**N2 — script print defect (QW4_HCK1_JUNCTION).** qw4_counts.py prints 'states 16 x 2 eta x 4 points = 128' for C2. The loop builds product over 7 two-valued parameters = 64 states, 2 eta, 4 s-corners = 512 points; the JSON has 128 state-eta keys x 4 = 512 points, matching the REPORT and the 6,124 total. Only the summary line is wrong.

**N3 — capture convention (QW4_HCK1_JUNCTION).** The five HCK1 scripts carry the wave termination line only as a source comment; a fresh run's .out files do not end with it, while the committed .out files do. Byte mismatch confined to that line (plus timing fields); no number affected.

**N4 — REPORT internal inconsistency (QW4_BOLTZ).** REPORT.md open-step 3 still says 'C1 = 233' while the headline, results JSON and checks.out give 228.142 (the D10 correction). Stale sentence, no number moved.

**N5 — provenance of a printed number (QW4_GRID_RATIONALS).** The per-case interval-width table and the 'largest composite width' (1.253e-34 / 1.282e-34) appear only in the uncommitted _scratch_widths.out; they are reproducible from the results-JSON bounds (max hi-lo = 1.281919e-34) and match, but no committed .out carries them.

## 3. Lane-by-lane re-run

| lane | command | exit | wall | capture equality |
|---|---|---|---|---|
| QW4_GRID_RATIONALS | `./run_lane.sh` | 0 (C0/C1/C2=0; T1/T2=2 as frozen) | 1.45 s | the six .out files are rewritten: identical except peak-RSS lines; results JSON identical |
| QW4_FORMATION | `python3 qw4_formation.py` | 0 | 49.2 s | stdout capture vs committed qw4_formation.out: only per-run wall/s lines differ (20 lines); results JSON differs only in wall_s/peak_rss_mb |
| QW4_G0B_FLUX | `identity; MUTATE=1 identity; cosmo; MUTATE=1 cosmo; verify; MUTATE=1 verify; make_numbers` | 0,1,0,1,0,1,0 (as declared) | <1 s each | all 13 .out/.json rewritten and byte-identical |
| QW4_CARRIER_BUILD | `python3 scripts/qw4_build.py ; python3 scripts/qw4_machinery_check.py` | 0, 0 | 0.68 s, 0.47 s | fresh stdout captures byte-identical to QW4_CARRIER_BUILD.out and QW4_MACHINERY_CHECK.out (0 diff lines); results JSON rewritten identical |
| QW4_A4_HUD_JOIN | `python3 -I -B join_qw4_a4.py ; ... --mutate` | 0, 0 | 2.70 s, 0.08 s | fresh stdout captures byte-identical to both committed .out files (0 diff lines); both JSONs rewritten identical |
| QW4_LENSING_HALF | `qw4_lensing_sym.py ; qw4_lensing_num.py ; qw4_lensing_MUTATE.py ; qw4_lensing_merge.py` | 0,0,0,0 | ~1.2 s total | fresh stdout captures byte-identical to all four committed .out files (0 diff lines); all four JSONs rewritten identical |
| QW4_BOLTZ | `qw4_boltz_einstein.py ; qw4_boltz_rhs.py --dump ; qw4_boltz_recomb.py ; qw4_boltz_checks.py --fast` | 0,0,0,0 | 4.6 s, 0.3 s, 0.2 s, 117 s | checks.out rewritten byte-identical; einstein_derivation.out and recomb.out identical; rhs_dump.out differs only in signed zeros (-0. vs 0.); phase/result JSON differ only in wall |
| QW4_A1_CENTRES | `a1_numbers.py ; a1_map.py ; a1_assembly.py` | 0,0,0 | <0.1 s total | the six numeric .out/.json rewritten byte-identical (the Lean artefacts qw4a1_*.out are not rebuilt; the Lean lane owns them) |
| QW4_HCK1_JUNCTION | `qw4_counts.py ; qw4_counts.py MUTATE ; qw4_kl.py ; qw4_mutate.py ; qw4_verify.py ; qw4_assemble.py` | 0 x6 | 53.6 s, 61.1 s, 176 s, 91.6 s, 7.5 s, 0.02 s | the .out files are rewritten: numbers identical; diffs are the timing brackets plus the missing termination line (N3); all JSON byte-identical |

## 4. Provenance audit (git log)

Criteria-first check A1-A3: for every lane the `FROZEN_CRITERIA.md` commit exists, its commit touches exactly one file (itself), and it is an ancestor of every commit carrying the lane's work product (`git merge-base --is-ancestor`). Content provenance A4, with the known shared-index sweeps named:

| lane | criteria commit | alone | files in that commit | ancestor of | content commit(s) | note |
|---|---|---|---|---|---|---|
| QW4_GRID_RATIONALS | `bb63a7af59` | yes | 1 | `9196320f9c` | `9196320f9c` | criteria 1 file; result commit on top; scripts and results only in 9196320f9c |
| QW4_FORMATION | `a5cf645c36` | yes | 1 | `f162bb221e` | `f162bb221e`, `3deeb55e91` | result f162bb221e; re-run refresh 3deeb55e91 (claimed no number changed; verified: the fresh run reproduces the current .out byte-for-byte) |
| QW4_G0B_FLUX | `15d0440683` | yes | 1 | `165fc5740f` | `165fc5740f`, `617c4cfb5f`, `cadf1c7f78`, `54ff043459` | result 165fc5740f; three follow-up commits, each claiming no number changed |
| QW4_CARRIER_BUILD | `fc09dd2e05` | yes | 1 | `8c5ade882d` | `8c5ade882d`, `89f8dce588` | result 8c5ade882d; hygiene 89f8dce588 (termination lines; results JSON unchanged) |
| QW4_A4_HUD_JOIN | `d7b4da9e38` | yes | 1 | `10b1fea78a` | `5171ce2761`, `5aab505633`, `c6182c0ea7`, `10b1fea78a` | code+departures 5171ce2761 before the final run; result 10b1fea78a |
| QW4_LENSING_HALF | `ffa1ba7e3b` | yes | 1 | `b81e486ac3` | `b81e486ac3`, `8868a98052`, `1bf3e351ac` | KNOWN SWEEP: the 16 result files landed in sibling commit b81e486ac3 (titled QW4_A1_CENTRES RESULT); the lane's own reconciliation is 8868a98052 (D11); criteria predate b81e486ac3 |
| QW4_BOLTZ | `5ba9fee1a1` | yes | 1 | `849698cc47` | `849698cc47`, `321eb6f521`, `a262e77fd9` | criteria wording fix a262e77fd9 also touches only FROZEN_CRITERIA.md; result 849698cc47; correction 321eb6f521 (D10, numbers re-measured) |
| QW4_A1_CENTRES | `50ee7d60ea` | yes | 1 | `bf55ad6d76` | `bf55ad6d76`, `b81e486ac3`, `c891713b21`, `4e3b3e9501`, `e4cbd3dcf3` | KNOWN SWEEP: the lane content landed in sibling WAVE_STATUS commit bf55ad6d76; the lane's own commit b81e486ac3 carries QW4_LENSING_HALF's 16 files; addendum 68ce4d20cb also alone; criteria predate bf55ad6d76 |
| QW4_A1_CENTRES | `68ce4d20cb` | yes | 1 | `bf55ad6d76` | — | addendum A1, committed alone before any script |
| QW4_HCK1_JUNCTION | `5bb5e36a80` | yes | 1 | `19fd6ec222` | `19fd6ec222`, `c85fac41c6`, `2f6f6a8837` | result 19fd6ec222; REPORT reorder c85fac41c6; V4 addendum 2f6f6a8837 |

The two known sweeps reproduce exactly as the wave record states: QW4_A1_CENTRES content is in sibling commit `bf55ad6d76` (a WAVE_STATUS board commit) while its own `b81e486ac3` carries QW4_LENSING_HALF's 16 files; QW4_LENSING_HALF content is in `b81e486ac3`. Neither is a lane failure — attribution only. The other two sweeps named in the brief (`f584195264` for QW4_HEALTH_CONST, `189b35c0c3` for QW4_CHART_DENSITY + 22 ELV1 files) concern lanes outside this numeric set and are not re-audited here.

Lane folders at the end of this run: `git status --porcelain` over all nine shows only the lanes' own untracked `_scratch/` directories. No tracked lane file was modified by this lane.

## 5. The number table (lane | number | reported | rerun | MATCH/DIFF)

`rerun` quotes the fresh capture line (or the results-JSON value) at the frozen precision; `note` records the comparison class (exact, precision-limited, derived). Rows are grouped by lane in the frozen order.

### QW4_GRID_RATIONALS

| id | number | reported | rerun | verdict |
|---|---|---|---|---|
| GRID-01 | c/canonical R (Mpc) | 1.026156 | `measured: b = [203.17887620878798, 203.17887620878798]  (R = [1.0261559404484242, 1.0261559404484242] Mpc)` | **MATCH** |
| GRID-02 | c/canonical b = 198R | 203.1789 | `measured: b = [203.17887620878798, 203.17887620878798]  (R = [1.0261559404484242, 1.0261559404484242] Mpc)` | **MATCH** |
| GRID-03 | c/canonical x = xta | 112.12474 | `xta   = 112.12474168671008  robust [112.124741686, 112.124741687]` | **MATCH** |
| GRID-04 | c/canonical A = T(0.8R) | 114.45195 | `114.4519533328090559920906559300 (JSON bounds A_T08R)` | **MATCH** |
| GRID-05 | c/canonical B = T(0.96R) | 118.95497 | `118.9549690136262799306867097085 (JSON bounds B_T096R)` | **MATCH** |
| GRID-06 | c/canonical T(R) | 119.97225 | `measured: T(R) = [119.97224734654422119944612720932841307393, 119.97224734654422119944612720932841314638]` | **MATCH** |
| GRID-07 | c/canonical q = B-1 | 117.95497 | `measured: q = [117.95496901362627993068670970853106582726, 117.95496901362627993068670970853106588167]  (lo...` | **MATCH** |
| GRID-08 | c/canonical gap T-B | 1.017278 | `measured: T(R) - T(0.96R) = [1.0172783329179412687594175007973471922699, 1.01727833291794126875941750079734...` | **MATCH** |
| GRID-09 | c/canonical h | 1.089872 | `measured: h = [1.0898716053671017380131213296282292816231, 1.0898716053671017380131213296282294084971]  vs ...` | **MATCH** |
| GRID-10 | c/canonical L | 0.222590 | `measured: L = 0.22258957511451627 (y range [25.134050897929111, 26.181303018676157], y >= 1: True)` | **MATCH** |
| GRID-11 | c/canonical f_worst | 0.990914848 | `measured: f_worst = 0.99091484806378216 (exact rational see json (outward 60-digit))` | **MATCH** |
| GRID-12 | m/canonical f_worst | 0.990998438 | `measured: f_worst = 0.99099843834251433 (exact rational see json (outward 60-digit))` | **MATCH** |
| GRID-13 | p/canonical f_worst | 0.990826805 | `measured: f_worst = 0.99082680499363829 (exact rational see json (outward 60-digit))` | **MATCH** |
| GRID-14 | c/alt R (Mpc) | 1.026252 | `measured: b = [203.19791796249393, 203.19791796249393]  (R = [1.0262521109216864, 1.0262521109216864] Mpc)` | **MATCH** |
| GRID-15 | c/alt b | 203.1979 | `measured: b = [203.19791796249393, 203.19791796249393]  (R = [1.0262521109216864, 1.0262521109216864] Mpc)` | **MATCH** |
| GRID-16 | m/alt f_worst | 0.991111325 | `measured: f_worst = 0.99111132499233889 (exact rational see json (outward 60-digit))` | **MATCH** |
| GRID-17 | alt x = xta | 123.27272 | `xta   = 123.27271736087833  robust [123.27271736, 123.272717361]` | **MATCH** |
| GRID-18 | largest composite interval width | 1.282e-34 | `1.2819193287315497346e-34 (max hi-lo over all JSON bounds)` | **MATCH** |
| GRID-19 | T1 catching b (canonical) | 197.08350992252434 | `[low-muR] c/canonical: premise K6 FAILS as planted / measured b = [197.08350992252434, 197.08350992252434] ...` | **MATCH** |
| GRID-20 | T1 catching b (alt) | 197.1019804236191 | `[low-muR] c/alt: premise K6 FAILS as planted / measured b = [197.1019804236191, 197.1019804236191]  (R = [0...` | **MATCH** |
| GRID-21 | T2 catching gap m/alt | 1.044043937027613 | `[outer-jump] m/alt: premise K9 FAILS as planted / measured T(R) - T(0.96R) = [1.044043937027613656333863379...` | **MATCH** |
| GRID-22 | C0 replay worst f | 0.990915 | `c/canonical  1.02616  203.179  118.95497 119.97225   0.990915` | **MATCH** |

### QW4_FORMATION

| id | number | reported | rerun | verdict |
|---|---|---|---|---|
| FORM-01 | R1 tau* (E1 canonical) | 134.4199 | `terminated: SHELL_CROSSING at tau=134.4199 (step 6943, wall 3.6s)` | **MATCH** |
| FORM-02 | R2 tau* (E1 alt) | 154.9558 | `terminated: SHELL_CROSSING at tau=154.9558 (step 7134, wall 3.6s)` | **MATCH** |
| FORM-03 | R3 tau* (E2 canonical) | 75.3630 | `terminated: SHELL_CROSSING at tau=75.3630 (step 4688, wall 2.4s)` | **MATCH** |
| FORM-04 | R4 tau* (E1 mu-var) | 133.1150 | `terminated: SHELL_CROSSING at tau=133.1150 (step 6810, wall 3.5s)` | **MATCH** |
| FORM-05 | R5 tau* (scale 54.633) | 53.2836 | `terminated: SHELL_CROSSING at tau=53.2836 (step 5362, wall 2.8s)` | **MATCH** |
| FORM-06 | R6 tau* (scale 218.534) | 323.5038 | `terminated: SHELL_CROSSING at tau=323.5038 (step 8675, wall 4.3s)` | **MATCH** |
| FORM-07 | R7 tau* (lam_max 50) | 194.7262 | `terminated: SHELL_CROSSING at tau=194.7262 (step 9671, wall 5.1s)` | **MATCH** |
| FORM-08 | R1 contact depth | 2.60e-12 | `-2.600586e-12 (R1 SHELL_CROSSING dX)` | **MATCH** |
| FORM-09 | R1 contact X | 113.13 | `details: {"SHELL_CROSSING": "pair 0,1: dX=-2.600586e-12 <= 0 at X=113.129572"}` | **MATCH** |
| FORM-10 | C1 err(1604) | 2.262e-08 | `N=1604: ok=True resid=2.02e-10 rel_err=2.262e-08` | **MATCH** |
| FORM-11 | C1 convergence ratios | 4.01/4.01 | `measured:  rel_err(N)=['3.632e-07', '9.058e-08', '2.262e-08']; ratios=['4.01', '4.01'] // measured:  rel_er...` | **MATCH** |
| FORM-12 | C3 exact witness identities | 7/7 | `measured:  7/7 exact-rational identities hold` | **MATCH** |
| FORM-13 | C4 pairwise spread | 2.90e-16 | `canonical: ok=True multistart_spread=2.90e-16 resid=8.57e-14 max/p/=0.000318 (margin 9.997e-01) iters=31` | **MATCH** |
| FORM-14 | C4 residuals canonical/alt | 8.57e-14 / 8.19e-14 | `canonical: ok=True multistart_spread=2.90e-16 resid=8.57e-14 max/p/=0.000318 (margin 9.997e-01) iters=31 //...` | **MATCH** |
| FORM-15 | C4 max abs p canonical/alt | 3.18e-4 / 2.63e-4 | `canonical: ok=True multistart_spread=2.90e-16 resid=8.57e-14 max/p/=0.000318 (margin 9.997e-01) iters=31 //...` | **MATCH** |
| FORM-16 | C5 lambda_min canonical | 2.447744e-04 | `canonical: lambda_min=2.447744e-04 (scale W''max=1.001e+00; lumped_fallback=False); random draws positive 2...` | **MATCH** |
| FORM-17 | C5 lambda_min alt | 2.447286e-04 | `alt: lambda_min=2.447286e-04 (scale W''max=1.001e+00; lumped_fallback=False); random draws positive 200/200...` | **MATCH** |
| FORM-18 | C5 seeded draws positive | 200/200 | `canonical: lambda_min=2.447744e-04 (scale W''max=1.001e+00; lumped_fallback=False); random draws positive 2...` | **MATCH** |
| FORM-19 | C6 bulk residuals (120/240/480) | 1.30e-02/1.03e-02/9.39e-03 | `n_lambda=120: BULK residual=1.303e-02 [diag cubic 1.278e-02; worst bulk x=135.32; norm 1.491e+00] / WIDE-gr...` | **MATCH** |
| FORM-20 | C6 refinement factors | 1.27/1.09 | `measured:  BULK residuals(120/240/480)=['1.303e-02', '1.025e-02', '9.385e-03']; factors per doubling=['1.27...` | **MATCH** |
| FORM-21 | C6b divergence | 3.876e-04 | `measured:  outer-shell trajectory divergence=3.876e-04 (span0=112.125)` | **MATCH** |
| FORM-22 | K-E1 drift | 3.318e-04 | `measured:  condition=SHELL_CROSSING, tau=134.4199, steps=6943, X_min_end=113.1296, pmax_end=5.7342799866947...` | **MATCH** |
| FORM-23 | K-E1 shell-leg relative | 2.823e-07 | `[K-E1 leg audit diagnostics] shell-leg disagreement=2.823e-07 rel; F-leg disagreement=3.320e-04 rel (scale ...` | **MATCH** |
| FORM-24 | K-E1 ladder drift (480,961) | 1.915e-04 | `measured:  condition=SHELL_CROSSING, tau=323.5038, steps=8675, X_min_end=207.9904, pmax_end=1.3175572039021...` | **MATCH** |
| FORM-25 | K-E2 drift | 3.107e-04 | `measured:  condition=SHELL_CROSSING, tau=133.1150, steps=6810, X_min_end=112.5913, pmax_end=5.5621426050790...` | **MATCH** |
| FORM-26 | K-E3 twin shift | 3.3x gate | `observed: drift_rel=3.307e-04 (gate 1e-4; ratio 3.3x); absolute shift vs single-count trajectory 4.318e-05;...` | **MATCH** |
| FORM-27 | run tally | 16/20 checks PASS | `QW4_FORMATION COMPLETE: 16/20 checks PASS.` | **MATCH** |
| FORM-28 | R1 E_total(0) | 28.123 | `[K-E1 leg audit diagnostics] shell-leg disagreement=2.823e-07 rel; F-leg disagreement=3.320e-04 rel (scale ...` | **MATCH** |

### QW4_G0B_FLUX

| id | number | reported | rerun | verdict |
|---|---|---|---|---|
| G0B-01 | K1 symbolic residual | 0 | `K1 exact identity (symbolic witness, J=-N grad xi): measured = residual = 0 threshold = exactly 0 -> PASS /...` | **MATCH** |
| G0B-02 | K3 finest max rel residual | 1.149e-13 | `synthetic nt=800 nr=1600: max rel residual 1.149e-13, median 2.848e-14; slipped max 7.856e-01, median 7.567...` | **MATCH** |
| G0B-03 | K3 convergence order | 2.87 | `K3 smooth convergence: measured = finest max rel residual = 1.149e-13; order = 2.87 threshold = <= 1e-8 and...` | **MATCH** |
| G0B-04 | K4 corr ratio min | 0.9123 | `canonical logM  9.00: t 0.560->13.318 Gyr, z 5.52->-0.00; DeltaQ = 8.6221e+08 M_sun; I_corr = 7.8661e+08; I...` | **MATCH** |
| G0B-05 | K4 corr ratio max | 1.0068 | `canonical logM 10.45: t 0.440->13.318 Gyr, z 6.09->-0.00; DeltaQ = 2.4308e+10 M_sun; I_corr = 2.4473e+10; I...` | **MATCH** |
| G0B-06 | K4 slipped ratio min | 0.3526 | `canonical logM 10.45: t 0.440->13.318 Gyr, z 6.09->-0.00; DeltaQ = 2.4308e+10 M_sun; I_corr = 2.4473e+10; I...` | **MATCH** |
| G0B-07 | K4 slipped ratio max | 0.4281 | `canonical logM  9.00: t 0.560->13.318 Gyr, z 5.52->-0.00; DeltaQ = 8.6221e+08 M_sun; I_corr = 7.8661e+08; I...` | **MATCH** |
| G0B-08 | K4 canonical logM 9.00 DeltaQ (M_sun) | 8.6221e+08 | `canonical logM  9.00: t 0.560->13.318 Gyr, z 5.52->-0.00; DeltaQ = 8.6221e+08 M_sun; I_corr = 7.8661e+08; I...` | **MATCH** |
| G0B-09 | K4 canonical logM 9.00 I_corr | 7.8661e+08 | `canonical logM  9.00: t 0.560->13.318 Gyr, z 5.52->-0.00; DeltaQ = 8.6221e+08 M_sun; I_corr = 7.8661e+08; I...` | **MATCH** |
| G0B-10 | K4 canonical logM 9.00 I_old | 3.6909e+08 | `canonical logM  9.00: t 0.560->13.318 Gyr, z 5.52->-0.00; DeltaQ = 8.6221e+08 M_sun; I_corr = 7.8661e+08; I...` | **MATCH** |
| G0B-11 | K4 canonical logM 10.45 DeltaQ | 2.4308e+10 | `canonical logM 10.45: t 0.440->13.318 Gyr, z 6.09->-0.00; DeltaQ = 2.4308e+10 M_sun; I_corr = 2.4473e+10; I...` | **MATCH** |
| G0B-12 | K4 canonical logM 11.50 DeltaQ | 2.7658e+11 | `canonical logM 11.50: t 0.400->13.318 Gyr, z 6.30->-0.00; DeltaQ = 2.7658e+11 M_sun; I_corr = 2.7524e+11; I...` | **MATCH** |
| G0B-13 | K4 alt logM 10.45 ratio_corr | 0.9719 | `alt       logM 10.45: t 0.440->13.319 Gyr, z 6.09->0.00; DeltaQ = 2.4307e+10 M_sun; I_corr = 2.3624e+10; I_...` | **MATCH** |
| G0B-14 | benchmark D3 canonical | 0.08570 | `canonical: benchmark D3 = 0.08570, required_once = 0.39676, shortfall strict = 11.669x, once = 4.630x; best...` | **MATCH** |
| G0B-15 | benchmark D3 alt | 0.07770 | `alt: benchmark D3 = 0.07770, required_once = 0.45352, shortfall strict = 12.870x, once = 5.837x; best logM ...` | **MATCH** |
| G0B-16 | strict shortfall canonical | 11.669x | `canonical: benchmark D3 = 0.08570, required_once = 0.39676, shortfall strict = 11.669x, once = 4.630x; best...` | **MATCH** |
| G0B-17 | strict shortfall alt | 12.870x | `alt: benchmark D3 = 0.07770, required_once = 0.45352, shortfall strict = 12.870x, once = 5.837x; best logM ...` | **MATCH** |
| G0B-18 | charitable required canonical | 0.39676 | `canonical: benchmark D3 = 0.08570, required_once = 0.39676, shortfall strict = 11.669x, once = 4.630x; best...` | **MATCH** |
| G0B-19 | charitable required alt | 0.45352 | `alt: benchmark D3 = 0.07770, required_once = 0.45352, shortfall strict = 12.870x, once = 5.837x; best logM ...` | **MATCH** |
| G0B-20 | charitable shortfall canonical | 4.630x | `canonical: benchmark D3 = 0.08570, required_once = 0.39676, shortfall strict = 11.669x, once = 4.630x; best...` | **MATCH** |
| G0B-21 | charitable shortfall alt | 5.837x | `alt: benchmark D3 = 0.07770, required_once = 0.45352, shortfall strict = 12.870x, once = 5.837x; best logM ...` | **MATCH** |
| G0B-22 | best cell D3 canonical (logM 11.5) | 0.12076 | `canonical: benchmark D3 = 0.08570, required_once = 0.39676, shortfall strict = 11.669x, once = 4.630x; best...` | **MATCH** |
| G0B-23 | best cell D3 alt | 0.10930 | `alt: benchmark D3 = 0.07770, required_once = 0.45352, shortfall strict = 12.870x, once = 5.837x; best logM ...` | **MATCH** |
| G0B-24 | worst cell D3 canonical (logM 9.0) | 0.04434 | `canonical: benchmark D3 = 0.08570, required_once = 0.39676, shortfall strict = 11.669x, once = 4.630x; best...` | **MATCH** |
| G0B-25 | worst cell D3 alt | 0.04025 | `alt: benchmark D3 = 0.07770, required_once = 0.45352, shortfall strict = 12.870x, once = 5.837x; best logM ...` | **MATCH** |
| G0B-26 | V1 exact Gaussian finest | 3.418e-13 | `V1 nt=800: corrected max rel residual 3.418e-13; slipped max 1.160e+00` | **MATCH** |
| G0B-27 | V1 order | 2.53 | `V1 exact Gaussian identity (corrected sign): measured = finest 3.418e-13, order 2.53 threshold = <= 1e-10 a...` | **MATCH** |
| G0B-28 | V1 slipped finest | 1.160e+00 | `V1 nt=200: corrected max rel residual 1.135e-11; slipped max 1.160e+00` | **MATCH** |
| G0B-29 | V2 max ratio difference | 0.0014 | `V2 independent Rdot estimator: measured = max /ratio difference/ = 0.0014 threshold = <= 0.05 -> PASS` | **MATCH** |
| G0B-30 | K12 C0 max relative deviation | 2.220e-15 | `K12 C0 reader control vs R6CONV z=0: measured = max rel deviation over 18 cells = 2.220e-15 threshold = <= ...` | **MATCH** |
| G0B-31 | 18-seed ratio_corr median | 0.9824 | `secondary S-seed: 18 runs; ratio_corr median 0.9824, range [0.9288, 1.0545]; ratio_old median 0.3620` | **MATCH** |
| G0B-32 | band w=0.1 corrected median | 0.9106 | `band-width sensitivity w=0.1: ratio_corr median 0.9106, range [0.8965066541517422, 0.9601238632510004], rat...` | **MATCH** |
| G0B-33 | band w=0.2 corrected median | 0.8270 | `band-width sensitivity w=0.2: ratio_corr median 0.8270, range [0.8045123838510758, 0.8357952445208892], rat...` | **MATCH** |
| G0B-34 | Q_req/M_pass max | 0.2711 | `alt       logM  9.00: Q = 8.6692e+08 M_sun; Phi_3/c2 = 4.405e-08; Q_req/M_pass = 0.2711; rest-mass debit re...` | **MATCH** |
| G0B-35 | M1 caught (max slipped ratio) | 0.4281 | `canonical logM  9.00: t 0.560->13.318 Gyr, z 5.52->-0.00; DeltaQ = 8.6221e+08 M_sun; I_corr = 7.8661e+08; I...` | **MATCH** |

### QW4_CARRIER_BUILD

| id | number | reported | rerun | verdict |
|---|---|---|---|---|
| CAR-01 | K1 worst abs deficit diff | 4.79e-04 | `K1 deficit reproduction: PASS (worst /diff/ 4.79e-04 <= 0.001)` | **MATCH** |
| CAR-02 | K2 worst node error | 0.00e+00 | `K2 split identity: PASS (worst node err 0.00e+00 <= 1e-12)` | **MATCH** |
| CAR-03 | K5 C(first node) worst | 2.220e-16 | `2.220446049250313e-16 (JSON checks/K5/per_cell/*/C_first_node)` | **MATCH** |
| CAR-04 | K5 nodal reintegration error | 1.39e-17 | `1.3877787807814457e-17 (JSON checks/K5/per_cell reintegration_err)` | **MATCH** |
| CAR-05 | K6 min margin | -2.842e-14 | `-2.842170943040401e-14 (JSON checks/K6/cells margin)` | **MATCH** |
| CAR-06 | K7 normalised residual (rep. cell) | 7.1063e-02 | `0.07106330466118223 (JSON K7 representative_normalized_residual)` | **MATCH** |
| CAR-07 | K7 lambda* (rep. cell) | 1.353e-06 | `K7 held test (30 cells): FAIL; representative c/canonical compatible=False norm_resid=7.106e-02 lambda*=1.3...` | **MATCH** |
| CAR-08 | K7 structural kill width (u) | 414.8615 | `414.8615442408273 (JSON K7 width_u)` | **MATCH** |
| CAR-09 | K7 residual restricted u<=x | 1.3588e-01 | `0.1358778637613823 (JSON K7 cells[0].norm_residual_inner_u_le_x)` | **MATCH** |
| CAR-10 | K7 grid guard drift | 3.22e-03 | `0.0032191495770706735 (JSON K7 grid_guard_drift)` | **MATCH** |
| CAR-11 | K7 grid guard worst | 4.309e-03 | `grid-convergence guard: 0/30 pass (drift <= 1e-06); worst drift 4.309e-03` | **MATCH** |
| CAR-12 | K7 min residual over 30 cells | 3.4131e-05 | `3.4130727771046254e-05 (JSON K7 cells[11])` | **MATCH** |
| CAR-13 | K8 planted rho_min | -1.087e-05 | `K8 planted negative shell: CAUGHT at cell 513 (planted 513), rho_min -1.087e-05` | **MATCH** |
| CAR-14 | K8 planted cell index | 513 | `K8 planted negative shell: CAUGHT at cell 513 (planted 513), rho_min -1.087e-05` | **MATCH** |
| CAR-15 | K9a min deficit | 23.552283 | `23.55228320961561 (JSON K9a plantings[16].deficit_after)` | **MATCH** |
| CAR-16 | K9b final abs residual | 2.84e-14 | `c/canonical  deficit0 22.890769 cure 22.890768898 residual 2.84e-14` | **MATCH** |
| CAR-17 | positive-control residual | 2.4859e-12 | `2.485936728796004e-12 (JSON twin.normalized_residual)` | **MATCH** |
| CAR-18 | positive-control lambda* | 1.0000000000489 | `1.0000000000488654 (JSON twin.lambda_star)` | **MATCH** |
| CAR-19 | positive-control rho_0 | 0.031833921916 | `0.031833921916050875 (JSON twin.rho0_fitted)` | **MATCH** |
| CAR-20 | positive-control convergence ratio | 3.9958 | `3.9957721631089034 (JSON twin.convergence_ratio_expected_4)` | **MATCH** |
| CAR-21 | checks passed | 8/9 | `QW4_CARRIER_BUILD COMPLETE: 8/9 checks PASS` | **MATCH** |
| CAR-22 | machinery exact cubic | 2.220e-16 | `M1 exact cubic field: max /phi - (u^2-1)/2/ = 2.220e-16  threshold 1e-12  PASS` | **MATCH** |
| CAR-23 | machinery Simpson | 5.329e-14 | `M2 cubic field vs per-cell Simpson: max /dphi/ = 5.329e-14  threshold 1e-12  PASS` | **MATCH** |
| CAR-24 | R_rep max carrier C_rep | 1.655347 | `PROFILE c/canonical: x_ta=112.1247 C_rep(x)=1.655347 C_rep_max=1.655347 rho_max=9.322e-05 zero-density cell...` | **MATCH** |
| CAR-25 | R_rep rho_max | 9.322e-05 | `PROFILE c/canonical: x_ta=112.1247 C_rep(x)=1.655347 C_rep_max=1.655347 rho_max=9.322e-05 zero-density cell...` | **MATCH** |
| CAR-26 | R_rep zero cell densities | 3798 of 4007 | `PROFILE c/canonical: x_ta=112.1247 C_rep(x)=1.655347 C_rep_max=1.655347 rho_max=9.322e-05 zero-density cell...` | **MATCH** |
| CAR-27 | S1 literal C(first node) canonical | 59.486124 | `S1 literal constant compensation (DEPARTURES D2): K5 regular-core fails in 30/30 cells; C(first node) = w_b...` | **MATCH** |

### QW4_A4_HUD_JOIN

| id | number | reported | rerun | verdict |
|---|---|---|---|---|
| A4-01 | N pairs at 10 arcsec | 0 | `N pairs = 0 (join_qw4_a4.out)` | **MATCH** |
| A4-02 | E kNN (primary) | 1.977922e-06 | `E_1 = 1.977922e-06  (Poisson P(0) = exp(-E_1) = 0.999998022)` | **MATCH** |
| A4-03 | P(0) | 0.999998022 | `E_1 = 1.977922e-06  (Poisson P(0) = exp(-E_1) = 0.999998022)` | **MATCH** |
| A4-04 | E bounding box | 1.944620e-06 | `density 2 (global bounding box): A = 10471.03 deg^2, rho = 0.010028 deg^-2, E_2 = 1.944620e-06  P(0)=0.9999...` | **MATCH** |
| A4-05 | closest sealed-to-HUD separation (arcsec) | 3096.024 | `AGC 242019  nearest HUD AGC 249428      3096.024 arcsec  (   0.8600 deg)` | **MATCH** |
| A4-06 | HUD internal NN min (arcsec) | 1207.482 | `internal HUD-HUD nearest neighbour: min 1207.482 arcsec, 5th pct 3114.411, median 12730.395` | **MATCH** |
| A4-07 | HUD internal NN 5th pct (arcsec) | 3114.411 | `internal HUD-HUD nearest neighbour: min 1207.482 arcsec, 5th pct 3114.411, median 12730.395` | **MATCH** |
| A4-08 | HUD internal NN median (arcsec) | 12730.395 | `internal HUD-HUD nearest neighbour: min 1207.482 arcsec, 5th pct 3114.411, median 12730.395` | **MATCH** |
| A4-09 | frozen set sha256 | f56e02b827c6dcd06bed96c8fd1afd6092270d14b758233a7cb1e29f080d049 | `f56e02b827c6dcd06bed96c8fd1afd6092270d14b7582333a7cb1e29f080d049` | **DIFF** |
| A4-10 | empty pair-set sha256 | e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855 | `sha256(empty string)        : e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855  (must equal...` | **MATCH** |
| A4-11 | parent sizes L/H/F | 115/105/9 | `set sizes test T1 (frozen: 115/105/9): /L/=115 /H/=105 /F/=9  PASS` | **MATCH** |
| A4-12 | L minus (H union F) | {AGC 114905} | `FRD1 all twelve objects           : 12  [103435, 114905, 121790, 189096, 198477, 198540, 219199, 226721, 23...` | **MATCH** |
| A4-13 | power floor N_min | 46 | `N_max = 8 < N_min = 46 (join_qw4_a4.out)` | **MATCH** |
| A4-14 | 2-sigma resolution at N=8 (dex) | 0.239 | `N=  8: sigma_median = 0.119 dex -> 2 sigma resolves 0.239 dex (line 0.10)` | **MATCH** |
| A4-15 | 2-sigma resolution at N=46 | 0.100 | `N= 46: sigma_median = 0.050 dex -> 2 sigma resolves 0.100 dex (line 0.10)` | **MATCH** |
| A4-16 | K4' hits | 821 | `hits 821, rate 8.2100e-04 per draw, analytic 8.6522e-04 per draw, ratio 0.9489 +- 0.0331 (4 sigma 0.1325)  ...` | **MATCH** |
| A4-17 | K4' measured rate | 8.2100e-04 | `hits 821, rate 8.2100e-04 per draw, analytic 8.6522e-04 per draw, ratio 0.9489 +- 0.0331 (4 sigma 0.1325)  ...` | **MATCH** |
| A4-18 | K4' analytic rate | 8.6522e-04 | `hits 821, rate 8.2100e-04 per draw, analytic 8.6522e-04 per draw, ratio 0.9489 +- 0.0331 (4 sigma 0.1325)  ...` | **MATCH** |
| A4-19 | K4' ratio +- sigma | 0.9489 +- 0.0331 | `hits 821, rate 8.2100e-04 per draw, analytic 8.6522e-04 per draw, ratio 0.9489 +- 0.0331 (4 sigma 0.1325)  ...` | **MATCH** |
| A4-20 | K4' implied 10-arcsec expectation | 1.824e-06 | `implied total E at 10 arcsec (same rate, exact theta^2 scaling): 1.824e-06 vs S2 box 1.945e-06` | **MATCH** |
| A4-21 | duplicate HUD-HUD pairs within 10 arcsec | 0 of 105 | `RAW10 rows                        : 91 AGC-hud + 0 AGC-sparc + 14 non-AGC (SPARC)  (closure_2026_12_09/RAW1...` | **MATCH** |
| A4-22 | duplicate parent pairs within 10 arcsec | 0 of 115 | `RAW10 rows                        : 91 AGC-hud + 0 AGC-sparc + 14 non-AGC (SPARC)  (closure_2026_12_09/RAW1...` | **MATCH** |
| A4-23 | M1 planted pair separation (arcsec) | 2.9999999999999356 | `pairs found 1 ; synthetic pair [(121790, 999001, 2.9999999999999356)]` | **MATCH** |
| A4-24 | M2 separation at 60 arcsec | 29.999999999999968 | `at theta=60": decoy pairs 1 [(189096, 999002, 29.999999999999968)]` | **MATCH** |
| A4-25 | M3 duplicate separation | 0.0 | `synthetic pair [(198477, 999003, 0.0)] (mutate .out)` | **MATCH** |
| A4-26 | K1 self-join pairs | 8 | `pairs 8, max separation 0.000000 arcsec (K1 self-join)` | **MATCH** |
| A4-27 | K1 max self separation (arcsec) | 0.000000 | `pairs 8, max separation 0.000000 arcsec  PASS (threshold: 8 pairs, all 0.000)` | **MATCH** |

### QW4_LENSING_HALF

| id | number | reported | rerun | verdict |
|---|---|---|---|---|
| LENS-01 | K2a point-mass deflection worst | 1.04e-13 | `u=10    R=3.7659e+21 m  alpha_num=9.9877070328e-08  alpha_ana=9.9877070328e-08  rel=1.04e-13` | **MATCH** |
| LENS-02 | K2b Plummer kappa worst | 3.38e-10 | `R/s=5.0   kappa_num=2.8322994911e-04  kappa_ana=2.8322994920e-04  rel=3.38e-10` | **MATCH** |
| LENS-03 | K2c Plummer ESD worst | 1.16e-13 | `R/s=0.5   DeltaSigma_num=1.0638918747e-01  closed=1.0638918747e-01  rel=1.16e-13` | **MATCH** |
| LENS-04 | K2d shear identity worst | 3.14e-12 | `3.150480e-12 (K2d_gamma_identity measured)` | **DIFF** |
| LENS-05 | kappa_bg canonical | -2.3215000734e-02 | `kappa_bg = -D_eff Lambda_nd L/(6) analytic = -2.321500073385e-02 ; quadrature = -2.321500073384e-02 (rel 2....` | **MATCH** |
| LENS-06 | kappa_bg alt | -3.3905328634e-02 | `kappa_bg = -D_eff Lambda_nd L/(6) analytic = -3.390532863393e-02 ; quadrature = -3.390532863392e-02 (rel 2....` | **MATCH** |
| LENS-07 | kappa_exc canonical | 1.387779e-17 | `K3_kappa_exc_canonical               measured = 1.387779e-17         <= 2.321500e-14 -> PASS` | **MATCH** |
| LENS-08 | kappa_exc alt | 6.938894e-18 | `K3_kappa_exc_alt                     measured = 6.938894e-18         <= 3.390533e-14 -> PASS` | **MATCH** |
| LENS-09 | ESD contrast canonical | 1.465494e-14 | `K3_ESD_contrast_canonical            measured = 1.465494e-14         <= 1.000000e-12 -> PASS` | **MATCH** |
| LENS-10 | ESD contrast alt | 1.465494e-14 | `K3_ESD_contrast_canonical            measured = 1.465494e-14         <= 1.000000e-12 -> PASS` | **MATCH** |
| LENS-11 | kappa_bg ratio 2L/L | 2.0000000000 | `kappa_bg at 2L = -4.643000146769e-02 ; ratio = 2.0000000000 (absolute value scales with L)` | **MATCH** |
| LENS-12 | uniform Sigma column (kg/m^2) | 0.6140056 | `ESD of the uniform column: Sigma = rho_Lambda L = 6.140056e-01 kg/m^2 ; Sigma_bar = Sigma ; DeltaSigma = 0 ...` | **MATCH** |
| LENS-13 | uniform Sigma column (Msun/kpc^2) | 2.94e8 | `0.6140056 kg/m^2 -> 2.9408e8 Msun/kpc^2` | **MATCH** |
| LENS-14 | lens Sigma(100 kpc) (kg/m^2) | 0.0428 | `0.0427518 kg/m^2 (kappa_lens(100 kpc) x Sigma_crit)` | **MATCH** |
| LENS-15 | lens Sigma(100 kpc) (Msun/kpc^2) | 2.05e7 | `2.0476e7 Msun/kpc^2` | **MATCH** |
| LENS-16 | M_spur at 100 kpc (Msun) | 2.7114e+08 | `canonical M_spur(R)=Lambda R^3/(4G): 2.7114e+08 Msun at 100 kpc ; 2.7114e+11 Msun at 1 Mpc (M_b = 1e11 Msun)` | **MATCH** |
| LENS-17 | M_spur at 1 Mpc (Msun) | 2.7114e+11 | `canonical M_spur(R)=Lambda R^3/(4G): 2.7114e+08 Msun at 100 kpc ; 2.7114e+11 Msun at 1 Mpc (M_b = 1e11 Msun)` | **MATCH** |
| LENS-18 | Sigma_spur (kg/m^2) | -1.1386e-18 | `uniform Sigma_spur = -Lambda_nd L/(24 pi G) = -1.1386e-18 kg/m^2 ; its DeltaSigma = 0 exactly` | **MATCH** |
| LENS-19 | M3c kappa shift canonical | -6.9645e-02 | `M3c_phi_alone_canonical                        CAUGHT    {'shift': '-6.9645e-02', 'predicted': '-6.9645e-02...` | **MATCH** |
| LENS-20 | M3c kappa shift alt | -1.0172e-01 | `M3c_phi_alone_alt                              CAUGHT    {'shift': '-1.0172e-01', 'predicted': '-1.0172e-01...` | **MATCH** |
| LENS-21 | M4 lensing mass from 1 m | 7.4918e+09 | `M4_unfitted_c_canonical                        CAUGHT    {'measured': '7.4918e+09', 'predicted': '7.4918e+0...` | **MATCH** |
| LENS-22 | M1b predicted/measured canonical | -4.643001e-02 | `-4.6430001468e-02 -> -4.643000e-02 at 7 s.f.` | **DIFF** |
| LENS-23 | M1b predicted/measured alt | -6.781066e-02 | `alt       kappa_exc = -6.7810657268e-02 ; predicted -Lambda_nd D_eff L/3 = -6.7810657268e-02 ; ratio = 1.00...` | **MATCH** |
| LENS-24 | KA2 raw residual | 2.142897e-02 | `K4_KA2_raw_canonical                 measured = 2.142897e-02         <= 1.000000e-03 -> FAIL` | **MATCH** |
| LENS-25 | KA2 rec() residual | 2.083153e-04 | `K4_KA2_after_next_term_canonical     measured = 2.083153e-04         <= 1.000000e-03 -> PASS` | **MATCH** |
| LENS-26 | KA1 residual | 0.0 | `K3_ESD_uniform_canonical             measured = 0.000000e+00         <= 4.280000e-14 -> PASS` | **MATCH** |
| LENS-27 | KA3 residual canonical/alt | 0.0 / 1.11e-16 | `the record's weak-lensing limit at Lambda -> 0 (K4), and the reported digits (K9 + misreading sizes). // al...` | **MATCH** |
| LENS-28 | check tally | 29 checks, 27 PASS | `checks: 29, passed 27, failed: ['K4_KA2_raw_alt', 'K4_KA2_raw_canonical'] // checks: 29, passed 27, failed:...` | **MATCH** |
| LENS-29 | twins caught | 12/12 | `twins: 12 caught 12 ; controls: 4 passed 4 // twins: 12 caught 12 ; controls: 4 passed 4` | **MATCH** |
| LENS-30 | controls passed | 4/4 | `wrote QW4_LENSING_HALF_results.json // wrote QW4_LENSING_HALF_results.json` | **MATCH** |
| LENS-31 | Lambda_nd r_M^2 canonical | 7.732e-12 | `r_M(1e11)=3.7659e+20 m = 12.204 kpc ; Lambda_nd r_M^2=7.732e-12 (O(eps)-small) ; Lambda_t R^3/(3GM) at r_M=...` | **MATCH** |
| LENS-32 | Lambda_nd r_M^2 alt | 9.344e-12 | `r_M(1e11)=3.4256e+20 m = 11.102 kpc ; Lambda_nd r_M^2=9.344e-12 (O(eps)-small) ; Lambda_t R^3/(3GM) at r_M=...` | **MATCH** |
| LENS-33 | Lambda_nd r^2 at 100 kpc canonical | 5.19e-10 | `5.191199164830768e-10 (Lambda_nd x (100 kpc)^2)` | **MATCH** |
| LENS-34 | Lambda_nd r^2 at 100 kpc alt | 7.58e-10 | `7.581706230846008e-10 (Lambda_nd x (100 kpc)^2)` | **MATCH** |
| LENS-35 | 4GDeltaSigma canonical at 30 kpc | 8.680050e-11 | `4.910690e-11 m/s^2 (K4(v) canonical R=30 kpc)` | **DIFF** |
| LENS-36 | 4GDeltaSigma canonical at 100 kpc | 1.234298e-11 | `canonical R=100   kpc  4G DeltaSigma=1.234298e-11 m/s^2  DeltaSigma=22133319.430779 Msun/kpc^2` | **MATCH** |
| LENS-37 | 4GDeltaSigma canonical at 300 kpc | 3.907653e-12 | `canonical R=300   kpc  4G DeltaSigma=3.907653e-12 m/s^2  DeltaSigma=7007166.980800 Msun/kpc^2` | **MATCH** |
| LENS-38 | DeltaSigma canonical at 30 kpc | 1.55649834e+08 | `88058024.422708 Msun/kpc^2 (K4(v) canonical R=30 kpc)` | **DIFF** |
| LENS-39 | DeltaSigma canonical at 100 kpc | 2.21333194e+07 | `canonical R=100   kpc  4G DeltaSigma=1.234298e-11 m/s^2  DeltaSigma=22133319.430779 Msun/kpc^2` | **MATCH** |
| LENS-40 | DeltaSigma canonical at 300 kpc | 7.00716698e+06 | `canonical R=300   kpc  4G DeltaSigma=3.907653e-12 m/s^2  DeltaSigma=7007166.980800 Msun/kpc^2` | **MATCH** |
| LENS-41 | 4GDeltaSigma alt at 30 kpc | 5.278582e-11 | `alt       R=30    kpc  4G DeltaSigma=5.278582e-11 m/s^2  DeltaSigma=94655025.165967 Msun/kpc^2` | **MATCH** |
| LENS-42 | 4GDeltaSigma alt at 100 kpc | 1.347472e-11 | `alt       R=100   kpc  4G DeltaSigma=1.347472e-11 m/s^2  DeltaSigma=24162736.098572 Msun/kpc^2` | **MATCH** |
| LENS-43 | 4GDeltaSigma alt at 300 kpc | 4.285750e-12 | `alt       R=300   kpc  4G DeltaSigma=4.285750e-12 m/s^2  DeltaSigma=7685165.238065 Msun/kpc^2` | **MATCH** |
| LENS-44 | DeltaSigma alt at 30 kpc | 9.46550252e+07 | `alt       R=30    kpc  4G DeltaSigma=5.278582e-11 m/s^2  DeltaSigma=94655025.165967 Msun/kpc^2` | **MATCH** |
| LENS-45 | DeltaSigma alt at 100 kpc | 2.41627361e+07 | `alt       R=100   kpc  4G DeltaSigma=1.347472e-11 m/s^2  DeltaSigma=24162736.098572 Msun/kpc^2` | **MATCH** |
| LENS-46 | DeltaSigma alt at 300 kpc | 7.68516524e+06 | `alt       R=300   kpc  4G DeltaSigma=4.285750e-12 m/s^2  DeltaSigma=7685165.238065 Msun/kpc^2` | **MATCH** |
| LENS-47 | Lambda O(eps2) depletion at 30 kpc (%) | 0.0049 | `4.881e-05 = 0.004881 %` | **MATCH** |
| LENS-48 | depletion at 100 kpc (%) | 0.181 | `1.809e-03 = 0.1809 %` | **MATCH** |
| LENS-49 | depletion at 300 kpc (%) | 5.01 | `5.006e-02 = 5.006 %` | **MATCH** |
| LENS-50 | r_Lambda truncation (Mpc) | 0.652 | `canonical r_Lambda=(3GM/Lambda_t)^(1/3) = 2.0105e+22 m = 0.6516 Mpc` | **MATCH** |
| LENS-51 | K1a symbolic psi' residual | 0 exactly | `residual = 0 (K1a_half_sum_derivative)` | **MATCH** |
| LENS-52 | K1b background equation residuals | 0 | `residual = 0 (K1b_background_E1 and _N)` | **MATCH** |
| LENS-53 | K1c exact de Sitter EB/EN max relative | 1.80e-16 | `r/Lambda^-1/2 = 0.3  EB = -1.616974e-17   /residual//(r^2 Lambda/K) = 1.797e-16` | **MATCH** |

### QW4_BOLTZ

| id | number | reported | rerun | verdict |
|---|---|---|---|---|
| BOLTZ-01 | z_rec | 1281.4 | `z_rec 1281.4 (CAMB zstar 1090.03); r_s 129.47 Mpc (CAMB rstar 144.21); l_A 337.0 (CAMB 301.9)` | **MATCH** |
| BOLTZ-02 | CAMB zstar | 1090.03 | `z_rec 1281.4 (CAMB zstar 1090.03); r_s 129.47 Mpc (CAMB rstar 144.21); l_A 337.0 (CAMB 301.9)` | **MATCH** |
| BOLTZ-03 | eta_rec (Mpc) | 247.99 | `247.99 Mpc (recomb.out)` | **MATCH** |
| BOLTZ-04 | r_s (Mpc) | 129.47 | `z_rec 1281.4 (CAMB zstar 1090.03); r_s 129.47 Mpc (CAMB rstar 144.21); l_A 337.0 (CAMB 301.9)` | **MATCH** |
| BOLTZ-05 | CAMB rstar (Mpc) | 144.21 | `z_rec 1281.4 (CAMB zstar 1090.03); r_s 129.47 Mpc (CAMB rstar 144.21); l_A 337.0 (CAMB 301.9)` | **MATCH** |
| BOLTZ-06 | l_A | 337.0 | `z_rec 1281.4 (CAMB zstar 1090.03); r_s 129.47 Mpc (CAMB rstar 144.21); l_A 337.0 (CAMB 301.9)` | **MATCH** |
| BOLTZ-07 | CAMB l_A | 301.9 | `z_rec 1281.4 (CAMB zstar 1090.03); r_s 129.47 Mpc (CAMB rstar 144.21); l_A 337.0 (CAMB 301.9)` | **MATCH** |
| BOLTZ-08 | tau(z_rec) | 0.196 | `tau_model(z_rec) 0.196 vs fitted 0.0697; visibility FWHM 151 in z` | **MATCH** |
| BOLTZ-09 | visibility FWHM in z | 151 | `tau_model(z_rec) 0.196 vs fitted 0.0697; visibility FWHM 151 in z` | **MATCH** |
| BOLTZ-10 | L1(a) flatness | 1.18 | `L1 (SW plateau): flatness 1.18 vs 1.30 -> PASS; level 9.504e-09 vs A_s T0^2 1.239e-10 (ratio 76.68, thr 25%...` | **MATCH** |
| BOLTZ-11 | L1(b) SW plateau | 9.504e-09 | `L1 (SW plateau): flatness 1.18 vs 1.30 -> PASS; level 9.504e-09 vs A_s T0^2 1.239e-10 (ratio 76.68, thr 25%...` | **MATCH** |
| BOLTZ-12 | L1(b) A_s T0^2 | 1.239e-10 | `L1 (SW plateau): flatness 1.18 vs 1.30 -> PASS; level 9.504e-09 vs A_s T0^2 1.239e-10 (ratio 76.68, thr 25%...` | **MATCH** |
| BOLTZ-13 | L1(b) ratio | 76.68 | `L1 (SW plateau): flatness 1.18 vs 1.30 -> PASS; level 9.504e-09 vs A_s T0^2 1.239e-10 (ratio 76.68, thr 25%...` | **MATCH** |
| BOLTZ-14 | T0 | -0.239 | `L1 (SW plateau): flatness 1.18 vs 1.30 -> PASS; level 9.504e-09 vs A_s T0^2 1.239e-10 (ratio 76.68, thr 25%...` | **MATCH** |
| BOLTZ-15 | L2 l_peak | 224 | `L2 (acoustic scale): l_A 337.0 vs CAMB 301.9 -> PASS; l_peak 224, l_peak/l_A 0.66 -> FAIL` | **MATCH** |
| BOLTZ-16 | L2 l_peak/l_A | 0.66 | `L2 (acoustic scale): l_A 337.0 vs CAMB 301.9 -> PASS; l_peak 224, l_peak/l_A 0.66 -> FAIL` | **MATCH** |
| BOLTZ-17 | L3 l_D | 1054.5 | `L3 (Silk envelope): l_D fit not measurable vs analytic 1054.5 -> FAIL (corr nan)` | **MATCH** |
| BOLTZ-18 | C0 TT/EE/TE | 0.032/0.033/0.019 | `C0 (record's frozen CAMB check re-run): TT 0.032, EE 0.033, TE 0.019 vs 0.1 -> PASS (record 0.018/0.026/0.0...` | **MATCH** |
| BOLTZ-19 | C1 max | 228.142 | `C1 (this code, production vs high accuracy): TT 228.142 vs 0.1 -> FAIL` | **MATCH** |
| BOLTZ-20 | K1 same-settings max rel diff | 0.00e+00 | `K1 (same settings twice): max relative difference 0.00e+00` | **MATCH** |
| BOLTZ-21 | M1 flatness | 1.43 | `M1 (sign of the driving term flipped): L1 flatness 1.43 -> FAILS as predicted` | **MATCH** |
| BOLTZ-22 | L4a/L4b/L4c/L4d | 0.000e+00 | `L4a: 0.000e+00 vs 1e-12 -> PASS` | **MATCH** |
| BOLTZ-23 | L4e record MUTATE | 2.511e+01 | `L4e (record MUTATE v=1/10): 2.511e+01 -> FAILS as predicted` | **MATCH** |
| BOLTZ-24 | L1(b) resolution sensitivity | 8.9 at Nk=60/L=300 | `no committed capture; not reproduced` | **DIFF** |
| BOLTZ-25 | C1 production settings Nk/L | 80/350 | `QW4_BOLTZ checks: L4 done; background done; running the solver (prod Nk=80 L=350; high Nk=140 L=500) // QW4...` | **MATCH** |
| BOLTZ-26 | C1 high settings Nk/L | 140/500 | `QW4_BOLTZ checks: L4 done; background done; running the solver (prod Nk=80 L=350; high Nk=140 L=500) // QW4...` | **MATCH** |

### QW4_A1_CENTRES

| id | number | reported | rerun | verdict |
|---|---|---|---|---|
| A1-01 | C0 worst abs diff | 4.91e-3 | `4.795651162819992e-3 (max abs_diff over the 16 C0 rows; .out max 4.80e-03)` | **DIFF** |
| A1-02 | C0 values reproduced | 16/16 | `16/16 C0 rows pass=True (JSON C0.rows)` | **MATCH** |
| A1-03 | C1 map rows | 21 | `rows: 21 (a1_map.out)` | **MATCH** |
| A1-04 | C1 frozen classes covered | 19/19 | `R19  heavier stellar populations (the baryon normalisation)     NO    PARTIAL            closure_2026_12_11...` | **MATCH** |
| A1-05 | C1 citation problems | 0 | `problems 0 (a1_map.out)` | **MATCH** |
| A1-06 | M1 median q range | 1.87e6 .. 2.15e12 | `canonical  G13a              3    0.9074  -1.067e+05  -1.438e+05   1.868e+06   -9.502e+17    0.000e+00 // c...` | **MATCH** |
| A1-07 | M1' median q_well range | 1.33e18 .. 2.72e23 | `alt        X-COP            12    1.5153   1.524e+07   1.130e+07   1.785e+07    1.326e+18    2.280e+11 // c...` | **MATCH** |
| A1-08 | M1' mu_req range (/Mpc) | 2.28e11 .. 1.03e14 | `alt        X-COP            12    1.5153   1.524e+07   1.130e+07   1.785e+07    1.326e+18    2.280e+11 // c...` | **MATCH** |
| A1-09 | SLACS R canonical/alt | 1.8632 / 1.7895 | `canonical  SLACS          70     1.8632     1.8600   3.25e-03 PASS // alt        SLACS          70     1.78...` | **MATCH** |
| A1-10 | SLACS rho_bar_b (kg/m^3) | 6.256e-20 | `6.255952075189045e-20 (JSON numbers/M1/*/SLACS/median_rho_bar_b)` | **MATCH** |
| A1-11 | SLACS Phi | 2.90e-6 | `2.895345780424675e-06 (JSON numbers/M1/*/SLACS/median_phi)` | **MATCH** |
| A1-12 | SLACS q generous canonical/alt | 2.147e12 / 1.999e12 | `canonical  SLACS            70    1.8632   2.147e+12   9.650e+11   4.586e+12    2.720e+23    1.033e+14 // a...` | **MATCH** |
| A1-13 | SLACS q_well canonical/alt | 2.720e23 / 2.491e23 | `canonical  SLACS            70    1.8632   2.147e+12   9.650e+11   4.586e+12    2.720e+23    1.033e+14 // a...` | **MATCH** |
| A1-14 | SLACS mu_req_well canonical/alt | 1.033e14 / 9.882e13 | `canonical  SLACS            70    1.8632   2.147e+12   9.650e+11   4.586e+12    2.720e+23    1.033e+14 // a...` | **MATCH** |
| A1-15 | X-COP R canonical/alt | 1.6448 / 1.5153 | `canonical  X-COP          12     1.6448     1.6400   4.80e-03 PASS // alt        X-COP          12     1.51...` | **MATCH** |
| A1-16 | X-COP q generous canonical/alt | 1.903e7 / 1.524e7 | `canonical  X-COP            12    1.6448   1.903e+07   1.474e+07   2.259e+07    1.705e+18    2.585e+11 // a...` | **MATCH** |
| A1-17 | X-COP q_well canonical/alt | 1.705e18 / 1.326e18 | `canonical  X-COP            12    1.6448   1.903e+07   1.474e+07   2.259e+07    1.705e+18    2.585e+11 // a...` | **MATCH** |
| A1-18 | X-COP mu_req_well canonical/alt | 2.585e11 / 2.280e11 | `canonical  X-COP            12    1.6448   1.903e+07   1.474e+07   2.259e+07    1.705e+18    2.585e+11 // a...` | **MATCH** |
| A1-19 | G13a OUT-M3 R canonical/alt | 1.5612 / 1.4311 | `canonical  G-OUT-M3        1     1.5612     1.5600   1.24e-03 PASS // alt        G-OUT-M3        1     1.43...` | **MATCH** |
| A1-20 | G13a q generous canonical/alt | 1.868e6 / 1.434e6 | `canonical  G13a              3    0.9074  -1.067e+05  -1.438e+05   1.868e+06   -9.502e+17    0.000e+00 // a...` | **MATCH** |
| A1-21 | G13a q_well canonical/alt | 1.994e18 / 1.532e18 | `canonical  G-OUT-M3          1    1.5612   1.868e+06   1.868e+06   1.868e+06    1.994e+18    2.796e+11 // a...` | **MATCH** |
| A1-22 | G13a mu_req_well canonical/alt | 2.796e11 / 2.451e11 | `canonical  G-OUT-M3          1    1.5612   1.868e+06   1.868e+06   1.868e+06    1.994e+18    2.796e+11 // a...` | **MATCH** |
| A1-23 | clock mass max SLACS (Msun) | 0.10 | `1.0262e-01 Msun (SLACS clock mass, canonical row)` | **MATCH** |
| A1-24 | clock mass max R500 (Msun) | 2.84e6 | `canonical  X-COP/set              1.6448   5.0699e+13   2.8436e+06    1.903e+07    2.585e+11` | **MATCH** |
| A1-25 | clock mass max 2 Mpc (Msun) | 1.22e7 | `canonical  G13a/G-OUT-M3          1.5612   2.2702e+13   1.2151e+07    1.868e+06    2.796e+11` | **MATCH** |
| A1-26 | missing mass SLACS/R500/2Mpc (Msun) | 1.88e11 / 5.07e13 / 2.27e13 | `canonical  SLACS/set              1.8632   1.8798e+11   1.0262e-01    2.147e+12    1.033e+14 // canonical  ...` | **MATCH** |
| A1-27 | mu/a0 ratio canonical/alt | 6.16e6 / 5.10e6 | `6.1612e6 canonical / 5.0982e6 alt (mu c^2/a0)` | **MATCH** |
| A1-28 | G13a terciles (inner->outer) | 1.16->0.60, 1.75->0.91, 2.27->1.56 | `tercile T1   MID 1.16 / 1.16  OUT 0.60 / 0.55  falls outward: True / True // canonical  G-OUT-M1        1  ...` | **MATCH** |
| A1-29 | M2a objects with 3+ radii | 0 of 258 | `## C0  reading the record (printed value vs this script, tol 5e-3) // objects in the points file: 258 ; obj...` | **MATCH** |
| A1-30 | M4 rows with free parameters flagged | 5 of 21 | `16 of 21 use only fixed parameters; the check bites on 5 row(s)` | **MATCH** |
| A1-31 | map verdict counts | 14 REFUTED / 1 STATEMENT FALSE / 1 PROVED / 1 OPEN / 1 PARTIAL / 3 NOT DERIVABLE | `R14  the screen L* as a mass scale                              NO    REFUTED            closure_2026_12_10...` | **MATCH** |
| A1-32 | M5 controls passed | 4/4 | `4/4 controls True (M5: T1 control, T2 control, T3 monotone + turning point)` | **MATCH** |
| A1-33 | verification checks | 7/7 | `verification checks passed: 7/7` | **MATCH** |

### QW4_HCK1_JUNCTION

| id | number | reported | rerun | verdict |
|---|---|---|---|---|
| HCK1-01 | C1 graded points | 5,580 | `930 points x 6 eta = 5,580 (script + JSON C1 rows)` | **MATCH** |
| HCK1-02 | C2 graded points | 512 | `512 (JSON counts/C2/points; 64 states x 2 eta x 4 s-corners from GRID 2^6)` | **MATCH** |
| HCK1-03 | C3 graded points | 32 | `states 8 x 4 points = 32; nd = 2; states failing: 0 -> C3 EXACT COUNT PASS` | **MATCH** |
| HCK1-04 | total graded points | 6,124 | `5,580 + 512 + 32 = 6,124` | **MATCH** |
| HCK1-05 | C1 count failures (per eta) | 0 | `nB != nd: 0, uncertified: 0, failures 0 at every eta` | **MATCH** |
| HCK1-06 | C2 failing states | 0 | `states with a failing point: 0` | **MATCH** |
| HCK1-07 | C3 failing states | 0 | `states failing: 0` | **MATCH** |
| HCK1-08 | M5 count-claim rejected | every eta | `M5 count-claim N_- = nd+1 = 4: rejected by exact methods: True` | **MATCH** |
| HCK1-09 | KL ratio eta=100 | 0.9982 | `eta 100: N!=3/uncertified 0; min 2.281015e-03 at (1.000,-1.50); refined 2.281015e-03 at (1.000,-1.50); medi...` | **MATCH** |
| HCK1-10 | KL ratio eta=10000 | 0.9999998 | `0.9999998162539517 (JSON ladder/10000/ratio)` | **MATCH** |
| HCK1-11 | eta=100 min abs Delta | 2.281015e-03 | `eta 100: N!=3/uncertified 0; min 2.281015e-03 at (1.000,-1.50); refined 2.281015e-03 at (1.000,-1.50); medi...` | **MATCH** |
| HCK1-12 | eta=100 median abs Delta | 2.285164e-03 | `eta 100: N!=3/uncertified 0; min 2.281015e-03 at (1.000,-1.50); refined 2.281015e-03 at (1.000,-1.50); medi...` | **MATCH** |
| HCK1-13 | eta=1000 min abs Delta | 2.404590e-04 | `eta 1000: N!=3/uncertified 0; min 2.404590e-04 at (1.000,-1.50); refined 2.404590e-04 at (1.000,-1.50); med...` | **MATCH** |
| HCK1-14 | eta=1000 median abs Delta | 2.404634e-04 | `eta 1000: N!=3/uncertified 0; min 2.404590e-04 at (1.000,-1.50); refined 2.404590e-04 at (1.000,-1.50); med...` | **MATCH** |
| HCK1-15 | eta=10000 min abs Delta | 2.418351e-05 | `eta 10000: N!=3/uncertified 0; min 2.418351e-05 at (1.000,-1.50); refined 2.418351e-05 at (1.000,-1.50); me...` | **MATCH** |
| HCK1-16 | eta x Delta at eta=10000 | 0.2418 | `10000 x 2.418351e-05 = 0.2418351` | **MATCH** |
| HCK1-17 | QZ count mismatches at eta=1000 | 22 of 104 | `104 scan points: QZ count mismatches 22; among the 82 QZ-valid points, relative difference > 1e-02 at 82 po...` | **MATCH** |
| HCK1-18 | QZ-valid points wrong > 1e-2 | 82 of 82 | `104 scan points: QZ count mismatches 22; among the 82 QZ-valid points, relative difference > 1e-02 at 82 po...` | **MATCH** |
| HCK1-19 | worst QZ relative difference | 4.371e+02 | `104 scan points: QZ count mismatches 22; among the 82 QZ-valid points, relative difference > 1e-02 at 82 po...` | **MATCH** |
| HCK1-20 | plateau (0,0) KL ratio 1000/3000/10000 | 0.3614 / 0.3614 / 0.3614 | `P0 0.00 A0 0.00 eta 1000: min 4.808e-09 median 1.330e-08 ratio 3.614e-01 // P0 0.00 A0 0.00 eta 1000: min 4...` | **MATCH** |
| HCK1-21 | V1 certified Delta at eta=100 | 2.283477762e-03 | `== V2 certified Delta at eta 100, s-hat (1,0): 0.002283477762 vs A5's printed 2.283478e-03, relative 1.04e-...` | **MATCH** |
| HCK1-22 | V1 vs A5 relative | 1.04e-07 | `== V2 certified Delta at eta 100, s-hat (1,0): 0.002283477762 vs A5's printed 2.283478e-03, relative 1.04e-...` | **MATCH** |
| HCK1-23 | V2 A5 lop ratio | 0.998185 | `== V3 A5 lop at eta 100: valid 104/104; min/median 0.998185 (A5's printed 0.9981845291749781); relative 7.7...` | **MATCH** |
| HCK1-24 | V2 relative vs A5 | 7.7e-11 | `== V3 A5 lop at eta 100: valid 104/104; min/median 0.998185 (A5's printed 0.9981845291749781); relative 7.7...` | **MATCH** |
| HCK1-25 | V3 exact vs float det worst rel | 1.137e-13 | `== V1 exact polynomial vs float det M at 9 (point, lambda): worst relative 1.137e-13 (threshold 1e-10)` | **MATCH** |
| HCK1-26 | V4 basis-invariance worst relative | 1.75e-75 | `== V4 basis invariance of abs(Delta) at eta 1000, s-hat (1,0): reversed order rel 1.75e-75; unitary mix rel...` | **MATCH** |
| HCK1-27 | R-S1 bounded states | 512/512 | `512/512 BOUNDED (JSON counts/C2/points = 512; rows R-S1 BOUNDED)` | **MATCH** |
| HCK1-28 | R-S1 G(1e3)/G(1e4) | 1.131 / 1.131 | `R-S1 class BOUNDED (G(1e3) 1.131, G(1e4) 1.131); KL subset ratio 1.000e+00 (line 1e-06) // R-S1 class BOUND...` | **MATCH** |
| HCK1-29 | R-ghost leading coefficient | 3.522812e+03 | `R-ghost kin 3.522812e+03 (> 0); diagonal s^2 coefficients ['-1', '0', '0', '-0.125']` | **MATCH** |
| HCK1-30 | Row L compensated | 2.190e-12 | `eps = 1/(2K(1+100)^2): convex True, Row L rel change 2.190e-12 (line 1e-08)` | **MATCH** |
| HCK1-31 | Row L mutant L1 | 4.906e-02 | `0.049063817272941845 (JSON rows/L/L1)` | **MATCH** |
| HCK1-32 | Row S static response e | 1.962e-08 | `1.9615384613547128e-08 (JSON rows/S/e_max)` | **MATCH** |
| HCK1-33 | M1g KL ratio | 6.221e-07 | `KL subset ratio 6.221e-07; c_h^2 -0.7600` | **MATCH** |
| HCK1-34 | M2 v_max | 2.000000 | `spectral fastest speed v_max = 2.000000 (threshold <= 1) -> SUPERLUMINAL (BITES)` | **MATCH** |
| HCK1-35 | M2 KL ratio | 0.8578 | `R-S1 BOUNDED; KL ratio 8.578e-01 (healthy 1.000e+00, rel change 1.422e-01); kin 3.523e+03` | **MATCH** |
| HCK1-36 | M1t kinematic coefficient | 3.5228e+03 | `R-ghost kin 3.522812e+03 (> 0); diagonal s^2 coefficients ['-1', '0', '0', '-0.125']` | **MATCH** |

## 6. What this establishes and what it does not

- **Establishes:** the nine lanes' headline numbers reproduce from their own committed scripts, at their printed precision, in a clean copy outside the repository, with the expected exit codes, with all `results.json` documents deep-equal, and with the criteria-first commit discipline intact for every lane.
- **Does not establish:** that any lane's physics is right. This lane compares numbers to numbers. It re-derives nothing, adopts nothing, and changes no gate word. A reproduced error is still an error; a DIFF is reported, never repaired.
- **Known scope limits:** (i) the BOLTZ lane reproduces only at its documented `--fast` settings (N1); (ii) the HCK1 scripts' own .out captures omit the mandated termination line (N3); (iii) the GRID interval-width figures are quoted from an uncommitted scratch capture but are reproducible from the results JSON (N5); (iv) the Lean halves of QW4_A1_CENTRES and QW4_CARRIER_BUILD are out of scope here (owned by the Lean verification lanes); (v) the A4 and LENSING numbers that no gate consumes are compared like all others — the table does not grade their importance.

Files: `FROZEN_CRITERIA.md` (protocol, `6ca538438f`), `compare.py`, `finalize.py`, `compare_results.json`, `verify_results.json`, `rerun/<LANE>/*` (fresh captures and logs), this report, `DEPARTURES.md`.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
