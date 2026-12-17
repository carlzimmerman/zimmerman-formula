# FROZEN CRITERIA — K11: the κ falsifier ladder and precision forecast

Lane `deepseek_push/another_kappa_attempt`. Written 2026-12-17 before the formal K11 script,
note or committed numbers. **Disclosure:** the ranking of candidate κ values was inspected in
earlier paper drafting and terminal arithmetic before this charter; the criteria and thresholds
below are fixed now. K11 is an evidence/forecast lane: no new dynamics, no gate word moves.

## Question

The flagship states "a ~3% measurement of $a_0$ separates κ=1/2 from the fixed-mean rival
0.531923 at 2σ". With K9's exact nonlinear value $\kappa_{\rm Jx}=0.5147325$ and the other
K5–K10 candidates, what is the correct nearest-rival ladder, what fractional precision on
$a_0$ separates each candidate from 1/2 at $2\sigma$, and what do current data say?

## Candidates fixed by the record

| id | value | source / status |
|---|---|---|
| Gaussian TVP | 0.5000000000 | K5/K6; d=3,p=2, dictionary (M1,M2) |
| full Jx (K9) | 0.5147325121 | exact nonlinear J_x branch at TVP matching; fixed d=3 |
| P-ME / p=1 | 0.5319230405 | fixed-mean rival / generalized p=1; same d=3 |
| d=4 Gaussian | 0.4900698… | K6/K8 d-table; excluded by 3+1D geometry |
| p=4 Gaussian | 0.4854918 | K8 generalized p=4; fixed d=3 |
| d=2 Gaussian | 0.519798 | K6/K8 d-table; excluded by 3+1D geometry |
| rms-time | 0.4606588660 | K6 dictionary alternative |
| swapped | 0.424413… | K6 dictionary alternative |
| mode-time | 0.56418958… | 1/sqrt(pi), K6 dictionary alternative |
| component-time | 0.79788456… | sqrt(2/pi), K6 dictionary alternative |
| d=1 Gaussian | 0.5773502692 | K6/K8 d-table; excluded by 3+1D geometry |

Exact values for the non-elementary entries are recomputed in the script from their defining
formulas (K6 Gamma ratio, generalized-p Gamma ratios, 1/sqrt(pi), sqrt(2/pi)).

## Criteria (PASS/FAIL fixed before formal script)

| id | criterion | PASS condition |
|---|---|---|
| P0 | candidate table reproduction | all 11 candidate values computed from defining formulas; Gaussian 0.5 and K9 exact 0.5147325121477365 reproduced to $10^{-9}$ |
| P1 | nearest-rival ranking | rank by fractional distance $|\kappa-1/2|/(1/2)$; report: d=4 1.986%, p=4 2.902%, Jx 2.947%, d=2 3.960%, P-ME 6.385%, rms-time 7.868%, swapped 15.117%, mode 12.838%, component 59.577%, d=1 15.470%; verify top-3 order d=4 < p=4 < Jx |
| P2 | precision for 2σ separation from 1/2 | fractional $a_0$ precision $f=σ_{a0}/a_0=σ_κ/κ$; $n\sigma=|\kappa-1/2|/(f\cdot0.5)$, so $f_{2σ}=|\kappa-1/2|$ (numerically, in the same units as κ). Report $f_{2σ}$ in percent for all candidates: Jx 1.473%, P-ME 3.192%, p=4 1.451%, d=4 0.993%, etc.; script verifies against exact defining formulas. |
| P3 | current record likelihood | $\kappa_{\rm meas}=0.530146\pm0.037425$: report $z_i=(\kappa_{\rm meas}-\kappa_i)/\sigma$, $\chi^2_i$, and likelihood ratio relative to the best candidate; verify P-ME is best central ($\chi^2\approx0.0023$) but all candidates with $|z|<2$ remain consistent; Gaussian $z=+0.806$, Jx $z=+0.412$ |
| P4 | forecast ladder | for f=3%, 2%, 1.5%, 1%: separation $n=|\kappa_i-0.5|/(f\cdot0.5)$; report which candidates cross 2σ; verify Jx crosses at f≤1.473%, P-ME at f≤3.192% |
| P5 | corrected statement | the "nearest rival 0.531923 (~3%)" sentence is corrected: nearest fixed-3D rival is Jx 0.5147325 (~1.5%); nearest unconstrained row is d=4 0.4900698 (~1.0%, excluded by 3+1D); P-ME 0.531923 (~3.2%); flag that the old "nearest" wording ignored K9/d-table rows; no record word moves |
| P6 | verdict | falsifier ladder adopted; report which candidates lie within $|z|<2$ of the record (expected: Gaussian, Jx, P-ME, d=4, p=4, d=2, d=1, rms-time, mode-time; swapped and component-time excluded at $|z|>2$); no gate word moves; frozen v3s κ=1/2 FITTED unchanged |

## Declared mutation

`KAPPA11_MUTATE=1`: replace the 2σ requirement by a 1σ requirement in P2/P4 (halves every
$f_{2σ}$). Expected: P2 and P4 fail as declared (thresholds no longer match table); exits 1.

## Scope

Arithmetic on committed candidate values and the record's Gaussian likelihood; no new data, no
new model, no parameter added; footings never pooled.
