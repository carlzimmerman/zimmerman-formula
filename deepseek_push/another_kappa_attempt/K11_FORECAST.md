# K11 — the κ falsifier ladder and the a₀ precision forecast

> **Corrected 27 December 2026.** The list leaves out the nearest rival with d = 3: p = 3, kappa = 0.4901405, 1.972 per cent off, so telling it from 1/2 at 2 sigma takes a_0 to 0.986 per cent. And K12 did not prove
> kappa(c) > 1/2 for every finite c: it found it at every c it tried (1 to 6 exactly, 161 points from 1e-4 to 1e4, and in the series for large c).

> **Corrected 26 December 2026.** The measured kappa used here, 0.530146 +- 0.037425, is superseded, and every pull and ranking against it with it. In force is 0.417 +- 0.095 canonical / 0.345 +- 0.078 alt
> (CFG493): 1/2 lies 0.80 / 1.63 errors **above** it. The precision ladder (how well a0 must be known to tell two candidates apart) uses no data and stands. [K19](K19_DATA_SIDE.md) governs; the text below is left as written.

Lane `deepseek_push/another_kappa_attempt`. Charter `FROZEN_CRITERIA_K11.md` committed alone
(`53f839d0b4`). Script `kappa11_forecast.py` **7/7 PASS** (exit 0); MUTATE
(`KAPPA11_MUTATE=1`, 1σ thresholds instead of 2σ) **5/7**, P2 and P4 fail as declared (exit 1).
No Lean claim; arithmetic on committed candidate values and the record Gaussian likelihood.

## 1 · Candidate ladder

All values recomputed exactly in sympy from the K6/K8/K9 defining formulas; the record
measurement is $\kappa_{\rm meas}=0.530146\pm0.037425$.

| candidate | $\kappa$ | fractional distance from 1/2 | $f_{2\sigma}$ | $z$ | status |
|---|---|---|---|---|---|
| Gaussian TVP | 0.5 | 0 | — | +0.806 | reference |
| d=4 Gaussian | 0.4900701 | 1.986% | 0.993% | +1.071 | **excluded by 3+1D** |
| p=4 Gaussian (d=3) | 0.4854918 | 2.902% | 1.451% | +1.193 | fixed d=3 shape rival |
| full Jx (K9) | 0.5147325 | 2.947% | 1.473% | +0.412 | fixed d=3 exact nonlinear |
| d=2 Gaussian | 0.5197979 | 3.960% | 1.980% | +0.277 | excluded by 3+1D |
| P-ME / p=1 (d=3) | 0.5319230 | 6.385% | 3.192% | −0.047 | fixed d=3 rival |
| rms-time dictionary | 0.4606589 | 7.868% | 3.934% | +1.857 | dictionary alternative |
| mode-time dictionary | 0.5641896 | 12.838% | 6.419% | −0.910 | dictionary alternative |
| swapped dictionary | 0.4244132 | 15.117% | 7.559% | +2.825 | dictionary alternative |
| d=1 Gaussian | 0.5773503 | 15.470% | 7.735% | −1.261 | excluded by 3+1D |
| component-time dictionary | 0.7978846 | 59.577% | 29.788% | −7.154 | dictionary alternative |

Here $f_{2\sigma}$ is the fractional precision on $a_0$ needed to separate the candidate from
$\kappa=1/2$ at $2\sigma$: $n\sigma=|\kappa-1/2|/(f\cdot0.5)$, so $f_{2\sigma}=|\kappa-1/2|$.

## 2 · What the current data say

P-ME is the best central value ($\chi^2=0.0023$, $z=-0.047$), Gaussian has $z=+0.806$
($\chi^2=0.649$), full Jx $z=+0.412$ ($\chi^2=0.170$). Likelihood ratios relative to P-ME:
Gaussian $0.723$, Jx $0.787$ — current data mildly favour the larger-$\kappa$ central value but
do not decide. Nine of eleven candidates lie within $|z|<2$; swapped ($z=+2.83$) and
component-time ($z=-7.15$) are excluded. No record or gate word moves.

## 3 · Corrected falsifier statement

The paper's v1.3 wording — “a ~3% measurement of $a_0$ separates κ=1/2 from the nearest rival
0.531923 at 2σ” — **is wrong as a nearest-rival claim** (it ignored K9, p=4 and the d-table):

- **Nearest fixed-d=3 rivals:** p=4 Gaussian $0.4854918$ (2.902%, needs **1.451%** in $a_0$)
  and full Jx $0.5147325$ (2.947%, needs **1.473%**) — essentially tied; a $\sim1.5\%$
  measurement separates either from 1/2 at 2σ.
- **Nearest row overall:** d=4 Gaussian $0.4900701$ (1.986%, needs **0.993%**) — but d=4 is
  excluded by living in 3+1 dimensions.
- **P-ME** $0.5319230$ (6.385%, needs **3.192%**) is not the nearest fixed-d=3 rival; it remains
  the nearest fixed-$\kappa_{\rm PT}$ / mean-type rival and requires ~3.2%.

Forecast table (normal 2σ; separation $n=\text{fractional distance}/f$):

| $f$ on $a_0$ | d=4 | p=4 | full Jx | d=2 | P-ME |
|---|---|---|---|---|---|
| 3% | 0.66σ | 0.97σ | 0.98σ | 1.32σ | 2.13σ |
| 2% | 0.99σ | 1.45σ | 1.47σ | 1.98σ | 3.19σ |
| 1.5% | 1.32σ | 1.93σ | 1.96σ | 2.64σ | 4.26σ |
| 1% | 1.99σ | 2.90σ | 2.95σ | 3.96σ | 6.38σ |

## 4 · Files and reproducibility

- `FROZEN_CRITERIA_K11.md` (`53f839d0b4`).
- `kappa11_forecast.py`, `kappa11_forecast.out`, `kappa11_forecast_MUTATE.out`,
  `kappa11_results.json`, `kappa11_results_MUTATE.json`.
- `build.sh` updated to run K11 normal and MUTATE.

## Addendum 2026-12-17 (F3 convention)

K9 fixes the nonlinear `J_x` family at `c=3` by quadratic-term matching with
`sigma=a0/sqrt(3)`; at `c=3` its rms is `1.76 a0`, so that identification does not hold in the
nonlinear law. Requiring the nonlinear law itself to satisfy `rms=a0` gives `c*=6.6086` and
`kappa=0.510630` (`+2.13%` rather than `+2.95%`), changing the `Jx` `f_2sigma` threshold from
`1.473%` to about `1.06%`. The conclusion is unchanged: `kappa(c)>1/2` for every finite `c`
in both conventions, and the ladder's ordering of fixed-`c=3` rivals is unchanged. The c=3
column below remains the record's convention; the rms-matched row is reported for honesty.
