# QW5_LENS_Q2 · DEPARTURES

Every departure from the frozen text (`FROZEN_CRITERIA.md`, commit `f1bcbd0329`), with the reason and the
measured consequence. **No frozen threshold and no frozen failure rule was weakened or changed. No twin
passed. No control failed in the committed run.** Two implementation faults were caught by the lane's own
controls/QA before the result commit; both are recorded here with the numbers that moved. Information
only: adopts nothing, changes no gate word. Footings never pooled.

## D1 · The A2 uniform-column quadrature: a first-run implementation fault, fixed; no physics number moved

The frozen A2 control asks that the uniform `rho_Lambda L` column contribute `DeltaSigma = 0` to
`<= 1e-12` relative. The first run integrated the column over the whole radius array at each R instead of
cumulatively from `R = 0`, printing `max|DS_uniform|/Sigma = 9.0e+16` and failing A2. That was an
implementation error, not a physics result: the correct cumulative trapezoid (exact for the linear
integrand `R' Sigma` on `[0, R]`, so the integral returns `Sigma R^2/2` to roundoff) gives
`max|DS_uniform|/Sigma = 5.4e-16` canonical / `2.0e-15` alt. A2 then PASSES. The final A2 leg also
compared the uniform column in kg/m^2 against `max|DeltaSigma_member|` in Msun/kpc^2 without converting
units; the conversion is now explicit, and the measured ratio is `8.9e-18` / `4.7e-17` of the member's
own maximum `DeltaSigma` (threshold `1e-12`). No other A2 number moved (`kappa_bg` rel `6.7e-12` /
`2.2e-12`; mass/potential route `-6.000000000`); no prediction number (`DeltaSigma`, `kappa`, `f_DM`)
depends on the uniform-column diagnostic. The committed scripts carry the corrected cumulative form
and the explicit unit conversion.

## D2 · The P2 Einstein-radius block: a footing variable leak, fixed; P1/P3/P4/P5/P6 unchanged

In the first two runs the P2 loop did not re-split its own `cell` key, so the Einstein-radius block
inherited `footing = 'alt'` from the preceding loop for every cell. The printed R_E block was therefore
the alt-footing value in all six cells (e.g. c|canonical Chabrier `u_E = 0.2246`, `f_DM = 0.015979`);
the P1, P3, P4, P5 and P6 blocks each re-split their key and were unaffected. The loop now reads
`v, f = key.split('|')`; the corrected c|canonical Chabrier row is `u_E = 0.2043`, `f_DM = 0.013182`,
matching the P1 median to the last digit. The fix changed only the P2 Einstein block. It was caught in
the lane's own pre-commit comparison of the R_E block against P1; no threshold moved.

## D3 · The lift is measured against the frozen q2 = 0 member, not against the record's Mph

The frozen question asks whether `q2 < 0` moves `f_DM(<R_E)` toward the data. The comparison object
must be the member the record already had, i.e. the `q2 = 0` carrier member of `QW5_INNER_MATCH` that
`QW5_MEMBER_VS_LENS` took to data — not the record's inner law `Mph` (which is not a carrier member:
it has no `C^2` carrier at `q2 = 1`). P1 prints both: the `q2 = 0` baseline column and the `Mph` column
(same point-baryon estimator). The lift P3 is the baseline difference. The `Mph` comparison is reported
because it shows the estimator systematic (the record's own law reads 10.3% / 11.8% Chabrier in this
estimator against SLX1's 25.2% / 28.0% de Vaucouleurs reading; inherited from `QW5_MEMBER_VS_LENS` D4).
No word depends on which comparison column is read: the member fails both, by 8-9x against `Mph` and by
45-49x against the data.

## D4 · The X-COP block is a PORT; no cluster-mass member exists in the record machinery

The F2K34 member is solved at `log10 M_b = 10.75`; the X-COP clusters are at `13.66-14.17`. The record's
committed RGK1 node grid ends at `LMG = 13.0` and the compensated shell table at `11.3`, so no
cluster-mass member can be constructed from the record's inputs. The frozen port rule applies the
member's dimensionless `Q(u)` at each cluster's own `u_500 = R500/r_M(M_b)`; the result is a PORT and is
labelled as one. The port-independent bound is printed beside it: on `(0, 0.12 x_ta]` the largest inner
overdensity is `Q_member/Mph = 1.1435` over the six cells, so `R_member >= 1.4845` canonical / `1.3641` alt even in the most favourable case — the member is at most
67% / 73% of `M_obs` (27-33% short), so it cannot close the X-COP gap. The exact cluster-mass member
remains OPEN.

## D5 · The [0.12, 0.20] x_ta band is not the record's charge

The inner F2K34 spline bridges `Q_rec(0.12 x_ta)` to `Q_rec(0.20 x_ta)`; across the band it departs from
the record's charge by up to `2.65% .. 2.87%` (six cells; printed in A1). Above `u_m = 0.20 x_ta` the
member IS the record's charge to `<= 1.1e-14`; the band carries no SLACS or X-COP radius used here
(SLACS `u_E = R_E/r_M(lens) = 0.08-0.38` in each lens's own `r_M`, a different normalization from this
cell's `x_ta` fractions; X-COP `u_500 = 2.9-4.4` in the 10.75 cell's units). No comparison number
depends on the band. This is the inherited `QW5_MEMBER_VS_LENS` D7 exception, measured again for the
F2K34 member.

## D6 · The S1 deep row fails the frozen Z1a fit clause and is not a witness

The same F2K34 family at `q2 = -5.000e-02` passes Z2, Z3, Z4, Z5, Z6, Z8 and Z7 on all six cells and
the exact class identity to `1.7e-17`, but fails the frozen Z1a four-term-fit clause on all six cells:
the fit returns `q2_fit = -0.05000000126 .. -0.05000000168`, i.e. `1.26e-9 .. 1.68e-9` from the target
against the `1e-9` threshold. That is the estimator truncation bias documented by `QW5_Q2NEG` D2 (the
`q2 = 0` F0 control deviates `4.3e-9` in the same fit although its exact `u^2` coefficient is zero), not
a physical failure. The frozen battery's witness remains the `q2 = -0.02` member; the deep row is printed
BESIDE it, labelled `sensitivity (fails frozen Z1a fit; not a witness)`, and its documented range was
reproduced on all six cells. The sensitivity row's lensing direction is worth stating against the
q2 < 0 hypothesis: at `q2 = -0.05` the SLACS median `f_DM(<R_E)` DECREASES relative to the witness
(canonical c, Chabrier `0.010214` against `0.013182`, `-0.002968`), so the lift is non-monotone in `|q2|`
and the frozen witness depth `q2 = -0.02` is a favourable tested depth, not a monotone trend or a mapped
maximum.

## D7 · The kappa reading: the member's column is the excess column (inherited from QW5_MEMBER_VS_LENS D1)

`Sigma_member` is the scalar's stress-energy column; the `Lambda` background is the separate same-Lambda
solution. Hence `kappa_member` already IS the contrast and `kappa_exc = kappa_lens,tot - kappa_bg =
kappa_member`, with `kappa_lens,tot = kappa_member + kappa_bg` printed. Applying the literal
`kappa_member - kappa_bg` again would double-count the background; twins T1/T2 test the two misreadings
that ADD the offset and are caught at `2.3215e-02` and `2 x 2.3215e-02`. No `DeltaSigma` or `f_DM`
number depends on the choice.

## D8 · The P1 classification uses the frozen data medians, not a per-lens MATCH count

The frozen rule classifies the MEDIAN over the 70 lenses against the frozen data median (`60.5%` /
`31.0%`). The per-lens 16-84 range is printed; a per-lens MATCH fraction is not a frozen statistic and
is not used. This is the same convention as `QW5_MEMBER_VS_LENS` P1. No threshold moved.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
