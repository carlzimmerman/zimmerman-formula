# DR4CP1 departures (append-only)

## D-CP1-00: fit minimiser changed after a crash in the twin section, before any data number was formed

The first run of `cp1_run.py` stopped with a singular Hessian in the first twin fit (the power section runs before the data
section; no data level, rise or fit had been printed or formed). The minimiser was changed from Nelder-Mead followed by BFGS to
Nelder-Mead twice (tighter tolerances), and the covariance from `inv` to `pinv` of the numerical Hessian (step 1e-3). The chi2,
the model, the error inflation and every word rule are unchanged.

## D-CP1-01: TWn and TWm failed; why, and information added (changes no word)

TWn (Newton skies) failed its rule: the mean R0 and mean s are dominated by runaway fits. With no contamination in the mock, the
cells' true levels L are all about zero, so the slope s of R = R0 + s L is not identified and the effective-variance fit can run
to |s| > 10 (14 of 100 Newton skies, 19 of 100 TP6-only skies, 0 of 100 in the two companion scenarios, whose L does vary across
RUWE terciles). TWm (a +5 sigma rise in sample V's cell r1g1, planted on the Newton skies) was caught in 0 of 100 for the same
reason. By the frozen section 4 the word is therefore **NO WORD (twin failed)** on both footings, with the rule's reading
(UNDECIDED) printed beside. This stands.

Information only (`cp1_info.py`, written after the run, changes no word): on the Newton skies the median R0 is +0.0013 and the
mean R0 without runaways +0.0026 (SD 0.0091), median s -0.25; on TP6-only skies median R0 +0.0280 (planted +0.0266). The
mutated-cell twin re-run on skies WITH a contamination spread is caught in 59 of 100 (companions) and 55 of 100 (boost plus
companions): below the frozen 90, so the ladder's outlier check is weak even where the fit is well defined. The data's L does
spread (-0.034 to +0.145), and the data fit converges with no runaway.
