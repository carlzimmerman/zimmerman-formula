# SHO38 departures from ADDENDUM_A11 and choices it left open

Items 1 to 6 were written before the first fit to real speeds.

1. **Central gradient.** A11 gives the frozen gradient range to the error budget and does not say whether its centre enters the main number. It does: +0.03 dex per disc length (higher inside), error +- 0.025. The number without it is
   printed beside; if the word differs, both are quoted.
2. **Both estimators** must meet the conditions of every word, not only of NEITHER.
3. **The registered mutation does not fail.** Analysing the sealed samples as if no beam existed still names 24 of 24 right, and moves A by only +0.04 to +0.14: with the real beams, blurring hardly matters in the main sample. A second set was
   added in which every curve is blurred with its beam, also those the authors corrected and those with no statement. Analysed right it passes; analysed as if no beam existed it fails (round samples +0.24 to +0.26 inside two lengths).
4. **Missing beams.** Where no beam was found, the variants "class X put back" and "corrected curves at half strength" use 0.72 times SHO37's stand-in, the median ratio of real to stand-in beams.
5. **Development.** The code was written while the readers worked, on four simulated samples with the draft table. Two faults of the simulator (a smoothing kernel off centre, a velocity grid narrower than the kernel) and one of the analysis
   (peak and envelope readings scaled from the mean) were found and removed there. The sealed samples were drawn afterwards, with the frozen table.
6. **Reading on the major axis.** Speeds are read on the major axis. Averaging rings up to 45 degrees from it changes a round curve by +0.4 per cent (mean, peak) and +2.2 per cent (envelope), median; not in the budget.

Items 7 to 9 were written after the real fit.

7. **After-the-fact checks.** `s38_after.py`, `s38_after_re.py` and the copy `s38_after_est2.py` (an external field and a mass-to-light prior switch) were written after the word was known. They change no registered number.
8. **One of them was void at first:** the mass-to-light prior did not reach the fit and four settings gave identical numbers. Repaired and rerun; the numbers in RESULT.md are the repaired ones.
9. **An effect missing from the budget:** A11 did not list the external field, which the theory has. It is reported as a check. It does not move the outer A.
