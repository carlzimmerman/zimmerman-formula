# NWT29 departures from CANDIDATES.md

- **D0 (slip in CANDIDATES.md).** The Hartlap factor for 200 patches and 48 points is 150/199 = 0.7538, not 0.7487. The code reads RAW11's own value.
- **D1 (method).** The floors use, besides levels as free numbers in a box, multipliers on the condition "the level is the inner fit". That term is zero
  for every true member (Lean `level_term_zero`), so any multiplier gives a true floor and a tighter one. Boxes are capped at 4,000 cuts. The first
  run allowed 20,000 and was stopped by me half way: alt 0.30 dex gave +1.909 there against +1.902 now; nothing else changed.
- **D2 (own error, files).** The first `nwt29_build.py` run wrote `kids.npz` and its log into NWT14's folder, because the import brought NWT14's own path along. Both
  files were moved here at once and the script corrected. No file of NWT14 was changed. The script was not re-run after that one-line fix.
- **D3 (own error, checker).** The first `nwt29_check.py` counted the neighbours' point masses once in every column and failed all 12 lines. Corrected in
  the checker; the solver was not touched.
- **D4 (added after the first numbers, information).** `nwt29_posthoc.py`: Li et al. alone, all three sets at once, and the row "the whole amount must sit
  inside r_ta". It sets no word and carries no certificates.
- **D5 (added after the first numbers, information).** In `nwt29_stacks.py`: the generous allowance with RAW11's covariance widened by its Hartlap factor, and with a common
  correlation of the two noises. The frozen form gave p 0.0085, too near its line of 0.01 to stand alone.
- **D6 (order of reading).** Li et al. had been read with this lane's profiles before SYN1's result (a21e3783b4) was opened. SYN1 was then used once, as a check of this lane's code
  path (law alone), and is cited beside the profiles. No word or rule was changed after it.
- **D7.** MUTATE: canonical is NONE EXISTS on the real data, so its footing used the plant, as written beforehand. Li et al. are not graded in the MUTATE run.
- **D8.** Bisection of the share limit stops at 2 per cent. The floors under it are certified 3 to 6 per cent lower; between the two nothing is claimed.
