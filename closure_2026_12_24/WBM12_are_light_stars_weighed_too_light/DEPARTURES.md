# WBM12 departures and readings of the rules

1. **Error of b_orbit.** The test on made-up masses promised +- 0.28; the resampled error on the real systems is 0.39. The word uses 0.39.
2. **Colour term.** b_orbit is 1.2 errors above 0, so by the rules parts B and C have no colour term. The row "no colour term" is then the main row itself; in its place stands a row **with** the term (0.48 per mag).
3. **New close pairs have no stored made-up skies.** For their slope in part B, 24 skies were made with WBM11's `make` (Newton's scaled speeds, each pair's own error, the pair finder's cut).
4. **The new wide lists' skies** are WBM11's four stored blocks, as in `wbm11_driver.py`.
5. **"New close" in part B** was called not read; its slope before the correction (-0.065) is read here for the first time.
6. **Test before part C** (`wbm12_C.py known`): made-up skies whose masses were spoilt with 1 / r and put right again. Not asked for by the rules; run before the real pairs were read.
7. **Afterwards, no vote:** `wbm12_level.py` (from "SLOPE" on), `wbm12_twins.py`, `wbm12_share.py`. The limit of 0.05 mag for "too red" was chosen after part A had shown where the speeds begin to rise (WBM11's `wbm11_who.py` had used the same 0.05).
8. Part K was not started: it needs a download.
