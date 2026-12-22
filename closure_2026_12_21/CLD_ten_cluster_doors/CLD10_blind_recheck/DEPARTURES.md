# CLD10 departures
**D1 (before any chi-square, 02:16 UTC).** The two log ratios of the 18 clusters shared by LoCuSS and CCCP correlate at +0.72, not the 0.4 I planned; 0.72 is used.
**D2 (before any chi-square).** Reading the record's code: its X-COP mean is taken over 0.1 to 0.7 R500 and has no h scaling; at R500, where the other rows sit, my own masses give -0.093 / -0.080.
PLAN's value (-0.015) stays in the first number; the R500 value is a named variant. Likewise XXL's stars were set with Eckert's masses, 1.87 times the HSC-calibrated ones (SBC1 line 80);
with the HSC masses the row is +0.031 instead of -0.033. PLAN's value stays in the first number; the other is a named variant.
**D3 (before any chi-square).** The chain already multiplies eRASS1 gas by 10^0.005 (GS4), so "truly lower by 0.017" is 0.022 against the gas used.
**D4 (after the first number, while comparing with JCF1).** My factor 1.4 on XXL's shear term was wrong: 1.4 holds for a mass inside a fixed overdensity, but the XXL row is a mass inside a fixed
radius, and that is linear in the shear. The factor is 1. It takes 1.6 off chi-square. `joint_first.json` is left as it was.
**D5 (after).** KiDS's own error is now the larger of the cluster bootstrap and a 30-patch jackknife, as the record's statistical error is. The record's extra terms are discussed in RESULT.md.
**D6 (after).** D2 gave only part of X-COP's cause. The stored row uses 7 of the 12 clusters. My own masses on those 7, same radii, no h scaling, give -0.013 (rms 0.070) against the stored -0.015 (0.075).
What is wrong with it is the missing h scaling: -0.060 / -0.046 with it. That is the change I adopt; R500 with all 12 clusters is printed as a variant. The row's own error is 0.028 (7 clusters), not my 0.022.
**D7 (after).** My first number for standard cosmology used form B's responses to gas and form B's eFEDS errors. Both are too wide for it. The later numbers use its own responses and eFEDS errors, taken from JCF1, so they are not independent there.
**D8 (after).** 0.02 dex was added to the inner KiDS row for centring (the catalogue offsets move it by 0.022) and dilution. I thought of it after seeing that this row costs the most, and it helps form B. Every number is also given without it.
**D9 (after).** The search for a single change first ran with the wrong responses left over from the fit before it; fixed. Only the two gas lines moved.
