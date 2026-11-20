# GLC1 amendments

All three are POST HOC (written after the central run, before RESULT.md). They change no frozen word, line or statistic; they
add disclosures and reported-only readings.

## A1 (POST HOC, disclosure): two f* proxies are lensing-derived
SBC1's primary stars rule evaluates the A22c stellar-mass relation at the LENSING mass for CCCP (M_WL) and CLASH (Umetsu M500).
So their f* = M*/M_gas carries M_lens^0.85 / M_gas, and the proxy-screen correlations of f* with q on CCCP (rho +0.94) and CLASH
(+0.85) are circular. The non-lensing f* are LoCuSS (0.75 L_K,tot), ESH1 (A22c at the count-rate M500cat), XXL (A22c at M500,MT)
and SPT (Chiu+18 per-cluster M*). Only those are read as proxies.

## A2 (POST HOC, reported only): calibration of each d_nl against lensing
log10(sum M_lens / sum M_nl) per scale, from the central run: CCCP HSE +0.055, CLASH HSE (r2500) +0.007, SPT SZ -0.039, ESH1
count-rate +0.036, eFEDS 0 by construction (b_WL ~ 1, the relation's M500 is the WL-calibrated mass), XXL M-T -0.266.
Where the non-lensing mass agrees with lensing on average (ESH1, eFEDS), d_nl is close to d_lens and the KA6 identity forces
p near 1 (ESH1: p_lens +1.04 +- 0.29 against p_nl +0.98 +- 0.14). XXL is the one low-d scale whose total mass is calibrated
apart from these lensing data, and its M-T masses sit 0.27 dex above the HSC lensing masses. This is read in the result; no
word changes.

## A3 (POST HOC, reported only): bracket runs
SBC1's IMF x 1.78 and ICL 0.40 star brackets were run on the whole lane (`--imf1.78`, `--icl40`) because the frozen file asked
for them "for the headline". Same statistic and lines; outputs `glc1_imf1.78.out`, `glc1_icl40.out`.
