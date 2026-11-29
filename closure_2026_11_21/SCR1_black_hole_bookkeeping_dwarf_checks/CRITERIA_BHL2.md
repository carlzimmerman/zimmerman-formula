# BHL2 (scratch, not a record lane): can the central black hole pay for the halo in galaxies with black-hole upper limits?

Written 2026-11-21 before any law residual or energy ratio of these galaxies is computed by code.
Disclosure: before writing this I estimated by hand that NGC 300 needs roughly 3e4-7e4 Msun of hole and NGC 7793
roughly 2e5 Msun, against firm limits of 1e5 and 8e5. The rule below was not changed to suit that estimate.

Addendum to BHL1 (same day): BHL1 matched by position only and skipped 30 catalogue rows with no position.
A name match adds NGC 0300 and NGC 7793 (both upper limits), so BHL1's T1 sample (measured masses) is unchanged.

Hypothesis tested: the central-black-hole engine (energy from accretion, 10 % of rest mass) builds the halo.
Not tested: stellar-mass black holes (their formation energy is the supernova energy PAY1 already counted).

Data
- Catalogue: van den Bosch 2016 (sha256 119d720c...). For upper limits the catalogue stores the "best" limit in MBH
  and the gap to the firm limit in DMBH (checked against Neumayer & Walcher 2012 Table 1 for NGC 300 and 7793:
  best 1e2 / 5e3, firm max 1e5 / 8e5). Primary limit = firm = MBH + DMBH (log), for every upper-limit row
  (for Beifiori/Kormendy rows this is value + 1 sigma, also conservative). Secondary = MBH.
- Distance rescaled to SPARC's distance (mass scales as D).
- Sample: every SPARC galaxy with an upper-limit row, matched by name or position (expected: NGC0300, NGC7793,
  NGC6503, NGC0289, NGC2903, NGC4088).

Statistics (same as BHL1): R_law per footing (Upsilon 0.5 / 0.7, gas 1), Mb = 0.5 L + 1.33 MHI.
E_max = 0.1 M_lim c^2 / (cost Mb Vflat^2), cost 10.04 (PAY1's cheapest history bound) and 27.27.
"Follows the law" = |R_law| < 0.1 dex on both footings.

Words (primary: firm limit, cost 10.04)
- "CENTRAL HOLE CANNOT PAY" if any galaxy that follows the law has E_max < 1.
- "CENTRAL HOLE CAN PAY ON PAPER" if every galaxy that follows the law has E_max >= 1.
- If no galaxy follows the law: "NO TEST".
Secondary (best limits) reported, never replaces the primary word.
M33 (limit 1500 Msun, Gebhardt+2001) is not in SPARC; it is not scored here.
