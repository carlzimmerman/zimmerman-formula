# AFS1 controls' read

> A hit is a description of data, not a theory; a null applies to this grammar, these leaves and this run length only. G0, G1, G4, G5, G8, G9, G14 are NOT COMPUTABLE FROM A FORMULA; the owner's name for the theory needs every gate to pass with a certificate, which no regression delivers by itself. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. The registered DR4 wide-binary label is UNDECIDED on both footings. Adopts nothing.

## Planted

| engine | tag | best rms(E_found - E_true), search + validation | line | entry | RECOVERED |
|---|---|---|---|---|---|
| enumeration | P1N0 | 0 | 0.001 | `(sp(lx) * sw(lm))` (c = 1.0) | YES |
| enumeration | P1N1 | 0 | 0.02 | `(sp(lx) * sw(lm))` (c = 1.0) | YES |
| PySR | P1N0 | 0 | 0.001 | `sw(lm) * sp(lx)` | YES |
| PySR | P1N1 | 0 | 0.02 | `sw(lm) * sp(lx)` | YES |
| PySR | P2N0 | 0 | 0.001 | `sp(lx) * (sw(lm * (two + half)) * 0.6)` | YES |
| PySR | P2N1 | 0.00893 | 0.02 | `square(sp(lm))` | YES |

## Scrambled nulls N(k) (best scrambled SEARCH loss at complexity <= k; the look-elsewhere correction)

- enumeration, zero-float, canonical: 1166 finite entries (1166 pass the filters) (150 chunks, 1.13e+09 expressions); N(5) 0.1911, N(9) 0.1625, N(15) 0.1613; loss of E = 0 on the scrambled target 0.1967
- enumeration, one-float, canonical: 1191 finite entries (1191 pass the filters) (150 chunks, 1.13e+09 expressions); N(5) 0.1685, N(9) 0.1585, N(15) 0.1579; loss of E = 0 on the scrambled target 0.1967
- PySR W3, canonical: 61 finite front entries (3 pass the filters), runs {"scrambled_-_W3_canonical_s1": {"iters": 600, "done": true}, "scrambled_-_W3_canonical_s2": {"iters": 600, "done": true}, "scrambled_-_W3_canonical_s3": {"iters": 600, "done": true}}; N(5) 0.1512, N(9) 0.1129, N(15) 0.0955, N(25) 0.0840
- PySR W0, canonical: 65 finite front entries (0 pass the filters), runs {"scrambled_-_W0_canonical_s1": {"iters": 600, "done": true}, "scrambled_-_W0_canonical_s2": {"iters": 600, "done": true}, "scrambled_-_W0_canonical_s3": {"iters": 600, "done": true}}; N(5) 0.3496, N(9) 0.2867, N(15) 0.2263, N(25) 0.1994
- enumeration, zero-float, alt: 1161 finite entries (1161 pass the filters) (150 chunks, 1.13e+09 expressions); N(5) 0.1923, N(9) 0.1645, N(15) 0.1626; loss of E = 0 on the scrambled target 0.1927
- enumeration, one-float, alt: 1222 finite entries (1222 pass the filters) (150 chunks, 1.13e+09 expressions); N(5) 0.1721, N(9) 0.1607, N(15) 0.1603; loss of E = 0 on the scrambled target 0.1927
- PySR W3, alt: 62 finite front entries (3 pass the filters), runs {"scrambled_-_W3_alt_s1": {"iters": 600, "done": true}, "scrambled_-_W3_alt_s2": {"iters": 600, "done": true}, "scrambled_-_W3_alt_s3": {"iters": 600, "done": true}}; N(5) 0.1558, N(9) 0.1055, N(15) 0.0905, N(25) 0.0836
- PySR W0, alt: 67 finite front entries (0 pass the filters), runs {"scrambled_-_W0_alt_s1": {"iters": 600, "done": true}, "scrambled_-_W0_alt_s2": {"iters": 600, "done": true}, "scrambled_-_W0_alt_s3": {"iters": 600, "done": true}}; N(5) 0.3487, N(9) 0.2918, N(15) 0.2229, N(25) 0.1966

## Mutate (null margin 1e-6) on scrambled fronts: {"enum_z_scrambled_canonical": 0, "enum_c_scrambled_canonical": 0, "pysr_W3_scrambled_canonical": 0, "pysr_W0_scrambled_canonical": 0, "enum_z_scrambled_alt": 0, "enum_c_scrambled_alt": 0, "pysr_W3_scrambled_alt": 0, "pysr_W0_scrambled_alt": 0} (must all be 0; real fronts in the real read, D2)

## Structure-test controls

- canonical: scrambled R^2_val -0.752 (<= 0.05: OK); P1 relevance {"ly": 0.096, "lx": 0.373, "lm": 0.216, "lphi": 0.108, "lrho": 0.222, "le": 0.032} (lm, lx only: FAIL)
- alt: scrambled R^2_val -0.783 (<= 0.05: OK); P1 relevance {"ly": 0.096, "lx": 0.398, "lm": 0.224, "lphi": 0.113, "lrho": 0.239, "le": 0.035} (lm, lx only: FAIL)

## Gate-card controls: 34 checks, ALL PASS (`gatecard_known.json`)

**Engines reading NO VERDICT on real data (planted not recovered):** ['structure (D5)'].

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
