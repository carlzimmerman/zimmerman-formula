# DTR1 RESULT: the dwarf shortfall and SPARC's last points (2026-11-22)

**Frozen word: NO VERDICT on both footings**, because KA3 fails as frozen. It was a tolerance artifact: CLA2's
interpolation of R_k and the demand is off by up to 0.30 for galaxies outside RRG1's mass grid, and by 0.66 % or less in
the graded samples.

**Words under POST HOC A2** (KA3 checked at the grid nodes and over the graded samples):

| reading | canonical | alt |
|---|---|---|
| R, rearranged (D_fit at each galaxy's mass) | INVISIBLE IN ROTATION CURVES | INVISIBLE IN ROTATION CURVES |
| P, as delivered (CLA2 profiles) | VISIBLE BUT CONSISTENT (not robust) | VISIBLE BUT CONSISTENT (not robust) |
| control, R (10.45 numbers, D > 1) | INVISIBLE | INVISIBLE |
| control, P | SPARC EXCLUDES THE DWARF SHORTFALL (word as frozen; here it is a profile-shape failure at L*, not a dwarf one) | same |

- MUTATE M1 (R, D = 0.3) bites on both footings: VISIBLE BUT CONSISTENT at k 2 and NOT DECIDED at k 3; at k 3, 20 of 60 dwarfs are truncated.
- MUTATE M2 (P, delivered x 0.3) bites on both footings: EXCLUDES.
- At D = 0.1 the word is EXCLUDES, with 57-58 of 60 dwarfs truncated.

## Plainly

**Reading R.** Laying the delivered charge on the law from the centre outward truncates far outside SPARC's dwarf data.
- The sample is 60 dwarfs (log M_b,cat 9.0-9.8). R_last is 6.0 / 9.6 / 13.6 kpc at the 16th / 50th / 84th percentiles, and 28.6 kpc at most.
- At D_fit:
  - canonical: r_t / R_last 2.31 / 3.95 / inf (k 2) and 1.85 / 3.18 / inf (k 3);
  - alt: 2.10 / 3.58 / 7.11 (k 2) and 1.69 / 2.90 / inf (k 3).
- Only one galaxy is cut inside its last point: DDO170, k 3, r_t 12.2 kpc (alt 11.1) against R_last 12.3 kpc. That is one point, and its fit gets better (d_rms -0.016 / -0.022).
- At the gate-passing median D (0.84-0.87 canonical) no galaxy is cut.
- At the low end of CLA2's run range (D 0.41) the most extended-HI dwarfs are cut: UGC05005, UGC05750, F563-1, F583-1, DDO170, UGC11820, plus five more on alt at k 3. Every one fits the same or better: no galaxy's rms worsens by more than 0.015 dex.
- So in reading R the dwarf shortfall cannot be seen in rotation curves. SPARC dwarfs do not test form B's supply this way.

**Reading P.** Using CLA2's own cumulative profiles, scaled in y = r / r_ta, delivered charge falls below the law's
pointwise demand inside R_last for 82-87 % of dwarfs. The first short point is at a median 0.7 R_last.
- Pooled over all 60 dwarfs the fit does not get worse: delta rms -0.0007 canonical and -0.011 alt. The points past the cut sit +0.019 / +0.027 dex above the prediction.
- Per galaxy the picture is mixed:
  - canonical: 6 dwarfs worsen by more than 0.057 dex and 3 improve by that much;
  - alt: 7 worsen and 10 improve;
  - the worst are UGC08490 (+0.31), UGC08286 (+0.27), UGC12732 (+0.17) and UGC11820 (+0.16).
- The word is not robust over runs. Of CLA2's 16 single runs (P1SET) at 9.4:
  - canonical: 5 give EXCLUDES, 8 NOT DECIDED, 3 CONSISTENT;
  - alt: 4 EXCLUDES, 4 NOT DECIDED, 8 CONSISTENT.
- **The control fails harder than the dwarfs**: 17 of 20 L* galaxies are short, delta rms +0.066 / +0.073, and the points past the cut sit +0.18 dex above the prediction. This happens even though D at R_k is about 1 there.
- So reading P is testing the shape of the delivered profile, not the dwarf shortfall. CLA2's dust-only, point-baryon halos hold about half of the law's phantom at 5-15 kpc. Examples:
  - NGC3198 at 10 kpc: 0.54 M_b delivered against 0.88 demanded;
  - NGC6503 at 10 kpc: 1.4 against 2.4.
- That inner shortfall sits at 1-3 times the scaled softening floor. CLA2's softening convergence is NOT RESOLVED, and 61-69 % of the measured points lie inside r_floor, where the law is assumed rather than tested.

**Answer to the question.** With the charge rearranged onto the law (R), the dwarf truncation falls 2-4 times beyond the last
measured point, so the shortfall cannot be seen. As delivered (P), the cut falls inside the data, but that comes from the
inner shape of the delivered profile, which fails the L* control as well, and the N-body runs do not resolve it.
SPARC dwarfs are therefore not a clean test of the dwarf supply.

## Known answers

| check | canonical | alt |
|---|---|---|
| KA1: PD1 share truncation | rms 0.0563, median R_trunc 186.1 kpc, 0 % cut: PASS | rms 0.0558, 169.4 kpc, 0 %: PASS |
| KA2: law-only rms | 0.0560: PASS | 0.0558: PASS |
| KA3 | 0.30: FAIL as frozen; A2 (grid nodes 1e-6, samples 6.6e-3): PASS | same |
| KA4: P profile reproduces CLA2's D | 6e-14: PASS | same |

KA1 and KA4 passed only after code corrections C1 and C2. Those corrections, and A2, are disclosed in AMENDMENTS.md.

## Disclosures

- Criteria: FROZEN_CRITERIA.md, sha256 3b06362b337120af21e705cecdca99ec95c424878ed8f8e2c47d347e4fbc18d3, frozen
  2026-11-22T15:32:38Z, before any script.
- A1 was made before any number. C1-C3 are code fixes made after the first attempt; reading R's lines did not change. A2 is POST HOC.
- Not blind: PD1, CLA2 and RRG1 were read first.
- Reading R uses point-mass demand, which errs toward cutting.
- The catalogue M_b is 0.5 L36 + 1.33 MHI. Upsilon is refit per galaxy, as PD1 does.

## Re-run and files

Re-run (CPU, about 8 s, no GPU):

    cd closure_2026_11_22/DTR1_dwarf_truncation_sparc && python3 -I -B dtr1.py > run_dtr1.txt

Files: dtr1.py -> dtr1.out / dtr1.json; run_dtr1.txt; run_dtr1_first_attempt.txt.

kappa = 1/2 FITTED; not theory closed. Cold dark energy is a gravitating field component, never a particle. Adopts
nothing; scorecard untouched; nothing committed or pushed. These results do not say the data favour the framework over LCDM.
