# MGR1 FROZEN CRITERIA: gate G12 (the Gaia DR4 Milky Way curve) re-scored with the repaired speeds

2026-12-21. Committed alone, before any repaired curve is scored by this lane. Information only; adopts nothing; the card moves only by Carl's decision.
kappa = 1/2, 5.41 and L* FITTED. Footings canonical / alt never pooled. Rule 6 stays ADOPTED. Form B in the plane is CFG553's sealed RM-v curve ("form B with a round cold component").

## 0. Not blind
Known before this file: the official score (Delta -0.48 / +0.23, LEVEL); G12R1's hand-made lifts of the same curve (Delta -2.2 to -6.1 canonical, all LEVEL); GDL1's trial on MWD1's curve
(-15.1 / +1.2, and -8.3 / +1.9 with the error of the density length); MCC1 (Monari's published Cepheid curve: -19.2 / -1.5); GAX1's outer excess over form B (+10.4 +- 1.8 / +8.7 +- 1.8 km/s).
From these I expect T1 to stay LEVEL on both footings and T3 to be close to the line on canonical. Done so far by this lane: reading, and the known answers KA1 to KA4 of section 6. No repaired score.

## 1. The gate and what is repaired
- **Rule** (ARA3 criteria, line 50): G12 "PASSES iff no row reads EXCLUDED and LFL1 does not prefer the rival". Rows are MWB1's curve rows; vertical rows are not part of this gate. A row
  reading BOTH EXCLUDED counts as EXCLUDED. LFL1 prefers the rival when a common label reads PREDICTED HALO PREFERRED. Scorers `mwb1_score.py` and `lfl1_score.py` are used unedited.
- **The gate's curve is SB1's** (33,741 APOGEE giants, Ou+24's distances, DR4 proper motions, density falling by e every 3 kpc at all radii). Two faults are repaired, nothing else:
  (a) the density falls faster beyond 12 kpc: 1/h = 1/3 per kpc inside and **0.851** outside (GAX1 T2, +- 0.135), joined by GAX1's smooth step (centre 12 kpc, width 0.4 kpc). It is measured to
  18 kpc and carried on beyond. (b) the stray bin beyond 34.5 kpc, which made the scale length of the radial motions infinite, is left out of that fit (the release-day diagnostic).
  Same stars, cuts, distances, bins, seeds and error model (AMENDMENT_A2.8: 3 % per bin to 22 kpc, 15 % beyond, 3 % common).

## 2. T1: the gate by its own rule
Score the repaired SB1 curve. Per row take the label common to all qualifying analyses (decision 2026-11-24b section 4): SB1 repaired; Monari et al. (arXiv:2612.31334, reference fit) for V(20)
and V_c(R0); Dillamore et al. (2612.25297) for V(20) = 214.9 +- 3.5; Khoperskov et al. (2612.26826) for V_c(R0) = 236.8 +- 2.1. Published values and MWB1 labels as MCC1 and DR4LIT7 read them; LFL1's
scalar rule applied to them. Labels that differ make the row NOT DIAGNOSTIC / LEVEL (analysis dependent). **T1 word per footing: PASSES or FAILS.** Printed beside it: what the word would be if Monari's
curve (seven radii, no published covariance, information in MCC1) also counted for the whole-curve row; and the frozen no-weight variant with random errors only.

## 3. T2: could the gate have failed?
No speeds enter. Put each of the four predicted halos (s = 1) in place of the measured speeds at T1's radii with T1's error bars, without noise, and read LFL1's Delta. **COULD HAVE FAILED** on a footing if at
least one halo gives Delta <= -9 (that is, a failure in at least half of all repeats); else **COULD NOT FAIL**. The chance of failing for each halo is printed as Phi((|D| - 9) / (2 sqrt|D|)).

## 4. T3: what the measured speeds say, with measured errors
- **Data:** Cepheids (NCM1's stored cells) and giants placed by Gaia's own parallaxes (GAX1's stored cells, noise correction applied, cells with a correction above 10 km/s left out), rings 8, 9, 10, 12 to 17 kpc,
  within 30 degrees of the anticentre line. Ring speed = mean over 10-degree cells with weights 1 / (variance + 9); its error is multiplied by sqrt(chi2 / (n - 1)) where that exceeds 1.
- **Shared errors, exactly GAX1's joint fit:** the Sun's forward speed 5 and sideways speed 2 km/s, Cepheid distance scale 7 %, giants' parallax zero point 10 microarcsec, 1/h outside +- 0.135 and inside +- 0.096,
  scale of the noise correction 1. They enter as a full covariance.
- **Models as in the gate:** form B with the baryon scale s free in its sealed band; the best of the four predicted halos with the same freedom of s; the 2 % model floor per ring, shared by the two tracers in
  one ring. LFL1's label rule with N = number of ring speeds; MWB1's whole-curve label with the same covariance; both must hold at R0 = 8.122, 8.178, 8.275 and 8.34 kpc, else (R0 dependent).
- **T3 word per footing, both tracers together: WOULD FAIL** if LFL1's label is PREDICTED HALO PREFERRED or MWB1's contains EXCLUDED, **else WOULD PASS.** Each tracer alone is printed.
- Information: Delta when an extra error shared by all rings beyond 12 kpc (2.5, 5, 7.5, 10 km/s, for motions that are not steady circles) is added.

## 5. Lane word per footing
**G12 FAILS** if T1 FAILS. **G12 PASSES** if T1 PASSES and T3 WOULD PASS. **G12 PASSES BY THE LETTER ONLY** if T1 PASSES and T3 WOULD FAIL. "(FRAGILE)" is added if any of these changes the word:
- T1: 1/h outside 0.716, 0.986 (one sigma), 0.670 (GDL1), 0.627 (GAX1's plain counts); step at 11 or 13 kpc; 1/h back to 1/3 beyond 18 kpc; curve cut at 18 kpc; stray bin kept.
- T3: 1/h centred on 0.670 +- 0.177 or 0.627 +- 0.135; the Sun's speed errors replaced by LFL1's 3 % common error; ring 17 left out; all azimuths to 60 degrees.
T2 does not enter the word; it says how much a pass is worth.

## 6. Checks
- **Known answers (run before this file, all exact):** KA1 SB1's stored curve returned from the stars (difference 0); KA2 the official file and its Delta -0.475 / +0.227 with every label; KA3 the release-day
  diagnostic -0.73 / +0.30; KA4 the full-covariance score equals LFL1's to 1e-14. **To come:** KA5 the ring speeds agree with GAX1's stored ring excesses within 0.1 km/s.
- **Mutations:** M1 1/h outside -0.851 must lower the speed at 15 kpc, and 0.851 must raise it (the sign I once had backwards). M2 form B's own curve planted as the data (1 % errors) must not read PREDICTED HALO PREFERRED on its own footing. M3 the
  1.38e12 halo planted with 1 % errors must read PREDICTED HALO PREFERRED on canonical. M4 T3 without the shared errors must give a larger chi-squared for form B on both footings.
- A Lean file certifies the word rules on the stored numbers; a false twin must fail.

## 7. Wording and limits, fixed now
"PREDICTED HALO PREFERRED" is not softened; never "confirmed", never "LambdaCDM excluded". This comparison cannot come out in form B's favour inside 27 kpc (decision 2026-11-28b): its best result is a tie.
The halo has the freedom of its four masses. SB1's distances are not re-measured here. T3 is self-built and outside the gate's list of analyses, and it assumes the outer disc is in a steady state apart from the listed errors.
