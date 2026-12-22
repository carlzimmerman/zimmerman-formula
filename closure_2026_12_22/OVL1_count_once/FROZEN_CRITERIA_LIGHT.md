# OVL1, light in the cosmic web: frozen criteria

2026-12-22. Committed alone, before any script or number of this part. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 9.3603e-11) / alt (1.1312e-10 m/s^2), never pooled. Cold dark energy is a field component, never a particle.

## 1. Why

T4 grades how matter clumps. It does not grade how light bends. In both equations light feels what ordinary matter feels, so wherever the law is open in the web, the web bends light more than Newton's pull of its matter. Neither the first criteria, nor SYN11A's, nor the audit of this lane names that. Cosmic shear surveys measure it.

**Credit.** On 2026-09-25 (STANDING.md, L363) an earlier switch passed every gate until cosmic shear, because the extra pull round each galaxy added lensing power. DE2 then asked the law to be off in the web by z 0.5. This part asks the same of "the stronger pull wins".

**Known before this freeze (not blind).** The lane's own table for the linear web, first equation, pull on ordinary matter and light over Newton's, canonical: k 0.05: 1.111, 1.049, 1.024, 1.009, 1.002 at z 0, 0.3, 0.5, 0.75, 1.1; k 0.2: 2.19, 1.58, 1.31, 1.12, 1.03; k 1: 4.17, 3.18, 2.64, 2.01, 1.38; k 3: 4.40, 3.41, 2.91, 2.30, 1.56.
Alt is a little higher. Second equation: 1 everywhere. So a failure of the first equation is expected. No shear, no real (non-linear) web and no light power has been computed.

**The general reason, by hand** (Lean to follow). For any local field energy with a least-energy state, two places with the same pull c from cold dark energy and ordinary pulls b < b': the total pull on ordinary matter and light is at least as large at b' as at b (along b' - b). Well mixed matter has b' = c / 5.41,
a galaxy's outskirts less. So if the law acts in the outskirts of a galaxy that keeps its full halo, light in the web at the same cold pull is bent at least as hard. No choice of the energy avoids it; only a range, a clock or a new source can.

## 2. The web

Own particle-mesh runs under Newton's gravity (the lane finds total matter within a few per cent of that; leaving the extra clumping out is kind to the equations): 128^3 particles, force mesh 256^3, boxes of 120 and 40 Mpc, the lane's cosmology and linear spectrum, z = 1.1, 0.75, 0.5, 0.3, 0.15, 0.
Ordinary matter is the share f = 1/6.41 of the mass everywhere. The static equation is solved on the 128^3 density mesh by the lane's solver, waves longer than the box entering as a uniform cold pull, as in `ovl1_growth.py`.

    R(k, z) = power of the pull on light / power of Newton's pull of all matter

Box 120 is used below k = 0.6 per Mpc and box 40 above; both are printed where they overlap. Above z 1.1 R falls to the lane's linear value at z 1.6 and 2.2, then 1. Above the last trusted k (3 per Mpc in box 40) R is held.

## 3. Raw cosmic shear

KiDS-Legacy xi+ and xi- as published (357 points inside the survey's own cuts), published covariance, n(z) and redshift priors, own code. Matter power: HMcode-2020 with the feedback strength free in the survey's range (log T 7.3 to 8.3), standard background, one alignment amplitude free. The light power is R times it.
- **d** = best chi^2 with the equation's R minus best chi^2 with R = 1, amplitude tied to the microwave background: sigma8 = 0.811 +- 0.02.
- Robust set: amplitude fully free (0.4 to 1.1); redshift priors doubled; no alignment; large scales only (xi+ from 10, xi- from 60 arcmin); half the extra, R -> 1 + (R - 1)/2; the whole covariance multiplied by the median squared ratio of the two predictions.
- **Word, the record's rule** (CFG592 `klass`): EXCLUDED if d >= 9 and every robust value >= 9; TENSION if d >= 4; CONSISTENT if d < 4 and no robust value reaches 9; else NOT DIAGNOSTIC.
- Beside it, Planck PR4 lensing bandpowers, conservative range: amplitude moved by |r - 1| <= 0.048 passes (CO1's line C4).

## 4. Runs

1. First equation (n 8, xi 1.29e4 / 1.17e4). 2. Second equation (n 2, xi 1000). 3. First equation without range term.
4. **The least any local theory must do.** B(M) = largest law(b)/M over demanded places whose cold pull is M (1 - f), and 1 where nothing is demanded; light in the web then feels B times Newton's pull (its gradient part). Demands, with the counted halos of the rows: L1, only 1e10 Msun, 100 to 300 kpc; L2, 3e9 to 1e11 Msun, from where the
   law first beats the halo to 300 kpc; L3, 3e9 to 1e11 Msun, from half of R200 to 1 Mpc. An estimate, checked against run 3 with all of the first equation's places demanded.
5. **Can the range term save it?** xi times 10, 100 and 1000, n 8: the shear word, and T5's own test (total pull round 1e11 Msun at z 0.2 within 10 per cent of the rule out to 0.5 Mpc). Sensitivity only. A value picked here is not a result.

## 5. Known answers and MUTATE

- K1: with R = 1 and the amplitude free, S8 within 0.03 of the mean of the survey's own xi+- chain, best chi^2 within 25 of its best (412.8). K2: power of the web within 15 per cent of HMcode (no feedback) for k 0.1 to 2 per Mpc at z 0.3. K3: a huge range term returns R = 1 within 1e-3; the solver fed the linear web returns 1.58 (k 0.2, z 0.3, canonical) within 5 per cent.
- K4, teeth: mock data made with the first equation's own best prediction must prefer it to R = 1 by at least 9.
- MUTATE: the extra pull on light switched off (R = 1): the first equation's word must change, exit 1. If a known answer fails the word is NOT EVALUABLE.

## 6. What follows

- First equation EXCLUDED on a footing: the result page says RULED OUT BY LIGHT IN THE WEB for that footing, beside the frozen words, which stay as they are. The sentence that a galaxy can hold both the law and its full halo is then withdrawn for it.
- L1, L2 or L3 EXCLUDED: for that demand, no local theory of this kind (no range term, no clock, no further source) can give a galaxy both. If all three are, the galaxy problem has no answer in this class.
- Any of them CONSISTENT: a narrow door is open and is named, not entered.

Expected, written now: first equation EXCLUDED on both footings 0.90; second CONSISTENT 0.97; L3 EXCLUDED 0.80, L2 0.80, L1 0.50; some xi in run 5 passing both 0.20; Planck lensing fails for the first equation 0.50.

Termination line: OVL1 light; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
