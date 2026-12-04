# TAE1 departures

All were found after the run. D1 was found by the run itself; D3-D5 by the independent review (an Opus subagent, which
read the script against the criteria, ISO1, CRL1 and KRR1). None changes a reading's number.

## D1 (MATERIAL to the frozen word): check 4 failed as frozen

**What failed.** Check 4 compared the density route's ESD of rho_2h, with KRR1's per-bin exclusion, to KRR1's `esd_2h`,
3 % per R at 0.5-2.7 Mpc.

| | bin 1 | bin 2 | bin 3 | bin 4 |
|---|---|---|---|---|
| max per-R relative difference, canonical | 3.4 % | 26 % | 9.2 % | 43 % |
| max per-R relative difference, alt | 2.5 % | 26 % | 9.2 % | 43 % |

By the frozen rule, both words read NO VERDICT.

**Why.** An arbitration run (`tae1_check4.py` -> `tae1_check4.out` / `.json`) adds route C: a direct high-resolution
projection, starting the line-of-sight integral at the hole's edge, with a radial grid dense around r_ex. It is run at two
resolutions and converges to 2e-6 of the peak. Against it:

| | no hole | with KRR1's hole |
|---|---|---|
| route A (KRR1 `esd_2h`) vs C | <= 0.4 % of peak, <= 0.7 % per R | <= 1.9 % of peak; up to 24 % per R |
| route B (TAE1's density route) vs C | <= 0.8 % of peak, <= 1.0 % per R | 0.9 / 3.0 / 1.3 / 12 % of peak (bins 1-4) |

Two things went wrong:
1. **The test is ill-posed with a hole.** The two-halo ESD crosses zero inside 0.5-2.7 Mpc, so a per-R relative
   difference blows up near the crossing. Even KRR1's own route misses the converged projection by 24 % on that measure.
2. **The density route is coarse at the edge.** It smooths the sharp kink in projected density at R = r_ex (it builds
   Sigma from the gradient of the cylinder mass on KRR1's grids). This matters most in bin 4, whose r_ex = 1.406 Mpc sits
   on the data radius 1.41 Mpc. There the density route makes the hole shallower than route C (-0.573 vs -0.649 Msun/pc^2),
   which raises the model.

**What it changes.**
- **SOFT and SUM** (the primary reading and the ceiling) have no hole: their densities are continuous. Without a hole,
  the density route agrees with the converged projection to 1.0 % per R, inside the frozen 3 %.
- **The hard-edge readings H and E(lambda)** carry a hole. To size the error, CRL1's reading M (H) was regraded with
  route C's two-halo ESD at 0.5-2.7 Mpc (`tae1_d1.py` -> `tae1_d1.out`). It moves G1M by +0.0002 dex and G3M by
  +0.0012 dex, and still FAILS. E(1) on the density route differs from H by at most 0.005 dex. Every E(lambda) fails G1M
  by 0.18 dex or more.
- **Side finding:** KRR1's `esd_2h` is within 1.9 % of the converged projection's peak. CRL1's numbers stand.

**Words.**
- **Frozen rule:** NO VERDICT on both footings (check 4).
- **Under D1:** check 4 is replaced by "the density route agrees with the converged direct projection to 3 % per R for
  hole-free densities, and the hard-edge readings' projection error is sized on the group amplitudes". With that, the
  word is **G11a FAILS WITH ANY EDGE** on both footings.

## D2 (MINOR): check 2's bases are not bit-identical

- The chi^2 agrees to 3.9e-15 / 3.0e-15 relative, inside the frozen 1e-9, so the check passes. The script's flag
  "bases bit-identical" reads False.
- The likely cause, not traced further: KRR1's `lens_fun` caches a lens's ESD under a key without the bin, while TAE1's
  key includes the bin. A lens mass reached in two bins through floating sums that differ in the last bit is therefore
  evaluated once in KRR1 and once per bin here.

## D3 (MINOR, review): the linear two-halo mass in the budget

- M_2h,lin is built from rho_2h as section 2 defines it, so it carries (1 - f_cnt). CRL1's M_2h does not. The difference
  is 2 % in bin 3 and 6 % in bin 4.
- It is also integrated to 100 Mpc (the grid's edge), not to 230 / (1 + z) Mpc. That is under 1 %, on both sides of the
  ratio.
- Both affect only the "ABOVE THE LINEAR CORRELATED MASS" annotation, which no passing reading uses.

## D4 (MINOR, review): annotations

- Section 4 asks that passing readings be named "with their budget". The script adds a budget only through the
  above-linear annotation.
- It also annotates only SOFT when SOFT passes.
- Nothing passes, so both points are moot.

## D5 (information, review): the bias scans keep f_cnt fixed

- SOFT with bias x 0.8 and x 1.2 keeps CRL1's f_cnt, where CRL1 recomputed it per scale.
- f_cnt is 0 in bins 1-2 and at most 0.06 in bins 3-4.

## D6 (the stated expectation was wrong at 1.3-2.7 Mpc)

- The criteria expected a soft edge to move G1M and G3M by "a few hundredths of a dex at most".
- G1M moved by +0.011 dex, the wrong way. G3M moved by -0.10 dex, toward the data.
- Check 7's planted amplitude came back at 1.28 +- 0.40 on both footings, so the shift SOFT - E(1) is detectable at about
  2.5 sigma. The check is not vacuous.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
