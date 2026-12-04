# KSY1 result: the 0.5-1.1 Mpc gap closes around host-free lenses (canonical / alt)

> **Addendum 2026-12-04** (`ADDENDUM_2026-12-04_REVIEW.md`; no word changes):
> - Host-free is a separate selection on projected environment, not a nested step after f30. 24,141 of its lenses
>   are not in f30.
> - T2's frozen word is RANDOM SIGNAL MATTERS. NEGLIGIBLE is D6's reading.
> - Of the host-free drop of -0.179 dex, -0.034 is the model's rise and -0.145 the data's fall.
> - A third reading, selection on emptier sight lines, stands beside the two accounts.

**The question.** Does a measurement systematic carry KiDS's 0.5-1.1 Mpc excess over form B? The excess is +0.185 /
+0.181 dex, 7.5 sigma, in G11a.

**Answer, under the departures recorded in `DEPARTURES.md`:**
- **Lane word, both footings: A MEASUREMENT SYSTEMATIC CLOSES THE 0.5-1.1 Mpc GAP.**
- **Primary test T4: THE 0.5-1.1 Mpc GAP IS ISOLATION LEAKAGE.**
- **The shear measurement itself is clean.** Cross shear, uniform randoms, the jackknife errors and an independent
  re-measurement all pass or are negligible.
- **What closes the gap is the lens sample.** B21's photometric isolation, which B21 trust to about 0.3 Mpc, keeps lenses
  whose 0.5-1.1 Mpc signal carries their environment. Around host-free lenses, form B's harness is level with the data
  from 0.5 to 2.7 Mpc.
- **G11a as a whole still FAILS on host-free lenses.**

**Record.**
- **Criteria:** `FROZEN_CRITERIA.md`, origin 2905432260, committed alone first. The owner typed "Yes, test it".
- **Frozen code:** reads NO VERDICT, because the staging code evaluated check K2 per lens rather than on the stacked bin
  the criteria name (D1). On the stacked bin K2 passes, and with that every check passes.
- **The randoms:** the frozen randoms sat on real galaxies (D6). T2 is read with uniform randoms.
- **Second look:** an independent Opus review checked both scripts. Its findings are D1-D5 and D7-D9.
- **Not blind:** see the criteria.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field
component, never a particle. No download: the 17.7 GB KiDS catalogue was already on disk. Adopts nothing.

## What was done

1. **Staging.** The record's own lensing estimator (CFG116's loop, unchanged) was run in B21's 15 radial bins.
   - It covered all 181,477 isolated lenses, plus one random point per lens, over 21.3 million KiDS sources.
   - K1 reproduces the record's earlier sums exactly (0.0e+00), and K3 reproduces its sky patches.
2. **Four nested lens sets.**
   - W10: B21's rule as the record implements it.
   - f20 and f30: stricter windows.
   - HF: host-free, no photometric host within 230 Mpc; 40,667 lenses.
3. **For each set:** the data are B21's profile scaled by the set's re-measured profile over W10's. The model is form B's
   G11a harness (ISO1) rebuilt for that set, from its own masses and its own neighbour recount.

## T4: the isolation ladder (G1M = 0.5-1.1 Mpc, log of data / model)

| set | lenses | G1M, frozen ratio form | Delta from W10 | full G11a grade (additive form, D2) |
|---|---|---|---|---|
| W10 (B21) | 181,477 | +0.185 (7.5 s) / +0.181 | - | FAILS, chi^2 199 / 196 |
| f20 | 93,020 | +0.146 (4.3 s) / +0.143 | -0.038 +- 0.025 | FAILS (G1M, G3M) |
| f30 | 57,265 | +0.083 (1.8 s) / +0.080 | -0.101 +- 0.044 | canonical FAILS on G100 only (+0.105, 2.6 s; chi^2 p 0.06); **alt PASSES** (chi^2 60.1 / 48, p 0.11) |
| **HF** | **40,667** | **+0.005 (0.1 s) / +0.002** | **-0.179 +- 0.026 (6.9 s)** | **FAILS:** G1M +0.010, G3M +0.017 pass, but G100 +0.102 (2.6 s, canonical) and chi^2 96.7 / 93.1 of 48 (p 4e-5 / 1e-4) |

Values are canonical / alt.

**How to read it.**
- **The gap shrinks step by step as isolation tightens,** and at HF it is gone at 0.5-1.1 Mpc (G1M) and at 1.3-2.7 Mpc
  (G3M, additive form).
- **The two forms of the data vector give the same word on both footings.**
- **Null twin:** a random 40,667 of W10 gives Delta -0.004 +- 0.031. The drop is not a small-sample effect.
- **Per bin** (`ksy1_perbin.out`, post hoc):
  - The 0.5-1.1 Mpc signal of host-free lenses is 0.48 +- 0.15 and 0.85 +- 0.05 of W10's in the two heaviest bins, each
    about 3 sigma.
  - Bin 2 is 1.10 +- 0.26, and bin 1 is too sparse to read.
  - In the same bins the inner signal (0.08-0.45 Mpc) goes up (1.24 +- 0.11, 1.04 +- 0.05). This is a change of shape,
    not a lower calibration.
- **The model moves the other way.** For host-free lenses the model is higher at 0.5-1.1 Mpc (+0.05 dex, from more
  counted neighbours). The closing comes from the data.

## The other tests

| test | result | word |
|---|---|---|
| **T1 cross shear, 0.5-1.1 Mpc** | re-measured chi^2 12.1 / 12, template amplitude +0.06 +- 0.04; B21 8.4 / 12, +0.01 +- 0.05 | CROSS NULL PASSES (both) |
| **T1 cross shear, 1.3-2.7 Mpc** | re-measured 14.6 / 12; B21 18.4 / 12 | CROSS NULL PASSES (both) |
| **T2 randoms** (uniform sky points, D6) | 0.5-1.1 Mpc amplitude -0.006 +- 0.167 Msun/pc^2, f_rand -0.005 (2 sigma bound: 28 % of the gap) | RANDOM SIGNAL NEGLIGIBLE |
| **T3 jackknife errors** | jackknife sigma 1.19x B21's analytic sigma at 0.5-2.7 Mpc; G11a regraded: G1M +0.193 / +0.189 (6.6 / 6.5 sigma) | G11a FAILS WITH JACKKNIFE ERRORS |
| **T0 reproduction** | re-measured / B21 = 1.10 inner, 1.12 at 0.5-1.1 Mpc; shape ratio Q = 1.01 +- 0.07 | B21's profile shape is reproduced |

The frozen T2, with randoms on real galaxies, read RANDOM SIGNAL MATTERS. That is those galaxies' own lensing, not a
systematic (D6).

## What this does and does not say

**It says:**
- The 0.5-1.1 Mpc excess in G11a lives in the lenses that have a photometric host within 230 Mpc. Those are 78 % of B21's
  isolated sample.
- Around lenses with no such host, form B's harness meets the data from 0.5 to 2.7 Mpc on both footings.
- **The shear measurement is not the cause.**

**It does not separate two readings.** In the hosted lenses, either:
- B21's measurement carries signal from leaked satellites that are not isolated (the sample beyond B21's trusted 0.3 Mpc);
  or
- form B's harness under-models those lenses' environment. For example, the counted-once rule gives neighbours inside a
  lens's turnaround radius their baryons only. That is right for a central galaxy, but not for a satellite whose host
  owns the turnaround region.

**Still failing on host-free lenses:**
- G11a fails at 0.08-0.13 Mpc on the canonical footing: host-free lenses read +0.10 dex above the model there.
- Its overall chi^2 fails on both footings.
- The alt footing passes every group on HF but fails chi^2. On f30 it passes G11a outright.

**Status:** nothing is adopted. G11a's registered grade on B21's sample is unchanged. Grading G11a on host-free lenses
would be a new choice, the owner's call.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
