# KDR4 RESULT (folder KAP1_kappa_from_dr4_mw_curve; cite as KDR4, see ID_NOTE.md): kappa from the Gaia DR4 Milky Way curve

Criteria origin 3c68fc73b0 (committed alone before any code or kappa value). **A measurement made after the data, not a
prediction.** kappa = 1/2 FITTED (record 0.551 +- 0.043); footings never pooled; not theory closed. Self-built curve
only; not independent of the theory's author. Nothing here says the data favour the framework.

## Word, as frozen: **kappa = 1/2 is INSIDE the B1 envelope on both footings; so is the record's 0.551**

| footing | B1 envelope (68 %) | kappa_best at the central stellar mass (B1_s1) | 68 % at B1_s1 | 95 % at B1_s1 |
|---|---|---|---|---|
| canonical (rho_Lambda) | **0.4675 - 0.7350** | 0.580 (chi2 7.01; 7.90 at 1/2) | 0.4975 - 0.6775 | 0.420 - 0.785 |
| alt (rho_total) | **0.3875 - 0.6075** | 0.4825 (chi2 7.01; 7.07 at 1/2) | 0.4125 - 0.5600 | 0.350 - 0.650 |

Data: `release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json` (the headline DR4 curve), 39 bins, MWB1's covariance
(statistical + 2 % model floor + 3 % normalisation). Model: CFG553's RM-v form B curve with a0 = A0[footing] x kappa/0.5.

## Read plainly
- The curve measures one thing, the acceleration scale: both footings' best fits at the central stellar mass sit at
  a0 = 9.36e-11 x 0.580/0.5 = 1.086e-10 and 1.13e-10 x 0.4825/0.5 = 1.090e-10 m/s^2. kappa differs between footings only
  because the footings put different densities under the square root.
- The stellar mass is the limit, as stated in advance: across the registered +-10.5 % census, kappa_best moves from 0.545
  to 0.630 (canonical) and 0.450 to 0.520 (alt). The curve's own 68 % width at fixed stellar mass is about +-0.09.
- So DR4's Milky Way curve cannot tell kappa = 0.50 from 0.55 on either footing. It does not contradict 1/2.

## Checks (`kdr4_checks.out`)
- K1: at kappa = 1/2 the RM-v curve reproduces CFG553's sealed P2 V_c exactly (max relative deviation 0) on both footings.
- K2: a planted kappa = 0.60 curve is recovered as 0.6000 on both footings.
- Twin 1 (a0 ~ kappa^2): K2 fails, 2/4, exit 1. Twin 2 (normalisation term dropped): the envelope changes (canonical
  0.4725 - 0.7450, alt 0.3900 - 0.6175).

## Departures and omissions (`DEPARTURES.md`)
- D1: CFG532's model head also parses a published curve compilation (an external file, absent on this machine); it feeds
  only a comparator curve. In the read-only copy of the head that line gets placeholder arrays. K1's exact reproduction
  shows the RM-v model is unaffected.
- D2: the criteria said B2, B2b, B3 would be printed as information. They are defined in CFG553's script, not in the
  CFG532 head this lane reads, and were not run. The headline (B1 envelope) does not use them.

## Beside it, information only
- Post hoc diagnostic curve (the DR4 curve with the scale-length defect avoided; `kdr4_diag.out`): canonical envelope
  0.4800 - 0.7575 (B1_s1 best 0.5975), alt 0.3975 - 0.6275 (best 0.4950). 1/2 and 0.551 inside on both.
