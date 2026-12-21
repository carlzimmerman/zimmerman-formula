# SHO36 plan: the Milky Way curve read with the law itself in place of RM-v

2026-12-21, written before any kappa of this lane is computed from real data. Lane registered in ADDENDUM_A9.
**POST HOC.** The curve was measured and read on 2026-12-02. No sealed number, decision or word is changed. kappa = 1/2 is FITTED.
Footings canonical / alt are never pooled.

## 0. Known before this plan (not blind)

- KAP1 (cited as KDR4): RM-v gives 0.580 / 0.4825 at the central stellar mass; envelopes 0.4675-0.7350 / 0.3875-0.6075.
- The size of RM-v's excess is on record twice before SHO24: CFG516 README (RM-v about 9 per cent higher in pull; a0 of the SPARC fit 0.047 dex lower
  than with the algebraic law and 0.078 dex lower than with the full field) and MWR1 (RM-v over the pointwise law +0.035 to +0.048 dex in pull inside 13 kpc).
- MWR1, on another curve (MWD1) and with the stellar mass integrated out: inside 13 kpc a0 = 1.43e-10 pointwise against 1.17e-10 with RM-v; over 6 to 25 kpc
  1.07e-10 against 1.10e-10. So the shift may depend on the radial range and may have either sign over the full range. The lead's note expects "up".
- CFG553's sealed table holds the full field (PD) at kappa = 1/2: it is slower than RM-v by 12 km/s at 5 to 9 kpc and by 2 km/s at 27 kpc. I have seen those values
  and the data values (229 km/s at 6 to 9 kpc) side by side.

## 1. The three versions (one premise changed at a time)

All use the same baryon grid, the plane z = first cell centre (0.01 kpc), and a0 = A0[footing] x kappa/0.5, A0 = 9.36e-11 / 1.13e-10.

| id | in-plane speed | code |
|---|---|---|
| RM-v | baryons' Newtonian pull + round cloud, M_cold(<r) = r v_law^2/G - M_b(<r) | KAP1's `vc_rmv`, imported read-only |
| L1 | v^2 = R nu(gN/a0) gN, gN the baryons' in-plane Newtonian pull | CFG532's `ALG` line, same kernel |
| L2 | full field around the disc (div of nu gN, then Poisson) | CFG516's `build_PD`, executed read-only |

- **Kernel.** Headline: KAP1's own nu = 1/(1 - exp(-sqrt y)), so that only the geometry changes. MWK1 found that this is not the adopted law, whose kernel is
  nu = 1/2 + sqrt(1/4 + 1/y) (mu = x/(1+x)). All three versions are repeated with the adopted kernel as a second table. Neither is chosen by its kappa.
- L2 in CFG516 is the QUMOND form. HLZ1's solver of the action's own equation, div(mu grad Phi) = 4 pi G rho, is run at kappa = 1/2 on the central row with the adopted
  kernel, and the difference is printed. It counts as the same field if the speeds agree within 1 per cent from 6 to 26 kpc.

## 2. Baryon rows

- Headline: KAP1's five rows (McMillan 2017 shape, stars x 0.895, 0.9475, 1, 1.0525, 1.105, gas held).
- Information: MWH1's three halo-free corners (centres only) H1 2.69e10, H2 4.00e10, H3 4.70e10 Msun. McMillan's stellar mass is halo-fitted (MWS1).

## 3. Data and estimator (KAP1's, unchanged)

- `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json`, 39 bins, R x 8.122/8.178. KAP1's text gives the path
  relative to the release-day folder. The diagnostic curve is run beside it, as in KAP1.
- chi2 = r^T C^-1 r, C = diag(stat^2 + (0.02 M)^2) + (0.03 V)(0.03 V)^T. kappa grid 0.300 to 0.800, step 0.0025; 68 per cent at chi2_min + 1, 95 at + 4.
  Envelope = union of the five 68 per cent intervals. Words: "kappa = 1/2 inside / outside", same for 0.551.
- If a best value or an interval reaches the grid edge, the word is still read on KAP1's grid as its rule says (open at that edge), and the closed interval is given
  from a wider grid, 0.05 to 3.0.
- Ranges: all 39 bins; R < 12 kpc; R >= 12 kpc (model-frame radii). The covariance is cut to the bins used.

## 4. What counts as reproduction (before any swap)

- C1: RM-v at kappa = 1/2 equals CFG553's sealed P2 speeds to 1e-6; L2 with the headline kernel equals the sealed PD speeds to 1e-6; both footings, all five rows.
- C2: KAP1's `kdr4_frozen.json` reproduced exactly: kappa_best, both intervals, chi2 to 1e-6, both envelopes.
- C3: a planted kappa = 0.60 curve is recovered within 0.005 by the same version, for every version and footing.
- C4: L2 is tabulated in ln a0 and splined; the spline agrees with direct solves between nodes to 1e-4.
- C5: a halo-free row's RM-v and PD equal MWH1's own tables (QH1, QH2, QH3, central row) to 1e-6.
- MUTATE: (a) a0 scales as kappa^2 in the fit while the plant keeps the linear law: C3 must fail; (b) the stars are halved: C1 must fail. Exit code 1.

## 5. Read-outs

1. kappa_best, 68 and 95 per cent, envelope, chi2 at 1/2, per version, footing, range, kernel. KAP1's words re-read.
2. Bias of the label alone: a noiseless L1 or L2 curve at kappa = 1/2 read with RM-v.
3. Stellar mass (McMillan shape, stars scaled, gas held) that each version wants at kappa = 1/2, with its chi2 + 1 range, against 5.43 +- 0.57e10 (KAP1's
   census) and MWH1's halo-free 2.69 to 4.70e10.
4. chi2 of RM-v, L1, L2: at kappa = 1/2 on the central row; with kappa free; with the stars free inside the census at kappa = 1/2. A difference is called a
   preference only at |delta chi2| >= 9 (CFG553's rule); it is also set against the difference expected if one version were exactly true (noiseless plant).
   Beside it, information: the same with the random-only error file.
5. AFFECTED.md: other results that use RM-v in the plane, with file and line, and an estimate from the size of the change. None is rerun.

No choice in this plan may be changed for the kappa it gives. Changes go to DEPARTURES.md. Lean is not needed: the lane has no algebra beyond a fit.
