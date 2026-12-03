# DR4NF1 departures (append-only)

POST HOC lane, information only. kappa = 1/2 FITTED; footings never pooled; adopts nothing.

## D-NF1-01 (after the first data run): the mutated-slice twin as frozen cannot bite; a shape mutation added

The frozen twin multiplies v_perp by 1.10 in the 375-440 pc slice. The frozen fit has a free normalisation (kappa), so a uniform
velocity scale is absorbed and gamma-hat does not move at all (rise 0.00 sigma, both footings). The frozen twin is reported as
FAILED. Added beside it: v_perp in that slice only multiplied by the pipeline's own shape, gamma_of_y(g_proj / a0_can, 1.30,
y_extN(a0_can)), which changes the low-to-high acceleration ratio the fit reads. Pass rule unchanged (rise >= 3 sigma_i, every
other slice unchanged exactly). This is a correction of the twin's design after seeing that it could not move, not after
seeing any slice word.

## D-NF1-02 (after the first data run): far half matched in total mass, information only

The comparison table showed the far half's total mass higher (median 1.75 vs 1.54 Msun). A fourth matching recipe (deciles of
M_tot, same rejection rule and seed) was added. Its mock reference comes from a separate conditioned run on the same sky seeds
with only the masks `far` and `farM_Mtot` (H0 and T; the fit bootstrap stream therefore differs from the main run; its
sigma_move uses that run's own far half). It enters no word.

## D-NF1-03 (note, no change of rule)

The canonical fit of the 375-440 pc slice sits on the frozen GRID's lower edge (0.90; sigma_fit 0.02, smaller than the others).
The section-5 rule sigma_i = max(sigma_fit, SD(H0)) uses SD(H0) = 0.065 there. The far half matched in G or in M_tot also sits on
the edge on some footings. Values at 0.9000 are a floor, not a measurement.

Mock part files (64 realisations per run, about 1 MB of JSON) are kept in the session scratchpad, not committed; they are
reproduced by `nf1_mocks.py` from the seeds in FROZEN_CRITERIA.md section 3 (about 25 s per run on 6 processes).
