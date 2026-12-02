# QAC1 RED TEAM (post hoc, INFORMATION ONLY): is the glide the axisymmetric radial force?

Written 2026-12-02, after the DR4 fit and RESULT.md, at the coordinating session's request (the owner's standing rule:
red-team the data assumptions behind every failing row). **No frozen label changes.** The verdict in RESULT.md stands
as written: form B EXCLUDED on both footings, PREDICTED HALO PREFERRED like for like, A1 LEVEL. Numbers come from
`qac1_redteam_vc.py` / `.out`. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

## 1. The glide against the direct V_c(R0)

The glide gives g_R = 2.668e-10 m/s². The measurement error (stat plus l_max, without the model floor) is 0.054; with
the floor the total is 0.120. Read as a speed, that is **259 km/s**.

| Direct V_c (km/s) | V_c^2 / R0 (e-10) | Glide excess | Gap, measurement only | Gap, with the 4 % floor |
|---|---|---|---|---|
| DR4 self-built curve (DR4MWV1, MWB1 detail): 229.2 +- 9.8 at R0 8.178 | 2.081 +- 0.178 | +28 % | 3.2 sigma | 2.7 sigma |
| Eilers et al. 2019: 229.0, 2 % systematic, R0 8.122 | 2.092 +- 0.084 | +28 % | 5.8 sigma | 3.9 sigma |
| GRAVITY R0 + Sgr A* proper motion: 234.8 +- 2.5, R0 8.122 | 2.200 +- 0.047 | +21 % | 6.5 sigma | 3.6 sigma |
| Same, at R0 8.178: 236.3 +- 2.5 | 2.213 +- 0.047 | +21 % | 6.3 sigma | 3.5 sigma |

The published values are approximate literature numbers, quoted from memory rather than fetched here. The direct
values agree with each other, and the glide sits **20 to 28 % above all of them**. That is 2.7 to 3.9 sigma even with
the frozen floor included. So the excess is not the axisymmetric radial force that the bands predict: no registered
model can be right about both the glide and the rotation curve at once.

## 2. How much can non-axisymmetric pulls add?

- **The bar** adds about 1 to 2 % of the axisymmetric radial force at R0, from published bar-strength estimates near
  the outer Lindblad resonance.
- **The spiral arms** add about 1 to 3 %, from published spiral amplitudes.
- **The LMC's direct pull** is about 8e-12 m/s² in total, roughly 4 % of g. Its projection on the Galactic-centre
  direction is about 1e-12, or 0.5 % (criteria, section 0).
- **M31 and the large-scale flow** contribute less than 0.1 %.

Together these give **a few percent, at most about 5 %**. That matches the frozen 4 % floor, which is the right size
for them. They fall short of the required **21 to 28 %** by a factor of 4 to 7. Plainly, known non-axisymmetric pulls
cannot explain the excess.

The amplitudes above are literature ranges quoted from memory, not refitted here. A bar or spiral term five times
larger than published would be needed, and no published model is that large.

## 3. Does the exclusion survive against the direct V_c?

**No.** Every direct V_c (229 to 236 km/s) lies inside, or within 0.6 sigma of, each registered V_c(R0) band:

| Model | V_c(R0) band (km/s) |
|---|---|
| Form B canonical | 217.6-234.7 |
| Form B alt | 222.9-240.0 |
| LCDM predicted halo | 228.7-251.3 |

Read against the direct V_c, both forms are CONSISTENT and the comparison is LEVEL on both footings. That agrees with
what the DR4 self-built curve's own MWB1 and LFL1 rows already printed (P2_Vc_R0 NOT DIAGNOSTIC / LEVEL).

The form B exclusion therefore rests entirely on one assumption: that the glide equals V_c^2/R0. The direct data say
that assumption fails at about 3 to 4 sigma for every model. LCDM's halo reads CONSISTENT only because its band reaches
higher, since its heaviest halo predicts more than the measured V_c.

## What the excess could be (not tested here)

The checks done so far are robust to the reliability flag, the solution type, the magnitude split and the DR3 overlap,
and the |b| > 30 deg cut lowers g_R by 0.11 (RESULT.md). The remaining candidates are:

- a frame-level systematic in DR4's quasar proper motions (the amplitude rose from 5.05 in EDR3 to 5.82);
- an unmodelled acceleration of the whole Galaxy relative to the quasars, which would be larger than the LMC estimate;
- a combination of the two.

None of these is a model prediction. The coordinating session may want the DR4 documentation's own glide value, if
published, as the next check.
