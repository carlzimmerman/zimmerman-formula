# A0R1 RESULT: the rotation curves accept a0 re-anchored on the framework's own CMB fit (scratch, untracked, 2026-11-19)

Criteria `FROZEN_CRITERIA.md` sha256 126fe29a1178a28a...; written before any number. Output `a0r1.out`, `a0r1.json`
(`python3 a0r1.py`, seconds). kappa = 1/2 FITTED; not theory closed. Footings never pooled. Adopts nothing: no footing moves.
Nothing here says the data favour the framework.

Raw SPARC, standard cuts (Q <= 2, Inc >= 30 deg, errV / V <= 0.10): 2,700 points in 149 galaxies (K1 passes). Fixed
mass-to-light 0.5 (disc) / 0.7 (bulge), no per-galaxy fitting. S1 = rms of log g_obs - log g_law over points.

| footing | a0 tested | change | S1 | Dr = S1 - S1(footing) | verdict (S1) | S2 word |
|---|---|---|---|---|---|---|
| canonical 9.3603e-11 | (footing) | | 0.1359 | | | |
| canonical | 9.5565e-11 (tau prior fit) | +2.1 % | 0.1352 | -0.00066 +- 0.00023 (-2.9 sigma) | PREFERRED | NOT SEPARATED |
| canonical | 9.6939e-11 (tau free fit) | +3.6 % | 0.1348 | -0.00107 +- 0.00039 (-2.8 sigma) | PREFERRED | NOT SEPARATED |
| alt 1.1312e-10 | (footing) | | 0.1326 | | | |
| alt | 1.1460e-10 (tau prior fit) | +1.3 % | 0.1327 | +0.00001 +- 0.00016 | NOT SEPARATED | NOT SEPARATED |
| alt | 1.1559e-10 (tau free fit) | +2.2 % | 0.1327 | +0.00004 +- 0.00026 | NOT SEPARATED | NOT SEPARATED |

- Teeth: 2 x footing reads DISFAVOURED on both (2.6 and 6.0 sigma); footing against itself gives exactly 0.
- The rotation curves' own best value at this mass-to-light: a0* = 1.132e-10 +- 0.072e-10 (bootstrap over galaxies).
  The alt footing sits on it (-0.01 sigma); the canonical footing is 2.7 sigma (statistical) below it.
- Mass-to-light moves a0* far more than 2-4 %: 1.486e-10 / 1.132e-10 / 0.898e-10 at disc values 0.4 / 0.5 / 0.6.
  So the size of the PREFERRED on the canonical footing is small (0.001 dex in rms) and its sign depends on the
  mass-to-light choice; it says only that the re-anchored value is not worse.

**Reading.** The rotation curves do not resist the re-anchor: on the alt footing they cannot tell the values apart, on the
canonical footing the re-anchored values fit slightly better. Rotation curves cannot pin a0 to 2-4 %; the mass-to-light
assumption alone moves it by 20-30 %. With kappa = 1/2 and the framework's own CMB fit, the definition through rho_crit
gives 1.146-1.156e-10, within 1-2 % of the rotation curves' own 1.132e-10 at mass-to-light 0.5; the definition through
rho_Lambda gives 0.956-0.969e-10, 2.3-2.4 sigma (statistical) below it and inside the mass-to-light range.

**Not claimed / not done.** No footing is moved; that is the owner's decision. The record's own SPARC statistic (QX8 /
PD1, rms 0.056 after per-galaxy fitting) was not re-run at the new values; its per-galaxy freedom would absorb a 2-4 %
change. The deposited LTP1 prediction stays frozen on the footings.
