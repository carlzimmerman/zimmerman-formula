# QW10_G16_VC · controls

The lane's controls, with their measured values, their lines, and the file that carries them. All must PASS before
any word is issued (FROZEN §8); they do, and the word is a negative. kappa = 1/2, 5.41 and L* FITTED; footings never
pooled. Source: `QW10_G16_VC_RUN.out` (run) and `QW10_G16_VC_TWINS.out` (twin control arm); re-verified from the
committed JSON by `scripts/qw10_check.py` (40/40 PASS, `--mutate` exits 1).

| control | what it checks | measured (canonical / alt) | line | result |
|---|---|---|---|---|
| **K1** | the instrument reproduces QW9's committed R3, R2 and S1 `V_c(R0)` and `K_z(R0,1.1)` | R3 203.155111 / 207.372640, Kz 67.99064 / 69.04574; R2 215.224016 / 220.258089; S1 215.317029 / 220.526492 — all rel **0.0e+00** | 0.1 % | **PASS** |
| **K2** | the independent analytic construction `V_c^2 = R g_plane + G M_c(<R)/R` reproduces the gridded solver for the spherical cells | R2 4.17e-05, R3 4.10e-05 (canonical); 4.15e-05 / 4.02e-05 (alt) | 1 % | **PASS** |
| **K3** | the sealed band table is self-consistent and matches LFL1's printed bands | `at_s` vs per-variant `Vc_R0` 0.0e+00; `lo/hi` vs min/max 0.0e+00; vs the RESULT print 0.0312 / 0.0419 km/s | 1e-9, 1e-12, 0.05 km/s | **PASS** |
| **K4** | the three pre-registered baryon-scale measures agree | M1 1.00079620, M2 1.00058487, M3' 1.00464967; spread 0.004065 | 0.02 | **PASS** |
| **K5** | the record's own baryons in the sealed (plane-field nu_mono) construction reproduce the **sealed** s=1 central value | 226.3324 vs 226.3688 (canonical, rel 1.61e-04); 231.6564 vs 231.6646 (alt, rel 3.57e-05) | 1 % | **PASS** |
| **K6** | the two footings are tagged separately and differ | a0 9.360324825028e-11 / 1.131203541441e-10; abs(dV_c(R3)) = 4.217529 km/s | 1e-6 | **PASS** |
| **K7** | R3's roundness | analytic q_rho = 1.000000 exactly (U2); grid-sampled 0.998386573 / 0.998191588 | analytic exact; grid 1 % (D3) | **PASS** |
| **K8** | both decomposition identities | three-term residual 0.0e+00; secondary residual 0.0e+00 (both footings) | 1e-9 km/s | **PASS** |
| **K9** | the grid ladder f = 1.5 vs 2.0 | R3's analytic `V_c(R0)` 203.1690 vs 203.1468 (rel 1e-04); s_M1 identical | 2 %, 0.02 | **PASS** |

Twin control arm: C-T1..C-T4 each PASS on the unmutated inputs (`twins/controls/README.md`), while the four twins
fail on content (4/4 DETECTED, `twins/MUTATE.md`).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
