# WFI17 amendment A2: the faults of the source distances, measured twice more; how all measurements are joined

2026-12-22. Committed before the runs it covers. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

**Seen.** `wfi17_others_real.out`: on 172,456 and 211,382 galaxies that are no lens here the climb is weaker but has the same sign. Within 300 kpc: s -0.095 +- 0.055 (KiDS), -0.083 +- 0.055 (DECADE); d 0.22 +- 0.16, 0.30 +- 0.20; e +0.0038 +- 0.0016, +0.0005 +- 0.0011. To 1 Mpc: half of that and less. KiDS sources in front of the lens do not point at it (e -0.0027 +- 0.0015, lone lenses -0.007 +- 0.005): a shape error of 0.005 for all sources alike is out. So the shape error is no way to 1.1; a wrong distance scale, or sources at the lens, is not excluded by this alone. `wfi17_sim.out`: my SI code gives WFI7's simulated signal back within 1 per cent.

**Read, not measured by me:** Heydenreich et al. 2025 (arXiv 2506.21677, text on disk) report that DESI galaxies' light bending rises with source redshift, strongest for their first LRG bin, and think a shift of HSC's two far bins the likeliest cause. I have not opened their files bin by bin.

**Two more measurements of s, d, e, true signal free as in A1:**
1. The same two programs on DESI galaxies at redshift 0.30 to 0.50 (star mass above 10^10): there a wrong source distance costs far more.
2. The published signals of Heydenreich et al. per source bin (KiDS-1000, the forerunner of KiDS-Legacy; DES Y3, the twin of DECADE; HSC Y3 as information), lenses at 0.1 to 0.6, their errors, their redshift distributions, 0.08 to 10 Mpc/h (e: below 1 Mpc/h); source bins whose mean lies more than 0.2 behind the lens bin's mean.

**Joining.** Per survey, the value of each fault is the mean of (A1 within 300 kpc; item 1 within 300 kpc; item 2 of the twin), weighted by their errors; the error grows by the root of chi-square per degree where that is above 1. For e also the KiDS sources in front. These replace the priors; the rest as in A1. Rows: to 1 Mpc in place of 300 kpc; without item 2; without item 1.

**A slip in A1's checks:** it asked for 1.5 errors from one draw of noise; two of eight draws came at 1.8. That says nothing about a bias. The check becomes: mean of 20 draws within 0.7 errors of zero, scatter 0.6 to 1.5 errors. The readings above were made before this was seen.

**Expected:** s between -0.05 and 0 on both; c_z 1.02 to 1.08.

Termination line: WFI17; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
