# Wave 3 brief (2026-12-09): the last measurement channel before the law is declared dead

**State (from `WAVE2_VERDICT_2026_12_09.md`, verified):** form B 10/5/2; ceiling 11/4/2 (12/3/2
only under P4R1); kappa FITTED and closed from the CMB side (K1_CMB: A2 forces p=0, eps=0,
kappa=1); G10c FAILS with two independent no-gos — the inclination channel cannot move the
105-system median (G10C_BIAS), and no <= 2-parameter key reconciles the 105 with SPARC (G10C_KEY;
the two samples sit at the same MOND depth and the same tested keys, yet differ by 0.65 dex).

**The one untested channel: the velocity estimator itself.** The 105 HUDs are mostly unresolved
single-dish HI widths (W50); SPARC's are resolved rotation curves. If W50 is not 2 V_rot for the
105, the g_obs they report is biased low, and the 0.647-dex deficit could be a measurement effect
rather than a law failure. This lane computes the maximum justified correction and decides.

**Lane G10C_DISP** (write in `deepseek_push/AGENTS_2026_12_09_WAVE3/G10C_DISP/`):

- Read `WAVE2_VERDICT_2026_12_09.md`, `G10C_BIAS/REPORT.md`, `G10C_KEY/REPORT.md`, HIW1's
  HI-profile forward model, the 105 rows' velocity dispersions and profile parameters on record,
  and the SPARC resolved curves (UDP1/HCR1/QMD1 loaders).
- Model the W50 -> V_rot conversion for both samples:
  1. **Pressure support / asymmetric drift** for gas: `V_c^2 = V_rot^2 + 2 sigma^2 dlnSigma/dlnR`
     (state the sign and the gas vs stellar version), evaluated at the outer HI radius where W50
     is measured; use the record's sigma and surface-density slopes where available.
  2. **Beam smearing and channel resolution:** convolve the model line profile with the beam
     (the 105's single-dish beams are comparable to the disc) and the channel width; compute the
     bias in W50/2 vs the intrinsic V_rot, including the inclination inversion.
  3. **The turbulent floor:** HIW1's forward model already includes sigma/V; use it as the control,
     not as the answer.
- The target is **0.647 dex in g = a factor 2.106 in V** (2.106^2 = 4.44 in g). Compute the
  maximum justified correction for the 105 and for SPARC's faint quartile (n=17, the binding
  check at -0.068) and the fraction of the target it supplies. If the maximum is < 0.1 dex, or
  needs sigma > V, report the no-go: the falsification is final and the universal law is dead.
  Do not fit a free correction to the 105; use the measured sigma and profile parameters, and
  state every assumption.
- Check both footings (canonical 9.3603e-11, alt 1.1312e-10; never pooled); no gate word; no
  network; no fabricated numbers. The parent re-runs every script.

**If this lane is a no-go**, the next deliverable is not another key: it is a new law or a new
ontology (the 105 demand a boost that saturates at low g, while SPARC's faint quartile forbids a
suppression at the same depth). That is a structural change for the owner to choose, not a fit.
