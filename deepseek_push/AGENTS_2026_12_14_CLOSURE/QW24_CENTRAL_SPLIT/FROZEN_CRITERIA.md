# QW24_CENTRAL_SPLIT — FROZEN CRITERIA

Lane `deepseek_push/AGENTS_2026_12_14_CLOSURE/QW24_CENTRAL_SPLIT`, deepseek_push wave 2026-12-14.
Committed ALONE, before any script, cache file or number exists in this folder. Information only:
adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## Question

QW19-23's lead: a group's quiescent fraction predicts form B's velocity-dispersion residual
(QW21 Part A: +0.0655 dex per SD, z +28.4; QW23: aperture-robust from 250 to 1000 kpc). QW21's
red team named the known LCDM reading: at fixed stellar mass red CENTRAL galaxies sit in heavier
haloes (the colour split of the galaxy-halo connection). **Is the lead carried by the central
galaxy's quiescence, by the satellite population's quiescence, or by both?** (central only =
consistent with the known colour-halo reading; satellites too = a property of the group's
stellar population as a whole.)

## Method

Exactly QW21 Part A (finder-free tracers in 500 kpc +-1000 km/s, reclipped, gapper sigma
50-1500 km/s, truncated-Gaussian mock bias, regime cut G Map / rr^2 < 0.5 a0, jackknife SE by
pixel), with the quiescent-fraction feature replaced in turn by:

- **c_q** — quiescence flag (QUIESCENT) of the group's central tracer: the IS_SAT == False
  tracer of largest LOGMSTAR in the aperture; if a group has no IS_SAT == False tracer, the
  largest-LOGMSTAR tracer of any kind;
- **s_q** — WEIGHT-weighted quiescent fraction among the IS_SAT == True tracers of the aperture
  (groups with no satellite tracer excluded from this feature's regression only);
- **F4** — the full WEIGHT-weighted quiescent fraction (the K0 control; must reproduce QW21).

Each feature is z-scored over the kept groups and enters OLS on [log10 Map, (log10 Map)^2, N_ap,
log10 N_ap, feature] as QW21's XA; the reported coefficient is the feature's. Both footings.

## Gates

- **G-A (split).** Per footing, from the z of c_q (z_c) and of s_q (z_s):
  `CENTRAL-DRIVES` if z_c >= 5 and z_s < 2; `SATELLITES-DRIVE` if z_s >= 5 and z_c < 2;
  `BOTH` if z_c >= 5 and z_s >= 5; `NEITHER` if both < 2; else `MIXED`. Coefficient signs
  printed beside; a word with a negative sign is reported but flagged in the text.
- **K0 (control).** F4 = the QW21 full quiescent fraction reproduces QW21 Part A: +0.0655,
  SE 0.0023, z +28.42, 9,854 kept after the regime cut. If K0 fails, the run is VOID.
- **K1 (null).** 200 permutations of c_q among the kept groups: z >= 5 in 0/200 and z >= 3 in
  <= 10/200 -> PASS. (For s_q printed beside.)

## Word scale

Information only; a pointer in the QW19-23 second-argument lead. No gate word moves.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
