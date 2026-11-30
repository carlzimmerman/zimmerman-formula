# Neon's smooth roll-off analysis (received 2026-11-30 about 03:16Z, pasted by the owner)

Received while lane ROF1 (the smooth rule-6 roll-off) was running. At 03:16:46Z ROF1 had not yet created its folder or
frozen its keys. Neon's numbers were NOT sent to ROF1. Anything here that ROF1 did not freeze on its own is POST HOC for
ROF1.

Neon's claims, in brief (point masses, Neon's own benchmark systems; not RGK1's stack readout):
- A universal g_N roll-off fails: a SPARC LSB dwarf at 10 kpc has a lower g_N than a KiDS early-type galaxy at 300 kpc.
  It drops the dwarf to 0.42 and the Milky Way at 82 kpc to 0.87.
- Three survivors, each tuned to hit 0.490 at a 1.2e11 Msun early type at 300 kpc:
  - A, a tidal / Kretschmann gate keyed on T = (GM/r^3)/H_L^2 = (r_ta/r)^3. Gating the field directly gives
    T_c = 6.56, but needs a negative-density shell. Gating the phantom density gives T_c = 63.8, which puts the roll-off
    at r_c = 1.10 R_3; SPARC dwarf 0.973, Milky Way at 82 kpc 0.978, an isolated late type at 300 kpc 0.31.
  - B, a fixed nonlocal length, lambda_c = 287 kpc with an n = 3 roll-off. This is a new scale.
  - C, the environmental external-field effect: e_ext = 0.095 for early types in groups, 0.005 for isolated galaxies.
    An isolated late type at 300 kpc stays at 0.988. The prediction is that isolated field ellipticals rebound toward
    1.0.
- Literature cited, PROVISIONAL until read: Brouwer et al. 2021 (a KiDS red/blue lensing offset); Mistele et al. 2024
  (the offset largely vanishes under a strict isolation cut).

Lead-session cautions (not a lane result):
- RGK1's 0.487 +- 0.071 is an outer-to-inner RATIO of stacked profiles, not g_eff/g_law at one radius. Neon's tuning
  targets the wrong readout; ROF1 uses RGK1's own code path.
- Key A on (r_ta/r)^3 is the same variable as r/R_3, because R_3/r_ta is a fixed 0.228. So it is ROF1's key K1.
- Key C must use the record's actual-field external-field convention (owner, 2026-11-12) and the record's own KiDS
  isolation and environment data. It also changes the law, not the cold component's layout, which rule 6 governs.
- Neon's "interactive simulator below" does not exist on our side.

## Follow-up from Neon, about 03:20Z

Neon accepts all three cautions: the wrong readout, Kretschmann being the same as r/R_3, and the external-field effect
not replacing rule 6 one for one. It now gives the Mistele citation as ApJL 969, L3 (2024), arXiv:2406.09685, building on
JCAP 04 (2024) 020: under a strict isolation cut (8-42 % of late types and 9-22 % of early types kept), the deprojected
KiDS DR4 circular velocity curves are roughly flat for BOTH isolated late types and isolated early types. This is still
PROVISIONAL: Neon's reading, not checked against the paper here.

If it holds, it bears on two things. Whether RGK1's early-type stacks, whose isolation cut should be checked in RGK1's
files, are environment-contaminated. And whether a universal r/R_3 roll-off can stand.
