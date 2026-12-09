# HIP1: a decisive HI test for gas-rich ultra-diffuse galaxies (design note and pre-registration)

This archive holds everything behind the note:
- **plan/**: the plan script (`hip1_plan.py`; no network, reads committed files read-only) and its outputs: the frozen
  ranking of the 97 unresolved HUDs with the subset and reserves flagged (`targets_ranked_97.csv`) and every planning
  number (`plan_numbers.json`). Every facility number in it is nominal and must be confirmed in the official calculators.
- **freeze/**: the freeze statement committed with the plan, before any resolved HI data exist for these objects.
- **parent_list/**: the 105 HUDs behind gate G10c, with positions and the 8 already resolved.
- **FRZ1_closure_sheet/**: the record's gate table and the law as frozen.
- **HCR1_joint_corner/, SMR1_size_mass_radius/, RAW10_raw_hi/, deepseek_g10c/**: the lanes that set and test the HUD
  offset quoted in the note (joint corrections, radius conventions, raw rebuild, inclination and dispersion).
- **PRX1_preregistration/, decisions/**: the adopted registration of what decides G10c (D10c), its addendum and Carl's
  adoption decision.
- **FRD1_seal_only/**: the seal (hashes only) of the separate FRIDA rotation-curve prediction, cited as existing.
- **The kit**: `HIP1_sources.py` reads every number and word from these files at one git commit, `HIP1_build.py`
  builds the note and this archive reproducibly, and `HIP1_audit.py` checks facts, macros, typed numbers, commit
  hashes, the plan's reproducibility, build and hygiene.

Third-party catalogue tables (ALFALFA, ALFALFA-SDSS) are not redistributed.

AI-assisted research programme; not peer reviewed. kappa = 1/2 and the cold share 5.41 are FITTED. Footings (two a0
values) are never pooled. This note adopts nothing and changes no gate word.
