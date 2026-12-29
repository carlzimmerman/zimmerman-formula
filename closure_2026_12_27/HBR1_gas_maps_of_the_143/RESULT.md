# HBR1: which of the 143 ultra-diffuse galaxies have resolved gas maps

2026-12-27. A search, not a test: no frozen rules, no word. Follows HBM5, whose main doubt is the tilt, taken there from the roundness of the stars. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. Lists and catalogue rows were read; no map was fetched.

## Answer
**Twelve of the 143 have been seen in a gas map. One is mapped well enough to read a tilt: UGC 8055.** Ten more are resolved but coarse, one is barely resolved. Six others lie in public survey cubes nobody has reported on.

| galaxy | sample | map | across the gas disc | state |
|---|---|---|---|---|
| **UGC 8055 (AGC 8055)** | C | GMRT, 19 to 40 arcsec (FIGGS, Begum et al. 2008); WALLABY, 30 arcsec, with a public rotation model of 7 rings | about 6 to 10 beams | **usable now** |
| AGC 219533, 229110, 238764, 248937, 248945, 334315, 748738, 749251, 749290 | A | VLA, 15 to 18 arcsec (Gault et al. 2021) | about 2 to 4 beams | cubes already read in RHC1 and TLT1: **too coarse to fix the tilt** |
| AGC 748816 | A | MeerKAT, MALS (arXiv 2611.35656) | a few beams | map published; no public cube when last looked for (2026-12-09, MLS1) |
| AGC 223246 | C | WALLABY J125311+032639 | hardly more than one beam | seen, no model |

Tried without success: AGC 198596 (VLA; Gault et al. could make no image).

**In public Apertif cubes, not checked for a detection:** AGC 113949 (9 nights, the best chance), 333357 and 234238 (near a beam's centre), 333410, 239040, 321442 (towards an edge). AGC 229110 lies in one too. About 2 GB a cube. At these declinations the beam is long, very roughly 15 by 30 arcsec, so they are not expected to fix a tilt alone.

None of the 143 is among FRIDA's twelve (arXiv 2611.14635).

## UGC 8055: the tilt decides it
After the fact, one galaxy (`ugc8055.py`). At the radius used in HBM1 to HBM5 (66 arcsec) the public model reads 63.9 km/s at a tilt of 39.0 +- 5.6 degrees. The law on ordinary matter asks for 60.2 (canonical) and 62.9 (alt).

| tilt | from | speed | D canonical | D alt |
|---|---|---|---|---|
| 39 | gas, WALLABY model (33 to 45) | 63.9 | +0.05 (+0.17 to -0.04) | +0.02 (+0.13 to -0.08) |
| 45 | gas, FIGGS shape | 56.9 | -0.05 | -0.09 |
| 67 to 80 | roundness of the stars, thickness 0.2 to 0.4 | 43.7 to 40.9 | -0.28 to -0.34 | -0.32 to -0.37 |

D = log10 of the pull read over the law's. **By its gas this galaxy sits on the law; by its stars it would miss by as much as the whole sample does.** Two gas maps from different telescopes agree on the lower tilt.

## Why this does not lift the miss
- It is one galaxy of 143, and not a typical one: bright, near (16.6 Mpc) and fast (line width 88 km/s).
- **The nine VLA galaxies say otherwise.** With tilts from their own gas RHC1 read a median of -0.79 / -0.83 over its nine good cubes, deeper than the sample, and its frozen word is NOT EVALUABLE. TLT1 found that at 2 to 3 beams the outer gas shape of a disc at 10 degrees can look like one at 40 to 50.
- HBM5's model already lets many gas discs ignore their stars' tilt. A misfit like this one is allowed for on average, not ignored.
- A lower tilt would help ordinary halos as much as the law.

**A correction to what HBM5's summary was taken to mean:** existing maps do not settle the tilt question. New and sharper ones are needed.

## Not looked at
- **The Apertif cube of AGC 113949 could not be fetched.** ASTRON's storage server did not answer in 288 tries over two days (27 to 29 December 2026); not a byte came. **No look was taken, so there is no word on this galaxy.** The rules (`LOOK_RULES_agc113949.md`) and the program (`look_agc113949.py`, tested on four made-up cubes) were fixed beforehand and are ready. The tries have stopped.
- **VLA raw archive: NRAO's servers answered 404 on every page on 2026-12-27.** Unpublished VLA observations of these galaxies would not show here.
- SIMBAD and NED were down as well, so the papers were not listed galaxy by galaxy. A map in a paper this search did not meet can have been missed.
- The archives of MeerKAT, GMRT and Westerbork's older years were not asked.
- ASKAP: fields of the full WALLABY survey come within 2 to 2.5 degrees of AGC 322019 (quality uncertain) and AGC 232008 (good); not checked whether they cover them. At 30 arcsec they would be about one to two beams across.

## Files
`ask_archives.py`, `.out` (WALLABY, ASKAP, Apertif by position); `ugc8055.py`, `.out`.
Sources: arXiv 2101.01753, 0802.3982, 2611.14635, 2611.35656, 2510.19466; CASDA; ASTRON's Virtual Observatory. In the record: `closure_2026_12_09/RHC1_resolved_hud_kinematics/`, `closure_2026_12_09/MLS1_mals_cube_agc748816/`, `closure_2026_12_10/TLT1_hud_tilt_audit/`.
