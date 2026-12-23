# Hand-off for WFI20's second program: what it may use

Written before the first program's fit was run. Read `../FROZEN_CRITERIA.md` first. For definitions it leaves out, `closure_2026_12_22/WFI10_one_halo_for_all/FROZEN_CRITERIA.md` and its `AMENDMENT_A1.md` to `A3.md` may be read. **Not to be read:** any other file of this lane, any program or result of WFI10 and later WFI lanes, BRK1, or the project's notes.

## The sky's numbers (given, not to be measured again)

Classes by log star mass: 10.6 to 10.9, 10.9 to 11.2, 11.2 to 11.7. All are the sky over the untouched simulation (u = 0, all orphans kept).

| | values by class | own errors | further errors |
|---|---|---|---|
| light, KiDS (ratio) | 0.615 0.745 0.601 | 0.088 0.051 0.030 | 0.05 each, 0.04 common |
| ln pull, DESI (main) | 0.137 0.011 -0.276 | 0.034 0.027 0.031 | 0.06 common |
| ln companions, DESI (main) | 0.049 -0.062 -0.396 | 0.021 0.013 0.019 | 0.05 each, 0.10 common |
| ln pull, fresh sky | -0.066 0.013 -0.140 | 0.069 0.056 0.050 | 0.06 common |
| ln companions, fresh sky | 0.057 -0.065 -0.403 | 0.055 0.029 0.026 | 0.05 each, 0.10 common |

Pull = speed squared. Three groups of three, independent of each other. A common error adds its square to every element of the 3 by 3 covariance.

## The simulation

`_external_data/universemachine_dr1_bolshoip/sfr_catalog_0.842842.bin`, one record per halo, little endian: id i8, descid i8, upid i8, flags i4, updist f4, pos 6 x f4 (comoving Mpc/h, then km/s), vmp, lvmp, mp, m, v, r (f4 each; m and mp in Msun/h, r in comoving kpc/h, v = top circular speed), rank1, rank2, ra, rarank, A_UV, sm, icl, sfr, obs_sm, obs_sfr, obs_uv, empty (f4 each). Box 250 Mpc/h, h 0.678, matter 0.307, scale factor 0.842842. upid -1: central, else the id of its host. Records with flags & 16 are to be skipped; flags & 8 marks an orphan. obs_sm: star mass as observed.

Star masses go on the sky's scale by equal number per volume: `_external_data/wfi4/density.npz` (t = log star mass, n = galaxies per Mpc^3 above t, H0 70). For lengths use H0 70 throughout (box side 250/0.70 Mpc comoving).

## Selection

- Seen along each of the three axes; speed difference includes the Hubble flow.
- **Lone host:** no galaxy with log star mass above the host's less 0.15 within 1 Mpc on the sky (physical) and 1500 km/s.
- **Companions:** above the shell's limit and at least 0.15 dex below the host; within 1500 km/s; net of a ring at 700 to 1000 kpc scaled by area. Numbers: 30 to 500 kpc. Speeds: 30 to 300 kpc, width of the peak in speed difference above a flat floor.
- Limits (log star mass): DESI shells 9.5, 10.0, 10.3; fresh shells 9.8, 10.3, 10.5. Per class the mean over the three shells; weights by the pairs' own noise will do.
- Survey losses (one galaxy in five or ten without a redshift, close pairs) may be left out: only changes against u = 0 are needed.
- **Light:** excess surface density at 60 to 300 kpc round the lone hosts: own halo (its catalogue mass, radius, concentration from v), other halos on the line of sight within 20 comoving Mpc/h, the host's stars as a point. Weights of the rings 60-75-95-120-150-190-240-300 kpc: 0.055 0.08 0.10 0.13 0.17 0.21 0.25. Counting particles is not possible (no particles); halo profiles are.

## To hand in

`RESULT_BLIND.md` (one page), programs and outputs in this folder. Table by class and raise: D, light, pull, companions (q = 0, 0.5, 1), ways A and C; the joint fit with its word on DESI and on the fresh sky, for both ways; halo mass light alone asks for, and the sky's companions over the forecast there. Known answers first: u = 0 gives 1; a planted D = -0.20, q = 0.5 comes back. Large files to `_external_data/wfi20_blind/`. No commits, no home paths or personal names in files.
