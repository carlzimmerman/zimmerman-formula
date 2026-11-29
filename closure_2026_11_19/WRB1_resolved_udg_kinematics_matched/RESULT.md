# WRB1 RESULT (2026-11-19): resolved HI kinematics, UDG-like vs matched normal dwarfs: NO VERDICT (POWER)

TEST lane, not blind. Criteria frozen in FROZEN_CRITERIA.md (sha256 in CRITERIA_SHA256.txt, 14:04 EST) before any
residual; AMENDMENT_A1.md (post hoc: DR10 Tractor photometry where SGA has none; SPARC 3.6 um threshold) and
AMENDMENT_A2.md (post hoc: duplicate-model bug fix; size-at-mass set reported). Frozen and A1 runs kept
(wrb1_frozen_run.out, wrb1_A1_run.out). Adopts nothing; no scorecard change. kappa = 1/2 FITTED; not theory closed.
Cold dark energy is a gravitating field component, never a particle. Footings never pooled.
Run: `python3 wrb1.py` (8 s, < 1 GB), `--mutate`; inputs refetched by `fetch_ls10.py` + CASDA TAP + SGA-2020.

## Answer

**The public resolved-kinematics samples cannot answer the question: they hold almost no UDG-like galaxies.**
WALLABY PDR2 (236 unique 3D kinematic models, kinematic inclinations): 153 have optical counterparts (70 SGA, 83 DR10
Tractor); after the quality cuts (qflag 0, i 30-85 deg, >= 3 points) 66 galaxies remain. Their median mu_g,0 is 21.5;
**one** meets R_e >= 1.5 kpc and mu_g,0 >= 24 (WALLABY J124111-013526, a giant LSB disc, log M_b 10.6, R_e 16 kpc).
SPARC (own HI inclinations): **two** (UGC 5918, UGC 11820). The power floor (8 matched) is missed by both sets.

## What the few diffuse resolved systems show (descriptive, no word)

| object / set | form B D (dex g, can.) | matched controls | difference |
|---|---|---|---|
| WALLABY J124111-013526 (mu0 26.0, i 67 +- 4.5) | -0.34 | 1 galaxy matched | -0.22 (i -+ e: -0.10 to -0.37) |
| SPARC UGC 5918, UGC 11820 (i 46, 45) | -0.06, -0.09 | 78 controls | -0.07 [-0.22, +0.01] |
| WALLABY size-at-mass bracket (15; 8 matched) | median -0.16 | | -0.20 [-0.36, +0.13], NO VERDICT |
| HUD wall for scale (UDP1 / CDT1) | -0.64 | SPARC matched +0.005 | -0.64 |

The size-at-mass set is mostly giant discs (log M_b 10.5-11.4, R_e 13-22 kpc, Tractor sizes) not UDGs; its dwarf-mass
members (log M_b < 9.5) are J130618-173039 -0.45, J123955-000822 +0.03, J131206+052832 -0.07. None of the resolved
diffuse systems on public catalogues reproduces the -0.64 HUD gap, but n is too small to say it is absent.
Twins: constant-a0 MOND moves with form B to 0.01 dex everywhere (Delta identical); Newton is high for all (+0.2 to +0.7).

## Residual vs kinematic inclination

UDG-like set (mu0 definition): n = 1, not computable. Size-at-mass UDG-like set: Spearman rho +0.18 (p 0.53, n 15),
Theil +0.004 dex/deg. WALLABY controls: rho +0.09 (p 0.49, n 65). No inclination trend in resolved kinematic data;
the HIW1 route (24 deg population inclination) is not tested here because there are no resolved HUD-like systems.

## Checks

KA1 thin-disc ring solver vs Freeman exponential disc 1.2e-3; KA2 mutation (nu = 1) form B = Newton to 2e-16;
KA3 Set B per-row D equals UDP1's table to 5e-5 dex. Gas profile mass / 1.33 M_HI median 0.98.

## What would decide it

Resolved HI of HUD-like systems themselves: FRIDA II curves (FRD1 sealed), WALLABY full-survey kinematic models with
deep optical (the pilot fields' HI-rich galaxies are too high-SB), MeerKAT/MHONGOOSE LSB dwarfs, or VLA follow-up of the
CDT1-matched HUDs. The six Mancera Pina+2019/2020 HUDs + AGC 242019 (HIW1 resolved file, -0.37 to -1.17, moment-0
inclinations) remain the only resolved HUD numbers and have no matched resolved controls with the same mass model.

kappa = 1/2 FITTED; not theory closed. Adopts nothing.
