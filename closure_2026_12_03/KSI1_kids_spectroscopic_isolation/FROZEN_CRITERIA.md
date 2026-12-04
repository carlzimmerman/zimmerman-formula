# KSI1 FROZEN CRITERIA: does the KiDS 0.5-1.1 Mpc gap survive spectroscopic isolation?

Committed alone, before any script or number of this lane.

**The request.**
- The coordinating session asked for it on 2026-12-04, relaying the owner's typed words in its chat: "i need you to push
  my theory forward please". The relay is a teammate's request, not the owner's approval of anything here; this lane
  needs no approval (no download, no deposit).
- It follows the owner's standing rule of 11-13: red-team the data teams' assumptions behind every failing row.

**The assumption tested.**
- B21's photometric isolation is what makes the KiDS stack "isolated" beyond 0.3 Mpc. The record transcribes B21 as
  trusting it only to about 0.3 Mpc. CFG519 measured a leaked-satellite fraction of 0.223 for the W10 stack.
- G11a's frozen word (FAILS on both footings) is left as it is. This lane reports a new reading beside it.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED, nothing else. Cold dark energy is a
gravitating field component, never a particle. No new download: every input is on disk. Adopts nothing.

**Not blind.**
- I know G11a's grades: G1M +0.185 / +0.181 dex, 7.5 sigma.
- I know the earlier record hints that the 0.4-1.1 Mpc stack falls as isolation tightens (F2, SI3, P2, and B21's GAMA
  sample).
- KSY1 (the photometric isolation ladder, criteria origin 2905432260) is running in another session on the same staged
  sums. I have not read any KSY1 number, and I freeze this file before reading one. If KSY1's result lands before KSI1's
  run, it is read only after this file is on origin.

## 1. Inputs (all on disk, read-only)

- **Lenses:** `real_research/data/lensing_rar/lr_lenses.npz`, the 181,477 W10 lenses (B21's rule as the record
  implements it).
- **Spectroscopy:** the DESI DR1 value-added catalogue bgs-groups v1.0
  (`_external_data/desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits`, sha256 fa209a94... as its MANIFEST records).
  Columns used: RA, DEC, Z, Z_ASSIGNED_FLAG, IS_SAT, LOGMSTAR. A redshift is spectroscopic when Z_ASSIGNED_FLAG is 0 or
  -1, as GO2 reads it.
- **Shear sums:** KSY1's staged per-lens sums in B21's 15 physical R bins (`ksy1_perlens_R.npz`, with its patches).
  KSY1's staging checks K1-K3 must read PASS in `KSY1_kids_outer_systematics/ksy1_stage.json`, or this lane is NO
  VERDICT.
- **Models:** ISO1's `build()` (`ISO1_g11a_isolation_selection/iso1_g11a.py`, exec'd read-only as CRL1 and TAE1 do).
  Neighbour recounts come from ISO1's counting code (`iso1_nb.py`: `lensset`, `count`), run on each lens set below.

## 2. Lens sets (each a subset of the W10 lenses)

- **M (matched):** W10 lenses with a bgs-groups galaxy within 1.0 arcsec that has a spectroscopic redshift.
- **C (spectroscopic centrals):** M with IS_SAT false. This removes the satellites the group finder identifies.
- **I (spectroscopically isolated), PRIMARY:** C, and in addition no bgs-groups galaxy with a spectroscopic redshift has
  - LOGMSTAR >= LOGMSTAR_lens - 1,
  - a projected separation < 3 Mpc (physical, at the lens's spectroscopic z, flat Omega_m 0.3, h 0.7, as the record's
    estimator),
  - and |z_j - z_lens| c / (1 + z_lens) <= 1000 km/s.

  This is B21's isolation rule with spectroscopic redshifts in place of photometric ones. Both masses are bgs-groups'
  LOGMSTAR, so they come from one estimator.
- **S_sat (spectroscopic satellites):** M with IS_SAT true. Used only for the bite.

**Power floor:** if I holds fewer than 5,000 lenses, the word is NO POWER.

**Footprint:** the lenses of M lie wherever DESI DR1 BGS overlaps the KiDS lenses. Every comparison below is between
subsets of M, so footprint, brightness and redshift selection enter on both sides.

## 3. Readings (per footing; KRR1's grade and pass rule, CENTRAL corner, R6cX, no correlated term)

For each set S in {M, C, I}:
- **Data:** D_S = B21 x r_S, with r_S(b, R) = ESD_rec,S / ESD_rec,W10 from KSY1's staged sums (B21's mass bins; the
  same estimator on both sides).
- **Covariance:** C_S = C_B21 (x) s s^T, where s = sigma_jk(ESD_rec,S) / sigma_jk(ESD_rec,W10). The jackknife is
  leave-one-patch-out over the patches that hold at least one lens of S.
- **Model:** ISO1's `build()` with S's mask and S's own neighbour recount.

**The primary statistic** is Delta_I = log A_G1M(I) - log A_G1M(M). Its sigma comes from the same patch jackknife of the
data ratios, with the models held fixed. Delta_C is reported the same way.

**Words per footing:**

| word | when |
|---|---|
| NO POWER | fewer than 5,000 lenses in I, or 2 sigma_Delta >= 0.185 dex (the gap could not be seen) |
| SPECTROSCOPIC ISOLATION CLOSES THE 0.5-1.1 Mpc GAP | G1M PASSES on I (abs(A - 1) <= 2 sigma) and Delta_I < -2 sigma_Delta |
| LEAKAGE CARRIES PART OF THE GAP | Delta_I < -2 sigma_Delta and G1M FAILS on I |
| THE GAP SURVIVES SPECTROSCOPIC ISOLATION | Delta_I >= -2 sigma_Delta |

Reported beside the word:
- G11a's full grade on I and on M (every group, chi^2, p);
- the same for C;
- Delta for G3M;
- set sizes.

## 4. Twins and checks (each must pass, or every word is NO VERDICT)

1. **KA-match:** the 1.0 arcsec match by cKDTree on unit vectors must equal a second route (astropy `match_coordinates_sky`)
   lens by lens.
2. **KA-recount:** ISO1's counting code, called through this lane's wrapper on the full W10 set, must reproduce
   `iso1_nb_iso.npz` exactly, key by key.
3. **KA-W10:** the W10 set (r = 1, s = 1, ISO1's main model) must reproduce ISO1's CENTRAL chi^2 exactly
   (199.1117588282 / 195.8266541520).
4. **Null twin:** a random subset of M the size of I (numpy seed 20261204), graded with M's model, must have a Delta
   within 3 sigma of 0.
5. **Bite (data only):** the 0.5-1.1 Mpc signal of the spectroscopic satellites must exceed that of M, with
   ESD_rec,S_sat / ESD_rec,M over G1M (lens-weighted, four bins pooled) > 1 at >= 3 sigma (patch jackknife). This shows
   the re-measurement can see the environment the lane is about. If S_sat holds fewer than 1,000 lenses, the bite is NOT
   EVALUABLE and the word is NO VERDICT.

## 5. Conduct

- **Compute:** nice 17, at most two processes, BLAS threads 1.
- **Logs:** redacted of local paths before commit.
- **Read-only inputs:** KSY1, ISO1, KRR1 and B21's files.
- **Missing input:** if a needed input is gone, the lane stops and says so. No download.
- **Second look:** an independent Opus subagent reviews the scripts against this file before the result is written.
  Every departure goes in DEPARTURES.md.
- **Reporting:** the word goes to the coordinating session when it lands.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
