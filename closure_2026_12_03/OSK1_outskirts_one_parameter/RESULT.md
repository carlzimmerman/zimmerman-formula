# OSK1 result: ONE NUMBER CANNOT FIT KIDS (canonical / alt)

The test, run on the owner's "Yes, run it": put one multiplier m on the cold dark energy outside the third caustic,
fit it on the KiDS galaxy lensing only, then carry it to the cluster outskirts and to the cosmic-shear amplitude.

- **Criteria:** `FROZEN_CRITERIA.md`, 518643e0df, committed alone before any script.
- **Departures:** D1-D6 in `DEPARTURES.md`. All six are implementation or data-availability items, and none changes a
  word, threshold or statistic.
- **POST HOC.** Both failures were read before the design.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating
field component, never a particle. Adopts nothing, and recommends nothing for adoption.

## The words

| | canonical | alt |
|---|---|---|
| Step 1, G11a fit | **FIT INADEQUATE**: m-hat 1.454 (1 sigma 1.399-1.509), chi^2 131.2 / 48, p 7e-10 | **FIT INADEQUATE**: m-hat 1.435 (1.379-1.491), chi^2 135.2 / 48, p 2e-10 |
| Step 2, G13a with m-hat (information) | TB: **NOT REPAIRED**; TA: NOT REPAIRED (clusters untouched) | TB: **NOT REPAIRED**; TA: NOT REPAIRED |
| Step 3, S8 (information) | T1 **NOT COMPUTED** (D6); **MASS BUDGET EXCEEDED** (+18.1 % TA, +31.0 % TB) | T1 NOT COMPUTED; MASS BUDGET EXCEEDED (+19.5 % / +28.7 %) |
| **Lane word** | **ONE NUMBER CANNOT FIT KIDS** | **ONE NUMBER CANNOT FIT KIDS** |

## Step 1: KiDS galaxy lensing

**Setup.** The fit uses ISO1's harness: isolated lenses, rule 6's layout, neighbours counted once. m = 1 reproduces
ISO1's chi^2 exactly (199.1117588282 / 195.8266541520). Full-range golden-section agrees with the bracketed fit to
4e-5 in m (D1). TA and TB give the same fit, because every KiDS node is settled.

**Group log A = log10(data / model) at m-hat** (sigma in brackets; * = outside 2 sigma):

| footing | 0.08-0.13 Mpc | 0.15-0.25 | 0.28-0.45 | 0.5-1.1 | 1.3-2.7 |
|---|---|---|---|---|---|
| canonical, m = 1 (ISO1) | +0.036 | +0.028 | +0.053* | +0.185* | +0.273* |
| canonical, m-hat 1.454 | +0.038 (+1.4) | -0.052* (-2.3) | -0.062* (-2.7) | +0.051* (+2.4) | +0.131* (+3.6) |
| alt, m-hat 1.435 | +0.000 (+0.0) | -0.064* (-2.8) | -0.063* (-2.8) | +0.055* (+2.6) | +0.137* (+3.7) |

**What it shows: the shape is wrong.**
- Raising the cold mass beyond R_3 enough to help the 0.5-3 Mpc groups overshoots the data at 0.15-0.45 Mpc, by
  0.05-0.06 dex.
- The 1.3-2.7 Mpc group is still 0.13-0.14 dex short.
- The data need mass that rises further out than the reference shape beyond R_3 puts it.

## Step 2: outer cluster shear, carried blind with m-hat (TB, R_3 = 0.0728 r_ta)

ZN4's grader, run with RTG13's base gas, both f* and both h cells. KA3 at m = 1 reproduces ZN4's committed cells to 0
(after D4). The bite moves pred by 45.6 % at m = 2. The linear second route agrees to 2e-4.

| footing | m | f* 0.034: Z h 0.672 / 0.686 | f* 0.0615: Z h 0.672 / 0.686 | word |
|---|---|---|---|---|
| canonical | 1 (ZN4) | +4.41 / +4.07 | +4.13 / +3.81 | NOT REPAIRED |
| canonical | m-hat 1.454 | +2.59 / +2.34 | +2.26 / +2.02 | NOT REPAIRED |
| canonical | 1 sigma high 1.509 | +2.37 / +2.13 | +2.03 / +1.81 | NOT REPAIRED |
| alt | m-hat 1.435 | +2.67 / +2.41 | +2.34 / +2.10 | NOT REPAIRED |
| alt | 1 sigma high 1.491 | +2.45 / +2.20 | +2.11 / +1.88 | NOT REPAIRED |

The same number moves the cluster miss three quarters to nine tenths of the way to the line, but not across it: the h 0.672 cell stays
above Z = 2 at both f*. Under TA, rule 6 leaves clusters alone, so they do not move at all.

## Step 3: S8 with the same number

**Step 3a passed** (`osk1_hm.out`). KA4: Ec3 at m = 1 reproduces WLJ2's stored ratios to 0 (TA) and 3e-8 (TB path).
The bite moves R_tot at k = 1 by 74-98 % at m = 2.

R_tot (form B over the reference power) at m-hat:

| case | k 0.1 | 0.3 | 1 | 3 | 10 h/Mpc | I(k_min) vs m = 1 |
|---|---|---|---|---|---|---|
| canonical, m = 1 (Ec3) | 1.000 | 1.001 | 1.010 | 1.047 | 0.976 | - |
| canonical, m-hat, TA | 1.392 | 1.375 | 1.310 | 1.231 | 1.027 | **+18.1 %** |
| canonical, m-hat, TB | 1.835 | 2.146 | 1.851 | 1.377 | 0.995 | **+31.0 %** |
| alt, m-hat, TA | 1.436 | 1.458 | 1.413 | 1.304 | 1.040 | **+19.5 %** |
| alt, m-hat, TB | 1.767 | 2.057 | 1.788 | 1.385 | 1.021 | **+28.7 %** |

- **MASS BUDGET EXCEEDED on both footings and both transfers.** m-hat puts 18-31 % more cold mass inside halos'
  turnaround than the background holds at 5.41 times the baryons. The extra mass is not available.
- **T1 is NOT COMPUTED (D6).** The KiDS-1000 and DES data vectors and CFG596's S0 run that WLJ2's P4 scan needs are no
  longer on disk.
- **Direction, information only.**
  - The power rises 23-41 % (TA) at every k up to 3 h/Mpc.
  - Raw KiDS already wants sigma8 0.736 against form B's pinned 0.827, a gap of 5.4 widths (CO2, WLJ2).
  - A rise of this size would widen that gap by several widths.
  - That is a reading, not the frozen statistic.

## What this tells the owner

1. **The KiDS shortfall beyond 0.5 Mpc is not "too little cold mass in each halo's outskirts".** Scaling the
   outskirts up overshoots at 0.15-0.45 Mpc before it closes the gap at 1.3-2.7 Mpc. It also needs 18-31 % more cold
   mass in halos than exists. Whatever supplies the 1-3 Mpc signal has a different shape: it rises further out. That
   points to correlated mass around isolated lenses (the neighbour and two-halo terms) more than to the lens's own
   halo.
2. **Clusters and galaxies move together but by different amounts.** The galaxy fit's m moves clusters only part of
   the way. One number does not carry between them.
3. **S8 goes the wrong way.** Every version of "more cold mass in halos" raises the power where KiDS already wants
   less. This is the tension named before the test, now computed in the halo model.

**No recommendation to adopt anything follows.**

## Files

- **Step 1:** `osk1_fit.py` and its run logs; `osk1_fit_full.py` (D1); `osk1_fit_merge.py`; outputs
  `osk1_fit*.json` / `.out`.
- **Step 2:** `osk1_zn_wrap.py` and `osk1_clusters.py`, with outputs `osk1_clusters.*` and `cache_clusters/`.
- **Step 3:** `osk1_hm.py` with outputs `osk1_hm.*`; `osk1_shear.py` (did not run: D5, D6), log `run_shear.txt`.
- **Review:** an independent review of the patches (an Opus subagent) found D1-D3 before any m != 1 cluster or power
  number existed.
- **Compute:** nice 17, at most two processes. Step 1 took about 59 min per footing.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
