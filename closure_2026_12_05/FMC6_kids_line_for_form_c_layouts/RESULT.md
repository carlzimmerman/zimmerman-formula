# FMC6 result: KiDS lensing around host-free lenses admits rule 6's own structure and near copies of it: the law inside R_3, the cold reference from R_3 outward. It also admits the cold phase with the law switched off

**Lane word (frozen run `fmc6.py`, every check PASS):** KiDS ADMITS THESE FORM C LAYOUTS: "law to R_3 (Cp), cold out of
R_3 (piled)" and "law to R_3 (U), cold out of R_3 (piled)", on both footings.

**Under D2** (`fmc6_d2_smooth.py`): the frozen run's thin shells project with errors of up to 11 %, so the grid was rerun
with every step smoothed over 0.02 in ln x. Every check passes again. The rerun lists the same two layouts and adds
"law to R_3 (Cp), cold out of r_ta (piled)". That pass is degenerate (D5): A = 2.7 at only +0.8 sigma, because the model
is near zero at 0.5-1.1 Mpc. It means nothing. **The reading below uses the D2 rerun.**

**Record.**
- **Ask:** the owner wrote "swing them both bro we need closure" in this session's chat.
- **Criteria:** origin 095e11be33, committed alone first. Code committed before the run.
- **Departures:** D1-D6 in `DEPARTURES.md`.
- **Review:** an independent Opus review. Its main finding (D2) was confirmed and fixed by rerunning.
- **Files:**
  - `fmc6.py` -> `fmc6.out` / `.json` (log `run_fmc6.txt`, 2,044 s);
  - `fmc6_d2_smooth.py` -> `fmc6_d2_smooth.out` / `.json` (1,741 s);
  - `fmc6_info_cold_phase.py` -> `.out` / `.json` (D1);
  - `fmc6_shell_check.py` -> `.out` (D2).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Form B stays adopted. Form C adopts nothing. POST HOC.

## What KiDS admits (HF230, 40,667 host-free lenses, own errors; log A = data / model at CENTRAL; canonical / alt)

| layout | 0.5-1.1 Mpc | 1.3-2.7 Mpc | word |
|---|---|---|---|
| rule 6 (reference row, HFG1) | +0.034 / +0.031 | +0.030 / +0.029 | survives |
| **law to R_3 (U), cold reference from R_3 (piled)** | -0.049 / -0.056 | -0.029 / -0.034 | **survives** |
| **law to R_3 (Cp), cold reference from R_3 (piled)** | +0.018 / +0.018 | +0.025 / +0.025 | **survives** |
| law to R_3 (U), cold removed inside R_3 (bracket; rule 6 with t = 1) | +0.057 / +0.049 | +0.054 / +0.048 | survives |
| law everywhere, no cold field (isolated point mass, no external field) | +0.009 / -0.031 | **-0.147 (3.3 s) / -0.188** | fails at 1.3-2.7 Mpc (model above) |
| law to R_3, no cold field | +0.714 / +0.677 | +0.854 / +0.815 | fails both (model far below) |
| law to r_ta, cold kept out to r_ta (piled) | +0.004 / -0.038 | -0.271 / -0.301 | fails at 1.3-2.7 Mpc |
| law to r_ta (Cp), cold kept out to r_ta (piled) | -0.023 / -0.065 | -0.088 (1.8 s) / -0.126 (2.6 s) | survives on canonical only |
| any cold field kept out to 100 r_M | | | fails at least one group, or passes degenerately (D5) |

**Information, the cold phase (D1).** This is what FMC5 says the action produces: the cold field everywhere.

| layout | 0.08-0.13 | 0.28-0.45 | 0.5-1.1 | 1.3-2.7 Mpc | chi^2 / 48 | outer groups |
|---|---|---|---|---|---|---|
| **no law + cold reference everywhere** | -0.061 (1.7 s) | -0.046 | +0.018 | +0.026 | 91 / 91 | survive |
| law to R_3 + cold reference everywhere | -0.273 (10 s) | -0.145 (4 s) | -0.050 | -0.028 | 271 / 303 | survive (inner groups fail badly) |
| law everywhere + cold reference everywhere | -0.256 | -0.285 | -0.279 | -0.363 | 572 / 669 | fail |

The no-law row is identical on both footings, because a0 does not enter without the law. Rule 6's own chi^2 is
83.0 / 79.7 (HFG1).

## What it says

1. **KiDS asks for rule 6's structure.**
   - The data want the law's phantom confined to about R_3 and a cold reference of about X M_b laid out from R_3
     outward. Whether the phantom is compensated at R_3 makes little difference.
   - Rule 6 and its near-copies sit within about 1.4 sigma of each other. KiDS cannot separate them.
   - "Only" is fragile at the edges. The canonical "law to r_ta (Cp)" row survives at -1.8 sigma. The "law everywhere"
     row has no external field (D6).
2. **Lensing alone does not need the law.** The cold phase with the law off fits these data about as well as rule 6:
   chi^2 91 against 83 / 80, with the inner groups within 1.7 sigma.
   - What it cannot have is the law on inside a cold halo. That over-predicts 0.08-0.13 Mpc by 0.27 dex, about
     10 sigma.
   - So what separates the cold phase from rule 6 is galaxy dynamics (rotation curves, "galaxies hold none"), not
     lensing.
3. **What this means for form C.**
   - A derivation must deliver a galaxy whose cold component starts at about R_3.
   - The record's form C members cannot deliver that. FMC5 found that energy steps leave the cold field inside every
     galaxy. FMC2 and FMC4 found that the law does not switch on from a smooth universe. FMC3 found that compensation
     cuts the law inside 3 Mpc.
   - The data line is therefore known, and nothing on the record meets it except rule 6, by rule. See FCL1.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Form B stays adopted. Adopts nothing.
