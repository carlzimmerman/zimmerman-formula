# FTG1 FROZEN CRITERIA: which footing sits nearer the data, across the record, at kappa = 1/2

2026-12-03. Committed alone, before any script, tally or z value of this lane is computed.

**POST HOC and NOT BLIND.** Every input below is a committed result of another lane; its numbers were already printed
before this file was written, and the lead read some of them while building the inventory (section 2). In particular
the inventory step showed that the DR4CS1 shell's gamma-hat sits below the bare-law prediction on both footings; the
failing-row rescale of section 4.3 was written after that was seen. Its effect is printed both ways (section 4.3).
This lane compares the two footings. It never combines them into one number. Information only: it adopts nothing,
changes no registered label, gate word or scorecard word. kappa = 1/2 and 5.41 FITTED on both footings. Rule 6 and P9
stay ADOPTED. Comparisons are made with the framework's own predicted numbers only; no fitted dark-matter reference is
used as the yardstick.

## 0. The question

At kappa = 1/2, which footing sits nearer the data, over every independent measurement in the record where the two
footings predict different numbers? Equivalently, with kappa free, how far is 1/2 from the measured kappa on each
footing?

- canonical: rho = rho_Lambda, a0 = kappa c sqrt(G rho_Lambda) (record value 9.3603e-11 m/s^2, quoted 9.36e-11);
- alt: rho = rho_total (= rho_crit, flat), a0 = kappa c sqrt(G rho_crit) (record value 1.1312e-10, quoted 1.13e-10).

## 1. Inclusion rule (stated before any tally)

A row enters if all three hold:

- (a) a committed result file gives a datum with an error (or a per-footing z or chi2 of data against prediction);
- (b) both footings' predictions are given, or can be recomputed from the lane's own committed numbers without new data;
- (c) the two predictions differ.

Further rules:

- **R-out-1.** Rows whose predictions are identical on both footings are listed and left out.
- **R-out-2.** Rows whose lane's instrument failed its own known answer (NO POWER / NO VERDICT for that reason) are listed
  and left out.
- **R-out-3.** Rows whose statistic measures distance from a fitted reference (not from data) are listed and left out.
- **R-out-4.** Rows graded with a superseded form or stiffness (before P9, decision 2026-12-03d), where a P9 grading of the
  same data exists or where the stiffness enters the prediction, are variants, not primary rows.
- **R-var.** Rows on the same galaxies, stars or lenses as a primary row, or sub-samples of it, or alternative
  reductions of it, are variants: printed with their own z and Delta chi2 as information, never added to the tallies.
- **Blocks.** Rows sharing a systematic (the same sample, the same stellar or gas mass scale, the same pipeline, the
  same baryon scale or R0) form one block. Each block contributes one Delta chi2 and one sign to the tallies.

## 2. The inventory (fixed here; every number is copied by the script from the cited file, which it checks)

### Primary blocks

| block | row(s) | what | datum form |
|---|---|---|---|
| A, HI-rich galaxies (shared gas-mass scale, stellar zero point, Hubble-flow scale) | CFG493 combined (P1 SPARC gas points, P2 MeerKAT MIGHTEE-HI, P3 WALLABY DR2; GLS with shared terms) | direct a0 | log a0 = -10.1073 +- 0.0985 dex |
| B, Milky Way (shared baryon scale s, halo-free form B, R0) | DR4MJ1 J3 = DR4 rotation curve (39 bins) + vertical force (9 cells) + RR Lyrae halo slope, joint profile | chi2 of form B per footing | Delta_J3 (chi2_halo - chi2_formB) per footing at the four R0; the halo's chi2 has no a0 and is the same on both footings, so chi2_formB,can - chi2_formB,alt = Delta_alt - Delta_can. Block value: the mean over the four printed R0 |
| C, Gaia DR4 wide binaries (shared pipeline, sigma_sys ladder, companion contamination) | REL-WB 250 pc registered gamma-hat; DR4CS1 R-sample shell gamma-hat | gamma-hat per footing (the datum itself depends on the footing) against the bare law (Arm A) on each footing: the 250 pc law-first anchor (1.1614 / 1.1917) and the shell's H2 bare-law mock mean (DR4CS1 `cs1_predictions.json`, R sample) | 2-vector per footing, covariance diag(sigma_tot^2) plus a fully correlated sigma_sys(b) term between the two samples (rho = 1); rho = 0 printed as information |
| D, KiDS galaxy-galaxy lensing (B21 lenses, shared shear calibration and stellar masses) | G11a at P9 with rule 6's layout and the audit's fix (FBR1 A2, variant c, CENTRAL corner) | chi2 / 48 per footing | 319.0 canonical, 316.9 alt |

For block C, sigma for the 250 pc row is the registered sigma (0.0629 / 0.0572); for the shell row it is
sqrt(sigma_fit^2 + sigma_sys(b)^2 + sigma_noise^2 + (SD_H2 / 8)^2), recipe (b), as DR4CS1 builds its sigma_tot.

### Direct measurements of the acceleration scale (tally iii)

- CFG493 combined (block A): log a0 -10.1073 +- 0.0985; its shared-systematic floor 0.0385 dex is its systematic part,
  the rest (sqrt(0.0985^2 - 0.0385^2)) its statistical part.
- KDR4 (KAP1 folder): the DR4 Milky Way curve, kappa free, per footing. Central = kappa_best at B1_s1, converted to a0
  with that footing's record a0; statistical sigma = the half-width of B1_s1's 68 % interval in log (mean of the two
  sides); systematic sigma = half the log range of kappa_best between B1_s- and B1_s+ (the registered +-10.5 % census,
  read as 1 sigma). Independent of block A (different object, different systematic).
- The two are combined by inverse variance in log a0, per footing (each footing uses its own KDR4 scan; the CFG493 value
  is footing-free). z against each footing's record a0 at kappa = 1/2, and kappa_f = a0 / (record a0_f / 0.5) against 1/2.

### Variants (information only; never in a tally)

- Block A: CFG493 report-only routes (SPARC estimators A, B, C; SPARC Hubble-flow gas points; Desmond 2023; PAPER43
  pool; KiDS late-type z 0.20 and 0.40) and the external SPARC RAR 1.20e-10 (kappa 0.6414 +- 0.1283, OUT4's table). Each
  is printed as a replacement for CFG493 in tally iii.
- Block B: J4 (J3 + QAC1 quasar glide); the curve alone (DR4MJ1 C; KDR4 chi2 at kappa = 1/2: 7.90 / 7.07).
- Block C: DR4HIS2 M3 (DR4UG1 combined 20,527 pairs, empirical error) against the law-first anchor; DR4CS1 C1 against
  H2; block C with rho = 0.
- Block D: scorecard row 11 (XJ1 Ec3 early-type z +0.5674 / +1.0407; pre-P9, R-out-4).
- Cosmic-shear amplitude, scorecard row 25 (WLJ2 Ec3, pre-P9, R-out-4): T1 raw KiDS, T2 DES, T3 Legacy, distance in
  widths = REF value + Ec3 Delta per footing.

### Listed and left out

- L189Z1 (high-z BTFR zero point): no datum (a prediction only), and Delta is the same on both footings (R-out-1).
- AZT1 / scorecard row 26 (flat a0 at z 2.33): the ratio a0(z) / a0(0) is the same on both footings (R-out-1).
- REL-R (CFG816 R statistic): footing-free (R-out-1).
- MWB1 sealed rows: every row NOT DIAGNOSTIC (R-out-2).
- Scorecard rows 12, 13 (KiDS by type, host-free): NO POWER, known answers failed (R-out-2); FBR1's re-graded numbers are
  printed nowhere in the tallies.
- Scorecard rows 21, 22, 24 (forest at matter / flux level, matter-power redistribution): the statistic is a distance
  from the fitted reference (R-out-3).
- Rows 14-16, 19, 20 / G13a (clusters): above v*, they keep the reference layout; no per-footing datum +- error in the
  cited files (FBR1 carries the word only).
- Rows 30, 34 (MW outer masses, LMC reflex): per-footing medians of pulls or dex offsets without a datum error; not
  convertible to a z.
- ISO1, OSK1, CRL1, TAE1: models with added components on G11a's data, not the adopted form's prediction.
- Rows 35-37 (dwarfs, RGD1) and the remaining DR4 secondary lanes: not inventoried by this lane (stated as a limit).

## 3. Per row

Datum +- error, canonical prediction, alt prediction, z on each footing (z = (datum - prediction) / error), the source
file and the commit that last touched it (`git log -1 --format=%h -- <file>`). Each copied number is asserted against a
literal string in its source file; a missing string stops the script.

## 4. Tallies

1. **Sign tally** over the independent blocks A-D: a block is "canonical nearer" if its Delta chi2 < 0, "alt nearer" if
   > 0. The tally agrees with a footing if a strict majority of the four blocks is nearer that footing.
2. **Delta chi2 = chi2_canonical - chi2_alt**, summed over blocks A-D, shared systematics inside each block as stated.
3. **Failing-row rescale.** If a block's better footing has chi2 with p < 0.01 for its degrees of freedom (A 1, B 49,
   C 2, D 48), its Delta chi2 is divided by chi2_min / dof (the usual scale factor: a row that neither footing fits
   carries less weight on what separates them). The tally uses the rescaled values; the unscaled sum is printed beside
   it as information.
4. **Direct a0 subset** (section 2): combined log a0 per footing with statistical and systematic parts; z against
   9.36e-11 and 1.13e-10 (the SI values of section 7); kappa on each footing against 1/2.

## 5. Words

- **CANONICAL NEARER** only if Delta chi2 (rescaled) <= -9 AND the sign tally agrees AND the twins pass.
- **ALT NEARER** only if Delta chi2 (rescaled) >= +9 AND the sign tally agrees AND the twins pass.
- **LEVEL** otherwise.
- **NO WORD** if a twin misses its pass mark.

## 6. Twins and mutant (pass marks stated first)

Every block is reduced to the same form the tally uses:

- A: 1-D, as given.
- B: 1-D effective: D_B = (log a0_alt - log a0_can) / sigma_KDR4 (KDR4's total sigma, canonical scan), t from the observed
  Delta (Delta chi2 = 2 t D - D^2); orthogonal chi2 drawn from chi2(48).
- C: 2-D per footing, as in section 2; under the planted footing the planted footing's data are drawn from its
  prediction with its covariance; the other footing's data keep the observed between-footing offset of each row.
- D: 1-D effective: D_D = sqrt(sum over the five radius groups of (z_can,g - z_alt,g)^2), from the audit output's group
  z values; orthogonal chi2 drawn from chi2(47).

Twins:

- **T-alt:** 20 seeds, record generated at alt (each datum = alt prediction + noise at its stated error). Report how often
  the rule reads ALT NEARER, LEVEL, CANONICAL NEARER. **Pass mark: CANONICAL NEARER in 0 of 20** (under 1 in 20). The
  ALT NEARER rate is the lane's power and is reported as such.
- **T-can:** the same at canonical. **Pass mark: ALT NEARER in 0 of 20.**
- 2,000-seed rates are printed beside as information.
- **Mutant:** swap the two prediction columns (blocks given only as Delta chi2 are negated). **Pass mark: the word flips
  or the summed Delta chi2 changes sign.**

## 7. Second path: the two a0 values in SI

Recompute a0 = (1/2) c sqrt(G rho) from the record's constants (CFG493's script: c = 2.99792458e8, G = 6.67430e-11,
H0 = 67.4 km/s/Mpc, Omega_Lambda = 0.685, Mpc = 3.0856775814913673e22 m): rho_crit = 3 H0^2 / (8 pi G),
rho_Lambda = Omega_Lambda rho_crit. **Pass: 9.36e-11 and 1.13e-10 reproduce to the three digits quoted, and 9.3603e-11
and 1.1312e-10 to 1e-3 relative.** If not, report that first. The tallies use the SI values.

## 8. Forecast

The fractional precision on a0 that would put the further footing 3 sigma from a datum sitting on the nearer one:
sigma <= |log10(a0_alt / a0_can)| / 3 dex, expressed in percent; and which systematic limits it today (CFG493's
shared-systematic floor and its dominant term; KDR4's stellar-mass term).

## 9. Files

`ftg1.py` -> `ftg1.out` / `ftg1.json`; `ftg1.py --mutate` -> `ftg1_MUTATE.out`; `RESULT.md`; append-only `DEPARTURES.md`.
Run as `caffeinate -i nice -n 17 python3 -I -B ftg1.py`. No network.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
