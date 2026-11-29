# KRR1 INVENTORY: what the record already says about the large-radius KiDS rows (written 2026-11-24, before any KRR1 number)

Scratch DATA lane. Nothing committed. Adopts nothing. kappa = 1/2 FITTED; not theory closed. Cold dark energy is a
gravitating field component, never a particle.

## 1. The failing rows being re-read

| row | what it compares | number |
|---|---|---|
| PD1 P2 (closure_2026_11_09/PD1_phantom_is_dust, A2) | rule-5 truncated phantom, basin share 10.82 M_b, z 0; 59 points of B21 Fig-9 (isolated, 4 mass bins, log M_b 9.4 / 10.45 / 10.7 / 10.9 from QX5's `lensing()`); statistic max \|log10(g_model / g_law)\| at R = sqrt(G M_b / g_bar), line 0.05 | FAIL 1.34 (canonical) / 1.39 (alt) |
| NDT1 N4 (closure_2026_11_22/NDT1_negative_dust_tail, section 5) | T0 (rule 5) with CLA2's supply S1 (incl. the post hoc 9.4 entries), z 0.3, k 2 / 3; same 59 points and statistic | FAIL 1.40-1.49 / 1.44-1.53; T1 (outer reference dust at rest, never graded) 0.66-0.70 |
| NDT1 H9 amounts | M_eff / law at 100 kpc and 300 kpc, KiDS cells 10.7 / 10.9 | 0.76-1.00 / 0.69-1.00 at 100 kpc; 0.260 / 0.237 at 300 kpc |
| NOGO1 H4 | "a re-reading of the large-radius lensing" | OPEN as a data-reading premise, FAIL as graded |
| DEC1 | every decoupling meets KiDS (PD1 P2 line) vs GW170817 | conformal branch KiDS FAIL (A1) |
| ONE1 (fable52_push) | counted-once halo with the FULL patch share 59.49 / 59.50 M_b on KiDS host-free lenses | PASSES at the 1.6 R_h veto (cannot tell it from the law with no end); misses at 1.0 R_h |

**Key observation (from reading the code, not a graded number).** PD1's and NDT1's KiDS statistic compares the model with
the a0 LAW at each point (`log10(G M / R^2 / glaw(g_bar))`), not with the measured g_obs. The KiDS data enter only through
the g_bar positions. The row therefore assumes (i) the law fits KiDS at 1-3 Mpc and (ii) B21's conversion g_obs = 4 G ESD
(exact only for a 1/R ESD, i.e. an isothermal profile; for a point mass it reads (4/pi) of the true g). KRR1 grades the
raw ESD instead.

## 2. Record's corrections (what each lane measured)

- **SLS1** (closure_2026_11_19): around 40,667 host-free KiDS-bright lenses the catalogue shows a DEFICIT of neighbour
  baryons vs background: -2.0e11 (early) / -2.5e11 (late) Msun per lens at W 230, mostly 0.6-3 Mpc. Linear law-halo
  bracket (a): neighbour / law +0.171 (early), +0.029 (late); summed-field bracket (b) ~0. Data file `sls1_nb.npz`:
  `ex230[480 groups, 90 projected radii RHO (2-3000 kpc), 55 neighbour log M_b bins ME]` = real minus background pairs;
  groups ((typ*15 + gM)*8 + gZ)*2 + gE, gM = floor((log M_b - 9.6)/0.1) clipped 0-14; `Ng` lenses per group.
- **NFS1**: the adopted equation (form A's static limit) gives the total-field bracket for neighbours, s_stack = -0.20.
- **SLS2**: hosted lenses follow the object rule (not robust). Host / lens M* tertile edges 2.51, 3.40; host distance /
  R_h tertile edges 0.54, 0.81.
- **SLS3 / SLS4**: about two thirds of photo-hosted lenses have no real host; under measured-redshift sorting hosted
  and host-free early levels are equal. c_F = P(spec-hosted | photo-free) = 0.005-0.024 (SLS3 N 8/15/30: 0.011 /
  0.013 / 0.020; S 0.005-0.009; SLS4 0.013-0.024).
- **EMR1**: LePhare MASS_MED + 0.15 sits 0.095 dex below GAMA's total-light masses (both types); a heavier IMF adds
  +0.10 to +0.24 dex in early types (literature bracket; +0.15 "middle"). Together these take the early level from
  1.77 to 1.36-1.43 (canonical) at the middle.
- **KO2**: NO VERDICT both types (one KA failed). **ONE1**: see table.

## 3. Data on disk (no download needed)

- `real_research/data/lensing_rar/brouwer2021_rar/` (B21, KiDS-1000 bright, isolated):
  - `Fig-3_Lensing-rotation-curves_Massbin-{1..4}.txt`: raw ESD_t vs R (15 radii, 0.035-2.60 Mpc), bias column;
    `..._Massbins_covmatrix.txt` 60x60 (divide by the bias column). Stellar-mass bin edges 8.5 / 10.3 / 10.6 / 10.8 / 11.0.
  - `Fig-9_RAR-KiDS-isolated_Massbin-{1..4}.txt`: the same lenses in g_bar bins (PD1's 59 points).
- `real_research/data/lensing_rar/lr_lenses.npz`: 181,477 KiDS-bright lenses (logM = LePhare MASS_MED + 0.15, checked on
  2,000; Mgal with the record's gas formula; typ; z). Per B21 bin: N 50,822 / 41,748 / 43,721 / 45,140; median log Mgal
  10.11 / 10.57 / 10.77 / 10.95 (QX5 uses 9.4 / 10.45 / 10.7 / 10.9); early fraction 0.12 / 0.46 / 0.65 / 0.76; median
  z 0.23 / 0.30 / 0.33 / 0.37.
- RRG1 `rrg1_budget.json` rows (x_k, s_k, x_ta per footing / z / k / log M_b); SRH1 `srh1_lens.py` prefix (halo(),
  m_nfw for NDT1's T1 reference dust); QX15 footing cosmologies (h 0.674, omega_b 0.02236, omega_d 0.1209).
- CLA2 supply S1 / S2 tables as transcribed in NDT1's `ndt1_numbers.py` (INVENTORY of NDT1).

## 4. Not on disk / not done

- B21's hot-gas reading (Fig-4 hotgas) is in g_bar space only; it is not used (no per-bin hot-gas mass).
- No KiDS-Legacy release on disk; KiDS-1000 only.
