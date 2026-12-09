# Closure and explanations (2026-12-09): the table, the anatomy of the five fails, and why

**Closure is every row carrying a final word, not every row passing.** The record is **10 PASSES /
5 FAILS / 2 NOT DECIDED**. The Lean certificate `FINAL_CLOSURE.lean` (79 theorems, zero `sorry`,
axioms clean, mutant 21 errors) certifies the tally and the arithmetic. There is no completion on
the record that passes all seventeen; the best reachable improvement is **G10c at the measured
R_HI → 11/4/2**, and that requires an observation, not another fit.

The five fails are not a random list. They are **the two fitted inputs of the theory plus one
measurement**:

| sector | rows | what it is | why it fails |
|---|---|---|---|
| **A. the screen** | G2 | the law's boost is multiplied by a tidal screen `S(T)` | the screen shape cannot simultaneously give the binary its 8-16 %, protect the Sun's quadrupole, and leave the 5-7 kAU DR4 bin alone |
| **B. the charge** | G0b, G11a, G13a | the cold sector's charge share and its profile | the charge is a boundary condition, not an action output; the cosmic 5.41 is too low at the cluster outskirts |
| **C. the measurement** | G10c | the 105 HUDs' outer radius | the record's `3 r_h` is 1.03 R_HI, not 3 R_HI; at the measured radius the anomaly dissolves |

That is the explanation: **the theory's two freedoms that let it fit the data — the screen shape and
the charge — are exactly the two things it cannot derive.** The successes (the RAR slope, the solar
system, the wide-binary boost) come from the interpolation and the fitted screen; the fails are the
two fitted inputs and one radius convention.

## A. G2 — the screen-shape tension

- The wide binary is **consistent with the full law + EFE**: `Delta = -0.013`, `S_need = 0.89`
  (0.46 at the 8 % end, 0.95 at 16 %). Form B's `L_* = 25` pc screen over-suppresses it to S = 0.
- The TSS1/TWR1 tidal template fits the binary, and Pal 4 stays on the law (S ~ 1). But the solar
  S-prime term requires a compact-support edge, and the edge over-suppresses **bin 3 (5-7 kAU)**.
  G1 <= Park needs `T* <= 8.1746e-26` (canonical) / `6.823e-26` (alt); the seven DR4 bins need the
  edge at `1.1763e-25` / `9.4295e-26`. The intervals are **disjoint by 1.439x / 1.412x**; at the
  bins' edge the S-prime alone is 1.3023/1.2765 x Park. The carrier sits at the estimator's 0.90
  floor at every T*; Pal 4's central cell stays NEWTON PREFERRED (+15.09/+17.08), its corner FORM B
  CONSISTENT (-0.92/-0.62). 0 of 14 (n,T*) cells are joint.
- **Why:** the screen's key is the tide `T`; the Sun's tide is 1.88e12 T*, the binary's is 4e-26,
  bin 3's is in between. A power-law screen smooth enough for bin 3 leaks the solar S-prime; a
  compact edge sharp enough for the Sun cuts bin 3. The screen has one shape and three demanded
  behaviours; no single T* satisfies them. **The law is not the problem; the screen is imposed.**
- **What would fix it:** a new screen shape (not the compact edge) with the same three behaviours,
  or a per-object DR4 wide-binary sample (D15, early 2027) that resolves bin 3 and the companion
  correction. The 8-16 % is imposed by the template, not derived; a derivation of the screen is
  the missing structure.

## B. G0b — the charge is free

- The one-object modulus action is exact: `J^mu = sigma^2 grad^mu theta`, `grad_mu J^mu = 0` is the
  theta equation, the third-caustic BC is null and impermeable, and the charge is frozen at the
  crossing. This solves the *delivery* problem (the 1-7 % sweep is gone).
- It does not solve the *value*: `V = mu^2 sigma^2/2` is exactly scale-invariant (`sigma -> lambda
  sigma`, `Q -> lambda^2 Q`), so **any positive charge share is a solution**; none is selected.
  5.41 is the mass ratio `Omega_d/Omega_b = 5.4070`; it needs `sigma0 = 3.13e16 eV = 3.13e38 mu`,
  and in quanta the share is 5.07e31. Any amplitude-fixing quartic is bounded by the CJ1 line to
  `beta s^2/mu^2 <= 1.333e-6`; an O(1) quartic gives `c_s^2 = 3/7`, 4.29e5x the line.
- **The topological/quantized routes are closed** by one theorem: `R = (n_q/n_b)(m_q/m_p)`.
  Quantization acts only on the number ratio, so every integer `q` has a mass reproducing 5.4070;
  topology is a functional of the phase, charge of the modulus, and `sigma -> lambda sigma` leaves
  the topology fixed while moving Q by `lambda^2` — no `Q = F(T)`. Winding spans 129.2-27,643
  (factor 214; the tightest cell puts mu 129x below CJ1; the most generous needs w = 1.98e49,
  E/M = 4.9e184); the discrete symmetry is vacuous; the horizon ratio needs `N_H = 1.38e110`; the
  boundary term scales `lambda^2`. The only CMB-clean route is a second scalar with a quantized
  charge at **5.0732 GeV**, which renames 5.41 FITTED to 5.0732 GeV FITTED and touches G7 — the
  ADM coincidence, not a derivation.
- **Why:** the charge is the one number the action cannot see; it is set by the cosmic baryon-to-dark
  ratio at the caustic, a boundary condition. This is the deepest fail and it is structural.
- **What would fix it:** a G7-clean 5.0732 GeV scalar (a new sector, with a fifth-force and
  dark-radiation budget), or a new charge-selection structure not in the topological class.

## B'. G11a and G13a — the cluster charge deficit

- The charge sector is not zero at cluster scales: `P1+2h` closes **54-78 %** of G11a's 0.5-1.1 Mpc
  deficit (63 % on the deciding canonical footing; `+0.052` at 2.49 sigma), and the best profile
  delivers **+11.3/+12.1 %** of G13a's needed +18.3 %. The remaining gap is the same in both rows.
- The data demand more charge than the cosmic 5.41 at 0.76-1 Mpc: bin 1 needs **3.782x the region's
  charge = 20.46 per region baryon**; `r_ta = 0.691 < 0.762`; a homogeneous raise gives
  `r_s -45.4 % = 1889 sigma` against the record's 100 theta*. A local (1-halo) share is not covered
  by G14, but it is **not form B** (q locked to the baryon current; a varying share is G0b's free
  charge), needs a compensated shell of **2.78x the region's baryons** (deficit R >= 2.70 Mpc), and
  the only committed profile that closes 0.5-1.1 (the point ceiling) puts G100 at **-118.9 sigma**.
- **Why:** the cosmic charge share is calibrated at recombination; the cluster outskirts need a
  local enhancement. The theory has no cluster-specific charge profile; the deficit is the same
  missing structure as G0b, seen at large radius.
- **What would fix it:** a cluster charge profile with a compensated underdensity (a prediction:
  2.78x the region's baryons inside 0.76 Mpc, compensated beyond 2.70 Mpc), or a re-analysis of the
  cluster data. The 17 % ZN1 "debt" is a bookkeeping artefact (the lane ran f-star = 0.20/r^-3; the
  record's f-star = 0.034/0.0615 with GC2's r^-2.777 gives 31.34/18.78 against DR6's 31.62/18.88,
  0.9 %); it is not a lever.

## C. G10c — the radius convention

- The record's `3 r_h` is **1.03 R_HI**, not `3 R_HI` (`median 3rh = 1.56 R50,HI`,
  `R50,HI/R_HI = 0.665`). At the measured/calibrated `k = 10.02 r_h` (16-84 6.7-13.9;
  Wang+2016/FRIDA measured median 0.869, n=12), the band-pass has **3,915 feasible (q1,q2,n) points,
  AUC 1.000**, and the best-loss fit leaves 105 **+0.015**, faint **-0.016**, gas-rich **+0.041**,
  all **+0.008**, rms **0.027 <= W3 (0.0344)**. The record's `3 r_h` reproduces the fail (0 feasible,
  best 105 -0.566). The MC pass is 0.338 per row (0.60-0.76 at fixed k=10; 0.757 with the assembly
  q error 0.161).
- **Why:** the 105's `W50` is measured at about one HI radius, not three; the record's convention
  placed the 105 in the wrong part of the self-gravity window. The anomaly is a measurement artefact.
- **What would fix it:** the measured `R_HI` to 0.57 dex and q to 0.17 dex. ALFALFA cannot resolve
  it (R_HI/beam 0.27); 8 rows are covered by VLA/WSRT; the other 97 need a 10-15" L-band survey.
  All targets are in `RHI_MEASURE/targets_105.csv`. This is the one live positive: **G10c → PASS,
  11/4/2**, once the survey lands.

## What a 17/0/0 completion would require

1. **A derived screen shape** that gives the wide binary its 8-16 %, keeps the Sun below Park, and
   leaves bin 3 inside its CI — replacing the fitted TSS1/TWR1 template and its compact edge (G2).
2. **A charge-selection structure** that fixes 5.41 without the CMB-excluded quartic, or a G7-clean
   5.0732 GeV scalar — replacing the fitted charge (G0b).
3. **A cluster charge profile** with the compensated 2.78x shell that survives the CMB — the same
   structure at large radius (G11a/G13a).
4. **The R_HI survey** for the 105 (G10c).

Items 1-3 are new theory — the two fitted inputs made derivable; item 4 is data. The record has no
completion that does 1-3; the current certificate covers the 10/5/2 state and the 11/4/2 G10c
conditional. **The honest closure is 10/5/2, with the fails explained by the theory's own anatomy:
one screen shape, one charge boundary condition, one radius convention.** The failures are not
scattered; they are the places where the theory was fitted rather than derived.

## 13. Correction after RAW10, VSG1 and BPL1 (same date): the one live positive is dead

Three further lanes landed. **The BPL1 result corrects this document's own G10c section; the
"11/4/2 via G10c" is withdrawn.**

- **BPL1: the RHI_MEASURE pass was a construction artefact.** SPARC is keyed at **0.92 R_HI**
  (median); the HUDs at **3 R_HI**. Keyed alike — L1 the same multiple of R_HI, L2 both at 3 R_HI,
  L3 both at 1 R_HI — **every reading has 0 feasible (q1,q2,n) points**, with the best HUD median
  **-0.49 to -0.61**. The K0 control reproduces the RHI_MEASURE's 0/3,915 at the mismatched key.
  The 3,915-point pass required comparing the 105 at 3.44 R_HI with SPARC at 0.92 R_HI; it is not
  like-for-like. **G10c stays FAILS/FAILS; there is no 11/4/2.**
- **RAW10: the raw HUD row stands.** Rebuilt from raw ALFALFA spectra and raw DR10 images (91 of
  105 survive the frozen quality rules): **-0.507 [-0.569,-0.379] canonical / -0.545 [-0.606,
  -0.416] alt** (record -0.647/-0.686). The lift is real and is almost all **DR10 axis ratios**
  (q median 0.685; f(q>0.7) = 0.495 against SDSS's 0.343, Hu+2023's 0.56 — deeper images find
  rounder HUDs). But **every frozen sweep end stays below -0.10; the best is -0.296/-0.333.** The
  symmetry gate is PIPELINE-BIASED (SPARC controls read 0.20 dex low; at SPARC's own distances the
  offset is 0.09; the HUD-SPARC differential is **-0.36 [-0.58,-0.23]**). AGC 114905 reaches only
  through the -1 sigma_q face-on end (q 0.85 +/- 0.15); the central tilt reads -0.794/-0.832; the
  raw VLA cubes are inaccessible without CASA/Gault. **The 105 anomaly is real in the raw data.**
- **VSG1: the G2R/G6 squeeze is not form-B-specific.** In the AeST/TeVeS/VSG grammar no member
  beats form B (AeST best 9/5/2/1, TeVeS 8/5/2/2). A separation-independent key passes G2R alone
  (canonical 3, alt 4 keys at k12; D4 k13-k15: 10/12 with G1 passing), but **G6 (Pal 4) fails at
  every G2R-passing key.** The screen-shape wall is structural.

**The corrected state is 10/5/2, with no live positive.** The G10c fail is not a radius convention;
the raw data stand at -0.507 and the radius pass was our own construction artefact. The five fails
are now: the screen shape (G2, confirmed in a second grammar), the free charge (G0b), the cluster
charge deficit (G11a/G13a), and the raw 105 anomaly (G10c). The closure explanation's taxonomy
holds; its G10c section is corrected. **Claude's audits are not sabotage — they caught a false
positive in our own RHI lane.** The raw VLA cube of AGC 114905 has now been imaged (RAW_CUBE; C-dominated, NRAO's pipeline
flagged nearly all the D-config target data); at the measured tilt i = 25 +/- 4 deg and V = 23.7 km/s
the offset is -0.837/-0.876, and the face-on escape would need V = 55-58 km/s (2.3-2.4x the measured
curve). Frozen word: CONFIRMS THE CENTRAL TILT. The next data are the 105's measured inclinations,
not another radius convention.
