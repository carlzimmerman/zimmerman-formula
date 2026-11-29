# SNK1 frozen criteria: a crossing-triggered energy sink for the dwarf deficit (2026-11-23)

Frozen before any production run and before any D value of this lane. Never edited after hashing (FROZEN_SHA256.txt);
changes go in AMENDMENTS.md, written before graded numbers and disclosed (marked POST HOC if written after). Scratch TEST
lane, untracked (commit freeze until Gaia DR4): nothing added, committed, pushed or downloaded; no existing file edited
(CLA4's cla4_nbody.py, cla4_kernel.py and cla4_setup.json are copied into this folder; only the copy snk1_nbody.py
changes). Other lanes' run files and json are read only. Cold dark energy is a gravitating field component, never a
particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. The lead's addition of 2026-11-23
(energy comparison with ACT2 / DRQ1, and an interpolating eps) arrived before this freeze and is written in (sections 4, 2).

**Disclosure (not blind).** Read in full: DRQ1 (RESULT, criteria, spec / words outputs and json), CLA4 (RESULT,
criteria, all scripts), CLA3 / CLA2 draws, DEX1 RESULT and dex1_numbers.py / json, ACT2 RESULT section 1, PAY1 lines on
M_b v_f^2. Known: DRQ1's spec values (D_ext 0.47-0.55 at 9.0, 0.52-0.72 at 9.4 per cell and footing; 10.45 at 1.05-1.18
before any sink); CLA4's R2 D per seed. Pre-freeze checks that produce no D value: `snk1_prescreen.py` (CLA3's linear
pre-screen of the 10.45 draw, CPU only; its known answer reproduces CLA3's pass / fail for 9.0 draws 0, 1, 3, 6; the
first passing 10.45 draw is s = 0). Nothing was run on the GPU before the freeze (ESW1 part B was running).
**Hand expectation (before any number).** A sink at the 2nd pericentre shrinks the orbits of charge already crossed;
the needed gain at 9.0 is 1.45-1.7, at 9.4 1.1-1.5. Guess: SINK SHORT at 9.0 on alt and probably canonical (55 %), SINK
DELIVERS DWARFS (15 %), DELIVERS BUT OVERSUPPLIES GIANTS (15 %), NOT RESOLVED (15 %). Removed energy guess of order
eps x (crossed charge ~ 30 M_b) x v^2 / 2 ~ 4-8 M_b v_f^2 at eps 0.5.

## 1. The sink (snk1_nbody.py = CLA4's cla4_nbody.py plus three changes)

- **Crossing count:** CLA4's counter, unchanged. A particle's n_peri rises by one when, after its radius about the
  tracked centre went through a minimum r_min (descending then ascending past max(1.05 r_min, r_min + eps)), r_min was
  inside r200m. "Reaches k" = n_peri first becomes >= k.
- **Sink:** at that step (after the closing half-kick, velocities synchronised) the particle's velocity relative to the
  centre velocity v_c is scaled by sqrt(1 - eps): v <- v - (1 - sqrt(1 - eps)) (v - v_c). This is a bitwise identity at
  eps = 0. Once per particle (flag `sunk`). Positions are untouched.
- **v_c:** the mean velocity of the particles in the final shrinking sphere of CLA4's centre finder (>= 200 particles),
  recomputed with the centre (every 5 steps).
- **Bookkeeping:** removed energy per event dE_i = eps x 0.5 m |v - v_c|^2 (before the scaling); per-particle array dEp,
  the running total Esink (stored at z 0.3 and z 0), and a per-step event log (t, n, dE, relative check error).
- Everything else is CLA4's: exact fused MLX kernel, frequency map "fix", modes 58, IC recipe, baryon point, centre, KDK
  step rule, z_i 50, outputs z 0.3 and 0.

## 2. Runs (rung R2 = N_g 58, eps_c / 2.25, modes 58, map fix; E3 = N_g 66, eps_c / 3.375, modes 58, fix)

Masses and draws: 9.4 (input 9.224) seeds 0, 8, 19 (CLA4's); 9.0 (input 8.824) CLA3's in-window draws 1, 3, 6;
10.45 (input 10.274 = 10.45 - 0.176, CLA3's offset rule) draw 0 (first draw passing CLA3's pre-screen, snk1_prescreen.json).
Controls (no sink): 9.4 = CLA4's R2 and E3 files (read only; KA0 checks the copy reproduces them); 9.0 and 10.45 =
this lane's R2 runs without sink arguments.
Order (one GPU job at a time, nice -n 19, under `caffeinate -i`, resumable, started only after ESW1 part B has ended):
1. KA0: 9.4 s0 R2, eps = 0 (sink path executed).
2. 9.4 s0, 8, 19 R2 at eps 0.5, then at eps 0.25.
3. 9.0 s1, 3, 6: R2 control, eps 0.5, eps 0.25.
4. 10.45 s0: R2 control, eps 0.5, eps 0.25.
5. Resolution check: 9.4 s0 E3 at eps 0.5.
6. MUTATE runs: MU-S (eps = -0.25 at k = 2) and MU-D (eps = 0.5 at k = 1) at 9.4 s0 and 9.0 s1, R2.
7. **eps_mid** (the lead's interpolating eps): chosen by `snk1_emid.py` from the 9.4 eps 0.25 / 0.5 energy bookkeeping
   only (Esink and the run's own M_b; no D is computed or read), so that the removed energy at 9.4 at z 0, in M_b v_f^2
   averaged over the three seeds and the two footings, equals the middle of ACT2's W_sw range, (3.3 + 10.2) / 2 = 6.75.
   Piecewise-linear in eps through (0, 0), (0.25, E_0.25), (0.5, E_0.5), extrapolated along the last segment above 0.5;
   clamped to [0.02, 0.9]; rounded to 3 decimals. Runs: 9.4 s0, 8, 19; 9.0 s1, 3, 6; 10.45 s0 (R2).
8. If budget remains: E3 9.4 s0 at eps 0.25, then at eps_mid.
Budget: no job starts once the summed wall of this lane's jobs exceeds 7,800 s (lead: about 2 h of GPU). Extra eps
(stages 7-8) drop before 9.0 or 10.45. Never a 1024^3 run. runs/ < 1 GB.

## 3. Measured quantities

Per run at its own mass and each output z (CLA4's analyse, copied): D_k = 59.49 F(<R_k) / X(x_k), F = C(<R_k) / C(<r_ta)
(particles only), R_k and demand from RRG1's rows; f_k as CLA4; reported D(R_k / 2) = 59.49 F(<R_k / 2) / X(x_k / 2)
using the law's X at half the radius (RRG1 rows' demand scales are not re-derived: X(x) from the row's X(x_k) via the law
X^2 + X = x^2); log M_b; Esink(z) in M_b v_f^2 with v_f^4 = G M_b a0 per footing (run's own M_b at that z).
- **Gain** per seed and cell (footing, z, k): G_s = D(sink run) / D(control, same seed, same rung). G(mass) = geometric mean
  over that mass's seeds; seed scatter reported.
- **Resolution factor of the gain** rho(eps; z, k, footing) = G(E3) / G(R2) at 9.4 s0 (E3 control = CLA4's E3 s0 file).
  Measured at eps 0.5 (and 0.25, eps_mid if run). For an eps without its own E3, log rho is interpolated linearly in eps
  through (0, 0) and the measured eps values (extrapolated along the last segment); disclosed per row.
- **Dwarf value under the sink:** D_ext,sink = D_ext(DRQ1) x G x rho and the carried bound D_ext2,sink = D_ext2(DRQ1) x G x
  rho^2, per dwarf cell (9.0 / 9.4 x z 0 / 0.3 x k 2 / 3; DRQ1 drq1_spec.json "deficit"). 9.0 carries DRQ1's flag (CLA3
  rung-0 fit, 9.4's resolution factors).
- **Giant value:** D_10.45,sink = D(DRQ1 / CLA2 P1 fit at 10.45) x G(10.45) (no ladder; bracket B, DRQ1 "B_ext", reported
  with the same G).

## 4. Energy bill and the payable bound (per footing)

The sink moves energy from the cold charge into dark energy, the reverse of DEX1's form (ii-b). Payable means DEX1's
checks hold with the sink's own numbers:
- **K-HEALTH (local, graded):** from the run's event log, the peak removal rate Edot_pk = max over 100 Myr windows of the
  removed energy / 100 Myr (in SI); flux at R_k (all removed energy counted as passing R_k: conservative)
  F = Edot_pk / (4 pi R_k^2); 1 + w_min = 100 F / (rho_DE c^3), rho_DE = 5.8426e-27 kg/m^3 (DEX1 KA3). PASS iff
  1 + w_min <= 1e-3 at every dwarf cell and 10.45 (k 2 and 3, z 0) for every run of that eps. The equivalent bound in
  M_b v_f^2 is reported: B_health = Esink x 1e-3 / (1 + w_min).
- **xi band (cosmic, graded):** Omega = E (v_f / c)^2 Omega_bgal at DEX1's high corner (v_f 300 km/s, Omega_bgal 0.006),
  xi_eq = Omega / 0.26 / ln 1091, |xi_eq| <= 0.0011 (the tighter side of X54's band); E = the largest per-galaxy Esink
  of that eps in M_b v_f^2.
- **K-DESI (cosmic, graded):** |Delta sigma| <= 0.01 scaled linearly from DEX1's test amplitude Omega 1e-3 (largest
  |Delta sigma| 0.0317): Omega <= 3.15e-4. The sign is reversed for a sink (wa < 0, toward DESI's chain means; reported).
- **Bill too large** iff any of the three fails for that eps.
- **Reported comparisons (lead's addition, no word):** Esink at z 0 per footing and mass against (i) ACT2's switch work
  W_sw = 3.30-9.63 (canonical) / 3.68-10.22 (alt) M_b v_f^2 (DEX1 KA1); (ii) ACT2's S3 relaxation sink R = 0.25-0.87;
  (iii) DRQ1's sizing 2.7-5.9 for concentrating dN. Statement "about equal to W_sw" iff the delivering eps's Esink at 9.4
  (seed median, z 0) lies inside that footing's W_sw range; then the dust's own orbital energy could pay the switch work
  and the switch would need no outside payer (the no-free-parameter reading), stated plainly either way. Done for every
  eps if no eps delivers, without that reading.

## 5. Words (per footing; computed per eps, then the lane word)

Per eps (0.25, 0.5, eps_mid when run), precedence top to bottom:
1. **NOT RESOLVED**: no E3 measurement exists (stage 5 missing), or |log10 rho| > 0.10 dex in any (z, k) cell.
2. **SINK SHORT**: some dwarf cell has D_ext,sink < 0.794.
3. **SINK DELIVERS BUT OVERSUPPLIES GIANTS**: all dwarf cells >= 0.794 and D_10.45,sink > 1.26 at z 0, k 2 or 3.
4. **SINK DELIVERS BUT BILL TOO LARGE**: dwarfs delivered, giants <= 1.26, bill too large (section 4).
5. **SINK DELIVERS DWARFS**: dwarfs delivered, giants <= 1.26, bill payable.
Qualifiers (no word change): "(NOT ROBUST AT D_ext2)" if a delivered eps has some D_ext2,sink < 0.794; "(dwarfs above
1.26)" if a dwarf cell D_ext,sink > 1.26; the bill result is always reported.
**Lane word** per footing: SINK DELIVERS DWARFS if any eps reads it (naming eps); else the first of DELIVERS BUT
OVERSUPPLIES GIANTS, DELIVERS BUT BILL TOO LARGE that some eps reads; else SINK SHORT if every eps reads SINK SHORT;
else NOT RESOLVED. **NO VERDICT** overrides if a known answer fails or the applicable MUTATE twin does not bite.

## 6. Known answers and MUTATE

- **KA0 (reproduction + crossing count):** the eps = 0 run of 9.4 s0 R2 against CLA4's R2 s0 file: |Delta log10 D| <=
  0.005 dex in all 8 cells (2 footings x 2 z x 2 k), f_k within 0.005, and n_peri identical for >= 99.9 % of particles
  at z 0 (bitwise identity reported).
- **KA-E (bookkeeping), every sink run:** the per-event check error <= 1e-3; sum(dEp) = Esink within 1e-3 (relative);
  at each output, sunk = (n_peri >= k) for every particle (no particle sunk below k, none at or above k missed).
- **KA-D:** DRQ1 values read as printed: canonical 9.0 z 0 k 2 D_ext 0.550, D_ext2 0.509; canonical 10.45 z 0 k 2 1.163.
- **MU-S (applicable when the lane word is a DELIVERS word):** gains from the eps = -0.25 (k 2) runs (9.4 s0, 9.0 s1)
  stand in for the delivering eps at those masses (rho = 1); bites if the dwarf decision becomes SINK SHORT.
- **MU-B (applicable when the lane word is SINK SHORT):** bookkeeping twin: the demand X(x_k) x 0.6 (DRQ1's MU1), i.e.
  every D_ext,sink / 0.6, at the eps with the largest minimum dwarf value; bites if the dwarf decision becomes delivered.
- **MU-R (applicable when the lane word is NOT RESOLVED):** rho set to 1; bites if the word changes.
- **MU-D (reported):** eps 0.5 at k = 1 (every infalling element at its first crossing): gain at 9.4 s0 and 9.0 s1 and
  the dwarf decision with those gains.

## 7. Output

runs/ (npz), logs/ (nbody.log, spent.json, status.txt, drive.out), snk1_grade.out / .json, snk1_emid.json, RESULT.md:
lane word first; D table per mass / z / eps / footing (sink, controls, gains); the resolution check; the 10.45 check;
energy removed in M_b v_f^2 against the payable bound and the lead's three comparisons; MUTATE; known answers;
amendments; criteria sha256; compute tally from every stage log; files. RESULT.md ends "Adopts nothing. kappa = 1/2
FITTED; not theory closed."
