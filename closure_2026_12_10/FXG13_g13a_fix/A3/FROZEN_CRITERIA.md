# FXG13 A3 FROZEN CRITERIA: U-shape, the law's own profile up to the record's counted-once charge, then flat

Carl's decision (2026-12-10): keep pushing; the data decide and Lean certifies. This file is committed alone, before any
A3 code or number. **Information only: adopts nothing, changes no gate word.** kappa = 1/2, 5.41 and L* FITTED.
Footings are never pooled. No new fitted number. No network. Peak RSS <= 6 GB.

## 0. Why

- A2 (origin 33178b1f83) found that G13a's outer band reads U's inner, isothermal-like shape (Mph(x) ≈ x), not U's
  total at r_ta. Halving the cap moved G-OUT-M3 by only 0.10.
- U's total overshoots the record about 4×, and FDP1 (b5a2b2fa16) finds the extra charge unpayable.
- So: keep the shape and drop the extra charge.

## 1. Model U-shape (one definition; no free number)

The cold charge follows the law's own unscaled phantom mass until it has used the record's counted-once charge, then
stays flat at that total:

  C_S(r) = min( M_b Mph(min(r, r_ta)/r_M), C_rec )

- Mph(x) = sqrt(1/4 + x^2) - 1/2, r_M = sqrt(G M_b / a0).
- C_rec = the record's own counted-once cold total:
  - **Clusters and X-COP (ZN4's chain).** C_rec = M_c,rec(r_ta), the chain's own record cold at r_ta (A2: median
    3.79 per baryon); M_b = M_b,t = pp["Mb"][-1]; r_ta = pp["rta"]. This is A1/A2's wrapper pattern on `zn1_fn`
    through OTA1's driver.
  - **G11a groups.** C_rec = X M_b, the region charge, through FXG11 A2's own U patch with its `capX = True` option:
    M = M_b (1 + min(Mph(min(x, x_ta)), X)). This is executed read-only from `fxg11_a2.py`'s text over `fxg11.py`'s
    prefix, with FXG11's file writes disabled.
- **Reading.** "The record's layout beyond" the switch radius r_s (where M_b Mph(r_s/r_M) = C_rec) is flat. The whole
  counted-once charge is already inside r_s, so none is left to lay out between r_s and r_ta, and the record is flat
  beyond r_ta. If Mph never reaches C_rec inside r_ta, C_S = U out to r_ta, then flat at U's value (printed, counted).
- **The total at r_ta equals the record's by construction:** budget unchanged, and the charge is counted once.

## 2. Grading

- **Clusters: ZN4's chain.** All 15 keys, f* 0.034 and 0.0615 × h 0.672 / 0.686, both footings, X-COP.
  - Key word per footing and f*: PASSES if |Z| <= 2 in both h cells.
  - **G13a's line** is G-OUT-M3 (ledger: |Z| <= 2 in both h cells at one f*).
  - **OTA1's other-keys word:** OTHER KEYS: NONE BROKEN, or OTHER KEYS BROKEN [list]. Broken = passes at an f* in the
    base and fails there under U-shape; X-COP counts as a key. Keys that move in are listed.
- **G11a: FXG11's harness**, read-only.
  - Registered cell KRR W1 (record 199.1118 / 195.8267); W0 and raw K1000 D7 W1 / W0 beside.
  - Words: NOT WORSE if chi2_W1 <= record on that footing, else WORSE. G11a PASSES only if all five groups are inside
    2 sigma and p >= 0.01 (FXG11's line).
- **Overall word per footing.**
  - **U-SHAPE PASSES G13a** if G13a's line passes and G11a is NOT WORSE. Broken other keys and X-COP are listed
    beside, and printed in the word as "(KEYS BROKEN: ...)" when any are broken.
  - **U-SHAPE FAILS (keys)** if G13a's line fails, with the failing cells and direction (SHORT / OVERSHOOT).
  - **U-SHAPE FAILS (G11a WORSE)** if G11a gets worse.

## 3. PA22 E5 and the shell algebra (Lean)

E5's uniform core kept the enclosed mass fixed at its edge and left Z_out unmoved (1e-4) until the core reached the
outer bins. The property, stated and proved for uniform shells:
- For a family of shells [a_i, b_i] with masses m_i, the cylinder mass inside R of every shell with b_i <= R is its
  whole mass (`term_outside`, as FXG13).
- **`compensated_invisible`.** If every shell lies inside R and the net mass is 0, the redistribution changes the
  cylinder mass at every R' >= R by zero. So M_cyl is unchanged on [R, ∞), Sigma = M_cyl'/(2 pi R) is unchanged there,
  and DeltaSigma is unchanged.
- **`moves_needs_outer_support`.** A fixed-total redistribution can move the shear at R only if some shell reaches
  beyond R.
- **The numbers.** delta M(r) = C_S(r) - M_c,rec(r) at the outer band's inner and outer edges (1.42, 3.0 Mpc). Median
  over the KiDS clusters, as a fraction of C_rec. U-shape has the property iff it is nonzero there.
- **MUTATE twin.** `compensated_invisible` with the hypothesis "every shell inside R" dropped must fail to build.

## 4. Controls

- **K0.** Chain base +4.408134 / +4.073681 (canonical, 1e-6); X-COP +0.0129 / 0.0750. FXG11 harness base W1
  199.1118 / 195.8267 (1e-9).
  - FXG11 A2's plain U (capX = False) reproduces 128.90 / 96.25 (W1) to 1e-3. This is a read-only cross-check against
    FXG11's `run_a2.txt`.
- **K1.**
  - C_S(r_ta) = C_rec per cluster to 1e-9: counted once, total unchanged.
  - In mode `ident` the chain wrapper reproduces the base exactly.
- **MUTATE (M1).** Cap at 0.5 C_rec: the numbers must change.

## 5. By-hand guess (before any A3 number)

- Clusters: Mph reaches 3.79 per baryon at x ≈ 4.3, i.e. r_s ≈ 0.2 r_ta ≈ 1.2 Mpc. That fills the cold inside about
  1.2 Mpc faster than the record and leaves nothing beyond.
  - Inside the band, delta M(r) is positive near 1.4 Mpc and still positive to 3 Mpc, where the record has not yet
    reached its total. M_cyl rises at the band edges, but Sigma at R in the band falls (no cold beyond r_s along the
    line of sight), so DeltaSigma rises.
  - Guess: G-OUT-M3 moves toward the window, partway (+2 to +3), and the inner keys overshoot (too much cold inside
    1 Mpc).
- G11a: the groups' cap binds at Mph = X (x ≈ 60 < x_ta). This is the record's own rule-6 form min(Mph, X) without the
  NFW tail, so it is probably close to the record, slightly better or worse.

## 6. Files

`A3/fxg13a3.py`, `A3/fxg13a3.json` / `.out`, `A3/fxg13a3_make_lean.py`, `A3/FXG13A3.lean`, `A3/FXG13A3_MUTATE.lean`,
`*_lean.out`, `A3/DEPARTURES.md`, `A3/RESULT.md`. No raw data, no home paths, no names.
