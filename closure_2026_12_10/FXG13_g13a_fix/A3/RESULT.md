# FXG13 A3: U-shape, the law's own profile up to the record's counted-once charge, then flat

**Verdict: U-SHAPE PASSES G13a on both footings, with keys broken.**
- G-OUT-M3 is inside |Z| <= 2 in all four cells, and G11a's registered cell is NOT WORSE.
- Keys broken, against OTA1's base:
  - canonical: G-MID-b, G-OUT-all and X-COP;
  - alt: G-MID-T1, G-MID-b, G-OUT-all and X-COP.
- Canonical passes 13 of 15 keys, one more than the base's 12.

Information only: this adopts nothing and changes no gate word. The card stays at 10 / 4 / 2 / 1.
- kappa = 1/2, 5.41 and L* are FITTED. Footings are never pooled.
- Frozen criteria: `FROZEN_CRITERIA.md`, committed alone first. Departure D1 is code-only (MUTATE branch).
- Carl's decision (2026-12-10): keep pushing; the data decide and Lean certifies.

**U-shape:** C_S(r) = min(M_b Mph(min(r, r_ta)/r_M), C_rec), with Mph(x) = sqrt(1/4 + x^2) - 1/2.
- C_rec is the record's own counted-once cold total: the ZN4 chain's M_c,rec(r_ta) for clusters and X-COP (median
  3.79 per baryon), and X M_b for groups (FXG11 A2's `capX`).
- The total at r_ta equals the record's by construction (K1: exactly 0 relative error over 1318 cluster calls). The
  budget is unchanged and no number is new.

## 1. Clusters: ZN4's own chain (`fxg13a3.json`, `run_main.txt`)

G-OUT-M3 Z values (h 0.672 / 0.686):

| footing | f* | base | U-shape | keys passing (base 12) |
|---|---|---|---|---|
| canonical | 0.034 | +4.408 / +4.074 | **+0.551 / +0.328** | **13** |
| canonical | 0.0615 | +4.130 / +3.809 | **+0.278 / +0.057** | **13** |
| alt | 0.034 | +4.407 / +4.070 | **-0.299 / -0.447** | 12 |
| alt | 0.0615 | +4.129 / +3.805 | **-0.629 / -0.775** | 12 |

**Moved in (fail in the base, pass under U-shape):**
- G-OUT-M3;
- G-OUT-Mall: +3.36 becomes -0.45 / -0.31 canonical and -0.83 / -0.68 alt;
- G-MID-T3: +2.17 / +2.54 becomes +0.96 / +1.30 canonical and +0.07 / +0.44 alt.

**Broken (pass in the base, fail under U-shape):**

| key | canonical f* 0.034 | alt f* 0.034 |
|---|---|---|
| G-MID-b (falls short) | +2.64 / +2.72 | +2.46 / +2.56 |
| G-OUT-all (overshoots) | -2.04 / -2.08 | -2.31 / -2.34 |
| G-MID-T1 | passes (-1.79 / -1.52) | **-2.22** / -1.96 |
| X-COP | mean +0.192, rms 0.209 | mean +0.134, rms 0.156 |

- At f* 0.0615 G-OUT-all is -2.22 / -2.20 canonical and -2.52 / -2.48 alt.
- The X-COP line is |mean| <= 0.05 and rms <= 0.10; the base passes at +0.013 / 0.075.
- **X-COP is identical to A2's U to four decimals.** X-COP's switch radius r_s is 3.4-3.8 Mpc (0.25-0.27 r_ta), and
  U-shape equals U inside r_s. That points to X-COP's graded radii lying inside r_s: the X-COP failure is U's inner
  profile, not its total.
- G-OUT-all misses canonical by 0.04 / 0.08 at f* 0.034.
- G-IN-Mall stays well inside (-0.46 / -0.42 canonical).

**The switch.**
- KiDS clusters: x_s = 4.26 (Mph = 3.79), r_s 1.25 Mpc = 0.215 r_ta canonical and 1.14 Mpc = 0.195 r_ta alt.
- delta M / C_rec at 0.42 / 1.42 / 3.0 Mpc, KiDS medians: +0.07 / +0.44 / +0.29 canonical, +0.11 / +0.46 / +0.30 alt.
- U-shape moves the record's charge from between about 3 Mpc and r_ta (about 6 Mpc) to inside r_s, at fixed total.

## 2. G11a: FXG11's harness, read-only (`fxg11_a2.py`'s U patch, `capX = True`)

| cell | canonical (record) | alt (record) |
|---|---|---|
| **KRR W1, registered** | **192.63** (199.11): NOT WORSE, FAILS | **170.86** (195.83): NOT WORSE, FAILS |
| KRR W0 | 332.31 (319.01): worse | 317.78 (316.90): worse |
| raw K1000 D7 W1 | **53.75 / 44, p 0.15: PASSES** (58.83) | **51.79 / 44, p 0.20: PASSES** (63.37) |
| raw K1000 D7 W0 | 152.16: FAILS | 135.34: FAILS |

- **On the registered cell** the row still fails: canonical G200 +3.1σ, G300 +3.4σ, G1M +5.6σ, G3M +6.2σ; alt G300
  +2.1σ, G1M +4.4σ, G3M +6.1σ.
  - The groups' cap binds at Mph = X (x ≈ 60 < x_ta), so U-shape for groups is rule 6's min(Mph, X) without the NFW
    tail.
  - It is better than the record on W1 and slightly worse on W0, which is beside the registered cell.
- **On the raw K1000 W1 cell, U-shape passes all five groups on both footings.** The record does not pass there.
- **Cross-check (K0):** FXG11 A2's plain U reproduces 128.898 (run_a2.txt: 128.90).

## 3. PA22 E5 and the shell algebra (Lean: `FXG13A3.lean`, exit 0, standard axioms, zero sorry)

- **`cyl_inside` and `compensated_invisible`.** A family of uniform shells all inside R, with net mass 0, changes the
  cylinder mass by zero at every R' >= R.
- **`sigma_invisible`.** Sigma = M_cyl'/(2 pi R) is also unchanged beyond R, so DeltaSigma = M_cyl/(pi R^2) - Sigma is
  unchanged. This is E5: its uniform core holds the enclosed mass fixed at its edge, so it is invisible to every band
  outside the core (dZ_out ~ 1e-4) until the core reaches about 1.6 Mpc.
- **`moves_needs_outer_support`.** A fixed-total redistribution can move the shear at R only if some of its shells
  reach beyond R.
- **U-shape has the property** (`ushape_has_outer_support_*`). Its delta M is nonzero at both band edges (+0.44 and
  +0.29 of C_rec). The charge it moves comes from beyond the band (3 Mpc to r_ta) and lands inside it, so the
  redistribution spans the band, as `moves_needs_outer_support` requires.
- **MUTATE M2:** the twin with "every shell inside R" dropped fails to build (exit 1).

## 4. MUTATE (M1: cap at 0.5 C_rec; `fxg13a3_MUTATE.*`)

- G-OUT-M3 falls back to +4.350 / +4.060 canonical and +4.199 / +3.930 alt: SHORT.
- r_s is 0.69 Mpc, and delta M at 3 Mpc is -0.20.
- The mutation bites, as the shell algebra says: with half the charge, the switch falls inside the band and the
  record's outer charge is lost.
- G11a in MUTATE is base-only, because FXG11's `capX` is a switch, not a scale.

## 5. Controls

- **K0.**
  - FXG11 harness base W1 199.1118 / 195.8267 (1e-9); plain U 128.898.
  - Chain base +4.408134 / +4.073681 (1e-6); X-COP +0.0129 / 0.0750.
- **K1.** The identity mode reproduces the base exactly. The total is counted once (0 relative error).
- **Totals.** 11 of 11 checks pass; MUTATE 6 of 6.
- **Memory.** Peak RSS 1.85 GB in this process, 0.69 GB in the children; MUTATE 1.76 GB (`/usr/bin/time -l`).

## 6. Where this leaves G13a, G11a and the link

- **One derived profile, with no new number and no extra charge, moves G13a's line and G11a's registered cell in the
  right direction together.** The law's own Mph(x), out to the record's counted-once charge:
  - passes G13a's line in all four cells on both footings;
  - improves G11a W1 to 192.6 / 170.9;
  - passes G11a's raw W1 cell.
- **It does not yet pass G11a's registered cell.** G1M and G3M stay at +4 to +6σ.
- **It breaks three cluster keys and X-COP.** X-COP's failure is U's inner profile, inside r_s.
- **Open: is the inward transfer allowed?** FDP1 (b5a2b2fa16) bounds the region charge factor at f <= 1 under linear
  response, and U-shape sits exactly at f = 1. But U-shape concentrates the region's charge inward relative to the
  record. FDP1 has the cold pushed outward relative to the baryons. Whether action (A) permits U-shape's inward
  layout is NOT tested here.
- **Next questions.** Why does U's inner profile over-predict X-COP's inner-outer balance and the G-OUT-all / G-MID-b
  keys? What closes G11a's G1M / G3M on the registered cell?

## 7. Files and how to rerun

- `fxg13a3.py`: run as `nice -n 15 python3 -I -B fxg13a3.py`, or with `MUTATE`; it takes about 375 s.
  - It execs `fxg11_a2.py`'s text up to its K0 over `fxg11.py`'s prefix, with FXG11's `save()` disabled (FXG11's files
    are not written).
  - OTA1's driver runs ZN4's chain.
- `fxg13a3_make_lean.py` writes `FXG13A3.lean` and `FXG13A3_MUTATE.lean`. Build with `lake env lean <path>` from
  `fable_independent_2026/lean_2026`; this needs no lakefile change.
- Outputs: `fxg13a3.json` / `.out`, `fxg13a3_MUTATE.*`, `run_*.txt`, `*_lean.out`.
