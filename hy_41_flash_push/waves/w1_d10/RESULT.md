# D10 (wave 1) — one supply rule for the three gas-rich dwarfs: RESULT

Folder: `hy_41_flash_push/waves/w1_d10/`. Runs on EVP1's own record and data, read only.
Rules page: `FROZEN_CRITERIA.md`, written before any out-of-sample row was computed here.
**Information only; adopts nothing; moves no gate word; κ = ½, 5.41 and L\* FITTED;
footings canonical / alt graded apart, never pooled.**

## Verdict

**The kill line fires.** Of the 139 declared two-number rules, 43 (30 distinct supply
functions) meet all three quoted dwarf ranges on both footings; **every one of them misses
part 1 by 3.11 to 3.62 times its line and part 5 by 5.72 to 6.02 times**. Over the wider
declared family — 102 shapes with a non-empty three-dwarf region, sampled at every vertex,
edge midpoint and centroid of the exact region (3 to 5 vertices, up to 16 points a shape) —
**no point keeps the six rows the door's
kill line names** (`p1, p1b, p5, p6, p8, p19`) on both footings; the best still misses by
6.47× (row 8). The three dwarfs are fitted to 0.04 per cent by one of these rules, and that
same rule then starves the record's discs: they are given 5.7× to 8.5e24× less supply than
part 1 needs. This problem is
closed for this law inside the declared family; the gas maps (HBR2 / GMRT) decide, as the
handoff's ending 3 says.

## 1. The three dwarfs, from the record's own catalogue

At the row-1b last measured point and M/L = 0.5 (`E.S_`, `E.SSH`, `E.K5`), and AGC 114905
from `E.AGC`:

| dwarf | M_b (M_sun) | s | r (kpc) | g_bar ((km/s)²/kpc) | C = g_bar/a0 (canon) | Σ (M_sun/kpc²) |
|---|---:|---:|---:|---:|---:|---:|
| NGC 3741 | 2.5606e8 | 0.05467 | 7.000 | 26.646 | 0.009226 | 1.663e6 |
| DDO 154 | 3.9225e8 | 0.06756 | 5.920 | 44.629 | 0.015452 | 3.563e6 |
| AGC 114905 | 1.4200e9 | 0.09200 | 10.000 | 61.073 | 0.021146 | 4.520e6 |

**The quoted targets are reproducible from the catalogue.** Solving
`X = (g_obs − g_bar − f)/g_N` (the extra pull each dwarf needs to sit on its measured speed,
in units of its own ordinary Newton pull) gives

| dwarf | X_req canonical | X_req alt | quoted |
|---|---:|---:|---:|
| NGC 3741 | 14.996 | 15.502 | 15.7 [10, 24] |
| DDO 154 | 5.949 | 6.236 | 6.3 [4.3, 9.2] |
| AGC 114905 | 0.173 | 0.363 | 0.4 [≤ 1.6] |

The small differences are the record's free-halo term `f` (the baseline set's `s0 = 0.034`)
and, for AGC, the part-4 offset convention. The handoff's three numbers stand.

**The door's own trait menu fails, and one of its entries is a duplicate.** For
`X = X0 (T/T_NGC)^p` fitted on the three dwarfs: compactness `C` predicts 20.65 / 1.99 / 0.96
(worst relative residual 140%) and misses DDO 154's range — its NGC 3741 and AGC 114905
values fall inside; `Σ` gives *literally the same numbers* because `C = πGΣ/a0`, so
**surface density and compactness are one trait in this menu, not two**; `t_dyn` predicts
8.66 / 1.66 / 2.76 (589%) and misses all three. `C^{-1/2}` and `C^{1/2}` are the same trait
again. This reproduces R6 and adds the duplicate finding.

## 2. Stage 1 — the rule fixed on the three dwarfs only (`fix_rule.py` → `rule_fixed.json`)

Family F1 (the 15 named traits) plus F2 (all 124 integer shapes `M^α s^β r^γ`,
α,β,γ ∈ {−2,−1,0,1,2}, declared in the rules page) = **139 shapes × 2 footings**. The fit is
`(X0, p)` by least squares in log space; `X0` is by construction the supply at NGC 3741. The
numbers come out identical on both footings (all traits are `a0`-free, and for `C`-shaped
traits the `a0` factor is absorbed into `T_ref`).

**43 of 139 shapes qualify** (all three predictions inside the quoted ranges, both
footings), collapsing to **30 distinct supply functions**. Ranked by worst relative
residual:

| rank | rule | X0 | p | predictions | worst resid |
|---:|---|---:|---:|---|---:|
| 1 | `M` | 15.7044 | −2.1425 | 15.704 / 6.298 / 0.400 | **0.037%** |
| 4 | `M_g` | 15.6456 | −2.1926 | 15.646 / 6.329 / 0.400 | 0.46% |
| … | … | | | | |
| 15 | `M²s⁻²r⁻¹` | 16.9164 | −1.8306 | 16.92 / 5.67 / 0.41 | 10.0% |
| 43 | `M²s⁻¹r²` | 11.6431 | −0.9391 | 11.64 / 8.73 / 0.389 | 38.6% |

(Ranks 2 and 3 are the *same supply function* as rank 1 — `M²` with half the exponent and
`M` with the exponent are one rule — which is why 43 qualifying shapes are 30 distinct
rules.)

Two facts about these 30 rules, both checkable in `rule_fixed.json`:

* **None of them lies inside EVP1's frozen search box** (`a ∈ [−0.6,0.6]`,
  `b ∈ [0,2]`): zero of 30 have both their effective mass and star exponents in the box.
  The effective mass exponent runs from −3.66 to 0 and the star exponent from −7.19 to
  +92.8. So these are rules *beside* the 8 December search, not a re-reading of it.
* The mass rule's exponent is **negative** (−2.14): supply *falls* with ordinary mass. That
  is what the three dwarfs demand — NGC 3741 has the least ordinary mass and needs the most
  cold stuff.

## 3. Stage 2 — the one out-of-sample read (`grade_rule.py`)

Nothing is fitted here; `rule_fixed.json` is read and cannot be changed. Only `E.pull` is
re-pointed so the supply sees the radius; every other line of `evp1_lib` is the record's.
The baseline is EVP1's own saved set `"with row 1b, without part 7"` (28 Dec), so every row
below that moves, moved because of the new supply rule and nothing else. Values are EVP1's
own "value over the line" (≤ 1 is met).

| row | baseline canon / alt | rank-1 `M` canon / alt | best-part-1 rule `M²s⁻²r⁻¹` canon / alt |
|---|---|---|---|
| **1** 153 discs | 0.8159 / 0.7833 | **3.5087 / 3.5969** | **3.1112 / 3.1696** |
| **1b** 45 dwarfs | 1.0000 / 1.0000 | **6.50 / 6.50** | **2.50 / 2.75** |
| 1b, 43 dwarfs (fitted pair removed) | — | 6.50 / 6.50 | 2.50 / 2.75 |
| 2 gas-rich vs star-rich | 0.1760 / 0.2314 | 1.4942 / 1.7521 | 3.1584 / 3.5214 |
| **3** 143 UDGs | 0.0055 / 0.0737 | **1.1494 / 1.3839** | 0.4602 / 0.6482 |
| **4** AGC 114905 | 0.9785 / 0.9565 | 0.2490 / 0.0434 | 0.2618 / 0.0579 |
| 5 light < 0.3 Mpc | 0.4869 / 0.5080 | **5.9819 / 5.8778** | 5.7201 / 5.8311 |
| 6 light 0.3–1 Mpc | 0.4692 / 0.3444 | 0.4143 / 0.6404 | 3.2741 / 3.4847 |
| 7 light as printed | 9.6517 / 8.8233 | 19.1991 / 19.5447 | 17.7455 / 18.0989 |
| 8 Milky Way | 0.9367 / 0.5370 | **7.5184 / 7.5481** | 7.4972 / 7.5274 |
| 19 cosmic amount | 0.2140 / 0.3005 | 0.2619 / 0.2636 | 8.0956 / 6.8123 |

Raw numbers behind the four rows the brief asks for:

* **part 1**: the 153-disc scatter is **0.2316 dex** for the rank-1 rule (line 0.0660; 3.51×)
  and 0.2054 dex for the best of the 30 (3.11×). Over all 30 rules the range is
  **3.111 to 3.617** (canonical) and **3.170 to 3.717** (alt).
* **part 1b**: the weighted mean miss is **+0.2424 ± 0.0756 dex** and **26 of 45** galaxies
  are faster than the rule by more than 2 errors (rank-1 rule); the row's line is
  `max(|mean|/2err, n_fast/4)`, so 26/4 = 6.50 dominates. Range over the 30 rules:
  **2.50 to 9.25**. Removing the two fitted dwarfs changes nothing: `p1b43 = p1b` for all 30
  rules — the row is carried by the other 43 dwarfs.
* **part 3**: the 143-UDG class offset is **−0.5065 dex** (canonical) / **−0.5840** (alt)
  against the measured −0.318 ± 0.082, i.e. **1.149 / 1.384** of the line for the rank-1
  rule; range over the 30 rules **0.446 to 1.485** (canonical) / **0.633 to 1.753** (alt).
  Row 3 is the one row the dwarf-fitted rules sometimes keep.
* **part 4**: **0.2490** canonical / **0.0434** alt (offset −0.6543 / −0.7467 dex against
  −0.719 ± 0.13). It is met by **all 30 rules** (worst 0.3160 canonical / 0.1192 alt) — and
  it is **in-sample by construction**, because AGC 114905 *is* one of the three fitted
  objects. Row 4 is not evidence here.

**The cause, in one line:** at a (1e10 M_sun, s = 0.5, r = 20 kpc) disc the 30 rules give
`X = 3.83e−25` to `5.684e−1`, while part 1 needs `X ≥ 3.258` (scan of 34 values from 2e−4 to
3e4: `p1` crosses its 0.0660 line there). The discs are short by **5.7× (the most generous
rule) to 8.5e24× (the least)**.

## 4. Kill lines

* **K1 — the door's own line — FIRES.** No rule in F1 ∪ F2 that meets the three quoted
  ranges keeps `p1, p1b, p5, p6, p8, p19` at or under 1 on both footings. The least-bad of
  the 30 still exceeds row 1 by 3.11× and row 5 by 5.72×.
* **K2 — the stricter line (adds p3, p4) — FIRES** a fortiori, and is not needed.
* **Rule-level:** every candidate is reported starved, not tuned; none is retried.

## 5. Diagnostics (declared in the rules page §7; they changed no rule)

* **D-1, the exact three-dwarf region of every shape.** `rule_fixed.json`'s least-squares
  point is not the whole story: **102 of 139 shapes have a non-empty region** in
  `(X0, p)` that meets the three ranges (only 43 of them also qualify at their least-squares
  point). Every vertex, edge midpoint and centroid of those regions (3 to 5 vertices, up to
  16 points a shape, 2872 point-reads in all) was graded on both footings:

  | | value |
  |---|---:|
  | shapes with a non-empty three-dwarf region | 102 of 139 |
  | points that keep the six kill-line rows on **both** footings | **0** |
  | smallest worst-six-row excess anywhere in the family (max of the two footings) | 6.465 (row 8) |
  | smallest part-1 reading anywhere in the family | 0.9256 of the line (canonical) / 0.9609 (alt) |
  | per-row minima over the family's sampled points, canonical / alt: p1, p1b, p5, p6, p8, p19 | 0.926/0.961, 0.619/0.608, 0.371/0.478, 0.051/0.003, 0.937/0.537, 0.022/0.024 |

  So each row *can* be met by some rule of the family, and **no single rule meets all six**.
* **The knife-edge, named honestly.** The best part-1 point is
  `X = X0 (M/s²r)^p` with `X0 = 13.8192`, `p = −6.8327` (**two numbers, both outside the
  record's search box**): it meets the three dwarfs, keeps `p1` (0.9256 / 0.9609), `p1b`
  (0.619 / 0.608), `p5` (0.371 / 0.478) and `p8` (0.937 / 0.537) — and then **fails row 6 by
  2.96× and row 19 by 2518×** (canonical; 2.81× and 1891× alt), because at the low-mass end
  of the cosmic mass function the rule saturates the declared clip at `X = 1e8`. And it was
  picked with the rows in view, which is exactly the self-deceit Job 4 warns of: it is
  reported, not counted as a survivor.
* **D-2, what a constant supply needs.** `p1` is met for `X ≥ 3.258`; the Milky Way
  (`p8`) for `X ≥ 5.764` (canonical) / `3.258` (alt) on the scan grid; `p1b` for
  `X ≥ 10.2`; `p5` for `X ≥ 10.2` (canonical) / `18.04` (alt). No constant supply meets
  `p1b`, `p3` and `p4` together (at X = 10.2: p1b = 0.82, p3 = 2.19, p4 = 2.96) — which is
  the door's premise, and why a trait was wanted.
* **D-3, why the trait idea fails.** The three dwarfs are almost **collinear** in the
  catalogue's own three numbers. Ordinary mass alone spans 0.744 dex across them (2.561e8 →
  1.420e9), and the supply they demand spans 1.594 dex (15.7 → 0.4), so a mass power law
  needs p = −2.14. A combination such as `M/s²r` spans only **0.137 dex** (1.2239e10,
  1.4517e10, 1.6777e10) where the supply spans 1.594 dex, so that shape needs |p| = 6.8 to
  11.6 — and such an exponent puts a 1e10 disc's supply 3 to 25 orders of magnitude below
  the 3.26 it needs. This is not an artefact of the exponent: any rule that drops from 15.7
  to 0.4 between 2.56e8 and 1.42e9 M_sun must fall by a factor 39 over a factor 5.5 in mass,
  and the discs (7× the mass of AGC 114905, 39× that of NGC 3741) and the Milky Way (240×
  NGC 3741) then sit far below the supply they need. **The three-point fit is bought
  entirely from the discs.**

## 6. Audit notes on the inputs (things this lane found while measuring)

1. **door08's `C` and `Σ` are the same trait** (`C = πGΣ/a0`). R6 lists them as two
   independent failures; they are one. `C^{-1/2}` and `C^{1/2}` are the same one again.
2. **R6's `V_last` entry is a tautology, not a trait.** The datum of row 1b *is* the measured
   speed at the last point, and door08's AGC 114905 speed is back-solved from part 4's own
   measured offset (`E.D4`). A supply that is a steep function of the measured speed is
   predicting the measurement from itself; its "p ≈ +6.0 fit" has no evidential content.
   The record also carries no rotation curve for AGC 114905 (only `M, s, r`), so no
   curve-shape trait can be fixed on all three dwarfs.
3. **The two-number fit is footing-blind.** Every trait here is `a0`-free (or `a0`-scaling),
   so `X0` and `p` are the same on both footings; only the grade differs through `a0`. The
   "on either a0" clause of the kill line is therefore satisfied automatically, and is
   reported anyway.
4. **Known-answer check.** `validate_harness.py` runs both of the record's own conventions.
   **(a)** In the search files' convention (part 1 on every fifth star mass) the saved rows
   come back **exactly**, worst |d| = 0.00e+00 on both footings. **(b)** In the card
   convention (all star masses) the rows match NEW_RESULTS R1 on every row **except row 8**:
   here `p1 = 0.8159, p2 = 0.1760, p3 = 0.0055, p4 = 0.9785, p5 = 0.4869, p6 = 0.4692,
   p7 = 9.6517, p19 = 0.2140, p1b = 1.0000` (canonical; alt `p7 = 8.8233`) against R1's
   0.816 / 0.176 / 0.005 / 0.979 / 0.487 / 0.469 / 9.6517 / 0.214 / 1.000, while this folder
   reads `p8 = 0.9367` canonical / `0.5370` alt where R1 files `0.738 / 0.912`. Both p8
   readings are ≤ 1, so no verdict here depends on it; it is carried as a caveat on EVP1's
   own page, not repaired.
5. **A plumbing correction, declared.** The first pass of `grade_rule.py` did not let row 8's
   internal unlimited-supply reference through the new rule; it was fixed and the read
   re-run. `grade_results_pass0.json` and `grade_results.json` differ on **row 8 only**
   (0.94 → 7.52); rows 1, 1b, 2, 3, 4, 5, 6, 7 are **bit-identical between the passes**
   (checked: worst |change| = 0). No rule, number or threshold changed. `check_patch.py`
   shows the patched pipe **is** the record's pipe: for constant supplies c = 1.00, 10.35 and
   15.70, on both footings, every one of rows 1–19 (including rows 8 and 19, whose internals
   ask the supply for an unlimited reference) comes back **bit-identical to the unpatched
   library**, worst |d| = 0.00e+00.

## 7. What this does and does not settle

**It settles**, inside the declared family of §3 of the rules page (two numbers, power law
in the catalogue's own `M, s, r`): no such rule meets the three gas-rich dwarfs and keeps
the six rows. The failure is located in the discs and the Milky Way, not in the dwarfs, and
it is structural — the dwarfs' demands are collinear to 0.14 dex, so the fit borrows its
steepness from the disc population.

**It does not settle** a rule outside that family: a supply that depends on a galaxy's own
past, on a joined halo, on a time-dependent supply, or on data the record does not carry
(HI radius, optical scale length, environment). The 102-shape region scan is a sampled
statement, not a theorem. A knife-edge rule of the declared family does keep four of the six
rows (§5); it dies on rows 6 and 19, and it was chosen with the rows in view.

No gate word moves; nothing is adopted; any adoption is Carl's alone.

## 8. Files and how to re-run

```
python3 -B -W ignore validate_harness.py    # known-answer check, both conventions; must pass (a)
python3 -B -W ignore fix_rule.py           # stage 1: the three dwarfs only -> rule_fixed.json
python3 -B -W ignore grade_rule.py         # stage 2: the ONE out-of-sample read
python3 -B -W ignore diagnostics.py        # D-1/D-2/D-3 -> diagnostics.json
python3 -B -W ignore family_scan.py        # the six-row scan over every shape's exact region
python3 -B -W ignore check_patch.py        # patched pipe == record's pipe for a constant supply
```

The saved results are the JSON files: `rule_fixed.json` (stage 1: every shape, its fit, the
43 qualifiers), `grade_results.json` (stage 2: every distinct rule's rows, both footings),
`diagnostics.json` (D-1/D-2/D-3), `family_scan.json` (every shape's region points and their
six-row readings), `known_answer.json` (both known-answer conventions), plus
`grade_results_pass0.json` (the pre-fix first pass, kept for audit), `grade_rule.out` (the
full stdout of the single read). All scripts are deterministic: stage 1 and stage 2 were
re-run from scratch and returned bit-identical output (worst |d| = 0 over all rows).

`probe_data.py`, `probe_p8.py`, `probe_sets.py`, `probe_timing.py`, `scan_traits.py` are the
read-only probes that produced the catalogue table, the recorded-row comparison and the
timing; they read the record and write nothing outside this folder.
