# SELFGRAV (wave 6, lane 1): the self-gravity screen, measured on the record's data

**Lane word: NO-GO as a screen. The band-pass is NO-GO on two exact ordering arguments.**
The brief's own four words (wide binary Newtonian, 105 on the line, SPARC's faint quartile in its
CI, the dwarf inner boosted) *are* met by one `(q*, n)` = (2.013, 12) - but only as a knife-edge
threshold fixed to ~0.3 % in q* on a quantity measured to a factor 3.3, and only by shredding both
samples row by row (rms 0.67 dex in the 105, 0.35 in the faint quartile). Under **G2's recorded
line** - Arm A's band, i.e. the binary must show a 16-18 % boost, not zero - **no monotone
`(q*, n)` exists at all**: the required logit slope is `-0.007` on the binary-to-105 leg and
`+6.93` on the 105-to-faint leg, a factor 978 and a sign flip.

**The first kill is the q measurement, and it cuts the way the brief did not expect.** The
separation the screen *needs* - between the 105 and SPARC's faint quartile - is **0.168 dex**, 32 %
of the **0.52 dex** total q error. The separation that *blocks* it - between the 105 and the wide
binary - is **1.141 dex**, 2.2x that error, and survives. The q measurement cannot establish the
ordering the screen needs; it establishes, robustly, the one that kills it.

TEST lane, candidate only. **G10c's word is untouched: it remains FAILS / FAILS.** Adopts nothing;
changes no gate word; kappa = 1/2 and 5.41 remain FITTED. Footings canonical / alt, never pooled.
No network. Every input is a committed lane, read-only.

Run: `python3 -B selfgrav.py` (~25 s), `python3 -B selfgrav.py --mutate` (must exit 1),
`python3 -B mktables.py`. Outputs: `selfgrav.out`, `selfgrav_MUTATE.out`, `numbers.json`,
`numbers_MUTATE.json`, `tables.md`.

---

## 0. The answer in one table

| question | result | reading |
|---|---|---|
| q of the 105 HUDs (`R_out = 3 r_h`, `M_b = M_star + M_gas`, `g_ext = 0.015 a0`) | **median 1.73** canonical / **1.43** alt; 5-95 % **0.71-4.85** / 0.59-4.01 | the 105 are **self-gravity dominated**, not external-field dominated: q is 6-17x the brief's assumed 0.1-0.3 |
| q of SPARC (outer-3 radii, `g_self` = the chain's own `g_Nbar`) | all 153: **4.69** / 3.88; `i>=60` faint quartile n 17: **2.55** / 2.11; gas-rich n 31: **2.65** / 2.19 | SPARC sits **above** the 105, as `g_bar` does |
| q of the 20 kAU binary | **0.101-0.125** (`g_self` 2.224e-11, `g_ext` 1.78-2.2e-10) | the *only* system in the whole set below q = 0.125 |
| q of the dwarf inner (1e8 Msun, 1 kpc, field galaxy) | **7.45-14.89** / 6.16-12.32 | matches the brief's "10-20" |
| q of Pal 4 | r_h = 23 pc: **0.61-1.11**; at r_h/3: **5.53-9.97** | the parent's "5-15" is the core-scale radius, not the recorded r_h |
| AUC of q for "is a 105" vs the faint quartile | **0.291 -> 0.709 folded**; KS p 0.0033 | orders the samples, but **not** at the 0.95 the separation needs |
| is AUC(q) more than AUC(g_bar)? | no: **0.291 against 0.286** (5e-3) | q is a common rescaling of `g_bar`; the screen adds no independent axis |
| monotone `S_up`, the brief's four words | **one fit: (q*, n) = (2.013, 12) / (1.693, 12)**; D(105) -0.096 / -0.094, D(faint) +0.007 / -0.025 | passes the **medians** - at a cost section 5 prices exactly |
| monotone `S_up`, **G2's recorded line** (Arm A band, S 0.16-0.18) | **no `(q*, n)`**: required slopes -0.0071 and +6.93; best compromise D(105) -0.25, D(faint) +0.15 | NO-GO, exact |
| the brief's printed `1/(1+(q/q*)^n)` (decreasing) | **no-go** on every footing: it boosts the binary to S ~ 0.93 and suppresses SPARC | the printed formula is the text's complement |
| band-pass `[q^n/(q1^n+q^n)] [q2^n/(q2^n+q^n)]` | **no-go**, two independent kills | see section 6 |
| first kill: the q measurement | needed separation 0.168 dex against a 0.52-dex error (**32 %**); blocking separation 1.141 dex (**2.2x** the error) | the rescue ordering is unmeasurable; the fatal one is not |

---

## 1. What q is, and the identity that decides the lane

`q = g_self(R)/g_ext(R)`, with `g_self = G M_b/R^2` and `g_ext = f a0` for a field galaxy. For the
105: `R_out = 3 r_h` (a **convention**, the committed chain's `Rout = 3*rh`), `M_b = M_star + M_gas`
with `M_star = 0.77 L_g` (g band, `M_sun,g = 4.65`, extinction corrected) and `M_gas = 1.33 M_HI`.
For SPARC: the outer three tabulated radii, where the record's median is measured, with `g_self`
equal to the chain's own baryonic acceleration `g_Nbar = (V_gas|V_gas| + 0.5 V_disk^2 + 0.7
V_bulge^2)/R`; `R_disk` is carried separately. `g_ext` for every field galaxy is the record's class
assignment **0.01-0.02 a0** (EFR1 `RESULT.md` line 90, quoted by EXTFIELD: "field galaxies' actual
fields are 0.01 to 0.02 a0"), nominal 0.015. For the binary it is the Milky Way's field at the Sun,
**1.78-2.2e-10 m/s^2** (the brief's bracket; the committed anchor is RPS1's solar-circle band
1.889-2.199e-10). For Pal 4 it is PAL1's bracket, 0.0747-0.1346 a0 canonical.

**The identity.** At every radius, `q = g_self/(f a0) = (g_bar/a0)/f = y/f`. The script checks it
to 9.6e-17 (K1). Three consequences, all of them structural:

1. **q carries no new axis.** With one common `f` for the field galaxies, q is a monotone rescaling
   of `g_bar`, so AUC(q) = AUC(g_bar) exactly - measured here as 0.291 against 0.286 (the 5e-3 is
   the row statistic being a geometric mean over three radii). G10C_KEY's no-go on `g_bar` keys
   transfers to q unchanged. A screen in q can only differ from a screen in `g_bar` if the external
   field *varies between objects*, and no HUD and no SPARC galaxy has a measured `g_ext`.
2. **q's footing dependence is a common scale.** Both footings move q by the same factor 1/1.208;
   every ordering, every AUC and every fit below is identical on canonical and alt. Only the
   numerical q values differ (they are reported side by side).
3. **The only real variation in q comes from the one system with a measured strong external field:
   the binary.** Its `g_ext` is ~140x the field-galaxy value, so its q lands 14x below the 105's.
   That single fact decides the lane.

---

## 2. The q values

`f = 0.015 a0` nominal; the `f` bracket scales every field-galaxy q by 1.5 either way and changes
no ordering.

| sample | n | q canonical (5/25/50/75/95) | q alt (5/25/50/75/95) |
|---|---|---|---|
| 105 HUDs | 105 | 0.71 / 0.98 / **1.73** / 2.57 / 4.85 | 0.59 / 0.81 / **1.43** / 2.12 / 4.01 |
| SPARC all (Q<3, i>=30) | 153 | 1.59 / — / **4.69** / — / 35.82 | 1.31 / — / **3.88** / — / 29.64 |
| SPARC faint quartile (i>=60, SBd <= 25th pct) | 17 | 1.13 / 2.28 / **2.55** / 3.54 / 22.82 | 0.93 / 1.89 / **2.11** / 2.93 / 18.88 |
| SPARC gas-rich (i>=60, log M_HI/(0.5 L36) > 0) | 31 | 0.99 / — / **2.65** / — / 5.35 | 0.82 / — / **2.19** / — / 4.43 |

At `R_disk` instead of the outer-3 radii the SPARC values rise (the radius is smaller): faint
quartile **3.73** / 3.09, all **17.19** / 14.22. Every ordering below is unchanged by the choice.

The four systems, with their `g_self`:

| system | `g_self` [m/s^2] | `g_ext` [m/s^2] | q |
|---|---|---|---|
| wide binary, 1.5 Msun, 20 kAU | **2.224e-11** | 1.78-2.2e-10 (MW at the Sun) | **0.101-0.125** |
| 105 HUD, median | 2.427e-12 | 1.404e-12 (0.015 a0 can) | **1.73** |
| SPARC faint quartile, median | 3.58e-12 | 1.404e-12 | **2.55** |
| dwarf inner, 1e8 Msun, 1 kpc | 1.394e-11 | 9.36e-13 to 1.87e-12 | **7.45-14.89** |
| Pal 4, r_h = 23 pc | 7.748e-12 | 7.0e-12 to 1.26e-11 | **0.61-1.11** |
| Pal 4, r_h/3 (core scale) | 6.97e-11 | 7.0e-12 to 1.26e-11 | **5.53-9.97** |

**The 105 are 14x more self-gravity-dominated than the binary.** In absolute terms their `g_self`
(2.4e-12) is 9x smaller than the binary's (2.2e-11); the binary's q is low only because the Milky
Way's field at the Sun (2e-10) is ~140x the field-galaxy value. *The binary is the most
external-field-dominated system in the entire set, and the 105 are self-gravitating.* The brief's
premise - "the dwarf/105 outer HI (q ~ 0.1-0.3) are external-field dominated" - is not what the
record's data give. To reach q = 0.125 the 105 would need `R_out >= 11.2 r_h` (3.7x the stated
convention), or `M_b` down by a factor 14; neither is available.

Per-row values: **T1** (all 105, with `r_h`, `R_out`, `M_b`, `g_self`, q on both footings, D, nu,
`S_need`) and **T2** (all 153 SPARC), **T3** (the faint quartile) at the end of this file, and in
`numbers.json` as `hud_rows` / `sparc_rows`.

---

## 3. Does q separate the 105 from SPARC's faint quartile?

| comparison | AUC | folded | KS p |
|---|---|---|---|
| 105 vs faint quartile (n 17), q | **0.291** | **0.709** | 0.0033 |
| 105 vs SPARC all (n 153) | 0.145 | 0.855 | — |
| 105 vs gas-rich (n 31) | 0.302 | 0.698 | — |
| 105 vs faint quartile, `g_bar` (the identity check) | 0.286 | 0.706 | — |

So q does order the samples: the 105 have *lower* q than SPARC, and the separation is real at
p = 0.003. But 0.709 is far from the **0.95** G10C_KEY establishes as the bar for a key that must
move 53 of 105 rows while leaving 15 of 17 faint rows alone. And the number of rows at the binary's
q is zero: **0 of 105 and 0 of 153 SPARC rows have q < 0.125**; the lowest HUD is 0.33, the lowest
gas-rich 0.68, the 5th percentile of the 105 is 0.71. The binary occupies a region of q that **no
galaxy in the record occupies**.

That is the parent's ordering test, and it fails in the direction they named:

> q(binary) = 0.101-0.125 **<** q(105) = 1.73 **<** q(SPARC faint) = 2.55.

The 105's q is **not** below the binary's; it is 14x above it.

---

## 4. What the recorded words require of S

`D_new = D + log10(nu/(1+S(nu-1)))`, the committed chain's residual after a screen S (S=1 is the
identity, S=0 is Newton). `D_new` decreases as S increases.

| constraint | canonical | alt |
|---|---|---|
| 105 median on the -0.10 line: `S(105) <=` | **0.169** | **0.152** |
| faint quartile inside its CI: `S(faint) >=` | **0.749** (CI [-0.235, +0.032]) | **0.753** (CI [-0.272, -0.005]) |
| G2's recorded line, Arm A band 1.1614-1.1814: `S(WB) =` | **0.1614-0.1814** | **0.1917-0.2267** |
| the brief's alternative "WB Newtonian": `S(WB) <=` | 0.02 | 0.02 |
| dwarf inner boosted: `S >=` | 0.90 | 0.90 |
| Pal 4 core (parent's band-pass target): `S <=` | 0.05 | 0.05 |

The two 105 numbers are both on record and differ: the **median of the per-row `S_need`** is
**0.092** (G10C_KEY's number), while the **uniform S that moves the sample median** to the line is
**0.169**. The latter is used for the median test; both are in `numbers.json`.

**Orientation, fixed before any fit.** The screen the brief *describes* - a system feels the boost
only where its own field dominates - is increasing in q:

`S_up(q) = (q/q*)^n/(1+(q/q*)^n) = 1/(1+(q*/q)^n)`,  `S_up(0)=0`, `S_up(inf)=1`.

The brief's *printed* formula `1/(1+(q/q*)^n)` is S_up's complement: decreasing in q, boosting where
q -> 0 and suppressing where q -> inf. That is the opposite of its own text. Both are run: S_up is
the primary, the printed form is the control and it is a no-go either way (section 5).

---

## 5. The monotone screen

### 5a. The required S is not a sigmoid in log q

Fitting `S_up` to the required values means the logit `ln(S/(1-S))` must be linear in `ln q` with
slope n. The record's words demand:

| leg | required logit change | ln q change | n demanded |
|---|---|---|---|
| binary (0.125) -> 105 (1.73) | -1.586 -> -1.593 (essentially flat) | 2.628 | **-0.0071** |
| 105 (1.73) -> faint (2.55) | -1.593 -> +1.099 | 0.388 | **+6.93** |
| faint (2.55) -> dwarf (9.93) | +1.099 -> +2.197 | 1.360 | +0.81 |

The two demands differ by a factor **978**, and the first is *negative*: the binary-to-105 pair
demands a **decreasing** screen, the 105-to-faint pair an increasing one. No single `(q*, n)` can
do both. This is the squeeze, and it is independent of any grid or tolerance.

The three two-point fits make the failure explicit:

| fit | `(q*, n)` | what it does to the third point |
|---|---|---|
| binary + faint | (0.742, 0.885) | S(105) = **0.68** -> D(105) = **-0.51** (needs -0.10) |
| 105 + faint | (2.175, 6.934) | S(binary) = **0.0000** (G2's band needs 0.16-0.18) |
| binary + 105 | degenerate, **n = -0.007** | the pair itself demands a decreasing screen; S(faint) = 0.17 -> D = +0.43 |

### 5b. The scan: the best each n can do under G2's recorded line

`q*` scanned over 1.6e3 values (1e-3 to 1e3) per n; the 105 and faint medians are computed **per
row**, not from the median q. Full table (both footings) in T4.

| n | q* | S(WB) | S(105) | D(105) | S(faint) | D(faint) | worst / allowance |
|---|---|---|---|---|---|---|---|
| 1.0 | 3.32 | 0.036 | 0.342 | -0.250 | 0.434 | +0.176 | 1.51 |
| 1.5 | 2.46 | 0.011 | 0.371 | -0.248 | 0.514 | +0.145 | **1.50** |
| 2.0 | 2.01 | 0.004 | 0.425 | -0.257 | 0.615 | +0.093 | 1.58 |
| 3.67 | 1.68 | 0.000 | 0.527 | -0.260 | 0.822 | +0.030 | 1.61 |
| 8.0 | 1.61 | 0.000 | 0.641 | -0.250 | 0.975 | -0.014 | 1.61 |
| 12.0 | 1.53 | 0.000 | 0.816 | -0.251 | 0.998 | -0.014 | 1.61 |

The best possible compromise under G2's band is **n = 1.5, q* = 2.455**: D(105) = **-0.2477**
(0.15 dex short of the line), D(faint) = **+0.1450** (0.11 dex outside its upper CI bound), and the
binary's S = 0.011 against the required 0.16-0.18. There is no point in the (q, n) plane that does
better.

**Why.** With S increasing, `q(WB) < q(105)` forces `S(WB) <= S(105) <= 0.169`. The binary can
therefore only get S <= 0.169 - inside the bottom of G2's band, at best - and the faint must jump
from <= 0.169 at q = 1.73 to >= 0.75 at q = 2.55, a rise of 2.69 in logit over 0.168 dex. A single
sigmoid either supplies that rise (and then the binary, 1.14 dex lower, sits at S ~ 1) or does not
(and then the faint stays at ~0.17). Both alternatives are in the table.

### 5c. The brief's own four words *are* met - and what it costs

If G2's word is taken as the brief states it ("WB Newtonian", `S(WB) <= 0.02`) rather than as the
record's Arm A band, **one `(q*, n)` passes all four**:

**canonical `(q*, n) = (2.013, 12.00)`; alt `(1.693, 12.00)`.**

| sample | before | after | record target |
|---|---|---|---|
| 105 (n 105) | -0.6466 | **-0.0962** | line -0.10 (0.004 dex of margin) |
| SPARC faint (n 17) | -0.0685 | **+0.0073** | CI [-0.235, +0.032] |
| binary | - | S = **3e-15** | "Newtonian" |
| dwarf inner | - | S = **1.000** | boosted |

Alt: D(105) = -0.0938, D(faint) = -0.0251, same S(WB), same dwarf. So the answer to the brief's
literal acceptance question is **yes, on the medians** - at (2.013, 12). The three prices:

1. **The sample is shredded.** Per row: 105 rms **0.668 dex**, **67.6 %** of the 105 rows moved by
   more than 0.10 dex; faint quartile rms **0.354**, 23.5 % of its rows moved > 0.10; SPARC all rms
   **0.245**. For scale G10a's rms is 0.0563 against a 0.0660 line and G10C_KEY's W3 budget is
   0.034 dex: the 105 rms is **20x** the budget. The median lands on the line because the sample is
   split into two clusters (-0.65 and +0.19) and the threshold puts just over half on the Newton
   side - not because any typical row moved to the line.
2. **The margin is 0.004 dex and the sensitivity is brutal.** `q* x 0.99 -> D(105) = -0.115`
   (outside the line); `q* x 1.01 -> -0.092`; `q* x 1.10 -> +0.009`. The fit is fixed to ~0.3 % in
   q* on a quantity with a **0.52 dex** total error (a factor 3.3, i.e. 230 %).
3. **The transition is narrower than the measurement.** The 10-90 % width is `2 ln9 / n` =
   **0.159 dex**, **3.3x below** the 0.52-dex q error. G10C_KEY's sharpness criterion - a width
   below the measurement error is not a measurement of the key - is met with a factor 3.3, not the
   factor 20 it rejected for `f_gas/Sigma_b`, but it is met.

Under the record's actual G2 line (5b) even this is unavailable.

### 5d. The control: the brief's printed, decreasing form

`1/(1+(q/q*)^n)` with the best `(q*, n)` gives S(WB) = **0.933** (G2 wants 0.16-0.18; the brief's
"Newtonian" wants <= 0.02), S(105) = 0.50, D(105) = -0.39, S(faint) = 0.41. It is a no-go on both
footings, and for the reason its sign implies: it boosts exactly where the record needs suppression
and suppresses exactly where it needs the boost.

---

## 6. The band-pass

`S(q) = [q^n/(q1^n+q^n)] [q2^n/(q2^n+q^n)]`: zero at low q, one between q1 and q2, zero above q2.
The parent's targets: binary S 0.14-0.18 at q = 0.125; 105 S ~ 0 at "q < q1"; SPARC/dwarf inner
S ~ 1 at "q = 1-3"; Pal 4 core S ~ 0 at "q = 5-15".

**The measured q values do not match the targets' premises.**

- The binary's q (0.125) is below **every** galaxy in the record: the lowest HUD is 0.33, the
  lowest faint-quartile row 0.75, the 5th percentile of the 105 0.71.
- The 105's median q is **1.73**, not < q1 = 0.16. It is a factor 10.8 up the rising edge that would
  have to give the binary its 0.16.
- The dwarf inner's q is **9.9**, not 1-3 (q = 1-3 requires a hosted field of 0.05-0.15 a0, which
  is not the record's field-galaxy assignment).
- Pal 4's core q is **8.1** at r_h/3 and **0.90** at the recorded r_h = 23 pc.

**Kill 1 - the ordering (the parent's own test).** To give the binary S = 0.16 at q = 0.125 the
rising edge must sit at **q1 = 0.154** (n = 8); the 105 at q = 1.73 is then **S = 1.0000**. To
suppress the 105 by its own rising edge, `q1 > 1.73`, and then the binary gets **S = 7.5e-10**.
Suppressing the 105 by the *falling* edge needs `q2 < 1.73`, and the dwarf (q = 9.9) then lies
deeper in the same falling tail and is suppressed harder - while it must read S >= 0.90. Both
edges fail, in both directions.

**Kill 2 - the dwarf/Pal 4 collision (exact for any S(q)).** The dwarf inner at q = 9.93 needs
S >= 0.90; Pal 4's core at q = 8.07 needs S <= 0.05. The two q values differ by **0.09 dex** - they
are the same point of any q-screen. No function of q alone, band-pass or not, can give one 0.90 and
the other 0.05. (At Pal 4's recorded radius r_h = 23 pc, q = 0.90, and the collision disappears -
but then Pal 4 sits in the low-q suppressed tail, which is not G6's word either: form B's G6 passes
because Pal 4 stays on the law, S ~ 1.)

**The scan.** `q1` over 121 values (1e-3 to 3), `q2` over 141 (0.3 to 300), n in {2,...,48}; the
105 and faint medians computed per row. The best point on either footing has a worst violation of
**4.63 / 4.44 times its allowance**: n = 2, q1 = 3.0, q2 = 9.49 gives S(105) = 0.008 (D = +0.167,
passing), but S(faint) = 0.028 (D = +0.619, 0.59 dex outside its upper CI bound) and S(dwarf) = 0.437 (failing).
Full table in T5.

**The parent's starting point (0.16, 4, 8)**, evaluated exactly:

| | S |
|---|---|
| binary | **0.1216** (target 0.14-0.18: close) |
| 105 | **0.9988** (target ~0: the 105 is INSIDE the pass band) |
| SPARC faint | 0.9738 (target ~1: passes) |
| dwarf inner | **0.0007** (target ~1: the dwarf is past q2 = 4) |
| Pal 4 core | 0.0036 (target ~0: passes) |

Moving `q2` up to pass the dwarf (`q2 >= 13.2`) lets the 105 through completely. There is no
`(q1, q2, n)` in the scanned box that satisfies all five.

---

## 7. The first kill: the q measurement error

| term | size in q | source |
|---|---|---|
| `r_h` measurement | **0.13 dex** | the column's own `e_rh`, 9-45 % (median 17 %), doubled in q |
| `R_out` convention | **0.60 dex** (3 -> 6 r_h); **1.20 dex** (3 -> 12 r_h) | a choice, not a measurement; `R_HI` is not `r_half` either (3 R_HI with R_HI = 2 r_h is another factor 4) |
| `M_b` | **0.30 dex** | M/L of the g-band mass uncertain by a factor 2; `M_gas = 1.33 M_HI` with the distance-based M_HI error 0.05-0.2 dex |
| `g_ext` | **0.30 dex** | 0.01-0.02 a0 is a factor 2, and **no per-object field is on record** for any HUD or any SPARC galaxy: it is a class assignment |
| **total (measurement)** | **0.52 dex** | quadrature |
| **total (with the R_out convention)** | **0.80 dex** | quadrature |

Against that:

- the separation the screen **needs**, `q(faint)/q(105) = 1.47`, is **0.168 dex = 32 % of 0.52**.
  It cannot be established: the two samples are 3.1x closer in q than the q error.
- the separation that **sets the squeeze**, `q(105)/q(WB) = 13.8`, is **1.141 dex = 2.2x 0.52**. It
  survives, and it is driven by a *measured physical difference* - the Milky Way's field at the Sun
  against the field-galaxy value - not by the noisy `M_b` or `R_out` of the 105.
- the 105's q falls below the binary's only at `R_out >= 11.2 r_h` (3.7x the stated convention), or
  with `M_b` at half its value **and** `R_out >= 7.9 r_h`. The measured 5th-percentile HUD
  (`M_b` = 5.0e8, 2.9x below the median) would still need `R_out = 6.6 r_h`.

So the first kill reads: **the q measurement cannot supply the separation the screen needs, and it
cannot remove the separation that kills it.** That is a different outcome from "the errors are too
large to tell": the errors are large enough to kill, and too large to rescue.

---

## 8. What is proven, what is assumed, what is not covered

**Proven by computation on committed inputs:** the per-row q for all 105 HUDs and all 153 SPARC
rows, on both footings and over the `f` bracket; the identity `q = (g_bar/a0)/f` to 1e-16; the AUCs
and the KS test; the required S for each word; the required logit slopes and their factor 978
disagreement; the existence of the (2.013, 12) fit under the brief's words and its per-row rms; the
absence of any monotone fit under G2's recorded band (best compromise D(105) -0.248, D(faint)
+0.145); the absence of any band-pass fit (best worst-violation 4.63x); the two band-pass ordering
kills; the error budget.

**Assumed, and stated as such:**

1. `g_ext = 0.01-0.02 a0` for every field galaxy (the record's class assignment; not measured per
   object). The binary's `g_ext` 1.78-2.2e-10 is the brief's bracket, anchored to RPS1's
   solar-circle band.
2. `R_out = 3 r_h` (the committed chain's convention), `M_star = 0.77 L_g`, `M_gas = 1.33 M_HI`.
   Section 7 prices each of these.
3. For SPARC, `g_self` at the outer-3 radii is the chain's own `g_Nbar`; the row's q is the
   geometric mean over those three radii, matching the log-mean structure of D. Using `R_disk`
   instead raises the values (faint 3.73) and changes no ordering.
4. The screen multiplies the boost, `g_pred = g_N[1 + S(nu-1)]`, exactly as G10C_KEY applies a key.
   An action-level implementation is not specified here and is not graded.
5. The wide binary's 1.5 Msun and 20 kAU are the brief's; Pal 4's `M_b = 2.94e4` and `r_h = 23 pc`
   are HSK1/EXTFIELD's.

**Not covered:** the SPARC rotation curves are used only at the three outer radii the record grades
(no resolved inner-curve q); no attempt is made to fit a per-object external field (none exists on
record); the dwarf-inner and Pal 4 rows are representative points, not samples; and the lane does
not grade G5/G8 on any action for a screen.

---

## 9. Checks (14/14 PASS; `selfgrav.out`)

| id | result |
|---|---|
| K1 | per radius `q = (g_N/a0)/f` exactly: max abs dlog10 = **9.6e-17** |
| K2 | baselines reproduce the record: 105 **-0.6466 / -0.6862**, faint **-0.0685 / -0.1057** |
| K3 | `S=1` is the identity: max abs(D_new - D) = **0.0** |
| K4 | `S=0` on the 105 gives **+0.1902**, the committed Newton |
| K5 | AUC(q_row) vs AUC(g_bar row) differ by **5.0e-3** (the geometric-vs-arithmetic mean) |
| K6 | the brief's binary arithmetic: `g_self` **2.224e-11**, q **0.101-0.125** |
| K7 | the ordering: q(WB) **0.101-0.125** < q(105) **1.73** < q(faint) **2.55** |
| K8 | the slope squeeze: n = **-0.0071** vs **+6.93**, ratio **978** |
| K9 | the (binary, faint) two-point fit leaves D(105) = **-0.51** |
| K10 | at the sharpest measurable n = **3.67**: D(105) = **-0.26** |
| K11 | the band-pass best fails by **4.63x / 4.44x** its allowance |
| K12 | the parent's start: S(WB) = **0.122**, S(105) = **0.999** |
| K13 | dwarf inner q **9.93** vs Pal 4 core q **8.07**: **0.09 dex** apart |
| K14 | the printed decreasing form: S(WB) = **0.933**, worst **7.52x** |
| MUTATE | `--mutate` sets `R_out = 12 r_h`: K7, K8, K9, K10, K12 **FAIL** and the run exits 1 - the ordering test is convention-sensitive, as it must be |

---

## 10. What this says about the screen

1. **q is g_bar relabelled.** For field galaxies `q = (g_bar/a0)/f`; the screen in q is the screen
   in `g_bar` with a constant on the axis. Everything G10C_KEY proved about `g_bar` keys applies.
   The screen gains an independent axis only if `g_ext` is measured per object - it is not, for any
   HUD or any SPARC galaxy.
2. **The measured ordering inverts the hypothesis' premise.** The binary's q (0.11) is 14x *below*
   the 105's (1.73), because its external field is ~140x larger - not because it is less
   self-gravitating in absolute terms. A screen that reads the binary Newtonian reads the 105
   boosted. The brief's assumed q ~ 0.1-0.3 for the 105 requires `R_out >= 11.2 r_h`, 3.7x the
   convention it states.
3. **If G2's "Newtonian" reading is taken literally, a monotone fit exists** at (2.013, 12) - and it
   buys the medians by shredding the samples (rms 0.67 dex, 20x the G10a budget), by fixing q* to
   0.3 % against a 230 % measurement, and by a transition 3.3x narrower than the q error. **If G2's
   recorded Arm A band is used, no monotone fit exists at all.** Both statements are in the numbers.
4. **The band-pass is a no-go three ways**: the 105 is not below the binary's q (the parent's own
   test); its upper edge cannot both suppress the 105 and pass the dwarf; and the dwarf inner and
   Pal 4's core sit 0.09 dex apart in q with opposite required S.

This is a candidate that dies on its own key, before any gate word is touched. G10c remains
**FAILS / FAILS**; the record's next step for that row is what WAVE4 said it was - a re-measurement
or a new ontology, not another screen in the present-day fields.

---

## 11. Files

`selfgrav.py` (the lane), `selfgrav.out`, `selfgrav_MUTATE.out`, `numbers.json`,
`numbers_MUTATE.json`, `mktables.py`, `tables.md`, this file.

kappa = 1/2 and 5.41 FITTED. Adopts nothing. Changes no gate word. Footings never pooled.

---

## Appendix: tables

### T1. The 105 HUDs, row by row (R_out = 3 r_h, f = 0.015 a0)

| # | name | r_h [kpc] | R_out [kpc] | M_b [Msun] | g_self [m/s^2] | q can | q alt | D can | nu | S_need |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | AGC 749279 | 1.8 | 5.4 | 1.92e+09 | 9.200e-12 | 6.55 | 5.42 | -0.656 | 3.73 | -0.065 |
| 2 | AGC 223760 | 1.8 | 5.4 | 1.83e+09 | 8.751e-12 | 6.23 | 5.16 | -0.240 | 3.81 | 0.424 |
| 3 | AGC 749425 | 1.7 | 5.1 | 1.58e+09 | 8.473e-12 | 6.03 | 4.99 | -0.303 | 3.86 | 0.322 |
| 4 | AGC 333366 | 2.4 | 7.2 | 2.87e+09 | 7.723e-12 | 5.50 | 4.55 | +0.172 | 4.02 | 1.646 |
| 5 | AGC 114882 | 2.8 | 8.4 | 3.82e+09 | 7.541e-12 | 5.37 | 4.44 | -0.135 | 4.06 | 0.645 |
| 6 | AGC 219247 | 2.4 | 7.2 | 2.53e+09 | 6.813e-12 | 4.85 | 4.02 | +0.352 | 4.24 | 2.635 |
| 7 | AGC 238692 | 2.4 | 7.2 | 2.52e+09 | 6.786e-12 | 4.83 | 4.00 | -0.486 | 4.25 | 0.119 |
| 8 | AGC 749368 | 2.2 | 6.6 | 1.85e+09 | 5.924e-12 | 4.22 | 3.49 | -0.824 | 4.51 | -0.092 |
| 9 | AGC 238636 | 1.8 | 5.4 | 1.18e+09 | 5.640e-12 | 4.02 | 3.32 | -0.815 | 4.60 | -0.082 |
| 10 | AGC 227957 | 1.9 | 5.7 | 1.25e+09 | 5.371e-12 | 3.83 | 3.17 | -0.651 | 4.70 | 0.013 |
| 11 | AGC 208764 | 2.2 | 6.6 | 1.65e+09 | 5.285e-12 | 3.76 | 3.11 | -1.056 | 4.74 | -0.156 |
| 12 | AGC 219672 | 2.6 | 7.8 | 2.29e+09 | 5.244e-12 | 3.73 | 3.09 | -0.280 | 4.75 | 0.399 |
| 13 | AGC 123953 | 2.0 | 6.0 | 1.35e+09 | 5.235e-12 | 3.73 | 3.09 | -0.940 | 4.76 | -0.121 |
| 14 | AGC 322320 | 3.7 | 11.1 | 4.61e+09 | 5.212e-12 | 3.71 | 3.07 | -0.846 | 4.77 | -0.085 |
| 15 | AGC 193798 | 2.0 | 6.0 | 1.27e+09 | 4.921e-12 | 3.50 | 2.90 | -0.544 | 4.89 | 0.102 |
| 16 | AGC 193800 | 2.2 | 6.6 | 1.47e+09 | 4.709e-12 | 3.35 | 2.78 | -0.159 | 4.99 | 0.618 |
| 17 | AGC 226136 | 3.2 | 9.6 | 3.04e+09 | 4.606e-12 | 3.28 | 2.71 | -0.743 | 5.04 | -0.022 |
| 18 | AGC 102907 | 3.2 | 9.6 | 3.03e+09 | 4.588e-12 | 3.27 | 2.70 | -0.415 | 5.04 | 0.233 |
| 19 | AGC 215218 | 2.4 | 7.2 | 1.66e+09 | 4.458e-12 | 3.18 | 2.63 | -0.627 | 5.11 | 0.050 |
| 20 | AGC 198563 | 2.8 | 8.4 | 2.16e+09 | 4.267e-12 | 3.04 | 2.51 | -0.380 | 5.21 | 0.278 |
| 21 | AGC 321442 | 1.6 | 4.8 | 7.01e+08 | 4.244e-12 | 3.02 | 2.50 | -0.456 | 5.22 | 0.197 |
| 22 | AGC 103797 | 3.2 | 9.6 | 2.67e+09 | 4.043e-12 | 2.88 | 2.38 | -0.305 | 5.34 | 0.379 |
| 23 | AGC 268200 | 2.3 | 6.9 | 1.36e+09 | 3.983e-12 | 2.84 | 2.35 | -0.573 | 5.37 | 0.100 |
| 24 | AGC 102791 | 3.4 | 10.2 | 2.86e+09 | 3.826e-12 | 2.73 | 2.25 | -0.282 | 5.47 | 0.415 |
| 25 | AGC 233610 | 3.8 | 11.4 | 3.49e+09 | 3.748e-12 | 2.67 | 2.21 | -0.596 | 5.52 | 0.089 |
| 26 | AGC 249542 | 3.7 | 11.1 | 3.26e+09 | 3.691e-12 | 2.63 | 2.18 | -0.666 | 5.56 | 0.044 |
| 27 | AGC 248887 | 1.8 | 5.4 | 7.53e+08 | 3.602e-12 | 2.57 | 2.12 | -0.682 | 5.62 | 0.036 |
| 28 | AGC 215283 | 3.2 | 9.6 | 2.38e+09 | 3.600e-12 | 2.56 | 2.12 | -0.132 | 5.62 | 0.682 |
| 29 | AGC 123863 | 2.0 | 6.0 | 9.26e+08 | 3.586e-12 | 2.55 | 2.11 | -0.693 | 5.63 | 0.031 |
| 30 | AGC 248981 | 2.4 | 7.2 | 1.33e+09 | 3.582e-12 | 2.55 | 2.11 | -0.451 | 5.64 | 0.214 |
| 31 | AGC 333410 | 2.3 | 6.9 | 1.22e+09 | 3.561e-12 | 2.54 | 2.10 | -1.278 | 5.65 | -0.151 |
| 32 | AGC 233836 | 3.3 | 9.9 | 2.47e+09 | 3.518e-12 | 2.51 | 2.07 | -0.515 | 5.68 | 0.157 |
| 33 | AGC 258600 | 3.9 | 11.7 | 3.38e+09 | 3.440e-12 | 2.45 | 2.03 | -0.975 | 5.74 | -0.083 |
| 34 | AGC 227878 | 2.8 | 8.4 | 1.58e+09 | 3.112e-12 | 2.22 | 1.83 | -0.744 | 6.01 | 0.017 |
| 35 | AGC 749329 | 2.5 | 7.5 | 1.25e+09 | 3.097e-12 | 2.21 | 1.83 | -0.297 | 6.02 | 0.405 |
| 36 | AGC 248937 | 3.9 | 11.7 | 3.02e+09 | 3.078e-12 | 2.19 | 1.81 | -1.027 | 6.04 | -0.086 |
| 37 | AGC 219493 | 2.7 | 8.1 | 1.44e+09 | 3.058e-12 | 2.18 | 1.80 | -0.357 | 6.05 | 0.329 |
| 38 | AGC 749343 | 3.3 | 9.9 | 2.15e+09 | 3.057e-12 | 2.18 | 1.80 | -0.984 | 6.05 | -0.074 |
| 39 | AGC 748801 | 3.3 | 9.9 | 2.01e+09 | 2.862e-12 | 2.04 | 1.69 | -0.106 | 6.24 | 0.743 |
| 40 | AGC 215277 | 1.8 | 5.4 | 5.91e+08 | 2.827e-12 | 2.01 | 1.67 | -0.223 | 6.28 | 0.522 |
| 41 | AGC 248945 | 2.9 | 8.7 | 1.53e+09 | 2.823e-12 | 2.01 | 1.66 | -0.404 | 6.28 | 0.280 |
| 42 | AGC 748738 | 1.9 | 5.7 | 6.57e+08 | 2.820e-12 | 2.01 | 1.66 | -0.958 | 6.28 | -0.058 |
| 43 | AGC 321215 | 2.6 | 7.8 | 1.22e+09 | 2.801e-12 | 1.99 | 1.65 | -0.350 | 6.30 | 0.342 |
| 44 | AGC 219533 | 3.7 | 11.1 | 2.46e+09 | 2.783e-12 | 1.98 | 1.64 | -0.422 | 6.32 | 0.262 |
| 45 | AGC 233778 | 5.1 | 15.3 | 4.59e+09 | 2.734e-12 | 1.95 | 1.61 | -0.614 | 6.37 | 0.102 |
| 46 | AGC 249569 | 2.3 | 6.9 | 9.26e+08 | 2.712e-12 | 1.93 | 1.60 | -1.002 | 6.40 | -0.067 |
| 47 | AGC 748765 | 2.0 | 6.0 | 6.96e+08 | 2.697e-12 | 1.92 | 1.59 | -0.844 | 6.41 | -0.015 |
| 48 | AGC 333549 | 2.4 | 7.2 | 1.00e+09 | 2.690e-12 | 1.92 | 1.59 | -0.921 | 6.42 | -0.043 |
| 49 | AGC 193833 | 2.1 | 6.3 | 7.57e+08 | 2.660e-12 | 1.89 | 1.57 | -0.634 | 6.45 | 0.091 |
| 50 | AGC 208759 | 1.7 | 5.1 | 4.94e+08 | 2.647e-12 | 1.89 | 1.56 | -1.802 | 6.47 | -0.164 |
| 51 | AGC 229110 | 3.4 | 10.2 | 1.90e+09 | 2.550e-12 | 1.82 | 1.50 | -0.621 | 6.58 | 0.103 |
| 52 | AGC 114607 | 2.8 | 8.4 | 1.27e+09 | 2.515e-12 | 1.79 | 1.48 | -1.066 | 6.62 | -0.077 |
| 53 | AGC 749196 | 2.4 | 7.2 | 9.02e+08 | 2.427e-12 | 1.73 | 1.43 | -0.374 | 6.73 | 0.322 |
| 54 | AGC 223471 | 3.7 | 11.1 | 2.14e+09 | 2.418e-12 | 1.72 | 1.42 | +0.062 | 6.74 | 1.179 |
| 55 | AGC 749251 | 3.3 | 9.9 | 1.69e+09 | 2.402e-12 | 1.71 | 1.42 | -0.931 | 6.76 | -0.036 |
| 56 | AGC 103857 | 3.0 | 9.0 | 1.38e+09 | 2.375e-12 | 1.69 | 1.40 | +0.118 | 6.80 | 1.366 |
| 57 | AGC 749376 | 2.3 | 6.9 | 7.60e+08 | 2.226e-12 | 1.59 | 1.31 | -0.826 | 7.00 | 0.007 |
| 58 | AGC 113949 | 3.4 | 10.2 | 1.65e+09 | 2.216e-12 | 1.58 | 1.31 | -0.794 | 7.02 | 0.021 |
| 59 | AGC 182467 | 2.4 | 7.2 | 7.98e+08 | 2.146e-12 | 1.53 | 1.26 | -0.812 | 7.12 | 0.016 |
| 60 | AGC 749290 | 3.3 | 9.9 | 1.45e+09 | 2.059e-12 | 1.47 | 1.21 | -0.847 | 7.26 | 0.005 |
| 61 | AGC 749388 | 3.0 | 9.0 | 1.14e+09 | 1.959e-12 | 1.40 | 1.15 | -0.500 | 7.43 | 0.210 |
| 62 | AGC 749488 | 2.3 | 6.9 | 6.69e+08 | 1.959e-12 | 1.39 | 1.15 | -0.570 | 7.43 | 0.155 |
| 63 | AGC 749366 | 2.1 | 6.3 | 5.51e+08 | 1.935e-12 | 1.38 | 1.14 | -0.732 | 7.47 | 0.059 |
| 64 | AGC 748702 | 5.4 | 16.2 | 3.63e+09 | 1.930e-12 | 1.37 | 1.14 | -0.536 | 7.48 | 0.182 |
| 65 | AGC 223555 | 3.1 | 9.3 | 1.17e+09 | 1.887e-12 | 1.34 | 1.11 | -0.189 | 7.56 | 0.593 |
| 66 | AGC 333357 | 3.5 | 10.5 | 1.47e+09 | 1.856e-12 | 1.32 | 1.09 | -1.103 | 7.62 | -0.060 |
| 67 | AGC 334315 | 4.2 | 12.6 | 2.10e+09 | 1.843e-12 | 1.31 | 1.09 | -0.836 | 7.64 | 0.017 |
| 68 | AGC 239040 | 4.4 | 13.2 | 2.23e+09 | 1.781e-12 | 1.27 | 1.05 | -0.409 | 7.77 | 0.299 |
| 69 | AGC 189167 | 2.2 | 6.6 | 5.33e+08 | 1.706e-12 | 1.21 | 1.01 | -0.754 | 7.93 | 0.057 |
| 70 | AGC 229376 | 2.1 | 6.3 | 4.69e+08 | 1.648e-12 | 1.17 | 0.97 | -0.477 | 8.05 | 0.238 |
| 71 | AGC 174593 | 3.5 | 10.5 | 1.26e+09 | 1.589e-12 | 1.13 | 0.94 | -0.572 | 8.19 | 0.166 |
| 72 | AGC 249428 | 2.9 | 8.7 | 8.43e+08 | 1.553e-12 | 1.11 | 0.92 | -0.696 | 8.28 | 0.092 |
| 73 | AGC 215141 | 4.4 | 13.2 | 1.92e+09 | 1.538e-12 | 1.10 | 0.91 | -0.556 | 8.32 | 0.180 |
| 74 | AGC 188768 | 3.3 | 9.9 | 1.08e+09 | 1.537e-12 | 1.09 | 0.91 | -0.748 | 8.32 | 0.066 |
| 75 | AGC 333214 | 1.9 | 5.7 | 3.55e+08 | 1.522e-12 | 1.08 | 0.90 | -1.251 | 8.36 | -0.072 |
| 76 | AGC 238764 | 4.3 | 12.9 | 1.82e+09 | 1.521e-12 | 1.08 | 0.90 | -0.899 | 8.36 | 0.007 |
| 77 | AGC 310858 | 2.2 | 6.6 | 4.56e+08 | 1.460e-12 | 1.04 | 0.86 | -0.806 | 8.52 | 0.044 |
| 78 | AGC 239133 | 5.2 | 15.6 | 2.50e+09 | 1.433e-12 | 1.02 | 0.84 | -0.736 | 8.60 | 0.076 |
| 79 | AGC 208769 | 4.3 | 12.9 | 1.65e+09 | 1.382e-12 | 0.98 | 0.81 | -0.552 | 8.75 | 0.188 |
| 80 | AGC 114943 | 4.8 | 14.4 | 2.03e+09 | 1.365e-12 | 0.97 | 0.80 | -1.036 | 8.80 | -0.024 |
| 81 | AGC 749352 | 5.0 | 15.0 | 2.20e+09 | 1.364e-12 | 0.97 | 0.80 | -0.936 | 8.80 | 0.003 |
| 82 | AGC 205072 | 2.0 | 6.0 | 3.48e+08 | 1.346e-12 | 0.96 | 0.79 | -0.798 | 8.85 | 0.052 |
| 83 | AGC 748816 | 6.8 | 20.4 | 3.94e+09 | 1.320e-12 | 0.94 | 0.78 | -0.473 | 8.93 | 0.253 |
| 84 | AGC 253921 | 4.5 | 13.5 | 1.71e+09 | 1.306e-12 | 0.93 | 0.77 | +0.021 | 8.98 | 1.057 |
| 85 | AGC 122791 | 3.6 | 10.8 | 1.09e+09 | 1.299e-12 | 0.93 | 0.77 | -0.262 | 9.00 | 0.490 |
| 86 | AGC 219487 | 4.4 | 13.2 | 1.58e+09 | 1.268e-12 | 0.90 | 0.75 | -0.802 | 9.11 | 0.054 |
| 87 | AGC 103796 | 3.9 | 11.7 | 1.24e+09 | 1.266e-12 | 0.90 | 0.75 | -0.947 | 9.11 | 0.004 |
| 88 | AGC 257918 | 2.6 | 7.8 | 5.49e+08 | 1.257e-12 | 0.90 | 0.74 | -0.668 | 9.14 | 0.118 |
| 89 | AGC 243835 | 5.8 | 17.4 | 2.68e+09 | 1.236e-12 | 0.88 | 0.73 | -0.637 | 9.22 | 0.137 |
| 90 | AGC 113790 | 2.9 | 8.7 | 6.26e+08 | 1.152e-12 | 0.82 | 0.68 | -0.795 | 9.53 | 0.062 |
| 91 | AGC 749401 | 4.0 | 12.0 | 1.18e+09 | 1.145e-12 | 0.82 | 0.67 | -0.228 | 9.56 | 0.544 |
| 92 | AGC 198452 | 4.7 | 14.1 | 1.62e+09 | 1.139e-12 | 0.81 | 0.67 | -0.451 | 9.58 | 0.279 |
| 93 | AGC 322019 | 3.9 | 11.7 | 1.08e+09 | 1.097e-12 | 0.78 | 0.65 | -0.869 | 9.75 | 0.036 |
| 94 | AGC 232008 | 5.1 | 15.3 | 1.84e+09 | 1.094e-12 | 0.78 | 0.64 | -1.051 | 9.76 | -0.015 |
| 95 | AGC 239062 | 7.5 | 22.5 | 3.82e+09 | 1.051e-12 | 0.75 | 0.62 | -0.392 | 9.95 | 0.339 |
| 96 | AGC 253920 | 3.0 | 9.0 | 6.09e+08 | 1.047e-12 | 0.75 | 0.62 | -1.212 | 9.97 | -0.043 |
| 97 | AGC 333375 | 4.7 | 14.1 | 1.46e+09 | 1.026e-12 | 0.73 | 0.60 | -0.891 | 10.06 | 0.033 |
| 98 | AGC 193841 | 4.5 | 13.5 | 1.34e+09 | 1.022e-12 | 0.73 | 0.60 | -0.590 | 10.08 | 0.175 |
| 99 | AGC 111947 | 4.5 | 13.5 | 1.34e+09 | 1.022e-12 | 0.73 | 0.60 | -0.834 | 10.09 | 0.053 |
| 100 | AGC 332328 | 4.4 | 13.2 | 1.24e+09 | 9.953e-13 | 0.71 | 0.59 | -0.246 | 10.21 | 0.521 |
| 101 | AGC 219150 | 8.0 | 24.0 | 2.46e+09 | 5.948e-13 | 0.42 | 0.35 | -0.647 | 13.05 | 0.161 |
| 102 | AGC 258471 | 2.0 | 6.0 | 1.48e+08 | 5.729e-13 | 0.41 | 0.34 | -0.672 | 13.29 | 0.149 |
| 103 | AGC 333298 | 5.7 | 17.1 | 1.13e+09 | 5.368e-13 | 0.38 | 0.32 | -0.908 | 13.72 | 0.055 |
| 104 | AGC 122966 | 7.4 | 22.2 | 1.67e+09 | 4.713e-13 | 0.34 | 0.28 | -0.909 | 14.60 | 0.059 |
| 105 | AGC 198596 | 5.8 | 17.4 | 1.01e+09 | 4.660e-13 | 0.33 | 0.27 | -0.566 | 14.68 | 0.218 |

### T2. SPARC, all 153 graded rows (outer-3 measurement radii; f = 0.015 a0)

| name | i | SBd | q can | q alt | q(R_disk) can | D can | nu | sets |
|---|---|---|---|---|---|---|---|---|
| UGC11914 | 31 | 3168.33 | 111.89 | 92.58 | 555.89 | +0.174 | 1.41 | all |
| NGC5005 | 68 | 96.57 | 94.76 | 78.41 | 116.47 | +0.035 | 1.47 | all,i60,faint |
| NGC3949 | 55 | 185.71 | 59.33 | 49.09 | 130.77 | +0.016 | 1.66 | all |
| NGC4085 | 82 | 5021.46 | 50.52 | 41.80 | 112.08 | -0.059 | 1.74 | all,i60 |
| NGC3953 | 62 | 1999.08 | 46.60 | 38.56 | 110.06 | -0.015 | 1.79 | all,i60 |
| NGC3877 | 76 | 3410.59 | 44.19 | 36.56 | 67.18 | -0.102 | 1.82 | all,i60 |
| NGC2976 | 61 | 1502.55 | 41.44 | 34.29 | 33.52 | +0.023 | 1.86 | all,i60 |
| NGC4051 | 49 | 1320.78 | 39.53 | 32.71 | 53.75 | -0.141 | 1.88 | all |
| NGC0891 | 90 | 5067.92 | 33.34 | 27.59 | 587.89 | -0.021 | 2.00 | all,i60 |
| NGC4217 | 86 | 4373.51 | 24.46 | 20.24 | 400.48 | -0.073 | 2.22 | all,i60 |
| NGC6195 | 62 | 174.11 | 23.15 | 19.15 | 82.63 | -0.084 | 2.26 | all,i60 |
| NGC2955 | 56 | 50.68 | 23.05 | 19.07 | 52.76 | -0.075 | 2.26 | all |
| NGC3521 | 75 | 2112.66 | 21.96 | 18.17 | 367.27 | +0.097 | 2.29 | all,i60 |
| IC4202 | 90 | 8888.53 | 21.24 | 17.58 | 130.22 | +0.042 | 2.34 | all,i60 |
| NGC4088 | 69 | 3988.69 | 19.01 | 15.73 | 111.26 | -0.129 | 2.42 | all,i60 |
| NGC3972 | 77 | 1587.93 | 16.59 | 13.73 | 24.79 | +0.086 | 2.55 | all,i60 |
| UGC07232 | 59 | 227.42 | 16.20 | 13.40 | 16.77 | +0.039 | 2.57 | all |
| ESO079-G014 | 79 | 2295.25 | 15.06 | 12.46 | 18.72 | +0.079 | 2.65 | all,i60 |
| NGC7814 | 90 | 2635.30 | 15.01 | 12.42 | 493.04 | +0.156 | 2.66 | all,i60 |
| NGC5985 | 60 | 1461.61 | 14.83 | 12.27 | 55.95 | +0.183 | 2.67 | all,i60 |
| UGC11455 | 90 | 9568.20 | 14.44 | 11.94 | 97.48 | +0.036 | 2.70 | all,i60 |
| NGC6789 | 43 | 319.76 | 14.24 | 11.78 | 15.91 | +0.380 | 2.71 | all |
| NGC4010 | 89 | 2611.14 | 13.51 | 11.18 | 31.62 | -0.003 | 2.77 | all,i60 |
| NGC3893 | 49 | 2055.09 | 13.37 | 11.07 | 207.20 | +0.038 | 2.77 | all |
| ESO563-G021 | 83 | 6558.89 | 12.63 | 10.45 | 76.65 | +0.196 | 2.85 | all,i60 |
| UGC11557 | 30 | 337.93 | 12.61 | 10.43 | 23.49 | -0.311 | 2.82 | all |
| NGC7331 | 75 | 1806.47 | 12.49 | 10.33 | 344.82 | +0.018 | 2.86 | all,i60 |
| UGC06923 | 65 | 347.40 | 11.72 | 9.70 | 25.12 | -0.017 | 2.93 | all,i60 |
| UGC07323 | 47 | 283.68 | 11.51 | 9.53 | 11.65 | -0.052 | 2.96 | all |
| NGC7793 | 47 | 1068.64 | 10.88 | 9.01 | 50.25 | -0.061 | 3.02 | all |
| NGC5371 | 53 | 1395.82 | 10.79 | 8.93 | 94.25 | -0.145 | 3.03 | all |
| NGC6946 | 38 | 2232.70 | 10.49 | 8.68 | 162.67 | -0.064 | 3.07 | all |
| NGC4138 | 53 | 3952.12 | 10.45 | 8.65 | 448.97 | -0.009 | 3.03 | all |
| UGC02916 | 50 | 520.99 | 10.23 | 8.47 | 148.01 | -0.156 | 3.09 | all |
| UGC03546 | 55 | 922.21 | 9.68 | 8.01 | 272.58 | +0.031 | 3.14 | all |
| UGC04325 | 41 | 213.22 | 9.12 | 7.55 | 10.66 | +0.132 | 3.24 | all |
| NGC4157 | 82 | 23813.87 | 8.77 | 7.26 | 154.47 | -0.009 | 3.29 | all,i60 |
| NGC3917 | 79 | 1226.96 | 8.76 | 7.25 | 16.20 | +0.032 | 3.30 | all,i60 |
| NGC2998 | 58 | 774.16 | 8.73 | 7.23 | 84.97 | -0.024 | 3.28 | all |
| UGC07151 | 90 | 965.67 | 8.51 | 7.04 | 16.10 | -0.047 | 3.34 | all,i60 |
| NGC3992 | 56 | 3257.09 | 8.48 | 7.02 | 110.69 | +0.057 | 3.32 | all |
| UGC09037 | 65 | 841.07 | 8.30 | 6.87 | 61.54 | -0.173 | 3.38 | all,i60 |
| NGC2903 | 66 | 1193.52 | 8.08 | 6.68 | 333.01 | +0.051 | 3.41 | all,i60 |
| NGC0801 | 80 | 1558.94 | 8.05 | 6.66 | 99.20 | -0.131 | 3.40 | all,i60 |
| NGC4100 | 73 | 8970.78 | 7.81 | 6.46 | 85.81 | -0.010 | 3.46 | all,i60 |
| UGC04278 | 90 | 377.42 | 7.26 | 6.01 | 4.23 | +0.057 | 3.57 | all,i60,gasrich,gasrich_faint |
| UGC02885 | 64 | 470.79 | 7.18 | 5.94 | 85.01 | +0.055 | 3.58 | all,i60 |
| UGC05414 | 55 | 127.30 | 7.17 | 5.93 | 9.13 | -0.071 | 3.58 | all |
| UGC06917 | 56 | 261.11 | 7.10 | 5.88 | 14.83 | +0.046 | 3.60 | all |
| UGC07690 | 41 | 395.21 | 7.08 | 5.85 | 43.12 | -0.079 | 3.58 | all |
| UGC08699 | 73 | 1370.35 | 6.86 | 5.68 | 179.76 | +0.120 | 3.64 | all,i60 |
| NGC1090 | 64 | 2055.09 | 6.85 | 5.67 | 65.25 | -0.081 | 3.66 | all,i60 |
| NGC4068 | 44 | 261.11 | 6.72 | 5.56 | 5.25 | -0.197 | 3.69 | all |
| UGC03205 | 67 | 3915.89 | 6.30 | 5.21 | 170.09 | +0.101 | 3.75 | all,i60 |
| UGC12506 | 86 | 5608.28 | 6.20 | 5.13 | 32.77 | +0.017 | 3.82 | all,i60 |
| ESO116-G012 | 74 | 1320.78 | 6.04 | 5.00 | 22.46 | +0.129 | 3.85 | all,i60 |
| UGC06787 | 66 | 429.37 | 5.91 | 4.89 | 155.08 | +0.265 | 3.88 | all,i60 |
| NGC5907 | 88 | 8646.29 | 5.90 | 4.88 | 71.87 | -0.011 | 3.89 | all,i60 |
| UGC07261 | 30 | 566.02 | 5.60 | 4.63 | 11.35 | +0.008 | 3.98 | all |
| NGC4559 | 67 | 1602.62 | 5.56 | 4.60 | 44.66 | -0.133 | 4.00 | all,i60 |
| DDO064 | 60 | 151.65 | 5.55 | 4.59 | 3.45 | -0.049 | 4.00 | all,i60,gasrich,gasrich_faint |
| UGC10310 | 34 | 158.79 | 5.54 | 4.58 | 6.25 | -0.084 | 4.00 | all |
| UGC02487 | 36 | 1150.35 | 5.51 | 4.56 | 183.81 | +0.183 | 4.00 | all |
| NGC3726 | 53 | 1789.91 | 5.46 | 4.52 | 64.86 | -0.006 | 4.01 | all |
| NGC4013 | 89 | 10205.40 | 5.26 | 4.35 | 167.61 | +0.029 | 4.09 | all,i60 |
| UGC00191 | 45 | 207.41 | 5.20 | 4.30 | 9.74 | -0.012 | 4.07 | all |
| UGC05253 | 37 | 189.16 | 5.17 | 4.28 | 118.08 | -0.002 | 4.12 | all |
| UGC05986 | 90 | 1725.16 | 5.15 | 4.26 | 17.19 | +0.170 | 4.13 | all,i60,gasrich |
| UGC06399 | 75 | 311.05 | 4.99 | 4.13 | 7.13 | +0.068 | 4.18 | all,i60 |
| UGC08837 | 80 | 77.42 | 4.84 | 4.00 | 3.50 | -0.190 | 4.25 | all,i60,faint,gasrich,gasrich_faint |
| UGC05829 | 34 | 63.22 | 4.82 | 3.99 | 1.79 | -0.121 | 4.25 | all |
| UGC06930 | 32 | 189.16 | 4.82 | 3.99 | 11.19 | -0.068 | 4.23 | all |
| UGC04499 | 50 | 127.30 | 4.81 | 3.98 | 8.45 | -0.076 | 4.25 | all |
| UGC06786 | 64 | 1078.52 | 4.76 | 3.94 | 150.18 | +0.215 | 4.26 | all,i60 |
| UGC07089 | 80 | 520.99 | 4.73 | 3.92 | 8.78 | -0.106 | 4.28 | all,i60 |
| UGC06614 | 36 | 540.54 | 4.71 | 3.90 | 167.29 | -0.010 | 4.21 | all |
| UGC07399 | 55 | 135.78 | 4.69 | 3.88 | 12.22 | +0.343 | 4.30 | all |
| NGC5033 | 66 | 614.94 | 4.54 | 3.76 | 180.13 | +0.016 | 4.36 | all,i60 |
| NGC2841 | 76 | 4751.49 | 4.49 | 3.71 | 331.14 | +0.205 | 4.39 | all,i60 |
| NGC2683 | 80 | 10205.40 | 4.38 | 3.63 | 280.22 | -0.043 | 4.41 | all,i60 |
| UGC07524 | 46 | 106.86 | 4.26 | 3.53 | 4.16 | -0.109 | 4.49 | all |
| UGC02259 | 41 | 172.52 | 4.25 | 3.51 | 7.57 | +0.122 | 4.47 | all |
| UGC02953 | 50 | 4215.31 | 4.19 | 3.47 | 396.35 | +0.156 | 4.51 | all |
| DDO168 | 63 | 92.22 | 4.12 | 3.41 | 10.36 | -0.014 | 4.54 | all,i60,faint,gasrich,gasrich_faint |
| F571-8 | 85 | 87.26 | 4.10 | 3.40 | 36.79 | +0.311 | 4.43 | all,i60,faint |
| NGC0055 | 77 | 391.59 | 4.06 | 3.36 | 8.34 | -0.140 | 4.58 | all,i60 |
| NGC0247 | 74 | 506.79 | 4.04 | 3.34 | 6.72 | +0.007 | 4.59 | all,i60 |
| UGC06818 | 75 | 286.31 | 4.03 | 3.33 | 9.93 | +0.017 | 4.58 | all,i60,gasrich,gasrich_faint |
| F574-1 | 65 | 128.48 | 4.01 | 3.32 | 5.42 | +0.022 | 4.61 | all,i60,gasrich,gasrich_faint |
| UGC09992 | 30 | 73.25 | 3.99 | 3.30 | 6.40 | -0.335 | 4.60 | all |
| UGC06983 | 49 | 121.57 | 3.91 | 3.24 | 13.72 | +0.002 | 4.65 | all |
| F568-3 | 40 | 132.08 | 3.88 | 3.21 | 5.43 | +0.021 | 4.67 | all |
| NGC5585 | 51 | 297.05 | 3.86 | 3.19 | 19.76 | +0.003 | 4.68 | all |
| UGC04483 | 58 | 82.57 | 3.81 | 3.15 | 4.61 | -0.156 | 4.70 | all |
| NGC5055 | 55 | 3348.34 | 3.67 | 3.03 | 277.63 | -0.109 | 4.78 | all |
| UGC07866 | 44 | 97.46 | 3.59 | 2.97 | 3.44 | -0.203 | 4.83 | all |
| UGC07559 | 61 | 55.06 | 3.54 | 2.93 | 4.15 | -0.223 | 4.87 | all,i60,faint,gasrich,gasrich_faint |
| NGC0024 | 64 | 1182.58 | 3.40 | 2.82 | 29.81 | +0.213 | 4.88 | all,i60 |
| UGC00634 | 37 | 126.13 | 3.40 | 2.81 | 12.49 | +0.059 | 4.84 | all |
| UGC05764 | 60 | 33.79 | 3.35 | 2.77 | 3.32 | +0.051 | 4.97 | all,i60,faint,gasrich,gasrich_faint |
| F568-V1 | 40 | 90.54 | 3.33 | 2.75 | 5.74 | +0.153 | 4.95 | all |
| NGC6674 | 54 | 1370.35 | 3.31 | 2.74 | 108.12 | +0.087 | 4.99 | all |
| NGC6015 | 60 | 1926.77 | 3.31 | 2.74 | 54.33 | +0.063 | 5.01 | all,i60 |
| UGC08286 | 90 | 1488.78 | 3.31 | 2.74 | 7.15 | +0.112 | 5.01 | all,i60,gasrich |
| KK98-251 | 59 | 52.10 | 3.30 | 2.73 | 3.54 | -0.236 | 5.01 | all |
| UGC07603 | 78 | 520.99 | 3.23 | 2.67 | 14.15 | +0.171 | 5.06 | all,i60,gasrich |
| F583-4 | 55 | 83.34 | 3.19 | 2.64 | 6.47 | -0.020 | 5.09 | all |
| UGC06446 | 51 | 86.46 | 3.17 | 2.62 | 7.40 | +0.007 | 5.11 | all |
| NGC0100 | 89 | 1193.52 | 3.15 | 2.61 | 12.30 | +0.097 | 5.12 | all,i60,gasrich |
| UGC12732 | 39 | 120.46 | 3.15 | 2.61 | 4.86 | -0.050 | 5.13 | all |
| UGC00731 | 57 | 82.57 | 3.13 | 2.59 | 1.17 | -0.105 | 5.14 | all |
| NGC2403 | 63 | 1408.74 | 3.03 | 2.51 | 61.84 | +0.116 | 5.22 | all,i60 |
| NGC4183 | 82 | 1098.58 | 3.02 | 2.50 | 14.82 | -0.039 | 5.22 | all,i60 |
| UGC12632 | 46 | 66.81 | 3.00 | 2.48 | 3.70 | -0.103 | 5.24 | all |
| UGC05721 | 61 | 913.76 | 2.91 | 2.41 | 43.46 | +0.171 | 5.30 | all,i60,gasrich |
| UGC06667 | 89 | 614.94 | 2.85 | 2.36 | 3.05 | +0.195 | 5.35 | all,i60,gasrich |
| CamB | 65 | 66.20 | 2.80 | 2.32 | 3.73 | -0.522 | 5.34 | all,i60,faint |
| UGC01281 | 90 | 135.78 | 2.74 | 2.26 | 2.98 | +0.027 | 5.46 | all,i60,gasrich,gasrich_faint |
| UGC08550 | 90 | 1284.78 | 2.65 | 2.19 | 8.05 | +0.030 | 5.54 | all,i60,gasrich |
| UGC03580 | 63 | 302.57 | 2.64 | 2.19 | 77.90 | +0.028 | 5.49 | all,i60 |
| F571-V1 | 30 | 64.39 | 2.62 | 2.16 | 4.30 | -0.019 | 5.52 | all |
| F583-1 | 63 | 60.93 | 2.58 | 2.14 | 1.73 | -0.068 | 5.60 | all,i60,faint,gasrich,gasrich_faint |
| UGC11820 | 45 | 34.11 | 2.57 | 2.13 | 3.97 | -0.094 | 5.57 | all |
| UGC00891 | 60 | 113.98 | 2.55 | 2.11 | 4.30 | -0.013 | 5.54 | all,i60,faint,gasrich,gasrich_faint |
| UGC05750 | 64 | 124.98 | 2.48 | 2.05 | 2.66 | -0.150 | 5.63 | all,i60 |
| F565-V2 | 60 | 40.26 | 2.45 | 2.03 | 2.23 | +0.129 | 5.74 | all,i60,faint,gasrich,gasrich_faint |
| ESO444-G084 | 32 | 66.81 | 2.44 | 2.02 | 5.64 | +0.274 | 5.39 | all |
| UGC07577 | 63 | 54.55 | 2.37 | 1.96 | 2.47 | -0.552 | 5.82 | all,i60,faint,gasrich,gasrich_faint |
| NGC3198 | 73 | 1602.62 | 2.36 | 1.96 | 31.61 | -0.050 | 5.83 | all,i60 |
| UGC07125 | 90 | 103.00 | 2.35 | 1.95 | 6.67 | -0.384 | 5.81 | all,i60,faint,gasrich,gasrich_faint |
| NGC0300 | 42 | 437.35 | 2.32 | 1.92 | 11.28 | +0.110 | 5.88 | all |
| IC2574 | 75 | 80.32 | 2.28 | 1.89 | 1.99 | -0.119 | 5.93 | all,i60,faint,gasrich,gasrich_faint |
| D512-2 | 56 | 93.94 | 2.22 | 1.84 | 3.01 | -0.103 | 5.90 | all |
| UGC09133 | 53 | 864.63 | 2.20 | 1.82 | 208.76 | -0.051 | 6.01 | all |
| UGC05918 | 46 | 24.94 | 2.00 | 1.66 | 1.48 | -0.063 | 6.29 | all |
| UGCA444 | 78 | 22.74 | 1.97 | 1.63 | 3.97 | +0.000 | 6.33 | all,i60,faint,gasrich,gasrich_faint |
| NGC6503 | 74 | 398.87 | 1.93 | 1.59 | 105.01 | +0.044 | 6.40 | all,i60 |
| UGC05716 | 54 | 90.54 | 1.92 | 1.59 | 5.36 | -0.050 | 6.39 | all |
| NGC0289 | 46 | 69.96 | 1.81 | 1.50 | 73.82 | -0.122 | 6.57 | all |
| UGCA442 | 64 | 116.10 | 1.80 | 1.49 | 4.00 | +0.062 | 6.47 | all,i60,gasrich,gasrich_faint |
| DDO170 | 66 | 73.93 | 1.77 | 1.47 | 2.94 | -0.179 | 6.59 | all,i60,faint,gasrich,gasrich_faint |
| UGC05005 | 41 | 65.59 | 1.76 | 1.46 | 5.20 | -0.091 | 6.65 | all |
| NGC3109 | 70 | 140.87 | 1.73 | 1.43 | 2.54 | +0.153 | 6.72 | all,i60,gasrich,gasrich_faint |
| UGC08490 | 50 | 576.54 | 1.71 | 1.42 | 28.09 | +0.085 | 6.76 | all |
| DDO161 | 70 | 169.37 | 1.64 | 1.36 | 6.54 | -0.156 | 6.89 | all,i60,gasrich,gasrich_faint |
| NGC3769 | 70 | 160.26 | 1.50 | 1.24 | 65.83 | -0.069 | 7.15 | all,i60 |
| NGC1003 | 67 | 1345.33 | 1.33 | 1.10 | 26.27 | -0.002 | 7.58 | all,i60,gasrich |
| NGC2915 | 56 | 313.93 | 1.28 | 1.06 | 48.82 | +0.250 | 7.74 | all |
| D631-7 | 59 | 115.04 | 1.22 | 1.01 | 6.98 | +0.074 | 7.87 | all |
| DDO154 | 64 | 71.26 | 1.22 | 1.01 | 5.60 | -0.010 | 7.87 | all,i60,faint,gasrich,gasrich_faint |
| UGC00128 | 57 | 88.89 | 0.82 | 0.68 | 5.10 | -0.022 | 9.49 | all |
| D564-8 | 63 | 21.13 | 0.75 | 0.62 | 1.43 | -0.167 | 9.82 | all,i60,faint,gasrich,gasrich_faint |
| NGC3741 | 70 | 143.49 | 0.68 | 0.56 | 8.46 | +0.107 | 10.38 | all,i60,gasrich,gasrich_faint |

### T3. SPARC's faint quartile (i >= 60, SBd <= 25th percentile), n = 17

| name | i | SBd | q can | q alt | q(R_disk) can | D can | D alt | nu |
|---|---|---|---|---|---|---|---|---|
| NGC5005 | 68 | 96.57 | 94.76 | 78.41 | 116.47 | +0.035 | +0.014 | 1.47 |
| UGC08837 | 80 | 77.42 | 4.84 | 4.00 | 3.50 | -0.190 | -0.226 | 4.25 |
| DDO168 | 63 | 92.22 | 4.12 | 3.41 | 10.36 | -0.014 | -0.051 | 4.54 |
| F571-8 | 85 | 87.26 | 4.10 | 3.40 | 36.79 | +0.311 | +0.275 | 4.43 |
| UGC07559 | 61 | 55.06 | 3.54 | 2.93 | 4.15 | -0.223 | -0.260 | 4.87 |
| UGC05764 | 60 | 33.79 | 3.35 | 2.77 | 3.32 | +0.051 | +0.014 | 4.97 |
| CamB | 65 | 66.20 | 2.80 | 2.32 | 3.73 | -0.522 | -0.559 | 5.34 |
| F583-1 | 63 | 60.93 | 2.58 | 2.14 | 1.73 | -0.068 | -0.106 | 5.60 |
| UGC00891 | 60 | 113.98 | 2.55 | 2.11 | 4.30 | -0.013 | -0.050 | 5.54 |
| F565-V2 | 60 | 40.26 | 2.45 | 2.03 | 2.23 | +0.129 | +0.091 | 5.74 |
| UGC07577 | 63 | 54.55 | 2.37 | 1.96 | 2.47 | -0.552 | -0.589 | 5.82 |
| UGC07125 | 90 | 103.00 | 2.35 | 1.95 | 6.67 | -0.384 | -0.421 | 5.81 |
| IC2574 | 75 | 80.32 | 2.28 | 1.89 | 1.99 | -0.119 | -0.156 | 5.93 |
| UGCA444 | 78 | 22.74 | 1.97 | 1.63 | 3.97 | +0.000 | -0.038 | 6.33 |
| DDO170 | 66 | 73.93 | 1.77 | 1.47 | 2.94 | -0.179 | -0.217 | 6.59 |
| DDO154 | 64 | 71.26 | 1.22 | 1.01 | 5.60 | -0.010 | -0.049 | 7.87 |
| D564-8 | 63 | 21.13 | 0.75 | 0.62 | 1.43 | -0.167 | -0.206 | 9.82 |

### T4a. Monotone per-n scan, canonical

| n | q* | S(WB) | S(105) | D(105) | S(faint) | D(faint) | S(dwarf) | worst/allowance |
|---|---|---|---|---|---|---|---|---|
| 1.00 | 3.321 | 0.0363 | 0.3423 | -0.2504 | 0.4340 | +0.1762 | 0.7494 | 1.51 |
| 1.50 | 2.455 | 0.0114 | 0.3714 | -0.2477 | 0.5137 | +0.1450 | 0.8905 | 1.50 |
| 2.00 | 2.013 | 0.0038 | 0.4245 | -0.2573 | 0.6154 | +0.0928 | 0.9605 | 1.58 |
| 3.00 | 1.693 | 0.0004 | 0.5154 | -0.2580 | 0.7727 | +0.0349 | 0.9951 | 1.61 |
| 3.67 | 1.679 | 0.0001 | 0.5267 | -0.2601 | 0.8218 | +0.0299 | 0.9985 | 1.61 |
| 4.00 | 1.664 | 0.0000 | 0.5377 | -0.2581 | 0.8456 | +0.0223 | 0.9992 | 1.61 |
| 6.00 | 1.54 | 0.0000 | 0.6666 | -0.2606 | 0.9533 | -0.0135 | 1.0000 | 1.61 |
| 8.00 | 1.608 | 0.0000 | 0.6408 | -0.2502 | 0.9753 | -0.0142 | 1.0000 | 1.61 |
| 12.00 | 1.527 | 0.0000 | 0.8160 | -0.2513 | 0.9978 | -0.0144 | 1.0000 | 1.61 |
| 16.00 | 1.488 | 0.0000 | 0.9169 | -0.2525 | 0.9998 | -0.0144 | 1.0000 | 1.61 |
| 32.00 | 1.437 | 0.0000 | 0.9973 | -0.2401 | 1.0000 | -0.0144 | 1.0000 | 1.61 |
| 64.00 | 1.413 | 0.0000 | 1.0000 | -0.2401 | 1.0000 | -0.0144 | 1.0000 | 1.61 |
| 128.00 | 1.4 | 0.0000 | 1.0000 | -0.2350 | 1.0000 | -0.0144 | 1.0000 | 1.61 |
| 400.00 | 1.4 | 0.0000 | 1.0000 | -0.2229 | 1.0000 | -0.0144 | 1.0000 | 1.61 |

### T4b. Monotone per-n scan, alt

| n | q* | S(WB) | S(105) | D(105) | S(faint) | D(faint) | S(dwarf) | worst/allowance |
|---|---|---|---|---|---|---|---|---|
| 1.00 | 2.943 | 0.0407 | 0.3271 | -0.2621 | 0.4172 | +0.1580 | 0.7363 | 1.64 |
| 1.50 | 2.013 | 0.0152 | 0.3746 | -0.2759 | 0.5171 | +0.1117 | 0.8919 | 1.76 |
| 2.00 | 1.708 | 0.0053 | 0.4122 | -0.2863 | 0.6034 | +0.0654 | 0.9586 | 1.86 |
| 3.00 | 1.388 | 0.0007 | 0.5223 | -0.2905 | 0.7775 | +0.0014 | 0.9952 | 1.91 |
| 3.67 | 1.4 | 0.0001 | 0.5194 | -0.2909 | 0.8174 | +0.0005 | 0.9985 | 1.92 |
| 4.00 | 1.376 | 0.0001 | 0.5383 | -0.2890 | 0.8459 | -0.0121 | 0.9992 | 1.92 |
| 6.00 | 1.296 | 0.0000 | 0.6440 | -0.2911 | 0.9487 | -0.0497 | 1.0000 | 1.92 |
| 8.00 | 1.33 | 0.0000 | 0.6418 | -0.2778 | 0.9754 | -0.0505 | 1.0000 | 1.92 |
| 12.00 | 1.263 | 0.0000 | 0.8171 | -0.2794 | 0.9979 | -0.0507 | 1.0000 | 1.92 |
| 16.00 | 1.23 | 0.0000 | 0.9176 | -0.2811 | 0.9998 | -0.0507 | 1.0000 | 1.92 |
| 32.00 | 1.189 | 0.0000 | 0.9973 | -0.2753 | 1.0000 | -0.0507 | 1.0000 | 1.92 |
| 64.00 | 1.168 | 0.0000 | 1.0000 | -0.2656 | 1.0000 | -0.0507 | 1.0000 | 1.92 |
| 128.00 | 1.158 | 0.0000 | 1.0000 | -0.2753 | 1.0000 | -0.0507 | 1.0000 | 1.92 |
| 400.00 | 1.158 | 0.0000 | 1.0000 | -0.2606 | 1.0000 | -0.0507 | 1.0000 | 1.92 |

### T5a. Band-pass per-n scan, canonical

| n | q1 | q2 | S(WB) | S(105) | D(105) | S(faint) | D(faint) | S(dwarf) | S(Pal4 core) | worst |
|---|---|---|---|---|---|---|---|---|---|---|
| 2.0 | 3 | 9.487 | 0.0017 | 0.0080 | +0.1672 | 0.0281 | +0.6193 | 0.4373 | 0.5097 | 4.63 |
| 4.0 | 0.09985 | 8.595 | 0.7104 | 0.0016 | +0.1713 | 0.0076 | +0.6439 | 0.3596 | 0.5626 | 5.40 |
| 6.0 | 0.1067 | 8.595 | 0.7203 | 0.0001 | +0.1837 | 0.0007 | +0.6535 | 0.2961 | 0.5932 | 6.04 |
| 8.0 | 3 | 9.03 | 0.0000 | 0.0000 | +0.1902 | 0.0000 | +0.6543 | 0.3187 | 0.7102 | 6.60 |
| 12.0 | 3 | 9.03 | 0.0000 | 0.0000 | +0.1902 | 0.0000 | +0.6543 | 0.2424 | 0.7936 | 7.44 |
| 16.0 | 3 | 9.03 | 0.0000 | 0.0000 | +0.1902 | 0.0000 | +0.6543 | 0.1796 | 0.8576 | 8.08 |
| 24.0 | 0.001 | 8.595 | 1.0000 | 0.0000 | +0.1902 | 0.0000 | +0.6543 | 0.0304 | 0.8189 | 8.70 |
| 32.0 | 0.001 | 8.595 | 1.0000 | 0.0000 | +0.1902 | 0.0000 | +0.6543 | 0.0098 | 0.8821 | 8.90 |
| 48.0 | 0.001 | 8.182 | 1.0000 | 0.0000 | +0.1902 | 0.0000 | +0.6543 | 0.0001 | 0.6570 | 9.00 |

### T5b. Band-pass per-n scan, alt

| n | q1 | q2 | S(WB) | S(105) | D(105) | S(faint) | D(faint) | S(dwarf) | S(Pal4 core) | worst |
|---|---|---|---|---|---|---|---|---|---|---|
| 2.0 | 3 | 8.595 | 0.0017 | 0.0050 | +0.1692 | 0.0187 | +0.6256 | 0.4611 | 0.4942 | 4.44 |
| 4.0 | 3 | 7.788 | 0.0000 | 0.0001 | +0.1784 | 0.0010 | +0.6532 | 0.4388 | 0.5396 | 4.90 |
| 6.0 | 3 | 7.788 | 0.0000 | 0.0000 | +0.1902 | 0.0000 | +0.6543 | 0.4193 | 0.5785 | 5.29 |
| 8.0 | 3 | 7.788 | 0.0000 | 0.0000 | +0.1902 | 0.0000 | +0.6543 | 0.3943 | 0.6070 | 5.57 |
| 12.0 | 3 | 7.788 | 0.0000 | 0.0000 | +0.1902 | 0.0000 | +0.6543 | 0.3445 | 0.6581 | 6.08 |
| 16.0 | 3 | 7.788 | 0.0000 | 0.0000 | +0.1902 | 0.0000 | +0.6543 | 0.2979 | 0.7054 | 6.55 |
| 24.0 | 3 | 7.788 | 0.0000 | 0.0000 | +0.1902 | 0.0000 | +0.6543 | 0.2165 | 0.7875 | 7.38 |
| 32.0 | 3 | 7.788 | 0.0000 | 0.0000 | +0.1902 | 0.0000 | +0.6543 | 0.1525 | 0.8515 | 8.02 |
| 48.0 | 0.001 | 7.788 | 1.0000 | 0.0000 | +0.1902 | 0.0000 | +0.6543 | 0.0709 | 0.9321 | 8.82 |

