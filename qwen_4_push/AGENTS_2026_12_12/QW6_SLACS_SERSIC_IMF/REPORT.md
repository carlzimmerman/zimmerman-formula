# QW6_SLACS_SERSIC_IMF · REPORT

Lane `qwen_4_push/AGENTS_2026_12_12/QW6_SLACS_SERSIC_IMF/`. Frozen criteria: `FROZEN_CRITERIA.md`, commit
`45ba1f1648`, committed alone before any script, number or `.out` existed in the folder. Branch `main`;
pathspec commits only. Runs of record: `scripts/qw6ssi_solve.py` → `QW6SSI_SOLVE.out`;
`scripts/qw6ssi_lens.py` → `QW6SSI_LENS.out`; `scripts/qw6ssi_controls.py` → `QW6SSI_CONTROLS.out`;
`scripts/qw6ssi_twins.py` → `QW6SSI_TWINS.out`; `scripts/qw6ssi_merge.py` → `QW6SSI_MERGE.out` and
`QW6_SLACS_SERSIC_IMF_results.json`. Departures D1-D10 in `DEPARTURES.md`; inputs pinned in `SOURCES.md`.

Information only: this lane adopts nothing, changes no gate word, edits no record file. kappa = 1/2, the share
5.41 and L* stay FITTED. Footings never pooled (canonical `a0 = 9.3603e-11`, alt `a0 = 1.1312e-10 m/s^2`),
IMFs never pooled, arms never pooled. No network; no fabricated number; every value below is printed by the
committed scripts.

## 1 · The word

**PARTIAL.** The extended baryon **does** escape the structural obstruction it was dispatched to test, and it
**does** move the graded number by a large factor — but it does **not** reach the clause's target. In numbers:

- **The `c4 < 0` no-go is escaped, exactly.** For any baryon profile with inner 3-D slope `gamma < 1`
  (a finite-density core is `gamma = 0`; a Sersic `n` has `gamma = 1 - 1/n`), the induced charge has
  `Q = sqrt(beta_3) u^(1+s/2)(1 + O(u^(s-2)))` with `s = 3 - gamma > 2`, so `Q = o(u^2)`: **`q2 = 0` and
  `c4 = 0` identically** (sympy literal zero, `C0`). The record's point-baryon cusp (`q2 = 1`,
  `c4 = -eta^2 q2/(4(1-q2)) < 0`) is gone. **But** the Hernquist profile sits exactly on the marginal
  `gamma = 1` boundary and does **not** escape (`q2 = 1/a_u = 4.399 > 1`, so `|p|` exits the record's domain
  at the origin).
- **The carrier still does not exist.** On the derived charge (`Q > 0` everywhere, `Q(0) = 0`), the record's
  `F[C,Q]` carrier has **NO SOLUTION** in the frozen Dirichlet class `C(0) = C(3.5 x_ta) = 0`,
  `rho >= 0` on `(0, x_ta]`: **all 60 scanned `c3` (1e-4 .. 3e2) on all 16 configurations exit the `|p| < 1`
  domain** at `u_exit = 0.00333 .. 3.35` (0.06-60 kpc), and the positivity requirement up to `x_ta` would
  need `c3 >= 44.58` (canonical) / 35.36 (alt), which is far outside the `|p| < 1` window. The quantitative
  reason is exact: the derived charge **nearly saturates the record's polarization domain on its own** —
  `max Q/u^2 = 0.9793` at `u = 0.0101` (r = 0.185 kpc) canonical, 0.9751 alt — so the carrier has almost no
  room to move. The record's `q2 <= 0` central **hole** is therefore not a construction choice: it is
  **required**.
- **`f_DM(<R_E)` rises by a large factor and stops well short.** With the frozen family (`n = 2.5, 4, 6`,
  Hernquist) the Salpeter median is **19.932%** canonical / **22.365%** alt (best member `n = 2.5`) against
  the datum **31.0%**; Chabrier is **27.606%** / **30.478%** against **60.5%**. The member's own
  `f_DM(<R_E)` was 1.096%/1.142%, so the extended baryon multiplies it by **23-34x** — and still misses by
  11.1 / 8.6 points (Salpeter) and 32.9 / 30.0 points (Chabrier).
- **The `20%` Salpeter bar is met only by the contraction arm.** Arm S misses it on the canonical footing by
  **0.068 points** (19.932% vs 20.000%) and passes on alt; **arm AC passes on both footings**
  (23.278-25.033% canonical, 25.406-26.913% alt, `z_form = 2/3/4`). The **identity target 60.57% is not met
  by any arm**: the largest Chabrier value in the lane is **32.909%** (AC, alt, z = 4), **27.66 points short**.
- **The identity test itself fails on content.** The data satisfy the identity to **0.0007** — `60.5%` and
  `1-(1-0.310)/1.75 = 60.5714%` are the same number, so the clause demands **one** target (≈60%, equivalently
  ≈31% Salpeter), not three. The theory's own two predictions do **not** satisfy it:
  `f_Chabrier - (1-(1-f_Salpeter)/1.75)` = **-0.2632 .. -0.2775**, because the record's law's dark mass scales
  with the baryon mass (`M_dark ~ sqrt(M_b)` in the deep-MOND regime), so it does **not** have the
  `alpha_IMF = 1.75` covariance the observed identity encodes.

**Not claimed, and it would not move the gate word even if it were:** this lane covers the SLACS half of
`G10c` only. `QW6_GATE_SCOPE` (`fca8f30938`) verified `G10c`'s deciding numbers as the **HUD** endpoints
(0.185/0.223 dex deficits, 0.322/0.359 medians) and recorded SLACS as "a different test"; the LSB clause is
untouched here. So even a full escape on SLACS would not move `G10c`'s word.

## 2 · What was computed (the frozen four)

1. the **extended baryon profile family** — exact deprojected Sersic (`n = 2.5, 4, 6`; `n = 1` diagnostic,
   D3) and Hernquist (`a = R_e/1.8153`), `R_e = Re(V)` per lens, `M_b` from the table (`logMc`/`logMs`), no
   fitted concentration, normalization or central density (D1);
2. the **charge the record's own law induces** on it,
   `T = mu_b/2 + sqrt(mu_b^2/4 + mu_b u^2)`, `Q = T - mu_b` — a *derived* profile, not a construction choice;
3. the **`F[C,Q]` solve** — constant-`mu` (MKV1 198/Mpc) and the N1 `mu_eff(rho_c)` arm, spherical, plus the
   **adiabatic-contraction arm** (Mo-Mao-White, `z_form = 2/3/4`, `R_e,i = R_e,f (1+z)`) as a SEPARATE arm;
4. **`f_DM(<R_E)` for all 70 SLACS lenses**, per footing, per IMF, per arm, graded against Salpeter 31.0%,
   Chabrier 60.5% and the IMF identity 60.5714%.

Per lens: `r_M = sqrt(G M_b/a0)`, `u_E = R_E/r_M`, `R_e/r_M` from the table, the charge capped at the record's
`X` (`59.4861` canonical / `59.5029` alt) and truncated at `sqrt(X(X+1))` exactly as QW5's `law_profile`, and

    f_DM(<R_E) = M_dark,cyl(<R_E) / [ M_bar,cyl(<R_E) + M_dark,cyl(<R_E) ],

both aperture masses from the record's spherical projection (`M(<u_R) + Int_{u_R}^{U} dM/du [1-sqrt(1-(u_R/u)^2)] du`).
The baryon is **not** a point: `M_bar,cyl(<R_E)/M_b` = 0.3372 at the median lens (vs 1 for a point mass).

## 3 · The structural result (PROVED, and then the residual)

**The lemma (`C0`, sympy literal zeros).** `C = c3 u^3 + c4 u^4` inserted into
`C_uu - 2C_u/u = -eta^2 q2 u^2/(1-|q2|)` gives `4 c4 u^2 = -eta^2 q2 u^2/(1-|q2|)`, i.e.
**`c4 = -eta^2 q2/(4(1-|q2|))`**: negative for every `0 < q2 < 1`, zero iff `q2 = 0`. The induced charge of a
`gamma < 1` profile has `q2 = 0` exactly (the series coefficient of `u^2` is literally 0, `C0(ii)`), so
`c4 = 0` identically and `rho(0+) = 3c3/(4 pi) > 0` is available. `S1` prints the numerical check:
`Q/u^2 -> 0` at `1e-3, 1e-2, 1e-1 u_E` for every Sersic `n` (e.g. `2.01e-143, 2.01e-145` then 0.974 — the
table's floor and the approach), and for Hernquist `Q/u^2 -> 1/a_u = 4.399 > 1`.

**The carrier (`S2`).** 16 configurations (`n4/n2p5/n6/hern` x canonical/alt x the median lens / the QW5 cell
`10.75`), 60 `c3` each. **`n_ok = 0` everywhere: every run exits `|p| = 1`** at `u_exit = 0.00333 .. 3.35`
(`0.06-60 kpc`). No `c3` reaches `3.5 x_ta`, none turns over at `u_z >= x_ta`, none satisfies `C(U) = 0`. The
residual is quantified in `S2b`:

| footing | `eta` | `Int_0^{x_ta} W'(Q/u^2) du` | `c3` needed for positivity | `max Q/u^2` | at `u` (r) | `Q(x_ta)` | `x_ta^2` |
|---|---|---|---|---|---|---|---|
| canonical | 3.6156 | **10.2306** | **>= 44.58** | **0.97925** | 0.01011 (0.185 kpc) | 88.565 | 7932.4 |
| alt | 3.2889 | **9.8060** | **>= 35.36** | **0.97513** | 0.01114 (0.185 kpc) | 97.420 | 9588.1 |

The mechanism: F's flux `F = C_u/(eta^2 u^2)` obeys `F' = -W'(p)` (`C0(iv)`), so with `p > 0` almost
everywhere the carrier's density must turn over; the turnover `u_z` lands at `0.003-0.06 x_ta` (0.1-1.3 kpc)
for every `c3` that stays in the domain, and the `c3` that would hold positivity to `x_ta` (`>= 44.58`) exits
`|p| < 1` at `u ~ 0.02`. **The record's central charge HOLE is required, not chosen.** That is the exact
residual of the `F[C,Q]` half.

**The N1 arm (`S3`, D8).** `eta_eff^2 = eta^2 rho_c/rho_c(0+)`: every scanned `c3` reaches `3.5 x_ta` with
`rho > 0` and **`u_z = inf`** (the carrier never turns over), `max|p|` = 0.9709-0.9792, but **`C(U) > 0`**
(5.78e-2, 5.86e-1, 6.69, 1.003e3 canonical; 1.11, 11.5, 166 alt), so the outer Dirichlet condition is never
met. No root; reported, not graded.

## 4 · `f_DM(<R_E)`: the numbers, per target, per arm, per footing

70-lens medians (16-84 in parentheses). `M_pred/M_E` is SLX1's second column. **Arm S, the frozen family**:

| profile | footing | IMF | f_DM | M_pred/M_E | target | gap [pts] | word |
|---|---|---|---|---|---|---|---|
| n2.5 | canonical | Chabrier | 0.27606 (0.2269-0.3348) | 0.4406 | 0.605 | **-32.89** | GAP |
| n2.5 | canonical | Salpeter | **0.19932** (0.1584-0.2476) | 0.7054 | 0.310 | -11.07 | GAP |
| n2.5 | alt | Chabrier | 0.30478 (0.2530-0.3655) | 0.4591 | 0.605 | -30.02 | GAP |
| n2.5 | alt | Salpeter | **0.22365** (0.1793-0.2750) | 0.7283 | 0.310 | -8.63 | GAP |
| n4 | canonical | Chabrier | 0.25255 (0.2104-0.2986) | 0.4884 | 0.605 | -35.25 | GAP |
| n4 | canonical | Salpeter | 0.17759 (0.1460-0.2197) | 0.7823 | 0.310 | -13.24 | GAP |
| n4 | alt | Chabrier | 0.28005 (0.2354-0.3281) | 0.5081 | 0.605 | -32.50 | GAP |
| n4 | alt | Salpeter | 0.20016 (0.1657-0.2454) | 0.8062 | 0.310 | -10.98 | GAP |
| n6 | canonical | Chabrier | 0.23471 (0.1948-0.2858) | 0.5169 | 0.605 | -37.03 | GAP |
| n6 | canonical | Salpeter | 0.16511 (0.1351-0.2062) | 0.8342 | 0.310 | -14.49 | GAP |
| n6 | alt | Chabrier | 0.26113 (0.2186-0.3148) | 0.5363 | 0.605 | -34.39 | GAP |
| n6 | alt | Salpeter | 0.18654 (0.1537-0.2309) | 0.8598 | 0.310 | -12.35 | GAP |
| Hernquist | canonical | Chabrier | 0.26050 (0.2130-0.3119) | 0.4707 | 0.605 | -34.45 | GAP |
| Hernquist | canonical | Salpeter | 0.18486 (0.1480-0.2301) | 0.7543 | 0.310 | -12.51 | GAP |
| Hernquist | alt | Chabrier | 0.28844 (0.2382-0.3418) | 0.4892 | 0.605 | -31.66 | GAP |
| Hernquist | alt | Salpeter | 0.20805 (0.1679-0.2565) | 0.7770 | 0.310 | -10.20 | GAP |

(`n = 1`, diagnostic only, D3: 32.674% / 23.999% canonical and 35.740% / 26.722% alt.)

**Arm AC (n = 4, SEPARATE, never pooled):**

| footing | IMF | `z_form` | f_DM | M_pred/M_E | gap [pts] |
|---|---|---|---|---|---|
| canonical | Chabrier | 2 / 3 / 4 | 0.29928 / 0.30598 / **0.30929** | 0.520 / 0.525 / 0.528 | -30.57 / -29.90 / **-29.57** |
| canonical | Salpeter | 2 / 3 / 4 | **0.23278** / 0.24366 / 0.25033 | 0.836 / 0.847 / 0.854 | -7.72 / -6.63 / -5.97 |
| alt | Chabrier | 2 / 3 / 4 | 0.32234 / 0.32753 / **0.32909** | 0.538 / 0.542 / 0.544 | -28.27 / -27.75 / **-27.59** |
| alt | Salpeter | 2 / 3 / 4 | **0.25406** / 0.26375 / 0.26913 | 0.861 / 0.872 / 0.878 | -5.59 / -4.63 / -4.09 |

The contraction lifts the dark aperture mass by **1.22-1.52x** over arm S at the same aperture
(`ratio_to_spherical`), i.e. +4.2 to +7.3 points of `f_DM`: monotone in `z_form`, larger in Salpeter
(`1.38-1.52` canonical) than Chabrier (`1.26-1.32`).

**Arm R (DIAGNOSTIC, not a prediction):** the record's own fitted phantom `Mph` in the *extended*-baryon
denominator gives 0.27416 (canonical Chabrier), 0.19042 (canonical Salpeter), 0.30567 (alt Chabrier),
0.21582 (alt Salpeter). This is what the estimator systematic alone buys (QW5's point-baryon reading was
10.27% / 6.71% / 11.77% / 7.76%): replacing the point baryon by `M_bar,cyl(<R_E)/M_b = 0.337` multiplies the
number by ~1.8, and it still misses the data. **No reading of the record's own charge reaches 31%/60.5%.**

## 5 · The targets, and which one the clause demands

- **Salpeter 31.0%** and **Chabrier 60.5%** are the two frozen data medians (the same 70 lenses, two IMFs).
- **The identity:** `1 - (1-0.310)/1.75 = 0.6057142857`. Derivation: one lensing mass `M_E` per lens, so
  `f_* = M_*(<R_E)/M_E` and `f_DM = 1 - f_*`; the Salpeter normalization is `alpha_IMF = 1.75` times the
  Chabrier one, so `f_*,Chabrier = f_*,Salpeter/1.75` and `f_DM,Chabrier = 1 - (1-f_DM,Salpeter)/1.75`.
  **Premise: `alpha_IMF = 1.75`** (the task's value; the table's own `F_s/F_c` median is 1.7664).
- **Which target the clause actually demands: one, not three.** Measured: the data's own
  `f_DM,Chabrier` is 0.60500 and the identity value is 0.60571 — they agree to **0.0007**. So `G10c`'s
  Chabrier 60.5% *is* the Salpeter 31.0% restated under `alpha = 1.75`; the physical demand is a single number,
  `f_DM(<R_E) ~ 60%` Chabrier = `~ 31%` Salpeter. **The lane's own two predictions do not satisfy the
  identity**: residual `f_Chabrier - (1-(1-f_Salpeter)/1.75)` = **-0.2775** (S n4 canonical), **-0.2629**
  (S n4 alt), **-0.2623** (AC z4 canonical), **-0.2533** (AC z4 alt) — all **INCONSISTENT** by the frozen
  `0.05` band. The cause is stated in section 1: the law's `M_dark` is not IMF-independent.

## 6 · Controls and twins

| control | measured | threshold | verdict |
|---|---|---|---|
| A1 estimator on QW5's stored member, `mu_b == 1` | worst 5.86e-7 over 4 cells x 3 variants | 2e-6 (D4) | **PASS 4/4** |
| A2 law limit, `Q == Mph` | worst 1.28e-6 over 4 cells | 2e-6 (D4) | **PASS 4/4** |
| A3 profile quality | `mu(inf)-1 = 0`, `min rho >= 0`, `|I_proj/I-1| <= 7.77e-16`, Hernquist 0.5 to 1e-12 | 1e-10 / 1e-6 | **PASS 5/5** |
| A4 SLX1 reproduction (n = 4, `Re(V)`) | median 0.25255 / 0.17759 / 0.28005 / 0.20016 vs SLX1 0.25228 / 0.17735 / 0.27984 / 0.19993; `M_pred/M_E` 0.550 / 0.880 / 0.571 / 0.906 | 1.5 pts | **PASS 4/4** (diff +0.0002 .. +0.0003) |
| A5 projection | worst 2.05e-10 at 30/100/300 kpc, both footings | 1e-9 | **PASS** |
| A6 data read | sha256 MATCH, N = 70, 0.60500 / 0.31000, M_E +0.0007 dex / 0.0032 dex | as frozen | **PASS** |
| A7 `f_DM` `eta`-independent | `|f(a)-f(b)| = 0.0`, estimator has no `eta` argument | 1e-12 | **PASS** |
| A8 G10a bound | `mu_b == 1` exact; `|g_ext/g_point-1| = 0.0436` at `3 R_e` | 0.05 at `3 R_e` | **PASS** (but see D7: -0.4987 at `1 R_e`; full SPARC run NOT EVALUATED) |
| twins T1-T5 | all five fire on content | each must fail | **5/5 CAUGHT** |
| twin controls C1-C8 | all eight pass | each must pass | **8/8 PASS** |

The `QW6SSI_CONTROLS.out` capture records **21 control rows, 0 failed** (A1 x4 cells, A2 x4, A3 x5, A4 x4,
A5, A6, A7, A8); every row is carried into `QW6_SLACS_SERSIC_IMF_results.json` under `controls`.

The twins' firing quantities: **T1** point mass `M_bar,cyl/M_b = 1.000000` (gate `<= 0.90`) and
`f_DM = 0.112654` (the point limit); **T2** `z_form = 0` gives `M_dark,AC/M_dark,S = 0.999999` against the
`1.10` gate (`z_form = 4` gives 1.518399); **T3** mixed-IMF difference **7.29 points**; **T4**
`|(mu_b+C)-(mu_b+Q)| = 88.565466` at `x_ta`; **T5** the cusp gives `q2 = 0.999900` and
`c4 = -3.422e12`.

## 7 · The frozen verdict, in full

The verdict is computed on the most favourable member of the frozen family, so that a NO-GO would be a
statement about the family and not about one profile choice. It is **PARTIAL**, for these exact reasons:

| test | result | numbers |
|---|---|---|
| Salpeter `>= 20%` on **both** footings, arm S | **NOT met** | best member `n = 2.5`: 19.932% canonical (**0.068 points short**), 22.365% alt |
| Salpeter `>= 20%` on **both** footings, arm AC | **MET** | 23.278-25.033% canonical, 25.406-26.913% alt |
| Salpeter 31.0% (the datum) | **NOT met** by any arm | best 26.913% (AC, alt, z = 4): **4.09 points short**, ratio 0.868 |
| Chabrier 60.5% (the datum) | **NOT met** by any arm | best 32.909% (AC, alt, z = 4): **27.59 points short**, ratio 0.544 |
| identity 60.5714% (the Chabrier form of 31.0%) | **NOT met** by any arm | same 32.909%: **27.66 points short** |
| the theory's own IMF covariance vs the identity | **INCONSISTENT** | residual -0.2533 .. -0.2775 (band 0.05) |
| the structural `c4 < 0` no-go | **ESCAPED (PROVED)** | `q2 = 0`, `c4 = 0` identically for `gamma < 1`; Hernquist marginal (`q2 = 4.399`) |
| the `F[C,Q]` carrier on the derived charge | **NO SOLUTION** | all 60x16 runs exit `|p|<1` at 0.00333-3.35; `c3 >= 44.58` needed vs `|p|` exit at `c3 ~ 6` |

So: **PARTIAL — the Salpeter 20% bar is met (contraction arm, both footings; spherical arm alt only, and
canonical by 0.068 points), the structural origin obstruction is escaped exactly, but the identity target
(60.57% Chabrier = 31.0% Salpeter) is not met by any arm** — the lane's largest Chabrier value is 32.909%,
27.66 points short, and the law's own IMF covariance is inconsistent with the identity by 0.25-0.28.

The physical factor that would be needed: `f_DM,Chabrier = 60.5%` requires `M_dark,cyl(<R_E) = 1.53 M_*,cyl`,
i.e. the dark aperture mass must grow from 0.490 to 1.53 `M_*,cyl`, a factor **3.13x** over the best arm.
No member of the declared family — and no adiabatic contraction in its standard (maximal) form — supplies it.

## 8 · Hypotheses and what is not claimed

Used: the record's law and `F[C,Q]` (`THEORY.md`), the RGK1 node parameters (`x_ta`, `eta`, `X`, `r_M`), MKV1's
`mu = 198/Mpc`, the record's projection and geometry (`QW5_MEMBER_VS_LENS` `19349cbf6b`, `SRH1R`
`d74922437a`), the committed Auger+2009 table, SLX1's registered medians (`5ae71b2c0d`), the exact
deprojection (D1), the `gamma < 1` lemma (D2), the AC prescription (Mo-Mao-White with `R_e,i = R_e,f (1+z)`,
a named hypothesis), the N1 `mu_eff^2 ~ rho_c` form normalised at the origin.

Not claimed: any formation history beyond the AC remap; any global minimisation over `Q` (the record fixes
`Q`); any cluster-mass or X-COP number (not computed here); any finite-aperture, ellipticity or
non-spherical correction; any `a0(z)` evolution (D9); any full SPARC/G10a re-run (D7, NOT EVALUATED); any
statement below the MKV1 stiffness; any change to a gate word; any adoption.

## 9 · Open steps, named for the next wave

1. **The central charge deficit is required, not chosen.** The `F[C,Q]` carrier exists only if `Q` has a
   central hole (`q2 <= 0`); the derived law charge does not. A member that keeps the derived charge would
   need either a different `W` (a bounded `|p|` domain that does not saturate at 0.98) or a carrier class
   with `C > Q` over a finite inner interval and `|p|` bounded away from 1. That is the single largest
   structural question this lane leaves.
2. **The IMF covariance of the law.** The identity residual (-0.25 .. -0.28) is a *prediction* of the law, not
   a fit: `M_dark` scales with `M_b`. A theory whose dark mass is IMF-independent would satisfy the identity
   automatically. Which of the two the record intends is an owner-level question.
3. **The `4.6x` dark-mass factor.** No profile in the family and no standard AC supplies it; a
   core-concentrated cold component (`CCC1` `97a08d0ad6`) or a second field with a sub-baryon range is the
   named alternative, and neither is in this record's action.
4. **The AC arm's `a0(z)` and size-evolution slope.** `gamma = 1` is a standard but free choice; `a0(z)` is
   not applied (D9). Both would move the AC range by less than its 16-84 width but are not closed.
5. **G10a.** The extended-baryon law changes `g` by -15.6% at `2 R_e` and -4.4% at `3 R_e` for a SPARC-like
   exponential profile; the full SPARC rotation-curve refit is NOT EVALUATED and is the honest next test.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
