# QW8_G2_SCREEN · REPORT — NO-SCREEN, and the two lines that close it

Lane QW8_G2_SCREEN (pillar 31), qwen_4_push wave 2026-12-12. Frozen criteria `FROZEN_CRITERIA.md`, commit
**`e52124b239`**, committed **alone** before any script, number, capture or results JSON existed in this folder.
Branch `main`; pathspec commits only; every record file and every other lane read-only; no network.

**Information only: adopts nothing, changes no gate word.** `kappa = 1/2`, the share `5.41` and `L*` are
**FITTED**. Footings never pooled: canonical `a0 = 9.3603e-11`, alt `a0 = 1.1312e-10 m/s^2`.

---

## 1 · The verdict

**NO-SCREEN.** No member of any frozen family satisfies G2 ∧ G6 ∧ G1 ∧ G3 ∧ G8 ∧ G10a/G12 ∧ SFR1 on **both**
footings: **0 admissible of 4,797 graded members** (`qw8_scan.out`; the ledger's per-check census is
`qw8_ledger.out`). No member even reached the G2 evaluation, because the five cheaper checks already exclude
every one of them. (The analytic corner of section 5 lies outside the frozen grid and is graded separately, with
the same criteria.)

**Printed beside the word, because it is what the next wave needs:** a two-invariant screen **does exist** that
satisfies **every one of those constraints except two** — G6, G10a, G1, G3, G12 and G8 all pass on both footings
at the EFE-notch corner (`qw8_corner.out`). The two lines it fails are **G2** and **SFR1**, each with its number:

| line | the corner member's number | the record's line | margin |
|---|---|---|---|
| G2 bins chi2 | **17.868** canonical / **19.517** alt | 14.067 | 1.27x / 1.39x the line |
| G2 S4 (Arm-A pooled) | **1.186875** / **1.243750** | 1.1614-1.1814 / 1.1917-1.2267 | +0.0055 / +0.0171 above the top |
| G2 EXT | **1.192187** / **1.224062** | same bands | above the top on both |
| SFR1 `min F^(q)` | **-1.0898** / **-1.0908** | >= 0.5 | sign-negative on both |

So the answer to pillar 31 is: *one screen cannot have G2 and the environmental set together* — but the reason is
**not** that the environmental set is unreachable. It is that the screen which reaches the environmental set has a
radial profile the graded fit rejects, and every such screen fails SFR1's filter line.

---

## 2 · What was tested

**The two invariants** (`FROZEN_CRITERIA.md` section 2), both dimensionless and built from record objects only:

    u = log10( |Phi_self|/c^2 ),   |Phi_self|/c^2 = G M MSUN / (r c^2)      (potential depth)
    v = log10( g_amb / a0 )                                                (ambient acceleration)

with `M`, `r` and `g_amb` the record's own cell quantities (`BinsHarness` pair `r3d`/`Mt`; `mut1_core.pal4`'s
`M = 3e4` grid; the Sun's solver grid; `mut1_core.RGRID` over `M = 1e7..1e11`; `GE[Sun] = 2.32e-10`,
`GE[WB] = 1.9e-10`, `GE[P4] = [1.277e-12, 6.902e-11]` can / `[1.400e-12, 7.297e-11]` alt,
`GE[SP] = [0.0, 1.310e-12]` can / `[0.0, 1.584e-12]` alt).

**Nine frozen families** (eight geometric + the ambient-density family), graded by the record's own graders
(`mut1_core`, read-only, exactly as `QW5_G8_SHAPE` imported it):

| id | form | free edges |
|---|---|---|
| F1 | `H_w(u0-u)` potential-depth edge | `u0, w` |
| F2 | `H_w(v-v0)` ambient-field edge (anti-EFE: ON at high field) | `v0, w` |
| F3 / F4 | AND / OR of F1 and F2 | `u0, v0, w` |
| F5 | potential-depth band `H_w(u0-u) H_w(u-u1)` | `u0, u1, w` |
| F6 | anti-EFE notch `H_w(v-v0)[H_w(u1-u)+H_w(u-u2)-...]` | `v0, u1, u2, w` |
| F7 | ambient density `H_1(log10(r/L_eff))`, `L_eff = L0 (rho8/rho_amb)^alpha` | `L0, alpha` |
| F8 / F9 | **EFE**-direction counterparts of F3 / F6 (added per D2) | `v0, u2, w` / `v0, u1, u2, w` |

`H_w(t) = 1/(1+10^(-t/w))`; `S` multiplies the record's boost, `g_obs = g_N + S (g_law - g_N)`.

**Nine checks**, each per footing: C1 G2 (bins chi2 ≤ 14.067, `S4` and `EXT` in the Arm-A band), C2a G6 (Pal 4
max `S` ≤ 0.02), C2b the D10 floor (`r99 >= 21.68/22.85 pc`, printed beside), C3 G1 (Cassini `Q2/5.2e-27 ≤ 1`),
C4 G3 (planets + PPN), C5 G8 (H1 `S in [0,1]`, H2 force monotone in the law's `y`, H4 kinetic margin; H3 printed
beside, D5), C6a G10a (min `S` inside `LMAX`; the card's `r99` label beside, D4), C6b G12 (S ≥ 0.99 at the disc's
8 and 20 kpc cells), C7 SFR1 (`min F^(q) >= 0.5`, `q in [10,1000]`, the `QW5_G8_SHAPE` P4 reading).

---

## 3 · Stage A — the exact plane (`qw8_stageA.out`)

### 3.1 The class boxes (canonical footing)

| class | log10 `|Phi|/c^2` | log10 `g_amb/a0` | required |
|---|---|---|---|
| wide binary (0.5-2.5 Msun, 2-30 kAU) | -12.784 … -10.909 | +0.307 | **partial** (transition inside) |
| Sun (0.39-30 AU) | -9.483 … -7.597 | +0.394 | OFF |
| Pal 4 (3e4 Msun, `pal4` grid 11.8-21.68 pc) | -10.179 … -9.914 | -1.865 … -0.132 | OFF |
| SPARC (1e7-1e11 Msun, r ≤ LMAX) | -8.756 … -4.756 | -19.97 … -1.854 | ON inside LMAX |
| Milky Way disc (Hernquist 6e10, 8-20 kpc) | -6.843 … -6.445 | +0.307 | ON |

**Item 31's numbers reproduce from record objects** (the suggestion's figures in brackets):

| quantity | recomputed | item 31 | ratio |
|---|---|---|---|
| wide binary, 1 Msun at 10 kAU | 9.873e-13 | 1.0e-12 | 0.987 |
| outer GC, 1e5 Msun at 25 pc | 1.915e-10 | 2.0e-10 | 0.957 |
| Solar System, 1 Msun at 10 AU | 9.873e-10 | 1.0e-9 | 0.987 |
| SS `g/a0` at 10 AU | 6.337e+05 | 6e5 | 1.06 |
| outer-GC / wide-binary depth ratio | **193.9** | 200 | 0.97 |

The 200x gap is real: it is the one separation the two invariants offer that ALT1's one-variable catalogue did not
have. **Item 31's ambient-density ratio does not reproduce**: the record's own Hernquist model gives
`rho(8 kpc)/rho(78 kpc) = 3.879e+03`, 32x the suggestion's "120x" (D7). Printed, not used.

### 3.2 Why every monotone family dies

The pairwise monotone-separability test passes for every ON/OFF pair (`SP` ON / `P4` OFF, `SP` ON / `SUN` OFF,
`MW` ON / `SUN` OFF, `MW` ON / `P4` OFF are each separable by *some* monotone boundary), so the obstruction is
**global**, and it is two inequalities:

1. **The Sun's innermost point is deeper than SPARC's outermost.** `SP` needs ON from `u = -8.756` upward;
   `SUN` needs OFF on `[-9.483, -7.597]`. A u-threshold alone cannot do both: the gap is **1.16 dex**, and the
   only separator is `x` — SPARC at `x ≤ 0.014`, the Sun at `x = 0.394`.
2. **The `x`-separator is not available in the required direction.** Every frozen family that gates on the
   ambient field (`F2`, `F3`, `F6`) turns ON at HIGH field; SPARC is at the LOW end (and one of its two record
   cells is `g_amb = 0` exactly). At the `ge = 0` cell no threshold in the ambient field can be crossed, so
   `S = 0`, `r99 = inf`, and G10a fails — for every parameter. That is why `F2`, `F3`, `F6` and `F7` are empty,
   and why `F4` (OR) is empty too (its y-branch alone drives Pal 4 ON, 1.16 dex of overlap).
3. **The pure potential-depth families (`F1`, `F5`) die on the wide binary.** The transition must fall inside
   `[-12.784, -10.909]` (a fully-on wide binary is the bare law, S4 = 1.146875, below the canonical floor
   1.1614); G10a needs ON at `u = -8.756`. Gap **2.15 dex**.

Hard-edge feasibility: **F1, F2, F3, F4, F5, F6, F8, F9 all EMPTY on the frozen grids; F7 EMPTY at the `ge = 0`
cell.** But the stage also found what the grid could not:

### 3.3 The one non-empty window (F9, the EFE-notch)

F9 = `H_w(v0 - v) H_w(u - u2) + H_w(u1 - u)`: a deep branch gated by a LOW ambient field (the EFE direction) plus
an ungated shallow branch. It is non-empty in the hard-edge limit, in a window fixed by the record's own numbers:

- `u1 ∈ (-12.784, -10.909)` (the shallow branch must cut the wide binary);
- `u2 < -8.756` (the deep branch must be ON at SPARC's shallowest point);
- `v0 > log10(GE[WB]/a0)` and `v0 < log10(GE[Sun]/a0)`, i.e. the disc ON and the Sun OFF. On one footing that is
  a **22 %** window in `g_amb`; on **both** footings (the same `v0`, D10) it shrinks to **0.0045 dex = 1.0 %**,
  because `GE[WB] = 1.9e-10` and `GE[Sun] = 2.32e-10` are two brackets of the **same** local Galactic field.

With the planets' line (`S_sun ≤ 2.99e-5`, from the law's deep-field anomaly `a0/2 = 4.680e-11` against Mars's
1.40e-15) and the disc's line (`S ≥ 0.99`), the both-footing window requires **`w ≤ 6.88e-4` dex** with `v0`
inside `(0.3075, 0.3120)` (`qw8_corner.out`). That is the only non-empty corner in the whole lane.

---

## 4 · Stage B — the census (`qw8_scan.out`, `qw8_ledger.out`)

**4,797 graded members** (frozen grids 4,077 + the declared F9 refinement 720, D3), both footings, identical
screen parameters. Per-check counts (members passing on **both** footings; C2b never gates):

| check | passes | note |
|---|---|---|
| C2a G6 (Pal 4 max S ≤ 0.02) | **1,672** | easy: most screens are off at Pal 4 |
| C6a G10a (law on inside LMAX) | **666** | easy for the EFE-gated families |
| C5 G8 (health) | **12** | only F8/F9 members survive H1+H2+H4 |
| C3C4 G1/G3 | **0** | the Solar System line is never met |
| C6b G12 (disc ON) | **0** | the disc line is never met |
| C1 G2 | **0 — never reached** | the five cheaper checks exclude every member first |
| C7 SFR1 | **0** | no member's filter has `min F^ >= 0.5` |

**The binding pair is C3C4 vs C6b**: no member puts the law ON at the disc's field and OFF at the Sun's, because
the only invariant that differs between them is the ambient field and the two cells differ by 22 % — while the
Sun's line is 4.5 decades tighter than the disc's (`S_sun ≤ 3e-5` against `S_disc ≥ 0.99`). The corner in 3.3 is
where that pair is just satisfiable; nothing in the frozen grid reaches it.

---

## 5 · The corner, in full (`qw8_corner.out`, `qw8_falsifier.out`)

Member: **F9, `u1 = -12.0`, `u2 = -9.2`, `w = 3.4392e-4`, `v0 = 0.30815`** (the analytic corner's half-width
point; every `v0` in `(0.3075, 0.3120)` gives the same card, because the gate is saturated at both the disc and
the Sun). Functional form:

    S = H_w(v0 - v) H_w(u - u2) + H_w(u1 - u),     H_w(t) = 1/(1+10^(-t/w))

i.e. *the law's boost survives where either (i) the ambient field is below `g0 = 10^v0 a0` and the potential is
deeper than `|Phi|/c^2 = 10^u2`, or (ii) the potential is shallower than `10^u1`* — an EFE-gated deep branch plus
an ungated shallow one.

| check | canonical | alt | word |
|---|---|---|---|
| C1 G2 bins chi2 | **17.8680** | **19.5172** | FAIL (line 14.067) |
| C1 G2 S4 / EXT | **1.186875 / 1.192187** | **1.243750 / 1.224062** | FAIL (bands 1.1614-1.1814 / 1.1917-1.2267) |
| C2a G6 Pal 4 max S | 2.0e-300 | 2.0e-300 | PASS |
| C2b floor `r99`(Pal 4) | 1448.68 pc | 1448.68 pc | PASS (floor 21.68/22.85 pc) |
| C3 G1 `Q2/Park` | 0.02628 | 0.03493 | PASS |
| C4 G3 planets / ppn | 0 / 1.0e-257 | 2.1e-6 / 1.7e-18 | PASS |
| C5 G8 | H1 `S in [0,1]`, H2 min d`f`/d`y` 4.04e-6, H4 positive | same | PASS |
| C6a G10a min S inside LMAX | 1.000000 | 1.000000 | PASS (line 0.99) |
| C6b G12 S at 8/20 kpc | 0.9990 | 1.0000 | PASS (line 0.99) |
| C7 SFR1 `min F^(q)` | **-1.0898** | **-1.0908** | FAIL (line 0.5) |

**So the environmental set is satisfiable by one two-invariant screen; G2 and SFR1 are not.** A scan of the
shallow edge `u1` at that corner (8 values, `-13.0` to `-11.0`) finds no member that meets the bins line
(min chi2 **17.023** at `u1 = -11.75`, where S4 is 1.2644) and `dS4/du1 ≈ 0.52` per dex against a 0.020-wide
band: the G2 band is a **0.04-dex** target in `u1`, a second knife-edge.

---

## 6 · The exact conflict

**Statement.** Let `S` be any screen of the two invariants `(|Phi|/c^2, g_amb/a0)` that is a monotone product,
AND/OR, band, notch or ambient-density function of them (the frozen class). Then the record's own cells cannot all
be met, and the failure is the following pair of requirements, each quoted with its record number:

1. **G10a and G1/G3 at the same potential depth, different ambient field.** SPARC's `M = 1e7` galaxy needs the
   law ON at `|Phi|/c^2 = 1.75e-9` at ambient fields from **0** to 0.014 a0 (the record's `GE[SP] = [0.0,
   1.310e-12]`, and `g_amb = 0` is one of the two graded cells). The Sun needs it OFF at `|Phi|/c^2` down to
   `2.5e-8` at 2.48 a0, to **S ≤ 2.99e-5** (Mars's 1.40e-15 against the law's `a0/2 = 4.680e-11`). The only
   separator is the ambient field — and at the `ge = 0` cell there is none, so **any** screen gated on the
   ambient field reads `S = 0` there and G10a fails. *(Kills F2, F3, F6, F7 outright.)*
2. **G6 and G2 at the other end.** Pal 4 needs OFF at `|Phi|/c^2 ≤ 1.2e-10` (its `pal4` grid's deepest point);
   the wide binary needs a transition inside `[1.6e-13, 1.2e-11]` at 2.03 a0. A pure u-threshold cannot do both
   (**2.15 dex**), and a pure v-threshold cannot either (the wide binary sits at a single `v = 0.307`, so any
   v-screen gives it `S = 0` or `S = 1`, i.e. S4 0.9925 or 1.1469, both outside the band).
   *(Kills F1, F2, F5.)*
3. **The escape is a notch, and the notch's gate is a knife-edge on two brackets of one field.** F9 escapes (1)
   and (2) by gating the deep branch on LOW ambient field and adding an ungated shallow branch. It then needs
   `v0` inside `(0.3075, 0.3120)` — a **1.0 %** window that exists only because the record carries two estimates
   (`GE[WB] = 1.9e-10`, `GE[Sun] = 2.32e-10`) of the same local Galactic field. Read like-for-like (one value
   for both cells), the window is **exactly empty** (D6).

**And even the escape fails the two remaining lines**: G2 (chi2 17.868/19.517, S4 1.1869/1.2437, EXT 1.1922/
1.2241) and SFR1 (`min F^ = -1.0898/-1.0908`). Since SFR1's line is failed by **every** member of **every**
family — as it was by all 14 shapes of `QW5_G8_SHAPE` — the screen class is closed by SFR1 alone; G2 closes it a
second time.

**Scope of the statement.** It is exact for the frozen families and for the class of screens monotone in each
invariant separately (where the pairwise separability argument applies). It is **not** a theorem about every
conceivable screen: a screen whose edges are functions of both invariants jointly (a tilted notch, in which `u2`
depends on `v`) is outside the class and is named as the next step in section 8.

---

## 7 · The inner-GC (`R_GC < 5 kpc`) prediction — information, since no screen survives

Computed for the least-failing member (the corner) with the record's own cluster cells (`D10`), each cluster's
internal structure held fixed and **only `R_GC` changed**, so the environment is the only variable. The ambient
field and density come from the record's Hernquist model (`M_b 6e10`, `a = 3 kpc`); the `sigma` columns are D10's
predicted `sigma_p` at `Upsilon_V 1.67` (AQUAL and Newton), so `sigma_pred` is the S-weighted interpolation between
two committed numbers.

| cluster | `R_GC` kpc | `g_amb/a0` | `rho_amb` kg/m^3 | `|Phi|/c^2` at `r_h` | S | `sigma_N` | `sigma_pred` | obs | pull |
|---|---|---|---|---|---|---|---|---|---|
| NGC 2419 | 95.93 | 0.009 | 2.09e-26 | 2.03e-9 | 1.000 | 4.36 | 5.81 | 4.77 ± 0.48 | +2.16 |
| NGC 2419 @ 4 kpc | 4.00 | 1.824 | 1.41e-21 | 2.03e-9 | 1.000 | 4.36 | 5.81 | 4.77 | +2.16 |
| NGC 2419 @ 2 kpc | 2.00 | 3.575 | 7.76e-21 | 2.03e-9 | **0.000** | 4.36 | 4.36 | 4.77 | -0.85 |
| Pal 14 | 68.55 | 0.017 | 7.72e-26 | 3.35e-11 | 0.000 | 0.56 | 0.56 | 0.71 | -0.94 |
| Pal 3 | 98.17 | 0.009 | 1.91e-26 | 5.13e-11 | 0.000 | — | — | 1.70 | — |
| Pal 4 | 104.05 | 0.008 | 1.52e-26 | 9.25e-11 | 0.000 | 0.97 | 0.97 | 0.88 | +0.49 |

**The prediction that would falsify (or confirm) this screen class immediately:** the EFE gate flips at
`g_amb = 10^v0 a0 = 2.0 a0`, which for the record's Hernquist model sits at **`R_GC = 3.6 kpc`**. A globular
cluster just **inside** that radius is predicted **Newtonian** (`S = 0`, e.g. NGC 2419 at 2 kpc: 4.36 km/s), and
the same cluster just **outside** it is predicted **AQUAL** (`S = 1`, at 4 kpc: 5.81 km/s). The record already
contains the pieces of the test: D10's own preference ordering is Pal 4 AQUAL `Δχ² 12.8` (worst), Pal 14 5.3,
NGC 2419 1.4 (best) — **the screen reproduces that ordering** (Pal 4/Pal 14 Newton, NGC 2419 AQUAL), which is why
it passes G6. What it does not yet have is a **matched pair straddling `R_GC = 3.6 kpc`** with measured
dispersions: that pair, at `R_GC < 5 kpc` on one side and `R_GC > 5 kpc` on the other, decides `S = 0` vs `S = 1`
in the one place the two invariants take values no outer GC takes. **The pulls in the table are diagnostics from
D10's `sigma_p` columns, not the record's G6 statistic (the `Δχ²` floor).**

---

## 8 · What would change the word, and the remaining open steps

1. **A screen whose `u2` is a function of `v`** (a tilted notch). The frozen F9's `u2` is constant, which is what
   forces the 1.0 % gate. A tilted edge could put SPARC's shallow end ON and the Sun's OFF within one continuous
   surface, and would not need the two-bracket window. It is outside the frozen class and is the first thing to
   try next.
2. **A non-low-pass lift (SFR1's first missing object).** `QW5_G8_SHAPE`'s finding repeats here with 4,797 more
   members: every radial transition fails `min F^ >= 0.5`. Until a lift whose charge is not low-pass filtered
   exists, no screen with a radial edge can be certified — the defect is in the lift, not in the profile.
3. **A G2 line met by reshaping, not tuning.** The record already has one in-band member, `QW5_G8_SHAPE`'s `din`
   at `c = 2` (S4 1.1625/1.2194, chi2 7.398/8.610, control K5 here reproduces it bit-for-bit), but it is
   `r_e`-keyed and fails G6/G12. The corner's `S4` overshoots (1.1869) where the bare law undershoots (1.1469);
   the band is a soft-profile target that the EFE-notch's sharp edges cannot hit.
4. **The two-bracket question is an owner decision.** `GE[WB] = 1.9e-10` and `GE[Sun] = 2.32e-10` are two
   estimates of one field. The like-for-like reading closes the only window exactly (D6). Whether the record
   should carry one value for the disc is a data/convention question, not a lane one.
5. **The inner-GC matched pair** (section 7) — the immediate falsifier, and the cheapest new datum this lane can
   name: two clusters straddling `R_GC = 3.6 kpc` with dispersions at the percent level.

---

## 9 · Controls, twins, checks, files

- **Controls K1-K5: 5/5 PASS** (`qw8_controls.out`). K1 form B `chi2 27.671553`, `S4 0.992500/1.013125`; K2 bare
  law `48.830796`, `S4 1.146875 / EXT 1.156094`; K3 law-off `27.671553`, `S4 0.992500` (D1); K4 form B's card
  words (Pal 4 0, `r99` 25.21 pc, G1 park 6.4e-20/4.3e-20, G10a PASSES); **K5 `QW5_G8_SHAPE`'s W1 reproduced
  exactly** (`din` c=2: chi2 7.3979/8.6096, S4 1.1625/1.2194).
- **Twins T1-T4: 4/4 caught on content, exit 1** (`qw8_twins.out`): T1 ambient-only screen fails C1, C2a, C3C4,
  C6a, C6b; T2 potential-only screen fails C1, C3C4, C6a, C6b, C7; T3 law-off fails C1 by 0.1689 in S4; T4
  law-on fails C1 and C2a. No twin passed, so the criteria are not wrong on that test.
- **Checks:** the scan's stop-on-first-failure policy and the ledger's per-check census are described in D9; the
  corner's window derivation is printed in `qw8_corner.out`; determinism follows `mut1_core`'s seeded rng
  `[20261208, 0|1, k, tag]`.
- **Files:** `FROZEN_CRITERIA.md`, `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`; `qw8_common.py`, `qw8_stageA.py`,
  `qw8_scan.py`, `qw8_ledger.py`, `qw8_corner.py`, `qw8_twins.py`, `qw8_controls.py`, `qw8_falsifier.py`,
  `qw8_f7.py`;
  `qw8_stageA.out/.json`, `qw8_scan.out/.json`, `qw8_ledger.out/.json`, `qw8_corner.out/.json`,
  `qw8_controls.out/.json`, `qw8_twins.out/.json`, `qw8_falsifier.out/.json`, `qw8_f7.out/.json`;
  `_scratch/` untracked, not committed.

Rerun from this folder, one process at a time, `OMP_NUM_THREADS=1`:

```
python3 -B qw8_stageA.py     > qw8_stageA.out
python3 -B qw8_scan.py       > qw8_scan.out        # ~250 s, 4,797 members
python3 -B qw8_ledger.py     > qw8_ledger.out
python3 -B qw8_corner.py     > qw8_corner.out
python3 -B qw8_controls.py   > qw8_controls.out    # exit 0 = 5/5
python3 -B qw8_twins.py      > qw8_twins.out       # exit 1 = 4/4 caught
python3 -B qw8_falsifier.py  > qw8_falsifier.out
python3 -B qw8_f7.py         > qw8_f7.out          # D11 spot check
```

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
