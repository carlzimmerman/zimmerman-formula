# QW8_G2_SCREEN — FROZEN CRITERIA

Lane QW8_G2_SCREEN, qwen_4_push wave 2026-12-12. Written and committed **alone**, before any script,
number, capture, results JSON or scratch file exists in this folder. Branch `main`; pathspec commits only;
every record file and every other lane read-only; no network.

**Information only: adopts nothing, changes no gate word.** `kappa = 1/2`, the share `5.41` and `L* = 25 pc`
are **FITTED**. Footings never pooled: canonical `a0 = 9.3603e-11 m/s^2`, alt `a0 = 1.1312e-10 m/s^2`.

Source of the question: `qwen_4_push/neon_suggestions/12_MISSING_SIX_PILLARS.md` item 31
(`QW8_G2_PHI_SCREEN_TENSION`), read verbatim; the record state it must be graded against is
`closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` (G2, G6, G1, G3, G8, SFR1 rows),
`closure_2026_12_08/ALT1_screen_alternation_g2_g6/RESULT.md` (its last line names this lane's door:
"screens that switch on two variables ... are not excluded here"),
`qwen_4_push/AGENTS_2026_12_12/QW5_G8_SHAPE/REPORT.md` (the single-length `O2` no-go),
`cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/README.md`, and `closure_2026_12_08/SFR1_filter_relativistic_lift/RESULT.md`.

---

## 1. The frozen question

Construct **one** potential-acceleration screen from record objects only, with **two invariants** —
the dimensionless potential depth `|Phi|/c^2` and the ambient acceleration `g_amb/a0` (or the ambient carrier
density that supplies it) — and determine whether **one** such screen satisfies, simultaneously and on **each
footing separately**:

- **G2**: the wide-binary bins chi2 line and Arm A's band `[1.1614, 1.1814]` canonical / `[1.1917, 1.2267]` alt;
- **G6**: Pal 4's max screen `<= 0.02` **and** the D10 floor `L* >= 21.68 pc` canonical / `22.85 pc` alt;
- **G1** and **G3**: the Sun's Cassini quadrupole and the planets' PPN bounds;
- **G8**: the health components H1-H3 as the record instantiates them for a screen key;
- **G10a / G12**: the SPARC-length and Milky-Way reading (a screen that switches the law off in galaxies is not
  a screen for this theory);
- **SFR1**: the filter-stability line.

Words, exactly (frozen in section 7): **SCREEN-EXISTS** / **MIXED** / **NO-SCREEN**.
Deliverable in every case: the admissible region (or the exact conflict), and — if a screen exists — its
functional form and the inner-GC (`R_GC < 5 kpc`) prediction as the immediate falsifier.

**No new fit.** No record parameter is varied: `a0`, `kappa`, `5.41`, `L*`, the band edges, the chi2 line
`14.067`, the Pal-4 line `0.02`, the floors `21.68/22.85 pc`, `LMAX = 272.63076790554777 pc`, the class words
and every `GE` bracket are the record's numbers, copied and cited. The screen's **own** edges are free and are
**scanned, not fitted**: this lane maps the admissible region over a grid frozen in section 4 and reports it.
Per the record's own rule, a screen whose free edges happen to enclose the anchor words is a **DIAGNOSTIC**,
not a resolution; the report says so wherever it applies.

---

## 2. The two invariants (record objects only)

For a graded point of a class with body mass `M` (Msun) at radius `r` (m) in ambient field `g_amb` (m/s^2):

    y  =  |Phi_self| / c^2  =  G M MSUN / (r c^2)          dimensionless potential depth  (u = log10 y)
    x  =  g_amb / a0                                       ambient acceleration, footing a0 (v = log10 x)

- `G, MSUN, c, AU, PC, KPC` are the record's constants (`TWR1 twr1.py:38`; `SFA1 sfa1.py:63`), as imported by
  the record's own grader `mut1_core.py`.
- `M` and `r` are the record's own cell quantities: for G2 the pair's `r3d` and `Mt` in the record's own
  `BinsHarness` population; for G6 `M = 3e4 Msun` on `mut1_core.pal4`'s own radius grid; for G1/G3 the Sun's
  `M = 1` on the solver's own `X r_M` grid; for G10a/G12 the record's `M in (1e7..1e11)` on `mut1_core.RGRID`.
- `g_amb` is the external field the record's own harness already carries for that class: `GE["Sun"] = 2.32e-10`,
  `GE["WB"] = 1.9e-10`, `GE["P4"] = [1.277e-12, 6.902e-11]` canonical / `[1.400e-12, 7.297e-11]` alt,
  `GE["SP"] = [0.0, 1.310e-12]` canonical / `[0.0, 1.584e-12]` alt (`ASG1 asg1.py`, `ext_brackets`, quoted in
  `mut1_core.py`). `g_amb = 0` is handled as `1e-30 m/s^2` **only** to keep `log10` finite; the guard is
  printed and is not physics.
- The screen acts exactly as the record's do: `g_obs = g_N + S (g_law - g_N)`, `S in [0,1]`,
  `g_law = nu(y_N) g_N`, `nu = 1/2 + sqrt(1/4 + 1/y_N)` — i.e. `mut1_core.S_member`'s convention, unchanged.

**Why two invariants.** `ALT1` (`f2e17f6df2`) proved that under G6's central reading **no one-variable,
one-switch screen** passes G2 and G6 together, and named two-variable screens as not covered. `QW5_G8_SHAPE`
(`0b98fedf65`) proved the single-length `O2` no-go: `P1 ∧ P2b = 0` over 672 members, because the graded fit
wants a soft profile while Pal 4 wants the screen off at `0.867` of the shape's own length. This lane takes the
variable `ALT1` left open.

---

## 3. The five (six) constraints, with the record's own lines

Every constraint is read **per footing** and never pooled. `mut1_core.evaluate` is the record's own card; this
lane calls its graders directly (`g2_grade`, `sun_grade`, `pal4`, `r99`, `health`, `bkey_kinetic_ok`,
`harness("bins")`, `harness("arm")`), read-only, exactly as `QW5_G8_SHAPE` did.

| id | constraint | frozen line | source |
|---|---|---|---|
| **C1** | G2, wide binaries | bins chi2 `<= 14.067` **and** `S4 in band` **and** `EXT in band` | `FREEZE.md` row G2; `mut1_core.g2_grade`; `MUT1`/`FXG2` reading R |
| **C2a** | G6, Pal 4 screen | `max S <= 0.02` over `M = 3e4`, `r in [r_lo, L95]`, every `ge in GE["P4"]` | `FREEZE.md` row G6; `mut1_core.pal4`; D10 `3ac0573063` |
| **C2b** | G6, floor (single-mechanism clause) | `r99(3e4, ge) >= 21.68 pc` can / `22.85 pc` alt, **every** `ge in GE["P4"]` | D10 native floor; `QW5_G8_SHAPE` P2b |
| **C3** | G1, Cassini quadrupole | `Q2 / 5.2e-27 <= 1` | `AX1 v3s` `0c5f1cb613`; `mut1_core.sun_grade` |
| **C4** | G3, planets + PPN | `worst planet ratio <= 1` **and** `ppn <= 2.3e-5` | `V3W` `17d7b7ecdc`; `mut1_core.sun_grade` |
| **C5** | G8, health for a screen key | H1 `S in [0,1]`; H2 screened force strictly increasing (G8b(i)+(ii)); H3 no caustic: `g_eff(r)` increasing on the class grid; H4 `2I + S Hess W_Q > 0` for `S in [0,1]`; H5 no switch ill-posedness (no switch is used) | `H2N3` `8ab0a4fab3`, `H2N5` `895076942f`, criterion B (decision `21f11e37cc`); `mut1_core.bkey_kinetic_ok` |
| **C6a** | G10a / G12, length reading | `r99 <= LMAX` for `M in (1e7,1e8,1e9,1e10,1e11)`, every `ge in GE["SP"]`; the card's `CW[foot][label_down]` lookup printed beside | `mut1_core` card; `CW` table; `JGS1` k76 = `272.63076790554777 pc` |
| **C6b** | G12, physical reading | `S >= 0.99` at the Milky Way disc's own `(y, x)` — `r = 8` and `20 kpc`, `M = 6e10` Hernquist (`a = 3 kpc`), `g_amb = GE["WB"]`; the LFL1 fit (`chi2 7.72/7.01` vs halo `7.24`) is a **law-on** fit and is not transferable to a screen that is off there | `CLOSURE_SHEET` row G12 (`731ad48284`); D10 input ledger (MW `M_b 6e10`, Hernquist `3 kpc`) |
| **C7** | SFR1, filter stability | `min F^(q) >= 0.5` over `q in [10, 1000]`, `F^(q) = int_0^inf S'(x) j0(q x) dx`, `x = r/r_screen` (the screen's own transition radius at the binding cell), growth factor `1/|F^(100)|` printed | `SFR1` `babb31f6f7` (D4: `omega^2 = rho~/(w F^2)`, unbounded where `F^ -> 0`); the `0.5` operational line is `QW5_G8_SHAPE` P4, adopted verbatim |

**C6b is this lane's physical reading and is reported beside C6a, never folded into it.** The card's G12/G10a
path is a length shortcut; a screen that is off in the disc passes the shortcut and fails the physics. Both
words are printed.

---

## 4. The frozen screen families and grids

`H_w(t) = 1 / (1 + 10^(-t/w))` (a logistic in dex; `H = 0.5` at `t = 0`, `w` in dex). `u = log10 y`,
`v = log10 x`. Every family is a single-valued function of the two invariants; none uses `r` except F7, which is
the ambient-density reading the item names.

| id | family | form | free parameters |
|---|---|---|---|
| **F1** | PHI-EDGE | `S = H_w(u0 - u)` — on where the potential is shallower than `u0` | `u0, w` |
| **F2** | AMB-EDGE | `S = H_w(v - v0)` — on where the ambient field exceeds `v0` | `v0, w` |
| **F3** | AND | `S = H_w(u0-u) H_w(v-v0)` | `u0, v0, w` |
| **F4** | OR | `S = 1 - (1-H_w(u0-u))(1-H_w(v-v0))` | `u0, v0, w` |
| **F5** | PHI-BAND | `S = H_w(u0-u) H_w(u-u1)` — on only inside a band of potential depth | `u0, u1, w` |
| **F6** | NOTCH | `S = H_w(v-v0) [H_w(u1-u) + H_w(u-u2) - H_w(u1-u) H_w(u-u2)]` — at high ambient field, on for very shallow **or** very deep potentials | `v0, u1, u2, w` |
| **F7** | DENSITY | `S = H_1(log10(r/L_eff))`, `L_eff = L0 (rho_8/rho_amb)^alpha`, `rho` from the record's Hernquist MW model (`M_b = 6e10 Msun`, `a = 3 kpc`) at the object's `R_GC`; `rho_8 = rho(8 kpc)`; `R_GC` for the four record clusters from D10's own table, for the disc cells `8 kpc`, and for SPARC **NOT ON RECORD** (read as `rho_amb = 0`, printed) | `L0, alpha` |

Grids (frozen; every combination is graded):

- `u0, u1, u2 in {-13.0, -12.5, -12.0, -11.5, -11.0, -10.5, -10.0, -9.5, -9.0}`
- `v0 in {-3.0, -2.5, -2.0, -1.5, -1.0, -0.5, 0.0, 0.5, 1.0}`
- `w in {0.15, 0.25, 0.5, 1.0, 2.0}` dex (F1-F4, F6); `w = 1` fixed for F7 (a 10x transition in radius)
- F5 and F6 use only pairs with `u1 < u0` (F5) and `u1 < u2` (F6); F6's `w in {0.15, 0.25, 0.5, 1.0}`
- F7: `L0 in {0.01, 0.02, 0.05, 0.1, 0.25, 0.5}` pc, `alpha in {0.5, 1.0, 1.5, 2.0}`

**The same parameter values must serve both footings.** The screen is one object; only `a0` changes between
footings, which is exactly why `x = g_amb/a0` is the right normalisation.

**Stage A (exact, before any grader call).** For each family the required ON/OFF pattern of every class is
turned into an interval-feasibility problem on `(y, x)` from the record's own cell quantities, and solved
analytically for the hard-edge limit (`w -> 0`). Stage A is what makes a NO-SCREEN word exact rather than a
grid statement: it states which two requirements share a point of the plane.

**Stage B (record grader).** Every grid point of every family is graded by `mut1_core`'s own graders, both
footings. Order of evaluation (cheap first): `pal4` -> `sun_grade` -> `r99` -> bins chi2 -> pooled `S4/EXT`.
The pooled fits run **only** when the bins `chi2 <= 14.067` (the record's line), so a point cannot be credited
with an in-band `S4` whose bins line fails.

---

## 5. Determinism, controls and twins

- Every pooled fit uses the record's own seeded rng `[20261208, 0|1, k, tag]` (`mut1_core.g2_grade`,
  `QW5_G8_SHAPE`'s convention). `OMP_NUM_THREADS=1`, one process at a time.
- **Controls (must pass):** `K1` form B (`single(B step 25 pc)`) reads `chi2 27.671553`, `S4 0.992500` canonical
  and `1.0131` alt; `K2` the bare law (`S = 1` everywhere) reads `chi2 48.830795`, `S4 1.146875`,
  `EXT 1.156094` canonical (`CW["canonical"]["0"].num`, quoted also by `QW5_G8_SHAPE`); `K3` the law-off screen
  (`S = 0` everywhere) reads `chi2 27.6716` and `S4 1.0`; `K4` the record's `pal4`/`r99`/`sun_grade` on form B
  reproduce their committed card words.
- **Twins (each must FAIL on content, exit 1):**
  - `T1 DROP-PHI`: the best ambient-only screen (F2) offered as a one-invariant screen — must fail G2 or G6;
  - `T2 DROP-AMB`: the best potential-only screen (F1) offered as a one-invariant screen — must fail G10a/G12
    (or G6);
  - `T3 LAW-OFF`: `S = 0` offered as a screen — must fail C1 (bins `27.6716 > 14.067`, `S4 = 1.0` out of band);
  - `T4 LAW-ON`: `S = 1` offered as a screen — must fail C1 and C2a.
  A twin that passes means these criteria are wrong: it is reported in `DEPARTURES.md` and the twin's word is
  the lane's word.

---

## 6. What is deliberately NOT done

- No record parameter is fitted; no gate word is written; nothing is adopted.
- No new field, no new action term, no charge sector: the screen is a multiplicative `S` on the record's own
  boost, and its edges are free parameters that are **scanned**.
- `L*` is not replaced. A screen that needs a length uses the record's own `L* = 25 pc` (FITTED) or the F7
  density length `L0`, and the report says which.
- The inner-GC prediction is computed from the same member that wins (or, under NO-SCREEN, from the
  least-failing member, labelled as information): the record's own NGC 2419 cell (`M`, `r_h = 19.76 pc`,
  `sigma_obs = 4.77 km/s`, `R_GC = 95.93 kpc`, D10) **moved** to `R_GC = 4 kpc` with its internal structure
  held fixed — a matched internal variable, so only the environment changes. The ambient field and density at
  each `R_GC` come from the record's Hernquist MW model.
- No Lean. The lane is numeric; the exact statements it makes are interval statements on printed record
  numbers and are reproducible from the committed script.

---

## 7. The word rules (frozen)

For a parameter point `p` of a family, `ADMISSIBLE(p)` = C1 **and** C2a **and** C2b **and** C3 **and** C4
**and** C5 **and** C6a **and** C6b **and** C7 pass on **both** footings (each graded separately). C2b is
reported beside C2a; a point that passes C2a and fails C2b is printed as `G6-CARD-ONLY`.

- **SCREEN-EXISTS** = at least one `ADMISSIBLE(p)`, and `p` is **ROBUST**: every one-grid-step neighbour of
  `p` in that family is also `ADMISSIBLE`, and the family has `>= 5` admissible points. The report then prints
  the functional form, the admissible region's extent in every parameter, and the inner-GC falsifier.
- **MIXED** = admissible points exist on both footings but **none** is ROBUST (an isolated point or a spike:
  the free edges are tuned to windows of one grid step or less). The report prints the region, the window
  widths, and the inner-GC falsifier for the best point, labelled a diagnostic.
- **NO-SCREEN** = no `ADMISSIBLE(p)` in any family. The report prints, per family, the **exact conflict**: the
  pair of record requirements that share a point of the `(y, x)` plane with opposite demands, with the record
  numbers on both sides. A NO-SCREEN word must name at least one conflict that is **not** a grid artefact —
  i.e. Stage A's interval statement, not only Stage B's scan.
- A family that cannot be graded on both footings (a missing record quantity) is reported **NOT EVALUABLE**
  for that cell and cannot enter the SCREEN-EXISTS word; it is named in the report and in `DEPARTURES.md`.

---

## 8. Wrong-criteria tests (what would refute this lane's own word)

1. A control `K1`-`K4` not reproducing its committed number -> the engine is wrong; no word.
2. A twin passing -> the criteria are wrong; `DEPARTURES.md` says so and the twin's word stands.
3. A SCREEN-EXISTS point that fails a one-step neighbour -> it is MIXED, not SCREEN-EXISTS.
4. A reported admissible point whose bins chi2 was never checked -> the pooled `S4` is not a pass.
5. Any number that changes when the script is re-run -> the lane's number is not a result.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
