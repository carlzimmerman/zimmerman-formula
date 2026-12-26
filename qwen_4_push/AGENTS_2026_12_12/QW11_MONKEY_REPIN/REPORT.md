# QW11_MONKEY_REPIN · REPORT

Lane `qwen_4_push/AGENTS_2026_12_12/QW11_MONKEY_REPIN`, qwen_4_push wave 2026-12-12.
Criteria `FROZEN_CRITERIA.md` committed **alone** at `3f28ee7407` (15:20:57), before any
script, data table or number existed in the folder; the package at `ffd19a9177`. Branch `main`,
pathspec-only commits through a private `GIT_INDEX_FILE` (`write-tree` / `commit-tree` /
`update-ref` CAS); the shared-index sweep of five mid-build files is disclosed in
`DEPARTURES.md` D9 and does not touch the freeze. **Adopts nothing; changes no gate word.**
`kappa = 1/2`, the share `5.41` and `L*` are **FITTED**. Footings are never pooled; every
number below is per footing. No network; nothing deleted; no live file of the running lab
(`action_runs/a1`, `click_runs/main`, `click_runs_v2/v2`, `action_engine.py`,
`click_engine_v2.py`, their `state.pkl`) was edited.

## 1 · The word

**RE-PINNED.** The pinned successor exists, reproduces the record, and ran:

| run | dir | seed | session 1 | formulas / genomes | hall entries | clicks |
|---|---|---|---|---|---|---|
| `v3` (click) | `QW_MONKEY_LAB/click_runs_v3/v3` | `20261215` | **7 690 generations** | **3 076 000 formulas evaluated** | 65 | **0** |
| `a2` (action) | `QW_MONKEY_LAB/action_runs/a2` | `20261216` | **63 generations** | **7 560 genomes derived** | 17 | **0** |

Both stopped cleanly through their own `STOP` file and saved `state.pkl`; the same command
resumes them. **No click was found on either footing.** The closest candidate (click side) is
`log10 R = sqrt(lz1)` on the G2 target: **A passes on both footings, B and D on canonical, and
the G2 band on both** — it vanishes at the WB row (`x = 0.0` exactly, the band's closed floor,
D8). It fails **B on alt** (`sealed 0.801` against `fam 0.800`, by 0.001), **C on both**
(`0.779`/`0.801` against `0.8 x null_SEALED = 0.550`/`0.733`), and it does not touch G13a's
level (`sqrt(lz1)` gives `z = +3.52` there, needed `|z| <= 2`). **A click would be a CANDIDATE
for a frozen lane, never a result.**

## 2 · The audit's three defects, closed

### 2.1 Footings — the pinned copy, and a correction to the audit

`qwenlib.py` pins `9.3619e-11` / `1.1279e-10`. The pinned copy (`pinned/qwenlib_pinned.py`)
hardcodes only the record's `9.360324825027975e-11` / `1.1312035414413022e-10` and imports
nothing from `qwenlib`.

**Identification control C1** — the record's own frozen EFE asymptote at `x_e = 1.9 a0_can/a0_f`:

| footings | `gamma_v` canonical | `gamma_v` alt |
|---|---|---|
| **record (pinned here)** | **`1.177377080`** (= record to 1e-9) | **`1.212800198`** (= record to 1e-9) |
| banks' rounded pair `9.36e-11` / `1.13e-10` | `1.177371121` | `1.212584087` |
| stale `qwenlib` pair | `1.177405973` | `1.212206936` |

The record's printed number *identifies* the footings; both alternative pairs are excluded.

**Correction to the audit, stated plainly.** Defect 1 says "Every lab number is computed on
slightly wrong footings." That is true of `qwenlib`'s constants. It is **not** true of the click
tables: C2 finds `yN_can/yN_alt = 0.827466407` on all **255** rows whose features are identical
across footings, against `a0_can/a0_alt = 0.827466011` (5e-7; the stale pair's `0.830029` misses
that bar by ~2600x), and C3 recovers `a0_can = 9.360329e-11` (median) from `R·yN·a0·nu_B(yN)`
across footings, against the record's `9.360325e-11`. **The tables MMR1 built already carry the
record's footings** (167/258 rows to 1e-4, 189/258 to 1e-2; the remaining spread reaches 1.4% on
69 rows and sits in the tables' own per-footing mass columns — it is not re-scaled here). So the
re-pin is a constants/successor fix, not a data re-scaling, and the pinned engine now *asserts*
it (C1-C3 run at every data build).

### 2.2 Target data — the record's gates, not the stale rows

`pinned/data_v3.json` (built by `pinned/build_data_v3.py`, 20/20 controls):

| family | v2 | v3 | what changed |
|---|---|---|---|
| SPARC / SLACS / X-COP / KiDS-ISO / KiDS-G11a | 153/70/12/12/8 | same | kept row-for-row |
| HUD-G10c | 105 | 105 | kept; mean log10 R **`-0.3917381` / `-0.4297343`** (C5), the QW9 `-0.3472/-0.3861` reading with different weighting |
| **G13a** | 3 stale rows (mean `-0.0241` / `-0.0629`) | **1 row** | **the independent HSC-SSP (ESH1) level `+0.239 ± 0.028` dex (Z `+8.598`) / `+0.252 ± 0.028` (Z `+9.052`) above form B**; the shape datum `A = +0.028 ± 0.034` (Z `+0.81/+0.79`) **PASSES** and is metadata, not a row; x-vector = the record's own `G-OUT-M3` row (same outer bin 2.06-3.0 Mpc; 63 vs 109 clusters stated, D6) |
| **G2** | 1 measurement row | **2 band rows** | the frozen band `[1.1614, 1.1814]` / `[1.1917, 1.2267]` in the lab's `R = (gamma/anchor)^2` space: `R ∈ [1, 1.034737741]` / `[1, 1.059602201]`; the DR4 measurement (`1.1375 ± 0.0475`, `z_A +0.380`; label UNDECIDED) is metadata |
| total | 364 | 363 | |

G13a and G2 have `< 3` rows, so they are **never sealed**; they are graded by their own frozen
datum tests (§4). G13a's level is out of reach for form B by `z = -8.54 / -9.00`; G2's band is
passed by form B's own `gamma_v` (`1.177377`/`1.212800`, C7) — and by any genome that vanishes at
`z = 0` (D8), which is why a G2 pass is never evidence of a fix.

### 2.3 The v2 click word — the full rule, one implementation

`pinned/grading.py` is the **only** implementation of the decision, imported by the click
engine, the action engine and both reports (`decide()` is the single place the four tests live).
On **each** footing, no wall:

    (A) sealed < law_alone     (B) sealed < family_means
    (C) sealed < 0.8 * null_SEALED   (D) every family |z_k| <= 2

and the target clicks only if every family passes on **both** footings. The null's **sealed**
score is computed (the null population's best genome, its own `(a,b)` from its shuffled search
half, scored on the sealed rows with the within-family shuffle); **a null that cannot be
computed FAILS** — a1's `null is None or ...` loophole is gone. `sealed < law_alone` is tested
(v2's report never tested it). `click_report_v3.py` re-checks every stored entry against
`decide()` and prints **0 mismatches** on 65 entries.

**Twins (`pinned/twins.py`, 8/8 rejected on content).** T1: passes B and the *search-half* null
but not `sealed < law` → v2's report rule would click it, the frozen rule rejects it. T2/T2b:
passes A and B but `sealed >= 0.8 null_SEALED`, or the null is absent → rejected. T3: a flat
`+0.239` dex prediction reaches G13a's level and breaks SPARC (chi2 `5.779` vs law `1.428`) →
not a gate winner. T4: the law is inside the G2 band and 8.5σ from G13a's level → 1/5 gates,
never a click. T5: the stale three-row G13a target (its own mean `-0.024`) read against the
record's datum → `z = -9.40 / -11.25`, rejected. T6: a redshift-only separator (`lz1`) → fails
A-D on both footings.

## 3 · The runs, graded

### 3.1 Click run `v3` (pop 200, seed 20261215, Qwen off — D2)

65 hall entries over 12 `target|footing` keys, 3 076 000 formulas. Component tally over the
entries: **A 63/65, B 16/65, C 4/65, D 19/65; 0/65 pass all four; 0 clicks.** The binding tests
are, in order, the **family-mean bar B** (16/65) and the **sealed null C** (4/65) — exactly the
two bars v2 did not test. 14/65 entries keep SPARC at or below the law's own chi2.

| target\|footing | search | sealed | law | fam | null_SEALED | A B C D | gates | formula |
|---|---|---|---|---|---|---|---|---|
| ALL\|canonical | 0.956 | 0.880 | 2.359 | 0.616 | 1.028 | Y n n n | 0/5 | `-0.092 +0.058*lVb*(lVb + sqrt(fg)*lrta)` |
| ALL\|alt | 0.976 | 0.881 | 2.117 | 0.688 | 0.922 | Y n n n | 0/5 | `-0.160 +0.069*sq(lVb + fg/(lyN+0.2))` |
| CENTRES\|canonical | 0.634 | 0.663 | 3.573 | 0.794 | 0.688 | Y Y n Y | 0/5 | `0.280 - 0.296*log(log(lz1))` |
| G11a\|alt | 0.708 | 0.745 | 0.977 | 0.808 | 0.790 | Y Y n n | 1/5 (G2) | `-0.016 - 0.000*exp(exp(1.637*lrta))` |
| G13a\|canonical | 0.722 | 0.772 | 3.088 | 0.909 | 0.817 | Y Y n Y | 1/5 (G2) | `-0.003 + 1.363*sqrt(lz1)` |
| G2\|canonical | 0.634 | 0.663 | 3.573 | 0.794 | 0.702 | Y Y n Y | 0/5 | `0.280 - 0.296*log(log(lz1))` |
| G10c\|canonical | 1.168 | 1.169 | 1.762 | 1.232 | 1.216 | Y Y n Y | 0/5 | `-9466.8 - 4063.1*(lyN - lSig)` (known artifact class: cancelling huge coefficients, never a click) |

Best both-footings candidates (same formula, each footing on its own fit and its own null):
`sub(lyN, lSig)` on G10c — canonical passes A and B but not C (`1.169` vs `0.973`), alt passes A
and C but not B (`1.180` vs `1.169`), SPARC's alt family drifts (`z = -3.15`) → **0/5, no click**.
Closest overall: `sqrt(lz1)` (above). **The G13a level was not reached by any candidate** (best
`|z| = 3.52`; the datum needs `<= 2`).

### 3.2 Action run `a2` (pop 60, seed 20261216, Qwen off)

63 generations, 7 560 genomes, 17 hall entries, **form_B == law max |d| = 1.834e-12 over all 12
`target|footing` cells** (the control the live action criteria demand at freeze, PASS). 11
entries beat the law on the sealed third of **both** footings (`A` both) and **1** passes the
family-mean bar on both — the same binding constraint as the click side. 6 Lean obligation files
were written (genomes that beat the law on the sealed third of both footings; nothing in them is
proved). Best re-graded candidates: `1/5` (G2 only), and that gate is passed by the form-B seed
itself (`W4`, a stepping stone) — so the honest reading is **no candidate clears the family-mean
bar on both footings, and none clicks**. The q-dependent kernels that do beat the law (e.g.
`F = F_B(z(2 + e^{-q})))`-type wrappers at `q = 2`, `4`, `2 + 1/(q+1)`) improve the HUD target's
`chi2` (2.42 → 2.08) but leave the SLACS `z = +9` and HUD `z = -5` family splits untouched.

## 4 · What this does and does not show

**Shows:** the pinned successorship exists and reproduces the record (C1-C9, 48/48 lane checks,
20/20 build checks); the target tables now carry the record's G13a datum, the G2 band, the 105
HUDs, G11a and the SPARC control; the click rule is the frozen one, including the sealed null
and `sealed < law`, verified against 8 twins; two fresh seeded runs launched, ran, saved and
graded themselves with no click.

**Does not show:** a click. The brute force in one session does not reach one, and the gates'
own numbers say why: form B sits at SLACS `z = +9.28/+9.37`, X-COP `+5.12/+3.41`, HUD
`-6.13/-6.95`, G13a `z = -8.54/-9.00` on the sealed third. A formula must move SLACS and X-COP
**up** while moving HUD **down** and landing G13a's absolute level — with seven per-row
variables. The family-mean bar (16/65) and the sealed null (4/65) are where candidates die.

**Not implemented, named (D7):** `lgext`/`lage` (no per-row record values — inventing them is
forbidden by `CRITERIA_V2` §1), `lconc` (no per-row `r_eff/r_d` in the record; a constructed
proxy would masquerade as data), the law-search population, islands, and no-go class tagging.
The **gates-passed key is computed for every candidate** (five gates, both footings, see the
report and the stored `gates` blocks) and is used to rank candidates; the SEARCH itself still
optimises the lab's frozen mean-chi2 fitness. Wiring the key into the fitness (a discrete
objective, needs a staircase or an island per gate) and giving the genome the absolute scale
the datum gates demand (D1) are the two next steps this lane names.

## 5 · Machinery, checks, disclosures

- **Code:** `pinned/{qwenlib_pinned,build_data_v3,grading,click_engine_v3,click_report_v3,action_engine_v3,action_report_v3,controls,twins}.py`;
  data `pinned/data_v3.json` (sha256 `102325ff…`, deterministic rebuild identical);
  captures `build_data_v3.out`, `controls.out`, `twins.out`, `click_report_v3.out`,
  `action_report_v3.out`.
- **Controls 48/48**, twins 8/8 rejected; 0 engine/report rule mismatches on 65 entries.
- **Disclosures:** D1 (absolute datum gates raw; datum rows never training rows), D2 (Qwen off
  in session 1), D3/D4 (other-footing refits for the out-of-sample card), D5 (SPARC line =
  the record's law on these rows, `1.428164/1.516738`, not the 0.0660 exact-field rms), D6
  (G13a x-vector), D7 (scope), D8 (G2's closed floor: 1e-9 tolerance and its consequence), D9
  (sibling commit `5c980f4410` swept five mid-build files; freeze intact), D10 (session lengths,
  resumable). Sources in `SOURCES.md`.
- **Observed, not this lane's:** while this lane ran, a sibling agent left the LIVE
  `action/action_engine.py` and `action/CRITERIA.md` modified in the working tree (a new `p`
  variable, its D5/D6). This lane neither made nor touched that edit: `pinned/action_engine_v3.py`
  is a copy of the **committed** engine with only the four pinned changes its docstring lists
  (data source, footings, grading module, run dir/seed) — the genome, the walls (W1-W5), the
  sympy derivation and the fitness are the committed code unchanged — and the running a1
  process and its files were never opened for writing.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
