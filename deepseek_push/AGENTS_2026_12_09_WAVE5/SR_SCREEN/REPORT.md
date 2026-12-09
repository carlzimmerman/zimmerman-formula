# SR_SCREEN — no ≤3-parameter screen; four is the floor, and only a pinned boxiness clears the width bar

**Information only. Adopts nothing, changes no gate word, pools no footings.
kappa = 1/2 and 5.41 remain FITTED. No network. Every number below is produced by
the scripts in this folder from the committed ALT1 anchors; the number → script
map is `numbers.json`.**

A screen hit would be a description of data, not a theory. A null here is a null
over a stated grammar; it is not a statement that no screen exists outside it.

---

## 0. Verdict

**No screen `S(log10 T, log10 g_ext)` with ≤ 3 fitted parameters passes the five
frozen ALT1 anchors on both footings with no feature narrower than 0.2 dex.**

The minimum is **4 parameters**, and at 4 parameters the only structure that
clears *both* bars is HALI2's band-pass with its boxiness **pinned** to m = 15
(0.2254 dex) or m = 16 (0.2113 dex). The boxiness is a fitted choice — the
feasible window in m is the continuous interval [14.3, 16.9], with the anchor bar
cutting below and the 0.2-dex bar cutting above — so this is the known
4-parameter object under another name, not a 3-parameter one. `probe_template_m.json` records the scan.

Every other expression that reaches 5/5 does so as a **step function** and is
rejected by the lane's own width criterion:

| object | constants | 5/5 both footings | narrowest feature (dex) | verdict |
|---|---|---|---|---|
| band-pass m = 15 | 3 fitted + m = **4** | yes | **0.2254** | the only acceptable screen; 4 parameters |
| band-pass m = 16 | 3 fitted + m = **4** | yes | **0.2113** | same |
| band-pass m = 20 | 3 fitted + m = 4 | yes | 0.1690 | width fails |
| PySR rational `sigmoid((U+G)²/(U+4.02846))²⁷` | **2** | yes | 0.072 (pole) | width fails; it is singular in the Pal-4/dwarf gap |
| cubic in log T, 4 coefficients | 4 | yes | 0.0681 | width fails |
| shifted cubic `σ(A·U + B·U³ + C)`, U = log T + 25 | 4 | yes | 0.0804 | width fails |
| the LP-feasible 4-term polynomial screens (35–36 of them) | 4 | yes | 0.0013 – 0.1207 | width fails |
| every ≤3-parameter template (51 of them) | ≤ 3 | **no** — best 4/5 | — | anchors fail at Pal 4 (one cubic is 5/5 canonical, 4/5 alt) |
| GP over nested compositions (864,000 evaluations) | ≤ 3 | **no** — best 4/5 | — | anchors fail at Pal 4 |

The closest thing to a hit in the whole lane is the **2-constant rational** PySR
found: `S = sigmoid((U+G)²/(U+4.02846))²⁷`. It is 5/5 on both footings at
40,001-point resolution (SS slack +1.9e-3, P4 slack +1.2e-2) and is in [0,1]
everywhere. It fails because it has a **pole at log10 T = −29.0285**, i.e. exactly
in the 0.4324-dex Pal-4/dwarf gap: the transition is singular, the measured
0.071–0.072 dex is grid-limited, and the true width is zero. The width bar is not a
formality here; it is the only thing standing between the anchors and a step
function.

**A screen hit would not be a carrier hit.** The SEF3 S′ key-variation
obstruction applies unchanged; see section 7.

---

## 1. What was asked, what was read, what was run

Read first: `WAVE5_BRIEF.md`; `HALI2/screen_search.py`, `HALI2/verify_winner.py`,
`HALI2/REPORT.md`; the frozen anchors in
`closure_2026_12_08/ALT1_screen_alternation_g2_g6/alt1.json` (and ALT1_CRITERIA).

Run (all scripts in this folder, all reproducible, no network):

| script | what it does | size |
|---|---|---|
| `basis_lp.py` | exact LP over **every** subset of the 15 monomials up to total degree 4 in (u,g), k = 1..4 | 1,940 bases |
| `probe_families.py` | 57 templates (51 with ≤3 fitted constants): random starts + Nelder–Mead on the exact band loss | per-template, see JSON |
| `probe_cubic.py` / `probe_shift.py` | the cubic route, seeded and audited | 64,000 + seeded |
| `gp3.py` | genetic programming over nested compositions, ≤3 constants, exact band fitness | 864,000 evaluations |
| `pysr_screen.py` | PySR with a custom **Julia** elementwise loss on the anchor bands, `temp_equation_file=True` | 374 points, 24×90×100, 144–243 s |
| `probe_template_m.py` | the band-pass family with boxiness pinned, m = 8 … 24 | 20 values |
| `verify.py` | every candidate re-scored from scratch, both footings, + width | 362 candidates |

Anchors used (identical to HALI2's loader, checked to 1e-12; log10, T in s⁻²,
g_ext in m s⁻²). **Reading (a), G6 central: P4 = NEWTON** — the hard reading and
the one under which HALI2's 4-parameter object is 5/5:

| class | state | log10 T | log10 g_ext (canonical) | log10 g_ext (alt) |
|---|---|---|---|---|
| SS Solar System | SCREEN | −16.0448 … −11.8639 | −9.7212 | −9.7212 |
| WB wide binaries | BOOST | −26.8331 … −22.6059 | −9.7212 | −9.7212 |
| P4 Pal 4 (G6) | **SCREEN** | −28.6015 … −27.7803 | −11.1554 … −10.8997 | −11.1152 … −10.8753 |
| DW 24 dwarfs (MW) | BOOST | −31.6248 … −29.0339 | −11.4772 … −10.4417 | same |
| SP SPARC outer | BOOST | −32.9027 … −29.8330 | −11.4815 … −9.7212 | same |

**The brief's literal anchor line says “Pal 4 <= 0.02”.** That is ALT1's *other*
Pal 4 reading — the P4R1 corner, P4 = LAW (ALT1_CRITERIA §5b) — and under it the
lane is trivial: the required sequence in log T is 1,0,0,0,0, so the
**2-parameter logistic** `S = sigmoid(1.5 (U + 20.0))` is 5/5 on both footings
with a 2.25-dex transition (`probe_p4r1.py`). The same logistic is 4/5 under
reading (a). Since the brief also states that a **4-parameter pass already
exists** (HALI2's band-pass, which reads P4 ≈ 0.99), the lane must be about
reading (a); this report searches (a) and records the P4R1 control so the
distinction cannot be lost.

Definitions. `u = log10 T`, `g = log10 g_ext`, `U = u + 25`, `G = g + 10.5`
(numerical centring only; substituting back is exact). `S ∈ [0,1]` and
SCREEN = S ≥ 0.98, BOOST = S ≤ 0.02.

**Parameter audit.** One fitted parameter = one numeric literal in the
expression, except (i) the exponents −1, 2, 3, which are the declared operators
inv/square/cube, and (ii) the `1/(1+e^{-x})` normalisation, which is the sigmoid
operator. **Any other exponent counts** — otherwise an arbitrary `x**27` would be
free while the band-pass's boxiness m is not. A constant that is *pinned* (chosen
by scanning because only it works) counts, exactly as HALI2 counted m. The column
“eff” in the tables is this audited total.

**Width.** For `S = sigmoid(P)` the 0.98→0.02 width along the gradient is exactly
`7.784/|∇P|`. We measure `min over the S = 0.5 surface of 7.784/|∇ logit S|`,
on a 0.002–0.008 dex grid, over the anchor hull and over a padded domain. This
is the *narrowest* transition, not the widest: an inscribed-disc “thickness”
reports the fat part of a strip and misses a pinched neck, so it is not used for
acceptance.

---

## 2. The structural fact: three parameters cannot cross three times

The required state sequence along u is

```
u:  −33 … −29.8   −28.6 … −27.8   −26.8 … −22.6   −16.0 … −11.9
      BOOST          SCREEN           BOOST           SCREEN
```

i.e. **1, 0, 1, 0** in increasing u, with two windows where the transition must
happen: the WB→P4 rise inside **0.9472 dex** and the P4→DW fall inside **0.4324
dex**. A screen that is a monotone function of any scalar field `P(u,g)` must
have a level set that crosses u three times. At fixed g a linear field in u has
one crossing and a quadratic field two; a 3-coefficient cubic in u has its
extrema at ±sqrt(−A/3B) (or at 0 and one other point), so one of them is always
outside the anchor window and it has at most two crossings there. The LP below
makes this general — over every monomial basis, not just polynomials in u:

**LP over monomial bases (a proof, not a search).** For a fixed basis
`φ1..φk`, the screen `S = sigmoid(θ·φ)` has exactly k coefficients, and the
0.98/0.02 thresholds are one common scale, which can be fixed at ±1 without loss
of generality. Constraints are imposed at every point of a 17×7 grid inside each
anchor rectangle of **both** footings (782 points). That is a *subset* of the
rectangle constraints, so **infeasibility of the sample is infeasibility of the
rectangles**:

| k | bases | feasible |
|---|---|---|
| 1 | 15 | **0** |
| 2 | 105 | **0** |
| 3 | 455 | **0** |
| 4 | 1365 | 237 |

All **575 bases with ≤ 3 monomials are infeasible**; the first feasible bases are
4-term. Of the 4-term bases, 36 are 5/5 on both footings at 401×41; at 1201×121,
**35** survive (the 36th, `1+g+ug+ug3`, misses DW by 6.4e-5). Every one of them
has a narrow neck: **0.0013 to 0.1207 dex** (section 4.2). So in the polynomial
scalar-field class the minimal parameter count is exactly 4, and the 4-parameter
objects are still theatre.

---

## 3. The searches

### 3.1 Template grammar (57 templates; 51 with ≤ 3 fitted constants)

`probe_families.py` sweeps each ≤3-constant template with random starts and
Nelder–Mead on the exact band loss, both footings scored. The template set is a
deliberate extension of HALI2's 53: it adds sign-unrestricted two-variable
logistics, quadratic/cubic fields in U and G, bilinear and rational fields,
on/off stripes with pinned boxiness, products and sums of shared-slope sigmoids,
and the band-pass with m pinned at 8/12/15/16/20. Results
(`probe_families.json`):

* the **only** rows that are 5/5 on **both footings** are `bp_pin_m15`,
  `bp_pin_m16`, `bp_pin_m20` — all three have m pinned and therefore **eff = 4**;
* one non-band-pass row reaches 5/5 on the **canonical** footing at 20,000 starts:
  `cub_uuu`, `S = σ(−33.47 U + 3.010 U³ − 60.0 G)`, 3 constants. It is **4/5 on
  the alt footing** (Pal 4 drops to 0.920, violation 0.058) and its narrowest
  feature is **0.062 dex**; it is neither a both-footing pass nor a smooth screen.
  Both footings doing their job is the reason this is not a hit;
* every other ≤3-constant template tops out at **4/5**, failing Pal 4 with a 0.98
  violation (the monotone one-switch wall of HALI2 §2).

The two-variable templates did not rescue anything: adding g to a ≤3-constant
form either leaves the u-profile monotone (SS and WB share g_ext, so g cannot
separate them there) or leaves Pal 4's g band inside the dwarf envelope.

### 3.2 GP over nested compositions (864,000 evaluations)

`gp3.py`: grammar `+ − × ÷`, square, cube, exp, log, abs, sqrt, inv, tanh,
sigmoid; depth ≤ 4; ≤ 3 constants; every tree evaluated on the exact band
rectangles of both footings (not a point residual). Best objective **11.93**,
which is (10 − 8)·5 + 1.93: **4/5 on both footings** with the Pal-4 violation
1.93. No ≤3-constant tree reached 5/5. (Two GP rows that looked like 5/5 in an
early pass were `sqrt(U)` expressions that are **NaN** over Pal 4/DW/SP; the
scorer now fails on non-finite values. That bug is fixed and noted because it is
exactly the kind of thing that would fabricate a hit.)

### 3.3 PySR with a custom elementwise loss

`pysr_screen.py` uses the band loss as Julia `elementwise_loss`:
`relu(0.98−S)²` on screen points, `relu(S−0.02)²` on boost points, plus a
`[0,1]` barrier; 374 points sampled over both footings' rectangles; operators
`+ − × ÷ square cube exp log sqrt abs inv tanh sigmoid`; 24 populations × 90 ×
100 iterations (216,000 evaluations); `temp_equation_file=True`;
serial-deterministic. 10 equations on the front (144–243 s on two runs). The
zero-loss equation is

```
S = sigmoid( (U + G)^2 / (U + 4.02846) )^27
```

with **2 constants** (4.02846 and the exponent 27). It is 5/5 on both footings at
40,001-point resolution and `S ∈ [0,1]` everywhere. It has a **pole at
U = −4.02846, i.e. log10 T = −29.0285**, sitting in the 0.4324-dex Pal 4/dwarf
gap; the 0.98→0.02 width there is zero (measured 0.0712 dex at a 0.008 grid, and
shrinking with the grid). Rejected: a step, not a screen.

The rest of the front is the same story in slow motion: PySR's best genuine 4/5
is `sigmoid(square(U)/(U+4.0336))` with 1 constant, and its next step is to raise
the same expression to increasing powers — `^-3`, `^-9`, `^-18`, `^-27` — i.e. the
search's own way to satisfy the anchors is to sharpen the step until the pole
does the work. That is exactly the behaviour the 0.2-dex bar exists to reject.

### 3.4 The band-pass with boxiness pinned (the m scan)

`probe_template_m.py`, family
`S = [1 − exp(−|(U−U0)/w|^m)] / [1 + 10^{m(U2−U)}]`, three constants optimised per
pinned m:

| m | anchors | narrowest feature (dex) | passes width |
|---|---|---|---|
| 8, 10, 11, 12, 13, **14.0** | 3/5 | 0.42 … 0.24 | (anchors fail) |
| **14.3** | **5/5** | **0.2364** | **yes** |
| **15.0** | **5/5** | **0.2254** | **yes** |
| **16.0** | **5/5** | **0.2113** | **yes** |
| **16.9** | **5/5** | **0.2000** | **yes** (at the bar) |
| 17.0 | 5/5 | 0.1988 | no |
| 18 | 5/5 | 0.1878 | no |
| 20 | 5/5 | 0.1690 | no |
| 22 | 5/5 | 0.1537 | no |
| 24 | 5/5 | 0.1409 | no |

The two bars intersect on the continuous interval **m ∈ [14.3, 16.9]** (2.6 units
wide; the upper edge is analytic: `7.784/(m ln10) = 0.2` gives m = 16.90). On the
low side the 4.23-dex wide-binary band cannot be flat; on the high side the
low-tide kill is narrower than 0.2 dex. **m is therefore a fitted continuous
parameter** — pinning it to 15 is a choice informed by the anchors, and the
audited object has four parameters, not three.

---

## 4. What passes at 4 parameters

### 4.1 The band-pass (the only acceptable object)

```
S(T) = [1 − exp(−|log10(T/T0)/w|^m)] / [1 + (T2/T)^m]

T0 = 1.9953e-25 s^-2   w = 2.78 dex   m = 15   T2 = 1.2023e-29 s^-2
```

5/5 on both footings; narrowest feature 0.2254 dex; `probe_template_m.py` finds
the equivalent points with m = 15 (0.2254) and m = 16 (0.2113). This is HALI2's
object re-derived from the frozen anchors; the lane adds nothing to it and
claims nothing from it. It is **not** a hit under the ≤3 bar.

### 4.2 The polynomial / cubic screens (all rejected on width)

The LP's 237 feasible 4-term bases include 36 that are 5/5 at 401×41 (35 at
1201×121). Every one is a step: narrowest features **0.0013 – 0.1207 dex**. The
best of them,

```
S = sigmoid(2129 − 25.88 u² − 1.462 u³ − 0.02265 u⁴)
```

is 5/5 on both footings and has a 0.1041-dex neck. The plain cubic in log T
(4 coefficients) is 5/5 with **0.0681 dex**; the 3-constant shifted cubic
`σ(A·U+B·U³+C)` with U = log T + 25 (the shift is a fourth literal) is 5/5 with
**0.0804 dex**. `probe_shift.py` records the audit; the three 3-coefficient cubic
subsets are LP-infeasible, so the cubic route cannot even reach the anchors
without its fourth constant.

### 4.3 Why the width bar is load-bearing

Both the PySR rational and the cubic pass the anchors *because* they put a near-
discontinuity where the anchors leave a gap: between Pal 4 and the dwarfs
(0.4324 dex). The anchors alone therefore cannot distinguish a screen from a step
function. The lane's 0.2-dex floor is what does; every 5/5 object except the
band-pass fails it by a factor 1.7–150.

---

## 5. Best 50

`best50.json` / `verify_results.json`. The top of the ranking (all 5/5 on both
footings, sorted by audited parameters and then by width):

| # | source | expression | np | eff | width | why not |
|---|---|---|---|---|---|---|
| 1 | PySR | `(1+exp(-(G+U)²/(U+4.02846)))^-27` | 2 | 2 | 0.0723 | pole in the P4/DW gap |
| 2–6 | template | band-pass m=15 (`U0`≈0.33, `w`≈2.82, `U2`≈−3.92) | 3 | **4** | 0.2254 | m is fitted |
| 7–11 | template | band-pass m=16 | 3 | **4** | 0.2113 | m is fitted |
| 12–16 | template | band-pass m=20 | 3 | **4** | 0.1690 | width |
| 17 | reference | pinned band-pass m=16 | 3 | 4 | 0.2113 | m is fitted |
| 18 | reference | HALI2 band-pass m=15 | 4 | 4 | 0.2254 | 4 parameters |
| 19–53 | basis_lp | 35 four-term polynomial screens | 4 | 4 | 0.0013–0.1207 | width |
| — | GP | best ≤3-constant tree | ≤3 | ≤3 | — | 4/5, Pal 4 |
| — | templates | best non-band-pass ≤3 | ≤3 | ≤3 | — | 4/5, Pal 4 |

No row is `acceptable` (5/5 both footings ∧ eff ≤ 3 ∧ width ≥ 0.2 ∧ S∈[0,1]).
`verify.py` reports: **53 rows are 5/5 on both footings; exactly 1 of those has
eff ≤ 3 — the 2-constant PySR rational — and its narrowest feature is 0.0723 dex;
0 rows are acceptable.**

---

## 6. Carrier caveat (SEF3) — stated explicitly

**A screen hit is not a carrier hit.** Even if a 5/5 screen existed at ≤3
parameters, it would only be a description of the five anchor bands. The SEF3
no-go is untouched by anything in this lane:

* in the record's carrier (C5/khronon + the SEF2 cross term), the S′
  key-variation term `(2/3) ∂_i∂_j[S′(T) W_Q c² X^TF_ij / K]` is present with the
  same operator and the same coefficient at any background constant `u` — the
  cross term changes it only by the exact rescaling `(1−u)⁻²`;
* the solar quadrupole stays **1.4286 / 1.6023 × Park** (canonical/alt), so
  **G1 stays FAILS** (Park's line 5.2e-27 s⁻²; Hees is met, Park is not);
* G2's carrier row stays FAILS; no gate word moves here.

The screen's *shape* is not the carrier's problem. A screen that passes the
anchors would still have to be carried by an action in which S′ does not produce
the solar quadrupole — and SEF3 proves that the constant-`u` cross term cannot do
that. Nothing in `SR_SCREEN/` is a claim otherwise.

---

## 7. Proven vs assumed

**Proven by enumeration / LP** (within the stated classes):
* all 575 monomial bases with ≤3 coefficients are LP-infeasible on a subset of
  the rectangle constraints, hence infeasible on the rectangles: no screen
  `sigmoid(θ·φ)` with ≤3 polynomial features of total degree ≤4 can pass, for
  **any** coefficient values;
* all 36 LP-feasible 4-term bases that reach 5/5 have a narrowest feature
  ≤0.121 dex, so none is acceptable under the lane's width bar;
* the band-pass family with m pinned reaches 5/5 and clears the width bar only on
  the continuous interval m ∈ [14.3, 16.9]; outside it either the anchors or the
  0.2-dex bar fails.

**Proven by exact scoring** (not proof over a continuum): the tables of anchor
minima/maxima and widths, at 1201×121 (and re-checked at 40,001 points for the
closest object). The band-pass numbers reproduce HALI2's 4,001-point values.

**Not proven / assumed**:
* the 57-template list, the GP grammar and the PySR operator set are finite
  grammars; a null over them is a null over them, not over all mathematics;
* the anchors themselves (ALT1's frozen bands, the G6 central Pal 4 reading, the
  SP g_ext envelope which has no field on record);
* that a 0.2-dex feature is "theatre" — that is the lane's pre-registered
  criterion, not a physical theorem.

**Not claimed**: that no screen exists; that any 5/5 object is physical; that any
gate word moves.

---

## 8. Files

| file | content |
|---|---|
| `anchor_bands.py` | ALT1 anchors, both footings, both Pal 4 readings; cross-checked against HALI2's loader |
| `screen_lib.py` | vectorised template grammar (57), exact band scorer, two width metrics |
| `basis_lp.py` | the LP no-go over all monomial bases, k = 1..4 |
| `basis_widths.py` | the narrowest-transition audit of the 5/5 four-term bases |
| `probe_families.py` | template grammar search (random + Nelder–Mead) |
| `probe_cubic.py`, `probe_shift.py` | cubic route and its audit |
| `gp3.py` | GP over nested compositions, ≤3 constants |
| `pysr_screen.py` | PySR with the custom band loss |
| `probe_template_m.py` | the pinned-boxiness band-pass scan |
| `probe_p4r1.py` | the P4R1-corner control (the brief's literal “Pal 4 ≤ 0.02”) |
| `expr_eval.py` | AST parser, parameter audit, exact re-scoring |
| `verify.py` | final verification of all 362 candidates |
| `make_numbers.py` | assembles `numbers.json` with provenance |
| `basis_lp.json` | every basis, LP status, feasible θ |
| `basis_lp_widths.json` | narrowest-transition widths of the 5/5 four-term bases |
| `probe_families.json` | template rows |
| `probe_cubic.json`, `audit_cubic.json` | cubic rows and audit |
| `gp3_results.json` | GP finalists |
| `pysr_equations.json` | PySR front |
| `probe_template_m.json` | the m scan |
| `probe_p4r1.json` | the P4R1 control |
| `verify_results.json`, `best50.json` | the final 50, with widths and the accept flag |
| `numbers.json` | every number with the script that produced it |
| `*.out` | raw stdout of each run |

Run order (all exit 0 in `run_all.log`): `basis_lp.py` → `basis_widths.py` →
`probe_families.py` → `probe_cubic.py` → `probe_shift.py` → `gp3.py` →
`probe_template_m.py` → `probe_p4r1.py` → `pysr_screen.py` → `verify.py` →
`make_numbers.py`. `verify.py` tolerates missing inputs (it then reports fewer
candidates) but the list above is the order that reproduces the paper numbers.

