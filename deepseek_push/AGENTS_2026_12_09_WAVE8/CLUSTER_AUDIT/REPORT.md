# CLUSTER_AUDIT — the 17 % debt and the bin-1 budget

**RESULT (no gate word changes): G13a stays FAILS and G11a stays FAILS.** The ZN1 "17 % normalisation
debt" is **not a debt of the record**: it is the difference between G13A_FIRST's own re-implementation
(built with f★ = 0.20 and an r⁻³ tail from 2.2 R₅₀₀) and the record's graded baryon budget
(f★ = 0.034 / 0.0615 and GC2's r⁻²·⁷⁷⁷ tail from R₅₀₀). Run with the record's inputs, the same
re-implementation reproduces the side value (31.34 / 18.78 against DR6's directly evaluated
31.62 / 18.88; 1.7 % from RTG13's interpolated 32.05 / 18.99) and the 0.826 factor becomes **1.017**.
Applied as an anchor-only correction the debt
overcorrects: it raises the stacked S1/ZN1 ratio by 21.1 % where the consistent f★ fix raises it by
7.4 %, and even the lane's own debt leaves **G-MID-T3 at +2.81 / +3.10**, over the frozen line 2.
With the graded f★ applied consistently, G-OUT-M3 on the deciding ZN4/KiDS-1000 cell still reads
**+2.68 / +2.34** — over the line — while the KiDS-Legacy cell reads +1.89 / +1.95. The row does not
move.

For G11a, bin 1 at 0.762 Mpc needs **3.78 × the region's charge budget = 20.46 charge per region
baryon** against the cosmic 5.41, and the demand sits **outside** the turnaround sphere
(r_ta = 0.691 Mpc < 0.762 Mpc). A *homogeneous* share of 20.46 is excluded by the record's own CMB
background at catastrophic size (H(1100) × 1.662, z_eq × 3.35, **r_s −45.4 % = 1889 × the measured
100 θ\* error**; the record's own two CMB fits pin X at 5.2137 / 5.4096). A *local* (1-halo) share is
**not covered by G14 at all** — the owner's decision says the 1-halo redistribution is NOT EVALUATED —
so formally it can exceed 5.41 without violating G14's stated bound, but it is not form B (the charge
is locked to the baryon current, so q is constant), it needs a **compensated shell** (2.78 × the
region's baryons; a deficit sphere of R ≥ 2.70 Mpc at the cosmic mean), and the record has no profile
that supplies it: the only committed profile that closes 0.5–1.1 Mpc (the point ceiling) fails the
inner groups at −118.9 σ. G11a also fails independently at 1.3–2.7 Mpc and on χ².

Written 2026-12-09, lane 4 of Wave 8. kappa = 1/2 and 5.41 are FITTED. Footings never pooled (each
number below is labelled canonical / alt; ZN4's committed cells exist on canonical only and no alt
number is invented). Cold dark energy is the record's gravitating field component, never a particle.
No network. **Adopts nothing; changes no gate word.**

- Code: `audit_g13a.py` (11 checks, exit 0; ~30 s), `audit_g11a.py` (8 checks, exit 0; ~1 s),
  `merge_numbers.py`.
- Outputs: `audit_g13a.out`, `audit_g11a.out`, `numbers_g13a.json`, `numbers_g11a.json`, `numbers.json`.

---

## 1. The two questions

1. **G13a.** G13A_FIRST reports that its ZN1 re-implementation is 17 % above RTG13's committed side
   calculation (`32.05 / 18.99` M☉/pc² at 1.711 / 2.488 Mpc), that dividing the model/ZN1 ratio by the
   0.826 factor passes its OUTER band (Z +0.52 / +1.34), and that it does not adopt the factor because
   "RTG13 and DR6 both call those numbers a side calculation, not the grader's number". Is the debt
   real, and does the profile + debt pass?
2. **G11a.** Bin 1 needs 3.4–3.8 × its charge budget (~20 units/baryon against 5.41). Can a cluster
   charge share exceed the cosmic 5.41 without violating G14's CMB bound? If yes, what profile and
   what CMB cost?

## 2. G13a — where 0.826 comes from (the provenance is exact)

RTG13's SI table quotes `32.046948 / 18.990407` M☉/pc² at 1.7107 / 2.4878 Mpc. Those are **log-log
interpolations** of DR6's `dr6_post.out` side values `41.5 / 25.77 / 14.57` at 1.42 / 2 / 3 Mpc:

| quantity | 1.7107 Mpc | 2.4878 Mpc |
|---|---|---|
| DR6 side values (41.5 / 25.77 / 14.57 at 1.42 / 2 / 3) | — | — |
| log-log interpolation (what RTG13 commits) | 32.027 | 18.959 |
| RTG13 `rtg13_carry.json` | 32.046948 | 18.990407 |
| DR6's own algorithm evaluated **directly** at the two radii | **31.621** | **18.879** |
| lane's ZN1 re-implementation at f★ = 0.20 (committed) | 37.782 | 23.606 |
| lane's ZN1 re-implementation at the record's f★ = 0.034 + GC2 tail | **31.34** | **18.78** |

The provenance checks pass (A1 max rel dev 1.6 × 10⁻³; A2 the DR6 algorithm reproduces 41.5 / 25.77 /
14.57 to 9.8 × 10⁻⁴). The interpolation error is +1.3 % / −0.4 % — a few per cent, not 17 %.

Two facts dismantle the debt as a *normalisation* claim:

1. **DR6 calls the number what it is.** `dr6_post.out`/`README.md`: "a side calculation, not the
   grader's number"; its limits add "`dr6_post.py`'s ΔΣ scale is a median-cluster estimate". RTG13's own
   independent SI check gives **1.96 / 1.86** for the median-cluster ratio against the grader's band
   ratio **1.50 / 1.49** and attributes the +30 % gap to the model side ("DR6's side values describe one
   median cluster with the mass cut at the zoom's edge, not the stack-weighted prediction with its
   tail"). A median-cluster absolute ΔΣ is therefore not a multiplicative normalisation of a stacked
   amplitude; the 17 % sits inside the 30 % the record already documents.
2. **The record's own ZN1 and ZN4 agree at the same cell.** `zn1_results.json` (ZN1, eRASS1's own gas
   scale) against `zn4_results.json` (ZN4, gas +0.005):

   | cell | ZN4 pred | ZN1 f★ 0.034 pred | ratio | ZN1 f★ 0.0615 pred | ratio |
   |---|---|---|---|---|---|
   | h 0.672 | 1.040287 | 1.032940 | **0.9929** | 1.050420 | 1.0097 |
   | h 0.686 | 1.021575 | 1.013672 | **0.9923** | 1.031395 | 1.0096 |

   The record's own ZN1 → ZN4 model difference is **0.7–1.0 %**, not 17 %. Whatever the 0.826 measures,
   it is not a ZN1-vs-ZN4 normalisation debt.

## 3. G13a — what the 0.826 actually is: the lane's own baryon inputs

The lane's median ZN1 is reproduced exactly (47.91 / 30.83 / 18.09 at 1.42 / 2 / 3 and 37.78 / 23.61 at
1.711 / 2.488; D1 rel dev 0). Re-running the *same* `zn1_profile` with the record's graded baryon
inputs — f★ = 0.034 and X73's GC2 tail (r⁻²·⁷⁷⁷ from R₅₀₀, cut at the self-consistent r_ta) — moves the
median profile to:

| variant | ZN1 ΔΣ 1.42 / 2 / 3 | ZN1 ΔΣ 1.711 / 2.488 | factor to RTG13 |
|---|---|---|---|
| lane, f★ 0.20, r⁻³ from 2.2 R₅₀₀ | 47.91 / 30.83 / 18.09 | 37.78 / 23.61 | **0.8260** |
| record, f★ 0.034, r⁻²·⁷⁷⁷ from R₅₀₀ | 39.26 / 25.45 / 14.12 | **31.34 / 18.78** | **1.0167** |
| record, f★ 0.0615, r⁻²·⁷⁷⁷ from R₅₀₀ | 40.57 / 26.23 / 14.64 | 32.35 / 19.43 | 0.9839 |
| f★ 0.034, lane shape (r⁻³ from 2.2 R₅₀₀) | 39.10 / 25.67 / 14.83 | 31.37 / 19.35 | 1.0014 |
| f★ 0.20, record tail shape | 47.70 / 30.39 / 17.08 | 37.45 / 22.74 | 0.8453 |

With the record's inputs the re-implementation lands on DR6's **direct** 31.621 / 18.879 to **0.88 %**
(D3). The factor 0.826 is the f★ term (0.20 → 0.034 lowers the median ZN1 by 17.0–20.5 %) plus a ~1–3 %
shape term (r⁻³/2.2 R₅₀₀ vs r⁻²·⁷⁷⁷/R₅₀₀); it is a calibration of the lane's *inputs*, not of the
record's ZN1.

**This matters for how the correction is applied.** A change of f★ is not an anchor-only rescaling: it
moves the model S1 (charge = 5.41 × baryons) as well as the anchor ZN1. The stacked S1/ZN1 ratios
(the lane's committed numbers are reproduced exactly):

| model | OUTER (bins 6–7) | MID (bins 3–5) |
|---|---|---|
| lane: S1 f★ 0.20, anchor f★ 0.20 | 1.1128 / 1.1210 | 0.7408 / 0.7468 |
| hybrid: S1 f★ 0.20, anchor f★ 0.034 | 1.3872 / 1.4009 | 0.8886 / 0.8962 |
| **consistent: S1 f★ 0.034, anchor f★ 0.034** | **1.1953 / 1.2071** | **0.7657 / 0.7722** |
| consistent: S1 f★ 0.0615, anchor f★ 0.0615 | 1.1885 / 1.2006 | 0.7642 / 0.7714 |
| f★ 0.034 with the lane's tail shape | 1.1588 / 1.1680 | 0.7545 / 0.7609 |
| fully consistent: S1 from the record's own baryons (GC2 tail), f★ 0.034 | 1.0899 / 1.0938 | 0.7813 / 0.7887 |

(h 0.672 / h 0.686. The ratio is not common-mode: lowering f★ shrinks the fair-share R₂₀₀ and
concentrates the ZN1 cold halo, so the anchor falls faster at 1.7–2.5 Mpc than S1 does.)

The lane's debt is the **hybrid row in kind**: it keeps S1 at f★ = 0.20 and corrects only the anchor.
Its r/0.826 = **1.3471** is **+12.7 %** above the consistent f★ correction (1.1953, E4). The 12.7 % is
the model leg the lane never moved — the overcorrection that turns a +2.7 σ miss into a +0.5 σ "pass".

## 4. G13a — what the consistent f★ actually does, and the row's word

| model (canonical) | G-OUT-M3 KLC-1 h0672 / h0686 | G-OUT-M3 ZN4/KiDS-1000 h0672 / h0686 | G-MID-T3 ZN4 h0672 / h0686 |
|---|---|---|---|
| lane, f★ 0.20 (committed) | +2.64 / +2.54 | +3.41 / +3.06 | +3.78 / +4.03 |
| lane's debt applied (r/0.826) | +0.52 / +0.91 | +1.34 / +1.08 | **+2.81 / +3.10** |
| hybrid (anchor-only f★ 0.034) | +0.15 / +0.61 | +0.99 / +0.71 | +2.86 / +3.15 |
| **consistent f★ 0.034** | **+1.89 / +1.95** | **+2.68 / +2.34** | **+3.62 / +3.88** |
| consistent f★ 0.0615 | +1.95 / +1.99 | +2.74 / +2.39 | +3.63 / +3.88 |
| fully consistent (S1 from the record baryons), f★ 0.034 | +2.85 / +2.73 | +3.61 / +3.29 | +3.52 / +3.78 |

Alt footing, KLC-1 (the only cell with both footings committed): the lane's debt gives +0.52 / +0.91;
the consistent f★ = 0.034 gives +1.89 / +1.95; the lane's committed f★ = 0.20 gives +2.64 / +2.54.
ZN4's committed cells are canonical only; no alt number is invented.

Three readings:

1. **The lane's debt pass is a hybrid artefact.** It is only obtainable by leaving S1 at the wrong f★.
   The consistent correction is +7.4 % on the ratio, not +21.1 %. Across every consistent baryon
   treatment the OUTER ratio spans **1.0899–1.2071**; the lane's debt needs **1.3471**, above the top
   of that range by 11.6 % and above its bottom by 23.6 %. Nothing in the record supplies the extra.
2. **Even the consistent correction does not pass the deciding cell.** The frozen 15-key set is ZN4's
   KiDS-1000 stack; G-OUT-M3 there needs pred ≥ 1.3240 (Z ≤ 2) and the consistent model gives
   1.2434 / 1.2332 → **Z +2.68 / +2.34** (E2). KiDS-Legacy is kinder (1.2402 / 1.2304, Z +1.89 /
   +1.95) but it is not the cell the row was frozen on. The fully consistent reading (S1 from the
   record's own baryons) is worse, +3.61 / +3.29.
3. **The MID band kills the row independently.** G-MID-T3 is over 2 in every variant: the lane's own
   +3.78 / +4.03, the lane's debt +2.81 / +3.10, the consistent f★ +3.62 / +3.88 (E3). A model that
   fixes the outer shape by moving charge outward breaks the middle band — the same statement the lane
   itself makes in §3 of its report, and the debt does not repair it.

**The kill, and the word.** The debt is arithmetically real but it is not a normalisation of the record;
applied as an anchor-only correction it is a bookkeeping artefact (it double-counts the lane's own
f★ = 0.20). And even granted, the row fails G-MID-T3. **G13a stays FAILS; no gate word changes.**
What the audit does add, without moving the word: the lane's f★ = 0.20 is an input mismatch against the
f★ = 0.034 the cell is graded at (X73's measured value, which is the f★ of the record model it anchors
on), and fixing it moves the outer miss from +3.41 / +3.06 to +2.68 / +2.34 on the deciding cell — a
genuine 0.7 σ improvement, not a pass. The remaining gap is the profile, exactly as the lane said; it is
smaller than the lane's own bracket suggested.

## 5. G11a — the bin-1 budget, from the committed data

B21's Fig-3 stack (bias-corrected, reproduced from the committed files to 0; A1) and the record's own
rule-6 layout (X = 59.486123673272104 canonical / 59.50285020948403 alt; M_b = 1.6728067574862778 × 10¹⁰
M☉; r_ta = 0.6911 Mpc):

| R (Mpc) | ESD data | M_req (M☉) | X M_b (M☉) | M_req / X M_b | charge per region baryon |
|---|---|---|---|---|---|
| 0.561 | 1.920 | 1.898 × 10¹² | 9.299 × 10¹¹ | 1.907 | 10.32 |
| **0.762** | **2.061** | **3.764 × 10¹²** | **1.012 × 10¹²** | **3.782** | **20.46** |
| 1.036 | 1.281 | 4.324 × 10¹² | 1.012 × 10¹² | 4.345 | 23.51 |

The alt footing gives 3.781 / 4.344 and the same 20.46 per baryon (the ratios differ by 1 × 10⁻³).
The "charge per region baryon" column is (M_req / X M_b) × 5.41: the region's baryons are X/5.41 M_b,
so a share of 20.46 is what the 0.762 Mpc datum asks for against the cosmic 5.41 — the brief's ~20.

Two structural facts:

- **The demand is outside the region.** r_ta = 0.6911 Mpc < 0.762 Mpc: at the two outer radii the
  measurement sphere is larger than the turnaround sphere the record's charge budget is defined on.
- **The excess is not a rounding error.** ΔQ = M_req − X M_b = **2.769 × 10¹² M☉** at 0.762 Mpc, i.e.
  5.118 × 10¹¹ M☉ of baryons at 5.41 = **2.78 × the region's entire baryon content** (1.839 × 10¹¹ M☉).

## 6. G11a — the homogeneous CMB cost (excluded)

The record's own z = 1100 background (`K1_CMB`, from F1A B2: ω_b 0.02236, ω_d 0.1209, h 0.674):
ρ_b = 5.6054 × 10⁻¹⁹, ρ_d = 3.0308 × 10⁻¹⁸, ρ_d/ρ_b = **5.4070**, ρ_d/ρ_tot = **0.6330**,
ρ_r = 1.1970 × 10⁻¹⁸ kg/m³, H(1100) = 5.1744 × 10⁻¹⁴ s⁻¹.

Raising the share homogeneously to the bin-1 value:

| share q (per baryon) | ρ_d (kg/m³) | H(1100) × | z_eq × | r_s × | r_s shift | ρ_d/ρ_tot |
|---|---|---|---|---|---|---|
| 5.41 (record) | 3.031 × 10⁻¹⁸ | 1 | 1 | 1 | 0 | 0.633 |
| 10.82 (×2) | 6.065 × 10⁻¹⁸ | 1.278 | 1.84 | 0.736 | −26.4 % | 0.775 |
| **20.46 (bin 1, 0.762)** | **1.147 × 10⁻¹⁷** | **1.662** | **3.35** | **0.546** | **−45.4 %** | **0.867** |
| 23.51 (bin 1, 1.036) | 1.318 × 10⁻¹⁷ | 1.766 | 3.82 | 0.511 | −48.9 % | 0.882 |

(The scalings are the standard fixed-ω_b/ω_γ ones: H ∝ √ρ_tot, z_eq ∝ ρ_m, r_s ∝ 1/√ρ_m in the matter
era. They are scaling estimates, not a Boltzmann run — no network, and the kill does not need one.)

The record's own acoustic scale is `100 θ* = 1.04101 ± 0.00025` (CSA1's table, 0.024 %). A homogeneous
raise to 20.46 shifts r_s by 45.4 % = **1889 × the 1 σ error** (B1); even the ×2 case shifts r_s by
26.4 % (1100 σ_θ). And the share is not free: the record's own two CMB fits give **X = 5.2137** (B6P,
H0 free, χ² = 3732.7558) and **X = 5.4096** (B5c, tied, χ² = 3740.1571, Δχ² = +7.40) — a 3.6 % spread;
the bin-1 need is **77 ×** that spread above the tied fit (B2). So **a homogeneous cluster share of
~20 per baryon is excluded by G14's own CMB background at ~1900 σ.** No profile can rescue a uniform
raise; the share itself is the problem.

## 7. G11a — the local (1-halo) branch: what G14 does and does not cover

G14's pass is "by construction: the share 5.41 is fitted to the CMB; on the primary-CMB likelihood LCDM
3732.7550, form B 3732.7558" (CLOSURE_SHEET). The owner's decision of 2026-11-09 states in terms:
"Growth, forest, CMB lensing: pass, carried from the cold reference; **the 1-halo redistribution is NOT
EVALUATED**". The primary CMB is at z = 1100; B21's lenses are at z ≈ 0.23–0.37. A charge excess that
exists only in clusters at late times is invisible to the recombination-era CMB, and G14 never graded
that channel.

**So formally yes: a cluster charge share can exceed 5.41 without violating G14's *stated* bound** —
but only because G14 does not cover it. The cost is not a CMB χ²; it is that the excess has to be a
new, spatially varying share:

- **It is not form B.** The charge is locked to the baryon current (`J^μ = |q| u^μ`), so the local
  charge density is the baryon density at 5.41 per baryon *everywhere*. A cluster at 20.46 is a
  different q in that region — the free charge the record's own G0b lane fails to derive
  (`V = μ²σ²/2` is scale-invariant, so any share, and a fortiori any spatial variation of it, is a
  solution).
- **It needs a compensating shell.** Total charge is conserved: the 2.769 × 10¹² M☉ excess per lens
  must be drawn from a deficit of 5.118 × 10¹¹ M☉ of baryons = **2.78 × the region's baryons**. At the
  cosmic mean baryon density (6.205 × 10⁹ M☉/Mpc³ from Ω_b = 0.0492, h = 0.674) a total (100 %)
  deficit needs 82.5 Mpc³, i.e. a sphere of **R ≥ 2.70 Mpc** around each lens (r_ta = 0.69 Mpc); a
  partial deficit needs more volume. The profile the data ask for is a *shell* at 0.7–1.0 Mpc —
  10.32 / 20.46 / 23.51 charge per region baryon at 0.561 / 0.762 / 1.036 Mpc — with the inner
  0.08–0.45 Mpc shape unchanged.
- **No committed profile does that.** The point-charge ceiling (all of X M_b at r = 0) is the only
  profile that closes 0.5–1.1 Mpc (G1M −0.023 dex, −1.16 σ), and it puts G100 at **−0.928 dex
  (−118.9 σ)**, χ² 17,832/48 (C2). The data want the charge extended inside 0.45 Mpc and concentrated
  at 0.7–1.0 Mpc at once; one profile cannot be both, and the shell's total (3.78 × the budget) is
  outside the budget anyway.

The CMB cost of the only version that G14 cannot exclude (a compensated late-time shell) is **zero at
recombination**, by construction: the mean share is unchanged and clusters do not exist at z = 1100.
The late-time CMB-lensing/ISW cost of such a shell is not computed anywhere in the record, and this
lane does not invent one. What the record *does* say is that the channel is not evaluated — so G14's
pass cannot be used as permission either.

## 8. G11a — the row's independent failures, and the word

Even if the charge were available, the row fails on its own committed numbers (D1):
B1 canonical P1+2h has χ² = 214.60/48 (pass line 73.68), G1M +0.052 dex (+2.49 σ), G3M −0.213 dex
(−7.28 σ); alt reads +0.030 (+1.48 σ), −0.215 (−7.33 σ), χ² 198.59. The 0.5–1.1 group is 0.006 dex
past the 2 σ line on canonical; the row fails independently at 1.3–2.7 Mpc and on the overall χ².

**The word.** The bin-1 charge, taken as a share, **does exceed the CMB**: as a homogeneous share it is
excluded at 1889 σ_θ; as a local share it is not excluded by G14 but is not form B, needs 2.78 × the
region's baryons in a compensated shell, and has no committed profile. **G11a stays FAILS; no gate
word changes.**

## 9. The kill, and both words

The brief's kill: *if the debt is a bookkeeping artefact and the bin-1 charge exceeds the CMB, both
rows stay FAILS.*

- **The debt is a bookkeeping artefact** in the operative sense: the 0.826 is the lane's f★ = 0.20 /
  r⁻³ input against the record's graded f★ = 0.034 / r⁻²·⁷⁷⁷ input, not a ZN1 → ZN4 normalisation
  (the record's own ZN1 and ZN4 differ by 0.7–1.0 % in pred). Applied anchor-only it overcorrects by
  12.7 % against the consistent f★ fix, and even granted it leaves G-MID-T3 over 2.
- **The bin-1 charge exceeds the CMB** as a homogeneous share at ~1900 σ; the only surviving version
  is the local compensated shell, which the record cannot supply and G14 does not cover.
- **Both rows stay FAILS.** G13a: even at the correct f★, G-OUT-M3 on the deciding KiDS-1000 cell is
  +2.68 / +2.34 and G-MID-T3 is +3.62 / +3.88. G11a: bin 1 needs 3.78 × its budget at 0.762 Mpc — an
  excess of 2.78 × the region's baryons — outside r_ta, and the row fails on χ² and the 1.3–2.7 Mpc
  band regardless.

## 10. Checks and files

`audit_g13a.py` (exit 0; every check PASS):

| id | check | result |
|---|---|---|
| A1 | RTG13's 32.05 / 18.99 is the log-log interpolation of DR6's 41.5 / 25.77 / 14.57 | PASS, 1.6 × 10⁻³ |
| A2 | DR6's algorithm reproduces 41.5 / 25.77 / 14.57 at 1.42 / 2 / 3 | PASS, 9.8 × 10⁻⁴ |
| C1 | the record's own ZN1 and ZN4 preds agree at the same cell (no 17 % model gap) | PASS, max 0.97 % |
| D1 | the lane's median ZN1 is reproduced (47.91 / 30.83 / 18.09; 37.78 / 23.61) | PASS, 0 |
| D2 | the 0.826 factor is reproduced from the committed side values | PASS, 0.826040 |
| D3 | with the record's baryon inputs the lane's ZN1 reproduces DR6's ZN4 side value | PASS, 0.88 % |
| E1 | the lane's debt leaves G-MID-T3 over 2 | PASS, +2.81 / +3.10 |
| E2 | the consistent f★ leaves G-OUT-M3 over 2 on the deciding ZN4/KiDS-1000 cell | PASS, +2.68 / +2.34 |
| E3 | G-MID-T3 is over 2 in every variant | PASS |
| E4 | the lane's debt overshoots the consistent f★ correction by > 10 % | PASS, +12.7 % |
| E5 | the lane's debt lies outside the whole consistent-baryon range of the OUTER ratio | PASS, 1.347 > 1.207 |

`audit_g11a.py` (exit 0; every check PASS):

| id | check | result |
|---|---|---|
| A1 | the committed Fig-3 file reproduces G11A_FIRST's bin-1 data | PASS, 0 |
| A2 | bin 1 at 0.762 Mpc needs 3.4–3.8 × the region's charge | PASS, 3.782 |
| A3 | the bin-1 demand is outside the turnaround sphere | PASS, r_ta 0.6911 < 0.762 |
| B1 | a homogeneous raise to the bin-1 share shifts r_s ≫ the θ\* error | PASS, 1889 σ_θ |
| B2 | the record's own two CMB fits pin X to a few per cent | PASS, 3.6 % |
| C1 | the record's CMB pass does not cover the 1-halo redistribution | PASS, NOT EVALUATED |
| C2 | the profile that closes 0.5–1.1 (point ceiling) is excluded by the inner groups | PASS, −118.9 σ |
| D1 | the row fails independently of 0.5–1.1 (χ² and the 1.3–2.7 band) | PASS, 214.6 vs 73.68; −7.28 σ |

Files: `audit_g13a.py` → `audit_g13a.out`, `numbers_g13a.json`; `audit_g11a.py` →
`audit_g11a.out`, `numbers_g11a.json`; `merge_numbers.py` → `numbers.json`. All read committed inputs
only (F1's kernels, X2's projectors, X7's stack, the LFX1 cache, KLC1, ZN4, ZN1, DR6, RTG13, the B21
Fig-3 files, K1_CMB, CSA1, the owner's decision); no network, no fit, no gate word.

Adopts nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled. No gate word changed.
