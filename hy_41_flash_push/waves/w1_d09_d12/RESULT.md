# D09 + D12 RESULT — wave 1, 30 December 2026

Information only; adopts nothing; moves no gate word; `kappa = 1/2`, `5.41` and `L*` FITTED;
footings canonical / alt never pooled; cold dark energy is a gravitating field component,
never a particle. Every number below is printed by `d09_kinetic.py` or `d12_tiltfree.py`
(run as `python3 -B -W ignore`, both exit 0). Criteria were frozen in `FROZEN_CRITERIA.md`
(plus amendment A1, written before any D12 number) before the runs.

---

## D09 — the three words

**1. `K = 500 cm^2/g`: REFUTED as a derivation from `(a0, D0, eps)`.** The refutation is a
counted no-go, not a list of failed guesses. The dimension matrix of `{K, G, c, a0}` has
`rank = 3` and `nullspace dim = 1`, with the unique vector `(1, -1, 0, 1)`: the **only**
dimensionless number the action's constants can form with `K` is

    X = K a0 / G = 70.1221 (canonical) / 84.7432 (alt)          [ratio X_can/X_alt = 0.827466]

`c` never enters. So every candidate for `K` from the action's constants is a pure function of
`X` — and `X` is **not** footing-blind. Conversely, a pure number `C(D0, eps, q)` inserted as
`K = C G/a0` gives the same `C` on both footings, hence `K` splits by
`a0_alt/a0_can = 1.2085`. Any such candidate is therefore dead by the door's own kill line
("`K` is the same everywhere, at all times and on both footings", FTC2 §5). The full table of
the action's own pure numbers is in the run; none returns `500` on both footings to 5 per cent.
The nearest is `1/(q D0) = 89.97` → `641.5 / 530.8 cm^2/g` (+28.3% / +6.2%), and the single
one-footing near-hit `5.41 sqrt(1-D0)/D0 = 70.252` → `500.9 / 414.5 cm^2/g` (+0.19% canonical,
-17.1% alt) — a **one-footing coincidence** that fails exactly the footing requirement it has
to meet. Note the physical reading of the invariant: `K = X G/a0` says the collision cross-
section per unit mass is `X = 70.1` times the area per unit mass whose free-fall acceleration
is `a0`. `X` is a new fitted number in disguise, not a derivation.

**2. `w_b = 900 km/s`: CONVERGED on a zero-parameter candidate, with no mechanism found.**
The same construction on `{w_b, G, c, a0}` gives `rank = 3`, `nullspace dim = 1`, vector
`(1, 0, -1, 0)`:

    Y = w_b / c = 0.003002077

Compare with the action's own regulator `eps = 0.003`:

    Y/eps - 1 = +0.0692%      ->      w_b = eps*c = 899.377 km/s   (hand-set: 900)

Every other pure number of the action's stock lies far away: `D0` is 25 times `Y` and `q` is
50 times `Y`. So **`w_b = eps c` is the unique dimensionally-allowed,
footing-blind, zero-new-number relation, and it hits 900 km/s to 0.07 per cent.** It is
reported as a candidate, not a derivation: `eps` is FITTED ("small enough not to matter"), and
nothing in the action gives `eps` a kinematic meaning. If adopted it would reduce the count of
hand-set numbers by one (`w_b` no longer independent), and it changes nothing else: `F` moves
by only `(899.377/900)^2 = 0.99862`.

**3. `F = w_b^2 / v_law^2(M_break)`: DERIVED, `F = 8` exactly — and the target as literally
stated is algebraically impossible.** Both halves matter.

- *The derivation.* A halo settled on the law has a flat rotation curve, so its density is
  `rho ~ r^-2` and the isotropic Jeans equation gives the singular-isothermal-sphere identity
  `sigma_1^2 = v_law^2/2` exactly (no `a0`, hence footing-blind). Hence

        F = w_b^2 / v_law^2 = (w_b/sigma_1)^2 / 2 .

  (The identity is exact for the singular isothermal sphere; for the record's groups it is the
  approximation that makes the two quoted numbers agree — `v_law/sqrt(2)` at `7.5e11 Msun`
  canonical is 219.7 km/s, which is 2.4 per cent below the record's "about 225".)

  The record's own break calibration (FTC2 §7) is "random speeds in one direction pass about
  225 km/s" while `w_b = 900 km/s`, i.e. `w_b/sigma_1 = 4.000000`, so

        F = 16/2 = 8.000000                                  [exact rational]

  The two observed values at `M_break = 7.5e11 Msun` are

        F_canonical = 8.391768        F_alt = 7.633585
        geometric mean = 8.003704     (0.046 per cent above 8)

  Both numbers are reproduced to the last digit R5 quotes (8.392 / 7.634).

- *The obstruction.* Because `F^2 = w_b^4/(G M a0)` is one of exactly two dimensionless
  invariants of `{w_b, G, M, a0, c}` (the other is `w_b/c`), at fixed `M` and footing-blind
  `w_b` it must scale as `1/a0`:

        F_can / F_alt = sqrt(a0_alt/a0_can) = 1.099321997
        observed       = 1.099321997                      (relative deviation 2.2e-16)

  So "the SAME `F` on both footings at the same `M_break`" is **not achievable by any
  derivation**: it would need `w_b ~ a0^{1/4}`, and the only footing-blind dimensionful speed
  in the action is `c`. The observed 9.93 per cent split of `F` is therefore not a defect of
  the derivation — it is `a0` itself, to machine precision. A footing-blind `F` at fixed `M`
  requires a **new dimensionful constant** (an acceleration scale other than `a0`), which the
  no-new-fitted-number rule forbids.

  The correct invariant statement is: **`F = 8` is footing-blind; the mass at which it is
  attained is not.** With `F = 8` and `w_b = 900`,

        M_break = w_b^4 / (G a0 F^2) = 8.252551e11 Msun (canonical) / 6.828706e11 Msun (alt)

  against the record's bracket `7e11 - 8e11 Msun`. Canonical overshoots the top by **+3.2 per
  cent**; alt undershoots the bottom by **-2.4 per cent**. The required footing split is
  `a0_alt/a0_can = 1.208509`; the bracket's own width is `8/7 = 1.142857`. Since
  `1.2085 > 1.1429`, **one bracket cannot contain both footings whatever the value of `F`** —
  so the theory, read with a pure-number `F`, predicts a 20.9 per cent mass split that the
  record's own quoted range excludes by 5.7 per cent. That is a falsifiable statement, not a
  failure of this lane.

**4. `q = 0.15`: a flat direction.** `q` is dimensionless; adding it to the generator list adds
a zero column, so no relation among the action's constants can fix it. The collision
invariants of FTC2 §6 (charge, momentum `pi_m`, the scalar's energy `y`) are all *homogeneous*
constraints: they fix the operator's **shape** (the symmetric share `q(v-v')/2`, warmth
`q(2-q)w^2/8`) and give only the **inequality** `0 < q < 2` (from `q(2-q) > 0`, needed for the
H-theorem). Counting: 3 invariants, 0 weight-mixing relations, 3 flat directions (`X`, `Y`,
`q`). The nearest pure number in the action's stock is `2D0 = 0.1482` (1.2 per cent below
`0.15`) — a coincidence with no mechanism; on the data `q` enters only through `qK = 75`.

**5. The record's three break numbers do not close.** Under a one-dimensional Maxwellian the
pair-relative speed has `sigma_w = sqrt(2) sigma_1`, so `P(|w| >= w_b) = erfc(w_b/(2 sigma_1))`:

    sigma_1 = 225 km/s  ->  P = 0.004678 = 1 in 213.8        (record says "one in twenty")
    one in twenty        ->  sigma_1 = 324.698 km/s, F = 3.8415  (-54.2 per cent from 8.392)

(fortuitously, 324.698 km/s is 0.3 per cent below `v_law` alt at 7.5e11). The "one in twenty"
clause is the inconsistent one; the 225 km/s clause is the one that reproduces the observed
`F`. `RESULT` reports both readings rather than choosing silently.

### D09 gate table (`runs/d09_kinetic.json`, 11/11 PASS)

| gate | what it certifies | number |
|---|---|---|
| G1 | `a0 r_edge/v_law^2 = sqrt(1-D0)/D0`, exact, all `M`, both footings | **12.9856542112** (worst rel. dev 2.2e-16) |
| G1 (companion) | `w_b^2/(a0 r_edge) = F D0/sqrt(1-D0)` | 0.646234 / 0.587848 (R5: 0.646 / 0.588) |
| G2 | `{K,G,c,a0}` rank 3, nullspace 1, vector (1,-1,0,1) | `X = K a0/G` unique |
| G2b | `{K,w_b,G,c,a0}` rank 3, nullspace 2 | 2 flat directions + `q` = 3 |
| G3 | `X` is not footing-blind | 70.1221 / 84.7432, ratio 0.827466 |
| G4 | no pure number returns 500 on both footings | nearest `1/(qD0)`: +28.3% / +6.2% |
| G5 | `{w_b,G,c,a0}` nullspace 1, vector (1,0,-1,0) | `Y = 0.003002077`, HIT vs `eps` |
| G6 | `F = 2(w_b/225)^2` vs observed geometric mean | 8.000000 vs 8.003704 (0.046%) |
| G7 | footing ratio is exactly `sqrt(a0_alt/a0_can)` | 1.099321997 vs 1.099321997 |
| G8 | bracket cannot hold both footings | 1.208509 > 1.142857 |
| G9 | "one in twenty" is the inconsistent clause | 1 in 214 at 225 km/s |
| G10 | `q` not fixed by any pure number | nearest 2D0, 1.2% |

**Kill conditions:** K-D09-a STANDS (no candidate within 1 per cent on both footings);
K-D09-b STANDS (`F = 8` misses the observed geometric mean by 4.6e-4); K-D09-c STANDS (footing
ratio is `a0`-driven to 2e-16); **K-D09-d is CLOSED as vacuous** — every footing-blind `w_b`,
of any value, gives the same 1.0993 split, so no candidate can ever satisfy it.

---

## D12 — the remaining piece of the door

### What was run, on data that is local

`closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc/rotmod/*_rotmod.dat`
(175 files, 153 used, the same sample as MGL6, with per-ring `V_gas, V_disk, V_bul` so `V_bar`
needs no model) and `.../SPARC_Lelli2016c.mrt` for `SBeff, Inc, eInc`. Fixed `Upsilon_d = 0.5`,
`Upsilon_b = 0.7`.

### 1. The filed numbers reproduce exactly

    whole-sample slope  d ln(a0_eff/a0)/d ln SBeff = +0.08735 +- 0.03801   (MGL6: +0.0873 +- 0.0380)
    SD(ln SBeff) = 1.7597  ->  per-SD +0.1537 +- 0.0669                    (R7: +0.1537 +- 0.0669)
    split at median ln SBeff:
      low half  +0.4302 +- 0.1448 (n = 75)                                  (R7: +0.4302 +- 0.1448)
      high half -0.0168 +- 0.0912 (n = 78)                                  (R7: -0.0168 +- 0.0912)

(D12-E0 PASS; the reproduction is exact to the fourth decimal, so the pipeline is certified
before any new estimator is read.) The slope itself is footing-blind by construction — on alt,
`z = ln(a0_eff/a0_alt)` is the canonical `z` shifted by the constant `ln(a0_can/a0_alt)`, so the
slope and its error are identical on both footings and only the zero point and the median
move. Nothing is pooled; the footings are quoted as one slope plus two medians.

### 2. The door's requirement cannot be met, and that is a theorem

**D12-T1 (exact).** *No estimator of the `a0_eff`-vs-SBeff slope can be both inclination-blind
and informative.* Proof:

1. an inclination error multiplies **every** velocity of a galaxy by the same constant
   `A_g = sin i_cat / sin i_true`, so a statistic invariant under `V(R) -> A_g V(R)` can only be
   a function of the **radii** and of **velocity ratios inside one galaxy**. The law's `a0`
   enters only through the absolute level `g_obs(R) = V^2/R` compared with `a0` — exactly the
   quantity that `A_g^2` rescales. So **a0-sensitivity is amplitude-sensitivity**: an
   amplitude-blind statistic carries no `a0` information;
2. in the deep-MOND regime the law gives `V(R) = (a0 G M_bar(R))^{1/4}`, so **every such ratio
   is `a0`-free** — the a0 response of a velocity ratio vanishes identically in the deep limit;
3. numerically on the 153 SPARC curves the mean response of the exactly tilt-free two-radius
   statistic `Delta = ln[V(R_out)/V(0.4R_out)] - ln[V_law(R_out)/V_law(0.4R_out)]` is

        d Delta / d ln a0 = -0.0234 +- 0.0016 (canonical) ; -0.0218 +- 0.0015 (alt)

   i.e. a full e-fold in `a0` moves the statistic by 2.3 per cent, while the filed low-SB slope
   spans 0.76 in `ln a0` (0.33 dex). The ratio statistic is *a0-blind*, so its nonzero slope
   (+0.0209 +- 0.0047 whole, -0.0367 +- 0.0259 low half) measures baryonic-profile shape, not
   `a0`.

So the door's kill line as written — "if the low-SB slope survives a *blind fixed-Upsilon,
inclination-independent* reduction at > 3 sigma" — is **unsatisfiable**: the statistic it asks
for has no power to see the slope. It must be replaced, not evaluated.

### 3. The two feasible estimators and what they say

**E1 — amplitude freed (sin i profiled out).** Same fit as E0 but with one free multiplicative
amplitude per galaxy. Amplitudes: median 0.974, 16-84 per cent 0.489-1.590; their trend with
SBeff `+0.0136 +- 0.0239` per e-fold; scatter of `ln(a0_eff/a0)` inflates `0.836 -> 2.358`
(2.82x). Result:

    whole      +0.1068 +- 0.1087
    low half   -0.1664 +- 0.4845     (-0.34 sigma; the filed +0.4302 is 1.23 sigma away)
    high half  +0.1173 +- 0.2105

E1 has the right structure but pays for it with a 3.3x larger error in the low half: it
neither confirms nor excludes. K-D12-a passes (consistent with E0 within the inflation).

**The tilt budget — the substitute test, and the decisive number.** The exact response of the
filed estimator to a common velocity-amplitude error is

    d ln a0_eff / d ln(velocity amplitude) = +5.564 mean / +4.932 median (canonical);
    +5.556 mean (alt)          [the deep-MOND limit is +4, the fit uses the whole curve]

so the filed low-SB slope `+0.4302` requires a systematic `sin i` trend of

    +0.4302 / 4.574 = +0.0940 in ln V per e-fold of SBeff
    = 10.0 degrees of inclination per e-fold, 17.3 degrees across one SD of SBeff
      (at the sample's median inclination, 62.0 deg)

against what the SPARC catalogue's own tilt errors allow:

    tilt 1-sigma in ln V: median 0.0340 (3.40 per cent), 90th percentile 0.1441
    its trend with ln SBeff: -0.0094 +- 0.0030 per e-fold      (wrong sign)
    required / allowed(1 sigma) = +31.4 ; required / median tilt = +2.77

**Inclination cannot produce the low-SB slope**: it would need a `sin i` error of 10 degrees per
e-fold of surface brightness, 31 times the catalogue's own 1-sigma tilt trend and in the
opposite direction to it.

### 4. The D12 kill line, as frozen and as it reads

By the frozen rule (TRIGGERED only if the low-SB slope is `> +3 sigma` in **both** E1 and E2 on
both footings; NOT TRIGGERED if `< 1 sigma` in E1 or E2):

    E1    -0.1664 +- 0.4845  ->  -0.34 sigma
    E2    -0.0367 +- 0.0259  ->  -1.42 sigma  (canonical);  -1.44 sigma (alt)
    ->  NOT TRIGGERED

with the reason stated plainly: E2 is a0-blind (D12-T1) and E1 is powerless, so the "NOT
TRIGGERED" word is a **statement about the estimator, not about the slope**. The substantive
test that can be done — the tilt budget — does not clear the slope: it stands at
`+0.4302 +- 0.1448` (2.97 sigma, just under the door's 3-sigma bar) and is not a tilt artefact.
So the honest reading is: **the low-SB slope survives the inclination attack, but it does not
cross the door's 3-sigma bar, and the door's own phrasing has to be amended before it can ever
be graded.** No gate word moves; the law's gas-rich leg remains "weak" (FTC2 §11 point 3), not
"dead".

### 5. WALLABY: not feasible locally; the protocol stands

The DR2 kinematic catalogue (`<repo-parent>/_external_data/wallaby_dr2/
wallaby_dr2_kinematic_catalogue.csv`, 303 galaxies, per-ring `Rad, Vrot_model, e_Vrot_model,
e_Vrot_model_inc, Rad_SD, SD_FO_model` plus `Inc_model, e_Inc_model, QFlag_model`) carries **no
per-ring baryonic velocity components**, unlike the SPARC rotmod files, and the only local
light/mass model is SMD3's 57-disc pilot table. The frozen feasibility test returns:

    passing all five cuts: 34 of 303   (threshold 40)   ->  NOT FEASIBLE
    rejections: 132 too few/unusable rings, 41 QFlag, 96 no light entry, 0 inclination, 0 mass

So the WALLABY number is not produced here. The pre-registered protocol that would produce it
is `FROZEN_CRITERIA.md` §5, with exact paths, the exponential-disc baryonic model
(`Upsilon = 0.5` on `SD_FO_model`, gas as `1.33 M_HI` in an exponential of `1.7 R_d,stars`),
the estimator `Delta_g` at `0.4 R_out`, the regression on `ln(gas/stars)` at fixed `log M_b`,
and the kill numbers (SMD3's whole-record lag `-0.045 +- 0.009`; `<-3 sigma` confirms the lag
in a tilt-free statistic, `+-1 sigma` leaves the D12 kill line NOT TRIGGERED). A published
WALLABY catalogue with per-ring `V_gas/V_disk/V_bul`, or the full maps once public, is what
makes it runnable.

### D12 gate table (`runs/d12_tiltfree.json`, 2/2 PASS; WALLABY feasibility is a finding)

| gate | what it certifies | number |
|---|---|---|
| D12-E0 | pipeline reproduces MGL6/R7 | +0.08735 +- 0.03801; split +0.4302 / -0.0168 |
| D12-L1 | E0 residual splits exactly into mean (tilt-degenerate) + shape (tilt-free) | max dev 0.0e+00 |
| D12-WALLABY | feasibility of the frozen protocol | 34 of 303 (need 40): NOT FEASIBLE |

E2 robustness (inner radius 0.30 / 0.40 / 0.50 `R_out`): low-SB slope `-0.0478 +- 0.0329` /
`-0.0367 +- 0.0259` / `-0.0435 +- 0.0194`; whole `+0.0271 / +0.0209 / +0.0179`. The choice is
not load-bearing.

---

## What would settle each door

**D09.** (i) A mechanism that gives `eps` a kinematic meaning (then `w_b = eps c` is a
derivation, not a coincidence) — e.g. `eps` as the maximum relative speed a touch can survive.
(ii) An independent measurement of the break mass at the 10 per cent level on **one** footing:
the theory predicts `8.253e11` (canonical) and `6.829e11` (alt), so a break mass pinned inside
`7e11 - 8e11` on both would refute a pure-number `F`. (iii) A value of `K` measured (not set)
would test `X = K a0/G` directly; at present `K` is the one number of the three with no
independent handle at all.

**D12.** (i) A catalogue with per-ring baryonic velocity components for a gas-rich sample (the
WALLABY protocol above). (ii) An independent inclination source per galaxy (HI morphology at
matched resolution, or 3D tilted-ring fits on the full cubes) so that the `sin i` trend the
tilt budget rules out can be replaced by a measured one. (iii) Star masses: SMD3 found that
stars 0.15 dex heavier bring the record's lag to `-0.023 +- 0.008`, so the same 0.15 dex test
run on the SPARC low-SB half would decide between "law misses by gas share" and "star masses".

## Files

- `FROZEN_CRITERIA.md` — criteria, gates, kill conditions, WALLABY protocol, amendments A1, A2.
- `d09_kinetic.py` — D09 (11 gates, exact sympy nullspaces, both footings). Run: `python3 -B -W ignore d09_kinetic.py` (exit 0, 0.03 s).
- `d12_tiltfree.py` — D12 (E0/E1/E2, response calibration, tilt budget, WALLABY feasibility). Run: `python3 -B -W ignore d12_tiltfree.py` (exit 0, ~1 s).
- `runs/d09_kinetic.json`, `runs/d12_tiltfree.json` — machine-readable outputs.
- `d09_run.log`, `d12_run.log` — stdout captures of the two runs (exit 0, 11/11 and 2/2 gates).

Termination line: D09 / D12 wave 1. Information only; adopts nothing; changes no gate word;
`kappa = 1/2`, `5.41` and `L*` FITTED; footings never pooled.
