# NOGO2 — the screen no-go, stated exactly, and the one assumption to drop

**Word: NO LOCAL SCREEN ON RECORD IS MATTER-STABLE AND REACHES kAU.** Every recorded
local screen that is matter-stable has neither a tide key nor kAU reach; every recorded
screen that reaches kAU is either a ghost or grows in cold sheets. Over the six recorded
families the maximum is **two of three** properties, and it is attained only by the C5 tide
screen, which is a ghost.

Information only. **Adopts nothing. Changes no gate word.** kappa = 1/2 and 5.41 stay
FITTED. Footings never pooled. No fetch. Numbers produced by `nogo2_core.py`
(`nogo2_core.out`, `nogo2_core.json`, `numbers.json`), or quoted from a committed file cited
by path. The Lean certificate is `NOGO2.lean` (`NOGO2_lean.out`), its false twin
`NOGO2_MUTATE.lean`.

---

## 0. The three properties, defined so they can be tested

| tag | property | operational definition | why it is wanted |
|---|---|---|---|
| **T** | *tide-keyed* | the key is built from second derivatives `D D χ` of the field, so the screen cannot see the local density separately from the tide | it is `GQS1`'s named escape from the cold-sheet instability: "a key built from the traceless (tidal) part of H only, so that local density does not switch the screen" |
| **M** | *matter-stable* | no negative-norm direction in the quadratic form of the coupled matter+field system, **and** no linear growing mode in any recorded medium (10 K cold sheet at n_H2 ≈ 5e2–3e4 cm^-3, sphere, filament, the 15 kAU binary shell, the Oort region, Plummer cores) | G8 is a gate: a completion with a ghost or a sub-free-fall instability is not a theory |
| **R** | *reaching kAU* | the half-point of `S` for a 1 M_sun star sits at `r_s ≥ 1 kAU`, equivalently `r_s ≥ r_M/3`, so the whole region that makes Cassini's `Q2` (0.3–3 r_M) lies inside the screened zone | otherwise the law is on where the quadrupole is made, and `Q2 = 3.50 ×` Park (`HSK1` row (c)) |

The MOND radius, computed from the committed constants:

| footing | a0 (m/s²) | r_M = sqrt(GM_sun/a0) | r_M | r_M/3 |
|---|---|---|---|---|
| canonical | 9.3603e-11 | 1.190876e15 m | **7,960.5 AU = 0.03859 pc** | 2,653.5 AU |
| alt | 1.1312e-10 | 1.083283e15 m | **7,241.3 AU = 0.03511 pc** | 2,413.8 AU |

(`G = 6.6743e-11`, `M_sun = 1.98892e30`, `AU = 1.495978707e11` — the constants of
`closure_2026_12_08/GQS1_.../gqs1.py`. `r_M = 0.0386 pc` agrees with `LOCK_ESCAPES.md` §1's
"0.04 pc".)

---

## 1. Theorem 1 — a tide key is always a ghost (GMA1, upgraded to a proof)

`GMA1` exhibits C5's principal symbol on the clock perturbation and reports it negative in
the outer half of the shell. The record states this as a numerical fact over 32 cells. It is
in fact an algebraic identity.

With `t = sin²θ`, `Kxi = t − 2/3`, `Hxi = t(4/3 − t)`, `ε > 0`, `u ≥ 0`:

```
sig(θ) = s''(u)·(t − 2/3)²/ε²  +  s'(u)·t(4/3 − t)/(ε(1 + εu))
```

* `(t − 2/3)² ≥ 0`, with equality **only** at `t = 2/3`;
* `t(4/3 − t) ≥ 0` on `0 ≤ t ≤ 1`, with equality **only** at `t = 0`;
* the two vanish **at different θ**, so they never vanish together;
* therefore for `s' < 0` and `s'' < 0` both terms are `≤ 0` and at least one is `< 0`:

**`sig(θ) < 0` for every θ.** No cone, no l ≤ 3 restriction, no numerical scan needed.

On the record's own cone `sin²θ = 2/3` the `s''` term vanishes and the residual is
`s'(u)·(4/9)/(ε(1+εu)) < 0` — exactly `GMA1`'s "cone where `S'` alone carries the sign".

Checks run: sympy (`nogo2_core.py` Thm 1) proves no simultaneous zero on `t ∈ [0,1]`; the
exact derivatives of the record's step
`s(u) = 1/(1+exp((2u−1)/(u(1−u))))` are `s' < 0` everywhere and `s'' < 0` on `u ∈ (0,1/2)`
(the outer half in GMA1's parametrisation, which is why GMA1 scanned `u ∈ [0.02, 0.48]`);
over an 8 × 4 × 181 grid (`u`, `ε ∈ {0.1,0.3,1,3}`, 181 θ values) the maximum symbol is
**−1.94e-19 < 0**. Lean proves the general statement over ℝ (`ghost_symbol_neg`).

**Consequence.** A negative-norm direction exists, the kinetic energy is unbounded below
(GMA1: `R_T = −4.89e7` canonical / `−5.95e7` alt at `ε = 0.1`; still `−660 / −810` at
`ε = 3`; the negative eigenvalue count is 100 and doubles with `N_w`). Widening the step
shrinks `|R_T|` as `ε^-4` and **never changes its sign**. So:

> **T ⇒ ¬M.** A C² monotone screen keyed on `D D χ` is not matter-stable, for every
> amplitude, every width, both footings, every `l`. This covers TSS1's smooth family and
> wide steps by GMA1's own statement, and it is now a theorem rather than a 32-cell scan.

**What is *not* claimed.** This is a statement about C5 / the khronon carrier. A screen
written only in generalised QUMOND has no such symbol (GQS1's limit note says so
explicitly), and the record has no screen written in a third carrier.

---

## 2. Theorem 2 — a density/trace key always grows in a cold sheet (GQS1, upgraded)

GQS1's second variation of `E = |g|² + S(T) W_Q(g)`, `T = sqrt(2/3 H:H) + T_host`,
`S = 1/(1 + T/T*)`, along a jet `δH = n n`, with `q = (n·H·n)²/(H:H)`:

```
N(q) = (W_Q/3)·[ (A + B)·q − B ],
       A = 2/(T*²(1+τ)³) > 0,   B = 1/(T_F T* (1+τ)²) > 0,   τ = (T_F + T_host)/T*.
```

`N` is **affine and strictly increasing in `q`** (slope `(W_Q/3)(A+B) > 0`) with exactly one
zero. Sympy reduces that zero to a closed form:

```
q_c = B/(A + B) = (T* + T_F + T_host) / (T* + 3 T_F + T_host) = 1/(1 + 2 T_F/(T* + T_F + T_host))
```

with `T_F → 0 ⇒ q_c → 1` and `T_F → ∞ ⇒ q_c → 1/3`, so **`q_c ∈ (1/3, 1)`**.

The three recorded jet shapes, from their Hessians:

| geometry | jet | q | sign |
|---|---|---|---|
| infinite sheet (n normal) | `diag(h,0,0)` | **1** | `N(1) = (W_Q/3)·2/(T*²(1+τ)³) > 0` at **every** `T` ⇒ **unstable** |
| cylinder (n along axis) | `diag(h,h,0)` | **1/2** | `N(1/2) < 0 ⟺ T_F < T* + T_host` |
| sphere (isotropic) | `h·I` | **1/3** | `N(1/3) = −(2 W_Q T* (T*+T_host))/(9 T_F (T*+T_F+T_host)³) < 0` always |

A cold sheet is **rank-one** (`q = 1` exactly), so it sits above the threshold at every
temperature, in every medium with a slab geometry, on both footings. There is no
"marginal" regime to hide in.

Numeric instance on M1's own jets (`ρ = T*/(4πG)`, so `h = 4πGρ = T*`,
`T_F = sqrt(2/3)·T*`):

| footing | T* | T_F/T* | q_c | N(1) | N(1/2) | word |
|---|---|---|---|---|---|---|
| canonical | 3.65e-26 | 0.8165 | 0.52663 | +8.35e49 | −4.70e48 | sheet unstable, cylinder stable |
| canonical | 4.22e-26 | 0.8165 | 0.52663 | +6.24e49 | −3.51e48 | same |
| alt | 2.98e-26 | 0.8165 | 0.52664 | +1.25e50 | −7.05e48 | same |
| alt | 3.16e-26 | 0.8165 | 0.52664 | +1.11e50 | −6.27e48 | same |

So the recorded M1 word — *sheet UNSTABLE, sphere and filament stabilised* — is a
consequence of one threshold, not of a fit. `T_host/T* ≈ 2.5e-4`, so the cylinder is stable
by an 18 % margin in `T_F/T*` (0.8165 against 1); the sheet has no margin at all.

> **trace/density-keyed ⇒ ¬M.** Not "unstable in some corner": unstable in the one geometry
> whose jet is rank-one, at every `T`.

Same caveat as above: this is the generalised-QUMOND writing. No lane has written the
density-keyed screen into a covariant carrier, which is why `GQS1` is "not re-examined" on
the relativistic side.

**Remark (why the value key escapes this, and what it costs).** The whole of `N(q)` comes
from `S'(T)` and `S''(T)` with `T` a function of the local field-gradient matrix `H`:
`dT/dH = (2/3)·H/T_F ≠ 0`. For a key that is the **value** `σ` of a separate field,
`dT/dH = 0`, so **no** `S'(T)T''` and no `S''(dT)²` term appears in the field-Hessian second
variation — the sheet instability is **absent by construction**. That is precisely why the
value key is the only healthy family on record (HSK1). It is also why it cannot reach:
having removed the key's dependence on `H`, the only stiffness left is what the coupling
`g_s` buys, and the Solar System caps `g_s`. The sheet and the reach are two sides of one
coin: *any* stiffness the key draws from `H` is a term that can change sign with `q`.

Two honest qualifications on HSK-A's **M**: HSK1's health row is the ghost test
(`-1 < w_eff < 0`), and the argument above removes the sheet mechanism; but **no lane has run
a full matter-growth solve for a value key**. So `M` for HSK-A means *healthy + the sheet
mechanism is absent*, not a completed growth analysis. That gap does not affect the ledger
(it can only weaken row 6, and row 6 is already 1 of 3), but it is a gap.

---

## 3. Theorem 3 — a baryon-sourced value key cannot reach kAU (HSK1, reduced to one line)

`HSK1`'s frozen lemma, for a key that is the value `σ` of an auxiliary field with mass `1/m`
and coupling `g_s` (so `α = g_s²`), sourced by the baryons, static and spherical:

```
∫ r⁴ W_Q(g_N) dS ≤ α (G M)²          ⟹          1 − S(r) ≤ α (G M)² / (r⁴ W_Q(g_N(r)))
```

Reduce the right-hand side. For `g_N ≫ a0`, `ν − 1 → a0/g_N`, so `dW_Q/dg = 2g(ν−1) → 2a0`
and `W_Q(g_N) → 2 a0 g_N = 2 a0 G M / r²`. Hence

```
1 − S(r) ≤ α (G M)² / (r⁴ · 2 a0 G M / r²) = (α/2)·(G M/(a0 r²)) = (α/2)·(r_M/r)².
```

The half-point (`1 − S = 1`) is therefore at

```
r_edge = r_M · sqrt(α/2),
```

**independent of M, of σ*, of n and of 1/m** — the bound is universal because the phantom
mass that drains the key scales with the same `M` that sources it.

| footing | α | r_edge | r_edge/r_M | r_M/r_edge | short of r_M/3 by |
|---|---|---|---|---|---|
| canonical | 1e-5 (PPN γ) | **17.800 AU** | 2.24e-3 | 447.2 | **149.1 ×** |
| canonical | 4.217e-6 (Mars) | 11.559 AU | 1.45e-3 | 688.7 | 229.6 × |
| alt | 1e-5 | **16.192 AU** | 2.24e-3 | 447.2 | 149.1 × |
| alt | 4.217e-6 | 10.515 AU | 1.45e-3 | 688.7 | 229.6 × |

Cross-check against HSK1's own solver column (committed): 17.78 AU at `α = 1e-5`, 5.417 AU
at `1e-6`, 1.774 AU at `1e-7`; the asymptotic form gives 17.799 / 5.628 / 1.780, i.e. ratios
**1.0011 / 1.0390 / 1.0034** — the 3.9 % at `α = 1e-6` is the asymptotic approximation, not a
disagreement about the mechanism.

The deficit in the language of the anchors:

* `r_M/3 = 2,653.5 AU` (canonical) — the inner edge of the region that makes Cassini's Q2.
  The value key stops at 17.800 AU: **149 × short in radius, 3.3e6 × short in volume.**
* The passing screen's own half-point, from the record, is **12.95 / 12.34 kAU** canonical
  and 13.86 / 13.59 kAU alt (GQS1 M3, TSS1 soft screen). The value key is **728 × below** it.
* HSK1's own limit: "no converged solution reaches 25 AU", and the four that exceed the
  corrected budget bound are unhealthy and still give `Q2 = 3.50 × Hees`.

> **M ⇒ ¬R.** A matter-stable value key is capped at `r_M sqrt(α/2) = 0.0022 r_M` by the
> Solar-System coupling, and the cap is independent of every parameter the family owns.

Lean proves the decisive inequality: for `0 < α ≤ 1e-5`, `sqrt(α/2) < 1/3`, i.e.
`r_edge < r_M/3` (`reach_below_third`). The factor 447 is a sympy/numeric result
(`nogo2_core.py`), not a Lean one.

**The sting in the tail.** The one matter-stable family is also the one that passes **no
row**: HSK1's word is *HEALTHY, ROWS FAIL*, best healthy point `1/m = 10 kAU, n = 6,
R = 100 AU`, layer 17.5 AU, `χ² = 48.83` (`p = 1.3e-5`), `Q2 = 3.50`, Saturn row 0.40,
failing (c), (f) and (g). So matter stability on record is not merely insufficient — it has
so far been *anti-correlated* with passing rows.

---

## 4. The counting lemma — why the tide key is wanted, and why it cannot be enough

The anchors in ALT1's tide ordering (`SPARC < dwarfs < Pal 4 < wide binaries < Solar
System`) with TVS1's frozen values (`S ≤ 0.02` on the screen classes, `S ≥ 0.98` on the
boost classes) require

```
S:  1   1   0   1   0
```

which has **exactly 3 sign changes**. A monotone screen has ≤ 1; a screen with one notch
(≤ 2 shape parameters) has ≤ 2. Of the 32 five-class Boolean patterns, 22 have ≤ 2
transitions. So:

> **Any screen with at most two shape parameters in one key is infeasible on the anchors.**

This is the non-polynomial companion of TVS1's result (no smooth 2-variable polynomial in
(log size, log T) at total degree 1–6), and it is Lean-checked (`required_three`,
`two_transition_cannot`, `one_transition_cannot`). It is also why the *tide* key is
attractive in the first place: it is the one variable whose ordering puts Pal 4 strictly
between the binaries and the galaxies, so a notch there is the only single-variable shape
that could work — and TVS1 prices that notch at 0.43 dex (Pal 4's lower tide −28.60 against
the dwarfs' upper tide −29.03), against the 0.2-dex theatre line. Pal 4's upper tide to the
wide binaries' lower tide is 0.95 dex.

---

## 5. The theorem

**Theorem NOGO2.** *Over the six recorded local-screen families — C5 tide key, generalised
QUMOND trace key, SFA1 filter with SFR1's lift, the nonlocal Deffayet–Woodard cell, the mixed
MG–MI family, and HSK-A's value key — under assumptions A1–A12 (§6):*

1. **(T ⇒ ¬M)** A C² monotone screen keyed on `D D χ` has `sig(θ) < 0` for every θ on the
   outer half of its shell. It carries a negative-norm direction and is not matter-stable.
2. **(trace ⇒ ¬M)** A screen on `T = sqrt(2/3 H:H) + T_host` has `N(q)` affine increasing
   in `q` with the single threshold `q_c = (T*+T_F+T_host)/(T*+3T_F+T_host) ∈ (1/3,1)`; a
   cold sheet is rank-one (`q = 1`) and is unstable at every `T`.
3. **(M ⇒ ¬R)** A value key sourced by the baryons obeys
   `1 − S ≤ (α/2)(r_M/r)²` for `g_N ≫ a0`, so its half-point is `r_M sqrt(α/2)`, which is
   `0.0022 r_M` at `α = 1e-5` — below `r_M/3` for every `α ≤ 1e-5`.
4. **(counting)** The anchor pattern `1,1,0,1,0` has three transitions; no ≤2-parameter
   one-key screen produces it.

**Corollary.** Over the record, at most **two** of `{T, M, R}` hold, and the realised
combinations are exactly

| family | T | M | R | count | the record's own word |
|---|---|---|---|---|---|
| C5 soft screen, tide key | ✓ | ✗ | ✓ | **2** | GMA1 GHOST (`R_T = −4.9e7`); half-point 12.95 kAU |
| generalised QUMOND, trace key | ✗ | ✗ | ✓ | 1 | GQS1 UNSTABLE IN M1 (sheet) |
| SFA1 filter, SFR1 lift | ✗ | ✗ | ✓ | 1 | SFR1 NO GHOST, UNSTABLE (`exp(k²ℓ²/2)`) |
| nonlocal Deffayet–Woodard | ✗ | ✗ | ✗ | 0 | NLW1 LAW LOST TODAY, a0 drifts, Cassini fails |
| mixed MG–MI (η) | ✗ | ✗ | ✗ | 0 | MGMI1 lensing window empty beyond η = 0 |
| HSK-A value key | ✗ | ✓ | ✗ | 1 | HSK1 HEALTHY, ROWS FAIL; reach 17.8 AU |

`{T, M}` and `{M, R}` are **empty**. The maximum, 2, is attained only by the ghost.
(Lean: `ledger_max_two`, `ledger_attains_two`, `ledger_one_matter_stable`.)

*Footnote on the R column.* For the two filter/nonlocal rows, "R" is read as the scale of
the object's own length rather than a half-point: SFA1's filter length is `ℓ = 6.49 kAU`
canonical / `7.50 kAU` alt (its health point, SFR1), which is kAU-scale; the nonlocal DW cell
has no such scale and loses the law at `z = 0` for a different reason (NLW1), so it is scored
`¬R` as well as `¬M`. Neither reading changes the maximum.

**The one sentence to keep.** The key that would dodge the sheet instability is the tide; the
tide is the ghost. The key that is not the ghost is the value; the value cannot reach. There
is no local key that is neither the sheet nor the ghost and still reaches kAU.

---

## 6. Every assumption

### A. Scope (the record's own)

| id | assumption | source |
|---|---|---|
| A1 | Static, nonrelativistic weak field; linear perturbations about the recorded backgrounds; no relativistic consistency re-derived | GMA1, GQS1, HSK1, SFR1 limits sections |
| A2 | The law is fixed: `ν(y) = 1/2 + sqrt(1/4 + 1/y)`, `a0` per footing; kappa = 1/2 and 5.41 FITTED; footings never pooled | CONTEXT_BRIEF |
| A3 | The screen `S` is C² in its key and has ≤ 2 shape parameters in one key (monotone or one notch) | ALT1, TVS1 criteria |
| A4 | **The key is a local, instantaneous function of the fields at the point** — finitely many derivatives, no history, no environment beyond the local value | ALT1 "Not covered"; TVS1 "Not closed" |
| A5 | One field sector: the potential felt by stars and the key's field are the same sector; no second, independently normalised response | LOCK_ESCAPES A1, A12 |
| A6 | In C5 the screen multiplies the law's potential term `W` only; the mixing term stays unfiltered | SFR1 D1 |
| A7 | The key is one of (i) a second derivative `D D χ`, (ii) its trace `= 4πGρ`, (iii) the value of an auxiliary field | GMA1, GQS1, HSK1 |
| A8 | The auxiliary key is sourced by the baryons with `α = g_s² ≤ 1e-5` (PPN γ; Mars gives 4.217e-6) | HSK1 §"why it fails" |
| A9 | The recorded media are the 10 K cold sheet at n_H2 ≈ 5e2–3e4 cm^-3, the sphere, the filament, the 15 kAU shell, the Oort region, the Plummer cores | GQS1 (b), M1–M4 |
| A10 | **R** means the half-point for a 1 M_sun star is ≥ 1 kAU, equivalently ≥ `r_M/3` (so the 0.3–3 `r_M` region is screened) | LOCK_ESCAPES §3, P2; ARA2 |
| A11 | Background field 1.778e-10 m/s² (prereg primary) or 2.32e-10 (Gaia); Pal 4's interior tide ≤ 7.9e-29 s^-2 | ARA3 A10; ALT1 band table |
| A12 | The recorded families are exactly the six in §5 | FRZ1, CLOSURE_SHEET |

### B. The theorem's own hypotheses

| id | assumption | where it enters |
|---|---|---|
| B1 | `s'(u) < 0` and `s''(u) < 0` on the outer half of the shell (true for the record's step on `u ∈ (0,1/2)`) | Thm 1 |
| B2 | `E = |g|² + S(T)W_Q(g)`, `T = sqrt(2/3 H:H) + T_host`, `S = 1/(1+T/T*)`, second variation on `δH = n n` | Thm 2 |
| B3 | The value key solves a screened Poisson equation in spherical static geometry with `u` decreasing outward | Thm 3 |
| B4 | The five anchor classes are ordered by the key, and the required values are TVS1's frozen 0.98 / 0.02 | counting lemma |

### C. What the theorem does not cover

* A local key **outside** the three classes of A7. A key built from, say, the matter stress
  or a torsion tensor has no lane and is not excluded.
* The ghost leg is a **C5/khronon** statement; the sheet leg is a **generalised-QUMOND**
  statement. No lane has written a screen into a third carrier, so "M ⇒ ¬T" is proved for
  C5, not for an arbitrary covariant action.
* **The three-switch lemma is reading-dependent.** Under G6's central reading (Pal 4 NEWTON)
  the pattern is `1,1,0,1,0` (3 transitions). Under P4R1's justified corner (Pal 4
  law-consistent) it becomes `1,1,1,1,0` (1 transition) and a one-switch screen **exists** in
  size, density, T and g_int (ALT1). The alternation is therefore bought by Pal 4's data, not
  by the screen, exactly as ALT1 says.
* GQS1's scope: linear, frozen-coefficient, WKB at `kL = 10`; magnetic fields, turbulence and
  non-Maxwellian distributions excluded.
* HSK1's scope: spherical, static, one star; four converged solutions exceed the corrected
  budget bound (all unhealthy) and none reaches 25 AU.
* The reach bound is footing-free in **form** (`r_edge ∝ r_M`) but the numbers differ
  (17.800 vs 16.192 AU) and are never pooled.

### D. What is proved where

| result | proved by | status |
|---|---|---|
| `sig(θ) < 0` for every θ (Thm 1) | sympy (`nogo2_core.py`) **and** Lean (`ghost_symbol_neg`, `ghost_symbol_cone`) | **closed** |
| `N(q)` affine in `q`, `q_c` closed form | sympy (`nogo2_core.py`, "closed form check … = 0") | **closed** |
| `q_c ∈ (1/3,1)`, sheet unstable, sphere/cylinder stable, single threshold | Lean (`qc_range`, `sheet_unstable`, `sphere_stable`, `cyl_stable`, `N_pos_iff`) on the reduced form | **closed** |
| the reduction `A/B` form → reduced form | **sympy only**; not proved in Lean | closed in sympy, listed here for honesty |
| the reach reduction `1−S ≤ (α/2)(r_M/r)²` | algebra in §3, checked numerically against HSK1's solver to 0.1 % / 3.9 % / 0.3 % | closed as a derivation; **not** Lean |
| `r_edge < r_M/3` at `α ≤ 1e-5` | Lean (`reach_below_third`) | **closed** |
| the counting lemma (3 transitions, ≤2 impossible) | Lean (`required_three`, `two_transition_cannot`, `one_transition_cannot`) | **closed** |
| the trinity ledger (max 2, one matter-stable) | Lean (`ledger_max_two`, `ledger_attains_two`, `ledger_one_matter_stable`) — a table computed by `nogo2_core.py` | closed **as a table** |
| the Theorem itself (the implication over the six families) | the six lanes' words, assembled in §5 | an **enumeration over committed results**, not a Lean theorem — there is no formalised action to quantify over |

---

## 7. The minimal assumption to drop

**Drop A4: the key is a local, instantaneous function of the fields.**

Not A5, not A12, not A3. A4 is the single hypothesis that all three legs share, and the only
one the record leaves open. Three steps:

1. **Every local key is closed.** Derivative keys ghost (Thm 1, Thm 2 with `T`); the value key
   cannot reach (Thm 3); the filter either unbounded-grows (SFR1) or is a field redefinition
   that returns the unfiltered law (SFR1 D1); the nonlocal Lorentz cell loses the law today
   (NLW1). There is no fourth local class on record.
2. **A second local variable cannot help.** Two-variable polynomials in (log size, log T) are
   infeasible at total degree 1–6 (TVS1); a ≤2-parameter band-pass is excluded by the counting
   lemma. So the second variable cannot be local either.
3. **Both closure documents leave exactly one door open, and it is the same door.** ALT1:
   "Not covered: screens that switch on two variables, **or on non-local quantities
   (environment, history)**." TVS1: "Not closed: … **a non-local/formation key**."

Two variables are closed; the nonlocal key is not. So the minimal drop is A4 and the answer is
forced by the record's own bookkeeping.

### The new theory class: formation-keyed screening

An auxiliary scalar whose value is set by the **assembly history**, not by the instantaneous
density:

```
τ_r · σ̇ = − ( σ − σ_eq(ρ, Φ) ),        S = S(σ)
```

with `τ_r` a relaxation time of order the local dynamical or Hubble time. Then `σ` remembers
*how long the system has been self-gravitating*, a property that differs structurally between
the two anchors even where the local tide does not:

* **Pal 4** — a bound, virialised system, `r_h = 23 pc` (4,744 kAU), with a deep central
  potential and a crossing time far shorter than its age;
* **a wide binary at 2–30 kAU** — a weakly bound pair in the Galactic field, with an orbital
  period of about 1 Myr at 15 kAU (`GMA1`'s reference time: 1.0 Myr at 10 kAU), i.e. a system
  whose members have completed only a few orbits and which is never internally virialised in
  the cluster sense.

(The ages themselves are not on the lanes read here; §8 turns that into the number to supply
rather than an assumption.)

Two named limits make the class auditable: `τ_r → 0` is HSK-A (matter-stable, reach-capped —
the limit is already excluded by Thm 3); `τ_r → ∞` is a frozen formation label (the TVS1 open
item). The class lives strictly between them.

**The price, stated plainly.** No covariant local action for a time-nonlocal key exists on
record: Milgrom's modified-inertia theorem and ARA4's DEAD-at-L1 verdict apply to exactly
this move. The one structure in *this* framework that makes "history" local in a preferred
frame is **the khronon foliation** — the theory already carries a preferred clock, so a
history integral can be taken along the foliation's own elapsed time rather than along a
Lorentz scalar. That is the only form in which the class can be an action here, and NLW1 is
the warning about how it fails if done with the wrong object: one Lorentz scalar carrying
both the cosmic expansion and the galactic gradient loses the law
(`Zc(0) = 1.98` canonical / `1.35` alt, `a0` drifts, Cassini fails).

**Secondary drop, if the action cannot be written.** Drop **A5** (one field sector) instead:
E1b's isotropic split field with a **second response function** — LOCK_ESCAPES's rank-1 alive
escape, which passes `Q2` by symmetry and can be set to Arm A's band, at the price of a
length `ℓ ∈ [0.3 pc, 0.1 kpc]` and a response function fitted to the binaries (so the
wide-binary number stops being a prediction). This is strictly worse than A4 in collateral:
it buys the band with a fit rather than with a mechanism.

---

## 8. The first calculation that would kill or confirm it

**The formation-variable contrast between Pal 4 and the DR4 wide-binary population.**

The class needs `S(Pal 4) ≤ 0.02` and `S(WB) ≥ 0.98`. For a logistic in `log₁₀` of the
formation variable with transition width `w` dex, `S = 0.98` needs `(x−x₀)/w = ln 49 = 3.892`
and `S = 0.02` needs `−3.892`, so the key must separate the two classes by

```
Δ = 7.784 · w   dex.
```

| w (dex) | required contrast | equivalent factor |
|---|---|---|
| 0.10 | 0.778 dex | 6.0 |
| 0.15 | 1.168 dex | 14.7 |
| **0.20** (TVS1's theatre line) | **1.557 dex** | **36.0** |
| 0.43 (the Pal 4 notch that killed the local route) | 3.347 dex | 2,223 |

**Kill condition:** if the formation variable — age, or age combined with virialisation state
— does not span **≥ 1.56 dex (a factor 36)** between Pal 4 and the median DR4 pair, the class
dies on the *same* 0.43-dex notch problem that killed the local two-variable polynomial, and
it dies **before any action is written**. **Confirm condition:** a span ≥ 1.56 dex at
`w ≤ 0.2` dex, in a variable that is not the local density.

This is a two-number calculation on committed inputs (P4R1's Pal 4 age/relaxation state and
the DR4 pair sample's age proxy). It costs one afternoon and it is decisive in both
directions. The record does not carry the Pal 4 age on the lanes read here, so the first step
is to pull it; the requirement it must beat is **1.557 dex**, and that number is now fixed.

Pre-condition, one line of algebra: because the key is a **value** and not a derivative,
GMA1's ghost argument does not apply by construction (HSK-A's top-order symbol
`diag(S·A, 1)` with `A > 0` is the template, `HSK1` control a1). So the ghost risk is low and
the contrast is the real gate.

---

## 9. Which gate rows this touches, and which line it must beat

| row | what NOGO2 says | the line |
|---|---|---|
| **G8** (the ghost row; SFR1's "NOT EVALUABLE") | no C² monotone tide-keyed screen can turn G8 into a PASS; the only escape is to change the action class so the screen acts on the kinetic form as well (SFR1's lift) — and that lift then needs the charge term filtered too | `R_T > 0` and a converged `Γ_max` |
| **G1 / Cassini** (and its `Q2`) | the only matter-stable family cannot buy the suppression at `r_M`: `r_edge = 0.0022 r_M`, 447× short; `Q2 = 3.50 × Hees` at the best healthy point | `Q2 ≤ 5.2e-27 s^-2` = 1.0 × Park; ARA2's `3.19e-26` needs **6.13 ×** suppression canonical, **6.88 ×** alt (the anisotropy route needs 6.12 × in `L0`) |
| **G2 / G6** (wide binaries vs Pal 4) | not moved: the counting lemma says the obstruction is the *shape* (3 transitions), not the key's identity; the tide gives the right ordering and the wrong sign of health | `γ_v ∈ [1.16, 1.18]` canonical band and Pal 4 NEWTON |
| **G0b** (rule 6's charge) | not touched. FORM6's "NOT CONSTRUCTIBLE in form B's action family" stands | — |

**No gate word changes.** The table stays Form B 10/5/2, Form B-T 4/7/2/4, Form B-G+SFR1 9/5/2/1.

---

## 10. Files

| file | what it holds |
|---|---|
| `DEFINITIONS.md` | T, M, R formalised from the lanes' own definitions (T from GQS1's named escape, M from GQS1's media set plus GMA1's ghost, R from LOCK_ESCAPES P2 / ARA2) — written after the fact, labelled as such, not a preregistration |
| `nogo2_core.py` | the sympy core (Thm 1, Thm 2, the threshold, the reach reduction), the ledger, the counting lemma, the contrast requirement |
| `nogo2_core.out`, `nogo2_core.json` | its output |
| `numbers.json` | every number with units and the script/file that produced it |
| `NOGO2.lean`, `NOGO2_lean.out` | the Lean certificate: **exit 0**, 14 theorems, zero proof-term `sorry`, axioms exactly `{propext, Classical.choice, Quot.sound}` |
| `NOGO2_MUTATE.lean`, `NOGO2_MUTATE_lean.out` | the false twin: **exit 1**, both planted claims refuted by `decide` |
| `REPORT.md` | this file |

**How the Lean was run.** `lake env lean` deadlocked under the concurrent lane builds (three
processes at 0.3 % CPU for 15 min, no progress), so the compiler was invoked directly with
the same search path `lake env` would set:

```bash
cd fable_independent_2026/lean_2026
TC=$HOME/.elan/toolchains/leanprover--lean4---v4.34.0-rc2
LP="$PWD/.lake/build/lib/lean:$PWD/.lake/packages/mathlib/.lake/build/lib/lean:$PWD/.lake/packages/batteries/.lake/build/lib/lean:$PWD/.lake/packages/aesop/.lake/build/lib/lean:$PWD/.lake/packages/Qq/.lake/build/lib/lean:$PWD/.lake/packages/Cli/.lake/build/lib/lean:$PWD/.lake/packages/importGraph/.lake/build/lib/lean:$PWD/.lake/packages/proofwidgets/.lake/build/lib/lean:$PWD/.lake/packages/plausible/.lake/build/lib/lean:$PWD/.lake/packages/LeanSearchClient/.lake/build/lib/lean"
LEAN_PATH="$LP" $TC/bin/lean <abs path>/NOGO2.lean          # exit 0, 3m53s
LEAN_PATH="$LP" $TC/bin/lean <abs path>/NOGO2_MUTATE.lean   # exit 1
```

`NOGO2_lean.out` holds the sixteen `#print axioms` lines verbatim.

---

## 11. Verdict

* The record's screen no-go is **true and stronger than stated**: not "at most two of three
  under a scan", but *matter stability excludes both the tide key and kAU reach*, with the
  two exclusions proved as algebra rather than measured as cells.
* The obstruction is not a tuning problem. It is that the two things a screen must do —
  ignore the local density (so cold gas does not switch it) and suppress the phantom at
  `r_M` (so Cassini passes) — are done by two different objects, and each of those objects
  fails the other's gate.
* The one assumption whose removal opens a class that could hold all three is **locality in
  time**. That is a real theory programme (a relaxing formation sector on the khronon
  foliation), not a parameter.
* The number that decides it is **1.557 dex**.
