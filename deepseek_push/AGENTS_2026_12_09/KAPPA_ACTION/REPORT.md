# KAPPA_ACTION — the action zero-mode / sign route to the law's κ

**Question (k01, k04).** The present local action has `J → J + C` as a shift symmetry, so no equation
of it relates a₀ to Λ (k01 K1–K2, proven). k01's conclusion names the missing structure: *a principle
that fixes the absolute zero of the scalar's primitive **and** reverses its sign relative to the
gradient term.* This lane builds five such structures (plus the one local term the classification was
missing), derives each one's background vacuum energy and coefficient **in sympy**, and checks whether
any of them gives exactly κ = 1/2 **without a chosen constant**.

**Answer, stated first.** None does. Exactly one coefficient-free structure exists in the list — the
Gibbons–Hawking–York / de Sitter-horizon reading — and it gives **κ = 0.46066**, 8.5 % below 1/2. The
only coefficient-free construction that lands on 1/2 exactly is `a₀ = c²/(2R*)` with
`R* = √(8π/Λ)`, i.e. a length **2.894 L_dS outside the de Sitter horizon**, excluded by k05's
committed H1. The only structure that does both things k01 asked for (fixes the primitive's zero,
reverses its sign) without a ghost is the four-form promotion, and its coefficient is the free ratio
`Z/β² = 7.964 ≈ 8 = 2 × 4` — the 4 being exactly what has to be derived. **κ = 1/2 stays FITTED.**

Nothing here is adopted; no gate word is changed; the two footings are never pooled.

---

## 0. The master formula: the whole problem is one number

Work in c = 1 for all algebra; c is restored only in the physical printouts.

$$\varepsilon_{\rm vac} \;=\; D\,\frac{a_0^2}{16\pi G}
\qquad\Longrightarrow\qquad
\kappa^2 \;=\; \frac{a_0^2}{G\,\varepsilon_{\rm vac}} \;=\; \frac{16\pi}{D}
\qquad\Longleftrightarrow\qquad
\Lambda\ell_0^2 \;=\; \frac{D}{2},\quad \ell_0=\frac{1}{a_0}.$$

(script P1, exact sympy). So

$$\boxed{\;\kappa=\tfrac12 \iff D = 64\pi = 201.0619 \iff \Lambda\ell_0^2 = 32\pi = 100.531\;}$$

`D` is the only thing that matters. This also shows k01 K6's numerology guard in the same units: the
needed coefficient 7.74 against `(2−K_B) ∈ [1.75, 2]` is `7.74 × 4π⁴/15 = 201.06 = 64π`, i.e. the
same statement with the forbidden unsaturated branch's `C = 4π⁴/15` factored out.

**Why `D = 64π` and not something O(1).** `64π = 16π × 4`. The 16π is Einstein's normalisation; the 4
is the trace factor of a Lorentz-invariant vacuum in four dimensions (`T^μ_μ = −ρ + 3p = −4ρ`). So
`ρ_vac = 4a₀²/G` — k05 S1's convention-free content — **is** the number 4. Any structure that reaches
1/2 must therefore produce a coefficient of order 200 out of O(1) inputs, and the only way to do that
without a chosen number is a pure number of that size. In the whole list exactly one such pure number
appears: `24π² = 236.87`.

---

## 1. The zero mode, and the complete classification of what can break it

**(a) Reproduced (P2).** With a *generic* `J`, the static Euler–Lagrange equations for `(φ, Ψ)` from
`L = −2(∇Ψ)² + 2(2−K_B)(∇Ψ)(∇φ) − (2−K_B)J(Y) − ρ(Ψ+φ)` are unchanged under `J → J + C`: `J` enters
only through `J′`. k01 K1 stands for any kernel, not just ν_RAR.

**(b) `J·R` — the obvious local move (P3, S6).** Adding `−α J(Y) R` **does** break the shift (verified:
the a-equation changes under `J → J + C`), so `J(0)` becomes physical. But on the background

```
a³R = −6 a ȧ² + d/dt(6a²ȧ)   ⇒
L_bg = −6aȧ²[1/(16πG) − αJ] − a³[2Λ + (2−K_B)J]/(16πG)
```

The a³ potential term — the only carrier of ρ_vac — is **identical to k01's**: `Λ_eff = Λ + (2−K_B)J(0)/2`.
The only effect is `G_eff = G/(1 − 16πG α J)`, a varying-G theory. **A local coupling to J cannot move D.**

**(c) The only local term that can (P4).** A nonlinear `W(J)` pins `J(0)` at `W′(J) = (2−K_B)`. For
`W = (λ/2)(J/a₀² − j₀)² a₀²`:

```
J(0)/a₀² = j₀ − (2−K_B)/λ ,   D = (2−K_B) j₀ − (2−K_B)²/(2λ)  <  (2−K_B) j₀
```

A bounded-below `W` can only *lower* D below `(2−K_B)j₀`; the hard-pin limit `λ → ∞` gives
`D = (2−K_B)j₀`. So `D = 64π` requires `j₀ = 64π/(2−K_B) = 32π = 100.53 a₀²` — a chosen number, and
**222× the primitive's entire span** (`I = 2∫₀^{s_sat} s Δ′ ds = 0.4525 a₀²` for ν_RAR, 0.0719 a₀² for
the exponential carrier). This reproduces k01 K4 in the D language and is the reason every "fix the
zero" route below fails on size rather than on sign.

**Complete local classification.** Invariants of the bulk vacuum energy under `J → J + C`:
| coupling | status |
|---|---|
| `J′(Y)` only (the present action) | shift exact → `J(0)` free → κ undetermined (k01) |
| `J·(GB)`, `J·R∧R̃` | genuine total derivatives in D = 4 (P11: Euler density integrates to 32π²χ) → no effect |
| `J·R` | breaks the shift, but only rescales `G` (P3) → D untouched |
| `W(J)` nonlinear | fixes the zero, but `D = (2−K_B)j₀`, a chosen number (P4) |
| Legendre structure (four-form) | reverses the sign; coefficient becomes a coupling ratio (S3b) |
| global constraint (sequestering) | fixes the zero non-locally; value = the cosmic average (S2) |

**Nothing in (a)–(c) is a derivation of 64π.** The remaining possibilities are the five structures.

---

## 2. S1 — the Gibbons–Hawking–York boundary term

**Construction.** `S_GHY = (1/8πG)∮_{∂M} d³x √h K`.

**Background vacuum energy (P5).** On FLRW with the boundary at `t = const` (`n^μ = (1,0,0,0)`,
`K = 3H`, `√h = a³`), in units of `1/16πG`:

```
√h K = 6a²ȧ = 2 d(a³)/dt      (residual exactly 0)
```

GHY is a **total derivative**: it fixes the value of the action on a boundary and cannot shift a bulk
constant. It carries no `J`, so it neither fixes the primitive's zero nor reverses its sign (P6).
**D is unchanged by GHY: 0.**

**Where a number does come from (P7).** GHY's only dimensionful on-shell content is at a horizon: the
surface gravity `κ_sg = c²/L`, hence the Unruh/Gibbons–Hawking acceleration `a_h/2π`. Identifying

```
a₀ = c²/(2π L_dS),  L_dS = √(3/Λ)   (H = √(Λ/3))
⇒  κ = √(8π/3)/(2π) = √(2/(3π)) = √6/(3√π) = 0.46065887
⇒  D = 24π² = 236.8705 ,   Λℓ₀² = 12π² = 118.435
```

**This is the only coefficient-free value in the study.** It is not 1/2: 1/2 needs `D = 64π = 201.06`,
and `24π²` is 1.18× that. In κ the gap is 8.5 %.

*Reading the D column for S1 correctly:* GHY's **bulk** contribution is exactly **0** (it is a total
derivative). `D = 24π²` is what the *horizon relation* implies once translated with `D = 16π/κ²` — it is
the D that the relation demands, not a vacuum energy GHY generates. The same caveat applies to S1′
(`D = 64π` implied). For the other rows D is computed from the structure's own ε_vac.

**Sign and ghost.** Sign positive by construction (the horizon reading produces a positive Λ). No new
degree of freedom — GHY is a boundary functional of the induced metric. (Standard caveat, not a ghost:
the Euclidean conformal-factor problem.)

**Against the record.** 0.460659 is exactly ELM1/KPE1's `c2.V5` — the "Friedmann coupling, rate/2π
(Gibbons–Hawking reduced wavelength)" value, already in the corpus. ELM1's data-free eliminator X3
(π-parity, proven over PID1/QLR1's grammars) classifies it as **π-odd** (`κ² = 2/(3π)`) and proves the
π-odd family contains no 1/2. So this structure's number is independently excluded from being 1/2 by a
committed line, not just by arithmetic.

**The exact-1/2 variant, and why it is dead (P8).** Taking `R* = √(8π/Λ)` instead of `L_dS`:

```
a₀ = 1/(2R*)  ⇒  κ = 1/2 exactly,  Λℓ₀² = 32π = 100.531,  A_Λ ≡ 4πR*²Λ = 32π² = 315.83
R*/L_dS = √(8π/3) = 2.8944
```

`R*` is **2.894× the Hubble radius — outside the de Sitter horizon** — and `A_Λ = 32π²` while every
Schwarzschild–de Sitter horizon has `A_Λ ≤ 12π = 37.70` (k05 S2/H1, committed). This is the one
construction in the whole study that gives exactly 1/2 with no chosen constant, and it is
geometrically impossible.

**If the primitive had to carry ρ_Λ instead** (S1d): `D = 24π²` would need `J(0)/a₀² = D/(2−K_B) = 118.4`,
262× the kernel's span. So even a correct coefficient cannot be absorbed by the primitive.

---

## 3. S2 — a global vacuum-energy sequestering constraint

**Construction.** Λ becomes a Lagrange multiplier fixed by the spacetime average of the field
Lagrangians (Kaloper–Padilla / unimodular-plus-average). This *is* the one principle that removes an
additive zero mode without choosing a constant, and it is what k02 tested.

**Recomputed (P9, P10).** On shell and curl-free the scalar's Lagrangian density is
`L_φ = (2−K_B)a₀²F(s)/(16πG)`, `F = 2sΔ − j`. Against the cosmic peculiar-acceleration field
(Maxwellian, rms 0.005–0.012 a₀ today, ∝ D/a²):

```
⟨L_φ⟩/ρ_Λ = 5.2e-6 … 1.8e-5     (reproduces k02's committed 0.6–2.3e-5)
⇒ D = 64π·⟨L_φ⟩/ρ_Λ = 1.05e-3 … 3.70e-3
⇒ κ_pred = 1/(2√(⟨L_φ⟩/ρ_Λ)) = 117 … 219
```

**Sign and ghost.** The sign is whatever the average's sign is (free); no propagating mode is added
(Lagrange multiplier). `Λℓ₀²` would be 5.3e-4 … 1.8e-3 against the needed 100.53.

**Verdict.** Sequestering fixes the zero in principle — and this is exactly why it is informative that
it fails: the value it fixes is the *cosmic average of the scalar's Lagrangian*, i.e. the field at
0.01 a₀, not `a₀²/G`. Off by 5 orders in ρ_Λ and 2.4 in κ. **Closed on magnitude, independently of sign
and of the O(1) convention** — k02's conclusion stands and is now expressed as a D.

---

## 4. S3a — a topological θ term

**Construction.** `θ F∧F`, `θ A∧F`, or the gravitational `θ R∧R̃`.

**Background vacuum energy (P11).** All are exact or vanish by degree in D = 4: `F∧F` is an 8-form on
a 4-manifold; `A∧dA = ½d(A∧A)`; `R∧R̃ = d(CS)`. Verified exactly on the one non-trivial topological
4-form, the Euler density: `∫√g E₄ = 24H⁴ · 8π²/(3H⁴) = 64π² = 32π²χ`, χ = 2. **D = 0.**

**The parity point, stated correctly (P12).** The tempting argument — "θ = π flips parity, therefore it
flips the sign of the coupling" — fails for a specific and decisive reason: the term whose sign must
reverse is `−(2−K_B)J(Y)` with `Y = |∇φ|²`, which is **parity-even** (`Y(x) − Y(−x) = 0`, verified).
A parity-odd term cannot reverse the sign of a parity-even operator. θ has no route to the required
flip, and it contributes nothing to D. (Separately, ELM1's π-parity is about the *power of π* in `κ²`,
not about spacetime parity — the two must not be conflated; ELM1's census is used in §2, where it
belongs.)

**Sign and ghost.** Zero; none (topological).

---

## 5. S3b — the four-form flux promotion

**Construction (k04's, re-derived).** A three-form potential with `F = q ε`, vacuum action
`P(q) = Zq²/2 + b β² q²`, and `a₀ = β√G |q|`.

**Background vacuum energy (P13).** The four-form's gravitating energy is the Legendre form
`ε = qP_q − P`, **not** `−P`:

```
ε = q²(Z/2 + bβ²)  > 0            [sign REVERSED relative to k01's −b a₀²/G]
κ² = a₀²/(Gε) = 2β²/(Z + 2bβ²)
D  = 8π(Z/β² + 2b)
```

**The coefficient.** `κ = 1/2` requires

```
Z/β² = 8 − 2b = 7.9640     (b = (2−K_B)I/16π = 0.01801, 2b = 0.0360)
```

`Z` and `β` are two couplings in one ratio: **a chosen number.** Nothing in the four-form fixes it.
With the canonical normalisation `Z = 1` (`L = −F²/(2·4!)` gives `P = q²/2`), the condition is

```
β² = 1/7.9640 = 0.12557     ⇒  a₀² = Gq²/8
```

and that is **`ρ_vac = q²/2 = 4a₀²/G` restated**: 8 = 2 × 4, where the 2 is the quadratic Lagrangian's
and the 4 is the target. So the four-form converts "why 32π" into "why 8", and the 8 *contains* the 4.
**Circular (P14).** It is a cleaner question, as k04 said, not an answer.

**Sign.** Positive: `ε = qP_q − P > 0` for `Z > 0`. This is the only structure in the list that
reverses the sign while leaving the MOND gradient term untouched (k04 F1 stands).

**Ghost status.** No propagating mode in the flux sector; `Z_eff > 0` everywhere (k04 F6). **But** the
committed correction `k04_F6_CORRECTION_2026-09-27.md` supersedes F6: the test is the slaved scalar's
longitudinal coefficient `C_L,eff = dg_N/dg_φ` at fixed Π, and on k04's own kernel and couplings
`C_L,eff < 0` for **2.39 < g_N/a₀ < 155** (`ω² = −0.86(ck)²`), i.e. the static scalar equation is
**not elliptic** over 1.8 decades, covering 17 %/15 % of SPARC points (Υ = 0.7, canonical/alt) and a
shell 639–5154 AU around every solar-mass star. So: no ghost, but a **gradient instability** — the
four-form is not healthy as a local completion.

**Verdict.** The best structure against k01's stated criteria (fixes the zero: yes; reverses the sign:
yes; no ghost in the flux) and the worst on the coefficient: `7.964 ≈ 8`, chosen.

---

## 6. S4 — a second scalar with an opposite-sign kinetic term

**Construction.** `L = −(2−K_B)J(Y_φ) + λ(2−K_B)J(Y_χ)`, both primitives zeroed at the Newtonian end.

**Background vacuum energy (P15).** With `J(0) = −I a₀²`:

```
D(λ) = (2−K_B) I (λ − 1)   =  0.9050 (λ − 1)   at K_B = 0
```

- `λ = 1`: **D = 0 exactly.** The ± pair cancels the vacuum energy identically — which is the *opposite*
  failure: no Λ, no de Sitter, no a₀ to define.
- `D = 64π`: **λ = 223.16** — a chosen constant, with a ghost carrying 223× the healthy mode's kinetic
  term.

**The healthy version (P16).** The only ghost-free use of a wrong-sign kinetic term is a ghost
condensate: `P(X) = −X + X²/M⁴`, `P′(X₀) = 0 ⇒ X₀ = M⁴/2`, `ε = −P(X₀) = M⁴/4`,

```
D = 4π M⁴/a₀²  ⇒  D = 64π needs M⁴ = 16 a₀²/G = 2.101e-9 J/m³  ⇒  M = 3.17 meV
```

Healthy (`P′(X₀) = 0`, `P″ > 0`), and the scale is the dark-energy scale (ρ_Λ^{1/4} = 2.24 meV) — but
`M⁴ = 4ε_Λ` is a chosen ratio, i.e. the same 4 as everywhere else. Not a derivation.

**The action already carries one (P17).** `K(Q) = K₂(Q−Q₀)²` with `K₂ < 0` is in the action today
(THE_ACTION §3). At its own minimum `K(Q₀) = 0` exactly: a wrong-sign kinetic term sitting at its
minimum contributes **nothing** to the vacuum energy. A wrong-sign term is not, by itself, a
vacuum-energy mechanism.

**Sign and ghost.** Sign positive for λ > 1, zero at λ = 1. **Ghost: yes** for the naive pair
(negative-norm state, Hamiltonian unbounded below); no ghost only in the condensate, which re-introduces
a free constant.

---

## 7. S5 — a shift-symmetry-breaking mass term `−½m²φ²`

**Construction.** The direct test of "does breaking the shift symmetry fix the zero?"

**Result (P18).** **It breaks the wrong symmetry.** The mass term depends on φ, not on J: the
`J → J + C` shift still changes the action by a constant times the 4-volume, so `J(0)` stays free and
the zero mode survives untouched. And `φ₀ = 0` by the residual `φ → −φ` symmetry, so its vacuum energy
is **exactly zero**: `D = 0`.

**Its size (P19).** The mass term does real damage elsewhere. It adds `m²φ` to the static equation; in
the deep-MOND regime with `φ = −√(GMa₀) ln(r/r_M)` the first-order fractional change of the force at
radius r is

```
|Δg/g| = m² |∫_{r_M}^{r} r′² φ dr′| / (GM)
```

For a 10¹¹ M☉ galaxy: `|Δg/g| = 0.1` at 20 kpc requires **m < 1.43e-21 /m = 2.81e-28 eV**. The mass whose
`½m²φ₀²` could carry ρ_Λ is `(4a₀²/G)^{1/4} = 2.24 meV = 2.24e-3 eV`, **7.96e24× above the bound**. A
meV-scale mass would kill the RAR beyond ~0.005 AU.

**Sign and ghost.** Zero; none for `m² > 0` (a tachyon for `m² < 0`). Dead twice: wrong symmetry, and
26 orders of magnitude out of range.

---

## 8. The sign theorem, and the independence test

**Sign theorem (P20).** Within *any* scalar sector that is a function of `Y` alone and admissible
(`Δ′ > 0`), the empty-Newtonian-vacuum zero gives

```
D = −(2−K_B) I,   I = 2∫₀^{s_sat} s Δ′(s) ds > 0
⇒ D = −0.9050 (ν_RAR), −0.1439 (exponential carrier)  ⇒ κ² = 16π/D < 0
```

Negative for **every** kernel, every `K_B ∈ [0,1)`, both footings. So the sign flip k01 demands is not
a detail — it is the difference between a real κ and an imaginary one, and it cannot be had inside the
class. Leaving the class has exactly two doors: a **Legendre structure** (four-form, sign flipped, no
ghost) or a **wrong-sign kinetic term** (sign flipped, ghost). Every other entry in the list is a
variation on one of those two, and both doors lead back to a chosen number.

**Independence test (P21).** `dκ_pred/dκ_law`:

| structure | prediction | derivative |
|---|---|---|
| S1 GHY / dS horizon | 0.460659 | **0** (independent) |
| S3b four-form | `√(2β²/(Z+2bβ²))` | **0** (independent) |
| S2 sequestering, S4 second scalar, S5 mass | has a free parameter | 0, but **vacuous** — no prediction |
| (definition trap: `a₀² = −G T^μ_μ/16`) | κ by construction | **1** → renaming |

The test bites in only one place, and it is worth naming because it is the trap: **defining** a₀ by the
trace of its own stress tensor, `a₀² = −GT^μ_μ/16` (equivalently `a₀² = Gρ/4`), returns κ = 1/2 exactly
and proves nothing — it is `ρ = 4a₀²/G` written backwards, and it moves with the law's κ. The GHY value,
by contrast, does not move: set κ_law = 0.4 and §2 still says 0.46066. That is what a derivation
candidate looks like, and it is why its failure to be 1/2 is informative rather than fatal.

---

## 9. The table

`D` = coefficient of `a₀²/(16πG)` in the vacuum energy; `κ = √(16π/D)`; target `D = 64π = 201.06`.

| structure | D | κ_pred | sign | ghost | fixes zero / reverses sign |
|---|---|---|---|---|---|
| *(class)* present action, Y-only | `−(2−K_B)I = −0.91` | **imaginary** | neg | none | no / no |
| **S1 GHY boundary term** | `24π² = 236.87` *(implied; bulk = 0)* | **0.46066** | + | none (boundary) | no / no |
| S1′ same, `R* = √(8π/Λ)` | `64π = 201.06` *(implied)* | **0.5** | + | none | no / no — **EXCLUDED, k05 H1** |
| S2 sequestering | `1.1e-3 … 3.7e-3` | 117 … 219 | free | none (multiplier) | **yes** / no |
| S3a θ term | 0 | — | 0 | none (topological) | no / no |
| **S3b four-form** | `8π(Z/β²+2b)` | 0.4989 at `Z/β²=8` | + | none in flux; **scalar non-elliptic 2.39 < s < 155** | **yes / yes** |
| S4 opposite-sign scalar | `(2−K_B)I(λ−1)` | needs λ = 223.2 | + | **yes** (naive); cured only by a condensate | no / **yes** |
| S5 mass term | 0 | — | 0 | none (m² > 0) | no / no |
| S6 `J·R` (only local J coupling) | `(2−K_B)J(0)/a₀²` | unchanged | neg | none; varying G | **yes** / no |

**Read the table this way.** Only two rows achieve "yes / yes" on k01's two requirements: the four-form
(no ghost, free coefficient) and the opposite-sign scalar (free coefficient, ghost). Only one row gives
a number with no chosen constant (S1, 0.46066). No row gives 1/2 with no chosen constant, except S1′,
which is geometrically excluded.

---

## 10. Verdict against named lines

- **Row it would move:** the theory row on κ — THE_ACTION §2 parameter `a₀` / §6 open item 1 /
  requirement 13, and `deepseek_push/DR4_CLOSURE_2026_12_09/CLOSURE_ROUTE.md`'s kappa row. It moves from
  "FITTED, no structure known" to "**FITTED, one coefficient-free structure known, and it gives 0.4607**".
  That is a change in the *state* of the row, not in its word: **κ = 1/2 stays FITTED.**
- **Exact line it must beat.** To call 0.4607 a derivation of 1/2 one must beat 8.5 % in κ — and, since
  κ ∝ a₀, the same 8.5 % in a₀. k03 P1's requirement is `σ(a₀)/a₀ ≤ 2.8 %` for a 3σ separation; the corpus
  BTFR mass-budget floor is **9.47 %** — a factor 3.3, and a floor, not statistics. In the data: 0.46066 is 0.06σ from BTFR
  (0.465 ± 0.076), **2.10σ** from the distance-free value (0.551 ± 0.043), and 1.87σ from k05 S3's
  combined 0.530 ± 0.037; 1/2 is 0.81σ from that combined value. Degenerate with the H₀ tension at
  0.2 % (k03 P2). **The data cannot separate them; the arithmetic can, and it says 0.4607 ≠ 0.5.**
- **Against k01.** K1–K2 reproduced with a generic `J` (P2). K4's size obstruction is reproduced
  (`j₀ = 32π = 100.53 a₀²` against a span of 0.4525 a₀², 222×). K6's 7.7 is shown to be `64π` with
  `C = 4π⁴/15` factored out. k01's diagnosis — *fix the zero and reverse the sign* — is confirmed as the
  right diagnosis, and this lane adds the quantitative reason it cannot succeed: the sign flip is
  available (four-form, or a ghost) and the size is not (the coefficient is always a chosen number).
- **Against k04.** F1's sign reversal re-derived (`ε = qP_q − P`, positive). F2's `Z/β² = 7.964`
  re-derived, and sharpened: with canonical `Z = 1` it is `β² = 1/8`, i.e. `a₀² = Gq²/8`, which is
  `ρ = 4a₀²/G` restated — the 8 contains the 4. F6 does **not** stand: the committed correction
  (`k04_F6_CORRECTION_2026-09-27.md`) makes the slaved scalar non-elliptic for `2.39 < g_N/a₀ < 155`,
  so the four-form's local completion is unstable over 1.8 decades. This lane does not re-derive that
  correction; it cites it and it must be carried with any use of the four-form.
- **Against k05.** S1's H1 is the load-bearing exclusion: exactly 1/2 needs `A_Λ = 32π² = 315.83` and no
  SdS horizon has `A_Λ > 12π = 37.70`. S1 of k05 (the only convention-free content is `ρ = 4a₀²/G`) is
  the same statement as `D = 64π`.
- **Against ELM1.** 1/2 is `c7.V2 = 1 × (D−3)/2` — the factor 1/2 is the **assigned** horizon conversion
  `V2 = (D−3)/2`, not a derived number. The GHY value is `c2.V5`, π-odd, and ELM1's data-free elimination
  proves the π-odd family contains no 1/2. So ELM1 and this lane agree: 1/2 requires the π-even
  (Newton) coupling, which is a premise, not a result.

---

## 11. What is proven, what is assumed

**Proven (sympy, exact, in `kappa_action_structures.py`):**
- `κ = 1/2 ⟺ D = 64π ⟺ Λℓ₀² = 32π` (P1).
- k01 K1 for a *generic* `J` (P2).
- `√hK = 2d(a³)/dt` on FLRW: GHY is a total derivative (P5).
- `J·R` leaves the a³ potential term exactly k01's and only rescales `G_eff` (P3, P22).
- A nonlinear `W(J)` pins the zero, with `D ≤ (2−K_B)j₀`; `D = 64π` needs `j₀ = 32π` (P4).
- `κ_GHY = √(8π/3)/(2π)`, `D = 24π²`; the `R*` variant gives exactly 1/2 with `A_Λ = 32π²` (P7, P8).
- `∫√g E₄ = 64π²` and every θ term is exact or vanishes by degree (P11); `Y` is parity-even (P12).
- Four-form: `ε = qP_q − P`, `κ² = 2β²/(Z+2bβ²)`, `Z/β² = 7.964`, `β² = 1/8` at canonical `Z = 1`
  (P13, P14).
- Opposite-sign pair: `D(λ) = (2−K_B)I(λ−1)`, zero at λ = 1, `64π` at λ = 223.16; the condensate's
  `M = 3.17 meV`; `K(Q₀) = 0` (P15–P17).
- Mass term: shift untouched, `φ₀ = 0`, `m < 2.81e-28 eV` (P18, P19).
- Sign theorem `D = −(2−K_B)I < 0` (P20).
- Independence test (P21).

**Assumed / not proven:**
- The GHY horizon identification `a₀ = c²/(2πL_dS)` is a **postulate**, not a theorem. GHY supplies the
  geometric number (`κ_sg = c²/L`, the Unruh factor 2π); it does not prove a₀ equals it. What it does
  prove is that *if* a₀ is that, no constant was chosen.
- S2's cosmic field model (Maxwellian rms 300–600 km/s, linear growth) is k02's, reused and reproduced.
- S4's ghost-condensate normalisation `P = −X + X²/M⁴` is the standard one; a different `P` changes
  `M` by an O(1) factor, not the conclusion.
- S5's bound is first-order in `m²` on the deep-MOND background; the scaling `m²r² ln r` is exact at
  that order.
- The k04 F6 instability band is **cited**, not recomputed here.
- `c₁₄ ≈ 1e-5` and `c₂ ≤ 0.05` are not used; `K_B ∈ [0, 0.25]` throughout.

**No Lean.** Nothing in this lane is a formal statement; the algebra is sympy and the numbers are
physical inputs, so a Lean skeleton would be theatre.

---

## 12. Files

| file | what |
|---|---|
| `kappa_action_structures.py` | the whole computation (sympy + scipy), 22 checks, `MUTATE=1` twin run |
| `kappa_action_structures.out` | main run, exit 0, 0 FAIL |
| `kappa_action_structures_MUTATE.out` | twin run (D = 60π instead of 64π; `Z/β² = 8.000` instead of 7.964), exit **1**, both twins bite |
| `kappa_action_results.json` | machine-readable results |
| `numbers.json` | every number with units and its producing script |

Reproduce: `python3 kappa_action_structures.py kappa_action_results.json` (exit 0);
`MUTATE=1 python3 kappa_action_structures.py kappa_action_results_MUTATE.json` (exit 1).
