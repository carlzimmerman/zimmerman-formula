# D3 / θ — what equation could fix the second argument of `a0_eff = a0 e^{κθ}`?

Lane `deepseek_push/AGENTS_2026_12_19_D3_THETA`. **Information only; adopts nothing; moves no gate
word.** `κ = 1/2`, the share `5.41` and `L*` stay **FITTED**; footings never pooled (canonical
`a0 = 9.360324825027975e-11`, alt `a0 = 1.1312035414413022e-10` m s⁻²). Every data number below is
produced by `d3_theta.py` → `d3_theta.out` (269 lines, exit 0); every record number is quoted with
its tag. Nothing outside this folder is touched.

---

## 0 · Answer first

**1. θ as D3 uses it is a placeholder, not a variable: it has no equation anywhere in the record,
and the record contains three different objects wearing the same symbol.** The record's own θ (the action's clock
field) is provably the wrong object: it is shift-symmetric and *stealth* at the record's own clock
normalisation (QW15), and its variation is the zero functional in the charge sector (G8). CL4's θ is
a different thing: it is *defined* by `ρ_eff = ρ_Λ e^{θ}`, i.e. it is the logarithm of an unmeasured
local vacuum density. So "an equation for θ" and "an equation for the local vacuum density" are the
same problem. CL4 says of the companion sector, verbatim: **"No equation for ε exists in the
record."** D3's ledger entry says the same: **"needs an equation for `theta`/`eps`."**

**2. Eight candidate constructions are examined (C1–C8). The three that are genuine equations of
motion or laws (C1, C2, C7) are all record-native and all three fail with numbers; the others are
identifications or already closed (C4–C6, C8).** The de Sitter / Deser–Levin thermal clock is the
only *dimensionless, zero-free-parameter, record-native* candidate. It exists, and it fails twice:

- **260× too small between galaxies**: it predicts a between-galaxy scatter of **0.0013 dex** where
  **0.339 dex** is observed (its θ has sd 0.0058 in ln; the anomaly needs 1.56);
- **wrong sign within a galaxy**: it predicts `dlog10 a0_eff/dlog10 R = −0.030 ± 0.005` where R3/R4
  measure **+0.233 ± 0.058** (4.5σ);
- and the self-consistent version of the same idea is DSU1, which produces **no per-galaxy θ at all**
  — it renormalises the law once and for all to `a0 = 2cH`, 11.58× the framework's `cH/Z`.

**3. Nothing in the record makes θ a function of the local ratio, the potential, the density, or the
action's clock.** `a0_eff/a0 = F(y)` with `y = g_bar/a0` leaves **0.338 of 0.339 dex** (r² = 0.009):
*no* function of the local acceleration can carry the anomaly. The potential route
(`a0 ∝ √Φ`, the record's last live kernel regime, D8) fails a normalisation-free two-variable test at
**7.6σ** (joint coefficients `(0.25, 0.25)` predicted; `(+0.230, −0.099)` measured).

**4. The 46 % efficiency fixes nothing.** It is a *proxy* ratio (0.1003 dex/SD ÷ 0.2171 dex/SD), κ
cancels out of it, and the record's own scans move it from **0.99 to −0.08** on the same 153 galaxies.
It also coincides with `κ_PT = 0.460659` to 0.27 %; that is a digit-string coincidence, recorded and
rejected in §3.

**5. D3 is blocked twice over: no equation *and* a measured null on the only bridge.** Even if a θ
existed, the record's only calibration of it (`SBeff ↔ s_q`) needs one SD of `s_q` to equal **1.74 dex**
of SBeff (a factor 55 in surface brightness, measured nowhere), and P3 has now measured the galaxy
side: the best age proxy gives **+0.044 ± 0.044 dex/SD** against the **0.217** the identification
demands (4.0σ). The bridge is not merely unmeasured — what is measurable of it is null.

---

## 1 · What θ is in the record — three objects, no equation

### 1.1 θ as the action's clock field (`THEORY.md`'s θ) — defined, and provably inert

This is the only θ in the record with an action, an equation of motion and a Lean certificate. From
`QW15_THETA_SECTOR/REPORT.md` §0, verbatim:

> "Its clock `theta` — the field `THEORY.md` calls `theta` and whose velocity is `v = ∂ᵣθ` — enters
> through **one** term, `√(−g) μ²(Q−1)²/(2K)` with `Q = √(−g^{ab}θ_aθ_b)` … The Euler–Lagrange
> equation is the divergence of that current:
> `∂_m [ √(−g) (μ²/K) ((Q−1)/Q) g^{mn} ∂_n θ ] = 0`"

and then the two facts that matter:

> "**That equation supplies no period.** It is a conservation law: `theta` enters only through its
> derivatives, so `theta -> theta + k` is an exact symmetry of the equation and there is no
> potential. Consequently **every constant-gradient clock is an exact solution** … Therefore **no
> function of the parent's clock data can be the period** (`no_period_functional` …)"

> "At `Q = 1` — the unit-clock locus, which is exactly the record's clock normalisation — the
> density, the current and the equation all vanish identically (`clockDensity_one`, `fq_one`,
> `current_zero_of_Q_one`, `unit_clock_stealth`). The reduction did not lose the clock sector; the
> sector is **stealth** there."

The same object appears in G0b's flux postulate `P_EX = ∫dτ∫dx 4πx² J_s ∂_x θ`, and there the
variation is zero as well — `CLOSING_AUDIT_6rows.md` §1(2), quoting the frozen G8:

> "**G8** frozen flux zero — the frozen action's `theta`-variation is the zero functional
> (`FluxFun 0 Rs Rd = 0`, and the frozen charge sector has no `theta` at all), so a nonzero flux is
> **never** a consequence of (A)"

Three consequences for D3, and they are structural, not numerical:

1. **`e^{κθ}` is not a function of this θ.** θ enters only through ∂θ; the exact symmetry
   θ → θ + k forbids any dependence on θ itself. A postulate `a0_eff = a0 e^{κθ}` written on the
   record's own θ explicitly breaks a symmetry that QW15 proved, and must say so and say how.
2. **The shift-invariant combinations are inert.** The only shift-invariant local object is
   `Q = √(−g^{ab}∂_aθ ∂_bθ)`, and on the record's own normalisation `Q = 1` identically — where the density,
   current and equation all vanish. `θ ∝ ln Q = 0`. The record's clock sector therefore *predicts*
   `a0_eff = a0`, i.e. the rigidity of CL4 §3.0, rather than a 0.27-dex spread.
3. θ here has dimensions of length (time × c); it is not the dimensionless per-galaxy number D3 needs.

**Verdict on the record's own θ: it is defined, exact, certified — and structurally incapable of
carrying the second argument. This is the strongest statement in this memo, because it is a theorem
in the record, not a judgement.**

### 1.2 θ as CL1's F3 — the log of a local vacuum density (a dictionary, not a dynamics)

`CLOCK_CERT/README.md`, F3, verbatim:

> "**F3 (clock reading of the 1/2):** if a0 = kappa c sqrt(G rho) and rho_loc = rho_Lambda * exp(z),
> then a0_eff = a0 * exp(z/2) because sqrt(exp z) = exp(z/2); equivalently a0_eff^2 = a0^2 * exp(z).
> Certified as identities (exp_half_sq, sqrt_local, a0_local_density)."

This is where CL4's θ comes from: `ρ_eff = ρ_Λ e^{θ}`, `a0_eff/a0 = e^{θ/2}`. It is an **identity**, certified in Lean as `exp_half_sq`, `sqrt_local` and
`a0_local_density` (CL1.lean, 39 theorems), and it is a *dictionary*: it converts a given `ρ_loc`
into a given `a0_eff`. It contains no equation for `ρ_loc`. The record's only attempt at a dynamics for that
object is CL4 §6 **S1**, verbatim:

> "**S1** a screened *local* vacuum density: `ρ_eff = ρ_Λ + ε·ρ_local` with ε ~ 2e-6, or a local
> cosmological term, giving a signed `θ`. This has the leverage (2.5 dex available at ε = 1) and can
> be two-sided, and **it is not the TVP** — it is a new sector attached to the `ρ` of
> `a0² = Gρc²/4`. No equation for ε exists in the record."

So the honest answer to "what is θ?" is: **θ ≡ ln(ρ_loc/ρ_Λ), where ρ_loc is a local vacuum density
for which the record has no equation, no kinetic term, no source and no boundary condition.** The
symbol is a bookkeeping device for "whatever makes a0_eff differ from a0".

### 1.3 θ as CL4's "latent clock" — a name plus a demand

CL4 §6 C1, verbatim:

> "**C1 — the clock.** `a0_eff/a0 = e^{κθ}` with θ a per-galaxy (global, per CL3) signed variable and
> `ρ_eff = ρ_Λ e^{θ}`, i.e. a **local/fossil vacuum density**. This *is* CL1's F3, and it is exactly
> one new postulate. It reproduces the group exponent by construction and the SPARC slope with one
> calibration. **CONDITIONAL.**"

CL4 §0, verbatim: "Only row 12 survives, and it survives as a *postulate*, not as a consequence of
TVP." The ledger's D3 row adds: "one new sector; needs an equation for `theta`/`eps`;
46 %-efficient-proxy calibration unmeasured".

**What the symbol is actually carrying is two definitions joined by a demand.** Ledger §3.3,
verbatim:

> "One latent `theta` requires `d theta/d ln SBeff = 0.1312/0.5 = 0.2624 ~ 1/4` and
> `d theta/dz(s_q) = 1`, hence `theta = (1/4) ln(SBeff/S_0) = z(s_q)` — **one SD of `s_q` ⟺
> `Delta log10 SBeff = 1.74` dex**, a factor 55 in surface brightness. "That number is measured
> nowhere""

Read carefully, this is not an equation for θ. It is:

- **definition A (galaxies):** `θ ≡ ¼ ln(SBeff/S_0)` — i.e. θ *is* the fitted SPARC slope, rescaled;
- **definition B (groups):** `θ ≡ z(s_q)` — i.e. θ *is* the group's standardized quiescent fraction;
- **a demand:** that A and B be the same variable. That demand is one number (1.74 dex per SD) and a
  functional form (is SBeff a linear projection of s_q?), neither of which is measured.

**Discrepancy recorded (cosmetic).** The intermediate `0.2624 ≈ 1/4` is `dθ/d(log10 SBeff)`; read per
ln it is 0.114 and the "≈ 1/4" does not hold. The final form `θ = ¼ ln(SBeff/S_0)` is the
self-consistent one — it gives `a0_eff/a0 = (SBeff/S_0)^{1/8}`, slope **0.125 dex/dex**, against the
measured `+0.1312 ± 0.0345` (0.18σ). A base-10/base-e slip in one intermediate step; no conclusion
moves, but anyone implementing `θ = (1/4) ln(SBeff/S_0)` should know the two numbers in CL4 §4.4 are
in different bases.

### 1.4 The naming hazard, stated once

Three objects, one symbol:

| symbol | where | dimension | has an equation? |
|---|---|---|---|
| θ (action clock) | `THEORY.md`, QW15, G8, `P_EX` | length | yes — and it is stealth, shift-symmetric, no period functional |
| z (CL1 F3) | CL1, CL4 C1/S1 | dimensionless | no — it is `ln(ρ_loc/ρ_Λ)` with `ρ_loc` unmodelled |
| `z(s_q)` (GQS1) | MI, CL4 §4.4 | dimensionless, standardized | no — it is a proxy's z-score |

D3's postulate uses the first symbol's name, the second's meaning and the third's normalisation. Any
future lane should rename them: `θ_act`, `θ_ρ`, `θ_q`.

---

## 2 · The candidate constructions, one at a time

Summary table; the numbers are this lane's (§S2–S8 of `d3_theta.out`), the record references are tags.

| # | candidate | equation | free parameters | testable on SPARC? | verdict |
|---|---|---|---|---|---|
| **C1** | action clock (QW15) | `∂_m[√(−g)(μ²/K)((Q−1)/Q)g^{mn}∂_nθ] = 0` | none | **predicts zero**, so null-only | **structurally incapable**: shift symmetry + `unit_clock_stealth` |
| **C2** | de Sitter / Deser–Levin thermal time | `θ = ½ln(1+a²/(cH_Λ)²)` | **none** | **yes** | **FAILS**: 0.0013 dex vs 0.339; within-galaxy slope −0.030 vs +0.233 (4.5σ); coupling 56× |
| **C3** | local acceleration ratio | `θ = f(y)`, any `f` | one function | **yes** | **EXCLUDED**: r² = 0.009; 0.338 of 0.339 dex survives at fixed `y` |
| **C4** | formation/SFR clock (D9) | `θ = z(s_q)` | standardisation + the 1.74-dex bridge | group side yes, galaxy side **no** | **identification, not an equation**; κ forced by dimensions; bridge measured null (P3) |
| **C5** | form B's formation-set normalisation | `θ_X = ln[X_f/X_L(g_bar)]` | one function `g_b,f` per galaxy | yes | **FAILS / no content**: const-`X_f` worse than a constant (r² = −0.05), y-slope 3.1σ; free `X_f` = 1 parameter per galaxy; and the normalisation itself is *transport, selects no amount* |
| **C6** | the record's law kernel `μ(u,s)` | `μ_B(u e^{-κθ})` — a second argument in the interpolation | one function of two variables | only as a fitted function | **form available, content absent**: K-AQUAL is derived as a one-argument kernel (residual 0) |
| **C7** | potential (D8's live regime) | `θ = ln(Φ/Φ_ref)` ⇒ `a0 ∝ √Φ` | one dimensionful `Φ_ref` | **yes** | **FAILS**: `la` vs `log V_flat` slope 0.37 ± 0.11 vs 1.00 (5.8σ); joint mass coefficient 7.6σ |
| **C8** | fossil `H(z_form)` (CL4 channel 11) | `θ = ln[H(z_f)/H_Λ]` | `z_f` per galaxy | yes | **CLOSED** (CL4 W11): up only, predicts a floor at a0 that the data violate at 3.2σ |

### C1 — the action's clock field

Equation and properties as §1.1. Free parameters: none (`μ²/K` is a common factor and drops out —
`thetaEq_zero_iff`). Testability: it makes a *null* prediction, so it is not a candidate for a
0.27-dex spread; it is a candidate for "no second argument", which is D2's closure.

The one construction worth naming and rejecting explicitly: **`θ_act = θ/λ_T`** (the clock field in
units of the thermal wavelength `λ_T = 2πc/H_Λ`, GEO1). It is dimensionless, but `exp(κθ_act)` is not
shift-invariant, and the constant-gradient solutions QW15 proved exist make `θ_act` a linear function
of an arbitrary affine parameter — one free number per solution, i.e. no prediction.

### C2 — the de Sitter / Deser–Levin thermal time (the best candidate, and it fails)

This is the only candidate that is simultaneously (i) an equation, (ii) dimensionless, (iii) built
entirely from the record's own ingredients, and (iv) **free of free parameters**. TTH1 guard G3 is the
record's own exact statement of it:

    T(r) = ħH/(2πk_B √(1−H²r²)) = √(a² + c²H²) ħ/(2π c k_B)        [Deser–Levin]

so the natural per-observer clock variable is

    θ_loc = ln(T_loc/T_dS) = ½ ln(1 + a²/(cH_Λ)²),      a = the observer's observed acceleration.

With `cH_Λ = 5.418515e-10 m s⁻² = Z a0` and SPARC's `g_obs = R y a0` (5.9e-13 … 2.0e-10 m s⁻²,
`a/cH = 0.00 … 0.37`):

| statistic | value |
|---|---|
| θ_loc sd | **0.0058** (ln), range 0.066 |
| predicted `Δlog10 a0` sd at κ = 1/2 | **0.0013 dex** (range 0.014) |
| observed sd | **0.339 dex** |
| coupling fitted as `la = c·θ_loc` | `c = +12.19 ± 4.64` (z 2.6); the postulate demands `κ/ln10 = 0.2171` → **56×** |
| between-galaxy sd of the prediction (galaxy means) | **0.0013 dex** |
| predicted within-galaxy radial slope `dla/dlog R` | **−0.0302 ± 0.0050** |
| measured radial slope (R3/R4) | **+0.233 ± 0.058** → **4.5σ, opposite sign** |
| predicted within-galaxy sd | 0.0149 dex against 0.320 dex observed |

**Caveat, stated once and not used as an excuse.** The construction identifies the local acceleration
scale `g_obs = V²/R` with the proper acceleration of a static observer. A star on a circular orbit is
in free fall and its own proper acceleration is zero, so that identification is a *choice* — the same
kind of choice TVP-T itself makes at the de Sitter origin. It is recorded here because it is the only
record-native construction with no free parameter, and because the choice is the framework's, not this
lane's. **Even granting it, it fails.**

The failure is not amplitude alone. A thermal-time θ *tracks the local acceleration*, so it is a local
variable: it has the **right sign between galaxies** (high `g` ⇒ high SBeff ⇒ high a0_eff, r = +0.21)
and the **wrong sign within** one (a0_eff should fall outward; R3/R4 measure it rising). That is
exactly the local/global tension CL3 and R5 established, and it cannot be tuned away because the
amplitude is already 56–260× too small.

Two further closures of the same family are already in the record:

- **the self-consistent version is DSU1**, and it produces no per-galaxy degree of freedom at all:
  `T(A) = √(A²+H²)/(2π)` inverted with `g_N = 2πΔT` gives `A² = g_N² + 2Hg_N`, i.e. the a0-line with
  `a0 = 2cH = 11.5776 × cH/Z` — verdict `UNRUH-DS-A0-2cH-NOT-FRAMEWORK`;
- **the Tolman version** (`T ∝ 1/√(1+2Φ/c²)`) gives `Δln a0 = (V/c)² = 1.1e-7` at 150 km/s,
  `4.3e-7` at 300 km/s — CL4 channel 1, "WALL (10⁶ short)".

### C3 — any function of the local acceleration ratio

If `θ = f(y)` then `a0_eff/a0` is a curve in `y`, and the data say no:

- `la` on `log y` alone: slope `+0.0813 ± 0.0687` (z 1.2), **r² = 0.009**, residual **0.3378 dex** of a
  total 0.3393 (CL2's independent fit: `+0.0728 ± 0.0649`, 0.318 dex residual on its mask);
- adding `log y` to `log SBeff` does not help: `−0.0738 ± 0.0780` (z −0.95) beside
  `SBeff +0.1519 ± 0.0409` (z 3.7).

So **no function of the local ratio can carry more than 1 % of the anomaly**, whatever the function.
This is stronger than a model-by-model exclusion, and it closes the whole class `θ = f(g_obs/g_bar)`,
`θ = ln ν`, `θ = f(y)` at once.

### C4 — the formation/SFR clock (`s_q`, D9)

Equation as an identification: `θ = z(s_q)`, `s_q` the group's quiescent fraction, standardized within
the group sample. Free parameters: the two standardisation numbers, plus the cross-sample bridge.

- **Group side: yes, and it is a null test.** `4β ln10 = 0.49984 ± 0.03417` = κ at 0.005σ. CL4 §4.2
  shows why that is not evidence: `a0 ∝ ρ^{1/2}` is the only dimensionally allowed law, so *any*
  theory in which a0 tracks a density passes this by construction — "including MOND with a constant
  a0 and a varying baryon fraction".
- **Galaxy side: no.** SPARC and the DESI groups share no objects (CL4 §4.4), and there is no `s_q`
  for a field galaxy. The substitution requires the 1.74-dex/factor-55 bridge.
- **P3 measured what is measurable of the bridge**: `D4000_n +0.044 ± 0.044 dex/SD` (4.0σ below 0.217),
  `Hα −0.049`, `sSFR −0.059`, `[3.6]−[4.5] +0.007 ± 0.033`; and on the 95 galaxies where SBeff is at
  full strength (`+0.148 ± 0.043`), the colour is orthogonal (r = −0.03) and SBeff keeps its whole
  slope.

So D9 is not "a clock we cannot yet read": it is a clock whose only readable dial has been read and
is null.

### C5 — form B's formation-set normalisation

This is the construction the task names, and the record's own verdict on it is unambiguous. From
`QW5_FORMATION_NORM/REPORT.md` §2, verbatim:

> "**So the formation-set normalisation IS, precisely: the normalisation of the cold component by the
> charge its comoving region brought, transported conservatively and required to equal the law's own
> halo inside R_3.** It is a statement about a conserved current and a moving boundary — not a
> generation mechanism, and not an equation for the total charge."

with the word **FREE (proof)** for the amount: "the delivered charge per unit comoving volume equals
the brought one EXACTLY … the stationary split family admits every amplitude tried … 5.41 stays
FITTED." And FRM1 supplies the only algebraic content: `X_f = M_C,f/M_b,f = X_L(g_b,f; a0)`,
`X_L(g) = (√(1+4a0/g)−1)/2`, with **`g_b,f` free** — "no record equation fixes `g_b,f`"; the cluster
requirement `g_b,f/g_bar = 0.098` is "unfalsifiable here".

The only way to build a θ out of it is `θ_X = ln[X_f/X_L(g_bar)]` ⇒ `a0_eff/a0 = (X_f/X_L)^{1/2}`.
Three readings, all computed (§S3):

| reading | free parameters | result |
|---|---|---|
| `X_f = const` | one additive constant | residual **0.3479 dex** against a total 0.3393 (r² **−0.05**): worse than a constant. Predicted `dla/dlog y = +0.292` against measured `+0.0813 ± 0.0687` → **3.1σ** |
| `X_f` free per galaxy | one number **per galaxy** | reproduces `la` exactly; predicts nothing |
| `X_f = X_0(SBeff/S_0)^p` | two constants | residual 0.3233 dex, r² 0.092; the SBeff slope is *fitted*, `p = 0.302` |

And the decisive structural point: **a transport statement cannot supply a per-galaxy spread.** The
normalisation is conserved, selects no amount, and therefore has no galaxy-to-galaxy variance to give.

### C6 — the record's law kernels

The law's second-argument slot is real: CLOSURE_PLAN B2 names it, "ONE `mu(u, s)` with `s`
**environment-carried** (local density / gas fraction / local field, not a global scale), zero new
free constants beyond the fitted set and the 8 premises, Newton-safe
`A(X)^2 F_B(Y/(a0^2 A(X)^2))` form", and MI repeats it as the "B2 kernel fork". A θ that rescales a0
is *exactly* a second argument: `a0 → a0 e^{κθ}` ⇔ `u → u e^{-κθ}` inside `μ`. So the *form* of the
equation D3 needs is on the record.

What is not on the record is the content:

- the record's kernel is **K-AQUAL**, `μ = x/(1+x)`, `ν = (1+√(1+4/y))/2`, "re-derived from five
  record statements with residual 0" (QW8_KERNEL_ATTR) — a **one-argument** kernel. The second
  argument is not in it;
- `μ(u,s)` is one arbitrary function of two variables. With `s` free per galaxy it is a one-parameter
  fit per object; QW29 fixed the *group-side* one-parameter form (`4βln10`), not the galaxy side;
- D8 records that the record's kernel is local and "cannot move" onto a nonlocal form.

So C6 gives the grammar and no sentence: it is the right place for a θ to enter, and the record has
nothing to put there.

### C7 — the potential (`a0 ∝ √Φ`), D8's last live regime

`a0 ∝ √Φ` is the only surviving single-square-root regime (U18b §D8: slope 0.25, 3.4σ from the raw
0.1312, 0.35σ from the fixed-mass 0.2302). Written as a θ it is `θ_pot = ln(Φ/Φ_ref)`,
`a0_eff/a0 = (Φ/Φ_ref)^{1/2}`, with one arbitrary dimensionful constant (CL4 §5.3: "`Φ_ref/c² ~ 5e-7`,
an arbitrary number"). It has a **normalisation-free prediction**: since `Φ(r) = V_c(r)²` for a
spherical system and a0_eff is measured at the outer points, `log10(a0_eff/a0)` must have slope
**1.00** on `log10 V_flat`. Measured: **0.3706 ± 0.1080** (n 123, z 3.4) → **5.8σ**.

The exact two-variable version is sharper. With `Φ = GM/R` and `SBeff ~ M/(2πR²)`,

    log10(a0_eff/a0) = ¼ log10 SBeff + ¼ log10 Mb + const      (equal coefficients, 0.25 and 0.25)

against the record's joint fit `(+0.2302 ± 0.0571, −0.0993 ± 0.0459)`: the SBeff coefficient agrees
(0.35σ) and the **mass coefficient is 7.6σ away with the opposite sign**. So the potential-level
kernel survives only in the one projection that ignores mass. Caveat: SBeff is stellar and `Mb`
baryonic, so the gas fraction tilts the identity by ~0.02 in the coefficients at `fg ~ 0.3`, not 0.35.

### C8 — the fossil (`H(z_form)`), for completeness

CL4 channel 11: `a0 ∝ H(z_form)`, `+0.045` dex at z 0.2 to `+0.660` at z 3, **up only**; the data go
0.191 dex below a0 at 3.2σ. It fails on sign before amplitude, and it also requires a0 to be frozen
at formation while the completion's a0 *is* today's `½c√(Gρ_Λ)`.

---

## 3 · Does the 46 % efficiency fix κ or θ? No.

The efficiency is defined, in CL4 §4.4, as the ratio of two measured effects per SD of their proxies:

    efficiency ≡ (dla/dlog10 SBeff · sd(log10 SBeff)) / (0.5/ln10)
               = (0.1312 × 0.7642) / 0.2171 = 0.1003/0.2171 = 0.462

Three reasons it can fix nothing:

1. **κ cancels.** The numerator is `κ(dθ/dlog10 S)·sd(log10 S)/ln10` and the denominator is
   `κ·1/ln10`; the ratio is a statement about *the proxies*, not about the theory.
2. **The record's own scans move it past every value it could select.** Using the same 153 galaxies
   (slopes from R5, `sd(log SBeff) = 0.764`):

   | estimator | slope (dex/dex) | dex/SD | efficiency |
   |---|---|---|---|
   | full sample, outer point | 0.1312 | 0.100 | **0.46** |
   | per-galaxy median (R5) | 0.0820 | 0.063 | 0.29 |
   | with T in the model (R5) | 0.009 | 0.007 | 0.03 |
   | `Υ_d 0.3, Υ_b 0.5` (R5) | 0.223 | 0.170 | 0.79 |
   | `Υ_d 0.7, Υ_b 1.0` (R5) | −0.019 | −0.015 | **−0.07** |
   | stars × 0.5 (R5) | 0.282 | 0.215 | 0.99 |
   | stars × 1.5 (R5) | −0.024 | −0.018 | −0.08 |

   A quantity that runs from 0.99 to −0.08 across the record's own normalisation scan cannot be a
   fixed function of κ. (And P3's proxies put it near 0.20.)
3. **The number it must equal is not free either.** `0.2171 = 0.5/ln10` is one SD of `s_q` written as
   dex of `a0_eff` (`κ·1 = 0.5` in ln), i.e. it is *definition B* of §1.3, not a measurement.

**Near-coincidence recorded and rejected.** `efficiency = 0.4619` and `κ_PT = √(8π/3)/(2π) = 0.460659`
agree to **0.27 %** (and `2 × efficiency = 0.9238` vs `κ_PT/κ = 0.921318` to the same 0.27 %). The
record's discipline on such numbers is CL4 §8's. Applied here: the first is a measured proxy ratio
with a factor-of-13 systematic range and a sign flip; the second is a 3D-Gaussian moment ratio, Lean-
certified (CL5). No route connects them. **A coincidence of digit strings; do not use it.**

---

## 4 · If no construction exists: what a minimal new postulate must state

D3 cannot be closed by adding a symbol; it can only be closed by a declared postulate of a specific
shape. Nine clauses, each of which the record's own numbers make non-optional. A postulate that omits
any of them is either unfalsifiable or already excluded.

1. **Carrier and dimension.** What θ *is*: a per-galaxy number, a functional of the assembly history,
   or a field with a kinetic term. State its dimension and its normalisation convention. (The record
   currently has three different θ's, §1.4.)
2. **Symmetry.** What happens under θ → θ + k. If the carrier is the record's clock field, the shift
   symmetry is exact (QW15, Lean) and `e^{κθ}` is not admissible — the postulate must either break it
   explicitly and say how, or exhibit a shift-invariant combination that is non-zero off `Q = 1`.
3. **The equation.** A kinetic term plus source plus boundary condition; or a first-order ODE in
   assembly time/redshift; or a constraint. **One equation.** "One free number per galaxy" (C5, reading b) is
   not an equation and has no predictive content.
4. **Locality class.** Either constant within a galaxy to `|dla/dlnΣ| ≲ 0.02` (CL3 pooled
   `−0.0070 ± 0.0062`; but see D1b, R4's per-galaxy mean `−0.101 ± 0.030`), or with the measured
   radial profile `sR = +0.233 ± 0.058` per dex R (R3/R4). Those two are not the same claim; the
   postulate must say which it makes. A local functional of the local state must satisfy all three of
   CL3, R4 and R3 simultaneously — which is what killed C2 and C3.
5. **Sign and distribution.** Signed: **52.9 %** of the 153 canonical rows sit below a0 (66.0 % on
   alt); median `θ = −0.080` canonical (`ρ_eff/ρ_L = 0.92`) / `−0.459` alt (`0.63`); sd of the
   required θ is **1.563** if it carries the whole 0.339-dex scatter, **0.462** if it carries only the
   SBeff-correlated 0.100 dex (5–95 % span 4.69 in θ, a factor 109 in `ρ_eff`).
6. **Normalisation.** One number. Either θ's rms, or the conversion to a measured proxy. If the
   conversion is to `s_q`, the postulate must state the 1.74-dex (factor-55) bridge and where it is to
   be measured — the record's only attempt (P3) is null at 4σ.
7. **What it must not be.** Not `T_dS` (a constant of the spacetime: DSU1's `2cH`, Tolman 10⁻⁷); not
   the local density (CL3; and the `a0² = Gρc²/4` leverage is +3.0 dex); not the local acceleration
   (C2: 56× and the wrong within-galaxy sign); not the potential (C7: 5.8σ and 7.6σ); not the action's
   clock (C1: stealth); not the fossil `H(z_f)` (C8: up only, floor violated at 3.2σ). Each of these
   is a *number* in the record, and the postulate must contradict or absorb each one.
8. **Degeneracy clause.** What it predicts for morphology (corr(log SBeff, T) = **−0.852**; with T in
   the model SBeff falls to `+0.009 ± 0.074` per R5) and for the stellar normalisation (slope `+0.223`
   at `Υ_d 0.3, Υ_b 0.5` → `−0.019` at `Υ_d 0.7, Υ_b 1.0`). A θ that is silent on both is not
   falsifiable against the two strongest demotions the anomaly has.
9. **Group side and a falsifier.** The same θ must give `4β ln10 = 0.49984 ± 0.03417` (or the
   postulate must declare two θ's, and then it is two postulates). And it must name one datum with a
   number: **the cheapest is P3's** — global (integrated, not 3″-fibre) `D4000_n` or full-spectral-fit
   SSFR for the ~107 SPARC galaxies without one; **prediction 0.217 dex per SD**. The sharpest is D7:
   a ≥3σ replication of the UMa reversal, which decides whether θ is a property of the galaxy (signed
   clock) or of its environment (S1).

**What it must *not* be, stated as the record's own bottom line.** `QW5_FORMATION_NORM`'s fixed
paragraph applies verbatim to any θ built on the charge: "They do not say the fitted profiles are
formed, do not derive 5.41, kappa or L\*". And CL4's own ledger line stands: "**CONDITIONAL**".

---

## 5 · What is left, ranked

1. **No θ, and the anomaly is an estimator/systematic** (D5's M/L trend, the T degeneracy, the
   `Υ_d/Υ_b` normalisation). This is the only reading with measured support: the slope moves below
   CL4's 0.10 line under the empirical M/L calibration (`+0.081 ± 0.053`) and under `Υ_d 0.7/Υ_b 1.0`
   (`−0.019`). D3 in this reading is not a door but a mis-specified question.
2. **θ = z(s_q) with a declared bridge** (C4/D9). Formally complete, one number short (1.74 dex), and
   the one number is the one P3 measured to be null. Survives only as a postulate with no lever, which
   is what the ledger already says.
3. **θ from form B's charge normalisation** (C5). Needs a formation dynamics that reaches a held state
   (QW5's open item 1: no run in 7/7, no continuation, no merge reaches an outer-shell turnaround), and
   even then the normalisation is conserved and selects no amount.
4. **θ from the thermal clock** (C2). The cleanest equation in the record, and the most decisively
   excluded: 260× between galaxies, wrong sign within, and DSU1's self-consistent version has no
   per-galaxy freedom at all.
5. **A new sector** (CL4 S1's screened local vacuum, `ρ_eff = ρ_Λ + ερ_local`, `ε ~ 2e-6`). No equation
   for ε; two-sided by construction, therefore able to fit, therefore needing its own falsifier before
   it can be called a postulate rather than a parameterisation.

---

## 6 · Discrepancies and hazards recorded while reading (no gate word moves)

| # | item | bearing |
|---|---|---|
| H1 | three objects share the symbol θ (action clock / `ln(ρ_loc/ρ_Λ)` / `z(s_q)`) | D3's text is ambiguous wherever it says "θ" |
| H2 | CL4 §4.4's "`dθ/dln SBeff = 0.1312/0.5 = 0.2624 ≈ 1/4`" is per **dex**, not per ln; per ln it is 0.114 | cosmetic; the final `θ = ¼ ln(SBeff/S_0)` form is the self-consistent one (0.125 dex/dex) |
| H3 | CL4's "the whole SPARC range is only 1.9 dex" does not reproduce: full 2.70, 5–95 % 2.32, 10–90 % 2.05, IQR 1.34 dex | conclusion (under 1.6 SD of `s_q`) unaffected |
| H4 | 46 % efficiency vs `κ_PT = 0.460659` agree to 0.27 % | recorded and rejected (§3); pre-empts a numerological "mechanism" |
| H5 | CL2's `log y` alone gives `+0.0728 ± 0.0649`, 0.318 dex residual; this lane's mask gives `+0.0813 ± 0.0687`, 0.338 dex | same conclusion (r² ≈ 0.01); the difference is the mask, not the physics |
| H6 | the "0.271 dex" of D2/CL4 is the **quartile geometric span** (0.644 → 1.203); the **scatter** is 0.338–0.339 dex | both are far above the 0.098-dex window (2.8× and 3.5×); a reader may conflate them |
| H7 | the record's "46 %-efficient proxy" is quoted without its estimator; on the record's own per-galaxy-median estimator it is 29 %, and with T in the model 3 % | the number should always carry its estimator (R5) |

---

## 7 · Files

| file | what |
|---|---|
| `d3_theta.py` | the whole computation, sections S0–S8 (anchors; y-only; thermal clock; `X_f`; `s_q` arithmetic; efficiency; the θ budget; morphology; potential) |
| `d3_theta.out` | its full text output (269 lines, exit 0) |
| `D3_theta_memo.md` | this memo |

Reproduce: `python3 d3_theta.py`. Inputs are on disk and read-only: the pinned rows
`qwen_4_push/AGENTS_2026_12_12/QW11_MONKEY_REPIN/pinned/data_v3.json`, the SPARC master table
`SPARC_Lelli2016c.mrt` and the 175 `rotmod` files under
`closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc/`. No network, no fabricated
number; every quoted record value carries its tag.

**S0 reproduces the record exactly**, which is the licence for everything after it: median
`a0_eff/a0 = 0.9607` (SB4: 0.961), scatter **0.3393** dex (0.338), `SBeff +0.1312 ± 0.0345` (z 3.80),
`T −0.0318 ± 0.0093`, `fg −0.2385 ± 0.1005`, joint `SBeff +0.1077 ± 0.0661 / T −0.0074 ± 0.0176`,
joint `SBeff +0.2302 ± 0.0571 / lMb −0.0993 ± 0.0459`, quartiles **0.644 / 1.030 / 1.061 / 1.203**,
81/153 below a0; alt quartiles 0.533 / 0.852 / 0.878 / 0.996, 101/153 below.

---

## 8 · Fixed paragraph

These are statements about the record as it stands on 2026-12-19, computed on the record's own pinned
SPARC rows and rotmod files under the form-B inversion, and about equations and Lean theorems already
committed in named lanes. They say that the θ D3 needs has no equation in the record; that the record's own θ is
the action's clock field, which is shift-symmetric, has no period functional and is stealth at the
record's own clock normalisation, so that `e^{κθ}` is not a function of it; that CL4's θ is instead
`ln(ρ_loc/ρ_Λ)` with `ρ_loc` unmodelled and "no equation for ε" in the record; that the only
zero-free-parameter, record-native candidate — the de Sitter/Deser–Levin thermal clock — predicts
0.0013 dex between galaxies against 0.339 observed and the wrong within-galaxy sign at 4.5σ; that no
function of the local acceleration ratio can carry more than 1 % of the anomaly; that form B's
formation-set normalisation is a transport statement which selects no amount and whose only algebraic
θ fails at 3.1σ or degenerates to one free number per galaxy; that the potential-level kernel, the
record's last live regime, fails its own normalisation-free two-variable prediction at 5.8σ and 7.6σ;
and that the 46 % efficiency is a proxy ratio in which κ cancels, which the record's own scans move
from 0.99 to −0.08. They do not say the anomaly is unreal, do not derive θ, do not close D3, adopt
nothing, and move no gate word. `κ = 1/2`, `5.41` and `L*` stay FITTED; footings are never pooled.

*d3theta, 2026-12-19. Information only.*
