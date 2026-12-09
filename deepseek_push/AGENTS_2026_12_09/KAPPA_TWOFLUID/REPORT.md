# KAPPA_TWOFLUID — a two-fluid cold sector does not derive κ = 1/2

**Lane:** `deepseek_push/AGENTS_2026_12_09/KAPPA_TWOFLUID/`. **Date:** 2026-12-09.
**Question:** the capstone (`opus_48_extended_research/kappa_audit_2026/CAPSTONE_kappa_nogo.md`)
closes the channel-count derivation for one pressureless dust (engaged-response rank 1 → κ = 1).
A cold sector made of two gravitating fluids, or of two components of one complex field, is a
distinct crack because the second fluid carries its own stress. Does it give κ = 1/2 without a
chosen constant?

**Word: FAILS.** The two-fluid route does not derive κ = 1/2. In its only consistent cold
form it delivers **κ = 1 − O(v²/c²)**, i.e. the capstone's count-1 value, excluded by the
measured slope at ≈333σ. Reaching κ = 1/2 requires an O(1) anisotropic stress (ε = 1/2), which
is not cold dust (w = 1/6, rule 3); a radial two-stream has no static spherical equilibrium
with positive density; and the O(1) stress produces an O(1) metric slip — 7,692× outside the
framework's own lensing=dynamics bound and Δχ² ≈ 3.6×10³ outside the KiDS lensing-RAR rail.
GW170817 and α₁ are **not** the killers. κ = 1/2 and 5.41 remain **FITTED**. Nothing here is
adopted; no gate word changes.

Footings: every number below is a ratio (ε, v/c, κ, σ); the analysis is footing-independent.
The a0 values (canonical 9.3603e-11, alt 1.1312e-10 m s⁻²) enter only through cited record
numbers and are never pooled.

---

## 0. The chain being tested, and the crack

The framework's chain (PD01 A1–A4, PD08 A1–B1, PD10 A1):

```
mu(Y) = 1 − (1 − p)^n ,  p(Y) = cp Y + O(Y²) ,  Y = |grad Phi| / s ,  s = c sqrt(G rho_DE)
=>  mu'(0) = n cp  =>  spherical deep-MOND matching  =>  kappa = a0/s = 1/(n cp).
```

`n` is the number of **equal, independent, engaged** static channels; `cp = 1` is measured
(SPARC deep slope n = 2.000 on both density conventions → cp = 1.0000 ± 0.0029; PD10 B1).
The capstone's result: for a single pressureless dust the traceless stress vanishes, Φ = Ψ,
the second metric channel is unsourced, the engaged-response rank is 1, n = 1, κ = 1.

The crack: two gravitating fluids (or two components of one complex field) can carry an
anisotropic stress Π_s ≠ 0, which **does** source the second channel. The questions are
(1) does that make the rank 2; (2) is the charge still one conserved current with the 5.41
share; (3) what κ results, and does the slip break γ = 1 / the lensing-RAR?

The actions tested (stated explicitly, as the task requires):

```
S = S_EH[g] + S_clock[g, chi, P]                                   (form B, rules 1-3)
  + sum_i S_i ,   S_i = -INT d^4x sqrt(-g) rho_i sqrt(-g_{mu nu} u_i^mu u_i^nu)   (two fluids)
or
  + S_chi ,       S_chi = -INT d^4x sqrt(-g) [ g^{mu nu} d_mu chi* d_nu chi + V(|chi|^2) ]
                                                                     (one complex field)
```

**Scope.** This lane tests the two-fluid / two-component **source**. Form B rule 1's own
polarization (a polarization on the clock's slices) is a separate crack, assigned to the
`KAPPA_SLIP` lane; if it carries an O(1) anisotropic stress it meets the same lensing=dynamics
pincer derived in §5, and if it carries a v²/c² stress it meets the same coefficient bound
derived in §4. The polarization does not create a second conserved charge, so rule 2 is not the
issue there; the issue is the slip.

---

## 1. The stress algebra (scripts `tf_stress.py`, Part A/B)

### 1.1 Two dust streams

For two pressureless fluids with densities ρ₁, ρ₂ and 4-velocities u₁, u₂, in the energy frame
(ρ₁v₁ + ρ₂v₂ = 0), with relative velocity w = v₁ − v₂ and reduced density μ = ρ₁ρ₂/(ρ₁+ρ₂):

```
T^ij = rho1 v1^i v1^j + rho2 v2^i v2^j = mu w^i w^j ,      (exact; checked symbolically)
p    = T^i_i/3 = mu w^2/3 ,
pi^i_j = mu (w^i w_j - delta^i_j w^2/3) ,   Pi_s := pi^r_r - pi^th_th = mu w^2 ,
w_eos = p/(rho c^2) = (1/3) eps ,          eps := Pi_s/(rho c^2) .
```

**Bound.** In the energy frame with |v_i| ≤ v_max, u^T T u = Σρ_i(v_i·u)² ≤ ρ v_max² for every
unit u; equality at two equal counter-streams (±v_max), where w = 2v_max, μ = ρ/4 and
T = μw² = ρv_max². Hence

```
eps = (mu/rho)(w/c)^2 <= (v_max/c)^2 .                                    (1)
```

A random search over 20,000 two-to-four-stream configurations returns max
eigenvalue/(ρv_max²) = 0.99992 — the bound is attained, not exceeded (`tf_stress.py` Part A).

**The two-stream total is not pressureless:** p = Π_s/3, so w_eos = ε/3 ≠ 0. "Cold dust"
survives only at O(ε). This is the first structural cost of the rank-2 configuration.

### 1.2 One complex field

For χ = f(r) e^{−iμt} (the only branch carrying charge), with the action above:

```
rho  = mu^2 |f|^2 + |f'|^2 + V                                   (T_tt)
p    = mu^2 |f|^2 - |f'|^2/3 - V
Pi_s = 2 |f'|^2
w = 0  <=>  V = mu^2 |f|^2 - |f'|^2/3                            (positive when mu^2 f^2 > f'^2/3)
then  rho = 2 mu^2 |f|^2 + (2/3)|f'|^2 ,  Pi_s/rho = 3|f'|^2/(3 mu^2|f|^2 + |f'|^2) .
```

Π_s/ρ is a **function of the single amplitude** f (of the local gradient fraction) — not a free
function. For a real static scalar with w = 0: V = −f′²/6 < 0 and **Π_s/ρ = 3 exactly** (a fixed
number). `tf_stress.py` verifies both symbolically.

---

## 2. Question (1): is the source-to-response rank 2? (script `tf_stress.py`, Part C)

The capstone's invariant is the rank of the map from the source's independent stress functions
to the two static metric potentials: Ψ from T_00, and Φ−Ψ from the traceless T^i_j.

**Two dust streams: rank 2, but only through the relative velocity.** The map
(ρ₁, ρ₂, w) → (ρ, Π_s = μw²) has Jacobian

```
d(rho, Pi_s)/d(rho1, rho2, wx) = [ 1, 1, 0 ;
                                   rho2^2 w^2/rho^2, rho1^2 w^2/rho^2, 2 rho1 rho2 wx/rho ]
```

The two rows are independent whenever w ≠ 0 and ρ₁, ρ₂ > 0: **rank 2**. As w → 0 the second row
vanishes and the rank drops to 1 — the capstone's single-dust limit is recovered exactly. A
numerical demonstration with the same ρ(r) and two different Π_s(r) gives a 32% difference
(`rank2_same_rho_diff_Pi_rel = 0.3167`), confirming that the pair is free.

**One complex field: rank 1.** A static spherical halo has one free amplitude f(r) (μ is a
constant of the solution; a spatial phase gradient θ′(r) is fixed by charge conservation,
(r²f²θ′)′ = 0). Both ρ and Π_s are functionals of f, so the realized (ρ, Π_s) pairs form a
1-dimensional set: **rank 1**.

**A static uncharged complex field** (two real amplitudes) does have rank 2 — but J⁰ = 0: it
carries no charge, so it cannot be the sector holding the 5.41 share. **Charge and rank 2 are
mutually exclusive for one complex field.**

> **Answer (1).** Two gravitating fluids: yes, rank 2 — but only with a relative velocity, and
> then Π_s ≤ ρv² (equation 1). Two components of one complex field: no, rank 1; the two real
> components are tied by the charge. The rank-2 source exists, and it is exactly where the
> capstone said a second source could live; the question is its magnitude.

---

## 3. Question (2): one conserved current, and the 5.41 share (script `tf_charge.py`)

Form B, rule 2: *the clock equation is a conserved current; the universe carries X = 5.41 units
of its charge per unit of baryons* (FITTED to the CMB). Rule 1: *the metric, one clock field
that picks a slicing, and a polarization on its slices; matter couples to the metric only.*

- **One complex field:** J^μ = i(χ*∂^μχ − χ∂^μχ*) — **one** conserved current. For χ = f e^{−iμt},
  J⁰ = 2μ|f|², J^i = 0. Rule 2 is satisfied. The total charge is one number; a split between two
  components is a **new parameter** (the ratio ρ₂/ρ₁), which no rule fixes. The 5.41 stays the total.
- **Static complex field:** ∂_tχ = 0 → J⁰ = 0. No charge. The 5.41 share forces the rotating
  phase, i.e. a time-dependent field with a static stress.
- **Two independent fluids:** each has its own continuity equation → **two conserved currents**.
  Rule 2 says one. Unless one fluid is neutral, rule 2 fails; a neutral second fluid is a new
  gravitating species, which PD05 (`deepseek_push/PD05_ontology_lock.py`) excludes ("the dark
  mass is the scalar's stress-energy; there is no particle").
- **Two streams of one charge:** the total current J = J₁+J₂ is one conserved current, so rule 2
  is formally satisfied. But rule 1 gives the clock **one** 4-velocity (its gradient): two
  independent streams are not a configuration of one clock field. They need either a second field
  (two charges / a neutral species) or a multi-stream dark sector outside form B.
- **The 5.41 budget:** R6CONV (`deepseek_push/AGENTS_2026_12_09/R6CONV/r6conv_budget.py`) shows
  any charge-**creating** member inside R₃ exceeds the entire primordial allowance 5.41 for every
  mass in its grid. So a second component must live **inside** the share, not add to it.

> **Answer (2).** The complex-field route keeps rule 2 (one Noether current, total 5.41 per
> baryon) — but the charge forces rank 1. The two-fluid route reaches rank 2 only by giving up
> either rule 1 (one clock flow) or rule 2 (one conserved charge), and any split or second
> species is a new parameter that changes the CMB fit that produced 5.41.

---

## 4. Question (3): the resulting κ (scripts `tf_channel.py`, `tf_stress.py` Part D)

### 4.1 The channel algebra

The second channel's per-channel engagement is `p_B = cp_B · |grad(Φ−Ψ)|/s`. The exact static
Fourier mode (below) gives Φ−Ψ = 2εΦ, so the drive is 2εY. The OR composition is then

```
mu(Y) = 1 − (1 − p_A)(1 − p_B) = 1 − (1 − cp_A Y)(1 − 2 eps cp_B Y)
mu'(0) = cp_A + 2 eps cp_B
kappa = a0/s = 1/(cp_A + 2 eps cp_B).
```

The framework's own best case is `cp_A = cp_B = 1` (the one-scale fraction identity of PD08
step 3, applied to both channels of the same carrier). Then

```
kappa(eps) = 1/(1 + 2 eps) .                                              (2)
```

Control (reproduced in `tf_channel.py`): two equal unit channels (ε = 1) give μ′(0) = 2 and
κ = 1/2 — the framework's result; one channel (ε = 0) gives μ′(0) = 1 and κ = 1 — the
capstone's dust value.

**κ = 1/2 ⇔ ε = 1/2.** The two-fluid route can reach 1/2 only by making the anisotropic stress
half the density — an O(1) stress.

### 4.2 What the cold sector actually gives

With ε ≤ (v/c)² (equation 1):

| system | v [km/s] | ε_max | w_eos | κ = 1/(1+2ε) |
|---|---|---|---|---|
| wide binary | 1 | 1.1e-11 | 3.7e-12 | 0.99999999998 |
| dwarf galaxy | 30 | 1.0e-8 | 3.3e-9 | 0.99999998 |
| SPARC galaxy | 150 | 2.5e-7 | 8.3e-8 | 0.99999950 |
| massive galaxy | 300 | 1.0e-6 | 3.3e-7 | 0.99999800 |
| galaxy cluster | 1000 | 1.1e-5 | 3.7e-6 | 0.99997775 |
| v = 0.7c (reference) | 209,855 | 0.49 | 0.163 | 0.50505 |

The two-fluid route therefore delivers **κ = 1 − O(1e-5)**, i.e. the capstone's count-1 value.
Against the measured κ = 0.5000 ± 0.0015 (PD10 B2, from the SPARC deep slope; the brief's 0.17%
reading would make it sharper) this is a **333σ** separation. The zero points say the same in
their own language: κ = 1 is 7.0σ from the BTFR zero point (0.465 ± 0.076) and 10.4σ from the
distance-free one (0.551 ± 0.043) — PD01 C1, reproduced in `tf_channel.py` Part C.

### 4.3 The two ways to write the failure

- **Coefficient reading (the framework's own chain).** Both channels are measured in the same
  vacuum units s (PD08 step 3). The second drive is 2εY ≤ 2(v/c)²Y, not Y. So μ′(0) = 1 + 2ε and
  κ = 1/(1+2ε): no free parameter, and no 1/2.
- **Rank reading (the capstone's vocabulary).** If one simply sets κ = 1/rank = 1/2 because the
  rank is 2, the second channel must be engaged at O(1) — again ε = 1/2. Otherwise the channel
  is present but does not contribute at the order the count needs.

Both readings meet at ε = 1/2. A third reading — give channel B its own normalization cp_B — makes
κ = 1/(1 + 2ε cp_B), and κ = 1/2 requires cp_B = 1/(2ε) = 2.0×10⁶ (v = 150 km/s), 5.0×10⁵
(v = 300 km/s), 4.5×10⁴ (clusters). That coefficient is not fixed by any action: it is exactly
the k01 zero-mode freedom (no action fixes a per-channel linear coefficient) purchased by hand.
**The route never gives κ = 1/2 without a chosen constant.**

---

## 5. The slip, γ = 1 and the lensing constraints (script `tf_lensing.py`)

### 5.1 The exact linearized equations

From the exact static spherical Einstein tensor for ds² = −(1+2Φ)dt² + (1−2Ψ)δ_ij dx^i dx^j
(verified symbolically; the same exact formula returns G^μ_ν = 0 identically for the
Schwarzschild exterior in isotropic coordinates). Units c = 1 in this block; every number below
is a ratio, so the units cancel:

```
G^t_t + 2 lap(Psi) = 0 ,   G^k_k - 2 lap(Phi-Psi) = 0 ,   G^r_r - G^th_th - (f'/r - f'') = 0
```

With T^t_t = −ρ, T^i_j = pδ^i_j + π^i_j, π^r_r − π^th_th = Π_s:

```
(00)        lap(Psi)    = 4 pi G rho
(trace)     lap(f)      = 12 pi G p        [3p is the spatial trace]
(traceless) f'/r - f''  = 8 pi G Pi_s      [pi is traceless; p does not enter]
```

For a perfect fluid (Π_s = 0) the traceless line gives f = 0: Φ = Ψ, γ = 1. **The slip is
sourced only by the anisotropic stress.** Because both fluids couple to the metric only (rule 1),
there is no bare/effective split: the slip the second channel sources is the slip matter and
light see — so γ = 1 can be preserved only by keeping the slip small, which is the same thing as
keeping the second channel's engagement small. The static Fourier mode (k along z) gives the
exact O(1) factors:

```
k^2 Psi = 4 pi G rho ;   k^2 (Phi-Psi) = 8 pi G Pi_s ;   k^2 (Phi-Psi) = -12 pi G p
=> STATIC CONSISTENCY:  p = -(2/3) Pi_s .
```

**A positive *radial* anisotropic stress cannot be a static source.** A radial two-stream has
p = +Π_s/3; the consistency line demands p = −(2/3)Π_s. Equivalently, the anisotropic TOV
equation p′ + (2/3)Π_s′ + 2Π_s/r = −ρΦ′ with p = Π_s/3 gives (r²Π_s)′ = −r²ρΦ′ < 0, i.e.
**Π_s < 0** (a radial tension), hence p < 0 and w < 0. A positive radial two-stream has **no
static spherical equilibrium at all** — the relative flow decays, or the sector is a tension
(not dust). A *tangential* counter-rotation is different: it is static (centrifugal support),
but its stress is toroidal and still O(v²/c²)ρ, so its slip is still bounded by ε ≤ (v/c)².
Either way the rank-2 configuration is either not static or not cold dust at O(1) stress.

### 5.2 The size of the slip, and the one-parameter trade-off

```
(Phi-Psi)/Phi = 2 Pi_s/(rho c^2) = 2 eps        (the exact O(1) coefficient)
M_lens/M_dyn  = 1 ± eps                          (the sign follows the sign of Pi_s)
```

The **same ε** that sets the channel coefficient (equation 2) sets the lensing shift. There is no
regime where the second channel counts and the slip is invisible: κ = 1/2 needs ε = 1/2, and
ε = 1/2 gives a 50% lensing mass shift.

### 5.3 The numbers

| constraint | line | ε = 1e-6 (cold) | ε = 1/2 (κ = 1/2) |
|---|---|---|---|
| framework's own lensing=dynamics (V3W W3, `closure_2026_11_07/PREDICTIONS_2026_11_07.md` §3) | \|M_lens/M_dyn − 1\| ≤ 1.1e-5 / 2.8e-5 / 6.5e-5 / 1.9e-4 at 30/100/310/2600 kpc (canonical; alt ×1.2) | 1e-6: within (65× inside the 310 kpc line) | 0.5: **7,692× outside** (6,410× alt) |
| D1, KiDS isolated lenses (MGMI1 KL0; `PREDICTIONS_2026_11_07.md` §3) | A = 1.128998 ± 0.206 (canonical) / 1.034652 ± 0.187 (alt); FAIL iff > 2σ from 1 | 0.63σ / 0.19σ: PASS | A = 1.5: 1.80σ canonical, 2.49σ alt; A = 0.5: 3.05σ / 2.86σ |
| KiDS-1000 lensing RAR rail (MGMI1 L3, `closure_2026_12_07/MGMI1_mixed_gravity_inertia/RESULT.md`) | Δχ² ≤ 4; 0.015 dex/point → +8.84 (canonical) | Δχ² ≈ 7e-9: PASS | 0.301 dex → Δχ² ≈ 3.6e3 (estimate): **excluded** |
| SPARC deep slope / κ (PD10 B2) | κ = 0.5000 ± 0.0015 | κ = 0.999999: **333σ** | κ = 0.5: lands, by construction |

The cold two-fluid is lensing-safe but predicts κ = 1 (excluded). The O(1) variant lands κ = 1/2
but is excluded by the framework's own γ = 1 prediction and by the KiDS rail (the frozen D1 line
fails on alt; on canonical a 50% excess is 1.80σ and sits below the line — the decisive lines are
the framework's own 6.5e-5 and the rail). This is the pincer.

**Committed precedent for the cold regime:** L68 (`fable_independent_2026/L68_DIPOLAR_DM.md`)
already computed a v²/c² anisotropic stress and found median |Φ−Ψ|/Φ = 4.0e-8, passing lensing at
M_dyn/M_lens = 1.00 vs the measured 1.02 (L68 E1a/E1b). That is exactly the cold two-fluid
regime: a small slip, γ = 1 to 1e-8, and no second-channel count.

### 5.4 GW170817 and α₁

- **GW170817:** the two-fluid sector couples to the metric only (rule 1) through its stress-energy.
  It adds no derivative coupling of the metric to a new field and no second null cone; the
  graviton sector is the Einstein-Hilbert metric, so c_T = c exactly. Predicted |c_GW/c − 1| = 0,
  against the committed bound −3×10⁻¹⁵ < (c_GW − c)/c < +7×10⁻¹⁶ (LVC+Fermi+INTEGRAL 2017,
  ApJL 848 L13, quoted in `data_assembly/DOOR11_LITERATURE_2026-09-29.md`): **PASS**. (An
  elastic/solid variant with an O(1) shear modulus would need a separate GW check — but that
  variant already dies at lensing.)
- **α₁:** the sector carries no vector condensate and no preferred-frame coupling in the
  gravitational action; it adds nothing to α₁. The framework's clock-sector α₁ is unchanged.
  Bound |α₁| < 1e-4 (`fable_independent_2026/L14_PARAMETER_SPACE.md`): **PASS** (no new term).

So GW170817 and α₁ are **not** the killers. The killers are the channel coefficient (κ stays 1)
and, for the O(1) variant, the lensing=dynamics row.

---

## 6. The verdict, stated exactly

**The two-fluid cold sector fails to derive κ = 1/2.** The exact constraint that fails is the
**per-channel coefficient identity** of the count-2 OR: both channels must enter with the same
unit coefficient cp = 1 in the vacuum's s-units (PD08 step 3), so the deep-MOND slope is the sum
of the two drives. A cold second channel enters with 2ε ≤ 2(v/c)², not with 1. Therefore

```
kappa = 1/(1 + 2 eps) ,   eps <= (v/c)^2   =>   kappa = 1 - O(1e-5) ,
```

and the measured κ = 0.5000 ± 0.0015 excludes it at ≈333σ (7.0σ / 10.4σ on the zero points).

**The escape is closed on both sides:**

- To make ε = 1/2 without a chosen constant, the second fluid must carry an O(1) anisotropic
  stress. But (i) the static consistency relation p = −(2/3)Π_s forces a tension, w < 0, not
  cold dust (rule 3); (ii) a positive two-stream has no static spherical equilibrium; (iii) the
  O(1) stress produces an O(1) slip, 7,692× outside the framework's own lensing=dynamics bound
  and Δχ² ≈ 3.6×10³ on the KiDS lensing-RAR rail.
- To keep ε ≪ 1 and tune the coefficient, cp_B = 1/(2ε) ≈ 10⁵–10⁶ is a **chosen constant** —
  exactly the k01 zero-mode freedom that no action fixes (PD10), which is the thing a derivation
  was supposed to remove.
- The only remaining way to source channel B at O(1) with a small stress is an anisotropic
  (disformal) coupling to the matter metric; the capstone's loophole-1 lemma
  (`K_AUDIT_loophole1_closure.py`) shows GW-safe ⟺ the matter metric is conformal to the graviton
  metric, and a conformal factor cannot cancel an anisotropic slip. That route is
  coupling-independent closed and GW170817-dead.

**Where the crack does open.** Two dust streams do give rank 2 (Section 2), so the capstone's
rank argument is sharpened: the obstruction is not that no second source exists, it is that the
only cold second source has ε ≤ (v/c)². The capstone's "rank 1 for static dust" is the ε → 0
limit of the two-fluid rank-2 result. The no-go is therefore stronger than "no second channel":
**a second channel exists, and its engagement is bounded by the same parameter that makes it
cold.**

**Consistency with the adopted action (SEF2).** In the framework's static-exact member the same
fitted κ appears as κ = 2u − u² with K0 = κ/(1−κ) (`closure_2026_12_08/SEF2_static_exact_floor_tangent/RESULT.md`).
κ = 1/2 requires the clock-sector u = 1 − 1/√2 = 0.292893 — a fitted input. A source-side
two-fluid sector can change the channel count; it cannot fix u. So even a successful rank-2
count would leave the action's half (u = 0.2929) a fitted input, and the two-fluid route would
still not be a derivation of the law's κ within the adopted action. `tf_channel.py` Part E
computes the value.

---

## 7. What is proven, what is assumed

**Proven (symbolic/numeric, scripts in this folder):**
- The two-stream stress algebra, T^ij = μw^iw^j, p = Π_s/3, w = ε/3, and the bound
  ε ≤ (v_max/c)² (attained by equal counter-streams).
- The rank statement: two streams → rank 2 (Jacobian, w ≠ 0); one complex field → rank 1
  (one amplitude); a static complex field has J⁰ = 0.
- The one-current structure of the complex field and the 5.41 accounting.
- The exact linearized static Einstein identities and the slip equations; the static-consistency
  line p = −(2/3)Π_s and the tension requirement Π_s < 0.
- κ = 1/(1+2ε) from the OR composition with the framework's own unit coefficient, and the
  exclusion numbers (333σ; 7,692×; Δχ² ≈ 3.6×10³).
- GW170817/α₁ pass for the dust-stream sector.

**Assumed / not proven:**
- The OR composition with `cp_A = cp_B = 1` is the framework's own best case (PD08 step 3); the
  coefficient reading is the one PD01/PD08 use. If one instead treats cp_B as a free zero mode,
  the route still fails, but as "chosen constant" rather than "κ = 1".
- The O(1) factors (2 in the slip, 1 in M_lens/M_dyn) are exact for a static Fourier mode; for a
  localized halo they are profile-dependent O(1) numbers. The conclusions are scaling statements,
  and the O(1) factors do not move them.
- The lensing-RAR rail number Δχ² ≈ 3.6×10³ is a scaling estimate from MGMI1's 0.015 dex/point →
  +8.84, not a frozen rail run. The frozen lines used for the verdict are the framework's own
  6.5e-5 bound and the D1 line.
- "Two streams of one charge" is treated as formally allowed by rule 2 but unavailable to rule 1's
  single clock field; this is an ontology argument, not a computation.

**What would reopen it:** a cold sector with an anisotropic stress that is O(1) relative to ρ
while w = 0 exactly and a static spherical equilibrium exists, plus a GW-safe mechanism that
leaves the observed slip at ≤ 6.5e-5. The capstone's loophole 1 and the static-consistency
relation p = −(2/3)Π_s are the two walls; either would have to be broken explicitly.

---

## 8. Gate rows and lines

This lane is an information result: **it changes no gate word.** The rows it bears on:

- **The κ derivation row** (the fitted constant κ = 1/2, `FORM_B_SIX_RULES.md` §2 and §7: "a
  derivation of ... kappa ... none exists"). This lane leaves it FITTED and records one more
  closed route. The exact line it must beat is the measured κ = 0.5000 ± 0.0015 (PD10 B2).
- **G11a (KiDS outer lensing) is already a FAIL row** in form B; the O(1) two-fluid sector would
  make it fail by a further Δχ² ≈ 3.6×10³ (rail line ≤ 4) and would break the framework's own
  |M_lens/M_dyn − 1| ≤ 6.5e-5 at 310 kpc by 7,692×. Adopting the two-fluid sector cannot rescue
  G11a; it deepens the fail.
- **G0b (rule 6's charge), for the 5.41 accounting:** a two-component split is a new parameter;
  the total stays 5.41. No gate word moves; the row's charge deficit is unchanged.

---

## 9. Reproduction

```
cd deepseek_push/AGENTS_2026_12_09/KAPPA_TWOFLUID
python3 tf_stress.py    # stress algebra, rank, epsilon table      (~2 s)
python3 tf_channel.py   # OR composition, kappa(eps), exclusion     (<1 s)
python3 tf_lensing.py   # exact linearized equations, constraints   (~2 s)
python3 tf_charge.py    # rule 2 / rule 3 accounting                (<1 s)
```

Each writes `tf_*.out` (console transcript) and `tf_*.json` (numbers). `numbers.json` collects
every numeric result with its script. No network, no fetch, no committed file modified.
κ = 1/2 and 5.41 are FITTED throughout. No Lean certificate is claimed: the load-bearing results
are symbolic identities (sympy) and a numerical inequality (numpy); nothing here is stated as a
theorem that needs a proof assistant.
