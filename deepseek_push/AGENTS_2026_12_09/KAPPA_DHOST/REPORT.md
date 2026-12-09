# KAPPA_DHOST — the DHOST-degenerate loophole scan

**Lane:** `deepseek_push/AGENTS_2026_12_09/KAPPA_DHOST/`. Information only. **No gate word is
changed and nothing is adopted.** Every number below is printed by a script in this folder
(`DH1`, `DH2`, `DH3`) from committed inputs cited by path, or is a committed number cited by path.

**VERDICT: no member exists.** The quadratic DHOST class — including its ghost-free,
`c_T = c`, `α₁ = 0`, unscreened corner — does contain members with an O(1) slip that *is*
sourced by dust at linear order (so the capstone's "argued implausible" is too weak: the
kinematics are real, and the simplest member is Brans–Dicke ω = 0). But the requested
conjunction is unsatisfiable, and it is unsatisfiable *by definition*, not by tuning:

> **channel-B engagement  ⟺  Φ − Ψ ≠ 0  ⟺  γ ≠ 1.**

The quantity that sources the second channel (`Π_net`, the net anisotropic stress) and the
quantity that γ measures (`1 − γ`) are the same number. "An O(1) slip with γ = 1" is
"Π_net = O(1) with Π_net = 0". The exact forbidding condition is **Π_net = 0**, equivalently
**Φ = Ψ**, equivalently **G_kk = 2∇²(Φ−Ψ) = 0** — i.e. the *total* coefficient of the induced
anisotropic stress must vanish. In the conformal member that coefficient is `f₁ = df/dφ` (the
slip vanishes for `f_φ = 0`, which is `ω → ∞`); in the beyond-Horndeski branch it is the
`A₃`/`f_X` combination. The O(1) slip requires exactly that coefficient to be nonzero: there is
no member in which it is nonzero for the source and zero for γ.

The loophole's best-case member (the one that would give the count 2 and κ = 1/2) is
**Brans–Dicke ω = 0**: `γ = 1/2`, `(Φ−Ψ)/Ψ = 1` — two channels of *exactly equal* amplitude,
which is what the OR-composition's "n identical channels" needs. It passes G4 (`c_T = c`) and
G9 (`α₁ = α₂ = 0`) exactly and is unscreened. It fails the slip by 2.2×10⁴ against the Cassini
bound the framework itself carries (2.0×10⁻⁵), and its predicted lensing-vs-dynamics offset is
−0.25 dex against a committed KiDS RAR agreement of 0.033–0.09 dex.

---

## 1. What was scanned, and the class bookkeeping (`DH1`)

The quadratic DHOST action (Langlois–Noui 1510.06930; Ben Achour et al 1608.08135):

```
S = ∫ d⁴x √−g [ f(φ,X) R + P + Q □φ + A₁L₁ + A₂L₂ + A₃L₃ + A₄L₄ + A₅L₅ ]
L₁ = φ_{μν}φ^{μν},  L₂ = (□φ)²,  L₃ = (□φ)φ^μφ^νφ_{μν},
L₄ = φ^μφ_{μρ}φ^{ρν}φ_ν,  L₅ = (φ^μφ^νφ_{μν})².
```

**`c_T` derived, not cited.** `DH1` PART 2 computes `√−g R` *exactly* in 4D for a TT plane wave
`h₁₁ = εH(t,z) = −h₂₂` on a timelike background `φ̄(t)`, differentiates twice in ε, and gets
`(1/2)(ḣ² − h′²)`. The leftover `−2h(h_tt − h_zz)` is shown symbolically to be a total
derivative plus `2ḣ² − 2h′²`, so the GR limit returns `c_T² = 1` — the sign check is built in.
Adding `L₁ = (1/2)(−X)ḣ²`:

```
c_T² = f / (f − A₁X)      ⟹      c_T = c on a nontrivial background (X ≠ 0)  ⟹  A₁ = 0.
```

**Degeneracy conditions.** `D₀ = D₁ = D₂ = 0` (1608.08135 eqs. 3.9–3.11) reduce, with
`A₁ = 0`, to the class-Ia two-function family `{f(φ,X), A₃(φ,X)}` — the solved form the repo
already carries in two committed lanes (`route1_dhost_pure_slip.py` §1;
`routeC_finsler/covariant_pureslip_lensing_partner.py` PART 4, quoting 1902.02946). Checks done
here rather than quoted:

- **`Aᵢ = 0` is in the class**, trivially: no `φ_{μν}` operator ⟹ the φ equation is second
  order ⟹ no Ostrogradsky mode, for *any* `f(φ)`. Every conformal scalar-tensor is a member.
- **`A₃` is free inside the class**, so the ghost-free `c_T = c` class *does* contain members
  with a nonzero unscreened slip. The degeneracy conditions do not set it to zero.
- The conditions still bite: "pure `A₄` with constant `f`" (`f_X = 0`) is off the class-Ia
  branch, since the branch relation `A₄ = 2f_X²/f` then forces `A₄ = 0`.

**Why the degeneracy scan cannot decide the question** (PART 4): `D_i` are functions of
`(f, f_X, f_XX, A₁..A₅, A_iX)` only — no matter action, no metric that matter or light couples
to, no source of the `(ij)` equation. They can remove the Ostrogradsky ghost; they cannot
create a second metric, and they cannot decouple `Π` from `Φ−Ψ`. The scan is **orthogonal** to
the obstruction. This is why the rest of the lane needs no explicit solution of
`D₀ = D₁ = D₂`.

## 2. The exact member, solved from the action (`DH2`)

The conformal branch (`Aᵢ = 0`, `f = f₀ + f₁δφ`, canonical kinetic) with a static dust source,
Newtonian gauge, `k²`-leading. The three linearized equations (all coefficients derived here
from `f G_{μν} + (g_{μν}□ − ∇_μ∇_ν)f = ½T_{μν}`, `f_φR + □φ = 0`; the linearized Einstein
tensor is verified symbolically in `DH2` PART 1, including `G⁽¹⁾₀₀ = −2k²Ψ` and
`R⁽¹⁾ = 2k²(Φ−2Ψ)`):

```
(00)     2f₀k²Ψ − f₁k²δφ = −ρ/2
(ij)TL   f₀(Φ−Ψ) + f₁δφ = 0                 [T_ij^TL = 0 for dust]
scalar   2f₁k²(Φ−2Ψ) − k²δφ = 0             [□δφ = −k²δφ]
```

Solved exactly:

```
Ψ = −ρ(f₀+2f₁²) / [4f₀(f₀+3f₁²)k²],   Φ = −ρ(f₀+4f₁²) / [4f₀(f₀+3f₁²)k²],   δφ = f₁ρ / [2(f₀+3f₁²)k²]

γ ≡ Ψ/Φ = (f₀+2f₁²)/(f₀+4f₁²) = (ω+1)/(ω+2),        ω ≡ f₀/(2f₁²)     [Brans–Dicke PPN value]
slip ≡ (Φ−Ψ)/Φ = 1/(ω+2) = 1 − γ                                        [identity]
q ≡ (Φ−Ψ)/Ψ = 1/(ω+1) = (1−γ)/γ                                         [channel ratio]
amplitude cross-check: Ψ/Ψ_GR = 2(ω+1)/(2ω+3) = (G_eff/G)·γ  ✓  (standard BD)
```

So the conformal branch is a **one-parameter family in which the slip and the channel-B
amplitude are the same parameter**:

| ω | γ | slip | q = chB/chA | a₀_lens/a₀_dyn = ((1+γ)/2)² | offset |
|---|---|---|---|---|---|
| 0 | 1/2 | 1/2 | **1** | 9/16 = 0.5625 | −0.250 dex |
| 1/2 | 3/5 | 2/5 | 2/3 | 16/25 = 0.64 | −0.194 dex |
| 1 | 2/3 | 1/3 | 1/2 | 25/36 = 0.694 | −0.158 dex |
| 10 | 11/12 | 1/12 | 1/11 | 529/576 = 0.918 | −0.037 dex |
| ∞ | 1 | 0 | 0 | 1 | 0 |

`q = 1` (the "identical channels" the OR-composition needs for an exact slope of 2 with a single
`cp`) is **exactly** `ω = 0`, `γ = 1/2`, and it is the member with the largest slip in the
family. `γ = 1` is exactly `q = 0`, the member with an empty second channel.

## 3. The general obstruction — any single metric (`DH3` PART A)

The `(ij)`-traceless equation is not optional. With `Π_net` the **net** anisotropic stress
(matter plus the modification's own — for `f(φ)R` the `−f_φδφ` term is an effective
anisotropic stress even for a perfect fluid):

```
(∂_i∂_j − ⅓δ_ij∇²)(Φ−Ψ) = 8πG Π_net      ⟹      Π_net ≠ 0 ⟺ Φ ≠ Ψ ⟺ γ ≠ 1,   (Φ−Ψ)/Φ = 1−γ.
```

`DH3` makes this concrete inside the exact member by adding an **external** anisotropic stress
`Π_ext` to the `(ij)` equation and re-solving. Two results:

- `(Φ−Ψ)/Φ − (1−γ) = 0` for **every** source mixture (algebraic identity, not a dynamical
  statement).
- `γ = 1` has the unique root `Π_ext = f₁²ρ/(f₀+f₁²)`. **At that root `Φ = Ψ` and `q = 0`: the
  slip vanishes, so channel B is empty.** A nonzero external `Π` does not create a slip; it
  only re-mixtures the source (the scalar's induced stress cancels it), and the cancelled
  configuration carries nothing in `G_kk`.

For **dust** (`Π_ext = 0`) the net stress is the modification's own, `∝ ρ`, and
`γ = (ω+1)/(ω+2) ≠ 1`: channel B is engaged *and* γ ≠ 1. There is no third possibility in one
metric: the object that engages channel B and the object that γ measures are one number.

**The only escape** is `bare ≠ effective` — matter and light coupling to different metrics.
Photons are conformally invariant, so `c_GW = c_light` forces the matter metric conformal to the
graviton metric (null-cone lemma, `K_AUDIT_loophole1_closure.py`). Under a conformal map the
lensing potential `(Φ+Ψ)` is invariant while the slip shifts by `2δω(φ)`; `δω(φ)` is a function
of the scalar, whereas `(Φ−Ψ)` solves a Poisson equation sourced by the traceless structure, so
no universal `δω(φ)` cancels it (`K_AUDIT_loophole1_closure.py`, unchanged). A non-conformal
split is the disformal/bimetric route, which GW170817 kills (committed G4: `|Δv/c| ≤ 5.1×10⁻³²`).

**The two other structural escapes, and why they fail.**

- *A slip that is nonlinear (Vainshtein-type) while γ = 1 at linear order.* A term like
  `Φ−Ψ ∝ (∇Φ)²/Λ³` does source `G_kk` and does produce a slip — but only at second order in the
  source. The channel count is a property of the **linear** response (`μ′(0)`, `cp = p′(0)`:
  `K_AUDIT_slope_is_degree2_independent.py`), so a second-order slip cannot add a linear
  channel. It is also *smallest* in the deep-MOND regime (large radii, weak gradients), which
  is exactly where the slope 2 is measured. Double suppression, no help.
- *A slip sourced by a density component other than the one that sources Φ.* Both are linear in
  the total `ρ`, so this changes the *coefficient* `q`, not the structure: it lands on the same
  `κ = 1/(1+q)` curve of §5 and is bounded by the same lensing-RAR tolerance.

## 4. The rank question (`DH3` PART B)

For a static, pressureless source the stress has one independent component: `S = (ρ, 0, 0)`,
`dim = 1`. The response has two components, `(Ψ, Φ−Ψ)`. Any linear map `M` gives
`R = ρ·M[:,0]`, so

```
rank( dust → (Ψ, Φ−Ψ) ) = 1,      identically, in any single-metric theory.
```

A "rank-2 source-to-response map for dust" in the strict sense is impossible by linear algebra
(the rank is bounded by the source dimension), not by any property of DHOST. The modification's
own stress does not raise it: at linear order `Π_mod = Cρ`, so the effective source is still
`ρ·(1,0,C)` — one-dimensional. Only a genuinely independent second source (a matter pressure or
a matter anisotropic stress) can raise the rank, and dust has neither. In the weaker reading
("both response components nonzero"), DHOST *does* deliver it — and that is exactly `Π_net ≠ 0`,
i.e. `γ ≠ 1`.

## 5. The scan curve and the number (`DH3` PART C)

Extending the audit's own chain (`K_AUDIT_slope_is_degree2_independent.py`: `μ′(0) = 2cp`,
`κ = a₀/s = 1/(2cp)`; PD01: the slope is the channel count) to two channels of unequal
amplitude `c₁ = 1`, `c₂ = q`:

```
μ′(0) = (1+q) cp      ⟹      κ = 1/(1+q) = γ .
```

*This is the audit's chain read at unequal amplitudes — a would-be κ, not a derivation.* It is
the natural quantitative form of the loophole's own target: `q = 1` → `κ = 1/2`, `q = 0` →
`κ = 1`. The whole `c_T = c` ghost-free class therefore traces one curve `κ = γ(q)`, with the
lensing observable `a₀_lens/a₀_dyn = ((1+γ)/2)² = (1 − q/(2(1+q)))²` on the same curve.

**The number the loophole would deliver: κ = 1/2, exactly, at q = 1.** It is not attainable at
any data-permitted q.

## 6. The exclusions, against named lines

| line | committed value (path) | best-case member (q = 1) | outcome |
|---|---|---|---|
| G3 PPN γ | `γ−1 ≤ 9.8e-14 / 1.3e-13` (`FRZ1_record_freeze/CLOSURE_SHEET.md` row G3) | γ−1 = −0.5 | **5.1×10¹² over** |
| G5 lensing slip | `slip ≤ 5.9e-15` (same sheet, row G5) | slip = 0.5 | **8.5×10¹³ over** |
| G4 c_T = c | `\|Δv/c\| ≤ 5.1e-32 / 6.2e-32` (row G4) | 0 exactly (A₁ = 0) | **passes** |
| G9 α₁ = α₂ = 0 | leaf tilt 1.7e-7 of the `10⁻⁴` bound (row G9) | α₁ = 0 exactly | **passes** |
| Cassini γ (data) | `\|γ−1\| ≲ 2.0×10⁻⁵` (`fable_independent_2026/L91_PPN_PREFERRED_FRAME.md`, γ row); `2.3×10⁻⁵` (`hermes_push/SCORECARD.md`) | 0.5 | **2.2–2.5×10⁴ over** |
| KiDS lensing RAR | `0.09/0.06 dex`, universal to `0.033 dex` (`fable_independent_2026/L68_DIPOLAR_DM.md` row A4, Brouwer+2021) | −0.250 dex | **2.8–7.6× the tolerance** |
| κ zero points | BTFR `0.465 ± 0.076`, distance-free `0.551 ± 0.043` (`deepseek_push/PD01_results.json`, C1) | κ = 0.5 | consistent (that is *why* it is the target) |

Two honest notes on the ladder:

- **G4 and G9 are not the discriminator.** The conformal member passes both exactly. The kill
  is the slip.
- **If one screens the slip at the Sun** (dropping the loophole's own "unscreened" requirement),
  the remaining bound is the galaxy-scale one. Computing `κ_min = γ_min = 2·10^(−δ) − 1` from the
  committed RAR tolerances (`δ` read on `g_obs`; the `a0`-ratio reading of `K_AUDIT_loophole3`
  is weaker and also given):

  | δ | κ_min (on g_obs) | σ vs BTFR / distance-free | κ_min (on a₀ ratio) | σ vs BTFR / DF |
  |---|---|---|---|---|
  | 0.090 dex | 0.626 | 2.11 / 1.74 | 0.803 | 4.45 / 5.86 |
  | 0.060 dex | 0.742 | 3.64 / 4.44 | 0.867 | 5.28 / 7.34 |
  | 0.033 dex | 0.854 | 5.11 / 7.04 | 0.925 | 6.06 / 8.71 |

  0.09 dex is marginal (~2σ); the 0.033-dex universality is decisive (5–7σ). Either way the
  class cannot reach κ = 1/2 from the data-permitted side: the data permit only near-GR members
  (q → 0), which have no engaged second channel and give κ = 1.

## 7. What this corrects in the record (information, no word changed)

1. **`K_AUDIT_loophole2_closure.py` / `K_AUDIT_two_channel_dust_obstruction.py` are wrong for
   any member with a nonminimal coupling.** They assert channel B has no matter source for dust
   because matter anisotropic stress vanishes. For `f(φ)R` the scalar's induced stress is
   sourced by ρ: `∇²(Φ−Ψ) = −(f₁/f₀)∇²δφ ≠ 0` with `δφ ∝ ρ` (`DH2`). For DHOST, channel B
   *does* have a matter source. The obstruction that actually covers the class is the γ
   identity of §3, not "no source".
2. **PD01's carrier taxonomy is not violated by this member.** B3 counts "a scalar" as one
   channel and rejects a *separate* field on the one-field ontology. A conformal coupling
   `f(φ)R` is not a separate field: it is the metric sector's own scalar (the framework's own
   "conformal lever", G007). So a conformal scalar-tensor gives count 2 *within* the metric's
   two-lever structure — the count is not the problem.
3. **The loophole's extremal member is not a "fine-tuned DHOST construction".** It is
   Brans–Dicke ω = 0 — the simplest scalar-tensor there is — with all `Aᵢ = 0`, `c_T = c`
   exactly, `α₁ = 0` exactly, and no screening. The capstone's "argued implausible" (a
   fine-tuned post-GW170817 DHOST corner) understates the case: the kinematics are generic, and
   the obstruction is definitional.

## 8. What is proven, what is assumed, what is cited

**Proven here (symbolic, `DH1`–`DH3`, all exit 0 with assertions):**
`c_T² = f/(f−A₁X)` from exact 4D curvature; `c_T = c ⟹ A₁ = 0`; `γ = (ω+1)/(ω+2)` for the
conformal member from the action (with the BD `G_eff` amplitude cross-check);
`(Φ−Ψ)/Φ = 1−γ` identically; `(Φ−Ψ)/Ψ = 1/(ω+1)`; `γ = 1` forces `Π_net = 0` (and the unique
`Π_ext` root has zero slip); `rank(dust → (Ψ, Φ−Ψ)) = 1`; the κ(q) and lensing-offset curve.

**Assumed:** matter minimally coupled (`S_m[g,ψ]`) — this is what makes `bare = effective` and
what the framework's own ontology requires; a static, spherically symmetric, pressureless
source; the Newtonian-gauge two-potential decomposition; the audit's channel-count chain
(`κ = 1/μ′(0)`, `cp = 1`) for the would-be κ(q) of §5.

**Cited, not re-derived:** the class-Ia degeneracy family `{f, A₃}` (the repo's own
`route1_dhost_pure_slip.py` §1 and `routeC_finsler/...` PART 4); `α₁ = α₂ = α₃ = 0` for
conformal scalar-tensor (standard PPN, Nordtvedt); `a₀_lens/a₀_dyn = ((1+γ)/2)²`
(`K_AUDIT_loophole3_closure.py`); the Gauss–Bonnet/decay narrowing (Creminelli et al 1809.03484)
— not used as a premise anywhere above.

**Not claimed:** that the DHOST class is empty of healthy slip carriers (it is not — §1); that
`A₃ ≠ 0` members are excluded by the degeneracy conditions (they are not); that the framework's
γ = 1 is wrong (it is the hypothesis being protected, and this lane finds it is the *exact*
condition that forbids the loophole).

## 9. The exact row and the exact line

- **Would move:** no gate word. It would change the κ ledger: `CAPSTONE_kappa_nogo.md`
  §"Two honest caveats" — the DHOST sliver can be closed outright, not "argued implausible".
  The same statement in `K_AUDIT_loophole1_closure.py` ("a dedicated DHOST-degeneracy scan is
  the one thing that would kill it outright") is answered: the scan is done, and it kills the
  loophole by an identity, not by a corner being empty.
- **The exact line it must beat, and does:** `|γ−1| ≲ 2.0×10⁻⁵` (Cassini, the framework's own
  G9/L91 line) — the member's `|γ−1| = 0.5` is 2.2×10⁴ over. On the galaxy side, the committed
  KiDS lensing RAR agreement (0.09/0.06 dex, 0.033 dex universal) — the member's predicted
  offset is −0.250 dex, 2.8–7.6× the tolerance.
- **If a DHOST slip were grafted onto form B as adopted**, it would move **G5** (slip, bound
  5.9×10⁻¹⁵) and **G3** (γ−1, bound 9.8×10⁻¹⁴) to FAILS by the factors in the table. G4 and G9
  would still pass.

## Files

- `DH1_tensor_speed_and_class.py` — the action, `c_T²` from exact 4D curvature, the degeneracy
  family and its orthogonality to the obstruction. Writes `dh1_results.json`.
- `DH2_bd_quasistatic_exact.py` — the exact quasi-static solution of the conformal member, the
  γ and slip identities, the channel ratio, the BD `G_eff` cross-check. Writes `dh2_results.json`.
- `DH3_no_go_and_scan.py` — the net-stress identity with an external `Π`, the rank theorem, the
  κ(q) scan, the exclusion table against committed lines. Writes `numbers.json`.

Reproduce:

```
python3 deepseek_push/AGENTS_2026_12_09/KAPPA_DHOST/DH1_tensor_speed_and_class.py
python3 deepseek_push/AGENTS_2026_12_09/KAPPA_DHOST/DH2_bd_quasistatic_exact.py
python3 deepseek_push/AGENTS_2026_12_09/KAPPA_DHOST/DH3_no_go_and_scan.py
```
