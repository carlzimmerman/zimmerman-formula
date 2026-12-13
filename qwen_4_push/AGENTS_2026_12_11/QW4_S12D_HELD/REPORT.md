# QW4_S12D_HELD — S12d: the covariant calculation beyond the screened flat sector

Lane QW4_S12D_HELD, wave qwen_4_push 2026-12-11. Criteria `FROZEN_CRITERIA.md` (committed alone first,
`9b86b86e6d`), unedited. Information only: adopts nothing, changes no gate word, applies no spine patch.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: this lane prints no dimensional number, and the two
footings (canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2) enter nowhere below.

**S12d stays OPEN.** This lane claims closure only for the scopes it actually established, and it writes no gate word.

## Words

| item | word |
|---|---|
| T1 covariant calculation (linear symbol, Bianchi, reaction divergence, general polarization) | **PROVED (scope: linear order about Minkowski; general symmetric perturbation; general wave covector; Lean `S12dCov`)** |
| T2 sector half (the record's slow-source no-go) | **PROVED (scope: the screened four-amplitude sector `h03 = h13 = 0`, `h33 = h22`; Lean, reproved here)** |
| T2 general half (held clock with no reaction stress) | **PROVED (scope: the frozen comoving dust family `p·u = 0`, arbitrary velocity `vz ≠ 0`, `vz² ≠ 1`, zero reaction stress; Lean `held_witness_general`)** |
| SPINE4 `S12d/RESULT.md`'s two unrestricted sentences (quoted in §4.4) | **STATEMENT FALSE** read as claims about the linear system |
| Pre-registered T2 outcomes (a) and (b) | **NEITHER FIRED AS WORDED** — the third outcome fired (§2) |
| T3 requirement "well posed with Q < 1 allowed" | **NOT MET** — and not met by any holder-side term; the failure is upstream in (A)'s own clock gradient (HCK1 A4/A5, class F closed) |
| T3 requirement "preserves form B's PN limit" | **NOT EVALUATED** at this order (the witness adds nothing to the action; the PN content lives in the static nonlinear reduction, SRA1) |
| S12d | **OPEN** |

## 1. What was asked, what was done

The frozen question (FROZEN_CRITERIA §1, from `closure_2026_12_11/SPINE4_lean_foundations/README.md`): *complete
the covariant calculation and derive a consistent holding mechanism from an action if it is to apply beyond the
frozen stress-free model* — i.e. a holder well posed with Q < 1 allowed, or a broader no-go with the exact dropped
hypotheses named; plus the grading against form B's PN limit.

This lane did three things.

1. It carried the linear calculation to **general polarization and a general wave covector** — not just SPINE4's
   screened plane-wave sector — and certified the linearized Einstein symbol from the first-order Christoffel
   symbol (T1a), the contracted Bianchi identity as a polynomial identity (T1b), the reaction-divergence theorem
   with its exact coefficient (T1c), its exact reduction to SPINE4's `required_reaction_divergence` (T1d), and the
   class-Z lapse constraint at general polarization (T1e). All in Lean, `S12dCov.lean`, zero `sorry`.
2. It decided T2 at that generality. The answer is neither of the pre-registered ones: the frozen linear
   obstruction is an **artifact of the screened four-amplitude polarization ansatz**. The class-Z constraint still
   forces the lapse perturbation to vanish (`h00 = 0`) at any polarization, but at general polarization the
   remaining nine amplitudes accommodate the dust momentum flux with **zero reaction stress**, for *every*
   velocity — including the slow window `2 vz² < 1` where SPINE4's sector has no solution. An explicit witness
   family is certified in Lean, with exact rationals at the frozen data.
3. It graded the result against the two dispatch requirements (§5) and located it against JCL1, ARA7 and HCK1 A5
   (§6) without re-running any of them.

## 2. Pre-registered outcome mapping (FROZEN_CRITERIA §2, T2)

Frozen: "Frozen expected outcomes, pre-registered (one must fire; if neither fires, the lane says so)."

| outcome | fires? | why, from this lane's outputs |
|---|---|---|
| **(a) EXTENDED NO-GO** — "if the divergence constraint alone forces a = 0 and the velocity-compatibility polynomial again has no root in the retained window" | **NO** | The antecedent has two conjuncts and both fail at general polarization. (i) The divergence constraint *alone* does not force `a = 0`: with `R` free, `p^aR_ab` can supply any forcing (`reaction_divergence_general`; check Q4a). Only the class-Z clause `R = 0` forces it (`stress_free_lapse_zero`; check Q5). (ii) Even at `R = 0`, the velocity-compatibility polynomial is **not** re-imposed once the four-amplitude restriction is dropped: the witness solves the slow window for all velocities (`held_witness_general`; checks Q7a/Q7b). |
| **(b) WELL-POSED BRANCH WITNESS** — "a genuinely new member of the action family ... survives ... AND is well posed on Q < 1" | **NO as worded** | Nothing new is needed: the surviving solution is the original action (A) with **zero reaction stress** — not a new member, not an added term, not a mirror field. And the Q < 1 clause is not met — not because of the witness (it adds no mode and no symbol) but because (A)'s own clock-gradient mode has `c_s² = 1 − 1/Q < 0` at Q < 1 (HCK1 A4/A5, class F closed; §5). |
| **Third outcome (not pre-registered): SECTOR-BOUND REFUTATION** | **FIRED** | The frozen linear obstruction is exactly the screened four-amplitude restriction. Drop it and the held clock is a zero-reaction solution of the action's own linearized equations for every velocity. The holding-mechanism question is **empty at linear order** and moves to the nonlinear level, where the clock's own charge lives (§9). |

The lane therefore says so plainly, as the criteria require: **neither pre-registered outcome fired as worded.**

## 3. The covariant calculation (T1)

All statements are in `S12dCov.lean` (namespace `QW4S12D`), conventions exactly the record's (`S12d/MovingSource.lean`:
signature `(-,+,+,+)`, `ricci2` = twice the first-order Ricci with `∂ᵢ∂ⱼ ↦ -pᵢpⱼ`, `einstein2 = ricci2 − η·tr/2 =
−2G^(1)`).

| T1 item | Lean theorem | content | design check |
|---|---|---|---|
| T1a | `ricci_from_christoffel_general` | `ricci2 p h` equals `Σ_s (−p_s Γ²_s,ij + p_j Γ²_s,is)` for a general symmetric perturbation (ten components) and general `p` | Q1 |
| T1a′ | (Q2 only) | `einstein2 = −2 G^(1)` — the record's normalization is the standard linearized Einstein tensor | Q2 |
| T1b | `bianchi_general` | `p^a G^(1)_ab[p](h) = 0` as a polynomial identity in ten `h` components and four `p` components; no plane-wave direction restriction, no polarization-sector restriction | Q3 (18 divergence terms per component, all cancel) |
| T1c | `reaction_divergence_general` | for total stress `ρ u_a u_b + (2 m h00)δ_{a0}δ_{b0} + R_ab`: `p^a R_ab = −(ρ (p·u) u_b + 2 m h00 (p^0)^raised δ_{b0})`, coefficient **1** on both terms | Q4a |
| T1d | `spine4_forcing` | at the frozen covector `(−k v_z, 0, 0, k)` with comoving dust (`p·u = 0` exactly): `p^a R_ab = −(2 m h00 (k v_z))` at `b = 0`, zero at `b ≠ 0` — SPINE4's `required_reaction_divergence` RHS exactly | Q4b |
| T1e | `stress_free_lapse_zero` | `Held` with `R = 0`, `k m v_z ≠ 0` ⇒ `h00 = 0`, **at general polarization** | Q5 |
| gauge | `gauge_mode_kernel` | a linearized diffeomorphism `h_ab = p_a ξ_b + p_b ξ_a` is in the kernel of `einstein2`: `G^(1)` is gauge invariant | — |
| load-bearing | (Q6 only) | the zero-reaction clause is load-bearing: with `h00 = 1` a **nonzero** `R` satisfies both the held equation and the T1c divergence (`R00 = −11/4`, `R11 = 31/32`, `R33 = −3/64`, time divergence `−1/2`) | Q6 |

Numbers: `Q1`–`Q6` in `s12d_calc.out` (script `s12d_calc.py`, 19 checks, 0 fail). The specialization `Q4b` prints
`p·u = 0` exactly and the forcing `−2·h00·k·m·vz`. The Lean module prints the axioms of all 25 declarations: every
one is `[propext, Classical.choice, Quot.sound]` or fewer (`s12d_axioms.out`).

## 4. The exact scope of the no-go (T2)

### 4.1 What survives: the sector theorem

`sector_velocity_relation` reproves SPINE4's `held_velocity_compatibility` in this namespace: in the screened
four-amplitude ansatz `gaugeTensor a b c d` (`h03 = h13 = 0`, `h33 = h22`), with `k m ρ v_z ≠ 0`,

  `vx² = (2 vz² − 1)(1 − vz²)`,

and `no_sector_slow` turns it into the slow-window no-go: for `2 vz² < 1` there is no real root, so the sector has
no held solution. The arithmetic is intact; the scope is the sector. The component expansions are
`sector_E00/E11/E22`.

### 4.2 What does not survive: the general polarization

`held_witness_general`, for every `k ≠ 0`, `ρ`, `m`, `vx`, `vz ≠ 0`, `vz² ≠ 1`:

```
heldWitness(k, ρ, vx, vz) :  h00 = 0
                             h01 = −ρ vx / k²
                             h03 = ρ (vx² − vz² + 1) / (4 k² vz)
                             h11 = ρ (vz² − vx² − 1) / (2 k² (vz² − 1))
                             h22 = ρ (vx² + vz² − 1) / (2 k² (vz² − 1))
                             h02 = h12 = h13 = h23 = h33 = 0
```

solves `Held k m ρ vx vz (heldWitness …)` — i.e. `einstein2 = ρ u u + (2 m h00)δ₀δ₀ + 0` component by component, with
**zero reaction stress**, for every velocity. The clock mass `m` does not enter because `h00 = 0` kills the charge
term identically; the velocity is unconstrained in particular in the slow window.

At the frozen data (`k = 1`, `ρ = 1`, `m = 1`, `vx = 1/2`, `vz = 1/4`) the witness is the exact rational tensor

```
      ⎡ 0    −1/2   0    19/16 ⎤
h  =  ⎢ −1/2  19/30  0     0   ⎥
      ⎢ 0     0     11/30   0   ⎥
      ⎣ 19/16 0      0     0    ⎦
```

with `2 vz² = 1/8 < 1` (the frozen slow-source window) and `vx² + vz² = 5/16 < 1` (subluminal)
(`held_witness_slow_frozen`; checks Q7b, Q14). The sector's relation at the same data would read
`vx² = −105/128`, which is why the sector has no solution there (check Q10c).

The witness is physical and outside the sector:

- **not pure gauge**: `einstein2 … 00 = ρ ≠ 0` (`witness_E00`), while every pure-gauge mode has `einstein2 = 0`
  (`gauge_mode_kernel`); hence `witness_not_pure_gauge` (check Q8);
- **outside the screened sector**: `h03 = 19/16 ≠ 0` while every `gaugeTensor` has `h03 = 0`
  (`witness_not_sector`; check Q9);
- **clock held**: with lapse perturbation zero and displacement zero, the first-order jet of
  `Q² = −g^{ij} ∂_iτ ∂_jτ` is exactly `1` (`held_clock_norm`: the linear coefficient is `h00 + 2u = 0`, check Q12), and
  the clock's own linear variation vanishes (`witness_clock_equation`), so the held configuration solves the free
  clock equation — it is **not** held by a force;
- **zero reaction stress**, by the definition of `Held` (`HeldWith … (fun _ _ => 0)`), so the stress is exactly the
  dust plus the clock sector, both of the action.

### 4.3 Why: the amplitude count

After the class-Z constraint forces `h00 = 0` (T1e, polarization-independent), the linearized Einstein system has
**6 independent equations** (10 components, 4 Bianchi). The sector keeps 3 amplitudes (`b, c, d`) → a full-rank
overdetermined system, **inconsistent**: 3 unknowns, rank 3, augmented rank 4. With the lapse kept it is 4 unknowns,
rank 4, augmented rank 5 (check Q11b). A general symmetric perturbation keeps **9** → rank 6, a three-parameter
solution family (check Q11). That count is the whole content of the correction: the obstruction is the missing
amplitudes, not the physics of the clock.

### 4.4 Correction to the record (reported, not buried)

`closure_2026_12_11/SPINE4_lean_foundations/S12d/RESULT.md` says:

> "There is no solution for `2 v_z² < 1`, which contains the post-Newtonian slow-source range."

and

> "It qualifies HCK1's unrestricted 'every mode' wording about the unexpanded system while leaving the slow-source
> obstruction intact."

Both sentences, read as claims about the linearized system, are **STATEMENT FALSE** beyond the four-amplitude
sector. `no_postNewtonian_held_solution` remains a true theorem *about* `gaugeTensor a b c d`; what fails is the
unrestricted prose. The correct scoped statement is: *in the screened four-amplitude sector, with a nonzero clock
charge channel, the held system has no slow solution.* Nothing in the record's Lean changes; the sentence needs its
scope written in, and this lane reports the discrepancy rather than editing the record file.

The README row's own sentence is correctly scoped ("a slow-source no-go for a stress-free held clock in the
screened flat ansatz") and stands.

### 4.5 The dropped and surviving hypotheses, named (T2's requirement)

- **Dropped**: (i) the screened four-amplitude polarization ansatz `h03 = h13 = 0`, `h33 = h22`; (ii) the implicit
  non-degeneracy `A_h00 ≠ 0` of HCK1 A1's class-Z no-go (`N2_no_go_D1`'s hypothesis `hA : A ≠ 0`) — the witness
  lives exactly at `A_h00 = 0`, where `E_τ = 2 k m v_z A_h00 = 0` and the clock's own equation holds.
- **Surviving, kept and used**: stress-free (`R = 0`); the flat ansatz (linearization about Minkowski); the
  slow-source window (`2 vz² < 1` is covered, not excluded); the clock charge channel on (`k m v_z ≠ 0`);
  comoving dust (`p·u = 0`); `k ≠ 0`, `v_z ≠ 0`, `v_z² ≠ 1`.

## 5. Grading against T3 (the two dispatch requirements)

**"Well posed with Q < 1 allowed." — NOT MET, upstream of the holder question.** The witness adds no field, no
term, no kinetic structure: it is a solution of (A)'s own linearized equations. It therefore neither repairs nor
worsens the Q < 1 behaviour. That behaviour is (A)'s clock-gradient mode: `c_s² = 1 − 1/Q`, negative for `Q < 1`
(HCK1 A4 `RESULT_A4.md` §2; HCK1 A3's `L4_symbol`), and HCK1 A5's class F **NO REPAIR IN CLASS F**. A holder-side
term cannot fix it; a repair changes (A) itself (class F closed; class J is a new assumption, junction fragile).
So the Q < 1 clause is not a property any holder can supply — which is itself part of the answer to the dispatch's
question, and it is why pre-registered outcome (b) cannot fire for *any* member as worded.

**"Preserves form B's PN limit." — NOT EVALUATED at this order; not endangered.** The witness adds nothing to the
action, so it cannot collapse anything to linear GR — the P18H failure mode (cancelling the clock's charge so that
the static equation loses the law) is structurally absent, because there is no added stress at all. But at first
order about a held background the PN content (the law's `h(u) = u − ln(1+u)` from the action's own P-elimination,
SRA1 `VERDICT.md`) is not exercised: every completion looks like linearized Einstein at this order. So this lane
records the PN row as **NOT EVALUATED**, with the witness's action-level inertness as the reason it does not bite.

**Junction cost: none.** No new term, no new field, no switch, no boundary layer. Nothing to join.

## 6. Relation to the closed doors (T4) — located, not re-run

Quotes, with file paths and commit pins (`SOURCES.md`):

- **JCL1** — `closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md`:
  > "**The joint is CLOSED in the member sense: it is NOT CONSTRUCTIBLE in form B's action family.**"
  (`"... member sense": every door has a lane in which a member was written down and graded, and the failing part is named.`)
- **ARA7** — `closure_2026_12_03/ARA7_mutation_search_two_readings/engine/RESULT_FULL_RUN.md`:
  > "**SURVIVOR PENDING AUDIT: none.** No draw of the frozen grammar passes H0, G1, G3, G6 and G2."
  (total **3,712** draws: table in the same file; `RESULT.md` line: "the full grammar (3,712 draws) has been run ... no survivor").
- **HCK1 A5 class F** — `closure_2026_12_10/HCK1_held_clock_p18/RESULT_A5.md`:
  > "**NO REPAIR IN CLASS F**"

**Locating sentence.** JCL1 asks whether the *joint* — the term that turns the falling clock into the standing
clock — can be constructed inside form B's action family, in the record's member sense; ARA7 searches the
data-facing kernel grammar for a member that survives the frozen gates; HCK1 A5 class F asks whether changing
`γ_L F` can repair P18M's Q < 1 sound speed. This lane asks a fourth, different question: whether *holding the
clock at all* requires any term, at linear order about the frozen model. Its answer — no term is needed, the
linear obstruction was the four-amplitude restriction — adds no member to JCL1's family, no draw to ARA7's grammar
and no repair to HCK1 A5's class F; it contradicts none of the three, and it re-opens none of their doors. The
JCL1 closure is about what can be *built* to join the two clocks; this lane shows that at linear order nothing
needs to be built to *hold* the clock that the JCL1 no-go's premises already assume held.

**Relation to HCK1 A1's class-Z no-go.** Not contradicted: `N2_no_go_D1` requires `A ≠ 0` (the lapse amplitude of
D1's `E_τ = 2 k m_vz A_h00`), and its conclusion is `m·v = 0`. The witness sits at `A_h00 = 0`, where `E_τ = 0` and
the no-go's hypothesis fails; the no-go is precisely the statement that a zero-stress holder cannot hold a clock
whose own equation is violated (`E_τ ≠ 0`). This lane complements it: at `A_h00 = 0` the clock's equation is
satisfied and no holder is needed. Both statements stand.

## 7. Twins and controls (T5)

`twins/` (each mutated file must exit non-zero with the error inside it) and `twins/controls/` (each must compile).

| twin | mutation | result (`s12d_twins.out`) |
|---|---|---|
| TW1 `TW1_unconstrained_reaction` | zero-reaction clause dropped: claims the divergence constraint alone forces `h00 = 0` | **FAILS AS REQUIRED** — `linarith` at the missing `R = 0` step (the mutant is false: Q6's `R ≠ 0` configuration) |
| TW2 `TW2_unrestricted_sector_claim` | sector kept, covariant conclusion claimed: SPINE4's velocity relation for a general `h` | **FAILS AS REQUIRED** — the sector component lemmas do not apply to a general tensor; the statement is false by the witness (`vx² = 1/4` vs `−105/128`) |
| TW3 `TW3_superluminal_branch` | superluminal branch admitted: a real `vx` on `vz² > 1` | **FAILS AS REQUIRED** — nonnegativity at `Real.sq_sqrt`; the RHS is negative there |
| TW4 `TW4_transverse_holder` | bare algebraic (transverse) reaction accepted as a holder | **FAILS AS REQUIRED** — `linarith` after the kernel computation; the transverse block supplies nothing |

Controls C1–C4 (`C1_divergence_constraint`, `C2_general_polarization`, `C3_subluminal_boundary`,
`C4_witness_criterion`) all **COMPILE AS REQUIRED** — 4/4 twins fail, 4/4 controls compile, one Lean process at a
time. C3 handles the boundary honestly: the `vz² = 1/2`, `vx = 0` boundary mode is a genuine held solution
(`sector_hyp_witness`), while the `vz² = 1` case is excluded by the witness theorem's hypothesis and lies outside
the frozen slow window.

## 8. Build and hygiene (T6)

`s12d_build.out` (script `build_s12d.py`, from an empty folder outside the repository, the record's own lake build
folder off the search path, `-DwarningAsError=true`):

- `S12dCov` exit 0, 34 s, **0 errors, 0 warnings, 0 `sorry`**;
- 25 `#print axioms` lines, all `[propext, Classical.choice, Quot.sound]`; the namespace audit walks the environment:
  **44 theorems, non-standard 0** (`s12d_axioms.out`), no `sorryAx`;
- source scan: 0 code lines with `sorry`/`admit`/`axiom`/`native_decide`/`unsafe`/`implemented_by`;
- 4/4 twins fail, 4/4 controls compile; 11 record sources anchored by SHA-256 before = after (`s12d_anchors.out`);
- **peak resident memory 2.34 GB**; Lean 4.34.0-rc2, Mathlib `85e3a25e006c`;
- ends `QW4_S12D_HELD BUILD OK`.

Every non-vacuity witness is present: `reaction_hyp_witness` (T1's reaction hypothesis is inhabited),
`held_witness_hyp_witness` (T2d's hypotheses at `k = 1`, `vz = 1/4`), `sector_hyp_witness` /
`sector_hyp_witness_explicit` (T2a's hypotheses at `vz² = 1/2`, including the square root made explicit).

## 9. What this means for S12d, and the remaining open steps

**S12d stays OPEN; no gate word changes.** What changes is what the open step *is*. At linear order, the
holding-mechanism question is answered in the negative direction that matters: **no holder is required**, because
the frozen linear obstruction was the screened four-amplitude restriction, and at general polarization the held
clock is a zero-reaction solution of (A)'s own equations. What remains is not "find a holder at linear order" but:

- **OPEN (S12d-nonlinear):** the covariant nonlinear variation with the clock held and a moving source. The record
  holds this at the sympy level (PNX1, QX17; SPINE.md's residual (a)); nothing here moves it into Lean. The linear
  statement proved here is the first-order shadow of it.
- **OPEN (Q < 1 well-posedness of (A) itself):** the clock-gradient mode `c_s² = 1 − 1/Q < 0` on the Q < 1 states
  the record allows (HCK1 A4; A5's H3 ILL-POSED without a repair). Class F cannot repair it (A5); class J is a new
  assumption with a fragile junction (A5). This is a property of (A), not of any holder, so no S12d completion can
  discharge it from the holder side.
- **OPEN (PN link at nonlinear order):** whether the nonlinear held-clock sector reduces to SRA1's static density
  and preserves form B's PN limit with the moving source present. NOT EVALUATED here; the witness is inert to it.

## 10. Limits

- Linear order about Minkowski, one Fourier mode of the frozen family: plane wave along z with frequency `k v_z`,
  comoving dust (`p·u = 0`), no pressure, no rotation, no nonlinear terms, no backreaction on the background.
- The physical content is gauge invariant (`Q`'s first-order jet is invariant; `δQ = h00/2 + u`), but the
  presentation `h00 = 0` is a gauge choice in the clock frame. The witness is not pure gauge, so it is not an
  artifact of that choice.
- The witness family is proved for the frozen covector `(−k v_z, 0, 0, k)`. An oblique direction
  (`p = (−3/4, 1, 0, 1)`) was checked only in the design script of the prior pass and is not Lean-certified here.
- The lightlike case `vz² = 1` is outside the witness theorem's hypotheses (`vz² ≠ 1`); the boundary case that is
  certified is `vz² = 1/2` (`sector_hyp_witness`).
- Nothing here says a Q < 1 state exists in nature; that is HCK1 A5's data-side word, untouched.
- No dimensional number, no footing, no data.
- The witness is a constraint solution of the linearized equations at one Fourier mode. No claim is made about its
  stability as an initial-value solution, about the sign of any mode's energy, or about the quantum theory; those
  were not assessed.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
