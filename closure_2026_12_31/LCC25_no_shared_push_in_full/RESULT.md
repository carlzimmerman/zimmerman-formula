Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.

# LCC25: no shared push can keep a small satellite, proved in full in Lean

2026-12-31. **Answer: proved. If all calm cold charge shares one push, and a big galaxy is at rest under it, then a small satellite inside gets nothing from the galaxy on its calm cold part, whatever the formula of the push.** 228 theorems in Lean and 36 more on what is wrong on purpose, no `sorry`, nothing beyond Lean's three standard axioms. It is mathematics. It says what follows from such a push, and nothing about nature. Cold dark energy, never a particle.

## In plain words

The big galaxy pulls on everything in the satellite. If its own cold part is at rest, its push on calm charge is as strong as its pull and opposite. The theorem says: the push on the satellite's calm charge, added up over the whole satellite, is that charge times the same push. What the satellite is made of, and what its own field does to the push nearby, makes no difference. So pull and push cancel for the calm cold part, and only for it. The stars still feel the whole pull.

Then there are two ways to go, and no third. Either the cold part cannot hold the stars, and they part. Or it holds them, and the pair falls with only the stars' share of the weight, `m/(m+q)` of the galaxy's pull. With one per cent of stars, that is one per cent of the pull. If only a part `c` of the cold mass is calm, the pair loses the share `c/(m+q)`.

[VN5](../../von_neumann_push/findings/VN5_no_shared_push.md) had this on paper, with its algebra in Lean. Missing in Lean was the field itself: the surface integral, the dying away of the second order, and the word "every". They are now in it.

## The targets

| target | outcome | main theorem |
|---|---|---|
| T1 stress | **proved** | `stress_divergence` |
| T2 what is left | **proved**; with one slope only, it is still small against `\|P - P0\|` | `stress_split`, `remainder_bound`, `remainder_small` |
| T3 net push | **proved** for every integrable charge | `net_push` (first form: `net_push_compact`) |
| T4 no shared push | **proved** for every energy of the class | `no_shared_push` |
| T5 not empty | **proved**: for `\|P\|^2/2` written out, and for every energy that is smooth and stiff at the host's flux, the law on record included | `no_shared_push_not_empty`, `setting_for_every_energy`, `record_fields_not_empty` |
| T6 several fluxes | **proved**, with a weaker condition than expected (below) | `net_push_many`, `host_push_gone_iff`, `no_push_by_labels_alone` |
| T7 wrong on purpose | **each of the three proved to fail** | `with_a_curl_it_is_false`, `slow_fall_off_keeps_a_push`, `wrong_sign_is_false` |
| T8 finite cube, corners | **proved**, the cube also exactly | `net_push_in_a_cube`, `net_push_exact`, `net_push_corners` |

What was added beyond the plan is listed in [DEPARTURES.md](DEPARTURES.md).

## The statements

`V` is three numbers, `D i f x` the slope of `f` along axis `i`, `push Ψ P x i = D i Ψ (P x)`, `len` Euclid's length, `F` the pull of the cold part on the stars.

```lean
structure Setting (Ψ : V → ℝ) (U : Set V) (P : V → V) (ρ : V → ℝ) (P0 : V) (K : ℝ) : Prop where
  open_U : IsOpen U
  energy : ContDiffOn ℝ 1 Ψ U
  values : ∀ x, P x ∈ U
  value0 : P0 ∈ U
  flux : Differentiable ℝ P
  pushes : Differentiable ℝ (push Ψ P)
  source : ∀ x, ∑ j, D j (fun z => P z j) x = ρ x
  no_curl : ∀ x i j, D j (fun z => push Ψ P z i) x = D i (fun z => push Ψ P z j) x
  far : ∀ x, 1 ≤ ‖x‖ → ‖P x - P0‖ ≤ K / ‖x‖ ^ 2
  charge : Integrable ρ

theorem net_push (h : Setting Ψ U P ρ P0 K) (i : Fin 3) :
    ∫ x, ρ x * push Ψ P x i = D i Ψ P0 * ∫ x, ρ x

theorem no_shared_push (g0 : V) :
    ∀ (Ψ : V → ℝ) (U : Set V) (P : V → V) (ρ : V → ℝ) (P0 : V) (K : ℝ),
      Setting Ψ U P ρ P0 K → 0 < ∫ x, ρ x → (∀ i, g0 i + D i Ψ P0 = 0) →
      (∀ i, ∫ x, ρ x * (g0 i + push Ψ P x i) = 0) ∧
      ∀ (m : ℝ) (F : V), 0 < m →
        let q := ∫ x, ρ x
        let stars : V := fun i => (m * g0 i + F i) / m
        let cold : V := fun i => ((∫ x, ρ x * (g0 i + push Ψ P x i)) - F i) / q
        (stars = cold ↔ ∀ i, F i / m = -(g0 i * (q / (m + q)))) ∧
        (len F / m < len g0 * (q / (m + q)) → stars ≠ cold) ∧
        (stars = cold → ∀ i, stars i = g0 i * (m / (m + q))) ∧
        ∀ i, m * stars i + q * cold i = m * g0 i
```

**"Whatever its formula", class by class.** The same conclusion holds in each of these, by its own theorem (in the last line with `c` for `q` where the push comes in):

| the push | what is asked of the fields | theorem |
|---|---|---|
| strength `E(\|P\|)` along the flux, **`E` any continuous function with `E(0) = 0`**: it may fall, have kinks, change its sign | flux and push Lipschitz, charge may jump, fall-off `K/\|x\|^2` | `no_shared_push_continuous_curve` |
| strength `E(\|P\|)`, **`E` any rising function, jumps allowed** | flux and push bounded, the satellite's own field has finite energy; **no fall-off assumed** | `no_shared_push_any_curve` |
| slope of any energy with one continuous slope, also one that depends on the flux's direction | fall-off `K/\|x\|^2`; slopes everywhere, or Lipschitz | `no_shared_push`, `no_shared_push_kinks` |
| slope of any energy that lies above its planes, corners allowed | as in the second line | `no_shared_push_finite_energy` |
| the first and the third, with only a part `c` of the cold mass calm | as there; for the third, slopes everywhere | `no_shared_push_partly_calm`, `no_shared_push_partly_calm_any_energy` |

- **The law at rest on record** (push `D/(1-D)` above the threshold `D0`, nil below, units of `a0`) is in the second class with its jump, a satellite whose flux crosses the threshold included (`curve_record`, `record_at_threshold`).
- **The curve of the [rules page](../../closure_2026_12_29/LTF1_the_final_check/RULES.md), softening and wall included,** is in the first class (`rulesCurve_continuous`): so it would fail too if all calm charge shared it. The rules give it a label; with the label the theorem says nothing about it.
- **VN5's limit** carries over: on the threshold, inside the host's edge, stars and cold part part once cold over stars exceeds `(1-D0)/D0` (`record_on_the_threshold`).

## The hypotheses can be met

- `Ψ = |P|^2/2`, any host's flux `P0`, charge `3Q (1+|x|^2)^(-5/2)` with `Q > 0`: smooth, positive, integrable (`setting_round`).
- **Every** energy that is three times continuously differentiable near `P0` with positive second slope there in every direction. The push is chosen first: the host's, plus a stretched round well of small strength. The law is then solved for the flux near `P0`, and the charge is read off. It is positive everywhere (`setting_for_every_energy`; for the first class of the table `push_fields_not_empty`).
- So for the curve on record, threshold included, at every host's flux between the threshold and 1 (`record_fields_not_empty`).
- With a corner that the flux really crosses: an energy that is flat around the host's flux up to a threshold and rises beyond (`setting_corner`, `corner_is_met`). It is built around `P0`. No such example is written out for the curve on record itself.

## What a working theory must have

With one energy of several fluxes, the whole push on a satellite that is the source of flux `k` alone is its charge times the slope of the energy in flux `k`, taken at the host's fluxes (`net_push_one_label`). So:

1. **The host's push drops out exactly if the energy has no slope in the satellite's flux there** (`host_push_gone_iff`).
2. A sum of separate terms does that (`separate_terms_let_go`, `setting_separate`). It is not the only way: a coupling that is even in the satellite's flux does it too (`even_lets_go`, `a_coupling_that_lets_go`). **The coupling need not be nil; its first slope must be.** Only if the push in one flux is to take no notice of the others at any values must the energy be a sum of separate terms (`no_coupling_iff_separate`).
3. **A label alone is not enough.** If the energy is blind to the numbering, so that two fluxes pointing the same way count only by their sum, and has a slope at the host's fluxes, the satellite gets the host's whole push again (`no_push_by_labels_alone`). VN6 had this by numbers. An energy like `U(|P1|+|P2|)` has a corner at `P2 = 0` and is not covered.

How a charge gets its label, and when it changes it, is not answered here. [VN6](../../von_neumann_push/findings/VN6_matrix_action.md) found by numbers that with separate terms the law of a lone galaxy depends on how many labels its own charge carries. So with separate terms one galaxy must carry one label.

## Wrong on purpose

- **(a) A push with a curl.** Without the line `no_curl`, T3 is false: a smooth flux of compact support is written out that pushes itself.
- **(b) A flux that falls off only like `1/|x|`.** A smooth flux without curl, energy `|v|^2/2`, no push from the host: the push on all charge in a cube keeps one value, not nil, for every half width above 2. Its charge is not integrable. So this shows that the surface term needs the faster fall-off, not that T3 fails for an integrable charge.
- **(c) The wrong sign in the stress.** At one place the two sides are 5 and 3.

## What is not proved

- **The idealisations.** In T3 and T4 the host's field is even across the satellite, so the host has no charge of its own there. The host is at rest: pull and push cancel. The pushed charge is calm. Stars and cold part pull each other with equal and opposite force, and neither pulls itself along.
- **How good "even" is for a real satellite. This is the weakest point.** Proved, for any host's field, even or not, and any cube: what the push on the calm charge in the cube misses of charge times host's push is exactly the leftover stress through the cube's surface (`net_push_exact`). How large that is for a real satellite is an estimate and no proof ([how_even.py](how_even.py), [how_even.out](how_even.out)). For a point-like host of mass `M`, a satellite smaller than the cube and the law on record it is about `1.6 to 1.9 (q/M)^(1/3)` of the push before the sides of the cube cancel: 16 to 19 per cent at `q/M = 1e-3`, 7 to 8 per cent at `1e-4`, 2 per cent at `1e-6`. After they cancel it is 2 per cent or less at `1e-3` and half a per cent or less at `1e-4`. The proved bound `120 C (L d)^2` (`L` the cube's half width, `d` the largest departure of the flux from `P0` on its surface, `C` how fast the push changes with the flux) is far too crude to show this. If the host has calm charge of its own in the cube, all of this is about the sum of both.
- **One moment only.** Forces, not orbits. "They part" means: at that moment they do not fall alike.
- **Fields are given, not found.** That a given charge has such a field is not shown. The fall-off or the finite energy is assumed of it.
- **A curve that both jumps and falls** is in none of the classes.
- **Not touched:** pushes with a label; pushes that depend on motion, on the density, or on anything but the flux at the same place; hosts not at rest.
- No run of satellites was read for this, and nothing is said about any.
- Not looked up in the literature. For laws of this kind in gravity the surface argument is known; VN5 says where.

## How to check it

    python3 -B closure_2026_12_31/LCC25_no_shared_push_in_full/check.py
    python3 -B closure_2026_12_31/LCC25_no_shared_push_in_full/check.py sabotage

The first compiles the 23 files of the proof from source, one at a time: 691 s of Lean in all and 89 s for the slowest file, on a busy machine. It asks Lean for the axioms of every theorem and of every other declaration, prints the main statements as Lean reads them, and tests itself on a hole, an axiom of one's own and a false number ([check.out](check.out)). The second does the same for the two files of T7 ([sabotage.out](sabotage.out)). Lean and Mathlib are those of `fable_independent_2026/lean_2026`; nothing is written there.

| part | file | what is in it |
|---|---|---|
| 1 to 5 | `LCC25_Stress`, `_Remainder`, `_Cube`, `_NetPush`, `_NoSharedPush` | T1 to T4 |
| 6, 15 to 17 | `_Example`, `_StretchedField`, `_EveryEnergy`, `_RoundLaws` | T5 |
| 7, 8, 19 | `_ManyFluxes`, `_BlindNumbering`, `_ManyExample` | T6 |
| 9, 23 | `_Finite`, `_Surface` | T8 (a) |
| 10 to 14 | `_Corners`, `_CornersPush`, `_CornersEnd`, `_FiniteEnergy`, `_CornersExample` | T8 (b) |
| 18, 20, 21 | `_AnyCurve`, `_Kinks`, `_ContinuousCurve` | every curve |
| 22 | `_PartlyCalm` | a satellite only partly calm |
| wrong on purpose | `_Counterexamples`, `_SlowFallOff` | T7 |

LCC25; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
