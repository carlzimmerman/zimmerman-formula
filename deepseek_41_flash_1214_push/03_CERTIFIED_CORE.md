# 03 — A certified first-principles core (Lean), 30 December 2026

**Information only; adopts nothing; moves no gate word.** kappa = 1/2, 5.41 and L\* are FITTED;
the two footings (canonical / alt) are never pooled. Cold dark energy, never a particle.

This is the new Lean work of `deepseek_41_flash_1214_push/lean/`. It is a **conditional**
first-principles core: the axioms are written out, the consequences are machine-checked, and
the gaps are listed as gaps. It is not a claim that the axioms are true and it is not a complete
theory of gravity.

What is in the Lean file `DeepSeek1214.lean`:

* 22 printed main theorems, no unproved hole;
* every theorem depends only on Lean's three standard axioms
  `[propext, Classical.choice, Quot.sound]`;
* `leanchecker` accepts the module;
* build with `python3 deepseek_41_flash_1214_push/lean/build_lean.py`.

---

## 1. The axioms, stated as postulates

These are the "first principles" I invented for this pass. They are few and they are not
hidden. Each can be killed or replaced on its own.

**A1 — the medium and its free energy.** The cold dark sector, at rest, is a one-dimensional
hard-rod (Tonks) medium with packing fraction `D ∈ (0,1)` (rod length `a0`, `D = n a0`). Its
effective free energy per rod, in units `a0²/(4πG)`, is

```
U(D) = -D - ln(1 - D),        E(D) = U'(D) = D/(1 - D).
```

`E(D)` is exactly the Tonks equation of state `p a0/(kT) = D/(1−D)` (checked in `s04`); `U`
is the Tonks excess free energy `-ln(1-D)` minus the linear term `D` (the linear term does not
change the equation of state). `U` is strictly convex, `U'' = 1/(1−D)² > 0`, and
`U = D²/2 + D³/3 + D⁴/4 + ...`.

**A2 — the coupling and the source.** At rest the medium sits at the stationary point of

```
Phi(D) = U(D) - (g/a0) D,
```

so `E(D) = g/a0`, `D = g/(a0+g)`, and the Newtonian source left over is
`g_N = g - a0 D`. Therefore

```
g_N = g²/(a0+g),   and   g = a0 E(D).
```

This is the calm-charge law at rest (the law that fits the 153 SPARC discs at
+0.027 / −0.001 dex). It is **not** the a0-line; the two kernels differ (finding F-04).

**A3 — the a0-line is a mass shell.** The a0-line `g_obs² − g_bar² = a0 g_bar` is exactly the
curve

```
g_obs = (a0/2) sinh u,        g_bar = (a0/2)(cosh u - 1),
```

i.e. the mass shell `(g_bar + a0/2)² − g_obs² = (a0/2)²` of a 1+1-dimensional special-relativistic
particle of mass `a0/2` with rapidity `u`.

**A4 — two channels.** Two independent blocks of `N` three-vectors, one of norm `√N b` and one
driven by `g`, mixed by a random orthogonal map in `3N` dimensions; the lossless readout is the
transverse excess. In the many-channel limit the measure on `t` is uniform and the readout is

```
s(g) = (3/2) ∫_0^1 sqrt(b²(1−t) + g² t) dt − b = g²/(g+b).
```

The integral identity is Lean-checked. The passage from a uniform point on `S^{3N−1}` to the
uniform `t` (a Beta(1,2) marginal) is **not** formalised here — see §4.

**A5 — the kappa normalisation.** A standard 3-vector with per-component variance `b²/3` has
`E|A| = b sqrt(8/(3π))`. If that is identified with the record's thermal step
`E|A| = c H_Λ/(2π)`, then

```
b = c H_Λ / Z,     Z = 2 sqrt(8π/3),     H_Λ² = 8π G ρ_Λ/3,
```

and therefore `b = (1/2) c sqrt(G ρ_Λ)`, i.e. `kappa = 1/2`. Both algebraic steps are Lean-checked; the thermal identification and the
Gaussian moment are postulates/inputs, not proved from an action.

---

## 2. What is machine-checked (theorem map)

All names are in namespace `Z1214` in `lean/DeepSeek1214.lean`.

| lemma / theorem | statement | reading |
|---|---|---|
| `deriv_U`, `deriv_E`, `deriv_P` | `U' = D/(1−D)`, `E' = 1/(1−D)²`, `P' = D/(1−D)²` | calculus of the medium |
| `sound_speed_sq`, `sound_speed_sq_gt_one` | `dp/dε = P'/U' = 1/(1−D) > 1` for `0<D<1` | the static medium is **superluminal** (F-06) |
| `strictConvexOn_U` | `U` is strictly convex on `(0,1)` | the stationary `D=g/(a0+g)` is the minimum |
| `deriv_cubicResidual`, `continuousOn_cubicResidual`, `odd_power_bound` | `U(D) > D²/2 + D³/3` for `0<D<1` | the `|P|³` term is forced; a smooth `|P|²` action cannot be the whole story |
| `law_from_rest`, `law_from_E` | `E(D)=g/a0 ⇔ D=g/(a0+g)` and `g−a0D = g²/(a0+g)` | the law from the balance |
| `equilibrium_iff` | `deriv (U − (g/a0)D) D = 0 ⇔ D = g/(a0+g)` | the law is the Euler–Lagrange equation of `U` |
| `a0_line_param`, `a0_line_mass_shell` | the a0-line is `(a0/2) sinh u, (a0/2)(cosh u−1)`; mass shell | the geometry of the a0-line |
| `mixing_integral` | `(3/2)∫₀¹ sqrt(b²(1−t)+g²t) dt − b = g²/(g+b)` | exact two-channel readout |
| `block_lower`, `no_single_flip_lowers`, `greedy_counterexample` | 4 sites, `H1=(0,−3,−3,0)`, `J=2`: block energy `−2` vs all-0 `0`; every single flip `≥1` | greedy T4 is not a variational rule (D-05) |
| `gN_ratio`, `tendsto_gN_ratio` | `g_N/g = (1−eps) − a0/(a0+g) → 1−eps` | eps renormalises `G` by `1/(1−eps)` (F-05) |
| `a0_from_friedmann`, `kappa_half_from_moment` | `cH/Z = (1/2)c√(Gρ)`; moment `b√(8/(3π)) = H/(2π) ⇒ b = cH/Z` | `kappa=1/2` is the `Z` normalisation plus the moment (conditional) |

22 printed main theorems; 22 on the three standard axioms; `leanchecker` pass.

The finite counterexample is worth stating in words: take four sites with fields
`H1 = (0,−3,−3,0)` and interface cost `J=2`. The all-0 state has energy 0. The middle block
sites 1 and 2 set to 1 has energy `−6 + 2J = −2`, lower. Every single-site flip from all-0
costs at least `−3 + 2J = +1 > 0`. So a strict single-bit descent never leaves all-0, yet the
ground state is the block. This is the arithmetic reason the record's T4 "a bit goes where the
height falls" cannot be the right assignment rule.

---

## 3. What this changes, in one page

1. **The rest law now has a one-function variational derivation.** Not a list of 15 punch
   items and 11 hand numbers: one convex `U(D)`, one coupling `a0`, one stationarity condition.
   The law `g_N = g²/(a0+g)` is the Euler–Lagrange equation `U'(D)=g/a0` with `g_N=g−a0D`.
2. **The odd-power term is not optional.** `U(D) > D²/2 + D³/3` for all `D∈(0,1)`: the `|P|³`
   that the record's smooth-action test forbids is present in the Tonks medium, so either the
   medium is non-smooth in `|P|²` or the action is not the whole story.
3. **The medium is necessarily superluminal.** `c_s²/c² = 1/(1−D) = 1+g/a0 > 1`. This is now a
   theorem about the medium, not a numerical worry: a causal completion must be a different
   phase, a preferred foliation (khronon/Lifshitz), or a gapped mode (D-13), not this static
   fluid.
4. **The a0-line is a mass shell, and the calm-charge law is a different kernel.** The exact
   hyperbola identity is Lean-checked; the `a0-line` and the `simple-mu` kernel must not be
   interchanged (F-04; `s01`).
5. **The two-channel readout integral is exact.** The law is the many-channel statistical
   identity; the finite-N version gives two scales `a_high/a_deep = 1−1/(3N)` (s05/s09), a
   question for data, not a claim.
6. **`kappa = 1/2` is one normalisation convention plus a moment.** `Z = 2√(8π/3)` and
   `H² = 8πGρ/3` turn `a0 = cH/Z` into `(1/2)c√(Gρ)`. The remaining content is the thermal
   identification `E|A| = cH/(2π)`; until that is derived, `kappa` is still conditional.
7. **The joining rule is a global problem.** The four-site counterexample kills strict greedy
   single-bit descent; the ground state is a block. This is Door D-05, now with a Lean-checked
   minimal witness.

---

## 4. What is not certified — the actual gaps

* **A1 is a postulate, not a derivation.** I have not derived a 1D hard-rod medium from a
  covariant action, nor the rod length `a0`, nor `D0 = 2/27`. The Tonks equation of state is a
  match of formulas (`s04`), not a first-principles derivation.
* **A4's concentration step is not formalised.** The integral is proved; the fact that a
  uniform point on `S^{3N−1}` gives a `Beta(1,2)`-distributed `t` (hence the uniform measure on
  `[0,1]`) is a finite-dimensional probability theorem still to do. The finite-N ratio
  `1−1/(3N)` is also not formalised.
* **A5's thermal identification is not derived.** `E|A| = cH_Λ/(2π)` is the record's step;
  the Gaussian moment `b√(8/(3π))` is an elementary 3D Gaussian integral not yet in Lean.
  Therefore `kappa = 1/2` is a conditional algebraic identity, not a prediction.
* **The causal completion is absent.** `c_s > 1` is a no-go for this static medium. No
  covariant, stable completion is given here.
* **The data-side failures are untouched.** Clusters, slow gas-rich dwarfs, the far printed
  light: no Lean theorem can close them; they need data or a different model.
* **5.41 and L\* are not touched.** They remain fitted; nothing in this core fixes them.
* **The record's own NCC1 spine** (the action at rest) is a separate Lean library; this core
  has not imported it. The two should be joined in one build before the phrase "certified
  theory" is used without a qualifier.

---

## 5. Next Lean targets, in order

1. **Beta marginal from the sphere.** Prove: for a uniform point on `S^{3N−1}`, the squared
   norm of the first two coordinates divided by the total has a `Beta(1, 3N/2 − 1)` law; hence
   `t` is uniform in the limit. This turns A4 into a genuine derivation of the law from two
   blocks.
2. **Tonks partition function.** Prove the finite-`N` 1D hard-rod configurational integral
   gives `U` in the thermodynamic limit; then A1 is a theorem from statistical mechanics.
3. **Import NCC1** and prove `DeepSeek1214.law_from_rest` and NCC1's `law_iff_equal` in one
   build, so the action-at-rest and the medium-at-rest are one chain.
4. **Gaussian moment in Lean.** Prove `E|A| = b√(8/(3π))` from the 3D Gaussian integral.
5. **A causal modification.** Formalise a dispersion relation with a new mode and check that it
   uses the same `U`; this is the first step to a covariant version.
6. **A number from the axioms.** Derive `5.41`, `D0=2/27` or `16π` from A1/A5, or show none
   follows (a Lean-checked no-go would also be progress).

---

## 6. Build and evidence

```bash
python3 deepseek_41_flash_1214_push/lean/build_lean.py
```

Expected output:

```
compile DeepSeek1214.lean: exit 0, 'sorry' in source 0
axioms: 22 theorems printed, 22 on the three standard axioms
...
leanchecker DeepSeek1214: exit 0
ACCEPTED: certified core
```

The file `lean/check_axioms.lean` lists the 22 theorems and `lean/build/axioms.out` holds the
printed axiom lines. Nothing outside `deepseek_41_flash_1214_push/` was written.

Termination line: deepseek_41_flash_1214_push; information only; adopts nothing; moves no gate
word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
