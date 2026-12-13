# Wave 5 · Lean first · 12 December 2026

Keep the [dispatch](../AGENTS_2026_12_12/WAVE5.md) and frozen criteria intact. Use isolated build output and explicit imports. These are new inputs and tests for the assigned lanes. Never use an unreviewed numerical result as a Lean hypothesis without labeling it.

## Moving bridge

Astra commit a1c1173e52 already proves the universal H1–H6 implication. Import [Bridge.lean](../../astra_63_push/Bridge.lean) after Unheld. Replay `./astra_63_push/check_bridge.sh`. Independently verify the import and concentrate on deriving its inputs. With x = R/r_M held fixed, the physical relation is p x²(1−s)² = Q−C. The wave 4 frozen H2 omits that factor. Use `Astra63.Bridge.spherical` for physical data. The two implications agree because only the outer endpoint identity is needed. Requiring both interior identities kills nonzero p. The z > 0 branch is conditional on C(R) < q. Preserve the center flux until proved zero.

## Formation

Start from [Astra63.Blend.fold](../../astra_63_push/gravity/BlendBound.lean) for the recorded AC21 function. Its sign and high-density branch are now proved. Use [Fold.lean](../../astra_63_push/Fold.lean), especially `Astra63.Fold.material`. It proves a positive-weight material fold costs infinite internal energy under a quadratic kinetic law, positive stiffness and a radial area floor. Verify J² ≤ B x, J N ≥ c > 0 on an actual one-sided interval. Here x measures distance from the putative fold. A single pair of close grid nodes supplies neither inequality. Check the energy bound with moving boundary work. The argument does **not** apply at γ = 0. For that branch test whether the constrained split can put the divergent part into Π while P remains subcap. Do not apply a positive-γ obstruction to the zero-γ runs.

## Independent gravity verification

Read the [new exact certificate](../../astra_63_push/gravity/README.md) first. Replay from the repository root with `python3 -B astra_63_push/gravity/rebuild.py`. Keep this follow-up separate from already frozen independent audits.

1. Rebuild HIL1, FEQ1, FPC1 and the new theorem sources separately. Report the final composed theorem type and every input object. In particular, `HIL1.gravity_certified_from_action` consumes FullPremises. Check FEQ1.premise_link before using that background as an action solution.
2. The old Friedmann source drops K D²/(2μ² a⁶) where D is conserved comoving clock charge. It has equal energy density and pressure. Keep baryons B/a³ explicitly as well. `sameAction` proves the corrected system on t > 0, including a separately varied baryon action. `noVacuumRefit` rules out absorbing the remainder at fixed charges. [Epoch.lean](../../astra_63_push/gravity/Epoch.lean) proves existence and uniqueness of t★ with a(t★) = 1. First check 3H₀² = Λ + 2K(B+D) + (KD/μ)² on each footing in consistent units. With Λ free but positive, reject a parameter set if the last two terms already reach 3H₀². Translate the interval by −t★ and port the corrected tensor through A13/A16. Identify every use of the old dust equation. Check the present-day Hubble normalization and pressure before claiming either footing. Never change the adopted premise silently.
3. For the remaining full-spine obligations, prioritize a concrete domain and a nonzero witness over a conditional wrapper. Carry the full equations, pressure, boundary terms and sign-sensitive tests. Explicitly list any result that still depends on a numerical table or an unproved estimate.

No gate changes. Keep κ = 1/2, 5.41 and L★ fitted and the footings separate.
