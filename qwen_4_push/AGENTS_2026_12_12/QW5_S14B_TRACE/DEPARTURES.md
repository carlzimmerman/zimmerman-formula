# QW5_S14B_TRACE — DEPARTURES

Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED;
footings never pooled. Criteria `FROZEN_CRITERIA.md` (`044d4078be`) are not edited; the
departures are recorded here, as §5 of the criteria requires.

## D1 — O2 (`HasWeakGradient`) is withdrawn as stated: the frozen identity omits the inner-face term

**Frozen (§2(4), §4 N2).** For every `w ∈ W`, every core test `φ` and every `j`,
`∫_Ω (J w) ∂_j φ = −∫_Ω (Gr w)_j φ`.

**What is proved.** For core `u, φ` and every `j` (`S14bT_Close.lean`):

```
∫_Ω u ∂_j φ = −∫_Ω ∂_j u φ − ∫_{closedBall 0 a} ∂_j (u φ)      (core_ibp_inner_term)
```

and the frozen identity, if it held for all core pairs, would force
`∫_{closedBall 0 a} ∂_j (u φ) = 0` for all core pairs
(`frozen_identity_imp_inner_term_zero`).

**Why the frozen form cannot hold.** The extra term is the inner-face boundary term. By the
divergence theorem on the inner ball it equals `∫_{sphere 0 a} u φ n_j dS` with `n = x/a`. For
`a = 1, b = 2`, a core pair that is a nonnegative bump centred at a point `p` of the inner
sphere with `p₁ > 0` gives `u φ > 0` on a relatively open patch of the sphere where `n₁ > 0`,
hence a strictly positive flux in direction `j = 1`; the frozen identity would require it to be
zero. (For radially symmetric pairs the flux vanishes, which is why the shell's radial model
does not show the failure.) The free inner face of QW4_S14B_DOMAIN C6 is exactly what puts the
term there.

**Consequence.** N2 `HasWeakGradient` is withdrawn as a claim about the free-inner-face domain.
The corrected statement at the core level is `core_ibp_inner_term` (PROVED). The `W`-level form
requires the inner-face trace on `W` and is residual R2 of `REPORT.md`. The record's chain
`chain_of_dense_form_domain` does not consume the identity, so it is unaffected.

## D2 — the criteria's remark that the record's chain "consumes exactly (1)–(4)" is not exact

`SPINE4.S14b.chain_of_dense_form_domain` consumes `Gr` (isometry), `J` (injective, dense range)
and the two quadratic identities of the medium; it does not consume §2(4) (the weak-gradient
identity). This does not affect any claim of the lane; it is recorded because the report quotes
the chain and because D1 would otherwise appear to threaten it. The chain's actual requirement
on this lane's `W` is R1 (injectivity and dense range of `J`), which is not yet proved.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
