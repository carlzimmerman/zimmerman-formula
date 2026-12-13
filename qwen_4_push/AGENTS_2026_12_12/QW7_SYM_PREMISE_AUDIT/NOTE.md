# QW7_SYM_PREMISE_AUDIT — the master certificate's premise (N2) is empty

`TheoryOfGravity.certified` (QW6_MASTER_CERT, 86b1dc83d7) lists `SymmetriserExists` as a
pending physics premise. As defined there it is

    ∃ k1 k2 : ℚ, ∃ H : Matrix (Fin 2) (Fin 2) ℚ, k1 ≠ 0 ∧ k2 ≠ 0 ∧ ∀ x ≠ 0, 0 < xᵀ H x

It names no symbol, no field equation and no link between k1, k2 and H. `SymTriv.lean`
proves it with k1 = k2 = 1 and H = the identity, under exactly
[propext, Classical.choice, Quot.sound], 0 sorry (`symtriv_build.out`).

Consequences, stated plainly:
1. (N2) is not "pending": it is a free theorem that carries no physics. The J_FORM lane's
   actual result (symmetriser impossible on the full symbol; constructed only on C^4/ker G)
   is not what (N2) states.
2. (N2), (N3) and `hshare` are consumed by none of the 25 conjuncts (REPORT §1). The master
   theorem is therefore the 25 component theorems side by side; its printed physics premises
   do not enter any conclusion.
3. A faithful (N2) must quantify over the frozen principal symbol of the moving system and
   require H to symmetrise it (H·A symmetric, H positive definite). That statement is false on
   the full symbol by J_FORM's own theorem, so a full-symbol certificate cannot be closed as
   the system is frozen.

Fixed-chain rule of the wave: kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
