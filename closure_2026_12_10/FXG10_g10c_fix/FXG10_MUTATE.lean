/-
FXG10 MUTATE twin: planted false claims; this file must FAIL to compile (exit 1), one error per mutant.
M1: L2 without the partner bound (G10a dropped): the HUD bound no longer follows.
M2: L3 with "at least half" pinned (2 * pinned >= n) on an even list: the line need not fail.
M3: K3 word claimed OPEN at 96 pinned.
-/
theorem m1_pair_bound_no_partner (dh dp sh sp g u e : Int) (hgap : dh - dp ≤ -g) (hs : sp - sh ≤ e) :
    dh - sh ≤ u - g + e := by omega
theorem m2_half_not_majority (pass pinned n : Nat) (hsplit : pass + pinned ≤ n) (hmaj : 2 * pinned ≥ n) :
    ¬ (2 * pass ≥ n) := by omega
def kWord (pinned : Nat) : Nat := if 53 ≤ pinned then 0 else 1
theorem m3_k3_open : kWord 96 = 1 := by decide
