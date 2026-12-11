/-
FXG10 certificate (core Lean, no Mathlib). Lean checks the algebra behind the five arms and the word arithmetic, not
the data. Residuals in integer milli-dex. Criteria: FROZEN_CRITERIA.md sections 1-7. Information only; adopts nothing;
changes no gate word. Run: lean FXG10.lean (exit 0); lean FXG10_MUTATE.lean must fail.
-/

-- ===== Arm K: any mechanism keyed on row variables, D' = D - s(k)
-- L1 pair invariance: equal keys (equal shift s) keep the HUD-minus-partner residual difference.
theorem pair_invariance (dh dp s : Int) : (dh - s) - (dp - s) = dh - dp := by omega

-- L2 pair bound: gap dh - dp <= -g, partner kept by G10a (dp - sp <= u), shifts within a tolerance box differ by
-- at most e (sp - sh <= e). Then the HUD's new residual is at most u - g + e.
theorem pair_bound (dh dp sh sp g u e : Int) (hgap : dh - dp ≤ -g) (hp : dp - sp ≤ u) (hs : sp - sh ≤ e) :
    dh - sh ≤ u - g + e := by omega

-- equal keys: e = 0
theorem pair_bound_equal (dh dp s g u : Int) (hgap : dh - dp ≤ -g) (hp : dp - s ≤ u) : dh - s ≤ u - g := by omega

-- L3 median bound on a finite list of (new residual, pinned) rows.
def cnt {α : Type} (p : α → Bool) : List α → Nat
  | [] => 0
  | a :: l => (if p a then 1 else 0) + cnt p l

theorem count_split (line : Int) : ∀ l : List (Int × Bool),
    (∀ x, x ∈ l → x.2 = true → x.1 < line) →
    cnt (fun x => decide (line ≤ x.1)) l + cnt (fun x => x.2) l ≤ l.length
  | [], _ => by simp [cnt]
  | (v, b) :: l, h => by
    have ih := count_split line l (fun x hx => h x (List.mem_cons_of_mem _ hx))
    have ha := h (v, b) (List.Mem.head l)
    simp only [cnt, List.length_cons]
    cases b with
    | true =>
      have hlt : v < line := ha rfl
      have hn : ¬ (line ≤ v) := by omega
      simp [hn]; omega
    | false =>
      by_cases hv : line ≤ v
      · simp [hv]; omega
      · simp [hv]; omega

-- G10c's line holds on n = 105 rows iff 2 * (rows at or above the line) > n (the median of an odd list).
-- If more than half the rows are pinned below the line, the line fails.
theorem line_fails (pass pinned n : Nat) (hsplit : pass + pinned ≤ n) (hmaj : 2 * pinned > n) : ¬ (2 * pass > n) := by
  omega

theorem median_below (line : Int) (l : List (Int × Bool)) (hpin : ∀ x, x ∈ l → x.2 = true → x.1 < line)
    (hmaj : 2 * cnt (fun x => x.2) l > l.length) : ¬ (2 * cnt (fun x => decide (line ≤ x.1)) l > l.length) :=
  line_fails _ _ _ (count_split line l hpin) hmaj

-- frozen numbers (section 1), milli-dex: u = 100, line = -100. Pinned iff u + gap < line, i.e. gap < -200.
def pinnedB (gap : Int) : Bool := decide (100 + gap < -100)
theorem k3_median_gap_pinned : pinnedB (-649) = true := by decide      -- K3, both footings (median HUD)
theorem k4_median_gap_pinned : pinnedB (-639) = true := by decide      -- K4
theorem d2_k1_median_gap_pinned : pinnedB (-716) = true := by decide   -- K1 under D2 (3 r_h), canonical
-- word: EXCLUDED (0) iff pinned >= 53 of 105, else OPEN (1)
def kWord (pinned : Nat) : Nat := if 53 ≤ pinned then 0 else 1
-- frozen path (G10c rows at R_HI), canonical = alt: K1 0, K2 0, K3 96, K4 88, K5 0, K6 8 pinned
theorem frozen_words : [kWord 0, kWord 0, kWord 96, kWord 88, kWord 0, kWord 8] = [1, 1, 0, 0, 1, 1] := by decide
-- D2 path (3 r_h), canonical = alt: 94, 87, 95, 91, 77, 56 pinned: every set EXCLUDED
theorem d2_words : [kWord 94, kWord 87, kWord 95, kWord 91, kWord 77, kWord 56] = [0, 0, 0, 0, 0, 0] := by decide
theorem majority_105 : 2 * 53 > 105 ∧ ¬ (2 * 52 > 105) := by decide

-- ===== Arm N: charge conservation on the free branch
-- the gravitating cold charge inside R_out changes only by a flux: N(t) = N(0) - outflow; with no outlet, N(t) = N(0).
theorem no_outlet (N0 outflow : Int) (h : outflow = 0) : N0 - outflow = N0 := by omega
-- retention monotone: more kept charge, more predicted pull (1 + lam C, C >= 0), so a lower HUD residual.
theorem retention_monotone (l1 l2 C : Nat) (h : l1 ≤ l2) : 1000 + l1 * C ≤ 1000 + l2 * C := by
  have := Nat.mul_le_mul_right C h; omega
-- frozen run: lambda_req = 0.1648 (per mille 165) < 1000 (lambda = 1): the derived retention is above what G10c allows.
theorem retention_short : 165 < 1000 := by decide

-- ===== Arm S: the SHELL1 constraint
-- carrier split at fixed N moves no source: rho_b + (rho + (N - rho)) = rho_b + N for every split rho.
theorem carrier_split (rb N rho : Int) : rb + (rho + (N - rho)) = rb + N := by omega
-- static root in shallow wells: disc = m^2 - 2 k rho0 m + k^2 r rho0^2 (m = -Phi >= 0) is positive once
-- 2 k rho0 m < k^2 r rho0^2 (Nat, no subtraction: m^2 + A > B when B < A).
theorem shallow_root (m k r rho0 : Nat) (h : 2 * k * rho0 * m < k * k * r * rho0 * rho0) :
    2 * k * rho0 * m < m * m + k * k * r * rho0 * rho0 := by
  generalize m * m = q
  generalize 2 * k * rho0 * m = B at *
  generalize k * k * r * rho0 * rho0 = A at *
  omega

-- ===== words. G10c: PASSES (0) iff all five words hold, else FAILS (1); order [line105, all, faint, gasrich, rms].
def allTrue : List Bool → Bool
  | [] => true
  | b :: bs => b && allTrue bs
def g10c (w : List Bool) : Nat := if allTrue w then 0 else 1
theorem armN_canonical : g10c [false, true, true, true, true] = 1 := by decide
theorem armN_alt : g10c [false, false, true, true, true] = 1 := by decide
theorem armS_canonical : g10c [false, true, true, true, true] = 1 := by decide
theorem armS_alt : g10c [false, false, true, true, true] = 1 := by decide
theorem armH_both : g10c [true, false, false, false, false] = 1 := by decide
-- Arm H G10a: SPARC points' Newton median +435 milli-dex > +100: BREAKS
theorem armH_g10a_breaks : (100 : Int) < 435 := by decide
-- Arm D: stacked central -419 / -457 < -100: DOES NOT REACH
theorem armD : (-419 : Int) < -100 ∧ (-457 : Int) < -100 := by decide
-- lane: ROUTE FOUND iff some arm passes on both footings with gates kept; arm words N, S, H all FAILS, D no word,
-- K has no member. NO ROUTE.
theorem no_route : [g10c [false, true, true, true, true], g10c [false, true, true, true, true],
    g10c [true, false, false, false, false]].all (fun w => w == 1) = true := by decide
-- card: 0 PASSES, 1 FAILS, 2 NOT DECIDED, 3 NO-GO; FXG10 changes no word.
def count (c : Nat) (l : List Nat) : Nat := (l.filter (fun y => y == c)).length
def card : List Nat := [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 3]
theorem tally : (count 0 card, count 1 card, count 2 card, count 3 card) = (10, 4, 2, 1) := by decide

#print axioms count_split
#print axioms median_below
#print axioms pair_bound
#print axioms shallow_root
#print axioms retention_monotone
#print axioms frozen_words
#print axioms d2_words
#print axioms no_route
#print axioms tally
