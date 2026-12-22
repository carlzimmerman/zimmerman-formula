"""Writes BRC3_MUTATE.lean: the same proofs under altered statements. Every one must fail."""
import os; H = os.path.dirname(os.path.abspath(__file__)); s = open(os.path.join(H, "BRC3.lean")).read()
for a, b in (("ab - ∑ i ∈ s, w i * a i = 0 := by", "ab + ∑ i ∈ s, w i * a i = 0 := by"), ("|ab - ∑ i ∈ s, w i * a i| ≤ δ := by", "|ab - ∑ i ∈ s, w i * a i| ≤ δ / 2 := by"), ("(d / 2) ^ 2 / (d ^ 2 / 3) - 1 < 0", "(d / 2) ^ 2 / (d ^ 2 / 5) - 1 < 0"), ("(h : (d / 2) ^ 2 = r ^ 2 / 3) : r < d", "(h : (d / 2) ^ 2 = r ^ 2 / 5) : r < d"), ("0.552 < (2 / 3 : ℝ)", "0.553 < (2 / 3 : ℝ)"), ("1 - ε ≤ (N + t) / (N + l)", "1 - ε / 2 ≤ (N + t) / (N + l)")): assert s.count(a) == 1, a; s = s.replace(a, b)
open(os.path.join(H, "BRC3_MUTATE.lean"), "w").write(s)
