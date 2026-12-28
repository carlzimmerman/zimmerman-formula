import LCC21_Push
/-! The identities behind the equations at one height, between plain numbers. N: clock's rate; l: length along the height; b: along the sheets; w: slope of N; k: the flux; j: the push. -/
namespace LCC21.Alg
variable {N l b w w1 w2 f f1 q q1 E1 j k J1 eps r G L U p T d T1 : ℝ}

/-- the clock's rate -/
lemma a00 (hN : N ≠ 0) (hl : l ≠ 0) (hG : G ≠ 0) (hL : L ≠ 0) (hr : r ≠ 0) {π : ℝ} (hπ : π ≠ 0) (hj : j = r * w * (1 + 2 * w1) / (l * N)) :
    -(1 / (8 * π * G)) * (((2 * b ^ 2 * q ^ 2 + b ^ 2 * q1) * (N * l) - b ^ 2 * q * (w * l + N * (E1 / (2 * l)))) / (N * l) ^ 2 + r * (((w + 2 * w * w1) * (b ^ 2 * k) + (N + w ^ 2) * J1) * N ^ 2 - (N + w ^ 2) * (b ^ 2 * k) * (2 * N * w)) / (N ^ 2) ^ 2) =
    L ^ 4 * (N * l * b ^ 2) * ((-(q * (q - 2 * (w / N))) / ((L * N) ^ 2 * (L ^ 2 * l ^ 2)) + -1 / L ^ 2 / (L * N) ^ 2) / (16 * π * G) - (2 * (j * k) - eps * j ^ 2 - 1 - w ^ 2 / N) / (8 * π * G * L ^ 2) / (2 * (L * N) ^ 2) + (r * (N + w ^ 2) * k / (4 * π * G * L ^ 2 * l * N)) * (w / N) / (L * N) ^ 2)
      + L / (8 * π * G) * (l * b ^ 2 * (1 - 2 * (q1 / l ^ 2 - q * E1 / (2 * (l ^ 2) ^ 2)) - 3 * q ^ 2 / l ^ 2 - eps * j ^ 2) - 8 * l * N ^ 2 * p) / (2 * (L * N)) + 2 * (2 * (L / (8 * π * G)) * l * N * p / L) + (L / (8 * π * G) * (l * b ^ 2 / r + 2 * J1)) * (-(r * (N + w ^ 2)) / N) / (2 * (L * N)) := by
  subst hj; field_simp; ring
/-- the length along the height -/
lemma a11 (hN : N ≠ 0) (hl : l ≠ 0) (hG : G ≠ 0) (hL : L ≠ 0) {π : ℝ} (hπ : π ≠ 0) (hj : j = r * w * (1 + 2 * w1) / (l * N)) (hq : q = w * f - w / N) (hE : N * l ^ 2 = 1 - eps * r ^ 2 * (1 + 2 * w1) ^ 2 - N ^ 2 * f ^ 2) :
    (-(q * (2 * (w / N) + q)) / (L ^ 2 * l ^ 2) ^ 2 - -1 / L ^ 2 / (L ^ 2 * l ^ 2)) / (16 * π * G) + (2 * (j * k) - eps * j ^ 2 - 1 - w ^ 2 / N) / (8 * π * G * L ^ 2) / (2 * (L ^ 2 * l ^ 2)) - j * k / (8 * π * G * L ^ 4 * l ^ 2) = 0 := by
  have : (-(q * (2 * (w / N) + q)) / (L ^ 2 * l ^ 2) ^ 2 - -1 / L ^ 2 / (L ^ 2 * l ^ 2)) / (16 * π * G) + (2 * (j * k) - eps * j ^ 2 - 1 - w ^ 2 / N) / (8 * π * G * L ^ 2) / (2 * (L ^ 2 * l ^ 2)) - j * k / (8 * π * G * L ^ 4 * l ^ 2) =
      -(w ^ 2 / (16 * π * G * L ^ 4 * l ^ 4 * N ^ 2)) * (N * l ^ 2 - (1 - eps * r ^ 2 * (1 + 2 * w1) ^ 2 - N ^ 2 * f ^ 2)) := by subst hj hq; field_simp; ring
  rw [this, hE, sub_self, mul_zero]
/-- the lengths along the sheets -/
lemma a22 (hN : N ≠ 0) (hl : l ≠ 0) (hb : b ≠ 0) (hG : G ≠ 0) (hL : L ≠ 0) {π : ℝ} (hπ : π ≠ 0) (hk : k * j = d * T * j + eps * j ^ 2) (hq : q = w * f - w / N)
    (hp : p = (w ^ 2 * f / N + w1 * f + w * f1 - w * f * E1 / (2 * l ^ 2) + q ^ 2 - l ^ 2 * (2 * d * T * j + eps * j ^ 2 - w ^ 2 / N)) / l ^ 2) :
    (((w * w * f + N * (w1 * f + w * f1)) * l - N * w * f * (E1 / (2 * l))) / l ^ 2) / (16 * π * G) =
    L ^ 4 * (N * l * b ^ 2) * ((-(q ^ 2) / (L ^ 2 * l ^ 2 * (L ^ 2 * b ^ 2)) - -1 / L ^ 2 / (L ^ 2 * b ^ 2)) / (16 * π * G) + (2 * (j * k) - eps * j ^ 2 - 1 - w ^ 2 / N) / (8 * π * G * L ^ 2) / (2 * (L ^ 2 * b ^ 2))) + 2 * (L / (8 * π * G)) * l * N * p / L * (1 / 2) ^ 2 := by
  rw [mul_comm j k, hk, hp]; field_simp; ring
/-- the push's potential -/
lemma ay (hN : N ≠ 0) (hl : l ≠ 0) (hG : G ≠ 0) (hL : L ≠ 0) (hr : r ≠ 0) {π : ℝ} (hπ : π ≠ 0) :
    -(L ^ 2 / (4 * π * G)) * (w * (b ^ 2 * k) + N * J1) = L ^ 4 * (N * l * b ^ 2) * (1 / (8 * π * G * r * L ^ 2) + -(k / (4 * π * G * L ^ 2 * l)) * (w / N)) - L / (8 * π * G) * (l * b ^ 2 / r + 2 * J1) * (L * N) := by
  field_simp; ring
/-- ALL FORCES BALANCE on what rests -/
lemma bal (hN : N ≠ 0) (hl : l ≠ 0) (hj : j = r * w * (1 + 2 * w1) / (l * N)) (hq : q = w * f - w / N) (hq1 : q1 = w1 * f + w * f1 - w1 / N + w ^ 2 / N ^ 2)
    (hE : N * l ^ 2 = 1 - eps * r ^ 2 * (1 + 2 * w1) ^ 2 - N ^ 2 * f ^ 2) (hE1 : E1 = (-(4 * (eps * r ^ 2) * (1 + 2 * w1) * w2) - 2 * N * w * f ^ 2 - 2 * N ^ 2 * f * f1 - l ^ 2 * w) / N) (hT : w * T1 = 0)
    (hk : k = d * T + eps * j)
    (hJ : J1 = 2 * b ^ 2 * q * k + b ^ 2 * (d * T1 + eps * (r * (w1 * (1 + 2 * w1) + 2 * w * w2) / (l * N) - j * (E1 / (2 * l ^ 2) + w / N))))
    (hp : p = (w ^ 2 * f / N + w1 * f + w * f1 - w * f * E1 / (2 * l ^ 2) + q ^ 2 - l ^ 2 * (2 * d * T * j + eps * j ^ 2 - w ^ 2 / N)) / l ^ 2) :
    w * ((1 + 2 * w1) * (l * b ^ 2 + 2 * r * J1) - l * b ^ 2 * (1 - 2 * (q1 / l ^ 2 - q * E1 / (2 * (l ^ 2) ^ 2)) - 3 * q ^ 2 / l ^ 2 - eps * j ^ 2) - 2 * b ^ 2 * l * p * (1 - N * f)) = 0 := by
  have : w * ((1 + 2 * w1) * (l * b ^ 2 + 2 * r * J1) - l * b ^ 2 * (1 - 2 * (q1 / l ^ 2 - q * E1 / (2 * (l ^ 2) ^ 2)) - 3 * q ^ 2 / l ^ 2 - eps * j ^ 2) - 2 * b ^ 2 * l * p * (1 - N * f)) =
      2 * b ^ 2 * w * (N ^ 2 * f * f1 * w + N * f ^ 2 * w ^ 2 + N * f * l ^ 2 * w ^ 2 + N * l ^ 2 * w1 + 4 * eps * r ^ 2 * w * w1 * w2 + 2 * eps * r ^ 2 * w * w2 - l ^ 2 * w ^ 2) / (N ^ 2 * l ^ 3) * (N * l ^ 2 - (1 - eps * r ^ 2 * (1 + 2 * w1) ^ 2 - N ^ 2 * f ^ 2))
      + 2 * r * (1 + 2 * w1) * b ^ 2 * d * (w * T1) := by
    subst hJ hp hk hE1 hj hq hq1; field_simp; ring
  rw [this, hE, hT]; ring
end LCC21.Alg
