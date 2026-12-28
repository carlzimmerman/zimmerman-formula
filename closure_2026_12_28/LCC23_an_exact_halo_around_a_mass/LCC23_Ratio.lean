import LCC23_Law
/-! MATTER WHOSE REST MASS IS L TIMES ITS CHARGE, held up by the push: what the balance says at each size, and the slopes. X = Z/L is the pull, Z the push, both in units of a0; t the area radius in units of 1/a0. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC23
open LCC1 LCC2 LCC3 LCC13 LCC21 LCC22

/-- the pull less L times the flux, at the push Z; and its slope -/
noncomputable def sg (e L Z : ℝ) : ℝ := Z / L - L * Op e Z
noncomputable def sl (e L Z : ℝ) : ℝ := 1 / L - L * Oq e Z
noncomputable def disk (e L s : ℝ) : ℝ := (L ^ 2 - (1 - L ^ 2 * e) + L * s) ^ 2 + 4 * (1 - L ^ 2 * e) * (L * s)
/-- the push at a given value of sg -/
noncomputable def Eo (e L s : ℝ) : ℝ := (L ^ 2 - (1 - L ^ 2 * e) + L * s + √(disk e L s)) / (2 * (1 - L ^ 2 * e))
section
variable {e L Z s : ℝ} (hL : 0 < L) (hk : 0 < 1 - L ^ 2 * e)
include hL in
lemma sg_eq (h : 0 ≤ Z) : (1 + Z) * (L * sg e L Z) = (1 - L ^ 2 * e) * Z ^ 2 - (L ^ 2 - (1 - L ^ 2 * e)) * Z := by
  have := hL.ne'; have : 1 + Z ≠ 0 := by positivity
  unfold sg Op; field_simp; ring
include hL hk
lemma Eo_lo (h : 0 ≤ Z) (a : sg e L Z ≤ s) : Z ≤ Eo e L s := by
  have g := sg_eq (e := e) hL h
  have b : (1 + Z) * (L * sg e L Z) ≤ (1 + Z) * (L * s) := by gcongr
  unfold Eo disk; rw [le_div_iff₀ (by positivity)]
  generalize L * s = m at *
  have c : (Z * (2 * (1 - L ^ 2 * e)) - (L ^ 2 - (1 - L ^ 2 * e) + m)) ^ 2 ≤ (L ^ 2 - (1 - L ^ 2 * e) + m) ^ 2 + 4 * (1 - L ^ 2 * e) * m := by
    rw [g] at b; generalize 1 - L ^ 2 * e = k at *; nlinarith
  have := (le_abs_self _).trans (Real.abs_le_sqrt c)
  linarith
lemma Eo_hi (h : 0 ≤ Z) (a : s ≤ sg e L Z) (r : L ^ 2 ≤ (1 - L ^ 2 * e) * (1 + Z) ^ 2) : Eo e L s ≤ Z := by
  have g := sg_eq (e := e) hL h
  have b : (1 + Z) * (L * s) ≤ (1 + Z) * (L * sg e L Z) := by gcongr
  have b' : L * s ≤ L * sg e L Z := by gcongr
  unfold Eo disk; rw [div_le_iff₀ (by positivity)]
  generalize L * s = m at *; generalize L * sg e L Z = m' at *
  have c : (L ^ 2 - (1 - L ^ 2 * e) + m) ^ 2 + 4 * (1 - L ^ 2 * e) * m ≤ (Z * (2 * (1 - L ^ 2 * e)) - (L ^ 2 - (1 - L ^ 2 * e) + m)) ^ 2 := by
    rw [g] at b; generalize 1 - L ^ 2 * e = k at *; nlinarith
  have q : 0 ≤ Z * (2 * (1 - L ^ 2 * e)) - (L ^ 2 - (1 - L ^ 2 * e) + m) := by
    have : 0 ≤ (1 + Z) * (Z * (2 * (1 - L ^ 2 * e)) - (L ^ 2 - (1 - L ^ 2 * e) + m')) := by
      rw [mul_sub, mul_add (1 + Z), g]; nlinarith
    have := nonneg_of_mul_nonneg_right this (by positivity); linarith
  have := Real.sqrt_le_iff.2 ⟨q, c⟩
  linarith
lemma Eo_sg (h : 0 ≤ Z) (r : L ^ 2 ≤ (1 - L ^ 2 * e) * (1 + Z) ^ 2) : Eo e L (sg e L Z) = Z := le_antisymm (Eo_hi hL hk h le_rfl r) (Eo_lo hL hk h le_rfl)
omit hL in
/-- the square that Eo solves -/
lemma Eo_sq (hd : 0 ≤ disk e L s) : (1 - L ^ 2 * e) * Eo e L s ^ 2 - (L ^ 2 - (1 - L ^ 2 * e) + L * s) * Eo e L s - L * s = 0 ∧ √(disk e L s) = 2 * (1 - L ^ 2 * e) * Eo e L s - (L ^ 2 - (1 - L ^ 2 * e) + L * s) := by
  have r := Real.sq_sqrt hd
  have k := hk.ne'
  have b : √(disk e L s) = 2 * (1 - L ^ 2 * e) * Eo e L s - (L ^ 2 - (1 - L ^ 2 * e) + L * s) := by unfold Eo; field_simp; ring
  refine ⟨?_, b⟩
  rw [b] at r; unfold disk at r
  refine (mul_eq_zero.1 (?_ : (4 * (1 - L ^ 2 * e)) * _ = 0)).resolve_left (by positivity)
  linear_combination r
lemma sg_Eo (hd : 0 ≤ disk e L s) (h : 0 ≤ Eo e L s) : sg e L (Eo e L s) = s := by
  have g := sg_eq (e := e) hL h; have q := (Eo_sq hk hd).1
  have : (1 + Eo e L s) * L * (sg e L (Eo e L s) - s) = 0 := by linear_combination g + q
  exact sub_eq_zero.1 ((mul_eq_zero.1 this).resolve_left (by positivity))
lemma sl_eq (hd : 0 ≤ disk e L s) (h : 0 ≤ Eo e L s) : sl e L (Eo e L s) * (L * (1 + Eo e L s)) = √(disk e L s) := by
  obtain ⟨q, b⟩ := Eo_sq hk hd
  rw [b]
  have := hL.ne'; have o : 1 + Eo e L s ≠ 0 := by positivity
  refine mul_right_cancel₀ o ?_
  unfold sl Oq
  generalize Eo e L s = Z at *
  field_simp
  linear_combination -q
lemma Eo_D (hd : 0 < disk e L s) (h : 0 ≤ Eo e L s) : HasDerivAt (Eo e L) (1 / sl e L (Eo e L s)) s := by
  have i := (hasDerivAt_id s).const_mul L
  have a := i.const_add (L ^ 2 - (1 - L ^ 2 * e))
  have b := ((a.fun_pow 2).fun_add (i.const_mul (4 * (1 - L ^ 2 * e)))).sqrt (by simp only [id_eq]; exact hd.ne')
  refine HasDerivAt.congr_deriv (f := Eo e L) ((a.fun_add b).div_const (2 * (1 - L ^ 2 * e))) ?_
  have r := Real.sqrt_pos.2 hd
  have q := sl_eq hL hk hd.le h; have z := (Eo_sq hk hd.le).2
  have o : 0 < 1 + Eo e L s := by positivity
  have p : 0 < sl e L (Eo e L s) := pos_of_mul_pos_left (by rw [q]; exact r) (by positivity)
  have w : 1 / sl e L (Eo e L s) = L * (1 + Eo e L s) / √(disk e L s) := by rw [div_eq_div_iff p.ne' r.ne', one_mul, ← q]; ring
  rw [w]
  simp only [id_eq]
  change (L * 1 + _ / (2 * √(disk e L s))) / _ = _
  have r' := r.ne'; have k := hk.ne'
  rw [add_div' _ _ _ (by positivity), div_div, div_eq_div_iff (by positivity) (by positivity)]
  push_cast
  rw [z]; ring
omit hL hk in
lemma Eo_cd (hd : 0 < disk e L s) : ContDiffAt ℝ 1 (Eo e L) s := by
  have a : ContDiffAt ℝ 1 (fun s => √(disk e L s)) s := ContDiffAt.sqrt (by unfold disk; fun_prop) hd.ne'
  unfold Eo; exact ContDiffAt.div_const (ContDiffAt.add (by fun_prop) a) _
end

/-! ### the fields at a size -/
/-- the store of the push; twice the stress across less that along; the slope S = dr/dt written with the pull and the store; the matter's charge -/
noncomputable def Wz (d e Z : ℝ) : ℝ := st d e (Op e Z)
noncomputable def Jz (d e L Z : ℝ) : ℝ := 2 * Z * Op e Z - 2 * Wz d e Z - (Z / L) ^ 2
noncomputable def Hz (d e L t Z : ℝ) : ℝ := √(1 + t ^ 2 * ((Z / L) ^ 2 - 2 * Wz d e Z))
noncomputable def Sz (d e L t Z : ℝ) : ℝ := Hz d e L t Z - t * (Z / L)
noncomputable def qz (d e L t Z : ℝ) : ℝ := (2 / L * (Z / (1 + Z)) ^ 2 + t * (Oq e Z * (Jz d e L Z / Sz d e L t Z))) / sl e L Z
noncomputable def Gz (d e L : ℝ) (q : ℝ × ℝ) : ℝ := Jz d e L (Eo e L q.2) / Sz d e L q.1 (Eo e L q.2)
/-- the bounds within which all matter here lies -/
structure Fine (d e L t Z : ℝ) : Prop where
  t0 : 0 ≤ t
  t1 : t ≤ d ^ 2 / 100
  L0 : 0 < L
  L2 : L ≤ 2
  k : 0 < 1 - L ^ 2 * e
  g : L ^ 2 < (1 - L ^ 2 * e) * (1 + Z) ^ 2
  Z0 : 0 < Z
  law : d * (1 + Z) ≤ Z
  Z3 : Z ≤ 33 / 10
  X2 : Z / L ≤ 33 / 20
section
variable {d e L t Z : ℝ} (n : Nums e d)
include n
lemma e_small : e ≤ 1 / 64 := by linarith [n.ed, n.d1]
lemma t_small {t : ℝ} (h : t ≤ d ^ 2 / 100) : t ≤ 1 / 6400 := by have := n.d0; have := n.d1; nlinarith
lemma Op_le (h0 : 0 ≤ Z) (h : Z ≤ 33 / 10) : Op e Z ≤ 82 / 100 := by
  have a : Z / (1 + Z) ≤ 33 / 43 := by rw [div_le_div_iff₀ (by linarith) (by norm_num)]; linarith
  have b : e * Z ≤ 1 / 64 * (33 / 10) := mul_le_mul (e_small n) h h0 (by norm_num)
  unfold Op; linarith
variable (f : Fine d e L t Z)
include f
lemma W_bd : 0 ≤ Wz d e Z ∧ Wz d e Z ≤ Z * Op e Z := by
  have o := Op_pos n f.Z0.le
  have := st_le n o; rw [push_law n f.Z0.le f.law] at this
  exact ⟨st_nn n o, by unfold Wz; linarith⟩
lemma ZO_bd : Z * Op e Z ≤ 2706 / 1000 := by
  have := mul_le_mul f.Z3 (Op_le n f.Z0.le f.Z3) (Op_pos n f.Z0.le) (by norm_num); linarith
omit n in
lemma X_sq : 0 ≤ Z / L ∧ (Z / L) ^ 2 ≤ 1089 / 400 := by
  have x0 : 0 ≤ Z / L := (div_pos f.Z0 f.L0).le
  exact ⟨x0, by have := pow_le_pow_left₀ x0 f.X2 2; linarith⟩
lemma J_bd : |Jz d e L Z| ≤ 5412 / 1000 := by
  obtain ⟨a, b⟩ := W_bd n f; have c := ZO_bd n f; obtain ⟨-, x⟩ := X_sq f
  have := sq_nonneg (Z / L)
  unfold Jz; rw [abs_le]; constructor <;> nlinarith
lemma H_sq : 0 < 1 + t ^ 2 * ((Z / L) ^ 2 - 2 * Wz d e Z) ∧ 1 - t ≤ Hz d e L t Z ∧ Hz d e L t Z ≤ 1 + t * (Z / L) := by
  obtain ⟨a, b⟩ := W_bd n f; have c := ZO_bd n f; obtain ⟨x0, x⟩ := X_sq f
  have t0 := f.t0; have t1 := t_small n f.t1
  have q := sq_nonneg (Z / L)
  have u : (1 - t) ^ 2 ≤ 1 + t ^ 2 * ((Z / L) ^ 2 - 2 * Wz d e Z) := by nlinarith [mul_nonneg t0 t0, mul_nonneg (mul_nonneg t0 t0) q, mul_nonneg (mul_nonneg t0 t0) a]
  refine ⟨lt_of_lt_of_le (by nlinarith) u, Real.le_sqrt_of_sq_le u, ?_⟩
  refine Real.sqrt_le_iff.2 ⟨by positivity, ?_⟩
  nlinarith [mul_nonneg t0 x0, mul_nonneg (mul_nonneg t0 t0) a]
lemma S_bd : 99 / 100 ≤ Sz d e L t Z ∧ Sz d e L t Z ≤ 1 := by
  obtain ⟨-, a, b⟩ := H_sq n f
  have t1 := t_small n f.t1
  have := mul_le_mul_of_nonneg_left f.X2 f.t0
  unfold Sz; constructor <;> linarith
lemma JS_bd : |Jz d e L Z / Sz d e L t Z| ≤ 6 := by
  have s := (S_bd n f).1; have s0 : 0 < Sz d e L t Z := by linarith
  rw [abs_div, abs_of_pos s0, div_le_iff₀ s0]; linarith [J_bd n f]
/-- the first relation -/
lemma one_z : Sz d e L t Z ^ 2 + 2 * Sz d e L t Z * t * (Z / L) + 2 * t ^ 2 * st d e (Op e Z) = 1 := by
  have r := Real.sq_sqrt (H_sq n f).1.le
  have h : Hz d e L t Z ^ 2 = 1 + t ^ 2 * ((Z / L) ^ 2 - 2 * Wz d e Z) := r
  unfold Sz; unfold Wz at h; linear_combination h
omit n in
lemma sl_pos : 0 < sl e L Z := by
  have L0 := f.L0; have Z0 := f.Z0
  have : sl e L Z = ((1 - L ^ 2 * e) * (1 + Z) ^ 2 - L ^ 2) / (L * (1 + Z) ^ 2) := by unfold sl Oq; field_simp; ring
  rw [this]; exact div_pos (sub_pos.2 f.g) (by positivity)
/-- the charge is above zero -/
lemma q_pos : 0 < qz d e L t Z := by
  have L0 := f.L0; have Z0 := f.Z0; have d0 := n.d0
  refine div_pos ?_ (sl_pos f)
  have a : d ≤ Z / (1 + Z) := by rw [le_div_iff₀ (by linarith)]; exact f.law
  have a2 := pow_le_pow_left₀ d0.le a 2
  have b : 1 ≤ 2 / L := by rw [le_div_iff₀ L0]; linarith [f.L2]
  have o : Oq e Z ≤ 65 / 64 := by
    have : 1 / (1 + Z) ^ 2 ≤ 1 := by rw [div_le_one (by positivity)]; nlinarith
    unfold Oq; linarith [e_small n]
  have o0 := Oq_pos n Z0.le
  have j := abs_le.1 (JS_bd n f)
  have c : -(65 / 64 * 6) ≤ Oq e Z * (Jz d e L Z / Sz d e L t Z) := by nlinarith
  have q : d ^ 2 ≤ 2 / L * (Z / (1 + Z)) ^ 2 := by nlinarith [sq_nonneg (Z / (1 + Z))]
  have := mul_le_mul_of_nonneg_left c f.t0
  have := f.t1; have := f.t0
  nlinarith [pow_pos d0 2]
/-- THE SLOPES, when Z moves with the size as the equation asks: they give matter of ratio L -/
theorem slopes_z {Zf : ℝ → ℝ} {z' : ℝ} (hf : Zf t = Z) (t0 : 0 < t) (hz : HasDerivAt Zf z' t) (hs : sl e L Z * z' = Jz d e L Z / Sz d e L t Z - 2 * sg e L Z / t) :
    ∃ S' X' O', HasDerivAt (fun t => Sz d e L t (Zf t)) S' t ∧ HasDerivAt (fun t => Zf t / L) X' t ∧ HasDerivAt (fun t => Op e (Zf t)) O' t ∧ Z / L - S' = L * qz d e L t Z ∧ 2 * Op e Z + t * O' = qz d e L t Z := by
  subst hf
  have Z0 := f.Z0; have L0 := f.L0
  have dX := hz.div_const L
  have dO : HasDerivAt (fun t => Op e (Zf t)) (Oq e (Zf t) * z') t := HasDerivAt.comp (h₂ := Op e) t (Op_D e Z0.le) hz
  have dW : HasDerivAt (fun t => Wz d e (Zf t)) (Zf t * (Oq e (Zf t) * z')) t := by
    have := HasDerivAt.comp (h₂ := st d e) t (st_D n _) dO; rwa [push_law n Z0.le f.law] at this
  have dI := (((hasDerivAt_id t).fun_pow 2).fun_mul ((dX.fun_pow 2).fun_sub (dW.const_mul 2))).const_add 1
  obtain ⟨H0, hl, -⟩ := H_sq n f
  have dH := dI.sqrt (by simp only [id_eq]; exact H0.ne')
  have dS := dH.fun_sub ((hasDerivAt_id t).fun_mul dX)
  have s0 : Sz d e L t (Zf t) ≠ 0 := by have := (S_bd n f).1; intro h; rw [h] at this; norm_num at this
  have h0 : Hz d e L t (Zf t) ≠ 0 := by have := t_small n f.t1; intro h; rw [h] at hl; linarith
  have l0 := (sl_pos f).ne'
  have key : sl e L (Zf t) * (2 * Op e (Zf t) + t * (Oq e (Zf t) * z')) = 2 / L * (Zf t / (1 + Zf t)) ^ 2 + t * (Oq e (Zf t) * (Jz d e L (Zf t) / Sz d e L t (Zf t))) := by
    have a : t * (sl e L (Zf t) * z') = t * (Jz d e L (Zf t) / Sz d e L t (Zf t)) - 2 * sg e L (Zf t) := by rw [hs]; field_simp
    have b : 2 * Op e (Zf t) * sl e L (Zf t) - 2 * sg e L (Zf t) * Oq e (Zf t) = 2 / L * (Zf t / (1 + Zf t)) ^ 2 := by
      have := L0.ne'; have : 1 + Zf t ≠ 0 := by positivity
      unfold sl sg Oq Op; field_simp; ring
    linear_combination (Oq e (Zf t)) * a + b
  have fin : 2 * Op e (Zf t) + t * (Oq e (Zf t) * z') = qz d e L t (Zf t) := by unfold qz; rw [eq_div_iff l0, ← key]; ring
  refine ⟨_, _, _, dS, dX, dO, ?_, fin⟩
  rw [← fin]
  change Zf t / L - (_ / (2 * Hz d e L t (Zf t)) - _) = _
  simp only [id_eq]
  have j : 2 * Zf t * Op e (Zf t) - 2 * Wz d e (Zf t) - (Zf t / L) ^ 2 = Jz d e L (Zf t) := rfl
  have hh : Hz d e L t (Zf t) = Sz d e L t (Zf t) + t * (Zf t / L) := by unfold Sz; ring
  have ss : sg e L (Zf t) = Zf t / L - L * Op e (Zf t) := rfl
  have ll : sl e L (Zf t) = 1 / L - L * Oq e (Zf t) := rfl
  rw [ss, ll] at hs
  rw [hh] at h0 ⊢
  generalize Sz d e L t (Zf t) = S0 at *; generalize Op e (Zf t) = O0 at *; generalize Oq e (Zf t) = O1 at *; generalize Wz d e (Zf t) = W0 at *; generalize Jz d e L (Zf t) = J0 at *
  generalize Zf t = Zv at *
  have L1 := L0.ne'; have t1 := t0.ne'
  have hs' : t * z' * (1 - L ^ 2 * O1) * S0 = L * t * J0 - 2 * (Zv - L ^ 2 * O0) * S0 := by field_simp at hs; linear_combination hs
  have hN : (S0 + t * (Zv / L)) * L = S0 * L + t * Zv := by field_simp
  have hN0 : S0 * L + t * Zv ≠ 0 := by rw [← hN]; exact mul_ne_zero h0 L1
  have key2 : (2 * t * ((Zv / L) ^ 2 - 2 * W0) + t ^ 2 * (2 * (Zv / L) * (z' / L) - 2 * (Zv * (O1 * z')))) / (2 * (S0 + t * (Zv / L))) = t * J0 / S0 := by
    rw [div_eq_div_iff (mul_ne_zero two_ne_zero h0) s0, ← j]
    have : t * z' * (1 - L ^ 2 * O1) * S0 = L * t * (2 * Zv * O0 - 2 * W0 - (Zv / L) ^ 2) - 2 * (Zv - L ^ 2 * O0) * S0 := by rw [j]; exact hs'
    field_simp at this ⊢
    linear_combination Zv * this
  have e1 : (2 : ℕ) * t ^ (2 - 1) * 1 * ((Zv / L) ^ 2 - 2 * W0) + t ^ 2 * ((2 : ℕ) * (Zv / L) ^ (2 - 1) * (z' / L) - 2 * (Zv * (O1 * z'))) = 2 * t * ((Zv / L) ^ 2 - 2 * W0) + t ^ 2 * (2 * (Zv / L) * (z' / L) - 2 * (Zv * (O1 * z'))) := by push_cast; ring
  rw [e1, key2]
  field_simp
  linear_combination hs'
end
end LCC23
