import LCC23_Void
/-! A STRETCH OF MATTER WITH THE RATIO L, from the size a to the size b: the balance has a solution there, the centre included, and it gives the fields and the matter. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC23
open LCC1 LCC2 LCC3 LCC13 LCC21 LCC22

lemma Eo_c (e L : ℝ) : Continuous (Eo e L) := by
  have a : Continuous (disk e L) := by unfold disk; fun_prop
  unfold Eo; exact ((continuous_const.add (continuous_const.mul continuous_id)).add a.sqrt).div_const _
section
variable {d e L : ℝ} (n : Nums e d)
include n
lemma Gz_cd {q : ℝ × ℝ} (hd : 0 < disk e L q.2) (f : Fine d e L q.1 (Eo e L q.2)) : ContDiffAt ℝ 1 (Gz d e L) q := by
  have Z0 := f.Z0
  have cE : ContDiffAt ℝ 1 (fun q : ℝ × ℝ => Eo e L q.2) q := ContDiffAt.comp q (Eo_cd hd) contDiffAt_snd
  have cO : ContDiffAt ℝ 1 (fun q : ℝ × ℝ => Op e (Eo e L q.2)) q := (cE.div (contDiffAt_const.add cE) (by positivity)).add (contDiffAt_const.mul cE)
  have cW : ContDiffAt ℝ 1 (fun q : ℝ × ℝ => Wz d e (Eo e L q.2)) q := (st_cd n).contDiffAt.comp q cO
  have cJ : ContDiffAt ℝ 1 (fun q : ℝ × ℝ => Jz d e L (Eo e L q.2)) q := (((contDiffAt_const.mul cE).mul cO).sub (contDiffAt_const.mul cW)).sub ((cE.div_const L).pow 2)
  have cS : ContDiffAt ℝ 1 (fun q : ℝ × ℝ => Sz d e L q.1 (Eo e L q.2)) q :=
    ((contDiffAt_const.add ((contDiffAt_fst.pow 2).mul (((cE.div_const L).pow 2).sub (contDiffAt_const.mul cW)))).sqrt (H_sq n f).1.ne').sub (contDiffAt_fst.mul (cE.div_const L))
  have s0 : Sz d e L q.1 (Eo e L q.2) ≠ 0 := by have := (S_bd n f).1; intro h; rw [h] at this; norm_num at this
  exact cJ.div cS s0
/-- THE BALANCE HAS A SOLUTION from a to b, with t^2 times sg starting at p0 -/
theorem matter {a b p0 s1 s2 : ℝ} (a0 : 0 ≤ a) (ab : a < b) (h12 : s1 ≤ s2) (L0 : 0 < L) (k : 0 < 1 - L ^ 2 * e)
    (hr : ∀ s ∈ Icc s1 s2, 0 < disk e L s ∧ ∀ t ∈ Icc 0 b, Fine d e L t (Eo e L s))
    (hs : ∀ t ∈ Icc a b, ∀ x : ℝ, |x - p0| ≤ 2 * (t ^ 3 - a ^ 3) → x / t ^ 2 ∈ Icc s1 s2) (hp : a = 0 → p0 = 0) :
    ∃ Z : ℝ → ℝ, Continuous Z ∧ (∀ t, Fine d e L (kept a b t) (Z t)) ∧ (∀ t, ∃ s ∈ Icc s1 s2, Z t = Eo e L s) ∧
      (∀ t ∈ Icc a b, |t ^ 2 * sg e L (Z t) - p0| ≤ 2 * (t ^ 3 - a ^ 3)) ∧
      ∀ t ∈ Ioo a b, ∃ z', HasDerivAt Z z' t ∧ sl e L (Z t) * z' = Jz d e L (Z t) / Sz d e L t (Z t) - 2 * sg e L (Z t) / t := by
  have mem0 : ∀ q ∈ Icc 0 b ×ˢ Icc s1 s2, 0 < disk e L q.2 ∧ Fine d e L q.1 (Eo e L q.2) := fun q hq => ⟨(hr _ hq.2).1, (hr _ hq.2).2 _ hq.1⟩
  obtain ⟨P, P0, Pc, PD, Pb⟩ := ode_ex (G := Gz d e L) (p0 := p0) (C := 6) a0 ab.le h12 (by norm_num) (fun q hq => Gz_cd n (mem0 q hq).1 (mem0 q hq).2) (fun q hq => JS_bd n (mem0 q hq).2)
  have Pb' : ∀ t ∈ Icc a b, |P t - p0| ≤ 2 * (t ^ 3 - a ^ 3) := fun t ht => (Pb t ht).trans (by linarith)
  have z0 : ∀ t ∈ Icc a b, 0 = t → a = 0 ∧ P 0 = 0 := fun t ht z => by
    have az : a = 0 := le_antisymm (by rw [z]; exact ht.1) a0
    have := P0; rw [az] at this; exact ⟨az, by rw [this]; exact hp az⟩
  set f : ℝ → ℝ := fun t => P t / t ^ 2 with hf
  have fm : ∀ t ∈ Icc a b, f t ∈ Icc s1 s2 := fun t ht => hs t ht _ (Pb' t ht)
  have fc : ContinuousOn f (Icc a b) := fun t ht => by
    rcases (a0.trans ht.1).eq_or_lt with z | z
    · obtain ⟨az, -⟩ := z0 t ht z
      have p00 := hp az
      have b1 : ∀ v ∈ Icc a b, ‖f v‖ ≤ 2 * v := fun v hv => by
        have v0 := a0.trans hv.1
        have q := Pb' v hv; rw [p00, az, sub_zero] at q
        show ‖P v / v ^ 2‖ ≤ _
        rw [Real.norm_eq_abs, abs_div, abs_of_nonneg (sq_nonneg v)]
        exact div_le_of_le_mul₀ (sq_nonneg v) (by linarith) (by linarith)
      have f0 : f t = 0 := by show P t / t ^ 2 = 0; rw [← z]; norm_num
      show Tendsto _ _ (𝓝 (f t)); rw [f0]
      refine squeeze_zero_norm' (a := fun v => 2 * v) (by filter_upwards [self_mem_nhdsWithin] with v hv using b1 v hv) ?_
      have c : Continuous fun v : ℝ => 2 * v := by fun_prop
      have := (c.tendsto t).mono_left (nhdsWithin_le_nhds (s := Icc a b)); rw [← z, mul_zero] at this; rw [← z]; exact this
    · exact (Pc t ht).div (continuousWithinAt_id.pow 2) (pow_ne_zero 2 z.ne')
  have km : ∀ t, kept a b t ∈ Icc a b := kept_mem ab.le
  refine ⟨fun t => Eo e L (f (kept a b t)), (Eo_c e L).comp (fc.comp_continuous (kept_c a b) km), fun t => ?_, fun t => ⟨_, fm _ (km t), rfl⟩, fun t ht => ?_, fun t ht => ?_⟩
  · exact (hr _ (fm _ (km t))).2 _ ⟨a0.trans (km t).1, (km t).2⟩
  · show |t ^ 2 * sg e L (Eo e L (f (kept a b t))) - p0| ≤ _
    rw [kept_id ht]
    obtain ⟨h1, h2⟩ := hr _ (fm t ht)
    rw [sg_Eo L0 k h1.le (h2 0 ⟨le_rfl, a0.trans ab.le⟩).Z0.le]
    have : t ^ 2 * f t = P t := by
      rcases (a0.trans ht.1).eq_or_lt with z | z
      · rw [← z, (z0 t ht z).2]; ring
      · show t ^ 2 * (P t / t ^ 2) = _; field_simp
    rw [this]; exact Pb' t ht
  · have t0 : 0 < t := a0.trans_lt ht.1
    have ht' : t ∈ Icc a b := ⟨ht.1.le, ht.2.le⟩
    obtain ⟨h1, h2⟩ := hr _ (fm t ht')
    have F := h2 t ⟨t0.le, ht.2.le⟩
    have D := PD t ht
    rw [kept_id (show P t / t ^ 2 ∈ Icc s1 s2 from fm t ht')] at D
    have Df : HasDerivAt f (Gz d e L (t, f t) - 2 * f t / t) t := by
      refine HasDerivAt.congr_deriv (f := f) (D.fun_div ((hasDerivAt_id t).fun_pow 2) (by simpa using t0.ne')) ?_
      show _ = Gz d e L (t, P t / t ^ 2) - 2 * (P t / t ^ 2) / t
      generalize Gz d e L (t, P t / t ^ 2) = g
      simp only [id_eq]; push_cast; field_simp
    have DE := HasDerivAt.comp (h₂ := Eo e L) t (Eo_D L0 k h1 F.Z0.le) Df
    have ev : (fun t => Eo e L (f (kept a b t))) =ᶠ[𝓝 t] Eo e L ∘ f := by
      filter_upwards [Ioo_mem_nhds ht.1 ht.2] with v hv
      show Eo e L (f (kept a b v)) = Eo e L (f v); rw [kept_id ⟨hv.1.le, hv.2.le⟩]
    refine ⟨_, DE.congr_of_eventuallyEq ev, ?_⟩
    show sl e L (Eo e L (f (kept a b t))) * (1 / sl e L (Eo e L (f t)) * (Jz d e L (Eo e L (f t)) / Sz d e L t (Eo e L (f t)) - 2 * f t / t)) = Jz d e L (Eo e L (f (kept a b t))) / Sz d e L t (Eo e L (f (kept a b t))) - 2 * sg e L (Eo e L (f (kept a b t))) / t
    rw [kept_id ht', sg_Eo L0 k h1.le F.Z0.le, ← mul_assoc, mul_one_div_cancel (sl_pos F).ne', one_mul]
section
variable {a b : ℝ} {Z : ℝ → ℝ} (cZ : Continuous Z) (F : ∀ t, Fine d e L (kept a b t) (Z t))
include cZ F
omit n in
lemma Oz_c : Continuous fun t => Op e (Z t) := (cZ.div (continuous_const.add cZ) fun t => (by have := (F t).Z0; positivity : (1 : ℝ) + Z t ≠ 0)).add (continuous_const.mul cZ)
lemma Wz_c : Continuous fun t => Wz d e (Z t) := (st_c n).comp (Oz_c cZ F)
lemma Sz_c : Continuous fun t => Sz d e L (kept a b t) (Z t) :=
  ((continuous_const.add (((kept_c a b).pow 2).mul (((cZ.div_const L).pow 2).sub (continuous_const.mul (Wz_c n cZ F))))).sqrt).sub ((kept_c a b).mul (cZ.div_const L))
lemma qz_c : Continuous fun t => qz d e L (kept a b t) (Z t) := by
  have p : ∀ t, 1 + Z t ≠ 0 := fun t => by have := (F t).Z0; positivity
  have cO : Continuous fun t => Oq e (Z t) := (continuous_const.div ((continuous_const.add cZ).pow 2) fun t => pow_ne_zero 2 (p t)).add continuous_const
  have cJ : Continuous fun t => Jz d e L (Z t) := (((continuous_const.mul cZ).mul (Oz_c cZ F)).sub (continuous_const.mul (Wz_c n cZ F))).sub ((cZ.div_const L).pow 2)
  have cl : Continuous fun t => sl e L (Z t) := continuous_const.sub (continuous_const.mul cO)
  exact ((continuous_const.mul ((cZ.div (continuous_const.add cZ) p).pow 2)).add ((kept_c a b).mul (cO.mul (cJ.div (Sz_c n cZ F) fun t => by have := (S_bd n (F t)).1; intro h; rw [h] at this; norm_num at this)))).div cl fun t => (sl_pos (F t)).ne'
omit cZ in
/-- the slopes there, and the matter they stand for -/
lemma slopes_m (a0 : 0 ≤ a) {t : ℝ} (ht : t ∈ Ioo a b) (h : ∃ z', HasDerivAt Z z' t ∧ sl e L (Z t) * z' = Jz d e L (Z t) / Sz d e L t (Z t) - 2 * sg e L (Z t) / t) :
    ∃ S' X' O', HasDerivAt (fun t => Sz d e L (kept a b t) (Z t)) S' t ∧ HasDerivAt (fun t => Z t / L) X' t ∧ HasDerivAt (fun t => Op e (Z t)) O' t ∧ Z t / L - S' = L * qz d e L (kept a b t) (Z t) ∧ 2 * Op e (Z t) + t * O' = qz d e L (kept a b t) (Z t) := by
  have t0 : 0 < t := a0.trans_lt ht.1
  have k := kept_id (⟨ht.1.le, ht.2.le⟩ : t ∈ Icc a b)
  obtain ⟨z', hz, hs⟩ := h
  have f := F t; rw [k] at f
  obtain ⟨S', X', O', D1, D2, D3, e1, e2⟩ := slopes_z n f (Zf := Z) rfl t0 hz hs
  refine ⟨S', X', O', D1.congr_of_eventuallyEq ?_, D2, D3, by rw [k]; exact e1, by rw [k]; exact e2⟩
  filter_upwards [Ioo_mem_nhds ht.1 ht.2] with v hv
  rw [kept_id (⟨hv.1.le, hv.2.le⟩ : v ∈ Icc a b)]
end
end
end LCC23
