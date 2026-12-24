import LCC2_Flat
import LCC1_Tools
/-! Near flat space-time: every piece of the relativistic action runs evenly into its slow form. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC2
open LCC1

/-! ### continuity -/
lemma det_cont : Continuous fun A : Tab => A.det := continuous_id.matrix_det

section cont
variable {T : Type*} [TopologicalSpace T] {g : T → Tab} {k : T → Slopes} {t : T}

lemma ca_inv (hg : ContinuousAt g t) (hd : (g t).det ≠ 0) (a b : Fin 4) : ContinuousAt (fun z => (g z)⁻¹ a b) t := by
  simp only [inv_entry]
  refine ((det_cont.continuousAt.comp hg).inv₀ hd).mul ?_
  have : Continuous fun A : Tab => (A.updateRow b (Pi.single a 1)).det := (continuous_id.matrix_updateRow b continuous_const).matrix_det
  exact this.continuousAt.comp hg

lemma ca_vol (hg : ContinuousAt g t) : ContinuousAt (fun z => vol (g z)) t :=
  (Real.continuous_sqrt.comp det_cont.neg).continuousAt.comp hg

lemma ca_lapse (hg : ContinuousAt g t) (hd : (g t).det ≠ 0) (hn : (g t)⁻¹ 0 0 < 0) : ContinuousAt (fun z => lapse (g z)) t := by
  unfold lapse
  refine continuousAt_const.div (Real.continuous_sqrt.continuousAt.comp (ca_inv hg hd 0 0).neg) ?_
  exact (Real.sqrt_pos.2 (by linarith)).ne'

lemma ca_gam (hg : ContinuousAt g t) (hd : (g t).det ≠ 0) (hk : ∀ c a b, ContinuousAt (fun z => k z c a b) t) (c a b : Fin 4) :
    ContinuousAt (fun z => Gam (g z) (k z) c a b) t := by
  unfold Gam
  exact continuousAt_const.mul (tendsto_finsetSum _ fun d _ => (ca_inv hg hd c d).mul (((hk a d b).add (hk b d a)).sub (hk d a b)))

lemma ca_lag (hg : ContinuousAt g t) (hd : (g t).det ≠ 0) (hk : ∀ c a b, ContinuousAt (fun z => k z c a b) t) :
    ContinuousAt (fun z => Lag (g z) (k z)) t := by
  have G := ca_gam hg hd hk
  unfold Lag
  exact (ca_vol hg).mul (tendsto_finsetSum _ fun a _ => tendsto_finsetSum _ fun b _ => tendsto_finsetSum _ fun c _ => tendsto_finsetSum _ fun d _ =>
    (ca_inv hg hd a b).mul (((G c a d).mul (G d b c)).sub ((G c a b).mul (G d c d))))

lemma ca_theta (hg : ContinuousAt g t) (hd : (g t).det ≠ 0) (hn : (g t)⁻¹ 0 0 < 0) (hk : ∀ c a b, ContinuousAt (fun z => k z c a b) t) :
    ContinuousAt (fun z => Theta (g z) (k z)) t := by
  have G := ca_gam hg hd hk
  have I := ca_inv hg hd
  have l := ca_lapse hg hd hn
  have J : ∀ c a b, ContinuousAt (fun z => dinv (g z) (k z) c a b) t := fun c a b => by
    unfold dinv
    exact (tendsto_finsetSum _ fun d _ => tendsto_finsetSum _ fun e _ => ((I a d).mul (hk c d e)).mul (I e b)).neg
  unfold Theta clock
  exact (tendsto_finsetSum _ fun a _ => (((((l.pow 3).div_const 2).mul (J a 0 0)).neg.mul (I a 0)).sub (l.mul (J a a 0)))).add
    (tendsto_finsetSum _ fun a _ => tendsto_finsetSum _ fun b _ => (G a a b).mul (l.mul (I b 0)).neg)

lemma ca_len {P : T → Space} (hg : ContinuousAt g t) (hP : ContinuousAt P t) : ContinuousAt (fun z => len (g z) (P z)) t := by
  unfold len
  have p : ∀ i : Fin 3, ContinuousAt (fun z => P z i) t := fun i => (EuclideanSpace.proj i : Space →L[ℝ] ℝ).continuous.continuousAt.comp hP
  have e : ∀ a b, ContinuousAt (fun z => g z a b) t := fun a b => (continuous_id.matrix_elem a b).continuousAt.comp hg
  exact Real.continuous_sqrt.continuousAt.comp (tendsto_finsetSum _ fun i _ => tendsto_finsetSum _ fun j _ => ((e _ _).mul (p i)).mul (p j))
end cont

/-! ### evenly on a compact set -/
lemma unif {T : Type*} [TopologicalSpace T] {K : Set T} (hK : IsCompact K) {E : ℝ × T → ℝ} (hE : ∀ q ∈ K, ContinuousAt E (0, q)) {e : ℝ} (he : 0 < e) :
    ∀ᶠ s in 𝓝 (0 : ℝ), ∀ q ∈ K, |E (s, q) - E (0, q)| ≤ e := by
  refine hK.eventually_forall_of_forall_eventually (P := fun s q => |E (s, q) - E (0, q)| ≤ e) fun q hq => ?_
  have c1 : ContinuousAt (fun z : ℝ × T => (0 : ℝ × T → ℝ) z) (0, q) := continuousAt_const
  have c2 : ContinuousAt (fun z : ℝ × T => E (0, z.2)) (0, q) :=
    ContinuousAt.comp (f := fun z : ℝ × T => ((0 : ℝ), z.2)) (g := E) (hE q hq) (continuousAt_const.prodMk continuousAt_snd)
  have c3 := ((hE q hq).sub c2).abs
  have z : |E (0, q) - E (0, q)| < e := by simpa using he
  exact (c3.eventually_lt continuousAt_const z).mono fun _ h => h.le

/-- tables with bounded entries -/
def Box (B : ℝ) : Set Tab := {m | ∀ a b, |m a b| ≤ B}
def Box3 (B : ℝ) : Set Slopes := {k | ∀ c, k c ∈ Box B}

lemma box_compact (B : ℝ) : IsCompact (Box B) := by
  have : IsCompact (Set.pi univ fun _ : Fin 4 => Set.pi univ fun _ : Fin 4 => Icc (-B) B) := isCompact_univ_pi fun _ => isCompact_univ_pi fun _ => isCompact_Icc
  have e : Box B = (Set.pi univ fun _ : Fin 4 => Set.pi univ fun _ : Fin 4 => Icc (-B) B : Set (Fin 4 → Fin 4 → ℝ)) :=
    Set.ext fun m => ⟨fun h a _ b _ => abs_le.1 (h a b), fun h a b => abs_le.2 (h a trivial b trivial)⟩
  rw [e]; exact this
lemma box3_compact (B : ℝ) : IsCompact (Box3 B) := by
  have : IsCompact (Set.pi univ fun _ : Fin 4 => Box B) := isCompact_univ_pi fun _ => box_compact B
  have e : Box3 B = Set.pi univ fun _ : Fin 4 => Box B := Set.ext fun m => ⟨fun h a _ => h a, fun h a => h a trivial⟩
  rw [e]; exact this

/-- a bent metric -/
lemma bend_cont : Continuous fun z : ℝ × Tab => eta + z.1 • z.2 := continuous_const.add (continuous_fst.smul continuous_snd)
lemma bend_zero (m : Tab) : eta + (0 : ℝ) • m = eta := by simp
lemma eta00 : eta 0 0 = -1 := by simp [eta, Matrix.diagonal]
lemma eta_neg : eta⁻¹ 0 0 < 0 := by rw [eta_inv, eta00]; norm_num
lemma eta_ne : eta.det ≠ 0 := by rw [eta_det]; norm_num

lemma eta_len (P : Space) : len eta P = ‖P‖ := by
  have : ∑ i : Fin 3, ∑ j : Fin 3, eta i.succ j.succ * P i * P j = ‖P‖ ^ 2 := by
    rw [EuclideanSpace.real_norm_sq_eq]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [Finset.sum_eq_single i]
    · have : eta i.succ i.succ = 1 := by fin_cases i <;> simp [eta, Matrix.diagonal]
      rw [this]; ring
    · intro j _ hj
      have hn : ¬ i.succ = j.succ := fun h => hj (Fin.succ_injective _ h).symm
      have : eta i.succ j.succ = 0 := by rw [eta_apply]; simp [hn]
      rw [this]; ring
    · simp
  rw [len, this, Real.sqrt_sq (norm_nonneg _)]

variable (B : ℝ) {e : ℝ} (he : 0 < e)
include he

lemma near_lag : ∀ᶠ s in 𝓝 (0 : ℝ), ∀ q ∈ Box B ×ˢ Box3 B, |Lag (eta + s • q.1) q.2 - Lag eta q.2| ≤ e := by
  have := unif ((box_compact B).prod (box3_compact B)) (E := fun z : ℝ × (Tab × Slopes) => Lag (eta + z.1 • z.2.1) z.2.2) (fun q _ => ?_) he
  · simpa only [bend_zero] using this
  · have hg : ContinuousAt (fun z : ℝ × (Tab × Slopes) => eta + z.1 • z.2.1) (0, q) :=
      (continuous_const.add (continuous_fst.smul (continuous_fst.comp continuous_snd))).continuousAt
    refine ca_lag hg (by simpa only [bend_zero] using eta_ne) fun c a b => ?_
    exact ((continuous_apply c).comp (continuous_snd.comp continuous_snd) |>.matrix_elem a b).continuousAt

lemma near_theta : ∀ᶠ s in 𝓝 (0 : ℝ), ∀ q ∈ Box B ×ˢ Box3 B, |vol (eta + s • q.1) * Theta (eta + s • q.1) q.2 ^ 2 - Theta eta q.2 ^ 2| ≤ e := by
  have := unif ((box_compact B).prod (box3_compact B)) (E := fun z : ℝ × (Tab × Slopes) => vol (eta + z.1 • z.2.1) * Theta (eta + z.1 • z.2.1) z.2.2 ^ 2) (fun q _ => ?_) he
  · simpa only [bend_zero, eta_vol, one_mul] using this
  · have hg : ContinuousAt (fun z : ℝ × (Tab × Slopes) => eta + z.1 • z.2.1) (0, q) :=
      (continuous_const.add (continuous_fst.smul (continuous_fst.comp continuous_snd))).continuousAt
    refine (ca_vol hg).mul ((ca_theta hg (by simpa only [bend_zero] using eta_ne) (by simpa only [bend_zero] using eta_neg) fun c a b => ?_).pow 2)
    exact ((continuous_apply c).comp (continuous_snd.comp continuous_snd) |>.matrix_elem a b).continuousAt

lemma near_lapse : ∀ᶠ s in 𝓝 (0 : ℝ), ∀ m ∈ Box B, |lapse (eta + s • m) - 1| ≤ e := by
  have := unif (box_compact B) (E := fun z : ℝ × Tab => lapse (eta + z.1 • z.2)) (fun m _ =>
    ca_lapse bend_cont.continuousAt (by simpa only [bend_zero] using eta_ne) (by simpa only [bend_zero] using eta_neg)) he
  simpa only [bend_zero, eta_lapse] using this

lemma near_push (c : Par) (nu : ℝ) : ∀ᶠ s in 𝓝 (0 : ℝ), ∀ q ∈ Box B ×ˢ (Metric.closedBall (0 : Space) B ×ˢ (Metric.closedBall (0 : Space) B ×ˢ Icc (-B) B)),
    |vol (eta + s • q.1) * (⟪q.2.1, q.2.2.1⟫ - c.W (len (eta + s • q.1) q.2.1) + nu * q.2.2.2) - (⟪q.2.1, q.2.2.1⟫ - c.W ‖q.2.1‖ + nu * q.2.2.2)| ≤ e := by
  have := unif ((box_compact B).prod ((isCompact_closedBall (0 : Space) B).prod ((isCompact_closedBall (0 : Space) B).prod (isCompact_Icc (a := -B) (b := B)))))
    (E := fun z : ℝ × (Tab × (Space × (Space × ℝ))) => vol (eta + z.1 • z.2.1) * (⟪z.2.2.1, z.2.2.2.1⟫ - c.W (len (eta + z.1 • z.2.1) z.2.2.1) + nu * z.2.2.2.2)) (fun q _ => ?_) he
  · simpa only [bend_zero, eta_vol, one_mul, eta_len] using this
  · have hg : ContinuousAt (fun z : ℝ × (Tab × (Space × (Space × ℝ))) => eta + z.1 • z.2.1) (0, q) :=
      (continuous_const.add (continuous_fst.smul (continuous_fst.comp continuous_snd))).continuousAt
    have hP : Continuous fun z : ℝ × (Tab × (Space × (Space × ℝ))) => z.2.2.1 := by fun_prop
    have hV : Continuous fun z : ℝ × (Tab × (Space × (Space × ℝ))) => z.2.2.2.1 := by fun_prop
    have hy : Continuous fun z : ℝ × (Tab × (Space × (Space × ℝ))) => nu * z.2.2.2.2 := by fun_prop
    exact (ca_vol hg).mul (((hP.inner hV).continuousAt.sub (c.W_cont.continuousAt.comp (ca_len hg hP.continuousAt))).add hy.continuousAt)

omit he in
/-- the square root to first order -/
lemma root_near {z : ℝ} (hz : -1 ≤ z) : |√(1 + z) - 1 - z / 2| ≤ z ^ 2 := by
  have h0 : 0 ≤ 1 + z := by linarith
  have s := Real.mul_self_sqrt h0
  have p := Real.sqrt_nonneg (1 + z)
  generalize √(1 + z) = r at *
  have : z = r * r - 1 := by linarith
  subst this
  rw [show r - 1 - (r * r - 1) / 2 = -((r - 1) ^ 2 / 2) by ring, abs_neg, abs_of_nonneg (by positivity)]
  have : (r * r - 1) ^ 2 = (r - 1) ^ 2 * (r + 1) ^ 2 := by ring
  rw [this]; nlinarith [sq_nonneg (r - 1), mul_nonneg (sq_nonneg (r - 1)) p, mul_nonneg (sq_nonneg (r - 1)) (sq_nonneg r)]

lemma near_root : ∀ᶠ s in 𝓝 (0 : ℝ), ∀ m ∈ Box B, |√(-((eta + s • m) 0 0)) - 1 - s * pot m| ≤ e * |s| ∧ |√(-((eta + s • m) 0 0)) - 1| ≤ e := by
  have h1 : ∀ᶠ s in 𝓝 (0 : ℝ), |s| * (B ^ 2) < e ∧ |s| * |B| < 1 ∧ |s| * |B| + e * |s| < e := by
    have c1 : Continuous fun s : ℝ => |s| * B ^ 2 := by fun_prop
    have c2 : Continuous fun s : ℝ => |s| * |B| := by fun_prop
    have c3 : Continuous fun s : ℝ => |s| * |B| + e * |s| := by fun_prop
    exact (c1.continuousAt.eventually_lt continuousAt_const (by simpa using he)).and
      ((c2.continuousAt.eventually_lt continuousAt_const (by simp)).and (c3.continuousAt.eventually_lt continuousAt_const (by simpa using he)))
  filter_upwards [h1] with s hs m hm
  obtain ⟨a1, a2, a3⟩ := hs
  have hb : |m 0 0| ≤ |B| := (hm 0 0).trans (le_abs_self B)
  have e1 : -((eta + s • m) 0 0) = 1 + -(s * m 0 0) := by
    change -(eta 0 0 + s * m 0 0) = _; rw [eta00]; ring
  have b1 : |s * m 0 0| ≤ |s| * |B| := by rw [abs_mul]; exact mul_le_mul_of_nonneg_left hb (abs_nonneg _)
  have r := root_near (z := -(s * m 0 0)) (by have := (abs_le.1 (b1.trans a2.le)).2; linarith)
  have b2 : (-(s * m 0 0)) ^ 2 ≤ e * |s| := by
    have : (-(s * m 0 0)) ^ 2 = |s| * (|s| * |m 0 0| ^ 2) := by rw [neg_sq, mul_pow, ← sq_abs s, sq_abs (m 0 0)]; ring
    rw [this, mul_comm e]
    refine mul_le_mul_of_nonneg_left (le_trans ?_ a1.le) (abs_nonneg _)
    rw [← sq_abs B]; gcongr
  have e2 : -(s * m 0 0) / 2 = s * pot m := by unfold pot; ring
  rw [e1]; rw [e2] at r
  refine ⟨r.trans b2, ?_⟩
  have b3 : |s * pot m| ≤ |s| * |B| := by
    rw [← e2, abs_div, abs_neg, abs_two]; linarith [abs_nonneg (s * m 0 0)]
  calc _ = |(√(1 + -(s * m 0 0)) - 1 - s * pot m) + s * pot m| := by ring_nf
    _ ≤ e * |s| + |s| * |B| := (abs_add_le _ _).trans (add_le_add (r.trans b2) b3)
    _ ≤ e := by linarith

/-- the trace that Lambda sees -/
def tr (m : Tab) : ℝ := -(m 0 0) + m 1 1 + m 2 2 + m 3 3

lemma near_vol : ∀ᶠ s in 𝓝 (0 : ℝ), ∀ m ∈ Box B, |vol (eta + s • m) - 1 - s * tr m / 2| ≤ e * |s| := by
  let g : (Fin 4 → Fin 4 → ℝ) → Tab := fun A => eta + Matrix.of A
  have hd : ∀ a b, DifferentiableAt ℝ (fun A => g A a b) 0 := fun a b => by
    change DifferentiableAt ℝ (fun A : Fin 4 → Fin 4 → ℝ => eta a b + A a b) 0
    exact ((contDiff_apply_apply ℝ ℝ a b).differentiable (n := 1) (by simp) _).const_add _
  have g0 : g 0 = eta := by simp [g]
  have hv := d_vol (g := g) (x := 0) hd (by rw [g0, eta_det]; norm_num)
  have hL : ∀ A, fderiv ℝ (fun z => vol (g z)) 0 A = tr (Matrix.of A) / 2 := fun A => by
    have fa : ∀ a b, fderiv ℝ (fun A => g A a b) 0 A = A a b := fun a b => by
      let l : (Fin 4 → Fin 4 → ℝ) →L[ℝ] ℝ := (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) b).comp (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => Fin 4 → ℝ) a)
      have : HasFDerivAt (fun A : Fin 4 → Fin 4 → ℝ => A a b) l 0 := l.hasFDerivAt
      have := (this.const_add (eta a b)).fderiv
      change fderiv ℝ (fun A : Fin 4 → Fin 4 → ℝ => eta a b + A a b) 0 A = _
      rw [this]; rfl
    rw [(hv A).2, g0, eta_vol, eta_inv]
    simp only [fa]
    simp [eta_apply, Fin.sum_univ_four, tr, sg]; ring
  have lo := (hasFDerivAt_iff_isLittleO_nhds_zero.1 (hv 0).1).def (c := e / (|B| + 1)) (by positivity)
  obtain ⟨d, d0, hd'⟩ := Metric.eventually_nhds_iff.1 lo
  have h1 : ∀ᶠ s in 𝓝 (0 : ℝ), |s| * (|B| + 1) < d := by
    have c1 : Continuous fun s : ℝ => |s| * (|B| + 1) := by fun_prop
    exact c1.continuousAt.eventually_lt continuousAt_const (by simpa using d0)
  filter_upwards [h1] with s hs m hm
  let A : Fin 4 → Fin 4 → ℝ := fun a b => s * m a b
  have nA : ‖A‖ ≤ |s| * (|B| + 1) := by
    refine (pi_norm_le_iff_of_nonneg (by positivity)).2 fun a => (pi_norm_le_iff_of_nonneg (by positivity)).2 fun b => ?_
    rw [Real.norm_eq_abs, abs_mul]; exact mul_le_mul_of_nonneg_left (by linarith [hm a b, le_abs_self B]) (abs_nonneg _)
  have := hd' (y := A) (by rw [dist_zero_right]; exact nA.trans_lt hs)
  rw [zero_add, g0, eta_vol, hL] at this
  have e1 : g A = eta + s • m := by ext a b; rfl
  have e2 : tr (Matrix.of A) / 2 = s * tr m / 2 := by simp only [tr, A, Matrix.of_apply]; ring
  rw [e1, e2, Real.norm_eq_abs] at this
  refine this.trans ((mul_le_mul_of_nonneg_left nA (by positivity)).trans (le_of_eq ?_))
  field_simp

end LCC2
