import LCC3_Tools
import LCC2_Weak
/-! X1 and X2: the action used here is LCC2's for fields at rest, and its gravity changes as Hilbert's does. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC3
open LCC1 LCC2

lemma D0_place (φ : Space → ℝ) (e : Event) : D 0 (fun z => φ (place z)) e = 0 :=
  dD_const 0 (fun z s => by congr 1; ext i; simp [place, Fin.succ_ne_zero]) e

lemma along_place {y : Space → ℝ} {e : Event} (hy : DifferentiableAt ℝ y (place e)) (V : Space) : along V (fun e => y (place e)) e = ⟪V, gradient y (place e)⟫ := by
  have l : HasFDerivAt (fun z => y (place z)) ((fderiv ℝ y (place e)).comp placeL) e := hy.hasFDerivAt.comp e placeL.hasFDerivAt
  have d : ∀ i : Fin 3, D i.succ (fun z => y (place z)) e = gradient y (place e) i := fun i => by
    have : place (Pi.single i.succ 1) = EuclideanSpace.single i 1 := by ext j; simp [place, Pi.single_apply]
    unfold D; rw [l.fderiv, ContinuousLinearMap.comp_apply, placeL_eq, this, grad_coord]
  unfold along; simp only [d, inner3, Fin.sum_univ_three]

lemma along_zero (F : Event → ℝ) (e : Event) : along 0 F e = 0 := by simp [along]

/-- a bit at rest -/
lemma bit_rest (M m f : ℝ) (g : Tab) (y kap : ℝ) : bit M m f g y kap (Pi.single 0 1) = M * √(-(g 0 0)) + m * (f * y + kap) * lapse g := by
  have : pair g (Pi.single 0 1) (Pi.single 0 1) = g 0 0 := by simp [pair, Pi.single_apply]
  rw [bit, this]

theorem x1 : X1 := by
  intro w n m rb rc u F e hl hL hg hy
  have s : slopes (fun e => F.h (place e)) e = still F.h (place e) := u2.2 F.h e hg
  have sp0 : spot (fun _ => (0 : Space)) e = e := by
    funext c; refine Fin.cases rfl (fun i => ?_) c; simp [spot]
  have sp1 : place (spot (fun e => F.X (place e) - place e) e) = F.X (place e) := by
    ext i; simp [place, spot]
  have pc : ∀ v : Space → Space, pace (fun e => v (place e)) e = Pi.single 0 1 := fun v => by
    funext c; refine Fin.cases (by simp [pace]) (fun i => ?_) c
    simp only [pace, Fin.cons_succ]
    rw [D0_place (fun x => v x i) e]; simp [Fin.succ_ne_zero]
  have pc0 : pace (fun _ => (0 : Space)) e = Pi.single 0 1 := pc fun _ => 0
  have pc1 : pace (fun e => F.X (place e) - place e) e = Pi.single 0 1 := pc fun x => F.X x - x
  have G : (w.par m).G = w.c.G := rfl
  unfold dens rel atRest
  simp only [Fin.sum_univ_two, Matrix.cons_val_zero, Matrix.cons_val_one, s, sp0, sp1, pc0, pc1, bit_rest, along_place hy, along_zero, G, hl, hL]
  ring

section
variable {g : Event → Tab} {e : Event}

lemma cd_slopes {n : WithTop ℕ∞} (h : ∀ a b, ContDiffAt ℝ (n + 1) (fun z => g z a b) e) (c a b : Fin 4) : ContDiffAt ℝ n (fun z => slopes g z c a b) e :=
  ((h a b).fderiv_right le_rfl).clm_apply contDiffAt_const

lemma cd_flow (h : ∀ a b, ContDiffAt ℝ 2 (fun z => g z a b) e) (d : (g e).det < 0) (c : Fin 4) : ContDiffAt ℝ 1 (flow g c) e := by
  have h1 : ∀ a b, ContDiffAt ℝ 1 (fun z => g z a b) e := fun a b => (h a b).of_le (by norm_num)
  have G := cd_chr (n := 1) (fun a b => by simpa [one_add_one_eq_two] using h a b) d.ne
  have I := cd_inv h1 d.ne
  exact (cd_vol h1 d).mul (ContDiffAt.sum fun a _ => ContDiffAt.sum fun b _ => ((I a b).mul (G c a b)).sub ((I c b).mul (G a a b)))
end

theorem x2 : X2 := by
  intro U C g g' hU hC hCU s s' h h' d d' out
  have germ : ∀ e ∉ C, ∀ᶠ z in 𝓝 e, z ∉ C := fun e he => hC.isClosed.isOpen_compl.mem_nhds he
  have gs : ∀ e ∉ C, slopes g' e = slopes g e := fun e he => by
    funext c a b; unfold slopes D
    have : (fun z => g' z a b) =ᶠ[𝓝 e] fun z => g z a b := (germ e he).mono fun z hz => by simp only [out z hz]
    rw [this.fderiv_eq]
  have gc : ∀ e ∉ C, ∀ c a b, Chr g' c a b e = Chr g c a b e := fun e he c a b => by unfold Chr; rw [gs e he, out e he]
  have gc' : ∀ e ∉ C, ∀ i c a b, D i (Chr g' c a b) e = D i (Chr g c a b) e := fun e he i c a b => by
    unfold D; rw [Filter.EventuallyEq.fderiv_eq ((germ e he).mono fun z hz => gc z hz c a b)]
  have gS : ∀ e ∉ C, Scal g' e = Scal g e := fun e he => by unfold Scal Ric; simp only [out e he, gc e he, gc' e he]
  have gf : ∀ e ∉ C, ∀ c, flow g' c e = flow g c e := fun e he c => by unfold flow; simp only [out e he, gc e he]
  let J : Fin 4 → Event → ℝ := fun c e => flow g' c e - flow g c e
  have sJ : ∀ c, ContDiff ℝ 1 (J c) ∧ HasCompactSupport (J c) := fun c =>
    glue hC hCU (fun e he => (cd_flow (h' e he) (d' e he) c).sub (cd_flow (h e he) (d e he) c)) (fun e he => sub_eq_zero.2 (gf e he c))
  have L0 : ∀ {g : Event → Tab} {e : Event}, (∀ a b, ContDiffAt ℝ 2 (fun z => g z a b) e) → (g e).det < 0 → ContDiffAt ℝ 0 (fun z => Lag (g z) (slopes g z)) e := fun h d =>
    cd_lag (fun a b => (h a b).of_le (by norm_num)) d (cd_slopes fun a b => (h a b).of_le (by norm_num))
  obtain ⟨l1, l2⟩ := glue (f := fun e => Lag (g' e) (slopes g' e) - Lag (g e) (slopes g e)) (n := 0) hC hCU
    (fun e he => (L0 (h' e he) (d' e he)).sub (L0 (h e he) (d e he))) (fun e he => by rw [gs e he, out e he, sub_self])
  have il := l1.continuous.integrable_of_hasCompactSupport (μ := volume) l2
  have pt : ∀ e, vol (g' e) * Scal g' e - vol (g e) * Scal g e = (Lag (g' e) (slopes g' e) - Lag (g e) (slopes g e)) + ∑ c, D c (J c) e := fun e => by
    by_cases he : e ∈ U
    · have dJ : ∀ c, D c (J c) e = D c (flow g' c) e - D c (flow g c) e := fun c => by
        have a := ((cd_flow (h' e he) (d' e he) c).differentiableAt (by simp)).hasFDerivAt.fun_sub ((cd_flow (h e he) (d e he) c).differentiableAt (by simp)).hasFDerivAt
        unfold D; rw [a.fderiv]; rfl
      rw [u1 g' e s' (h' e he) (d' e he), u1 g e s (h e he) (d e he)]
      simp only [dJ, Finset.sum_sub_distrib]; ring
    · have hc : e ∉ C := fun z => he (hCU z)
      have dJ : ∀ c, D c (J c) e = 0 := fun c => by
        unfold D; rw [Filter.EventuallyEq.fderiv_eq ((germ e hc).mono fun z hz => (sub_eq_zero.2 (gf z hz c) : J c z = (fun _ => (0 : ℝ)) z))]; simp
      simp only [dJ, Finset.sum_const_zero]; rw [gS e hc, gs e hc, out e hc]; ring
  have n : ∀ c, Integrable (fun e => D c (J c) e) ∧ ∫ e, D c (J c) e = 0 := fun c => no_net (μ := volume) (sJ c).1 (sJ c).2 (Pi.single c 1)
  simp only [pt]
  rw [integral_add il (integrable_finsetSum _ fun c _ => (n c).1), integral_finsetSum _ fun c _ => (n c).1]
  simp only [(n _).2, Finset.sum_const_zero, add_zero]

end LCC3
