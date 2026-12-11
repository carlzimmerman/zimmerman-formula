import FEQ1_Defs

/-!
# FEQ1_Jet: jets, algebra and the pointwise matter variation (block I, E0)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
-/

noncomputable section
namespace FEQ1
open BHS1.A5 BHS1.A6 HIL1
open scoped ContDiff

variable {U : Set X} {Gf : Field} {tau lam : X → ℝ} {δ : BHS1.A7.Var} {Kc : Set X}

/-! ## helpers -/

/-- pd is linear on functions differentiable at the point. -/
lemma pd_lin {f g : X → ℝ} {x : X} (hf : DifferentiableAt ℝ f x) (hg : DifferentiableAt ℝ g x) (ε : ℝ)
    (i : Fin 4) : pd i (fun y => f y + ε * g y) x = pd i f x + ε * pd i g x :=
  pd_of_hasDerivAt ((line_hasDerivAt hf i).add ((line_hasDerivAt hg i).const_mul ε))

lemma diffG (h : ContDiff ℝ ∞ (f : X → ℝ)) (x : X) : DifferentiableAt ℝ f x :=
  h.contDiffAt.differentiableAt (by simp)

/-- the derivative of the inverse of a matrix, from the derivative of G g = 1. -/
lemma inv_alg (G g dG dg : M4) (hl : ∀ b d, ∑ c, g b c * G c d = if b = d then 1 else 0)
    (hd : ∀ a c, ∑ b, (dG a b * g b c + G a b * dg b c) = 0) (d c : Fin 4) :
    dg d c = -∑ a, ∑ b, g d a * dG a b * g b c := by
  have h0 : ∑ a, g d a * ∑ b, (dG a b * g b c + G a b * dg b c) = 0 := by simp [hd]
  have h1 : ∑ a, g d a * ∑ b, (dG a b * g b c + G a b * dg b c) =
      ∑ a, ∑ b, g d a * dG a b * g b c + ∑ b, (∑ a, g d a * G a b) * dg b c := by
    simp only [Fin.sum_univ_four]; ring
  have h2 : ∑ b, (∑ a, g d a * G a b) * dg b c = dg d c := by
    simp only [hl, ite_mul, one_mul, zero_mul, Finset.sum_ite_eq, Finset.mem_univ, ite_true]
  linarith

section bg
variable (hbg : MBg U Gf tau lam)
include hbg

lemma bg_dG {x : X} (hx : x ∈ U) (a b : Fin 4) : DifferentiableAt ℝ (Gf a b) x :=
  diff_of_contDiffOn hbg.bg.hU (hbg.bg.smooth a b) hx
lemma bg_dtau {x : X} (hx : x ∈ U) : DifferentiableAt ℝ tau x :=
  diff_of_contDiffOn hbg.bg.hU hbg.tau_smooth hx
lemma bg_dptau {x : X} (hx : x ∈ U) (b : Fin 4) : DifferentiableAt ℝ (fun y => pd b tau y) x :=
  diff_of_contDiffOn hbg.bg.hU (pd_contDiffOn hbg.bg.hU hbg.tau_smooth b) hx

end bg

/-! ## I: interface lemmas -/

/-- I1 at eps = 0 the varied jet is the background jet (no hypothesis). -/
theorem vj_zero (Gf : Field) (tau lam : X → ℝ) (δ : BHS1.A7.Var) (x : X) :
    vj Gf tau lam δ 0 x = bj Gf tau lam x := by
  unfold vj bj
  congr 1
  · funext a b y; simp [vary]
  · funext y; simp
  · funext c y; simp
  · funext y; simp

/-- I2 off the support the varied jet is the background jet, for every eps. -/
theorem vj_off (Gf : Field) (tau lam : X → ℝ) (hV : MVar U δ Kc) {x : X} (hx : x ∉ Kc) (ε : ℝ) :
    vj Gf tau lam δ ε x = bj Gf tau lam x := by
  have eG : ∀ a b, δ.G a b =ᶠ[nhds x] 0 := fun a b => BHS1.A7.ev_zero (hV.hG.supp a b) hx
  have eT : δ.T =ᶠ[nhds x] 0 := BHS1.A7.ev_zero hV.sT hx
  have eP : ∀ c, δ.P c =ᶠ[nhds x] 0 := fun c => BHS1.A7.ev_zero (hV.sP c) hx
  have el : δ.lam =ᶠ[nhds x] 0 := BHS1.A7.ev_zero hV.sl hx
  have eGv : ∀ a b, vary Gf δ.G ε a b =ᶠ[nhds x] Gf a b := fun a b =>
    (eG a b).mono fun y hy => by simp [vary, hy]
  have eTv : (fun y => tau y + ε * δ.T y) =ᶠ[nhds x] tau := eT.mono fun y hy => by simp [hy]
  have ePv : ∀ c, (fun y => ε * δ.P c y) =ᶠ[nhds x] (0 : Fin 4 → X → ℝ) c := fun c =>
    (eP c).mono fun y hy => by simp [hy]
  unfold vj bj cj
  congr 1
  · funext a b; exact (eGv a b).self_of_nhds
  · funext c a b; exact pd_ev (eGv a b) c
  · funext a; exact pd_ev eTv a
  · funext a b; exact pd_ev (pd_ev' eTv b) a
  · funext c; exact (ePv c).self_of_nhds
  · funext b c; exact pd_ev (ePv c) b
  · simp [el.self_of_nhds]

/-- I3 on the chart the varied jet is A7's jet line through the background jet in the direction of the variation's
jet (`BHS1.A7.jline`, `BHS1.A7.kj`): the bridge to A7's `first_var_line`. -/
theorem vj_line (hbg : MBg U Gf tau lam) (hV : MVar U δ Kc) {x : X} (hx : x ∈ U) (ε : ℝ) :
    vj Gf tau lam δ ε x = BHS1.A7.jline (bj Gf tau lam x) (BHS1.A7.kj δ x) ε := by
  have hU := hbg.bg.hU
  have hin : ∀ b, ∀ y ∈ U, pd b (fun z => tau z + ε * δ.T z) y = pd b tau y + ε * pd b δ.T y :=
    fun b y hy => pd_lin (bg_dtau hbg hy) (diffG hV.cT y) ε b
  unfold vj bj cj
  simp only [BHS1.A7.jline, BHS1.A7.kj]
  congr 1
  · funext c a b; exact pd_lin (bg_dG hbg hx a b) (diffG (hV.hG.smooth a b) x) ε c
  · funext a; exact pd_lin (bg_dtau hbg hx) (diffG hV.cT x) ε a
  · funext a b
    rw [pd_congr hU (hin b) hx a]
    exact pd_lin (bg_dptau hbg hx b)
      (diff_of_contDiffOn isOpen_univ (pd_contDiffOn isOpen_univ hV.cT.contDiffOn b) (Set.mem_univ x)) ε a
  · funext c; simp
  · funext b c
    rw [pd_const_mul]
    have : pd b ((0 : Fin 4 → X → ℝ) c) x = 0 := pd_const 0 b x
    rw [this, zero_add]

/-- the jet's metric derivative slot is the derivative of HIL1's lowered metric. -/
lemma dgl_bj (hbg : MBg U Gf tau lam) {x : X} (hx : x ∈ U) (e a b : Fin 4) :
    (bj Gf tau lam x).dgl e a b = pd e (low Gf a b) x := by
  have h := inv_alg (mat Gf x) (fun a b => low Gf a b x) (fun a b => pd e (Gf a b) x)
    (fun a b => pd e (low Gf a b) x) (fun b d => gl_left (mat Gf x) (hbg.bg.det x hx).ne b d)
    (fun a c => inv_deriv hbg.bg hx e a c) a b
  rw [h]
  rfl

/-- I4 the jet's Christoffel symbols are HIL1's on the chart. -/
theorem Gm_bj (hbg : MBg U Gf tau lam) {x : X} (hx : x ∈ U) (a b c : Fin 4) :
    (bj Gf tau lam x).Gm a b c = GamG Gf a b c x := by
  unfold Jet.Gm GamG
  simp only [dgl_bj hbg hx]
  rfl

/-- the divergence identity in raw form (product rule already applied). -/
lemma div_raw (hB : Background U Gf) {x : X} (hx : x ∈ U) (c : Fin 4) :
    ∑ b, (pd b (sq Gf) x * Gf b c x + sq Gf x * pd b (Gf b c) x) =
      -(sq Gf x * ∑ a, ∑ b, Gf a b x * GamG Gf c a b x) := by
  have hU := hB.hU
  have hS0 : sq Gf x ≠ 0 := (Sg_pos (hB.det x hx)).ne'
  have htr : ∀ b, pd b (sq Gf) x = sq Gf x * ∑ a, GamG Gf a a b x := fun b => by
    rw [← gam_trace hB hx b]; field_simp
  have hG : ∀ a b, mat Gf x a b = mat Gf x b a := fun a b => hB.symm a b x hx
  have hdg : ∀ c a b, pd c (low Gf a b) x = pd c (low Gf b a) x := fun c a b =>
    pd_congr hU (fun y hy => low_symm hB hy a b) hx c
  have hcomp : ∀ e b c, pd e (Gf b c) x = -∑ d, (GamG Gf b e d x * Gf d c x + GamG Gf c e d x * Gf b d x) :=
    fun e b c => compat (mat Gf x) (fun e a b => pd e (low Gf a b) x) (fun e a b => pd e (Gf a b) x) hG hdg
      (dG_formula hB hx) e b c
  simp only [htr, hcomp, Fin.sum_univ_four]
  ring

/-- I5 the divergence identity d_b(sqrt(-g) G^bc) = -sqrt(-g) G^ab Gamma^c_ab on every background (A6's
`div_identity` is the hole's case). -/
theorem div_identity_gen (hB : Background U Gf) {x : X} (hx : x ∈ U) (c : Fin 4) :
    ∑ b, pd b (fun y => sq Gf y * Gf b c y) x = -(sq Gf x * ∑ a, ∑ b, Gf a b x * GamG Gf c a b x) := by
  have hU := hB.hU
  have hsd : DifferentiableAt ℝ (sq Gf) x := diff_of_contDiffOn hU (sq_contDiffOn hB) hx
  have hprod : ∀ b, pd b (fun y => sq Gf y * Gf b c y) x =
      pd b (sq Gf) x * Gf b c x + sq Gf x * pd b (Gf b c) x := fun b => by
    have h := (line_hasDerivAt hsd b).mul (line_hasDerivAt (diff_of_contDiffOn hU (hB.smooth b c) hx) b)
    simp only [Function.update_eq_self] at h
    exact pd_of_hasDerivAt h
  rw [Finset.sum_congr rfl fun b _ => hprod b]
  exact div_raw hB hx c

/-! ## smoothness of the clock current -/

section smooth
variable (hbg : MBg U Gf tau lam)
include hbg

lemma quad_cd : ContDiffOn ℝ ∞ (fun y => -∑ a, ∑ b, mat Gf y a b * pd a tau y * pd b tau y) U := by
  have hU := hbg.bg.hU
  have ht := fun a => pd_contDiffOn hU hbg.tau_smooth a
  refine ContDiffOn.neg (ContDiffOn.sum fun a _ => ContDiffOn.sum fun b _ => ?_)
  exact ((hbg.bg.smooth a b).mul (ht a)).mul (ht b)

lemma Qc_pos {x : X} (hx : x ∈ U) : 0 < Qc Gf tau x :=
  Real.sqrt_pos.mpr (hbg.timelike x hx)

lemma Qc_cd : ContDiffOn ℝ ∞ (Qc Gf tau) U :=
  (quad_cd hbg).sqrt fun x hx => (hbg.timelike x hx).ne'

lemma clockCur_cd (mu K : ℝ) (m : Fin 4) : ContDiffOn ℝ ∞ (clockCur mu K Gf tau m) U := by
  have hU := hbg.bg.hU
  have hQ := Qc_cd hbg
  unfold clockCur
  refine (((sq_contDiffOn hbg.bg).mul contDiffOn_const).mul ((hQ.sub contDiffOn_const).div hQ
    fun x hx => (Qc_pos hbg hx).ne')).mul (ContDiffOn.sum fun n _ => ?_)
  exact (hbg.bg.smooth m n).mul (pd_contDiffOn hU hbg.tau_smooth n)

end smooth

/-! ## the matter variation -/

/-- the divergence of the flux, by the product rule. -/
lemma pd_Jm (mu gam K dF0 : ℝ) (hbg : MBg U Gf tau lam) (hV : MVar U δ Kc) {x : X} (hx : x ∈ U) (b : Fin 4) :
    pd b (Jm mu gam K dF0 Gf tau δ b) x =
      -(pd b (clockCur mu K Gf tau b) x * δ.T x + clockCur mu K Gf tau b x * pd b δ.T x) -
        gam * dF0 * (pd b (sq Gf) x * ∑ c, Gf b c x * δ.P c x +
          sq Gf x * ∑ c, (pd b (Gf b c) x * δ.P c x + Gf b c x * pd b (δ.P c) x)) := by
  have hU := hbg.bg.hU
  have hVd := line_hasDerivAt (diff_of_contDiffOn hU (clockCur_cd hbg mu K b) hx) b
  have hT := line_hasDerivAt (diffG hV.cT x) b
  have hS := line_hasDerivAt (diff_of_contDiffOn hU (sq_contDiffOn hbg.bg) hx) b
  have hsum := HasDerivAt.fun_sum (u := Finset.univ) fun c _ =>
    (line_hasDerivAt (bg_dG hbg hx b c) b).mul (line_hasDerivAt (diffG (hV.cP c) x) b)
  have h := ((hVd.mul hT).neg.sub ((hS.mul hsum).const_mul (gam * dF0)))
  simp only [Pi.mul_apply, Function.update_eq_self] at h
  refine pd_of_hasDerivAt (h.congr_of_eventuallyEq (Filter.Eventually.of_forall fun t => ?_))
  simp only [Jm, Pi.neg_apply, Pi.sub_apply, Pi.mul_apply]

/-- I6 the pointwise first variation of the matter density at a P = 0 background: the integrand of (M) plus the
divergence of the explicit flux `Jm`. -/
theorem matter_density_variation (mu gam K : ℝ) {W F : ℝ → ℝ} {dF0 : ℝ} (hW : HasDerivAt W 0 0)
    (hF : HasDerivAt F dF0 0) (hbg : MBg U Gf tau lam) (hV : MVar U δ Kc) {x : X} (hx : x ∈ U) :
    HasDerivAt (fun ε => Ldens mu gam K W F (vj Gf tau lam δ ε x))
      (DmVal mu gam K W F dF0 Gf tau lam δ x + ∑ b, pd b (Jm mu gam K dF0 Gf tau δ b) x) 0 := by
  have hP0 : (bj Gf tau lam x).P = 0 := rfl
  have hdP0 : (bj Gf tau lam x).dP = 0 := by funext b c; exact pd_const 0 b x
  have hj := BHS1.A7.first_var_line (bj Gf tau lam x) (BHS1.A7.kj δ x) mu gam K W F dF0 hW hF hP0 hdP0
    (hbg.bg.det x hx) (hbg.timelike x hx)
  have heq : (fun ε => Ldens mu gam K W F (vj Gf tau lam δ ε x)) =
      fun ε => Ldens mu gam K W F (BHS1.A7.jline (bj Gf tau lam x) (BHS1.A7.kj δ x) ε) :=
    funext fun ε => by rw [vj_line hbg hV hx ε]
  rw [heq]
  refine hj.congr_deriv ?_
  -- the algebra
  have h0 := div_raw hbg.bg hx 0
  have h1 := div_raw hbg.bg hx 1
  have h2 := div_raw hbg.bg hx 2
  have h3 := div_raw hbg.bg hx 3
  have hGm := Gm_bj hbg hx
  have hQ : (bj Gf tau lam x).Q ≠ 0 := (Qc_pos hbg hx).ne'
  have sG : ∀ i j : Fin 4, j < i → Gf i j x = Gf j i x := fun i j _ => hbg.bg.symm i j x hx
  have eG : ∀ a b, (bj Gf tau lam x).G a b = Gf a b x := fun _ _ => rfl
  have eT : ∀ a, (bj Gf tau lam x).T1 a = pd a tau x := fun _ => rfl
  have eS : Sg (bj Gf tau lam x).G = sq Gf x := rfl
  have el : (bj Gf tau lam x).lam = lam x := rfl
  have eV : ∀ b, clockCur mu K Gf tau b x = sq Gf x * (mu ^ 2 / K) *
      (((bj Gf tau lam x).Q - 1) / (bj Gf tau lam x).Q) * ∑ n, Gf b n x * pd n tau x := fun _ => rfl
  simp only [Finset.sum_congr rfl fun b _ => pd_Jm mu gam K dF0 hbg hV hx b]
  simp only [BHS1.A7.Dline, BHS1.A7.piK, BHS1.A7.sK, DmVal, TmF, Tm, Etau, EP, BHS1.A7.kj, eV, hGm, eG, eT, eS,
    el]
  simp only [Fin.sum_univ_four] at h0 h1 h2 h3 ⊢
  simp (disch := decide) only [sG] at h0 h1 h2 h3 ⊢
  linear_combination (gam * dF0 * δ.P 0 x) * h0 + (gam * dF0 * δ.P 1 x) * h1 +
    (gam * dF0 * δ.P 2 x) * h2 + (gam * dF0 * δ.P 3 x) * h3

/-- I7 the flux is C^1 with support in Kc (so its divergence integrates to zero). -/
theorem Jm_smooth (mu gam K dF0 : ℝ) (hbg : MBg U Gf tau lam) (hV : MVar U δ Kc) (b : Fin 4) :
    ContDiff ℝ 1 (Jm mu gam K dF0 Gf tau δ b) ∧ tsupport (Jm mu gam K dF0 Gf tau δ b) ⊆ Kc := by
  have hU := hbg.bg.hU
  have hKc : IsClosed Kc := hV.hG.hK.isClosed
  have hon : ContDiffOn ℝ ∞ (Jm mu gam K dF0 Gf tau δ b) U := by
    unfold Jm
    refine ((clockCur_cd hbg mu K b).mul hV.cT.contDiffOn).neg.sub (contDiffOn_const.mul
      ((sq_contDiffOn hbg.bg).mul (ContDiffOn.sum fun c _ => ?_)))
    exact (hbg.bg.smooth b c).mul (hV.cP c).contDiffOn
  have hzero : ∀ y, y ∉ Kc → Jm mu gam K dF0 Gf tau δ b =ᶠ[nhds y] fun _ => 0 := by
    intro y hy
    have eT := BHS1.A7.ev_zero hV.sT hy
    have eP : ∀ c, δ.P c =ᶠ[nhds y] 0 := fun c => BHS1.A7.ev_zero (hV.sP c) hy
    have eP' : ∀ᶠ z in nhds y, ∀ c, δ.P c z = 0 := by
      rw [Filter.eventually_all]; exact fun c => eP c
    filter_upwards [eT, eP'] with z hz hz'
    simp only [Jm, hz, hz', Pi.zero_apply]
    simp
  refine ⟨contDiff_iff_contDiffAt.mpr fun y => ?_, ?_⟩
  · by_cases hy : y ∈ U
    · exact (hon.contDiffAt (hU.mem_nhds hy)).of_le (by simp)
    · have hy' : y ∉ Kc := fun h => hy (hV.hG.hKU h)
      exact contDiffAt_const.congr_of_eventuallyEq (hzero y hy')
  · refine closure_minimal (fun y hy => ?_) hKc
    by_contra hyK
    exact hy (hzero y hyK).self_of_nhds

/-! ## continuity of the densities -/

section cont
variable (hbg : MBg U Gf tau lam)
include hbg

lemma bj_cont {y0 : X} (hy : y0 ∈ U) :
    (∀ a b, ContinuousAt (fun y => (bj Gf tau lam y).G a b) y0) ∧
    (∀ c a b, ContinuousAt (fun y => (bj Gf tau lam y).dG c a b) y0) ∧
    (∀ a, ContinuousAt (fun y => (bj Gf tau lam y).T1 a) y0) ∧
    (∀ a b, ContinuousAt (fun y => (bj Gf tau lam y).T2 a b) y0) := by
  have hU := hbg.bg.hU
  have hn := hU.mem_nhds hy
  refine ⟨fun a b => ?_, fun c a b => ?_, fun a => ?_, fun a b => ?_⟩
  · exact ((hbg.bg.smooth a b).continuousOn).continuousAt hn
  · exact ((pd_contDiffOn hU (hbg.bg.smooth a b) c).continuousOn).continuousAt hn
  · exact ((pd_contDiffOn hU hbg.tau_smooth a).continuousOn).continuousAt hn
  · exact ((pd_contDiffOn hU (pd_contDiffOn hU hbg.tau_smooth b) a).continuousOn).continuousAt hn

end cont

/-- I8 the densities are continuous on the chart (needed by the fundamental lemma in E). -/
theorem densities_continuousOn (Lam mu gam K : ℝ) (W F : ℝ → ℝ) (dF0 : ℝ) (hbg : MBg U Gf tau lam) :
    (∀ m n, ContinuousOn (EG Lam mu gam K W F Gf tau lam m n) U) ∧ ContinuousOn (Etau mu K Gf tau) U ∧
      ∀ c, ContinuousOn (EP gam dF0 Gf tau lam c) U := by
  have hU := hbg.bg.hU
  have key : ∀ y0 ∈ U, (∀ m n, ContinuousAt (EG Lam mu gam K W F Gf tau lam m n) y0) ∧
      ContinuousAt (Etau mu K Gf tau) y0 ∧ ∀ c, ContinuousAt (EP gam dF0 Gf tau lam c) y0 := by
    intro y0 hy
    have hn := hU.mem_nhds hy
    obtain ⟨cG, cdG, cT1, cT2⟩ := bj_cont hbg hy
    have hd : det4 (bj Gf tau lam y0).G ≠ 0 := (hbg.bg.det y0 hy).ne
    have hQ : (bj Gf tau lam y0).Q ≠ 0 := (Qc_pos hbg hy).ne'
    have cQ := BHS1.A7.cont_Q (bj Gf tau lam) y0 cG cT1
    have cgl := BHS1.A7.cont_gl (bj Gf tau lam) y0 cG hd
    have cA := BHS1.A7.cont_A (bj Gf tau lam) y0 cG cdG cT1 cT2 hd hQ
    have cnu := BHS1.A7.cont_nu (bj Gf tau lam) y0 cG cT1 hQ
    have cS : ContinuousAt (sq Gf) y0 := ((sq_contDiffOn hbg.bg).continuousOn).continuousAt hn
    have cl : ContinuousAt lam y0 := (hbg.lam_smooth.continuousOn).continuousAt hn
    refine ⟨fun m n => ?_, ?_, fun c => ?_⟩
    · have cE : ContinuousAt (EinG Gf Lam m n) y0 := ((EinG_cd hbg.bg Lam m n).continuousOn).continuousAt hn
      have hT : (fun y => TmF mu gam K W F Gf tau lam m n y) = fun y =>
          -(mu ^ 2 * ((bj Gf tau lam y).Q - 1) * (bj Gf tau lam y).T1 m * (bj Gf tau lam y).T1 n / (2 * K) /
            (bj Gf tau lam y).Q) -
          (1 / 2) * gl (bj Gf tau lam y).G n m * (mu ^ 2 * ((bj Gf tau lam y).Q - 1) ^ 2 / (2 * K) - W 0 - gam * F 0) := by
        funext y; simp only [TmF, Tm, div_mul_eq_div_div]
      have cT : ContinuousAt (fun y => TmF mu gam K W F Gf tau lam m n y) y0 := by
        rw [hT]
        exact ((((continuousAt_const.mul (cQ.sub continuousAt_const)).mul (cT1 m)).mul (cT1 n)).div_const _ |>.div
          cQ hQ).neg.sub ((continuousAt_const.mul (cgl n m)).mul
            ((((continuousAt_const.mul ((cQ.sub continuousAt_const).pow 2)).div_const _).sub continuousAt_const).sub
              continuousAt_const))
      exact cS.mul ((cE.div_const _).add cT)
    · unfold Etau
      exact BHS1.A7.cfs fun m _ => ((pd_contDiffOn hU (clockCur_cd hbg mu K m) m).continuousOn).continuousAt hn
    · unfold EP
      exact cS.mul ((continuousAt_const.mul (BHS1.A7.cfs fun b _ => (cG c b).mul (cA b))).add (cl.mul (cnu c)))
  refine ⟨fun m n => fun y hy => ((key y hy).1 m n).continuousWithinAt, fun y hy => (key y hy).2.1.continuousWithinAt,
    fun c => fun y hy => ((key y hy).2.2 c).continuousWithinAt⟩


/-- E0 the metric density is symmetric on the chart. -/
theorem EG_symm (Lam mu gam K : ℝ) (W F : ℝ → ℝ) (hbg : MBg U Gf tau lam) {x : X} (hx : x ∈ U) (m n : Fin 4) :
    EG Lam mu gam K W F Gf tau lam m n x = EG Lam mu gam K W F Gf tau lam n m x := by
  have hsym : ∀ a b, (bj Gf tau lam x).G a b = (bj Gf tau lam x).G b a := fun a b => hbg.bg.symm a b x hx
  unfold EG TmF Tm EinG
  rw [RicG_symm hbg.bg hx m n, low_symm hbg.bg hx m n, gl_symm _ hsym n m]
  ring

end FEQ1
end
