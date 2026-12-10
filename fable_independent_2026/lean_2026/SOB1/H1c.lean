import SOB1.Lattice

/-!
# SOB1.H1c — A2 stage R2-T0: H^1_0 membership from a weak gradient

* `H1_of_chi` (spectral core, generalising A1's `test_mem_H10`): w in L^2(Q) and H in L^2(Q; R^d) with
  int chi H_i = -int w d_i chi for the mixed cosine-sine systems chi^(i) are U b and Grad b for one b in V.
* `H1c_mem` (R2-T0): if w and H vanish outside Q and int w d_i psi = -int H_i psi (over R^d) for every C^1 function
  psi on R^d, then w = U b and H = Grad b a.e. on Q for one b in V. (Vanishing outside Q with the relation for all
  C^1 psi is the statement that the zero extension is H^1(R^d): no boundary term.)
* `U_weak`: for every a in V and every test function psi on Q, int U a d_i psi = -int (Grad a)_i psi.
-/

open MeasureTheory Real Set Filter

namespace SOB1

namespace Box

variable {n : ℕ} (B : Box n)

theorem inner_memLp {f g : Pt n → ℝ} (hf : MemLp f 2 B.μ) (hg : MemLp g 2 B.μ) :
    inner ℝ (hf.toLp f) (hg.toLp g) = ∫ x, f x * g x ∂B.μ := by
  rw [L2.inner_def]
  refine integral_congr_ae ?_
  filter_upwards [hf.coeFn_toLp, hg.coeFn_toLp] with x h1 h2
  rw [h1, h2, inner_real]

theorem inner_memLpV {f g : Pt n → Vec n} (hf : MemLp f 2 B.μ) (hg : MemLp g 2 B.μ) :
    inner ℝ (hf.toLp f) (hg.toLp g) = ∫ x, ∑ i, f x i * g x i ∂B.μ := by
  rw [L2.inner_def]
  refine integral_congr_ae ?_
  filter_upwards [hf.coeFn_toLp, hg.coeFn_toLp] with x h1 h2
  rw [h1, h2, PiLp.inner_apply]
  simp only [inner_real]

theorem comp_memLp {H : Pt n → Vec n} (hH : MemLp H 2 B.μ) (i : Fin (n + 1)) :
    MemLp (fun x => H x i) 2 B.μ :=
  (EuclideanSpace.proj i : Vec n →L[ℝ] ℝ).comp_memLp' hH

/-- the spectral core of R2-T0 -/
theorem H1_of_chi {w : Pt n → ℝ} {H : Pt n → Vec n} (hw : MemLp w 2 B.μ) (hH : MemLp H 2 B.μ)
    (hrel : ∀ i m, ∫ x, B.chi i m x * H x i ∂B.μ = -∫ x, w x * ELV1.D3.pdi (B.chi i m) i x ∂B.μ) :
    ∃ b : V n, (B.U b : Pt n → ℝ) =ᵐ[B.μ] w ∧ (B.Grad b : Pt n → Vec n) =ᵐ[B.μ] H := by
  have hc : ∀ i, MemLp (fun x => H x i) 2 B.μ := fun i => B.comp_memLp hH i
  set wL := hw.toLp w
  set DL : Fin (n + 1) → B.L2Q := fun i => (hc i).toLp _
  set GE : B.Y := hH.toLp H
  set c : Mode n → ℝ := fun k => ∫ x, B.phi k x * w x ∂B.μ
  set b : Mode n → ℝ := fun k => sqrt (B.lam k) * c k
  have hchi : ∀ i m, inner ℝ (B.chiL i m) (DL i) = ∫ x, B.chi i m x * H x i ∂B.μ :=
    fun i m => B.inner_memLp (B.memLp_of_continuous (B.chi_continuous i m) 2) (hc i)
  have hemb : ∀ i k, inner ℝ (B.chiL i (emb i k)) (DL i) = B.ck k i * c k := by
    intro i k
    rw [hchi, hrel, ← integral_neg]
    simp only [c]
    rw [← integral_const_mul]
    refine integral_congr_ae (Filter.Eventually.of_forall fun x => ?_)
    simp only [B.pdi_chi_emb]; ring
  have hzero : ∀ i m, m i = 0 → inner ℝ (B.chiL i m) (DL i) = 0 := by
    intro i m hm
    rw [hchi, hrel]
    simp [B.pdi_chi_zero i m hm]
  have hpar : ∀ i, HasSum (fun k => (B.ck k i * c k) * (B.ck k i * c k)) (inner ℝ (DL i) (DL i)) := by
    intro i
    have h := (B.chiB i).hasSum_inner_mul_inner (DL i) (DL i)
    rw [B.chiB_coe] at h
    have h' : HasSum (fun m => inner ℝ (B.chiL i m) (DL i) * inner ℝ (B.chiL i m) (DL i))
        (inner ℝ (DL i) (DL i)) := by
      refine h.congr_fun ?_
      intro m; rw [real_inner_comm]
    rw [← (emb_injective i).hasSum_iff] at h'
    · refine h'.congr_fun ?_
      intro k; simp only [Function.comp, hemb]
    · intro m hm
      by_cases h0 : m i = 0
      · rw [hzero i m h0, zero_mul]
      · exact absurd ⟨_, (emb_of_pos i m h0).symm⟩ hm
  have hsum := hasSum_sum (s := Finset.univ) fun i _ => hpar i
  have hGG : inner ℝ GE GE = ∑ i, inner ℝ (DL i) (DL i) := by
    rw [B.inner_memLpV hH hH]
    simp only [DL, B.inner_memLp (hc _) (hc _)]
    rw [← integral_finsetSum (μ := B.μ) Finset.univ (f := fun i x => H x i * H x i)
      (fun i _ => (hc i).integrable_mul (hc i))]
  have hb2 : HasSum (fun k => b k * b k) (inner ℝ GE GE) := by
    rw [hGG]
    refine hsum.congr_fun ?_
    intro k
    simp only [b]
    rw [show sqrt (B.lam k) * c k * (sqrt (B.lam k) * c k) = (sqrt (B.lam k) * sqrt (B.lam k)) * (c k * c k) by ring,
      Real.mul_self_sqrt (B.lam_pos k).le, ← B.sum_ck_sq k, Finset.sum_mul]
    refine Finset.sum_congr rfl fun i _ => ?_
    ring
  have hmem : Memℓp b 2 := by
    refine memℓp_gen ?_
    refine hb2.summable.congr fun k => ?_
    simp [Real.norm_eq_abs, sq]
  set bV : V n := ⟨b, hmem⟩
  have hbV : ∀ k, bV k = b k := fun k => rfl
  have hgc : ∀ k, inner ℝ (B.gradL k) GE = b k := by
    intro k
    unfold gradL
    rw [B.inner_memLpV (B.memLp_of_continuous (B.evec_continuous k) 2) hH]
    have e : ∀ x, ∑ i, B.evec k x i * H x i
        = ∑ i, (B.ck k i / sqrt (B.lam k)) * (B.chi i (emb i k) x * H x i) := by
      intro x
      simp only [evec, B.dphi_eq]
      refine Finset.sum_congr rfl fun i _ => ?_
      ring
    simp_rw [e]
    rw [integral_finsetSum (μ := B.μ) Finset.univ
      (f := fun i x => B.ck k i / sqrt (B.lam k) * (B.chi i (emb i k) x * H x i))
      (fun i _ => ((B.memLp_of_continuous (B.chi_continuous i _) 2).integrable_mul (hc i)).const_mul _)]
    simp_rw [integral_const_mul, ← hchi, hemb]
    simp only [b]
    rw [show ∑ i, B.ck k i / sqrt (B.lam k) * (B.ck k i * c k)
        = (∑ i, B.ck k i * B.ck k i) / sqrt (B.lam k) * c k by
          rw [Finset.sum_div, Finset.sum_mul]; refine Finset.sum_congr rfl fun i _ => ?_; ring,
      B.sum_ck_sq]
    have hs := Real.sqrt_pos.2 (B.lam_pos k)
    congr 1
    rw [div_eq_iff hs.ne']; exact (Real.mul_self_sqrt (B.lam_pos k).le).symm
  have hGradEq : B.Grad bV = GE := by
    have h1 : inner ℝ GE (B.Grad bV) = inner ℝ GE GE := by
      refine (B.Grad_inner_hasSum bV GE).unique ?_
      refine hb2.congr_fun fun k => ?_
      rw [hbV, real_inner_comm, hgc]
    have h2 : inner ℝ (B.Grad bV) (B.Grad bV) = inner ℝ GE GE := by
      refine (B.Grad_inner_hasSum bV (B.Grad bV)).unique ?_
      refine hb2.congr_fun fun k => ?_
      rw [hbV, real_inner_comm, B.Grad_coeff]
    have h3 : inner ℝ (GE - B.Grad bV) (GE - B.Grad bV) = (0 : ℝ) := by
      rw [inner_sub_left, inner_sub_right, inner_sub_right, real_inner_comm GE (B.Grad bV), h1, h2]
      ring
    exact (sub_eq_zero.1 (inner_self_eq_zero.1 h3)).symm
  have hUEq : B.U bV = wL := by
    have h1 := B.U_hasSum bV
    have h2 := B.phiB.hasSum_repr wL
    simp only [HilbertBasis.repr_apply_apply, B.phiB_coe] at h2
    refine h1.unique (h2.congr_fun fun k => ?_)
    congr 1
    rw [hbV]
    simp only [b]
    rw [mul_div_cancel_left₀ _ (Real.sqrt_pos.2 (B.lam_pos k)).ne']
    exact (B.inner_memLp (B.memLp_of_continuous (B.phi_continuous k) 2) hw).symm
  refine ⟨bV, ?_, ?_⟩
  · rw [hUEq]; exact hw.coeFn_toLp
  · rw [hGradEq]; exact hH.coeFn_toLp

theorem integral_mu_eq {f : Pt n → ℝ} (hf : ∀ x ∉ B.Q, f x = 0) : ∫ x, f x ∂B.μ = ∫ x, f x := by
  unfold μ; exact setIntegral_eq_integral_of_forall_compl_eq_zero hf

/-- R2-T0 `H1c_mem` -/
theorem H1c_mem {w : Pt n → ℝ} {H : Pt n → Vec n} (hw : MemLp w 2 B.μ) (hH : MemLp H 2 B.μ)
    (hw0 : ∀ x ∉ B.Q, w x = 0) (hH0 : ∀ x ∉ B.Q, H x = 0)
    (hrel : ∀ ψ : Pt n → ℝ, ContDiff ℝ 1 ψ → ∀ i, ∫ x, w x * ELV1.D3.pdi ψ i x = -∫ x, H x i * ψ x) :
    ∃ b : V n, (B.U b : Pt n → ℝ) =ᵐ[B.μ] w ∧ (B.Grad b : Pt n → Vec n) =ᵐ[B.μ] H := by
  refine B.H1_of_chi hw hH fun i m => ?_
  have h := hrel (B.chi i m) (B.chi_contDiff i m) i
  rw [B.integral_mu_eq (f := fun x => B.chi i m x * H x i) (fun x hx => by simp [hH0 x hx]),
    B.integral_mu_eq (f := fun x => w x * ELV1.D3.pdi (B.chi i m) i x) (fun x hx => by simp [hw0 x hx]), h, neg_neg]
  exact integral_congr_ae (Filter.Eventually.of_forall fun x => mul_comm _ _)

/-- the vector psi e_i -/
noncomputable def ev (i : Fin (n + 1)) (ψ : Pt n → ℝ) (x : Pt n) : Vec n := WithLp.toLp 2 (Pi.single i (ψ x))

theorem ev_continuous (i : Fin (n + 1)) {ψ : Pt n → ℝ} (hψ : Continuous ψ) : Continuous (ev i ψ) := by
  unfold ev
  exact (PiLp.continuous_toLp 2 _).comp (continuous_pi fun j => by
    by_cases h : j = i
    · subst h; simpa using hψ
    · simp only [Pi.single_apply, h, if_false]; exact continuous_const)

theorem inner_ev (v : Vec n) (i : Fin (n + 1)) (ψ : Pt n → ℝ) (x : Pt n) : inner ℝ v (ev i ψ x) = v i * ψ x := by
  simp [ev, PiLp.inner_apply, inner_real, Pi.single_apply, mul_comm]

/-- the weak gradient of U a against test functions on Q -/
theorem U_weak (a : V n) {ψ : Pt n → ℝ} (hψ : ELV1.D3.IsTestU B.Q ψ) (i : Fin (n + 1)) :
    ∫ x, (B.U a : Pt n → ℝ) x * ELV1.D3.pdi ψ i x ∂B.μ = -∫ x, (B.Grad a : Pt n → Vec n) x i * ψ x ∂B.μ := by
  have hc1 : ContDiff ℝ 1 ψ := hψ.1
  have hd : Continuous (ELV1.D3.pdi ψ i) := pdi_continuous hc1 i
  have hcψ : Continuous ψ := hc1.continuous
  set P := (B.memLp_of_continuous hd 2).toLp _
  set PE := (B.memLp_of_continuous (ev_continuous i hcψ) 2).toLp _
  have e1 : ∫ x, (B.U a : Pt n → ℝ) x * ELV1.D3.pdi ψ i x ∂B.μ = inner ℝ P (B.U a) := by
    rw [L2.inner_def]; refine integral_congr_ae ?_
    filter_upwards [MemLp.coeFn_toLp (B.memLp_of_continuous hd 2)] with x hx
    rw [hx, inner_real, mul_comm]
  have e2 : ∫ x, (B.Grad a : Pt n → Vec n) x i * ψ x ∂B.μ = inner ℝ PE (B.Grad a) := by
    rw [L2.inner_def]; refine integral_congr_ae ?_
    filter_upwards [MemLp.coeFn_toLp (B.memLp_of_continuous (ev_continuous i hcψ) 2)] with x hx
    rw [hx, real_inner_comm, inner_ev]
  rw [e1, e2]
  have h1 := (B.U_hasSum a).mapL (innerSL ℝ P)
  simp only [innerSL_apply_apply, inner_smul_right] at h1
  have h2 := (B.Grad_inner_hasSum a PE).neg
  refine h1.unique (h2.congr_fun fun k => ?_)
  have hP : inner ℝ P (B.phiL k) = ∫ x, ELV1.D3.pdi ψ i x * B.phi k x ∂B.μ := by
    unfold phiL; rw [B.inner_cont hd (B.phi_continuous k)]
  have hG : inner ℝ PE (B.gradL k) = (∫ x, ψ x * B.dphi k i x ∂B.μ) / sqrt (B.lam k) := by
    unfold gradL
    rw [B.inner_toLp (ev_continuous i hcψ) (B.evec_continuous k), ← integral_div]
    refine integral_congr_ae (Filter.Eventually.of_forall fun x => ?_)
    show inner ℝ (ev i ψ x) (B.evec k x) = ψ x * B.dphi k i x / sqrt (B.lam k)
    rw [real_inner_comm, inner_ev]
    simp [evec]; ring
  have hibp : ∫ x, ELV1.D3.pdi ψ i x * B.phi k x ∂B.μ = -∫ x, ψ x * B.dphi k i x ∂B.μ := by
    have h := B.ibp_slot ((B.phi_contDiff k).of_le (by norm_num)) hψ i
    rw [B.pdi_phi] at h
    rw [← h]; refine integral_congr_ae (Filter.Eventually.of_forall fun x => ?_); ring
  rw [hP, hG, hibp]
  ring

end Box

end SOB1
