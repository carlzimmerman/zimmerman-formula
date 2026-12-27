import LCC15_Rate2
/-! Matter in a world made of flat sheets: how fast its places and its momentum change. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC15
open LCC1 LCC2 LCC3 LCC13
open LCC4 (emb emb_zero emb_succ)
open LCC9 (Glued cube)
open Rate

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}

/-- the way one step along the side i -/
noncomputable def Rate.go (i : Fin 3) : (ℝ × ℝ × Space) × Event := ((0, 0, 0), emb (EuclideanSpace.single i 1))
/-- MATTER'S OWN EQUATION AT A PLACE: the momentum changes as the action does when the bit is put elsewhere -/
theorem Rate.mom_law (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (ht : t ∈ J) {e : Event} (he : e 0 = t) (j : Fin k) (i : Fin 3) :
    (K j).M (place e) * D 0 (fun z => S.mom j z i) e = -fderiv ℝ (Bit S (K j).f) (qv K S j e) (go i) := by
  have J' : ∀ {z : Event}, z 0 = t → z 0 ∈ J := fun h => by rwa [h]
  have cM : Continuous fun e : Event => (K j).M (place e) := (hK.smooth j).1.comp place_cont
  have fM : Fn A t fun e => (K j).M (place e) := ⟨fun _ _ => cM.continuousAt, (hK.glued j).1⟩
  have g1 : Fn A t (D 0 fun z => S.mom j z i) := ⟨fun e he => D_ca (mom_c1 M (J' he) j i) 0, ((glue_mom M j).map fun m => m i).D 0⟩
  have g2 : Fn A t fun e => fderiv ℝ (Bit S (K j).f) (qv K S j e) (go i) := ⟨fun e he =>
    (ContinuousAt.comp (g := fderiv ℝ (Bit S (K j).f)) (f := qv K S j) (((Bit_at M (J' he) j).fderiv_right (m := 0) (by simp)).continuousAt) ((par1_ca hK M (J' he) j).prodMk (M.spot_ca (J' he) j))).clm_apply continuousAt_const,
    (Bit_glue hK M j).map fun L => L (go i)⟩
  have f : Fn A t fun e => (K j).M (place e) * D 0 (fun z => S.mom j z i) e + fderiv ℝ (Bit S (K j).f) (qv K S j e) (go i) := by fn
  suffices h : ∀ e, e 0 = t → (K j).M (place e) * D 0 (fun z => S.mom j z i) e + fderiv ℝ (Bit S (K j).f) (qv K S j e) (go i) = 0 from by linarith [h e he]
  refine quiet hA f.c f.g fun φ hφ gφ => ?_
  have t1 : Test A t φ := .ofs hφ gφ
  have fφ := t1.fn
  have c := still_c1 t1
  have gψ : Glued A (still t φ) := still_glue gφ
  let ζ : Event → Space := fun e => still t φ e • EuclideanSpace.single i 1
  have cζ : ∀ e, ContDiffAt ℝ 1 ζ e := fun e => (c e).smul contDiffAt_const
  have gζ : Glued A ζ := gψ.map fun x => x • EuclideanSpace.single i 1
  have dζ : ∀ e, fderiv ℝ ζ e (Pi.single 0 1) = 0 := fun e => by
    have h := ((c e).differentiableAt (by simp)).hasFDerivAt.smul_const (EuclideanSpace.single i (1 : ℝ))
    rw [h.fderiv]
    show (fderiv ℝ (still t φ) e (Pi.single 0 1)) • EuclideanSpace.single i (1 : ℝ) = 0
    rw [show fderiv ℝ (still t φ) e (Pi.single 0 1) = 0 from still_rate t1 e, zero_smul]
  have law : LCC13.Sum A t (fun e => (K j).M (place e) * (D 0 (fun z => S.mom j z i) e * φ e)) = -LCC13.Sum A t fun e => fderiv ℝ (Bit S (K j).f) (qv K S j e) ((0, 0, 0), emb (ζ e)) := by
    have a := place_law oJ hA hK M ht j (fun e _ => cζ e) gζ
    simp only [dζ] at a
    have b := (Sum_ddt' oJ hA ht (hK.smooth j).1 (hK.glued j).1 (f := fun e => S.mom j e i * still t φ e) (fun e he => (mom_c1 M he j i).mul (c e)) (fun e m => by
      have x := congrFun (glue_mom M j e m) i; have y := gψ e m; simp only at x y ⊢; rw [x, y])).neg
    have q : (-fun s => LCC13.Sum A s fun e => (K j).M (place e) * (S.mom j e i * still t φ e)) = fun s => LCC13.Sum A s fun e => -((K j).M (place e) * ∑ m, S.mom j e m * ζ e m) := by
      funext s; show -LCC13.Sum A s _ = _
      rw [← Sum_neg]; refine Sum_congr fun e _ => ?_
      congr 2
      have : ∀ m, ζ e m = if m = i then still t φ e else 0 := fun m => by
        show still t φ e * (EuclideanSpace.single i (1 : ℝ) : Space) m = _; rw [PiLp.single_apply]; simp
      simp [this]
    rw [q] at b
    have u := b.unique a
    rw [← u, neg_neg]
    refine Sum_congr fun e he => ?_
    have d1 : DifferentiableAt ℝ (fun z => S.mom j z i) e := (mom_c1 M (J' he) j i).differentiableAt (by simp)
    have d2 : DifferentiableAt ℝ (still t φ) e := (c e).differentiableAt (by simp)
    rw [D_mul d1 d2, still_rate t1, still_on he]; ring
  have lin : LCC13.Sum A t (fun e => fderiv ℝ (Bit S (K j).f) (qv K S j e) ((0, 0, 0), emb (ζ e))) = LCC13.Sum A t fun e => fderiv ℝ (Bit S (K j).f) (qv K S j e) (go i) * φ e := Sum_congr fun e he => by
    have : (((0, 0, 0), emb (ζ e)) : (ℝ × ℝ × Space) × Event) = φ e • go i := by
      show _ = ((φ e • (0, 0, 0) : ℝ × ℝ × Space), φ e • emb (EuclideanSpace.single i 1))
      rw [← map_smul, ← still_on he (φ := φ)]; congr 1; simp
    rw [this, map_smul, smul_eq_mul, mul_comm]
  rw [lin] at law
  rw [Sum_congr (g := fun e => (K j).M (place e) * (D 0 (fun z => S.mom j z i) e * φ e) + fderiv ℝ (Bit S (K j).f) (qv K S j e) (go i) * φ e) fun e _ => by ring, SFadd (by fn) (by fn), law]; ring

section eqs
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (F : Flat K J S) (ht : t ∈ J)
/-- the speed of a bit -/
noncomputable def Rate.uu (S : Story k) (j : Fin k) (e : Event) : ℝ := dash (S.F.v j) e 0
include oJ F in
lemma Rate.dash_none {e : Event} (he : e 0 ∈ J) (j : Fin k) : dash (S.F.v j) e 1 = 0 ∧ dash (S.F.v j) e 2 = 0 := by
  constructor
  · show D 0 (fun z => S.F.v j z 1) e = 0
    rw [close oJ (F' := fun _ => 0) (fun z hz => (F.places j z hz).2.1) he]; exact D_none _ _
  · show D 0 (fun z => S.F.v j z 2) e = 0
    rw [close oJ (F' := fun _ => 0) (fun z hz => (F.places j z hz).2.2) he]; exact D_none _ _
include F in
lemma Rate.spot_pt (ht : t ∈ J) (j : Fin k) (q : ℝ) : spot (S.F.v j) (pt t q) = pt t (LX S j t q) := by
  have p := F.places j (pt t q) ht
  unfold spot; funext c; refine Fin.cases rfl (fun i => ?_) c
  fin_cases i
  · rfl
  · show (0 : ℝ) + S.F.v j (pt t q) 1 = 0; rw [p.2.1, add_zero]
  · show (0 : ℝ) + S.F.v j (pt t q) 2 = 0; rw [p.2.2, add_zero]
section one
include oJ M F
variable {e : Event} (he : e 0 ∈ J) (j : Fin k)
include he
lemma Rate.own_sq : S.own j e ^ 2 = S.N (spot (S.F.v j) e) ^ 2 - aa S (spot (S.F.v j) e) ^ 2 * uu S j e ^ 2 := by
  have d := dash_none oJ F he j
  have o := own_pos M he j
  rw [show S.own j e ^ 2 = _ from Real.sq_sqrt (Real.sqrt_pos.1 o).le, sq_flat M F (e := spot (S.F.v j) e) he _ d.1 d.2]; rfl
lemma Rate.mom0 : S.mom j e 0 = aa S (spot (S.F.v j) e) ^ 2 * uu S j e / S.own j e := by
  have d := dash_none oJ F he j
  unfold Story.mom; rw [h_diag M F (e := spot (S.F.v j) e) he]; simp [Fin.sum_univ_three, uu]
/-- what a bit feels along the height -/
lemma Rate.force (kpe : D 1 S.kp (spot (S.F.v j) e) = 0) : fderiv ℝ (Bit S (K j).f) (qv K S j e) (go 0) =
    (K j).M (place e) * ((S.N (spot (S.F.v j) e) * D 1 S.N (spot (S.F.v j) e) - aa S (spot (S.F.v j) e) * D 1 (aa S) (spot (S.F.v j) e) * uu S j e ^ 2) / S.own j e)
      + (K j).m (place e) * ((K j).f * D 1 S.Y (spot (S.F.v j) e)) := by
  set z := spot (S.F.v j) e with hz
  have hz' : z 0 ∈ J := he
  have d := dash_none oJ F he j
  have o := own_pos M he j
  have eg : emb (EuclideanSpace.single 0 1 : Space) = (Pi.single 1 1 : Event) := by
    funext c; refine Fin.cases ?_ (fun i => ?_) c
    · rw [emb_zero]; simp
    · rw [emb_succ]; fin_cases i <;> simp [Pi.single_apply, Fin.ext_iff]
  refine (Bit_line M he j (go 0)).unique ?_
  have lN := D_line ((n1 M hz').differentiableAt (by simp)) 1
  have la := D_line (a_d M hz') 1
  have lY := D_line ((Y_c1 M hz').differentiableAt (by simp)) 1
  have lk := D_line ((kp_c1 M hz').differentiableAt (by simp)) 1
  have i0 : S.N (z + (0 : ℝ) • Pi.single 1 1) ^ 2 - aa S (z + (0 : ℝ) • Pi.single 1 1) ^ 2 * uu S j e ^ 2 = S.own j e ^ 2 := by rw [zero_smul, add_zero, own_sq oJ M F he j]
  have L := ((((lN.fun_pow 2).fun_sub ((la.fun_pow 2).mul_const (uu S j e ^ 2))).sqrt (by rw [i0]; positivity)).const_mul ((K j).M (place e))).fun_add (((lY.const_mul (K j).f).fun_add lk).const_mul ((K j).m (place e)))
  refine (L.congr_of_eventuallyEq (Eventually.of_forall fun r => ?_)).congr_deriv ?_
  · have hr : (z + r • (Pi.single 1 1 : Event)) 0 ∈ J := by simpa using hz'
    show Lump ((K j).M (place e) + r * 0) ((K j).m (place e) + r * 0) _ (S.N (z + r • emb (EuclideanSpace.single 0 1))) (S.h (z + r • emb (EuclideanSpace.single 0 1))) (S.N (z + r • emb (EuclideanSpace.single 0 1)) * S.F.y (z + r • emb (EuclideanSpace.single 0 1))) (S.N (z + r • emb (EuclideanSpace.single 0 1)) * S.F.kap (z + r • emb (EuclideanSpace.single 0 1))) (dash (S.F.v j) e + r • (0 : Space)) = _
    rw [eg, smul_zero, add_zero, mul_zero, add_zero, add_zero]
    unfold Lump; rw [sq_flat M F hr _ d.1 d.2]; rfl
  · rw [i0, Real.sqrt_sq o.le, kpe]; simp only [zero_smul, add_zero]; field_simp; ring
end one

include oJ hA hK M F ht
/-- energy per rest mass, by the momentum -/
lemma Rate.gam_L (j : Fin k) (q : ℝ) : Lg S j t q = S.gam j (pt t q) ∧ Lw S j t q = aa S (pt t (LX S j t q)) * bb S (pt t (LX S j t q)) * uu S j (pt t q) / S.own j (pt t q) := by
  have he : (pt t q) 0 ∈ J := ht
  have hz : (pt t (LX S j t q)) 0 ∈ J := ht
  have a := a0 M hz; have b := b0 M hz; have o := own_pos M he j; have n := M.N.2 _ hz
  have o2 := own_sq oJ M F he j; have m := mom0 oJ M F he j
  rw [spot_pt F ht] at o2 m
  have W : Lw S j t q = aa S (pt t (LX S j t q)) * bb S (pt t (LX S j t q)) * uu S j (pt t q) / S.own j (pt t q) := by
    unfold Lw; rw [m]; show _ / (aa S (pt t (LX S j t q)) / bb S (pt t (LX S j t q))) = _; field_simp
  refine ⟨?_, W⟩
  unfold Lg; rw [W]; unfold Story.gam; rw [spot_pt F ht]
  rw [show S.N (pt t (LX S j t q)) / S.own j (pt t q) = √((S.N (pt t (LX S j t q)) / S.own j (pt t q)) ^ 2) from (Real.sqrt_sq (by positivity)).symm]
  congr 1; show 1 + _ / bb S (pt t (LX S j t q)) ^ 2 = _
  field_simp; linarith
/-- where a bit stands -/
theorem rate_X (j : Fin k) (q : ℝ) : HasDerivAt (fun s => LX S j s q) (LN S t (LX S j t q) * Lw S j t q / (Lb S t (LX S j t q) ^ 2 * Lr S t (LX S j t q) * Lg S j t q)) t := by
  have he : (pt t q) 0 ∈ J := ht
  have hz : (pt t (LX S j t q)) 0 ∈ J := ht
  have a := (a0 M hz).ne'; have b := (b0 M hz).ne'; have o := (own_pos M he j).ne'; have n := (M.N.2 _ hz).ne'
  have x := (d_t (f := fun z => S.F.v j z 0) ((M.v1 he j 0).differentiableAt (by simp))).const_add q
  refine x.congr_deriv ?_
  obtain ⟨g, W⟩ := gam_L oJ hA hK M F ht j q
  rw [g, W]; unfold Story.gam; rw [spot_pt F ht]
  show uu S j (pt t q) = S.N (pt t (LX S j t q)) * _ / (bb S (pt t (LX S j t q)) ^ 2 * (aa S (pt t (LX S j t q)) / bb S (pt t (LX S j t q))) * _)
  field_simp
/-- how a bit's momentum changes -/
theorem rate_w (j : Fin k) (q : ℝ) (h : Km K j q ≠ 0) : HasDerivAt (fun s => Lw S j s q)
    (-(Lg S j t q / Lr S t (LX S j t q)) * deriv (LN S t) (LX S j t q) - Kc K j q * (K j).f / Km K j q * deriv (LY S t) (LX S j t q) / Lr S t (LX S j t q)
      - 3 * LN S t (LX S j t q) * LQ S t (LX S j t q) * Lw S j t q / Lb S t (LX S j t q) ^ 3
      + LN S t (LX S j t q) * Lw S j t q ^ 2 * deriv (LB S t) (LX S j t q) / (Lr S t (LX S j t q) * Lb S t (LX S j t q) ^ 2 * Lg S j t q)) t := by
  have he : (pt t q) 0 ∈ J := ht
  have hz : (pt t (LX S j t q)) 0 ∈ J := ht
  have a := (a0 M hz).ne'; have b := (b0 M hz).ne'; have o := (own_pos M he j).ne'; have n := (M.N.2 _ hz).ne'
  have law := mom_law oJ hA hK M ht (e := pt t q) rfl j 0
  have kp := kp_even oJ hA hK M (e := spot (S.F.v j) (pt t q)) he 0
  rw [force oJ M F he j kp, spot_pt F ht] at law
  have ms : (K j).M (place (pt t q)) = Km K j q := rfl
  have cs : (K j).m (place (pt t q)) = Kc K j q := rfl
  rw [ms, cs] at law
  -- the ratio r where the bit stands, as it goes
  have rr := D_at_spot (v := S.F.v j) (F := fun z => aa S z / bb S z) (e := pt t q) (fun i => (M.v1 he j i).differentiableAt (by simp)) (by rw [spot_pt F ht]; exact r_d M hz)
  have dn := dash_none oJ F he j
  rw [spot_pt F ht, Fin.sum_univ_three, dn.1, dn.2, zero_mul, zero_mul, add_zero, add_zero, r_dt oJ M F ht hz] at rr
  have rd : DifferentiableAt ℝ (fun z => aa S (spot (S.F.v j) z) / bb S (spot (S.F.v j) z)) (pt t q) :=
    DifferentiableAt.comp (g := fun z => aa S z / bb S z) (f := spot (S.F.v j)) (pt t q) (by rw [spot_pt F ht]; exact r_d M hz) ((spot_c1 M he j).differentiableAt (by simp))
  have l1 := d_t (f := fun z => S.mom j z 0) ((mom_c1 M he j 0).differentiableAt (by simp))
  have l2 := d_t rd
  have r0 : aa S (spot (S.F.v j) (pt t q)) / bb S (spot (S.F.v j) (pt t q)) ≠ 0 := by rw [spot_pt F ht]; exact div_ne_zero a b
  have l := l1.fun_div l2 r0
  have rx : D (0 : Fin 3).succ (fun z => aa S z / bb S z) (pt t (LX S j t q)) = (D 1 (aa S) (pt t (LX S j t q)) * bb S (pt t (LX S j t q)) - aa S (pt t (LX S j t q)) * D 1 (bb S) (pt t (LX S j t q))) / bb S (pt t (LX S j t q)) ^ 2 :=
    (d_x (r_d M hz)).unique ((d_x (a_d M hz)).fun_div (d_x (b_d M hz)) b)
  have near : (fun s => Lw S j s q) =ᶠ[𝓝 t] fun s => S.mom j (pt s q) 0 / (aa S (spot (S.F.v j) (pt s q)) / bb S (spot (S.F.v j) (pt s q))) := by
    filter_upwards [oJ.mem_nhds ht] with s hs
    rw [spot_pt F hs]; rfl
  refine (l.congr_of_eventuallyEq near).congr_deriv ?_
  have m := mom0 oJ M F he j
  have o2 := own_sq oJ M F he j
  rw [spot_pt F ht] at m o2
  have dN : deriv (LN S t) (LX S j t q) = D 1 S.N (pt t (LX S j t q)) := (d_x ((n1 M hz).differentiableAt (by simp))).deriv
  have dY : deriv (LY S t) (LX S j t q) = D 1 S.Y (pt t (LX S j t q)) := (d_x ((Y_c1 M hz).differentiableAt (by simp))).deriv
  have dB : deriv (LB S t) (LX S j t q) = D 1 (bb S) (pt t (LX S j t q)) / bb S (pt t (LX S j t q)) := ((d_x (b_d M hz)).log b).deriv
  have dm : D 0 (fun z => S.mom j z 0) (pt t q) = -((S.N (pt t (LX S j t q)) * D 1 S.N (pt t (LX S j t q)) - aa S (pt t (LX S j t q)) * D 1 (aa S) (pt t (LX S j t q)) * uu S j (pt t q) ^ 2) / S.own j (pt t q)
      + Kc K j q * (K j).f / Km K j q * D 1 S.Y (pt t (LX S j t q))) := by
    refine mul_left_cancel₀ h (law.trans ?_); field_simp
  obtain ⟨g, W⟩ := gam_L oJ hA hK M F ht j q
  have L3 : LQ S t (LX S j t q) = ss S (pt t (LX S j t q)) * bb S (pt t (LX S j t q)) ^ 3 := by
    exact (div_eq_iff (pow_ne_zero 3 b)).1 (LQ_ss M t (LX S j t q) ht)
  rw [rr, dm, m, dN, dY, dB, g, W, L3, spot_pt F ht, rx]
  unfold Story.gam; rw [spot_pt F ht]
  show _ = -(_ / (aa S (pt t (LX S j t q)) / bb S (pt t (LX S j t q)))) * _ - _ / (aa S (pt t (LX S j t q)) / bb S (pt t (LX S j t q))) - 3 * S.N (pt t (LX S j t q)) * _ * _ / bb S (pt t (LX S j t q)) ^ 3 + S.N (pt t (LX S j t q)) * _ * _ / (aa S (pt t (LX S j t q)) / bb S (pt t (LX S j t q)) * bb S (pt t (LX S j t q)) ^ 2 * _)
  have ud : dash (S.F.v j) (pt t q) 0 = uu S j (pt t q) := rfl
  rw [ud]
  generalize Kc K j q * (K j).f / Km K j q = c0
  generalize D 1 S.Y (pt t (LX S j t q)) = Yx; generalize D 1 S.N (pt t (LX S j t q)) = Nx; generalize D 1 (aa S) (pt t (LX S j t q)) = ax; generalize D 1 (bb S) (pt t (LX S j t q)) = bx
  generalize ss S (pt t (LX S j t q)) = s; generalize S.own j (pt t q) = O at *; generalize uu S j (pt t q) = u at *
  generalize S.N (pt t (LX S j t q)) = N at *; generalize aa S (pt t (LX S j t q)) = α at *; generalize bb S (pt t (LX S j t q)) = β at *
  field_simp; ring
end eqs
end LCC15
