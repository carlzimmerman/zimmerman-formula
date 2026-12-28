import LCC20_ShutA
import LCC12_Expand
import LCC9_Law
/-! F2 IS FALSE. LCC13's universe with a flux in it, alike everywhere, that is nothing up to the moment 1 and from then on half the threshold. Below the threshold the flux costs nothing, and as long as the push has no potential nothing else feels it. A small change of the metric or of the flux does not bring it over the threshold; a change of the potential meets it only by a slope in space, and that adds up to nothing. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC20.Shut
open LCC1 LCC2 LCC3 LCC13 LCC13.World
open LCC9 (Glued cube door)
open LCC10 (Shape Real3)
open LCC15 (Within)
open LCC19 (Apart Inside Passes)
open LCC19.Shut.Corner (off o_off)

/-- the threshold, the same at all times -/
noncomputable def dd : ℝ := door (w0.par 0)
lemma dd_pos : 0 < dd := LCC9.door_pos _
lemma flat0 (m : ℝ) {p : ℝ} (h : p ≤ dd) : (w0.par m).W p = 0 := LCC9.W_flat _ h
/-- LCC13's universe numbered by its own time -/
lemma plain : Num (fun _ => 1) (fun _ => 0) fun t => t :=
  ⟨fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_id, fun _ _ => hasDerivAt_const _ _, fun t _ => hasDerivAt_id t, fun _ => le_rfl, fun _ h => h, continuous_id⟩
noncomputable abbrev base1 : Story 1 := ren (fun _ => 1) fun t => t
lemma szp {t : ℝ} (h : 0 < t) : 0 < sz t := fine0.a0 _ h
lemma szc {t : ℝ} (h : 0 < t) : ContinuousAt sz t := (fine0.a2 _ h).continuousAt
/-- the flux -/
noncomputable def flux (t : ℝ) : ℝ := if t ≤ 1 then 0 else dd / (2 * sz t)
noncomputable def pf (i : Fin 3) (t : ℝ) : ℝ := if i = 0 then flux t else 0
noncomputable def pv (e : Event) : Space := WithLp.toLp 2 fun i => pf i (e 0)
noncomputable def weak : Story 1 := { base1 with F := { base1.F with P := pv } }
lemma flux_lo {t : ℝ} (h : t < 1) : flux =ᶠ[𝓝 t] fun _ => 0 := (eventually_lt_nhds h).mono fun _ hs => ite_eq_left (le_of_lt hs)
lemma flux_hi {t : ℝ} (h : 1 < t) : flux =ᶠ[𝓝 t] fun t => dd / (2 * sz t) := (eventually_gt_nhds h).mono fun _ hs => ite_eq_right (not_le.2 hs)
lemma half_ca {t : ℝ} (h : 0 < t) : ContinuousAt (fun t => dd / (2 * sz t)) t := continuousAt_const.div (continuousAt_const.mul (szc h)) (by have := szp h; positivity)
lemma flux_ca {t : ℝ} (h : t ∈ off) : ContinuousAt flux t := by
  rcases lt_or_gt_of_ne (show t ≠ 1 from h.2) with q | q
  · exact continuousAt_const.congr (flux_lo q).symm
  · exact (half_ca h.1).congr (flux_hi q).symm
lemma flux_two : Two 1 flux := .parts (a := fun _ => 0) (b := fun t => dd / (2 * sz t)) continuousAt_const (half_ca one_pos) (fun _ h => (flux_lo h).eq_of_nhds) fun _ h => (flux_hi h).eq_of_nhds
lemma flux_abs {t : ℝ} (h : 0 < t) : |flux t| ≤ dd / (2 * sz t) := by
  have := szp h; have := dd_pos
  unfold flux; split_ifs
  · rw [abs_zero]; positivity
  · rw [abs_of_nonneg (by positivity)]
lemma pv_norm (e : Event) : ‖pv e‖ = |flux (e 0)| := by
  rw [EuclideanSpace.norm_eq, Fin.sum_univ_three, ← Real.sqrt_sq_eq_abs]
  congr 1
  show ‖pf 0 (e 0)‖ ^ 2 + ‖pf 1 (e 0)‖ ^ 2 + ‖pf 2 (e 0)‖ ^ 2 = _
  simp [pf]
lemma pv_early {e : Event} (h : e 0 ≤ 1) : pv e = 0 := by ext i; show pf i (e 0) = 0; unfold pf flux; rw [ite_eq_left h]; simp
/-- the flux is half the threshold at most -/
lemma pv_len (e : Event) : len (base1.F.g e) (pv e) ≤ dd / 2 := by
  rcases le_or_gt (e 0) 1 with h | h
  · rw [pv_early h, len_zero]; exact (half_pos dd_pos).le
  · have t0 : 0 < e 0 := one_pos.trans h
    have p := szp t0
    change len (even 1 (sz (e 0))) (pv e) ≤ _
    rw [len_even _ p, pv_norm]
    refine (mul_le_mul_of_nonneg_left (flux_abs t0) p.le).trans (le_of_eq ?_)
    field_simp
lemma pv_len' (e : Event) : len (base1.F.g e) (pv e) ≤ dd := (pv_len e).trans (half_le_self dd_pos.le)

/-! ### what a flux below the threshold does to the action -/
lemma still_y {F : World 1} (hy : ∀ e, F.y e = 0) (V : Space) (e : Event) : along V F.y e = 0 := by
  unfold along; rw [show F.y = fun _ => 0 from funext hy]
  exact Finset.sum_eq_zero fun i _ => by rw [show D i.succ (fun _ : Event => (0 : ℝ)) e = 0 from dD_const _ (fun _ _ => rfl) e, mul_zero]
/-- where the push has no potential, nothing -/
lemma dens_P {F : World 1} (hy : ∀ e, F.y e = 0) (P L : Event → Space) {e : Event} (h : len (F.g e) (P e) ≤ dd) :
    LCC11.dens w0 K1 { F with P := P } L e = LCC11.dens w0 K1 { F with P := fun _ => 0 } L e := by
  rw [LCC12.dens_parts rfl, LCC12.dens_parts rfl]
  unfold LCC3.dens LCC12.falls
  simp only [still_y hy, hy, zero_mul, flat0 _ h, flat0 _ (show len (F.g e) 0 ≤ dd by rw [len_zero]; exact dd_pos.le)]
lemma change_P {F F' : World 1} {L L' : Event → Space} (hy : ∀ e, F.y e = 0) (hy' : ∀ e, F'.y e = 0) (h : ∀ e, len (F.g e) (pv e) ≤ dd) (h' : ∀ e, len (F'.g e) (pv e) ≤ dd) :
    LCC12.change w0 K1 { F with P := pv } L { F' with P := pv } L' = LCC12.change w0 K1 { F with P := fun _ => 0 } L { F' with P := fun _ => 0 } L' := by
  unfold LCC12.change
  exact integral_congr_ae (ae_of_all _ fun e => by simp only [dens_P hy pv L (h e), dens_P hy' pv L' (h' e)])

/-- a small change of the metric does not bring it over the threshold -/
lemma metric_len {H : Event → Tab} (hH : ∀ a b, LCC3.Bump off fun e => H e a b) : ∀ᶠ s in 𝓝 (0 : ℝ), ∀ e, len (base1.F.g e + s • H e) (pv e) ≤ dd := by
  have d0 := dd_pos
  obtain ⟨-, k11, in11⟩ := hH 1 1
  have c11 : Continuous fun e => H e 1 1 := (hH 1 1).1.continuous
  obtain ⟨C, hC⟩ := k11.isCompact.exists_bound_of_continuousOn (f := fun e : Event => H e 1 1 * (dd / (2 * sz (e 0))) ^ 2) fun e he =>
    (c11.continuousAt.mul ((ContinuousAt.comp (g := fun t => dd / (2 * sz t)) (f := fun e : Event => e 0) (half_ca (in11 e he).1) time_cont.continuousAt).pow 2)).continuousWithinAt
  have q : ∀ e, |H e 1 1 * flux (e 0) ^ 2| ≤ |C| := fun e => by
    by_cases he : e ∈ tsupport fun e => H e 1 1
    · refine le_trans ?_ ((hC e he).trans (le_abs_self C))
      rw [Real.norm_eq_abs, abs_mul, abs_mul]
      refine mul_le_mul_of_nonneg_left ?_ (abs_nonneg _)
      rw [abs_of_nonneg (sq_nonneg _), abs_of_nonneg (sq_nonneg _), ← sq_abs (flux _)]
      exact pow_le_pow_left₀ (abs_nonneg _) (flux_abs (in11 e he).1) 2
    · rw [show H e 1 1 = 0 from image_eq_zero_of_notMem_tsupport (f := fun e => H e 1 1) he, zero_mul, abs_zero]; exact abs_nonneg _
  have small : ∀ᶠ s in 𝓝 (0 : ℝ), |s| * |C| < 3 / 4 * dd ^ 2 := by
    have c : ContinuousAt (fun s : ℝ => |s| * |C|) 0 := (continuous_abs.mul continuous_const).continuousAt
    exact c.eventually_lt continuousAt_const (by simp only [abs_zero, zero_mul]; positivity)
  filter_upwards [small] with s hs e
  have a := (Real.sqrt_le_iff.1 (pv_len e)).2
  refine Real.sqrt_le_iff.2 ⟨d0.le, ?_⟩
  have e1 : ∑ i : Fin 3, ∑ j : Fin 3, (base1.F.g e + s • H e) i.succ j.succ * pv e i * pv e j = (∑ i : Fin 3, ∑ j : Fin 3, base1.F.g e i.succ j.succ * pv e i * pv e j) + s * (H e 1 1 * flux (e 0) ^ 2) := by
    have p0 : pv e 0 = flux (e 0) := by show pf 0 (e 0) = _; simp [pf]
    have p1 : pv e 1 = 0 := by show pf 1 (e 0) = _; simp [pf]
    have p2 : pv e 2 = 0 := by show pf 2 (e 0) = _; simp [pf]
    simp only [Fin.sum_univ_three, p0, p1, p2, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul]
    rw [show (Fin.succ 0 : Fin 4) = 1 from rfl]; ring
  rw [e1]
  have b : s * (H e 1 1 * flux (e 0) ^ 2) ≤ |s| * |C| := by
    refine (le_abs_self _).trans ?_
    rw [abs_mul]; exact mul_le_mul_of_nonneg_left (q e) (abs_nonneg _)
  nlinarith
/-- nor does a small change of the flux -/
lemma flux_len {V : Event → Space} (hV : LCC3.Bump off V) : ∀ᶠ s in 𝓝 (0 : ℝ), ∀ e, len (base1.F.g e) (pv e + s • V e) ≤ dd := by
  have d0 := dd_pos
  obtain ⟨C, hC⟩ := hV.2.1.isCompact.exists_bound_of_continuousOn (f := fun e : Event => sz (e 0) * ‖V e‖) fun e he =>
    ((ContinuousAt.comp (g := sz) (f := fun e : Event => e 0) (szc (hV.2.2 e he).1) time_cont.continuousAt).mul hV.1.continuous.norm.continuousAt).continuousWithinAt
  have small : ∀ᶠ s in 𝓝 (0 : ℝ), |s| * |C| < dd / 2 := by
    have c : ContinuousAt (fun s : ℝ => |s| * |C|) 0 := (continuous_abs.mul continuous_const).continuousAt
    exact c.eventually_lt continuousAt_const (by simp only [abs_zero, zero_mul]; positivity)
  filter_upwards [small] with s hs e
  by_cases he : e ∈ tsupport V
  · have p := szp (hV.2.2 e he).1
    have a := pv_len e
    change len (even 1 (sz (e 0))) (pv e) ≤ _ at a
    change len (even 1 (sz (e 0))) (pv e + s • V e) ≤ _
    rw [len_even _ p] at a ⊢
    have b : sz (e 0) * ‖V e‖ ≤ |C| := (le_abs_self _).trans ((hC e he).trans (le_abs_self C))
    calc sz (e 0) * ‖pv e + s • V e‖ ≤ sz (e 0) * (‖pv e‖ + |s| * ‖V e‖) := mul_le_mul_of_nonneg_left ((norm_add_le _ _).trans (by rw [norm_smul, Real.norm_eq_abs])) p.le
      _ = sz (e 0) * ‖pv e‖ + |s| * (sz (e 0) * ‖V e‖) := by ring
      _ ≤ dd / 2 + |s| * |C| := add_le_add a (mul_le_mul_of_nonneg_left b (abs_nonneg _))
      _ ≤ dd := by linarith
  · rw [image_eq_zero_of_notMem_tsupport he, smul_zero, add_zero]; exact pv_len' e

/-- a term whose sum is nothing may be added -/
lemma add_nil {f g : Event → ℝ} (hg : Integrable g) (h : ∫ e, g e = 0) : ∫ e, (f e + g e) = ∫ e, f e := by
  by_cases hf : Integrable f
  · rw [integral_add hf hg, h, add_zero]
  · rw [integral_undef hf, integral_undef fun q => hf ((q.sub hg).congr (.of_forall fun e => by simp))]
/-- a change of the potential meets the flux by its slope in space alone -/
lemma change_y {f : Event → ℝ} (hf : LCC3.Bump off f) (s : ℝ) :
    LCC12.change w0 K1 weak.F weak.l { weak.F with y := fun e => weak.F.y e + s * f e } weak.l = LCC12.change w0 K1 base1.F base1.l { base1.F with y := fun e => base1.F.y e + s * f e } base1.l := by
  let G : World 1 := { base1.F with y := fun e => base1.F.y e + s * f e }
  let c : ℝ → ℝ := fun t => s * (sz t ^ 3 * flux t)
  have hc : ContinuousOn c off := fun t ht => (continuousAt_const.mul (((szc ht.1).pow 3).mul (flux_ca ht))).continuousWithinAt
  obtain ⟨i1, i2⟩ := no_side hc hf 0
  have key : ∀ e, LCC11.dens w0 K1 { G with P := pv } base1.l e = LCC11.dens w0 K1 { G with P := fun _ => 0 } base1.l e + c (e 0) * D (Fin.succ 0) f e := fun e => by
    have l0 : ∀ V : Space, LCC9.lift base1.F.g V e = 0 := fun V => LCC12.lift_even (N := fun _ => 1) (a := fun t => sz t) V e
    have dy : ∀ i : Fin 3, D i.succ G.y e = s * D i.succ f e := fun i => by
      have : G.y = fun e => s * f e := funext fun e => zero_add _
      rw [this]; unfold D; rw [fderiv_const_mul (hf.1.differentiable (by simp) e)]; rfl
    have al : along (pv e) G.y e = flux (e 0) * (s * D (Fin.succ 0) f e) := by
      unfold along
      simp only [dy, Fin.sum_univ_three]
      show pf 0 (e 0) * _ + pf 1 (e 0) * _ + pf 2 (e 0) * _ = _
      simp [pf]
    have a0 : along 0 G.y e = 0 := by unfold along; exact Finset.sum_eq_zero fun i _ => zero_mul _
    have v : vol (base1.F.g e) * (flux (e 0) * (s * D (Fin.succ 0) f e)) = c (e 0) * D (Fin.succ 0) f e := by
      by_cases he : e ∈ tsupport f
      · have p := szp (hf.2.2 e he).1
        rw [show vol (base1.F.g e) = 1 * sz (e 0) ^ 3 from even_vol one_pos p]; simp only [c]; ring
      · have z : D (Fin.succ 0) f e = 0 := by
          have o : f =ᶠ[𝓝 e] fun _ => 0 := by
            filter_upwards [(isClosed_tsupport f).isOpen_compl.mem_nhds he] with y hy using image_eq_zero_of_notMem_tsupport hy
          unfold D; rw [o.fderiv_eq]; simp
        rw [z]; ring
    rw [LCC12.dens_parts rfl, LCC12.dens_parts rfl]
    unfold LCC3.dens LCC12.falls
    have w1 := flat0 (G.mu e) (pv_len' e)
    have w2 : (w0.par (G.mu e)).W (len (G.g e) 0) = 0 := flat0 _ (show len (G.g e) 0 ≤ dd by rw [len_zero]; exact dd_pos.le)
    have g1 : ∀ V : Space, LCC9.lift G.g V e = 0 := l0
    have w1 : (w0.par (G.mu e)).W (len (G.g e) (pv e)) = 0 := w1
    simp only [al, a0, w1, w2, g1]
    have v : vol (G.g e) * (flux (e 0) * (s * D (Fin.succ 0) f e)) = c (e 0) * D (Fin.succ 0) f e := v
    rw [← v]; ring
  have b : ∀ e, LCC11.dens w0 K1 weak.F weak.l e = LCC11.dens w0 K1 base1.F base1.l e := fun e => dens_P (F := base1.F) (fun _ => rfl) pv base1.l (pv_len' e)
  unfold LCC12.change
  refine Eq.trans ?_ (add_nil (f := fun e => LCC11.dens w0 K1 G base1.l e - LCC11.dens w0 K1 base1.F base1.l e) i1 i2)
  refine integral_congr_ae (ae_of_all _ fun e => ?_)
  show LCC11.dens w0 K1 { G with P := pv } base1.l e - LCC11.dens w0 K1 weak.F weak.l e = _
  rw [key e, b e, show ({ G with P := fun _ => 0 } : World 1) = G from rfl]; ring
/-- so the action allows it wherever the flux does not jump -/
lemma weak_steady : LCC12.Steady w0 K1 off weak.F weak.l := by
  have B := plain.motion.obeys
  have l := pv_len'
  have z : ∀ e, base1.F.y e = 0 := fun _ => rfl
  exact
  { metric := fun H h1 h2 => (B.metric H h1 h2).congr_of_eventuallyEq ((metric_len h2).mono fun s hs => change_P (F := base1.F) (F' := { base1.F with g := fun e => base1.F.g e + s • H e }) z z l hs)
    y := fun f hf => (B.y f hf).congr_of_eventuallyEq (.of_forall fun s => change_y hf s)
    nu := fun f hf => (B.nu f hf).congr_of_eventuallyEq (.of_forall fun s => change_P (F := base1.F) (F' := { base1.F with nu := fun e => base1.F.nu e + s * f e }) z z l l)
    kap := fun f hf => (B.kap f hf).congr_of_eventuallyEq (.of_forall fun s => change_P (F := base1.F) (F' := { base1.F with kap := fun e => base1.F.kap e + s * f e }) z z l l)
    mu := fun f hf => (B.mu f hf).congr_of_eventuallyEq (.of_forall fun s => change_P (F := base1.F) (F' := { base1.F with mu := fun e => base1.F.mu e + s * f e }) z z l l)
    P := fun V hV => (hasDerivAt_const (0 : ℝ) (0 : ℝ)).congr_of_eventuallyEq ((flux_len hV).mono fun s hs => by
      show LCC12.change w0 K1 { base1.F with P := pv } base1.l { base1.F with P := fun e => pv e + s • V e } base1.l = 0
      unfold LCC12.change
      rw [show (fun e => LCC11.dens w0 K1 { base1.F with P := fun e => pv e + s • V e } base1.l e - LCC11.dens w0 K1 { base1.F with P := pv } base1.l e) = fun _ => 0 from funext fun e => by
        rw [dens_P z (fun e => pv e + s • V e) base1.l (hs e), dens_P z pv base1.l (l e), sub_self], integral_zero])
    Q := fun V hV => (B.Q V hV).congr_of_eventuallyEq (.of_forall fun s => change_P (F := base1.F) (F' := { base1.F with Q := fun e => base1.F.Q e + s • V e }) z z l l)
    Z := fun V hV => (B.Z V hV).congr_of_eventuallyEq (.of_forall fun s => change_P (F := base1.F) (F' := { base1.F with Z := fun e => base1.F.Z e + s • V e }) z z l l)
    Xi := fun V hV => (B.Xi V hV).congr_of_eventuallyEq (.of_forall fun s => change_P (F := base1.F) (F' := { base1.F with Xi := fun e => base1.F.Xi e + s • V e }) z z l l)
    v := fun j V hV => (B.v j V hV).congr_of_eventuallyEq (.of_forall fun s => change_P (F := base1.F) (F' := { base1.F with v := Function.update base1.F.v j fun e => base1.F.v j e + s • V e }) z z l l)
    helper := fun V hV => (B.helper V hV).congr_of_eventuallyEq (.of_forall fun s => change_P (F := base1.F) (F' := base1.F) z z l l) }

/-! ### the example -/
lemma pf_two (i : Fin 3) : Two 1 (pf i) := by
  unfold pf; by_cases q : i = 0
  · simp only [q, ite_true]; exact flux_two
  · simp only [q, ite_false]; exact .of continuousAt_const
lemma pf_ca (i : Fin 3) {t : ℝ} (h : t ∈ off) : ContinuousAt (pf i) t := by
  unfold pf; by_cases q : i = 0
  · simp only [q, ite_true]; exact flux_ca h
  · simp only [q, ite_false]; exact continuousAt_const
lemma weak_motion : LCC19.Motion w0 K1 off 1 weak := by
  have M := plain.motion
  exact
  { told := M.told, N := M.N, h := M.h, l := M.l, y := M.y, even := M.even, keep := M.keep, v := M.v, slow := M.slow, thr := M.thr
    P := fun e he => by
      have t : ContinuousAt (fun u : Event => fun i : Fin 3 => pf i (u 0)) e := continuousAt_pi.2 fun i => ContinuousAt.comp (g := pf i) (f := fun u : Event => u 0) (pf_ca i he) time_cont.continuousAt
      exact ContinuousAt.comp (g := fun x : Fin 3 → ℝ => (WithLp.toLp 2 x : Space)) (f := fun u : Event => fun i : Fin 3 => pf i (u 0)) (PiLp.continuous_toLp 2 fun _ : Fin 3 => ℝ).continuousAt t
    glued := ⟨M.glued.1, M.glued.2.1, M.glued.2.2.1, M.glued.2.2.2.1, glued_time 1 fun t => (WithLp.toLp 2 fun i => pf i t : Space), M.glued.2.2.2.2.2⟩
    obeys := weak_steady }
lemma weak_alone : Alone (Ioi 0) 1 weak (fun _ => 1) (fun _ => 0) (fun t => (∑ j, m0 j * m0 j) / sz t ^ 3) (fun t => (∑ j, m0 j) / sz t ^ 3) (fun i j t => if i = j then sz t ^ 2 else 0)
    (fun i j t => if i = j then 2 * (sz t * (deriv sz t * 1)) else 0) (fun i j t => if i = j then sz t * deriv sz t else 0) pf (fun _ _ _ => 0) fun _ _ _ => 0 := by
  have a := plain.alone
  exact { N := a.N, h := a.h, y := a.y, P := fun _ _ => rfl, nu := a.nu, kap := a.kap, mu := a.mu, keep := a.keep, v := a.v, dn := a.dn, dx := a.dx, bend := a.bend, dv := a.dv }
lemma weak_halves : Halves w0 K1 (Ioi 0) {1} 1 weak := by
  have h := plain
  have H := h.halves (.of continuousAt_const) (.of continuousAt_const)
  refine weak_alone.halves isOpen_Ioi weak_motion (.of continuousAt_const) (.of continuousAt_const) h.cx (fun e he => (H.shape e (by rw [he]; exact ⟨mem_Ioi.2 one_pos, rfl⟩)).2) (fun i j => ?_) (fun i j => .of (h.cb i j)) pf_two (.of (h.cq _)) (.of (h.cq _))
    (fun _ _ => continuousAt_const) (fun _ _ => .of continuousAt_const) ⟨1, one_pos, .of_forall h.one⟩ ⟨0, one_pos, .of_forall fun s j => by simp⟩ (mem_Ioi.2 one_pos) contDiff_const
  by_cases q : i = j
  · simp only [q, ite_true]; exact .of (continuousAt_const.mul (h.cs.mul (h.cd.mul continuousAt_const)))
  · simp only [q, ite_false]; exact .of continuousAt_const
lemma weak_within (s : ℝ) (hs : 0 < s) : Within w0 K1 1 s weak := by
  have W : Within w0 K1 1 s base1 := LCC15.Uni.within_any fine0 rfl le_rfl ex0 M0p one_pos hs
  refine within_same (S := base1) (fun _ _ => ⟨rfl, rfl, rfl⟩) (fun e he => ?_) W
  obtain ⟨_, _, _, _, R, _⟩ := W
  exact R.grows e he
theorem _root_.LCC20.f2_false : ¬ LCC20.F2 := fun F => by
  have a := weak_alone
  have h := plain
  have one : flux 1 = 0 := ite_eq_left le_rfl
  have lo : ∀ i, Tendsto (pf i) (𝓝[<] 1) (𝓝 (pf i 1)) := fun i => by
    unfold pf; by_cases q : i = 0
    · simp only [q, ite_true]; rw [one]; exact tendsto_const_nhds.congr' (by filter_upwards [self_mem_nhdsWithin] with t h using (flux_lo h).eq_of_nhds.symm)
    · simp only [q, ite_false]; exact tendsto_const_nhds
  have P := F 1 w0 K1 (Ioi 0) {1} 1 weak isOpen_Ioi (one_apart _ _) one_pos (st0 1) weak_halves (a.now tendsto_const_nhds lo (h.cq _) (h.cq _)) (a.paced continuousAt_const h.cx) (a.idle isOpen_Ioi fun _ _ _ _ => rfl)
    (fun s hs => weak_within s hs.1) (fun s hs => LCC19.Shut.within_inside (weak_within s hs.1)) (a.steady isOpen_Ioi one_pos (st0 1) weak_halves (fun i j => ⟨_, (h.cb i j).tendsto.mono_left nhdsWithin_le_nhds⟩) fun _ => .inr fun _ _ _ => rfl)
  have c : ContinuousAt (fun e : Event => pv e 0) (Fin.cons 1 0) := ((PiLp.continuous_apply 2 (fun _ : Fin 3 => ℝ) 0).continuousAt).comp (P.push (Fin.cons 1 0) ⟨mem_Ioi.2 one_pos, rfl⟩).2
  have c : ContinuousAt flux 1 := time_ca (c.congr (.of_forall fun e => by show pf 0 (e 0) = _; simp [pf]))
  have r : Tendsto flux (𝓝[>] 1) (𝓝 (dd / (2 * sz 1))) := ((half_ca one_pos).tendsto.mono_left nhdsWithin_le_nhds).congr' (by filter_upwards [self_mem_nhdsWithin] with t h using (flux_hi h).eq_of_nhds.symm)
  have e := tendsto_nhds_unique (c.tendsto.mono_left nhdsWithin_le_nhds) r
  have := dd_pos; have := szp one_pos
  rw [one] at e
  exact (show 0 < dd / (2 * sz 1) by positivity).ne e
end LCC20.Shut
#print axioms LCC20.f2_false
