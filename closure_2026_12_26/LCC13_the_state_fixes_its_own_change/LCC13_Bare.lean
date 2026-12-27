import LCC13_Told
/-! The first change of the action on a slice, for changes told by N, h, N y, nu, N kap, mu, P, Q, Z, Xi and the helper. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (spread Glued cube slab)
open LCC10 hiding Same Bump

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S : Story k} {t : ℝ}

lemma hd {c : Fin 4} {F : Event → ℝ} {e : Event} (h : DifferentiableAt ℝ F e) : HasD c F (D c F e) e := ⟨h, rfl⟩

lemma close (hJ : IsOpen J) {F F' : Event → ℝ} (h : ∀ e, e 0 ∈ J → F e = F' e) {e : Event} (he : e 0 ∈ J) (c : Fin 4) : D c F e = D c F' e := by
  have : F =ᶠ[𝓝 e] F' := by filter_upwards [(hJ.preimage (continuous_apply (0 : Fin 4))).mem_nhds he] with z hz using h z hz
  unfold D; rw [this.fderiv_eq]

/-! ### the slopes of a change, part by part -/
section slopes
variable {f : Event → Fld} {e : Event} (h : DifferentiableAt ℝ f e) (c : Fin 4)
include h
lemma s_T : (slop f e c).1.1 = D c (fun z => (f z).1.1) e := (slop_of h { toFun := fun x => x.1.1, map_add' := fun _ _ => rfl, map_smul' := fun _ _ => rfl, cont := by fun_prop } c).symm
lemma s_X (i j : Fin 3) : (slop f e c).1.2 i j = D c (fun z => (f z).1.2 i j) e := (slop_of h { toFun := fun x => x.1.2 i j, map_add' := fun _ _ => rfl, map_smul' := fun _ _ => rfl, cont := by fun_prop } c).symm
lemma s_y : (slop f e c).2.1.1 = D c (fun z => (f z).2.1.1) e := (slop_of h { toFun := fun x => x.2.1.1, map_add' := fun _ _ => rfl, map_smul' := fun _ _ => rfl, cont := by fun_prop } c).symm
lemma s_n : (slop f e c).2.1.2.1 = D c (fun z => (f z).2.1.2.1) e := (slop_of h { toFun := fun x => x.2.1.2.1, map_add' := fun _ _ => rfl, map_smul' := fun _ _ => rfl, cont := by fun_prop } c).symm
lemma s_k : (slop f e c).2.1.2.2.1 = D c (fun z => (f z).2.1.2.2.1) e := (slop_of h { toFun := fun x => x.2.1.2.2.1, map_add' := fun _ _ => rfl, map_smul' := fun _ _ => rfl, cont := by fun_prop } c).symm
lemma s_m : (slop f e c).2.1.2.2.2 = D c (fun z => (f z).2.1.2.2.2) e := (slop_of h { toFun := fun x => x.2.1.2.2.2, map_add' := fun _ _ => rfl, map_smul' := fun _ _ => rfl, cont := by fun_prop } c).symm
lemma s_l (i : Fin 3) : (slop f e c).2.2.2 i = D c (fun z => (f z).2.2.2 i) e := (slop_of h { toFun := fun x => x.2.2.2 i, map_add' := fun _ _ => rfl, map_smul' := fun _ _ => rfl, cont := by fun_prop } c).symm
end slopes

section one
variable (M : Motion w K J A S)
include M
lemma raw_T {e : Event} (he : e 0 ∈ J) : √(-(S.F.g e 0 0)) = S.N e := by rw [M.g00, neg_neg, Real.sqrt_sq (M.N.2 e he).le]
lemma raw_dT {e : Event} (he : e 0 ∈ J) (c : Fin 4) : D c (fun z => -(S.F.g z 0 0)) e = 2 * S.N e * D c S.N e := by
  have a : (fun z => -(S.F.g z 0 0)) = fun z => S.N z * S.N z := by funext z; rw [M.g00]; ring
  have dn := (n1 M he).differentiableAt (by simp : (1 : WithTop ℕ∞) ≠ 0)
  rw [a, D_mul dn dn]; ring
/-- the slopes of a change told by N y, from that of y -/
lemma bare_d (oJ : IsOpen J) {e : Event} (he : e 0 ∈ J) (c : Fin 4) {y a φ : Event → ℝ} (dy : DifferentiableAt ℝ y e) (da : DifferentiableAt ℝ a e) (dφ : DifferentiableAt ℝ φ e) :
    D c a e = S.N e * D c (fun z => (a z - y z * φ z) / S.N z) e + (a e - y e * φ e) / S.N e * D c S.N e + (y e * D c φ e + φ e * D c y e) := by
  have dn := (n1 M he).differentiableAt (by simp : (1 : WithTop ℕ∞) ≠ 0)
  have d1 : DifferentiableAt ℝ (fun z => (a z - y z * φ z) / S.N z) e := by
    have a1 : DifferentiableAt ℝ (fun z => a z - y z * φ z) e := da.fun_sub (dy.fun_mul dφ)
    simp only [div_eq_mul_inv]; exact a1.fun_mul (dn.fun_inv (M.N.2 e he).ne')
  have q : D c a e = D c (fun z => S.N z * ((a z - y z * φ z) / S.N z) + y z * φ z) e := close oJ (fun z hz => by have := (M.N.2 z hz).ne'; field_simp; ring) he c
  rw [q, ((hmul (hd (c := c) dn) (hd d1)).add (hmul (hd dy) (hd dφ))).v]; ring

/-- what the action's first change says of a change told by N, h, N y, ... -/
theorem Fd_bare (oJ : IsOpen J) {g : Event → Fld} {e : Event} (he : e 0 ∈ J) (hg : ContDiffAt ℝ 1 g e) :
    Fd w S e (look (bare S g e, slop (bare S g) e)) = Gd w S e (look (g e, slop g e)) := by
  have n0 := M.N.2 e he
  have o : (1 : WithTop ℕ∞) ≠ 0 := by simp
  have db := (bare_c1 M he hg).differentiableAt o
  have dg := hg.differentiableAt o
  have dn := (n1 M he).differentiableAt o
  have H := hat_line (M.raw_run he) (look (bare S g e, slop (bare S g) e))
  have a := ((M.act_c1 he).differentiableAt o).hasFDerivAt
  have a' : HasFDerivAt (fun x => Act w (hat x)) (Fd w S e) (raw S.F S.l e + (0 : ℝ) • look (bare S g e, slop (bare S g) e)) := by rw [zero_smul, add_zero]; exact a
  have L : HasDerivAt (fun r : ℝ => raw S.F S.l e + r • look (bare S g e, slop (bare S g) e)) (look (bare S g e, slop (bare S g) e)) 0 := by
    simpa using ((hasDerivAt_id (0 : ℝ)).smul_const (look (bare S g e, slop (bare S g) e))).const_add (raw S.F S.l e)
  have b := a'.comp_hasDerivAt (0 : ℝ) L
  have u' := ((Act_cd (M.nice he)).differentiableAt o).hasFDerivAt
  have u : HasFDerivAt (Act w) (Gd w S e) (hat (raw S.F S.l e + (0 : ℝ) • look (bare S g e, slop (bare S g) e))) := by
    rw [zero_smul, add_zero]; unfold Gd Jt; rw [← M.hat_raw he]; exact u'
  have c := u.comp_hasDerivAt (0 : ℝ) H
  rw [b.unique c]; congr 1
  have r1 : √(raw S.F S.l e).1.1 = S.N e := raw_T M he
  have r2 : ∀ i, (raw S.F S.l e).1.2 i = 2 * S.N e * D i.succ S.N e := fun i => raw_dT M he i.succ
  have t0 : (look (bare S g e, slop (bare S g) e)).1.1 = 2 * S.N e * (g e).1.1 := rfl
  have t1 : ∀ i : Fin 3, (look (bare S g e, slop (bare S g) e)).1.2 i = 2 * (S.N e * D i.succ (fun z => (g z).1.1) e + (g e).1.1 * D i.succ S.N e) := fun i => by
    refine (s_T db i.succ).trans ?_
    have e1 : (fun z => (bare S g z).1.1) = fun z => (2 : ℝ) * (S.N z * (g z).1.1) := funext fun z => mul_assoc _ _ _
    rw [e1, ((hmul (hd (c := i.succ) dn) (hd dg.fst.fst)).cmul 2).v]; ring
  have x0 : (g e).1.1 = 2 * S.N e * (g e).1.1 / (2 * S.N e) := by field_simp
  have x1 : ∀ i : Fin 3, D i.succ (fun z => (g z).1.1) e = 2 * (S.N e * D i.succ (fun z => (g z).1.1) e + (g e).1.1 * D i.succ S.N e) / (2 * S.N e) - 2 * S.N e * D i.succ S.N e * (2 * S.N e * (g e).1.1 / (2 * S.N e)) / (2 * S.N e ^ 2) := fun i => by field_simp; ring
  refine Prod.ext (Prod.ext ?_ (funext fun i => ?_)) (Prod.ext (Prod.ext rfl (funext fun c => ?_)) (Prod.ext ?_ (Prod.ext (Prod.ext (Prod.ext ?_ (funext fun i => ?_)) (Prod.ext (Prod.ext rfl (funext fun i => ?_)) (Prod.ext (Prod.ext ?_ (funext fun i => ?_)) (Prod.ext rfl (funext fun i => ?_))))) rfl)))
  · show (look (bare S g e, slop (bare S g) e)).1.1 / (2 * √(raw S.F S.l e).1.1) = (g e).1.1
    rw [t0, r1]; exact x0.symm
  · show (look (bare S g e, slop (bare S g) e)).1.2 i / (2 * √(raw S.F S.l e).1.1) - (raw S.F S.l e).1.2 i * ((look (bare S g e, slop (bare S g) e)).1.1 / (2 * √(raw S.F S.l e).1.1)) / (2 * √(raw S.F S.l e).1.1 ^ 2) = (slop g e i.succ).1.1
    rw [t0, t1, r1, r2, s_T dg]; exact (x1 i).symm
  · show half (slop (bare S g) e c).1.2 = half (slop g e c).1.2
    congr 1; funext i j; rw [s_X db, s_X dg]; rfl
  · show ∑ i, (slop (bare S g) e i.succ).2.2.2 i = ∑ i, (slop g e i.succ).2.2.2 i
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [s_l db, s_l dg]; rfl
  · show (look (bare S g e, slop (bare S g) e)).1.1 / (2 * √(raw S.F S.l e).1.1) * S.F.y e + √(raw S.F S.l e).1.1 * (((g e).2.1.1 - S.F.y e * (g e).1.1) / S.N e) = (g e).2.1.1
    rw [t0, r1]; field_simp; ring
  · show (look (bare S g e, slop (bare S g) e)).1.1 / (2 * √(raw S.F S.l e).1.1) * D i.succ S.F.y e + √(raw S.F S.l e).1.1 * (slop (bare S g) e i.succ).2.1.1 + (((g e).2.1.1 - S.F.y e * (g e).1.1) / S.N e * ((raw S.F S.l e).1.2 i / (2 * √(raw S.F S.l e).1.1))
        + S.F.y e * ((look (bare S g e, slop (bare S g) e)).1.2 i / (2 * √(raw S.F S.l e).1.1) - (raw S.F S.l e).1.2 i * ((look (bare S g e, slop (bare S g) e)).1.1 / (2 * √(raw S.F S.l e).1.1)) / (2 * √(raw S.F S.l e).1.1 ^ 2))) = (slop g e i.succ).2.1.1
    rw [t0, t1, r1, r2, ← x1, s_y db, s_y dg, bare_d M oJ he i.succ (y := S.F.y) (a := fun z => (g z).2.1.1) (φ := fun z => (g z).1.1) ((M.y e he).differentiableAt o) dg.snd.fst.fst dg.fst.fst]
    show _ + S.N e * D i.succ (fun z => ((g z).2.1.1 - S.F.y z * (g z).1.1) / S.N z) e + _ = _
    rw [← x0]
    have : 2 * S.N e * D i.succ S.N e / (2 * S.N e) = D i.succ S.N e := by field_simp
    rw [this]; ring
  · show (slop (bare S g) e i.succ).2.1.2.1 = (slop g e i.succ).2.1.2.1
    rw [s_n db, s_n dg]; rfl
  · show (look (bare S g e, slop (bare S g) e)).1.1 / (2 * √(raw S.F S.l e).1.1) * S.F.kap e + √(raw S.F S.l e).1.1 * (((g e).2.1.2.2.1 - S.F.kap e * (g e).1.1) / S.N e) = (g e).2.1.2.2.1
    rw [t0, r1]; field_simp; ring
  · show (look (bare S g e, slop (bare S g) e)).1.1 / (2 * √(raw S.F S.l e).1.1) * D i.succ S.F.kap e + √(raw S.F S.l e).1.1 * (slop (bare S g) e i.succ).2.1.2.2.1 + (((g e).2.1.2.2.1 - S.F.kap e * (g e).1.1) / S.N e * ((raw S.F S.l e).1.2 i / (2 * √(raw S.F S.l e).1.1))
        + S.F.kap e * ((look (bare S g e, slop (bare S g) e)).1.2 i / (2 * √(raw S.F S.l e).1.1) - (raw S.F S.l e).1.2 i * ((look (bare S g e, slop (bare S g) e)).1.1 / (2 * √(raw S.F S.l e).1.1)) / (2 * √(raw S.F S.l e).1.1 ^ 2))) = (slop g e i.succ).2.1.2.2.1
    rw [t0, t1, r1, r2, ← x1, s_k db, s_k dg, bare_d M oJ he i.succ (y := S.F.kap) (a := fun z => (g z).2.1.2.2.1) (φ := fun z => (g z).1.1) ((M.even.2.1 e he).differentiableAt o) dg.snd.fst.snd.snd.fst dg.fst.fst]
    show _ + S.N e * D i.succ (fun z => ((g z).2.1.2.2.1 - S.F.kap z * (g z).1.1) / S.N z) e + _ = _
    rw [← x0]
    have : 2 * S.N e * D i.succ S.N e / (2 * S.N e) = D i.succ S.N e := by field_simp
    rw [this]; ring
  · show (slop (bare S g) e i.succ).2.1.2.2.2 = (slop g e i.succ).2.1.2.2.2
    rw [s_m db, s_m dg]; rfl

/-- the slope in time of a change of the shape -/
theorem Fd_time {g : Event → Fld} {e : Event} (he : e 0 ∈ J) : Fd w S e (look (0, Pi.single 0 (bare S g e))) = Gd w S e (look (0, Pi.single 0 (g e))) := by
  have o : (1 : WithTop ℕ∞) ≠ 0 := by simp
  have same : look (0, Pi.single 0 (bare S g e)) = look (0, Pi.single 0 (g e)) := by
    rw [look_eq, look_eq]
    have z : ∀ (i : Fin 3) (x : Fld), (Pi.single 0 x : Fin 4 → Fld) i.succ = 0 := fun i x => by simp [Fin.succ_ne_zero]
    refine Prod.ext (Prod.ext rfl (funext fun i => ?_)) (Prod.ext (Prod.ext rfl (funext fun c => ?_)) (Prod.ext ?_ (Prod.ext (Prod.ext (Prod.ext rfl (funext fun i => ?_)) (Prod.ext (Prod.ext rfl (funext fun i => ?_)) (Prod.ext (Prod.ext rfl (funext fun i => ?_)) (Prod.ext rfl (funext fun i => ?_))))) rfl)))
    · simp only [z]
    · refine Fin.cases ?_ (fun i => ?_) c
      · simp only [Pi.single_eq_same]; rfl
      · simp only [z]
    all_goals simp only [z]
  rw [same]
  set δ := look (0, Pi.single 0 (g e)) with hδ
  have H := hat_line (M.raw_run he) δ
  have a := ((M.act_c1 he).differentiableAt o).hasFDerivAt
  have a' : HasFDerivAt (fun x => Act w (hat x)) (Fd w S e) (raw S.F S.l e + (0 : ℝ) • δ) := by rw [zero_smul, add_zero]; exact a
  have L : HasDerivAt (fun r : ℝ => raw S.F S.l e + r • δ) δ 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).smul_const δ).const_add (raw S.F S.l e)
  have b := a'.comp_hasDerivAt (0 : ℝ) L
  have u' := ((Act_cd (M.nice he)).differentiableAt o).hasFDerivAt
  have u : HasFDerivAt (Act w) (Gd w S e) (hat (raw S.F S.l e + (0 : ℝ) • δ)) := by
    rw [zero_smul, add_zero]; unfold Gd Jt; rw [← M.hat_raw he]; exact u'
  have c := u.comp_hasDerivAt (0 : ℝ) H
  rw [b.unique c]; congr 1
  have z : ∀ (i : Fin 3), (Pi.single 0 (g e) : Fin 4 → Fld) i.succ = 0 := fun i => by simp [Fin.succ_ne_zero]
  have d1 : δ.1.1 = 0 := rfl
  have d2 : ∀ i, δ.1.2 i = 0 := fun i => by show ((Pi.single 0 (g e) : Fin 4 → Fld) i.succ).1.1 = 0; rw [z]; rfl
  have d3 : δ.2.2.2.1.1.1 = 0 := rfl
  have d4 : ∀ i, δ.2.2.2.1.1.2 i = 0 := fun i => by show ((Pi.single 0 (g e) : Fin 4 → Fld) i.succ).2.1.1 = 0; rw [z]; rfl
  have d5 : δ.2.2.2.1.2.2.1.1 = 0 := rfl
  have d6 : ∀ i, δ.2.2.2.1.2.2.1.2 i = 0 := fun i => by show ((Pi.single 0 (g e) : Fin 4 → Fld) i.succ).2.1.2.2.1 = 0; rw [z]; rfl
  refine Prod.ext (Prod.ext ?_ (funext fun i => ?_)) (Prod.ext rfl (Prod.ext rfl (Prod.ext (Prod.ext (Prod.ext ?_ (funext fun i => ?_)) (Prod.ext rfl (Prod.ext (Prod.ext ?_ (funext fun i => ?_)) rfl))) rfl)))
  · show δ.1.1 / _ = δ.1.1; rw [d1, zero_div]
  · show δ.1.2 i / _ - _ * (δ.1.1 / _) / _ = δ.1.2 i; rw [d1, d2]; simp
  · show δ.1.1 / _ * _ + _ * δ.2.2.2.1.1.1 = δ.2.2.2.1.1.1; rw [d1, d3]; simp
  · show δ.1.1 / _ * _ + _ * δ.2.2.2.1.1.2 i + (δ.2.2.2.1.1.1 * _ + _ * (δ.1.2 i / _ - _ * (δ.1.1 / _) / _)) = δ.2.2.2.1.1.2 i; rw [d1, d2, d3, d4]; simp
  · show δ.1.1 / _ * _ + _ * δ.2.2.2.1.2.2.1.1 = δ.2.2.2.1.2.2.1.1; rw [d1, d5]; simp
  · show δ.1.1 / _ * _ + _ * δ.2.2.2.1.2.2.1.2 i + (δ.2.2.2.1.2.2.1.1 * _ + _ * (δ.1.2 i / _ - _ * (δ.1.1 / _) / _)) = δ.2.2.2.1.2.2.1.2 i; rw [d1, d2, d5, d6]; simp

/-- what a bit of matter says of a change told by N, h, N y, N kap -/
theorem Fd1_bare {g : Event → Fld} {e : Event} (he : e 0 ∈ J) (j : Fin k) :
    Fd1 K S j e (look1 (bare S g (spot (S.F.v j) e))) = (K j).M (place e) * ((S.N (spot (S.F.v j) e) * (g (spot (S.F.v j) e)).1.1 - sq (g (spot (S.F.v j) e)).1.2 (dash (S.F.v j) e) / 2) / √(S.N (spot (S.F.v j) e) ^ 2 - sq (S.h (spot (S.F.v j) e)) (dash (S.F.v j) e)))
      + (K j).m (place e) * ((K j).f * (g (spot (S.F.v j) e)).2.1.1 + (g (spot (S.F.v j) e)).2.1.2.2.1) := by
  have o : (1 : WithTop ℕ∞) ≠ 0 := by simp
  have hs : (spot (S.F.v j) e) 0 ∈ J := he
  have n0 := M.N.2 _ hs
  have d := ((lump_c1 (K := K) M he j).differentiableAt o).hasFDerivAt
  have slow : 0 < S.N (spot (S.F.v j) e) ^ 2 - sq (S.h (spot (S.F.v j) e)) (dash (S.F.v j) e) := by have := M.slow j e he; unfold sq; simp only [dash]; linarith
  have r1 : √(-(S.F.g (spot (S.F.v j) e) 0 0)) = S.N (spot (S.F.v j) e) := raw_T M hs
  have T0 : -(S.F.g (spot (S.F.v j) e) 0 0) = S.N (spot (S.F.v j) e) ^ 2 := by rw [M.g00, neg_neg]
  have hh : (fun a b : Fin 3 => S.F.g (spot (S.F.v j) e) a.succ b.succ) = S.h (spot (S.F.v j) e) := by funext a b; exact M.gss _ a b
  set s := spot (S.F.v j) e with hsd
  set u := dash (S.F.v j) e with hu
  set L := look1 (bare S g s) with hL
  have L1 : L.1 = 2 * S.N s * (g s).1.1 := rfl
  have L2 : L.2.1 = half (g s).1.2 := rfl
  have L3' : L.2.2.1 = ((g s).2.1.1 - S.F.y s * (g s).1.1) / S.N s := rfl
  have L4 : L.2.2.2 = ((g s).2.1.2.2.1 - S.F.kap s * (g s).1.1) / S.N s := rfl
  have ln : ∀ a b : ℝ, HasDerivAt (fun r : ℝ => a + r * b) b 0 := fun a b => by simpa using ((hasDerivAt_id (0 : ℝ)).mul_const b).const_add a
  have lin : HasDerivAt (fun r : ℝ => (par1 K S j e, raw1 S.F s) + r • ((0 : ℝ × ℝ × Space), L)) ((0 : ℝ × ℝ × Space), L) 0 := by
    simpa using ((hasDerivAt_id (0 : ℝ)).smul_const ((0 : ℝ × ℝ × Space), L)).const_add (par1 K S j e, raw1 S.F s)
  have d' : HasFDerivAt (Lumq (K j).f) (fderiv ℝ (Lumq (K j).f) (par1 K S j e, raw1 S.F s)) ((par1 K S j e, raw1 S.F s) + (0 : ℝ) • ((0 : ℝ × ℝ × Space), L)) := by rw [zero_smul, add_zero]; exact d
  have b := d'.comp_hasDerivAt (0 : ℝ) lin
  have sqs : ∀ r : ℝ, sq (fun a b : Fin 3 => S.h s a b + r * half (g s).1.2 a b) u = sq (S.h s) u + r * sq (g s).1.2 u := fun r => by
    unfold sq half; simp only [Fin.sum_univ_three]; ring
  have rt : HasDerivAt (fun r : ℝ => √(S.N s ^ 2 + r * (2 * S.N s * (g s).1.1))) (g s).1.1 0 := by
    have := (ln (S.N s ^ 2) (2 * S.N s * (g s).1.1)).sqrt (by simpa using n0.ne')
    refine this.congr_deriv ?_
    rw [zero_mul, add_zero, Real.sqrt_sq n0.le]; field_simp
  have rt0 : √(S.N s ^ 2 + (0 : ℝ) * (2 * S.N s * (g s).1.1)) = S.N s := by rw [zero_mul, add_zero, Real.sqrt_sq n0.le]
  have q : HasDerivAt (fun r : ℝ => (K j).M (place e) * √(√(S.N s ^ 2 + r * (2 * S.N s * (g s).1.1)) ^ 2 - (sq (S.h s) u + r * sq (g s).1.2 u))
      + (K j).m (place e) * ((K j).f * (√(S.N s ^ 2 + r * (2 * S.N s * (g s).1.1)) * (S.F.y s + r * L.2.2.1)) + √(S.N s ^ 2 + r * (2 * S.N s * (g s).1.1)) * (S.F.kap s + r * L.2.2.2)))
      ((K j).M (place e) * ((S.N s * (g s).1.1 - sq (g s).1.2 u / 2) / √(S.N s ^ 2 - sq (S.h s) u)) + (K j).m (place e) * ((K j).f * (g s).2.1.1 + (g s).2.1.2.2.1)) 0 := by
    have a1 := ((rt.pow 2).sub (ln (sq (S.h s) u) (sq (g s).1.2 u))).sqrt (by
      show √(S.N s ^ 2 + (0 : ℝ) * (2 * S.N s * (g s).1.1)) ^ 2 - (sq (S.h s) u + 0 * sq (g s).1.2 u) ≠ 0
      rw [rt0, zero_mul, add_zero]; exact slow.ne')
    have a2 := rt.mul (ln (S.F.y s) L.2.2.1)
    have a3 := rt.mul (ln (S.F.kap s) L.2.2.2)
    refine ((a1.const_mul ((K j).M (place e))).add (((a2.const_mul (K j).f).add a3).const_mul ((K j).m (place e)))).congr_deriv ?_
    simp only [zero_mul, add_zero, Real.sqrt_sq n0.le, Pi.sub_apply, Pi.pow_apply, L3', L4]
    have r0 := (Real.sqrt_pos.2 slow).ne'
    have := n0.ne'
    field_simp
    ring
  have e1 : (fun r : ℝ => Lumq (K j).f ((par1 K S j e, raw1 S.F s) + r • ((0 : ℝ × ℝ × Space), L))) = fun r : ℝ => (K j).M (place e) * √(√(S.N s ^ 2 + r * (2 * S.N s * (g s).1.1)) ^ 2 - (sq (S.h s) u + r * sq (g s).1.2 u))
      + (K j).m (place e) * ((K j).f * (√(S.N s ^ 2 + r * (2 * S.N s * (g s).1.1)) * (S.F.y s + r * L.2.2.1)) + √(S.N s ^ 2 + r * (2 * S.N s * (g s).1.1)) * (S.F.kap s + r * L.2.2.2)) := by
    funext r
    have e2 : (par1 K S j e, raw1 S.F s) + r • ((0 : ℝ × ℝ × Space), L) = (((K j).M (place e), (K j).m (place e), u), (S.N s ^ 2 + r * (2 * S.N s * (g s).1.1), (fun a b : Fin 3 => S.h s a b + r * half (g s).1.2 a b), S.F.y s + r * L.2.2.1, S.F.kap s + r * L.2.2.2)) := by
      refine Prod.ext ?_ (Prod.ext ?_ (Prod.ext ?_ (Prod.ext rfl rfl)))
      · show par1 K S j e + r • (0 : ℝ × ℝ × Space) = _; rw [smul_zero, add_zero]; rfl
      · show -(S.F.g s 0 0) + r * L.1 = _; rw [T0, L1]
      · show (fun a b : Fin 3 => S.F.g s a.succ b.succ) + r • half (g s).1.2 = _; rw [hh]; rfl
    rw [e2]; unfold Lumq Lump; simp only [sqs]
  have b' : HasDerivAt (fun r : ℝ => Lumq (K j).f ((par1 K S j e, raw1 S.F s) + r • ((0 : ℝ × ℝ × Space), L))) (fderiv ℝ (Lumq (K j).f) (par1 K S j e, raw1 S.F s) ((0 : ℝ × ℝ × Space), L)) 0 := b
  rw [e1] at b'
  exact b'.unique q
end one
end LCC13
