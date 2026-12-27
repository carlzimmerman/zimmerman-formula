import LCC13_Jet
import LCC10_Limit
/-! The same action read from the fields as they stand in it (metric, y, kap), a change of all fields at once, and how smooth the action is as a function of what it reads. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near)
open LCC9 (spread)
open LCC10 hiding Same

variable {k : ℕ}

/-! ### all fields but the places of matter, and a change of them -/
/-- a change of -g_00 and of the shape; of y, nu, kap, mu; of P, Q, Z, Xi; of the helper -/
abbrev Fld := (ℝ × Shape) × (ℝ × ℝ × ℝ × ℝ) × (Space × Space × Space × Space) × Space
/-- a shape with both halves made equal -/
noncomputable def half (X : Shape) : Shape := fun i j => (X i j + X j i) / 2
noncomputable def nudge (F : World k) (f : Event → Fld) (s : ℝ) : World k where
  g e := F.g e + s • blk (-(f e).1.1) (half (f e).1.2)
  y e := F.y e + s * (f e).2.1.1
  nu e := F.nu e + s * (f e).2.1.2.1
  kap e := F.kap e + s * (f e).2.1.2.2.1
  mu e := F.mu e + s * (f e).2.1.2.2.2
  P e := F.P e + s • (f e).2.2.1.1
  Q e := F.Q e + s • (f e).2.2.1.2.1
  Z e := F.Z e + s • (f e).2.2.1.2.2.1
  Xi e := F.Xi e + s • (f e).2.2.1.2.2.2
  v := F.v
noncomputable def nudgeL (l : Event → Space) (f : Event → Fld) (s : ℝ) (e : Event) : Space := l e + s • (f e).2.2.2

/-- what the action reads of a change with the values f and the slopes d -/
noncomputable def look : Fld × (Fin 4 → Fld) →L[ℝ] Jets :=
  { toFun := fun p => ((p.1.1.1, fun i => (p.2 i.succ).1.1), (half p.1.1.2, fun c => half (p.2 c).1.2), ∑ i, (p.2 i.succ).2.2.2 i,
      ((p.1.2.1.1, fun i => (p.2 i.succ).2.1.1), (p.1.2.1.2.1, fun i => (p.2 i.succ).2.1.2.1), (p.1.2.1.2.2.1, fun i => (p.2 i.succ).2.1.2.2.1), (p.1.2.1.2.2.2, fun i => (p.2 i.succ).2.1.2.2.2)), p.1.2.2.1)
    map_add' := fun p p' => by
      refine Prod.ext (Prod.ext rfl rfl) (Prod.ext (Prod.ext ?_ ?_) (Prod.ext ?_ (Prod.ext rfl rfl)))
      · funext i j; simp only [half, Prod.fst_add, Prod.snd_add, Pi.add_apply]; ring
      · funext c i j; simp only [half, Prod.fst_add, Prod.snd_add, Pi.add_apply]; ring
      · simp only [Prod.fst_add, Prod.snd_add, Pi.add_apply, PiLp.add_apply, Finset.sum_add_distrib]
    map_smul' := fun r p => by
      refine Prod.ext (Prod.ext rfl rfl) (Prod.ext (Prod.ext ?_ ?_) (Prod.ext ?_ (Prod.ext rfl rfl)))
      · funext i j; simp only [half, Prod.smul_fst, Prod.smul_snd, Pi.smul_apply, smul_eq_mul, RingHom.id_apply]; ring
      · funext c i j; simp only [half, Prod.smul_fst, Prod.smul_snd, Pi.smul_apply, smul_eq_mul, RingHom.id_apply]; ring
      · simp only [Prod.smul_fst, Prod.smul_snd, Pi.smul_apply, PiLp.smul_apply, smul_eq_mul, Finset.mul_sum, RingHom.id_apply]
    cont := by unfold half; fun_prop }
lemma look_eq (p : Fld × (Fin 4 → Fld)) : look p = ((p.1.1.1, fun i => (p.2 i.succ).1.1), (half p.1.1.2, fun c => half (p.2 c).1.2), ∑ i, (p.2 i.succ).2.2.2 i,
      ((p.1.2.1.1, fun i => (p.2 i.succ).2.1.1), (p.1.2.1.2.1, fun i => (p.2 i.succ).2.1.2.1), (p.1.2.1.2.2.1, fun i => (p.2 i.succ).2.1.2.2.1), (p.1.2.1.2.2.2, fun i => (p.2 i.succ).2.1.2.2.2)), p.1.2.2.1) := rfl

/-- what a bit of matter reads where it stands: -g_00, h, y, kap -/
abbrev Spt := ℝ × Shape × ℝ × ℝ
noncomputable def look1 : Fld →L[ℝ] Spt :=
  { toFun := fun f => (f.1.1, half f.1.2, f.2.1.1, f.2.1.2.2.1)
    map_add' := fun p p' => by
      refine Prod.ext rfl (Prod.ext ?_ rfl)
      funext i j; simp only [half, Prod.fst_add, Prod.snd_add, Pi.add_apply]; ring
    map_smul' := fun r p => by
      refine Prod.ext rfl (Prod.ext ?_ rfl)
      funext i j; simp only [half, Prod.smul_fst, Prod.smul_snd, Pi.smul_apply, smul_eq_mul, RingHom.id_apply]; ring
    cont := by unfold half; fun_prop }
lemma look1_eq (f : Fld) : look1 f = (f.1.1, half f.1.2, f.2.1.1, f.2.1.2.2.1) := rfl

/-- all slopes of a change -/
noncomputable def slop (f : Event → Fld) (e : Event) (c : Fin 4) : Fld := fderiv ℝ f e (Pi.single c 1)
lemma slop_of {f : Event → Fld} {e : Event} (h : DifferentiableAt ℝ f e) (L : Fld →L[ℝ] ℝ) (c : Fin 4) : D c (fun z => L (f z)) e = L (slop f e c) := by
  have := (L.hasFDerivAt.comp e h.hasFDerivAt).fderiv
  exact congrArg (fun M => M (Pi.single c 1)) this

/-! ### the action read from the metric -/
noncomputable def raw (F : World k) (l : Event → Space) (e : Event) : Jets :=
  ((-(F.g e 0 0), fun i => D i.succ (fun z => -(F.g z 0 0)) e), (fun i j => F.g e i.succ j.succ, fun c i j => D c (fun z => F.g z i.succ j.succ) e), spread l e,
    ((F.y e, fun i => D i.succ F.y e), (F.nu e, fun i => D i.succ F.nu e), (F.kap e, fun i => D i.succ F.kap e), (F.mu e, fun i => D i.succ F.mu e)), (F.P e, F.Q e, F.Z e, F.Xi e))
noncomputable def raw1 (F : World k) (e : Event) : Spt := (-(F.g e 0 0), fun i j => F.g e i.succ j.succ, F.y e, F.kap e)
/-- from -g_00, y, kap to N, N y, N kap -/
noncomputable def hat (x : Jets) : Jets :=
  ((√x.1.1, fun i => x.1.2 i / (2 * √x.1.1)), x.2.1, x.2.2.1, ((√x.1.1 * x.2.2.2.1.1.1, fun i => √x.1.1 * x.2.2.2.1.1.2 i + x.2.2.2.1.1.1 * (x.1.2 i / (2 * √x.1.1))), x.2.2.2.1.2.1,
    (√x.1.1 * x.2.2.2.1.2.2.1.1, fun i => √x.1.1 * x.2.2.2.1.2.2.1.2 i + x.2.2.2.1.2.2.1.1 * (x.1.2 i / (2 * √x.1.1))), x.2.2.2.1.2.2.2), x.2.2.2.2)
noncomputable def Lumq (f : ℝ) (z : (ℝ × ℝ × Space) × Spt) : ℝ := Lump z.1.1 z.1.2.1 f √z.2.1 z.2.2.1 (√z.2.1 * z.2.2.2.1) (√z.2.1 * z.2.2.2.2) z.1.2.2

/-- no drift, a clock that runs, slices that measure lengths -/
structure Plain (g : Tab) : Prop where
  off : ∀ i : Fin 3, g 0 i.succ = 0 ∧ g i.succ 0 = 0
  run : g 0 0 < 0
  det : 0 < (Matrix.of fun i j : Fin 3 => g i.succ j.succ).det
  symm : ∀ i j : Fin 3, g i.succ j.succ = g j.succ i.succ
lemma Plain.mix {g : Tab} (h : Plain g) : g = mix √(-(g 0 0)) 0 (fun i j => g i.succ j.succ) := by
  refine tab_ext ?_ (fun j => ?_) (fun i => ?_) fun i j => rfl
  · rw [mix00, Real.sq_sqrt (by linarith [h.run])]; simp
  · rw [(h.off j).1]; simp
  · rw [(h.off i).2]; simp

theorem dens_raw (w : Law) (K : Fin k → Kind) {F : World k} (l : Event → Space) {e : Event} (hg : ∀ᶠ z in 𝓝 e, Plain (F.g z)) (dg : ∀ a b, DifferentiableAt ℝ (fun z => F.g z a b) e) (hs : ∀ j, Plain (F.g (spot (F.v j) e))) :
    LCC11.dens w K F l e = Act w (hat (raw F l e)) - ∑ j, Lumq (K j).f (((K j).M (place e), (K j).m (place e), dash (F.v j) e), raw1 F (spot (F.v j) e)) := by
  have p := hg.self_of_nhds
  have r0 : 0 < -(F.g e 0 0) := by linarith [p.run]
  have n0 := Real.sqrt_pos.2 r0
  have dn : ∀ c, HasD c (fun z => √(-(F.g z 0 0))) (D c (fun z => -(F.g z 0 0)) e / (2 * √(-(F.g e 0 0)))) e := fun c => by
    have a := (DifferentiableAt.hasFDerivAt (dg 0 0).fun_neg).sqrt r0.ne'
    refine ⟨a.differentiableAt, ?_⟩
    have := congrArg (fun L => L (Pi.single c 1)) a.fderiv
    refine this.trans ?_
    simp only [smul_apply, smul_eq_mul, D]; field_simp
  rw [dens_told w K (N := fun z => √(-(F.g z 0 0))) (h := fun z i j => F.g z i.succ j.succ) l
    (hg.mono fun z q => ⟨q.mix, Real.sqrt_pos.2 (by linarith [q.run]), q.det, q.symm⟩) (dn 0).d (fun i j => dg _ _) fun j => ⟨(hs j).mix, Real.sqrt_pos.2 (by linarith [(hs j).run]), (hs j).det⟩]
  have J : jets (fun z => √(-(F.g z 0 0))) (fun z i j => F.g z i.succ j.succ) l F e = hat (raw F l e) := by
    unfold jets hat raw; simp only [(dn _).v]; rfl
  rw [J]; rfl

/-! ### how smooth it is -/
lemma hat_cd {n : WithTop ℕ∞} {x : Jets} (h : 0 < x.1.1) : ContDiffAt ℝ n hat x := by
  have r : ContDiffAt ℝ n (fun x : Jets => √x.1.1) x := ContDiffAt.sqrt (by fun_prop) h.ne'
  have r0 : √x.1.1 ≠ 0 := (Real.sqrt_pos.2 h).ne'
  have m : ∀ i, ContDiffAt ℝ n (fun x : Jets => x.1.2 i / (2 * √x.1.1)) x := fun i => ContDiffAt.div (by fun_prop) (contDiffAt_const.mul r) (mul_ne_zero two_ne_zero r0)
  unfold hat
  refine (r.prodMk (contDiffAt_pi.2 m)).prodMk (ContDiffAt.prodMk (by fun_prop) (ContDiffAt.prodMk (by fun_prop) (ContDiffAt.prodMk (ContDiffAt.prodMk ?_ (ContDiffAt.prodMk (by fun_prop) (ContDiffAt.prodMk ?_ (by fun_prop)))) (by fun_prop))))
  · exact (r.mul (by fun_prop)).prodMk (contDiffAt_pi.2 fun i => (r.mul (by fun_prop)).add (ContDiffAt.mul (by fun_prop) (m i)))
  · exact (r.mul (by fun_prop)).prodMk (contDiffAt_pi.2 fun i => (r.mul (by fun_prop)).add (ContDiffAt.mul (by fun_prop) (m i)))

/-- where the action is smooth to first order -/
structure Nice (w : Law) (x : Jets) : Prop where
  run : 0 < x.1.1
  real : Real3 x.2.1.1
  thr : ContDiffAt ℝ 1 w.thr x.2.2.2.1.2.2.2.1
lemma Grav_cd (Lam : ℝ) {x : Jets} (h0 : 0 < x.1.1) (hd : 0 < (Matrix.of x.2.1.1).det) {n : WithTop ℕ∞} : ContDiffAt ℝ n (fun x : Jets => Grav Lam x.1.1 x.1.2 x.2.1.1 x.2.1.2 x.2.2.1) x := by
  have h1 : ∀ i j, ContDiffAt ℝ n (fun z : Jets => z.2.1.1 i j) x := fun i j => by fun_prop
  have h2 : ∀ i j, ContDiffAt ℝ n (fun z : Jets => (fun i j => z.2.1.2 0 i j / 2 : Shape) i j) x := fun i j => by fun_prop
  have h3 : ∀ m i j, ContDiffAt ℝ n (fun z : Jets => (fun m => z.2.1.2 m.succ : Fin 3 → Shape) m i j) x := fun m i j => by fun_prop
  have q := cd_qi h1 hd
  have r := cd_root h1 hd
  have u := cd_up q h2
  have l := cd_L3 q h3
  have f := cd_Fl q h3
  simp only [LCC11.L3_tail, LCC11.Fl_tail] at l f
  have N : ContDiffAt ℝ n (fun z : Jets => z.1.1) x := by fun_prop
  have r0 := (Real.sqrt_pos.2 hd).ne'
  have a1 : ContDiffAt ℝ n (fun z : Jets => ∑ i, ∑ j, up (qi z.2.1.1) (fun i j => z.2.1.2 0 i j / 2) i j * up (qi z.2.1.1) (fun i j => z.2.1.2 0 i j / 2) j i - (∑ i, up (qi z.2.1.1) (fun i j => z.2.1.2 0 i j / 2) i i) ^ 2) x := by fun_prop
  have t : ContDiffAt ℝ n (fun z : Jets => ∑ i, up (qi z.2.1.1) (fun i j => z.2.1.2 0 i j / 2) i i) x := by fun_prop
  have a2 : ContDiffAt ℝ n (fun z : Jets => z.1.1 * L3 (qi z.2.1.1) z.2.1.2 - ∑ i, z.1.2 i * Fl (qi z.2.1.1) z.2.1.2 i) x := by fun_prop
  have s1 : ContDiffAt ℝ n (fun z : Jets => z.2.2.1) x := by fun_prop
  unfold Grav
  exact ((((r.div N h0.ne').mul a1).add ((((contDiffAt_const.mul t).mul s1).sub ((contDiffAt_const.mul (s1.pow 2)).div r r0)).div N h0.ne')).add (r.mul a2)).sub ((contDiffAt_const.mul N).mul r)
lemma Act_cd {w : Law} {x : Jets} (h : Nice w x) : ContDiffAt ℝ 1 (Act w) x := by
  have r := cd_root (n := 1) (h := fun z : Jets => z.2.1.1) (x := x) (fun i j => by fun_prop) h.real.det_pos
  have W : ContDiffAt ℝ 1 (fun z : Jets => Wr w.c (w.thr z.2.2.2.1.2.2.2.1) √(sq z.2.1.1 z.2.2.2.2.1)) x := by
    have t : ContDiffAt ℝ 1 (fun z : Jets => w.thr z.2.2.2.1.2.2.2.1) x := ContDiffAt.comp (g := w.thr) (f := fun z : Jets => z.2.2.2.1.2.2.2.1) x h.thr (by fun_prop)
    exact ContDiffAt.comp (g := fun z : ℝ × Shape × Space => Wr w.c z.1 √(sq z.2.1 z.2.2)) (f := fun z : Jets => (w.thr z.2.2.2.1.2.2.2.1, z.2.1.1, z.2.2.2.2.1)) x (Wq_c1 w.c (w.pos _) h.real _) (t.prodMk (by fun_prop))
  have a : ContDiffAt ℝ 1 (fun z : Jets => ∑ i, z.2.2.2.2.1 i * z.2.2.2.1.1.2 i) x := by fun_prop
  have b : ContDiffAt ℝ 1 (fun z : Jets => ∑ i, z.2.2.2.2.2.1 i * z.2.2.2.1.2.2.1.2 i) x := by fun_prop
  have c : ContDiffAt ℝ 1 (fun z : Jets => ∑ i, z.2.2.2.2.2.2.1 i * z.2.2.2.1.2.1.2 i) x := by fun_prop
  have d : ContDiffAt ℝ 1 (fun z : Jets => ∑ i, z.2.2.2.2.2.2.2 i * z.2.2.2.1.2.2.2.2 i) x := by fun_prop
  have N : ContDiffAt ℝ 1 (fun z : Jets => z.1.1) x := by fun_prop
  have y : ContDiffAt ℝ 1 (fun z : Jets => z.2.2.2.1.1.1 * z.2.2.2.1.2.1.1) x := by fun_prop
  have m : ContDiffAt ℝ 1 (fun z : Jets => z.2.2.2.1.2.2.1.1 * z.2.2.2.1.2.2.2.1) x := by fun_prop
  exact ((Grav_cd w.Lam h.run h.real.det_pos).div_const _).add (r.mul (((((((a.sub (N.mul W)).add y).add m).add b).add (N.mul c)).add (N.mul d))))
lemma Lumq_cd (f : ℝ) {z : (ℝ × ℝ × Space) × Spt} (h0 : 0 < z.2.1) (h1 : sq z.2.2.1 z.1.2.2 < z.2.1) {n : WithTop ℕ∞} : ContDiffAt ℝ n (Lumq f) z := by
  have r : ContDiffAt ℝ n (fun z : (ℝ × ℝ × Space) × Spt => √z.2.1) z := ContDiffAt.sqrt (by fun_prop) h0.ne'
  have s : ContDiffAt ℝ n (fun z : (ℝ × ℝ × Space) × Spt => sq z.2.2.1 z.1.2.2) z := by unfold sq; fun_prop
  have t : ContDiffAt ℝ n (fun z : (ℝ × ℝ × Space) × Spt => √(√z.2.1 ^ 2 - sq z.2.2.1 z.1.2.2)) z := ContDiffAt.sqrt ((r.pow 2).sub s) (by rw [Real.sq_sqrt h0.le]; exact (sub_pos.2 h1).ne')
  unfold Lumq Lump
  exact (ContDiffAt.mul (by fun_prop) t).add (ContDiffAt.mul (by fun_prop) ((contDiffAt_const.mul (r.mul (by fun_prop))).add (r.mul (by fun_prop))))
end LCC13
