import LCC19_Statement
import LCC13_Vary
import LCC8_Clock
/-! THE ACTION AS A FUNCTION OF WHAT IT READS, all ten parts of the metric free: the density in full, how smooth it is, and what it reads of a change of the fields. Only the smoothness that `Fits` asks for is used, not that the action is stationary. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC19.Whole
open LCC1 LCC2 LCC3 LCC13
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (spread Glued)
open LCC10 (Shape Real3 hof)

variable {k : ℕ}

/-- a table of numbers with a size; a number and its slopes in the slice -/
abbrev TT := Fin 4 → Fin 4 → ℝ
abbrev Nb := ℝ × (Fin 3 → ℝ)
/-- what the action reads of all fields but the places of matter: metric and its slopes; y, nu, kap, mu with theirs; P, Q, Z, Xi; the helper's spreading -/
abbrev Big := (TT × (Fin 4 → TT)) × (Nb × Nb × Nb × Nb) × (Space × Space × Space × Space) × ℝ
/-- a change of them: of the metric; of y, nu, kap, mu; of P, Q, Z, Xi; of the helper -/
abbrev Chg := TT × (ℝ × ℝ × ℝ × ℝ) × (Space × Space × Space × Space) × Space

/-- the slope of the clock's rate, from the metric and its slopes -/
noncomputable def slip (g : TT) (dg : Fin 4 → TT) (c : Fin 4) : ℝ := lapse (Matrix.of g) ^ 3 / 2 * dinv (Matrix.of g) (fun c => Matrix.of (dg c)) c 0 0
noncomputable def rt (g : TT) : ℝ := √(Matrix.of fun i j : Fin 3 => g i.succ j.succ).det
noncomputable def Den (w : Law) (x : Big) : ℝ :=
  (Lag (Matrix.of x.1.1) (fun c => Matrix.of (x.1.2 c)) - 0 * (vol (Matrix.of x.1.1) * Theta (Matrix.of x.1.1) (fun c => Matrix.of (x.1.2 c)) ^ 2) - 2 * w.Lam * vol (Matrix.of x.1.1)) / (16 * Real.pi * w.c.G)
  + vol (Matrix.of x.1.1) * ((∑ i : Fin 3, x.2.2.1.1 i * x.2.1.1.2 i) - Wr w.c (w.thr x.2.1.2.2.2.1) √(sq (fun i j => x.1.1 i.succ j.succ) x.2.2.1.1) + x.2.1.1.1 * x.2.1.2.1.1 + x.2.1.2.2.1.1 * x.2.1.2.2.2.1
      + (∑ i : Fin 3, x.2.2.1.2.1 i * x.2.1.2.2.1.2 i) + (∑ i : Fin 3, x.2.2.1.2.2.1 i * x.2.1.2.1.2 i) + ∑ i : Fin 3, x.2.2.1.2.2.2 i * x.2.1.2.2.2.2 i)
  + vol (Matrix.of x.1.1) * (x.2.1.1.1 * ((∑ i : Fin 3, x.2.2.1.1 i * slip x.1.1 x.1.2 i.succ) / lapse (Matrix.of x.1.1)) + x.2.1.2.2.1.1 * ((∑ i : Fin 3, x.2.2.1.2.1 i * slip x.1.1 x.1.2 i.succ) / lapse (Matrix.of x.1.1)))
  + vol (Matrix.of x.1.1) * (4 * Theta (Matrix.of x.1.1) (fun c => Matrix.of (x.1.2 c)) * (x.2.2.2 / (rt x.1.1 * lapse (Matrix.of x.1.1))) - 6 * (x.2.2.2 / (rt x.1.1 * lapse (Matrix.of x.1.1))) ^ 2) / (16 * Real.pi * w.c.G)
/-- one kind of matter: rest mass, charge and dx/dt of a bit; metric, y, kap where it stands -/
noncomputable def Mat (f : ℝ) (z : (ℝ × ℝ × Space) × (TT × ℝ × ℝ)) : ℝ := bit z.1.1 z.1.2.1 f (Matrix.of z.2.1) z.2.2.1 z.2.2.2 (Fin.cons 1 fun i : Fin 3 => z.1.2.2 i)

noncomputable def nb (F : Event → ℝ) (e : Event) : Nb := (F e, fun i => D i.succ F e)
noncomputable def big (F : World k) (l : Event → Space) (e : Event) : Big :=
  ((fun a b => F.g e a b, fun c a b => D c (fun z => F.g z a b) e), (nb F.y e, nb F.nu e, nb F.kap e, nb F.mu e), (F.P e, F.Q e, F.Z e, F.Xi e), spread l e)
noncomputable def there (F : World k) (e : Event) : TT × ℝ × ℝ := (fun a b => F.g e a b, F.y e, F.kap e)

/-- a clock that runs, and slices that lie across it -/
def Runs (g : Tab) : Prop := g.det < 0 ∧ g⁻¹ 0 0 < 0

theorem dens_big (w : Law) (K : Fin k → Kind) (F : World k) (l : Event → Space) {e : Event} (hg : ∀ a b, ContDiffAt ℝ 1 (fun z => F.g z a b) e) (r : Runs (F.g e)) :
    LCC11.dens w K F l e = Den w (big F l e) - ∑ j, Mat (K j).f (((K j).M (place e), (K j).m (place e), dash (F.v j) e), there F (spot (F.v j) e)) := by
  have L : ∀ c, D c (fun z => lapse (F.g z)) e = slip (fun a b => F.g e a b) (fun c a b => D c (fun z => F.g z a b) e) c := fun c => LCC8.d_lapse hg r.1.ne r.2 _
  have lf : ∀ V : Space, LCC9.lift F.g V e = (∑ i : Fin 3, V i * slip (fun a b => F.g e a b) (fun c a b => D c (fun z => F.g z a b) e) i.succ) / lapse (F.g e) := fun V => by
    unfold LCC9.lift along; simp only [L]
  unfold LCC11.dens LCC9.dens LCC3.dens LCC11.lift LCC11.root
  rw [lf, lf]
  have m : ∀ j, bit ((K j).M (place e)) ((K j).m (place e)) (K j).f (F.g (spot (F.v j) e)) (F.y (spot (F.v j) e)) (F.kap (spot (F.v j) e)) (pace (F.v j) e) = Mat (K j).f (((K j).M (place e), (K j).m (place e), dash (F.v j) e), there F (spot (F.v j) e)) := fun j => rfl
  simp only [m]
  have q : Den w (big F l e) = (Lag (F.g e) (slopes F.g e) - 0 * (vol (F.g e) * Theta (F.g e) (slopes F.g e) ^ 2) - 2 * w.Lam * vol (F.g e)) / (16 * Real.pi * w.c.G)
      + vol (F.g e) * (along (F.P e) F.y e - (w.par (F.mu e)).W (len (F.g e) (F.P e)) + F.y e * F.nu e + F.kap e * F.mu e + along (F.Q e) F.kap e + along (F.Z e) F.nu e + along (F.Xi e) F.mu e)
      + vol (F.g e) * (F.y e * ((∑ i : Fin 3, F.P e i * slip (fun a b => F.g e a b) (fun c a b => D c (fun z => F.g z a b) e) i.succ) / lapse (F.g e)) + F.kap e * ((∑ i : Fin 3, F.Q e i * slip (fun a b => F.g e a b) (fun c a b => D c (fun z => F.g z a b) e) i.succ) / lapse (F.g e)))
      + vol (F.g e) * (4 * Theta (F.g e) (slopes F.g e) * (spread l e / (√(Matrix.of fun i j : Fin 3 => F.g e i.succ j.succ).det * lapse (F.g e))) - 6 * (spread l e / (√(Matrix.of fun i j : Fin 3 => F.g e i.succ j.succ).det * lapse (F.g e))) ^ 2) / (16 * Real.pi * w.c.G) := rfl
  rw [q]
  show _ = _
  simp only [Law.par]
  ring

/-! ### how smooth it is -/
section smooth
variable {x : Big}
lemma cg (a b : Fin 4) : ContDiffAt ℝ 1 (fun z : Big => (Matrix.of z.1.1 : Tab) a b) x := by
  show ContDiffAt ℝ 1 (fun z : Big => z.1.1 a b) x; fun_prop
lemma cdg (c a b : Fin 4) : ContDiffAt ℝ 1 (fun z : Big => ((fun c => Matrix.of (z.1.2 c)) : Slopes) c a b) x := by
  show ContDiffAt ℝ 1 (fun z : Big => z.1.2 c a b) x; fun_prop
lemma cd_slip (r : Runs (Matrix.of x.1.1)) (c : Fin 4) : ContDiffAt ℝ 1 (fun z : Big => slip z.1.1 z.1.2 c) x := by
  have L := LCC3.cd_lapse (n := 1) (g := fun z : Big => (Matrix.of z.1.1 : Tab)) (x := x) cg r.1.ne r.2
  have I := cd_inv (n := 1) (g := fun z : Big => (Matrix.of z.1.1 : Tab)) (x := x) cg r.1.ne
  unfold slip dinv
  exact ((L.pow 3).div_const 2).mul (ContDiffAt.sum fun d _ => ContDiffAt.sum fun e _ => ((I 0 d).mul (cdg c d e)).mul (I e 0)).neg
lemma cd_rt (hR : Real3 fun i j => x.1.1 i.succ j.succ) : ContDiffAt ℝ 1 (fun z : Big => rt z.1.1) x :=
  LCC10.cd_root (n := 1) (h := fun (z : Big) (i j : Fin 3) => z.1.1 i.succ j.succ) (x := x) (fun i j => by fun_prop) hR.det_pos
theorem Den_cd {w : Law} (r : Runs (Matrix.of x.1.1)) (hR : Real3 fun i j => x.1.1 i.succ j.succ) (ht : ContDiffAt ℝ 1 w.thr x.2.1.2.2.2.1) : ContDiffAt ℝ 1 (Den w) x := by
  have L := LCC3.cd_lapse (n := 1) (g := fun z : Big => (Matrix.of z.1.1 : Tab)) (x := x) cg r.1.ne r.2
  have V := cd_vol (n := 1) (g := fun z : Big => (Matrix.of z.1.1 : Tab)) (x := x) cg r.1
  have G := cd_lag (n := 1) (g := fun z : Big => (Matrix.of z.1.1 : Tab)) (k := fun z : Big => fun c => Matrix.of (z.1.2 c)) (x := x) cg r.1 cdg
  have Th := cd_theta (n := 1) (g := fun z : Big => (Matrix.of z.1.1 : Tab)) (k := fun z : Big => fun c => Matrix.of (z.1.2 c)) (x := x) cg r.1.ne r.2 cdg
  have R := cd_rt hR
  have sl := fun i : Fin 3 => cd_slip r i.succ
  have L0 := (LCC8.lapse_pos r.2).ne'
  have R0 : rt x.1.1 ≠ 0 := (Real.sqrt_pos.2 hR.det_pos).ne'
  have W : ContDiffAt ℝ 1 (fun z : Big => Wr w.c (w.thr z.2.1.2.2.2.1) √(sq (fun i j => z.1.1 i.succ j.succ) z.2.2.1.1)) x := by
    have t : ContDiffAt ℝ 1 (fun z : Big => w.thr z.2.1.2.2.2.1) x := ContDiffAt.comp (g := w.thr) (f := fun z : Big => z.2.1.2.2.2.1) x ht (by fun_prop)
    have h : ContDiffAt ℝ 1 (fun z : Big => (fun i j => z.1.1 i.succ j.succ : Shape)) x := contDiffAt_pi.2 fun i => contDiffAt_pi.2 fun j => by fun_prop
    exact ContDiffAt.comp (g := fun z : ℝ × Shape × Space => Wr w.c z.1 √(sq z.2.1 z.2.2)) (f := fun z : Big => (w.thr z.2.1.2.2.2.1, (fun i j => z.1.1 i.succ j.succ : Shape), z.2.2.1.1)) x (Wq_c1 w.c (w.pos _) hR _) (t.prodMk (h.prodMk (by fun_prop)))
  have s1 : ContDiffAt ℝ 1 (fun z : Big => ∑ i : Fin 3, z.2.2.1.1 i * z.2.1.1.2 i) x := by fun_prop
  have s2 : ContDiffAt ℝ 1 (fun z : Big => ∑ i : Fin 3, z.2.2.1.2.1 i * z.2.1.2.2.1.2 i) x := by fun_prop
  have s3 : ContDiffAt ℝ 1 (fun z : Big => ∑ i : Fin 3, z.2.2.1.2.2.1 i * z.2.1.2.1.2 i) x := by fun_prop
  have s4 : ContDiffAt ℝ 1 (fun z : Big => ∑ i : Fin 3, z.2.2.1.2.2.2 i * z.2.1.2.2.2.2 i) x := by fun_prop
  have y1 : ContDiffAt ℝ 1 (fun z : Big => z.2.1.1.1 * z.2.1.2.1.1) x := by fun_prop
  have y2 : ContDiffAt ℝ 1 (fun z : Big => z.2.1.2.2.1.1 * z.2.1.2.2.2.1) x := by fun_prop
  have t1 : ContDiffAt ℝ 1 (fun z : Big => ∑ i : Fin 3, z.2.2.1.1 i * slip z.1.1 z.1.2 i.succ) x := ContDiffAt.sum fun i _ => ContDiffAt.mul (by fun_prop) (sl i)
  have t2 : ContDiffAt ℝ 1 (fun z : Big => ∑ i : Fin 3, z.2.2.1.2.1 i * slip z.1.1 z.1.2 i.succ) x := ContDiffAt.sum fun i _ => ContDiffAt.mul (by fun_prop) (sl i)
  have q : ContDiffAt ℝ 1 (fun z : Big => z.2.2.2 / (rt z.1.1 * lapse (Matrix.of z.1.1))) x := ContDiffAt.div (by fun_prop) (R.mul L) (mul_ne_zero R0 L0)
  have b1 : ContDiffAt ℝ 1 (fun z : Big => z.2.1.1.1) x := by fun_prop
  have b2 : ContDiffAt ℝ 1 (fun z : Big => z.2.1.2.2.1.1) x := by fun_prop
  unfold Den
  exact ((((G.sub (contDiffAt_const.mul (V.mul (Th.pow 2)))).sub (contDiffAt_const.mul V)).div_const _).add (V.mul ((((((s1.sub W).add y1).add y2).add s2).add s3).add s4))).add
    (V.mul ((b1.mul (t1.div L L0)).add (b2.mul (t2.div L L0)))) |>.add ((V.mul (((contDiffAt_const.mul Th).mul q).sub (contDiffAt_const.mul (q.pow 2)))).div_const _)
theorem Mat_cd (f : ℝ) {z : (ℝ × ℝ × Space) × (TT × ℝ × ℝ)} (r : Runs (Matrix.of z.2.1)) (s : 0 < -pair (Matrix.of z.2.1) (Fin.cons 1 fun i : Fin 3 => z.1.2.2 i) (Fin.cons 1 fun i : Fin 3 => z.1.2.2 i)) : ContDiffAt ℝ 1 (Mat f) z := by
  have g : ∀ a b, ContDiffAt ℝ 1 (fun z : (ℝ × ℝ × Space) × (TT × ℝ × ℝ) => (Matrix.of z.2.1 : Tab) a b) z := fun a b => by
    show ContDiffAt ℝ 1 (fun z : (ℝ × ℝ × Space) × (TT × ℝ × ℝ) => z.2.1 a b) z; fun_prop
  have L := LCC3.cd_lapse (n := 1) (g := fun z : (ℝ × ℝ × Space) × (TT × ℝ × ℝ) => (Matrix.of z.2.1 : Tab)) (x := z) g r.1.ne r.2
  have v : ∀ a, ContDiffAt ℝ 1 (fun z : (ℝ × ℝ × Space) × (TT × ℝ × ℝ) => (Fin.cons 1 fun i : Fin 3 => z.1.2.2 i : Fin 4 → ℝ) a) z := fun a => by
    refine Fin.cases ?_ (fun i => ?_) a
    · exact contDiffAt_const
    · show ContDiffAt ℝ 1 (fun z : (ℝ × ℝ × Space) × (TT × ℝ × ℝ) => z.1.2.2 i) z; fun_prop
  have p : ContDiffAt ℝ 1 (fun z : (ℝ × ℝ × Space) × (TT × ℝ × ℝ) => √(-pair (Matrix.of z.2.1) (Fin.cons 1 fun i : Fin 3 => z.1.2.2 i) (Fin.cons 1 fun i : Fin 3 => z.1.2.2 i))) z := by
    refine ContDiffAt.sqrt (ContDiffAt.neg ?_) s.ne'
    unfold pair; exact ContDiffAt.sum fun a _ => ContDiffAt.sum fun b _ => ((g a b).mul (v a)).mul (v b)
  unfold Mat bit
  exact (ContDiffAt.mul (by fun_prop) p).add ((ContDiffAt.mul (by fun_prop) (by fun_prop)).mul L)
end smooth
end LCC19.Whole
