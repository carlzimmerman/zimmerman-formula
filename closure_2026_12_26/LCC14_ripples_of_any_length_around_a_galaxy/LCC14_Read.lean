import LCC14_Quad
import LCC14_Clod
/-! moving - holding is that quadratic function of what is read, less the square of the growth. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC14
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near emb)
open LCC9 (dir stiff door spread grad lap)
open LCC10 (Shape mix)
set_option linter.unusedSectionVars false
variable {k : ℕ} {w : Law} {c : Par} {K : Fin k → Kind} {S : Rest} {Z : Set Space} {J : Set ℝ} {G : Rip k} {e : Event}

lemma hinv {c : Fin 4} {F : Event → ℝ} {v : ℝ} (h : HasD c F v e) (h0 : F e ≠ 0) : HasD c (fun z => (F z)⁻¹) (-v / F e ^ 2) e := by
  refine ⟨h.1.inv h0, ?_⟩
  have := ((hasDerivAt_inv h0).comp_hasFDerivAt e h.1.hasFDerivAt).fderiv
  unfold LCC2.D; rw [show (fun z => (F z)⁻¹) = (fun y => y⁻¹) ∘ F from rfl, this, ← h.2]; unfold LCC2.D; simp; ring
lemma kpi_pos (c : Par) : 0 < kpi c := by have := c.hG; unfold kpi; positivity
lemma bent_read (hn : ∀ i : Fin 3, D i.succ (fun z => S.n (place z)) e = sl S.n (place e) i) (hf : ∀ i : Fin 3, D i.succ (fun z => S.f (place z)) e = sl S.f (place e) i) (x : Space) (hx : place e = x) :
    bent S G e / kpi c = q3 c (jt G e) - q4 c S x (jt G e) + q5 c S x (jt G e) + q6 c S x (jt G e) - q7 c S x (jt G e) + q8 c S x (jt G e) := by
  subst hx
  have p := (kpi_pos c).ne'
  unfold bent; simp only [hn, hf]
  set j := jt G e with hj
  have e1 : 8 * ∑ i : Fin 3, D i.succ G.d e * D i.succ G.a e = kpi c * q3 c j := by unfold q3; rw [← mul_assoc, mul_div_cancel₀ _ p]; rfl
  have e2 : 8 * ∑ i : Fin 3, ∑ l : Fin 3, G.s e i l * (sl S.n (place e) i * D l.succ G.d e + D i.succ G.a e * sl S.f (place e) l) = kpi c * q4 c S (place e) j := by
    unfold q4; simp only [Finset.mul_sum]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => ?_
    change 8 * (Js j i l * (sl S.n (place e) i * Jdd j l + Jda j i * sl S.f (place e) l)) = _; field_simp
  have e3 : 8 * ∑ i : Fin 3, ∑ l : Fin 3, ((∑ m, G.s e i m * G.s e m l) - LCC10.one i l (∑ m, ∑ q, G.s e m q ^ 2) / 4) * sl S.n (place e) i * sl S.f (place e) l = kpi c * q5 c S (place e) j := by
    have o : ∀ i : Fin 3, ∑ l : Fin 3, LCC10.one i l (∑ m, ∑ q, G.s e m q ^ 2) / 4 * sl S.n (place e) i * sl S.f (place e) l = (∑ m, ∑ q, G.s e m q ^ 2) / 4 * (sl S.n (place e) i * sl S.f (place e) i) := fun i => by
      rw [Finset.sum_eq_single i (fun l _ h => by simp [LCC10.one, h.symm]) (by simp)]; simp [LCC10.one]; ring
    have sq : ∑ m : Fin 3, ∑ q : Fin 3, G.s e m q ^ 2 = ∑ m, ∑ q, Js j m q * Js j m q := Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => sq _
    simp only [sub_mul, Finset.sum_sub_distrib, o]; rw [← Finset.mul_sum, sq]
    unfold q5; rw [mul_sub, mul_sub]; congr 1
    · simp only [Finset.mul_sum, Finset.sum_mul]
      refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => Finset.sum_congr rfl fun m _ => ?_
      change 8 * (Js j i m * Js j m l * sl S.n (place e) i * sl S.f (place e) l) = _; field_simp
    · field_simp; ring
  have e4 : S.n (place e) * S.f (place e) * ∑ m : Fin 3, ∑ i : Fin 3, ∑ l : Fin 3, (-(D m.succ (fun z => G.s z i l) e ^ 2) / 4 + D m.succ (fun z => G.s z i l) e * D i.succ (fun z => G.s z m l) e / 2) = kpi c * q6 c S (place e) j := by
    unfold q6; rw [← mul_assoc, mul_div_cancel₀ _ p]; congr 1
    refine Finset.sum_congr rfl fun m _ => Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => ?_
    change -(Jds j m i l ^ 2) / 4 + Jds j m i l * Jds j i m l / 2 = _; ring
  have e5 : ∑ m : Fin 3, (sl S.n (place e) m * G.d e + S.n (place e) * D m.succ G.d e + sl S.f (place e) m * G.a e + S.f (place e) * D m.succ G.a e) * ∑ i : Fin 3, D i.succ (fun z => G.s z i m) e = kpi c * q7 c S (place e) j := by
    unfold q7; rw [← mul_assoc, mul_inv_cancel₀ p, one_mul]
    refine Finset.sum_congr rfl fun m _ => ?_
    change (sl S.n (place e) m * Jd j + S.n (place e) * Jdd j m + sl S.f (place e) m * Ja j + S.f (place e) * Jda j m) * dv j m = _; ring
  have e6 : ∑ m : Fin 3, (sl S.n (place e) m * S.f (place e) + S.n (place e) * sl S.f (place e) m) * ∑ i : Fin 3, ∑ l : Fin 3, (G.s e i l * D i.succ (fun z => G.s z m l) e - G.s e i l * D m.succ (fun z => G.s z i l) e + G.s e m i * D l.succ (fun z => G.s z l i) e) = kpi c * q8 c S (place e) j := by
    unfold q8; rw [← mul_assoc, mul_inv_cancel₀ p, one_mul]; rfl
  rw [e1, e2, e3, e4, e5, e6]; field_simp

lemma ip3 (v y : Space) : ⟪v, y⟫ = ∑ i, v i * y i := by rw [PiLp.inner_apply]; exact Finset.sum_congr rfl fun i _ => by simp [mul_comm]
lemma nsq3 (v : Space) : ‖v‖ ^ 2 = ∑ i, v i * v i := by rw [EuclideanSpace.norm_sq_eq]; exact Finset.sum_congr rfl fun i _ => by rw [Real.norm_eq_abs, sq_abs, sq]
lemma sone_read : ∑ i, ∑ l, G.s e i l * dir (S.P (place e)) i * dir (S.P (place e)) l = sa S (place e) (jt G e) := Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => mul_assoc _ _ _
lemma pull_read : pull S G e = pz S (place e) (jt G e) := by
  unfold pull pz; simp only [sone_read, ip3]; change _ / _ + load S (place e) * (sa S (place e) (jt G e) / 2 - 4 * Jd (jt G e) / S.f (place e)) = (S.f (place e) ^ 4)⁻¹ * (∑ i, dir (S.P (place e)) i * G.p e i) + _ - _
  ring
lemma veer_read (i : Fin 3) : veer S G e i = py S (place e) (jt G e) i := by
  unfold veer py; simp only [PiLp.smul_apply, PiLp.sub_apply, smul_eq_mul, ip3]
  change _ = (S.f (place e) ^ 4)⁻¹ * (G.p e i - dir (S.P (place e)) i * ∑ l, dir (S.P (place e)) l * G.p e l); ring
lemma strain_read : strain c S G e = q10 c S (place e) (jt G e) := by
  unfold strain; simp only [sone_read, pull_read, nsq3, veer_read]
  have s2 : ∑ i : Fin 3, ∑ l : Fin 3, G.s e i l ^ 2 = ∑ i, ∑ l, Js (jt G e) i l * Js (jt G e) i l := Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => sq _
  have s3 : ∑ i : Fin 3, ∑ l : Fin 3, G.s e i l * dir (S.P (place e)) i * py S (place e) (jt G e) l = ∑ i, ∑ l, dir (S.P (place e)) i * (Js (jt G e) i l * py S (place e) (jt G e) l) := Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => by change Js (jt G e) i l * _ * _ = _; ring
  rw [s2, s3]; unfold q10; change S.f (place e) ^ 5 * (Ja (jt G e) * (5 * c.W (load S (place e)) * (Jd (jt G e) / S.f (place e)) + c.slope (load S (place e)) * pz S (place e) (jt G e)) + _) = _
  generalize ∑ i, ∑ l, Js (jt G e) i l * Js (jt G e) i l = u1
  generalize ∑ i, ∑ l, dir (S.P (place e)) i * (Js (jt G e) i l * py S (place e) (jt G e) l) = u2
  generalize ∑ i, py S (place e) (jt G e) i * py S (place e) (jt G e) i = u3
  change S.f (place e) ^ 5 * (_ + S.n (place e) * (10 * c.W (load S (place e)) * (Jd (jt G e) / S.f (place e)) ^ 2 - _ + _ + c.slope (load S (place e)) * (_ + _ + _ + Jd (jt G e) / S.f (place e) * _ + load S (place e) * (2 * (Jd (jt G e) / S.f (place e)) * _ - _ + _ - 6 * (Jd (jt G e) / S.f (place e)) ^ 2)))) = _
  simp only [div_eq_mul_inv, mul_inv]; ring

/-- off Z the clock's rate and the push's potential have second slopes -/
lemma two_diff (hS : Home c K S Z) {x : Space} (hz : x ∉ Z) : DifferentiableAt ℝ (fderiv ℝ fun x => S.n x / S.f x) x ∧ DifferentiableAt ℝ (fderiv ℝ S.Y) x := by
  have h : ∀ {F : Space → ℝ}, ContDiffAt ℝ ∞ F x → DifferentiableAt ℝ (fderiv ℝ F) x := fun h => (h.fderiv_right (m := 1) (by simp)).differentiableAt (by simp)
  have e : place (emb x) = x := place_emb x
  have at' : ∀ {F : Space → ℝ}, Soft Z univ (fun e => F (place e)) → ContDiffAt ℝ ∞ F x := fun h => of_place e (h.1 (emb x) trivial (by rwa [e]))
  exact ⟨h ((at' hS.n).div (at' hS.f) (hS.f0 x).ne'), h (at' hS.Y)⟩

section
variable (hS : Home c K S Z) (oJ : IsOpen J) (hG : Fair Z J G) (he : e 0 ∈ J) (hz : place e ∉ Z)
include hS oJ hG he hz
lemma sm_all : ContDiffAt ℝ ∞ G.a e ∧ ContDiffAt ℝ ∞ G.d e ∧ (∀ i j, ContDiffAt ℝ ∞ (fun z => G.s z i j) e) ∧ (∀ i, ContDiffAt ℝ ∞ (fun z => G.b z i) e) ∧ (∀ i, ContDiffAt ℝ ∞ (fun z => G.l z i) e) ∧ ContDiffAt ℝ ∞ G.u e ∧ ContDiffAt ℝ ∞ G.p e ∧ ∀ j, ContDiffAt ℝ ∞ (G.x j) e :=
  ⟨hG.a.1 e he hz, hG.d.1 e he hz, fun i j => (hG.s.ij oJ i j).1 e he hz, fun i => (hG.b.i oJ i).1 e he hz, fun i => (hG.l.i oJ i).1 e he hz, hG.u.1 e he hz, hG.p.1 e he hz, fun j => (hG.x j).1 e he hz⟩
lemma beat_read (i : Fin 3) : grad (beat S G) e i = dbt S (place e) (jt G e) i := by
  have n := hS.n0 (place e); have f := hS.f0 (place e)
  obtain ⟨a, d, _⟩ := sm_all hS oJ hG he hz
  have hn := HasD.of (c := i.succ) ((hS.n.1 e trivial hz)); have hf := HasD.of (c := i.succ) ((hS.f.1 e trivial hz))
  have ha := HasD.of (c := i.succ) a; have hd := HasD.of (c := i.succ) d
  have dn : D i.succ (fun z => S.n (place z)) e = sl S.n (place e) i := D_place (hS.n.at_rest _).1.diff i
  have df : D i.succ (fun z => S.f (place z)) e = sl S.f (place e) i := D_place (hS.f.at_rest _).1.diff i
  have fi := hinv hf f.ne'
  have h := (LCC10.hmul ha fi).sub (LCC10.hmul (LCC10.hmul hn hd) (LCC10.hmul fi fi))
  change D i.succ (beat S G) e = _
  have b : beat S G = fun z => G.a z * (S.f (place z))⁻¹ - S.n (place z) * G.d z * ((S.f (place z))⁻¹ * (S.f (place z))⁻¹) := by funext z; unfold beat; ring
  rw [b, h.v, dn, df]; unfold dbt
  change _ = (S.f (place e))⁻¹ * D i.succ G.a e - _ / _ * G.a e - _ / _ * D i.succ G.d e - _ * G.d e
  field_simp; ring
/-- what is read tells the ripple's action -/
theorem read : moving c K S G e - holding c K S G e = QQ c K S (place e) (jt G e) - 2 / 3 * (S.n (place e) * S.f (place e) ^ 5) * swell S G e ^ 2 / kpi c := by
  have hn : ∀ i : Fin 3, D i.succ (fun z => S.n (place z)) e = sl S.n (place e) i := D_place (hS.n.at_rest _).1.diff
  have hf : ∀ i : Fin 3, D i.succ (fun z => S.f (place z)) e = sl S.f (place e) i := D_place (hS.f.at_rest _).1.diff
  have B := bent_read (c := c) (G := G) hn hf _ rfl
  have t1 : ∑ i, ∑ l, twist G e i l ^ 2 = ∑ i, ∑ l, jtw (jt G e) i l * jtw (jt G e) i l := Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => sq _
  have t2 : ∀ j, ‖gait G j e‖ ^ 2 = ∑ i, jga (jt G e) j i * jga (jt G e) j i := fun j => by rw [nsq3]; rfl
  have t3 : ⟪G.p e, grad G.u e⟫ = q9 (jt G e) := ip3 _ _
  have t4 : ∀ j, ⟪G.x j e, grad (beat S G) e⟫ = ∑ i, Jx (jt G e) j i * dbt S (place e) (jt G e) i := fun j => by rw [ip3]; exact Finset.sum_congr rfl fun i _ => by rw [beat_read hS oJ hG he hz]; rfl
  have t5 : ∀ j, ⟪G.x j e, grad G.u e⟫ = ∑ i, Jx (jt G e) j i * Jdu (jt G e) i := fun j => ip3 _ _
  have t6 : beat S G e = bt S (place e) (jt G e) := by unfold beat bt; change G.a e / _ - _ = _ * G.a e - _ * G.d e; ring
  unfold moving holding; simp only [t1, t2, t3, t4, t5, t6, strain_read]
  change (_ / kpi c + _) - (-bent S G e / kpi c - _ + _ + _) = _
  rw [neg_div, B]
  unfold QQ q1 q2 q11
  have m : ∑ j, ((K j).M (place e) * (twice (fun x => S.n x / S.f x) (place e) (G.x j e) / 2 + ∑ i, Jx (jt G e) j i * dbt S (place e) (jt G e) i - G.d e / S.f (place e) * bt S (place e) (jt G e)) + (K j).m (place e) * (K j).f * (twice S.Y (place e) (G.x j e) / 2 + ∑ i, Jx (jt G e) j i * Jdu (jt G e) i))
      = ∑ j, ((K j).M (place e) * (twice (fun x => S.n x / S.f x) (place e) (Jx (jt G e) j) / 2 + (∑ i, Jx (jt G e) j i * dbt S (place e) (jt G e) i) - (S.f (place e))⁻¹ * (Jd (jt G e) * bt S (place e) (jt G e))) + (K j).m (place e) * (K j).f * (twice S.Y (place e) (Jx (jt G e) j) / 2 + ∑ i, Jx (jt G e) j i * Jdu (jt G e) i)) :=
    Finset.sum_congr rfl fun j _ => by change _ * (_ + _ - Jd (jt G e) / S.f (place e) * _) + _ = _; rw [div_eq_inv_mul (Jd (jt G e)), mul_assoc (S.f (place e))⁻¹]; rfl
  rw [m]; ring
/-- the action is quadratic there -/
lemma quad_at : Quad fun j : Jt k => QQ c K S (place e) j := by
  have t := two_diff hS hz
  exact QQ_quad c K S t.1 t.2
end
end LCC14
