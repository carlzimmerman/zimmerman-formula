import LCC17_Val
/-! The shape's part of the action, moved by parts: what is left multiplies the shape of the change and is nothing but a change of names. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
open LCC4 (HasD D_near D_comm)
open LCC9 (grad spread dir)
open LCC10 (hmul Shape)
/-! ### sums over nine -/
section
variable (S : Fin 3 → Fin 3 → ℝ) (hS : ∀ i j, S i j = S j i) (e : Event)
/-- the change's shape against the two shears -/
noncomputable def qa1 : ℝ := ∑ m, ∑ l, Q1 m l e * S m l
noncomputable def za1 : ℝ := ∑ m, ∑ l, place e m * zA l e * S m l
include hS
lemma c_Q2 : ∑ m, ∑ l, Q2 m l e * S m l = 2 * za1 S e := by
  have a := hS 1 0; have b := hS 2 0; have c := hS 2 1
  unfold za1; simp only [Fin.sum_univ_three, Q2, zA, ax0, ax1, ax2, a, b, c]; ring
lemma c_dz : ∑ i, ∑ l, dzA l i e * S i l = qa1 S e / 2 := by
  have a := hS 1 0; have b := hS 2 0; have c := hS 2 1
  unfold qa1; simp only [Fin.sum_univ_three, Q1, dzA, ax0, ax1, ax2, cx0, cx1, cx2, a, b, c]; simp [Jx', axle]
lemma c_ss (p q : ℝ) : ∑ m, ∑ l, (p * Q1 m l e + q * Q2 m l e) * S m l = p * qa1 S e + 2 * q * za1 S e := by
  have := c_Q2 S hS e
  simp only [add_mul, Finset.sum_add_distrib, mul_assoc, ← Finset.mul_sum]; rw [this]; unfold qa1; ring
lemma c_xx (p q : ℝ) : ∑ i, ∑ l, place e i * place e l * ∑ m, ((p * Q1 i m e + q * Q2 i m e) * S m l + S i m * (p * Q1 m l e + q * Q2 m l e)) = 2 * (p + far2 e * q) * za1 S e := by
  have a := hS 1 0; have b := hS 2 0; have c := hS 2 1
  unfold za1; rw [far_e]; simp only [Fin.sum_univ_three, Q1, Q2, zA, ax0, ax1, ax2, cx0, cx1, cx2, a, b, c]; ring
lemma c_xs (p q : ℝ) : ∑ i, ∑ m, ∑ l, place e i * place e m * ((p * Q1 i l e + q * Q2 i l e) * S m l) = (p + far2 e * q) * za1 S e := by
  have a := hS 1 0; have b := hS 2 0; have c := hS 2 1
  unfold za1; rw [far_e]; simp only [Fin.sum_univ_three, Q1, Q2, zA, ax0, ax1, ax2, cx0, cx1, cx2, a, b, c]; ring
end
/-- the same sum, its names changed -/
lemma ren (E : ℝ) (Em : Fin 3 → ℝ) (s S : Fin 3 → Fin 3 → ℝ) (δ dS : Fin 3 → Fin 3 → Fin 3 → ℝ) :
    E * (∑ i, ∑ m, ∑ l, (-(1 / 2) * δ i m l + δ m i l) * dS i m l) + (∑ i, ∑ m, ∑ l, Em m * (s i l * dS i m l)) - (∑ i, ∑ m, ∑ l, Em i * (s m l * dS i m l)) + (∑ i, ∑ m, ∑ l, Em i * (δ m i l * S m l)) - ∑ i, ∑ m, ∑ l, Em i * (δ i m l * S m l)
    = E * (∑ m, ∑ i, ∑ l, (-(1 / 2) * (δ m i l * dS m i l) + 1 / 2 * (δ m i l * dS i m l + dS m i l * δ i m l))) + ∑ m, Em m * ∑ i, ∑ l, (s i l * dS i m l + S i l * δ i m l - s i l * dS m i l - S i l * δ m i l) := by
  simp only [Fin.sum_univ_three]; ring
/-! ### the galaxy at one event -/
section
variable (e : Event)
lemma g_n : gs.n (place e) = nn (far2 e) := rfl
lemma g_f : gs.f (place e) = ff (far2 e) := rfl
lemma g_ns (i : Fin 3) : LCC14.sl gs.n (place e) i = psi (far2 e) * place e i := by
  have h := rnd_D (F := nn) (F1 := fun u => psi u / 2) (e := e) (nn_d _) i
  have k := D_place (F := gs.n) (e := e) ((home0.n.at_rest (place e)).1.diff) i
  unfold LCC14.sl; rw [← k, show (fun z => gs.n (place z)) = fun z => nn (far2 z) from rfl, h.v]; ring
lemma g_fs (i : Fin 3) : LCC14.sl gs.f (place e) i = -(psi (far2 e) * place e i) := by
  have h := rnd_D (F := ff) (F1 := fun u => -(psi u / 2)) (e := e) (ff_d _) i
  have k := D_place (F := gs.f) (e := e) ((home0.f.at_rest (place e)).1.diff) i
  unfold LCC14.sl; rw [← k, show (fun z => gs.f (place z)) = fun z => ff (far2 z) from rfl, h.v]; ring
lemma g_nf : nn (far2 e) + ff (far2 e) = 2 := by unfold nn ff; ring
/-- the slope of n f -/
noncomputable def Em (i : Fin 3) (e : Event) : ℝ := 2 * e1 (far2 e) * place e i
lemma Em_e (i : Fin 3) : LCC14.sl gs.n (place e) i * gs.f (place e) + gs.n (place e) * LCC14.sl gs.f (place e) i = Em i e := by
  rw [g_ns, g_fs, g_n, g_f]; unfold Em e1 nn ff; ring
lemma eu_x (i : Fin 3) : HasD i.succ (fun z => eu (far2 z)) (Em i e) e := rnd_D (eu_d _) i
end
section
variable {e : Event} (h : place e ∉ Z0)
include h
lemma Em_x (i m : Fin 3) : HasD i.succ (Em m) (2 * e1 (far2 e) * (if m = i then 1 else 0) + 4 * e2' (far2 e) * (place e i * place e m)) e := by
  have q := off_U.1 h
  have a := (hmul (rnd_D (F1 := e2') (e1_d (offr q.2 (le_of_lt q.1))) i) (sp_x i m e)).cmul 2
  refine ⟨a.d.congr_of_eventuallyEq (.of_forall fun z => by unfold Em; ring), (D_near (.of_forall fun z => by unfold Em; ring) _).trans (a.v.trans ?_)⟩; ring
lemma Nf_x (i l : Fin 3) : HasD i.succ (Wv Nv (zA l) 0) (lo 0 e (Nv (far2 e)) * dzA l i e + 2 * lo 0 e (Nd (far2 e)) * (place e i * zA l e)) e := by
  have a := Wv_D 0 (Nv_d (off_U.1 h)) (p_zA l) (off_0 h) i.succ
  refine ⟨a.d, a.v.trans ?_⟩; simp only [Fin.cases_succ]; rw [(zA_x l i e).v]; unfold lo; ring
end
/-! ### by parts -/
/-- what the shape hands on -/
noncomputable def Ug (X : Rip 2) (i : Fin 3) (e : Event) : ℝ :=
  (∑ m, ∑ l, (eu (far2 e) * (-(1 / 2) * D i.succ (fun z => (rip 0).s z m l) e + D m.succ (fun z => (rip 0).s z i l) e)) * X.s e m l) + (∑ m, ∑ l, Em m e * ((rip 0).s e i l * X.s e m l))
    - (∑ m, ∑ l, Em i e * ((rip 0).s e m l * X.s e m l)) + ∑ l, 2 * (Wv Nv (zA l) 0 e * X.s e i l)
section
variable {e : Event} (h : place e ∉ Z0) {X : Rip 2} (hX : ∀ i l, ContDiffAt ℝ ∞ (fun z => X.s z i l) e) (sy : ∀ i l, X.s e i l = X.s e l i) (ac : ∀ l, ∑ i : Fin 3, D i.succ (fun z => X.s z i l) e = 0)
include h
lemma s_cd (i l : Fin 3) : ContDiffAt ℝ ∞ (fun z => (rip 0).s z i l) e := (sm_all home0 isOpen_univ (rip_fair 0) trivial h).2.2.1 i l
/-- the shape's slopes do not add up, nor do their slopes -/
lemma dd0 (m l : Fin 3) : ∑ i : Fin 3, D i.succ (D m.succ fun z => (rip 0).s z i l) e = 0 := by
  have c : ∀ i : Fin 3, D i.succ (D m.succ fun z => (rip 0).s z i l) e = D m.succ (D i.succ fun z => (rip 0).s z i l) e := fun i => D_comm ((s_cd h i l).of_le (by simp)) _ _
  rw [Finset.sum_congr rfl fun i _ => c i]
  have s := HasD.sum Finset.univ fun i : Fin 3 => HasD.of (c := m.succ) (LCC10.D_cd' (n := ∞) (s_cd h i l) i.succ (by simp))
  rw [← s.v, show (fun z => ∑ i : Fin 3, D i.succ (fun z => (rip 0).s z i l) z) = fun _ => (0 : ℝ) from funext fun z => rip_across 0 z l]; exact (HasD.const 0).v
include hX
lemma Ug_h (i : Fin 3) : HasD i.succ (Ug X i) (
    (∑ m, ∑ l, (eu (far2 e) * (-(1 / 2) * D i.succ (fun z => (rip 0).s z m l) e + D m.succ (fun z => (rip 0).s z i l) e) * D i.succ (fun z => X.s z m l) e
      + (eu (far2 e) * (-(1 / 2) * D i.succ (D i.succ fun z => (rip 0).s z m l) e + D i.succ (D m.succ fun z => (rip 0).s z i l) e) + Em i e * (-(1 / 2) * D i.succ (fun z => (rip 0).s z m l) e + D m.succ (fun z => (rip 0).s z i l) e)) * X.s e m l))
    + (∑ m, ∑ l, (Em m e * ((rip 0).s e i l * D i.succ (fun z => X.s z m l) e + D i.succ (fun z => (rip 0).s z i l) e * X.s e m l) + D i.succ (Em m) e * ((rip 0).s e i l * X.s e m l)))
    - (∑ m, ∑ l, (Em i e * ((rip 0).s e m l * D i.succ (fun z => X.s z m l) e + D i.succ (fun z => (rip 0).s z m l) e * X.s e m l) + D i.succ (Em i) e * ((rip 0).s e m l * X.s e m l)))
    + ∑ l, 2 * (Wv Nv (zA l) 0 e * D i.succ (fun z => X.s z i l) e + D i.succ (Wv Nv (zA l) 0) e * X.s e i l)) e := by
  have O : ∀ {F : Event → ℝ}, ContDiffAt ℝ ∞ F e → HasD i.succ F (D i.succ F e) e := fun h => HasD.of h
  have o1 : ∀ (c : Fin 4) (m l : Fin 3), ContDiffAt ℝ ∞ (D c fun z => (rip 0).s z m l) e := fun c m l => LCC10.D_cd' (s_cd h m l) c (by simp)
  have t1 := HasD.sum Finset.univ fun m : Fin 3 => HasD.sum Finset.univ fun l : Fin 3 => hmul (hmul (eu_x e i) (((O (o1 i.succ m l)).cmul (-(1 / 2))).add (O (o1 m.succ i l)))) (O (hX m l))
  have em : ∀ m, HasD i.succ (Em m) (D i.succ (Em m) e) e := fun m => ⟨(Em_x h i m).d, rfl⟩
  have t2 := HasD.sum Finset.univ fun m : Fin 3 => HasD.sum Finset.univ fun l : Fin 3 => hmul (em m) (hmul (O (s_cd h i l)) (O (hX m l)))
  have t3 := HasD.sum Finset.univ fun m : Fin 3 => HasD.sum Finset.univ fun l : Fin 3 => hmul (em i) (hmul (O (s_cd h m l)) (O (hX m l)))
  have t4 := HasD.sum Finset.univ fun l : Fin 3 => (hmul (⟨(Nf_x h i l).d, rfl⟩ : HasD i.succ (Wv Nv (zA l) 0) (D i.succ (Wv Nv (zA l) 0) e) e) (O (hX i l))).cmul 2
  exact ((t1.add t2).sub t3).add t4
end
end LCC17
