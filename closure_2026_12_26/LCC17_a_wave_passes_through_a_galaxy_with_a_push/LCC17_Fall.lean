import LCC17_Allow
/-! HOW FAST the arrows fall far away, and what turns. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
open LCC4 (HasD D_near D_comm)
open LCC9 (grad spread dir)
open LCC10 (hmul Shape)
lemma env0 : Env cc gk gs Z0 := by obtain ⟨la, _, W⟩ := ball_weak; exact (weak0 W).env
lemma fr (n : ℕ) : Fad Z0 univ (jt (rip n)) := (fd_far home0 isOpen_univ (rip_fair n) (rip_far n)).j
lemma twD (n : ℕ) (i l : Fin 3) : De Z0 univ 2 fun e => twist (rip n) e i l := env0.tw_De (fr n) i l
lemma HhD : De Z0 univ 0 Hh := (((env0.df.pow 7).mul env0.dni).cmul (1 / 2 / kpi cc)).congr fun e _ _ => by
  unfold Hh; have := (env0.n0 (place e)).ne'; have := (kpi_pos cc).ne'; field_simp
lemma low_N : Low Nv 0 (2 + 1) := by
  have a : ∀ u, 0 < u → |e1 u| ≤ 1 * Er √u ^ 0 := fun u hu => by
    have p := psi_pos u; have q := psi_le u; have r := phi_le u; have t := phi_ge hu.le; have g : ga = 1 / 20000000 := rfl
    rw [pow_zero, mul_one, abs_le]; unfold e1; constructor <;> nlinarith
  exact (((low_t 0).smul zero_le_one a).sub (((low_v 4 0).mono (by decide : 3 ≤ pw 4)).csmul (1 / 4))).congr fun _ _ => rfl
lemma nvD (l : Fin 3) : De Z0 univ 1 (Wv Nv (zA l) 0) := .of (fun e _ h => (Wv_cd 0 tame_N (p_zA l) h).continuousAt) fun t t' _ => by
  obtain ⟨B, B0, b⟩ := low_pol low_N (p_zA l) (max |t| |t'|)
  exact ⟨B, B0, fun e he hz => by rw [← E_pw]; exact b e (st_T he) (off_0 hz)⟩
lemma euD : De Z0 univ 0 fun e => eu (far2 e) := (env0.dn.mul env0.df).congr fun _ _ _ => rfl
lemma EmD (m : Fin 3) : De Z0 univ 2 (Em m) := by
  have ph : De Z0 univ 0 fun e => phi (far2 e) := ((env0.dn.sub (.const 1)).cmul 2).congr fun e _ _ => by rw [g_n]; unfold nn; ring
  exact ((ph.mul (env0.dsn m)).cmul (-1)).congr fun e _ _ => by rw [g_ns]; unfold Em e1; ring
/-- matter ends -/
lemma ends : ∃ R : ℝ, ∀ g x, R ≤ ‖x‖ → (gk g).M x = 0 ∧ (gk g).m x = 0 := env0.home.ends
section
variable {R : ℝ} (hR : ∀ g x, R ≤ ‖x‖ → (gk g).M x = 0 ∧ (gk g).m x = 0)
include hR
lemma bxM (g : Fin 2) (x : Space) (F : ℝ) : (gk g).M x * (bx R x * F) = (gk g).M x * F ∧ (gk g).m x * (bx R x * F) = (gk g).m x * F := by
  unfold bx; split_ifs with q
  · simp
  · rw [(hR g x (not_lt.1 q)).1, (hR g x (not_lt.1 q)).2]; simp
lemma MD {F : Event → ℝ} (g : Fin 2) (h : De Z0 univ 0 fun e => bx R (place e) * F e) : De Z0 univ 4 fun e => (gk g).M (place e) * F e := ((env0.dM g 4).mul h).congr fun e _ _ => (bxM hR g _ _).1.symm
lemma mD {F : Event → ℝ} (g : Fin 2) (h : De Z0 univ 0 fun e => bx R (place e) * F e) : De Z0 univ 4 fun e => (gk g).m (place e) * F e := ((env0.dm g 4).mul h).congr fun e _ _ => (bxM hR g _ _).2.symm
omit hR in
lemma bx2 (x : Space) (F G : ℝ) : bx R x * (F * G) = (bx R x * F) * (bx R x * G) := by unfold bx; split_ifs <;> ring
omit hR in
lemma gaD (n : ℕ) (g : Fin 2) (i : Fin 3) : De Z0 univ 0 fun e => bx R (place e) * gait (rip n) g e i :=
  (((fr n).v R 0 g i).add (((bx_De (Z := Z0) (J := univ) R 0).mul ((fr n).b i)).mono (m' := 0) (by norm_num))).congr fun e _ _ => by unfold LCC14.gait; exact mul_add _ _ _
lemma QD {F : Event → ℝ} (n : ℕ) (g : Fin 2) (i : Fin 3) (h : De Z0 univ 0 fun e => bx R (place e) * F e) : De Z0 univ 4 fun e => (Qg g e * gait (rip n) g e i) * F e := by
  have q : De Z0 univ 0 fun e => bx R (place e) * ((gs.f (place e) ^ 5 / gs.n (place e)) * (gait (rip n) g e i * F e)) :=
    (((env0.df.pow 5).mul env0.dni).mul ((gaD n g i).mul h)).congr fun e _ _ => by
      have := bx2 (R := R) (place e) (gait (rip n) g e i) (F e); rw [div_eq_mul_inv]; linear_combination (gs.f (place e) ^ 5 * (gs.n (place e))⁻¹) * this
  exact (MD hR g q).congr fun e _ _ => by unfold Qg; ring
end
section
variable {X : Rip 2} (hX : Change Z0 univ X)
include hX
lemma fx : Fad Z0 univ (jt X) := (hX.fd home0 isOpen_univ).j
/-- the arrow in time falls as 1/r^4 -/
theorem V0_De : De Z0 univ 4 (V0 X) := by
  obtain ⟨R, hR⟩ := ends
  exact (De.sum (m := 4) _ fun i => De.sum _ fun l => (HhD.mul (twD 0 i l)).mul (hX.sh home0 isOpen_univ i l)).add (De.sum _ fun g => De.sum _ fun i => QD hR 0 g i ((fx hX).x R 0 g i))
/-- so does its slope in time -/
noncomputable def W0 (X : Rip 2) (e : Event) : ℝ := (∑ i, ∑ l, ((Hh e * twist (rip 0) e i l) * D 0 (fun z => X.s z i l) e + (Hh e * twist (rip 1) e i l) * X.s e i l)) + ∑ g, ∑ i, ((Qg g e * gait (rip 0) g e i) * D 0 (fun z => X.x g z i) e + (Qg g e * gait (rip 1) g e i) * X.x g e i)
theorem W0_De : De Z0 univ 4 (W0 X) := by
  obtain ⟨R, hR⟩ := ends
  exact (De.sum (m := 4) _ fun i => De.sum _ fun l => ((HhD.mul (twD 0 i l)).mul ((fx hX).st i l)).add ((HhD.mul (twD 1 i l)).mul (hX.sh home0 isOpen_univ i l))).add
    (De.sum _ fun g => De.sum _ fun i => (QD hR 0 g i ((fx hX).v R 0 g i)).add (QD hR 1 g i ((fx hX).x R 0 g i)))
/-- the arrows in space fall as 1/r^3 -/
theorem Vg_De (i : Fin 3) : De Z0 univ 3 (Vg X i) := by
  have S := fun i l => hX.sh home0 isOpen_univ i l
  have s := (fr 0).s; have ds := (fr 0).ds; have b := (fx hX).b
  have a := (De.sum (m := 3) Finset.univ fun l => (HhD.mul (twD 0 i l)).mul (b l)).cmul (-2)
  have t1 : De Z0 univ 3 fun e => ∑ m, ∑ l, (eu (far2 e) * (-(1 / 2) * D i.succ (fun z => (rip 0).s z m l) e + D m.succ (fun z => (rip 0).s z i l) e)) * X.s e m l :=
    .sum _ fun m => .sum _ fun l => ((euD.mul (((ds i m l).cmul (-(1 / 2))).add (ds m i l))).mul (S m l)).mono (by norm_num)
  have t2 : De Z0 univ 3 fun e => ∑ m, ∑ l, Em m e * ((rip 0).s e i l * X.s e m l) := .sum _ fun m => .sum _ fun l => ((EmD m).mul ((s i l).mul (S m l))).mono (by norm_num)
  have t3 : De Z0 univ 3 fun e => ∑ m, ∑ l, Em i e * ((rip 0).s e m l * X.s e m l) := .sum _ fun m => .sum _ fun l => ((EmD i).mul ((s m l).mul (S m l))).mono (by norm_num)
  have t4 : De Z0 univ 3 fun e => ∑ l, 2 * (Wv Nv (zA l) 0 e * X.s e i l) := .sum _ fun l => ((nvD l).mul (S i l)).cmul 2
  exact a.add ((((t1.add t2).sub t3).add t4).cmul (kpi cc)⁻¹)
/-- the clock's beat, its slopes -/
lemma dbD (i : Fin 3) : De Z0 univ 0 fun e => dbt gs (place e) (jt X e) i := by
  have E := env0; have h := fx hX; have fi := E.dfi (J := univ)
  have f2 := fi.pow 2; have f3 := fi.pow 3
  have a1 := (fi.mul (h.da i)).mono (m' := 0) (by norm_num)
  have a2 := (((E.dsf i).mul f2).mul h.a).mono (m' := 0) (by norm_num)
  have a3 := ((E.dn.mul f2).mul (h.dd i)).mono (m' := 0) (by norm_num)
  have a4 := ((((E.dsn i).mul f2).mono (m' := 0) (by norm_num)).sub ((((E.dn.cmul 2).mul (E.dsf i)).mul f3).mono (m' := 0) (by norm_num))).mul h.d
  exact (((a1.sub a2).sub a3).sub (a4.mono (m' := 0) (by norm_num))).congr fun e _ _ => by unfold dbt; simp only [div_eq_mul_inv, inv_pow]
/-- what turns falls as 1/r^4 -/
theorem T4_De : De Z0 univ 4 (T4 X) := by
  obtain ⟨R, hR⟩ := ends
  have E := env0; have h := fx hX; have r := fr 0
  have t1 : De Z0 univ 4 fun e => ∑ i, ∑ l, (8 / kpi cc * LCC14.sl gs.n (place e) i * (Js (jt (rip 0) e) i l * Jdd (jt X e) l) + 8 / kpi cc * LCC14.sl gs.f (place e) l * (Js (jt (rip 0) e) i l * Jda (jt X e) i)) :=
    .sum _ fun i => .sum _ fun l => ((((E.dsn i).cmul (8 / kpi cc)).mul ((r.s i l).mul (h.dd l))).mono (m' := 4) (by norm_num)).add ((((E.dsf l).cmul (8 / kpi cc)).mul ((r.s i l).mul (h.da i))).mono (m' := 4) (by norm_num))
  have t2 : De Z0 univ 4 fun e => ∑ i, Jp (jt (rip 0) e) i * Jdu (jt X e) i := .sum _ fun i => (r.p i).mul (h.du i)
  have bs : ∀ {F : Event → Fin 3 → ℝ} (g : Fin 2), (∀ i, De Z0 univ 0 fun e => F e i) → De Z0 univ 0 fun e => bx R (place e) * ∑ i, Jx (jt (rip 0) e) g i * F e i := fun g hF =>
    (De.sum (m := 0) Finset.univ fun i => (r.x R 0 g i).mul (hF i)).congr fun e _ _ => by rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by ring
  have t3 : De Z0 univ 4 fun e => ∑ g, ((gk g).M (place e) * (∑ i, Jx (jt (rip 0) e) g i * dbt gs (place e) (jt X e) i) + (gk g).m (place e) * (gk g).f * ∑ i, Jx (jt (rip 0) e) g i * Jdu (jt X e) i) :=
    .sum _ fun g => (MD hR g (bs g (dbD hX))).add (((mD hR g (bs g fun i => (h.du i).mono (by norm_num))).cmul (gk g).f).congr fun e _ _ => by ring)
  exact (t1.neg.add t2).sub t3
end
end LCC17
