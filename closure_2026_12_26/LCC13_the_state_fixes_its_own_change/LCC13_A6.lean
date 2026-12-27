import LCC13_A5
import LCC13_B14
/-! The helpers spread alike; how speeds change where momenta change alike. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near)
open LCC9 (Glued cube slab door)
open LCC10 hiding Same Bump

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S S' : Story k} {t : ℝ}

section state
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (M' : Motion w K J A S') (ht : t ∈ J) (s : Same t S S') (T : Told w t S S')
include oJ hA hK M M' ht s T
/-- THE HELPERS SPREAD ALIKE -/
theorem s_sig {lo hi d C : ℝ} (R : Reach w K A t S lo hi d C) (Q : Shallow w K A t S lo hi d) {e : Event} (he : e 0 = t) : S'.sig e = S.sig e := by
  obtain ⟨⟨l0, rate⟩, dep, grows, -, -⟩ := R
  obtain ⟨e1, hl, dl, thin⟩ := Q
  have G0 := w.c.hG; have pi := Real.pi_pos
  have inJ : ∀ {e : Event}, e 0 = t → e 0 ∈ J := fun h => by rwa [h]
  have r0 : ∀ e, e 0 = t → 0 < S.root e := fun e he => root_pos M (inJ he)
  let τ : Event → ℝ := fun e => S'.sig e - S.sig e
  have Tτ : Test A t τ := (tsig M' ht).sub (tsig M ht)
  have r := (troot M ht).fn; have n := (tN M ht).fn; have y := (tY M ht).fn; have q := (tkk M ht).fn; have g := (tgrow M ht).fn; have fnu := (tnu M ht).fn
  have p := fp M ht; have pl := fpull M ht; have H := fH M ht; have fτ := Tτ.fn
  have I := second oJ hA hK M M' ht s T
  have wg := weigh oJ hA hK M ht l0 (fun e he => (rate e he).1) dep e1 dl Tτ
  have low := c1_low oJ hA hK M ht l0 (fun e he => (rate e he).1) grows
  have be0 : 0 ≤ 2 * S.grow (Fin.cons t 0) ^ 2 / 3 - 2 * w.Lam := by have := grows (Fin.cons t 0) rfl; linarith
  set R2 := Sum A t fun e => S.root e * τ e ^ 2 with hR2
  have R0 : 0 ≤ R2 := Sum_nonneg fun e he => mul_nonneg (r0 e he).le (sq_nonneg _)
  set be := 2 * S.grow (Fin.cons t 0) ^ 2 / 3 - 2 * w.Lam with hbe
  have hi0 : 0 ≤ hi := l0.le.trans ((rate (Fin.cons t 0) rfl).1.trans (rate (Fin.cons t 0) rfl).2)
  have i1 : Sum A t (fun e => S.root e * S.N e * ∑ i : Fin 3, ∑ j : Fin 3, S.q e i j * D i.succ (fun z => S'.sig z - S.sig z) e * D j.succ (fun z => S'.sig z - S.sig z) e)
      = Sum A t (fun e => S.root e * (S.N e * bil (S.q e) (fun i => D i.succ τ e) fun i => D i.succ τ e)) := Sum_congr fun e _ => mul_assoc _ _ _
  have i2 : -(2 * be * hi) * R2 ≤ Sum A t (fun e => S.root e * S.N e * (S'.sig e - S.sig e) ^ 2 * (8 * S.kk e - 4 * S.grow e ^ 2 + 4 * w.Lam)) := by
    rw [← Sum_mul]
    refine SFle (by fn) (((r.mul n).mul (fτ.pow 2)).mul (by fn)) fun e he => ?_
    have a := kk_third M (inJ he) oJ
    rw [grow_num oJ hA hK M ht he] at a ⊢
    have n1 := rate e he
    have b : -(2 * be) ≤ 8 * S.kk e - 4 * S.grow (Fin.cons t 0) ^ 2 + 4 * w.Lam := by linarith
    have c : S.N e * -(2 * be) ≤ S.N e * (8 * S.kk e - 4 * S.grow (Fin.cons t 0) ^ 2 + 4 * w.Lam) := mul_le_mul_of_nonneg_left b (l0.le.trans n1.1)
    have c' : hi * -(2 * be) ≤ S.N e * -(2 * be) := by nlinarith [mul_le_mul_of_nonneg_right n1.2 be0]
    have := mul_le_mul_of_nonneg_left (c'.trans c) (mul_nonneg (r0 e he).le (sq_nonneg (τ e)))
    show -(2 * be * hi) * (S.root e * τ e ^ 2) ≤ S.root e * S.N e * τ e ^ 2 * _
    linarith
  have i3 : 0 ≤ ∑ j, Sum A t (fun e => (K j).M (place e) * (4 * S.gam j e - 2 / S.gam j e - 1 / S.gam j e ^ 3) * S.N (spot (S.F.v j) e) * (S'.sig (spot (S.F.v j) e) - S.sig (spot (S.F.v j) e)) ^ 2) :=
    Finset.sum_nonneg fun j _ => Sum_nonneg fun e he => by
      have g1 := gam_one M (inJ he) j
      have a : 2 / S.gam j e ≤ 2 := by rw [div_le_iff₀ (by linarith)]; linarith
      have b : 1 / S.gam j e ^ 3 ≤ 1 := by rw [div_le_one (by positivity)]; exact one_le_pow₀ g1
      exact mul_nonneg (mul_nonneg (mul_nonneg (hK.pos j _).1 (by linarith)) (l0.le.trans (rate (spot (S.F.v j) e) he).1)) (sq_nonneg _)
  have i4 : Sum A t (fun e => S.root e * S.F.nu e * S.Y e * (S'.sig e - S.sig e) ^ 2) ≤ calm K A t S * d * R2 := by
    rw [← Sum_mul]
    refine SFle (((r.mul fnu).mul y).mul (fτ.pow 2)) (by fn) fun e he => ?_
    rw [nu_num oJ hA hK M ht he]
    have := mul_le_mul_of_nonneg_left (abs_le.1 (Y_le oJ hA hK M ht dep he)).2 (mul_nonneg (mul_nonneg (r0 e he).le (sq_nonneg (τ e))) (calm_nonneg hA hK M ht))
    show S.root e * calm K A t S * S.Y e * τ e ^ 2 ≤ _
    linarith
  have i5 : Sum A t (fun e => S.root e * S.N e * S.H w e * (S'.sig e - S.sig e) ^ 2) ≤ Sum A t (fun e => S.root e * (S.N e * S.p e * S.pull w e * τ e ^ 2)) := by
    refine SFle (((r.mul n).mul H).mul (fτ.pow 2)) (by fn) fun e he => ?_
    have := mul_le_mul_of_nonneg_left (H_le (S := S) (w := w) (e := e)) (mul_nonneg (mul_nonneg (r0 e he).le (l0.le.trans (rate e he).1)) (sq_nonneg (τ e)))
    show S.root e * S.N e * S.H w e * τ e ^ 2 ≤ _
    linarith
  rw [i1] at I
  change _ + 3 * S.c1 w t * R2 - _ - _ ≤ 0 at I
  have j1 := mul_le_mul_of_nonneg_right low R0
  have j2 := mul_nonneg (mul_nonneg be0 R0) (sub_nonneg.2 hl)
  have j3 := mul_nonneg (by positivity : 0 ≤ 8 * Real.pi * w.c.G) i3
  have j4 := mul_le_mul_of_nonneg_left i4 (by positivity : 0 ≤ 72 * Real.pi * w.c.G)
  have j5 := mul_le_mul_of_nonneg_left i5 (by positivity : 0 ≤ 32 * Real.pi * w.c.G)
  have sum : 8 * Real.pi * w.c.G * (3 * lo * mass K A t S - (17 * calm K A t S * d + 16 * (w.c.a0 * w.thr (charge K A t S) * d) ^ 2 / (Real.pi * w.c.G * lo))) * R2 ≤ 0 := by
    have x : 8 * Real.pi * w.c.G * (16 * (w.c.a0 * w.thr (charge K A t S) * d) ^ 2 / (Real.pi * w.c.G * lo)) = 128 * d ^ 2 * (w.c.a0 * w.thr (charge K A t S)) ^ 2 / lo := by field_simp; ring
    have x' : 8 * Real.pi * w.c.G * (3 * lo * mass K A t S - (17 * calm K A t S * d + 16 * (w.c.a0 * w.thr (charge K A t S) * d) ^ 2 / (Real.pi * w.c.G * lo))) * R2
        = (24 * Real.pi * w.c.G * lo * mass K A t S - 136 * Real.pi * w.c.G * calm K A t S * d - 128 * d ^ 2 * (w.c.a0 * w.thr (charge K A t S)) ^ 2 / lo) * R2 := by rw [← x]; ring
    rw [x']
    linarith
  have Rz : R2 = 0 := by
    have a : 0 < 8 * Real.pi * w.c.G * (3 * lo * mass K A t S - (17 * calm K A t S * d + 16 * (w.c.a0 * w.thr (charge K A t S) * d) ^ 2 / (Real.pi * w.c.G * lo))) := mul_pos (by positivity) (sub_pos.2 thin)
    exact le_antisymm (by by_contra h; push Not at h; linarith [mul_pos a h]) R0
  have zz := Sum_zero (f := fun e => S.root e * τ e ^ 2) hA (Fn.c (A := A) (by fn)) (Fn.g (t := t) (by fn)) (fun e he => mul_nonneg (r0 e he).le (sq_nonneg _)) Rz e he
  exact sub_eq_zero.1 ((pow_eq_zero_iff two_ne_zero).1 ((mul_eq_zero.1 zz).resolve_left (r0 e he).ne'))
end state

/-! ### slopes in time -/
lemma HasD.mul' {c : Fin 4} {F G : Event → ℝ} {a b : ℝ} {e : Event} (h : HasD c F a e) (h' : HasD c G b e) : HasD c (fun z => F z * G z) (a * G e + F e * b) e :=
  ⟨h.d.fun_mul h'.d, by rw [← h.v, ← h'.v]; unfold LCC2.D; rw [fderiv_fun_mul h.d h'.d]; simp only [add_apply, smul_apply, smul_eq_mul]; ring⟩
lemma HasD.of1 {c : Fin 4} {F : Event → ℝ} {e : Event} (h : ContDiffAt ℝ 1 F e) : HasD c F (D c F e) e := ⟨h.differentiableAt (by simp), rfl⟩
/-- a field where a moving bit of matter stands -/
lemma D_spot {v : Event → Space} {F : Event → ℝ} {e : Event} (hv : DifferentiableAt ℝ (spot v) e) (hF : DifferentiableAt ℝ F (spot v e)) (c : Fin 4) :
    HasD c (fun z => F (spot v z)) (∑ b : Fin 4, D c (fun z => spot v z b) e * D b F (spot v e)) e := by
  have h := hF.hasFDerivAt.comp e hv.hasFDerivAt
  refine ⟨h.differentiableAt, ?_⟩
  have a : D c (fun z => F (spot v z)) e = fderiv ℝ F (spot v e) (fderiv ℝ (spot v) e (Pi.single c 1)) := congrArg (fun L => L (Pi.single c 1)) h.fderiv
  have b : ∀ b : Fin 4, D c (fun z => spot v z b) e = fderiv ℝ (spot v) e (Pi.single c 1) b := fun b =>
    congrArg (fun L => L (Pi.single c 1)) (hasFDerivAt_pi'.1 hv.hasFDerivAt b).fderiv
  rw [a]; simp only [b]
  generalize fderiv ℝ (spot v) e (Pi.single c 1) = u
  conv_lhs => rw [show u = ∑ b, u b • (Pi.single b 1 : Event) from (pi_eq_sum_univ' u).trans (Finset.sum_congr rfl fun b _ => by congr 1)]
  rw [map_sum]; exact Finset.sum_congr rfl fun b _ => by rw [map_smul]; rfl

/-- WHO HAS ONE MOMENTUM AND ONE CHANGE OF IT HAS ONE CHANGE OF SPEED. mom w = H u, w^2 = 1 - H(u,u), told at one moment for two bits -/
lemma speed_alg {H H1 : Shape} (R : Real3 H) {m m1 u a a' : Fin 3 → ℝ} {x b b' : ℝ} (x0 : 0 < x)
    (e : ∀ i, m i * x = ∑ l, H i l * u l) (d : ∀ i, m1 i * x + m i * b = ∑ l, (H1 i l * u l + H i l * a l)) (d' : ∀ i, m1 i * x + m i * b' = ∑ l, (H1 i l * u l + H i l * a' l))
    (q : 2 * x * b = -(bil H1 u u + 2 * bil H u a)) (q' : 2 * x * b' = -(bil H1 u u + 2 * bil H u a')) : a' = a := by
  have s := real_symm R
  set δ : Fin 3 → ℝ := fun i => a' i - a i with hδ
  have e1 : ∀ i, m i * (b' - b) = ∑ l, H i l * δ l := fun i => by
    have : ∑ l, H i l * δ l = ∑ l, (H1 i l * u l + H i l * a' l) - ∑ l, (H1 i l * u l + H i l * a l) := by rw [← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun l _ => by simp only [hδ]; ring
    rw [this, ← d, ← d']; ring
  have low : ∀ p r : Fin 3 → ℝ, ∑ i, r i * ∑ l, H i l * p l = bil H p r := fun p r => by rw [bil_low]; exact Finset.sum_congr rfl fun i _ => by simp only [fun l => s i l]
  have f1 : (∑ i, δ i * m i) * (b' - b) = bil H δ δ := by rw [← low, Finset.sum_mul]; exact Finset.sum_congr rfl fun i _ => by rw [← e1]; ring
  have f2 : (∑ i, δ i * m i) * x = bil H u δ := by rw [← low, Finset.sum_mul]; exact Finset.sum_congr rfl fun i _ => by rw [← e]; ring
  have f3 : x * (b' - b) = -bil H u δ := by
    have : bil H u δ = bil H u a' - bil H u a := by simp only [bil, hδ, Fin.sum_univ_three]; ring
    rw [this]; linarith
  have f4 : x ^ 2 * bil H δ δ = -(bil H u δ) ^ 2 := by
    calc x ^ 2 * bil H δ δ = ((∑ i, δ i * m i) * x) * (x * (b' - b)) := by rw [← f1]; ring
      _ = _ := by rw [f2, f3]; ring
  have p0 := bil_nonneg R δ
  have z : bil H δ δ = 0 := by
    refine le_antisymm ?_ p0
    by_contra h; push Not at h
    have := mul_pos (pow_pos x0 2) h
    linarith [sq_nonneg (bil H u δ)]
  have := bil_zero R z
  funext i; have := congrFun this i; simp only [hδ, Pi.zero_apply] at this; linarith
end LCC13
