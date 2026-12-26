import LCC10_Split
import LCC4_Weak
import LCC4_Nudge
/-! Gravity's part with first slopes, for smooth N, V, h that change from place to place. The rest is a sum of slopes (`curl`). -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC10
open LCC1 LCC2 LCC3
open LCC4 (HasD D_comm)

lemma hmul {c : Fin 4} {F F' : Event → ℝ} {v v' : ℝ} {e : Event} (h : HasD c F v e) (h' : HasD c F' v' e) : HasD c (fun z => F z * F' z) (F e * v' + v * F' e) e :=
  ⟨h.d.fun_mul h'.d, by rw [D_mul h.d h'.d, h.v, h'.v]⟩
lemma hof {c : Fin 4} {F : Event → ℝ} {e : Event} (h : DifferentiableAt ℝ F e) : HasD c F (D c F e) e := ⟨h, rfl⟩

/-- slopes of the drift and of the shape -/
noncomputable def vD (V : Event → Space) (e : Event) (c : Fin 4) (i : Fin 3) : ℝ := D c (fun z => V z i) e
noncomputable def sD (h : Event → Shape) (e : Event) (c : Fin 4) (i j : Fin 3) : ℝ := D c (fun z => h z i j) e
/-- slopes along the clock's own direction (times N), and along the slice -/
noncomputable def tl (V : Space) (f : Fin 4 → ℝ) : Fin 4 → ℝ := Fin.cons (f 0 - ∑ i : Fin 3, V i * f i.succ) fun i => f i.succ
@[simp] lemma tl0 (V : Space) (f : Fin 4 → ℝ) : tl V f 0 = f 0 - ∑ i : Fin 3, V i * f i.succ := rfl
@[simp] lemma tls (V : Space) (f : Fin 4 → ℝ) (i : Fin 3) : tl V f i.succ = f i.succ := rfl

section
variable {N : Event → ℝ} {V : Event → Space} {h : Event → Shape} {e : Event} {q : Shape}

lemma slopes_mix (hN : DifferentiableAt ℝ N e) (hV : ∀ i, DifferentiableAt ℝ (fun z => V z i) e) (hh : ∀ i j, DifferentiableAt ℝ (fun z => h z i j) e) :
    slopes (fun z => mix (N z) (V z) (h z)) e = fun c => (sh (V e)).transpose * kb (N e) (h e) (D c N e) (vD V e c) (sD h e c) * sh (V e) := by
  funext c
  have n := hof (c := c) hN
  have v := fun i => hof (c := c) (hV i)
  have s := fun i j => hof (c := c) (hh i j)
  refine tab_ext ?_ (fun j => ?_) (fun i => ?_) fun i j => ?_ <;>
    simp only [slopes, Matrix.mul_apply, Matrix.transpose_apply, Fin.sum_univ_succ (n := 3), sh00, sh0s, shs0, shss, kb00, kb0s, kbs0, kbss, mix00, mix0s, mixs0, mixss]
  · have k := (hmul n n).neg.add (HasD.sum Finset.univ fun i => HasD.sum Finset.univ fun j => hmul (hmul (s i j) (v i)) (v j))
    have : (fun z => -N z ^ 2 + ∑ i, ∑ j, h z i j * V z i * V z j) = fun z => -(N z * N z) + ∑ i, ∑ j, h z i j * V z i * V z j := funext fun z => by ring
    rw [this, k.v]; simp only [vD, sD, Fin.sum_univ_three]; ring
  · have k := HasD.sum Finset.univ fun i => hmul (s i j) (v i)
    rw [k.v]; fin_cases j <;> simp [vD, sD, Fin.sum_univ_three] <;> ring
  · have k := HasD.sum Finset.univ fun j => hmul (s i j) (v j)
    rw [k.v]; fin_cases i <;> simp [vD, sD, Fin.sum_univ_three] <;> ring
  · simp [sD]

lemma sh_sh (V : Space) : sh (-V) * sh V = 1 := by
  refine tab_ext ?_ (fun j => ?_) (fun i => ?_) fun i j => ?_ <;> simp only [Matrix.mul_apply, Fin.sum_univ_succ (n := 3), sh00, sh0s, shs0, shss]
  · simp
  · rw [Matrix.one_apply_ne (Fin.succ_ne_zero j).symm]; simp
  · rw [Matrix.one_apply_ne (Fin.succ_ne_zero i)]; simp
  · rw [Matrix.one_apply]; simp

lemma kb_tl (N : ℝ) (V : Space) (h : Shape) (n : Fin 4 → ℝ) (v : Fin 4 → Fin 3 → ℝ) (s : Fin 4 → Shape) (c : Fin 4) :
    (sh V).transpose * kb N h (n c) (v c) (s c) * sh V = ∑ d, sh V d c • ((sh V).transpose * kb N h (tl V n d) (fun i => tl V (fun c => v c i) d) (fun i j => tl V (fun c => s c i j) d) * sh V) := by
  have e : kb N h (n c) (v c) (s c) = ∑ d, sh V d c • kb N h (tl V n d) (fun i => tl V (fun c => v c i) d) (fun i j => tl V (fun c => s c i j) d) := by
    refine Fin.cases ?_ (fun i => ?_) c <;>
    · rw [Fin.sum_univ_succ, Fin.sum_univ_three]
      refine tab_ext ?_ (fun j => ?_) (fun j => ?_) fun j k => ?_ <;>
        simp only [Matrix.add_apply, Matrix.smul_apply, smul_eq_mul, sh00, sh0s, shs0, shss, kb00, kb0s, kbs0, kbss, tl0, tls, Fin.sum_univ_three] <;>
        first | ring1 | (fin_cases i <;> simp)
  rw [e, Matrix.mul_sum, Matrix.sum_mul]
  exact Finset.sum_congr rfl fun d _ => by rw [Matrix.mul_smul, Matrix.smul_mul]

/-- the bending rate times N -/
noncomputable def Ee (V : Event → Space) (h : Event → Shape) (e : Event) : Shape := Eb (h e) (vD V e) fun i j => sD h e 0 i j - ∑ l : Fin 3, V e l * sD h e l.succ i j
/-- square root of det h over N -/
noncomputable def Fo (N : Event → ℝ) (h : Event → Shape) (z : Event) : ℝ := √(Matrix.of (h z)).det / N z
/-- a sum of slopes -/
noncomputable def curl (N : Event → ℝ) (V : Event → Space) (h : Event → Shape) (e : Event) : ℝ :=
  D 0 (fun z => -(Fo N h z * ∑ i, vD V z i.succ i)) e + ∑ i : Fin 3, D i.succ (fun z => Fo N h z * (vD V z 0 i + V z i * (∑ j, vD V z j.succ j) - ∑ j, V z j * vD V z j.succ i)) e

lemma tr_E (H : Inv (h e) q) (hs : ∀ i j, h e i j = h e j i) (qs : ∀ i j, q i j = q j i) :
    ∑ i, up q (Ee V h e) i i = 1 / 2 * (∑ i, ∑ j, q i j * (sD h e 0 i j - ∑ l : Fin 3, V e l * sD h e l.succ i j)) - ∑ i : Fin 3, vD V e i.succ i := by
  have k := fun i => H.lift hs qs (vD V e i.succ) i
  have a : ∑ i : Fin 3, vD V e i.succ i = ∑ i : Fin 3, ∑ l, q i l * ∑ m, h e l m * vD V e i.succ m := Finset.sum_congr rfl fun i _ => (k i).symm
  rw [a]; unfold up Ee Eb
  simp only [Fin.sum_univ_three]
  rw [qs 1 0, qs 2 0, qs 2 1, hs 1 0, hs 2 0, hs 2 1]
  ring

lemma Fo_D (hp : 0 < N e) (H : Inv (h e) q) (hd : 0 < (Matrix.of (h e)).det) (qs : ∀ i j, q i j = q j i) (hN : DifferentiableAt ℝ N e) (hh : ∀ i j, DifferentiableAt ℝ (fun z => h z i j) e) (c : Fin 4) :
    HasD c (Fo N h) (Fo N h e * (1 / 2 * (∑ i, ∑ j, q i j * sD h e c i j) - (N e)⁻¹ * D c N e)) e := by
  have g0 : ∀ a b, DifferentiableAt ℝ (fun z => mix 1 0 (h z) a b) e := fun a b => by
    refine Fin.cases (Fin.cases ?_ (fun j => ?_) b) (fun i => Fin.cases ?_ (fun j => ?_) b) a
    · simp
    · simp
    · simp
    · exact hh i j
  have d0 : (mix 1 0 (h e)).det < 0 := by rw [mix_det]; linarith
  have v := d_vol g0 d0 (Pi.single c 1)
  have vv : ∀ z, vol (mix 1 0 (h z)) = √(Matrix.of (h z)).det := fun z => by rw [mix_vol one_pos, one_mul]
  simp only [vv] at v
  have s1 : HasD c (fun z => √(Matrix.of (h z)).det) (√(Matrix.of (h e)).det * (1 / 2 * ∑ i, ∑ j, q i j * sD h e c i j)) e := by
    refine ⟨v.1.differentiableAt, v.2.trans ?_⟩
    rw [mix_inv one_ne_zero 0 H]; congr 2
    have z : ∀ a b, fderiv ℝ (fun z => mix 1 0 (h z) b a) e (Pi.single c 1) = slopes (fun z => mix 1 0 (h z)) e c b a := fun _ _ => rfl
    simp only [z]
    rw [slopes_mix (N := fun _ => 1) (V := fun _ => 0) (by simp) (fun i => by simp) hh]
    have k1 : ∀ i j : Fin 3, ((sh 0).transpose * kb 1 (h e) (D c (fun _ => (1 : ℝ)) e) (vD (fun _ => 0) e c) (sD h e c) * sh 0) i.succ j.succ = sD h e c i j := fun i j => by
      simp [Matrix.mul_apply, Fin.sum_univ_succ (n := 3)]
    have k2 : ((sh 0).transpose * kb 1 (h e) (D c (fun _ => (1 : ℝ)) e) (vD (fun _ => 0) e c) (sD h e c) * sh 0) 0 0 = 0 := by
      simp [Matrix.mul_apply, Fin.sum_univ_succ (n := 3), D, vD]
    simp only [Fin.sum_univ_succ (n := 3), inm00, inm0s, inms0, inmss, k1, k2]
    simp only [Fin.sum_univ_three]; simp
    rw [qs 1 0, qs 2 0, qs 2 1]; ring
  have n1 : HasD c (fun z => (N z)⁻¹) (-(D c N e) / N e ^ 2) e := by
    refine ⟨hN.fun_inv hp.ne', ?_⟩
    have k := (hasDerivAt_inv hp.ne').comp_hasFDerivAt e hN.hasFDerivAt
    have : D c (fun z => (N z)⁻¹) e = _ := congrArg (fun L => L (Pi.single c 1)) k.fderiv
    rw [this]; simp [D]; ring
  have k := hmul s1 n1
  have e1 : Fo N h = fun z => √(Matrix.of (h z)).det * (N z)⁻¹ := funext fun z => div_eq_mul_inv _ _
  rw [e1]; refine ⟨k.d, k.v.trans ?_⟩
  field_simp; ring

/-- the rest, slope by slope -/
lemma curl_eq (hV : ∀ i, ContDiffAt ℝ ∞ (fun z => V z i) e) {F' : Fin 4 → ℝ} (hF : ∀ c, HasD c (Fo N h) (F' c) e) :
    curl N V h e = Fo N h e * ((∑ i : Fin 3, vD V e i.succ i) ^ 2 - ∑ i : Fin 3, ∑ j : Fin 3, vD V e j.succ i * vD V e i.succ j) - F' 0 * (∑ i : Fin 3, vD V e i.succ i)
      + ∑ i : Fin 3, F' i.succ * (vD V e 0 i + V e i * (∑ j : Fin 3, vD V e j.succ j) - ∑ j : Fin 3, V e j * vD V e j.succ i) := by
  have v := fun (c : Fin 4) (i : Fin 3) => HasD.of (c := c) (hV i)
  have cd := fun (d : Fin 4) (i : Fin 3) => ((hV i).fderiv_right (m := ∞) (by simp)).clm_apply (contDiffAt_const (c := (Pi.single d 1 : Event)))
  have vv := fun (c d : Fin 4) (i : Fin 3) => HasD.of (c := c) (F := fun z => vD V z d i) (cd d i)
  have dv := fun c => HasD.sum Finset.univ fun i : Fin 3 => vv c i.succ i
  have k0 := (hmul (hF 0) (dv 0)).neg
  have k1 := fun i : Fin 3 => hmul (hF i.succ) (((vv i.succ 0 i).add (hmul (v i.succ i) (dv i.succ))).sub (HasD.sum Finset.univ fun j : Fin 3 => hmul (v i.succ j) (vv i.succ j.succ i)))
  unfold curl
  rw [k0.v]; simp only [(k1 _).v]
  have sw : ∀ (c d : Fin 4) (i : Fin 3), D c (fun z => vD V z d i) e = D d (fun z => vD V z c i) e := fun c d i => D_comm (hV i) c d
  have w1 := sw 0 (Fin.succ 0) 0; have w2 := sw 0 (Fin.succ 1) 1; have w3 := sw 0 (Fin.succ 2) 2
  have w4 := sw (Fin.succ 1) (Fin.succ 0) 0; have w5 := sw (Fin.succ 2) (Fin.succ 0) 0; have w6 := sw (Fin.succ 1) (Fin.succ 0) 1
  have w7 := sw (Fin.succ 2) (Fin.succ 1) 1; have w8 := sw (Fin.succ 2) (Fin.succ 0) 2; have w9 := sw (Fin.succ 2) (Fin.succ 1) 2
  simp only [Fin.sum_univ_three, w1, w2, w3, w4, w5, w6, w7, w8, w9]
  have vd : ∀ c i, D c (fun z => V z i) e = vD V e c i := fun _ _ => rfl
  simp only [vd]; ring

/-- GRAVITY'S PART BY CLOCK'S RATE, DRIFT AND SHAPE -/
lemma Lag_mix (hp : 0 < N e) (H : Inv (h e) q) (hd : 0 < (Matrix.of (h e)).det) (hz : ∀ᶠ z in 𝓝 e, ∀ i j, h z i j = h z j i) (qs : ∀ i j, q i j = q j i)
    (hN : ContDiffAt ℝ ∞ N e) (hV : ∀ i, ContDiffAt ℝ ∞ (fun z => V z i) e) (hh : ∀ i j, ContDiffAt ℝ ∞ (fun z => h z i j) e) :
    Lag (mix (N e) (V e) (h e)) (slopes (fun z => mix (N z) (V z) (h z)) e) =
      Fo N h e * (∑ i, ∑ j, up q (Ee V h e) i j * up q (Ee V h e) j i - (∑ i, up q (Ee V h e) i i) ^ 2) + √(Matrix.of (h e)).det * (N e * L3 q (sD h e) - ∑ k : Fin 3, D k.succ N e * Fl q (sD h e) k)
      + curl N V h e := by
  have dN := hN.differentiableAt (by simp); have dV := fun i => (hV i).differentiableAt (by simp); have dh := fun i j => (hh i j).differentiableAt (by simp)
  have hs := hz.self_of_nhds
  have ss : ∀ c i j, sD h e c i j = sD h e c j i := fun c i j => LCC4.D_near (hz.mono fun z k => k i j) c
  rw [slopes_mix dN dV dh, mix_eq, Lag_move _ (sh_sh (V e)) (sh_det _) _ fun c => kb_tl (N e) (V e) (h e) (fun c => D c N e) (vD V e) (sD h e) c,
    Lag_kb hp.ne' H hs qs (n := tl (V e) fun c => D c N e) (v := fun d i => tl (V e) (fun c => vD V e c i) d) (s := fun d i j => tl (V e) (fun c => sD h e c i j) d)
      (fun c i j => by congr 1; funext d; exact ss d i j) hp,
    curl_eq hV fun c => Fo_D hp H hd qs dN dh c]
  have e1 : Eb (h e) (fun d i => tl (V e) (fun c => vD V e c i) d) ((fun d i j => tl (V e) (fun c => sD h e c i j) d) 0) = Ee V h e := by
    funext i j; simp only [Ee, Eb, tl0, tls]
  have e2 : ga q (fun d i j => tl (V e) (fun c => sD h e c i j) d) = ga q (sD h e) := by funext k i j; simp only [ga, tls]
  have e3 : L3 q (fun d i j => tl (V e) (fun c => sD h e c i j) d) = L3 q (sD h e) := by simp only [L3, e2]
  have e4 : ∀ k, Fl q (fun d i j => tl (V e) (fun c => sD h e c i j) d) k = Fl q (sD h e) k := fun k => by simp only [Fl, e2]
  have t : ∀ i : Fin 3, ∑ l, ga q (sD h e) l i l = 1 / 2 * ∑ k, ∑ l, q k l * sD h e i.succ k l := fun i => by
    unfold ga; simp only [Fin.sum_univ_three]; rw [qs 1 0, qs 2 0, qs 2 1]
    have a := fun c => ss c 1 0; have b := fun c => ss c 2 0; have c := fun c => ss c 2 1
    simp only [a, b, c]
    fin_cases i <;> simp [a, b, c] <;> ring
  rw [e1, e2, e3]; simp only [e4, t, tl0, tls]
  rw [tr_E H hs qs]
  have nn : N e * (N e)⁻¹ = 1 := mul_inv_cancel₀ hp.ne'
  have ff : Fo N h e = √(Matrix.of (h e)).det * (N e)⁻¹ := div_eq_mul_inv _ _
  rw [ff]
  generalize √(Matrix.of (h e)).det = r
  generalize (N e)⁻¹ = m at *
  generalize L3 q (sD h e) = l3
  generalize ∑ i, ∑ j, up q (Ee V h e) i j * up q (Ee V h e) j i = EE
  generalize Fl q (sD h e) = fl
  generalize vD V e = v
  generalize sD h e = s
  generalize V e = u
  simp only [Fin.sum_univ_three]
  linear_combination (exp := 1) r * (m * (EE - (1 / 2 * (q 0 0 * (s 0 0 0 - (u 0 * s (Fin.succ 0) 0 0 + u 1 * s (Fin.succ 1) 0 0 + u 2 * s (Fin.succ 2) 0 0)) + q 0 1 * (s 0 0 1 - (u 0 * s (Fin.succ 0) 0 1 + u 1 * s (Fin.succ 1) 0 1 + u 2 * s (Fin.succ 2) 0 1)) + q 0 2 * (s 0 0 2 - (u 0 * s (Fin.succ 0) 0 2 + u 1 * s (Fin.succ 1) 0 2 + u 2 * s (Fin.succ 2) 0 2)) + q 1 0 * (s 0 1 0 - (u 0 * s (Fin.succ 0) 1 0 + u 1 * s (Fin.succ 1) 1 0 + u 2 * s (Fin.succ 2) 1 0)) + q 1 1 * (s 0 1 1 - (u 0 * s (Fin.succ 0) 1 1 + u 1 * s (Fin.succ 1) 1 1 + u 2 * s (Fin.succ 2) 1 1)) + q 1 2 * (s 0 1 2 - (u 0 * s (Fin.succ 0) 1 2 + u 1 * s (Fin.succ 1) 1 2 + u 2 * s (Fin.succ 2) 1 2)) + q 2 0 * (s 0 2 0 - (u 0 * s (Fin.succ 0) 2 0 + u 1 * s (Fin.succ 1) 2 0 + u 2 * s (Fin.succ 2) 2 0)) + q 2 1 * (s 0 2 1 - (u 0 * s (Fin.succ 0) 2 1 + u 1 * s (Fin.succ 1) 2 1 + u 2 * s (Fin.succ 2) 2 1)) + q 2 2 * (s 0 2 2 - (u 0 * s (Fin.succ 0) 2 2 + u 1 * s (Fin.succ 1) 2 2 + u 2 * s (Fin.succ 2) 2 2))) - (v (Fin.succ 0) 0 + v (Fin.succ 1) 1 + v (Fin.succ 2) 2)) ^ 2) + m * (-(v (Fin.succ 0) 0 * v (Fin.succ 0) 0 + v (Fin.succ 1) 0 * v (Fin.succ 0) 1 + v (Fin.succ 2) 0 * v (Fin.succ 0) 2 + v (Fin.succ 0) 1 * v (Fin.succ 1) 0 + v (Fin.succ 1) 1 * v (Fin.succ 1) 1 + v (Fin.succ 2) 1 * v (Fin.succ 1) 2 + v (Fin.succ 0) 2 * v (Fin.succ 2) 0 + v (Fin.succ 1) 2 * v (Fin.succ 2) 1 + v (Fin.succ 2) 2 * v (Fin.succ 2) 2) - (1 / 2 * (q 0 0 * (s 0 0 0 - (u 0 * s (Fin.succ 0) 0 0 + u 1 * s (Fin.succ 1) 0 0 + u 2 * s (Fin.succ 2) 0 0)) + q 0 1 * (s 0 0 1 - (u 0 * s (Fin.succ 0) 0 1 + u 1 * s (Fin.succ 1) 0 1 + u 2 * s (Fin.succ 2) 0 1)) + q 0 2 * (s 0 0 2 - (u 0 * s (Fin.succ 0) 0 2 + u 1 * s (Fin.succ 1) 0 2 + u 2 * s (Fin.succ 2) 0 2)) + q 1 0 * (s 0 1 0 - (u 0 * s (Fin.succ 0) 1 0 + u 1 * s (Fin.succ 1) 1 0 + u 2 * s (Fin.succ 2) 1 0)) + q 1 1 * (s 0 1 1 - (u 0 * s (Fin.succ 0) 1 1 + u 1 * s (Fin.succ 1) 1 1 + u 2 * s (Fin.succ 2) 1 1)) + q 1 2 * (s 0 1 2 - (u 0 * s (Fin.succ 0) 1 2 + u 1 * s (Fin.succ 1) 1 2 + u 2 * s (Fin.succ 2) 1 2)) + q 2 0 * (s 0 2 0 - (u 0 * s (Fin.succ 0) 2 0 + u 1 * s (Fin.succ 1) 2 0 + u 2 * s (Fin.succ 2) 2 0)) + q 2 1 * (s 0 2 1 - (u 0 * s (Fin.succ 0) 2 1 + u 1 * s (Fin.succ 1) 2 1 + u 2 * s (Fin.succ 2) 2 1)) + q 2 2 * (s 0 2 2 - (u 0 * s (Fin.succ 0) 2 2 + u 1 * s (Fin.succ 1) 2 2 + u 2 * s (Fin.succ 2) 2 2))) - (v (Fin.succ 0) 0 + v (Fin.succ 1) 1 + v (Fin.succ 2) 2)) * (v (Fin.succ 0) 0 + v (Fin.succ 1) 1 + v (Fin.succ 2) 2) + m * (D 0 N e - (u 0 * D (Fin.succ 0) N e + u 1 * D (Fin.succ 1) N e + u 2 * D (Fin.succ 2) N e)) * (v (Fin.succ 0) 0 + v (Fin.succ 1) 1 + v (Fin.succ 2) 2) + ((1 / 2 * (q 0 0 * s (Fin.succ 0) 0 0 + q 0 1 * s (Fin.succ 0) 0 1 + q 0 2 * s (Fin.succ 0) 0 2 + q 1 0 * s (Fin.succ 0) 1 0 + q 1 1 * s (Fin.succ 0) 1 1 + q 1 2 * s (Fin.succ 0) 1 2 + q 2 0 * s (Fin.succ 0) 2 0 + q 2 1 * s (Fin.succ 0) 2 1 + q 2 2 * s (Fin.succ 0) 2 2) - m * D (Fin.succ 0) N e) * (v 0 0 - (u 0 * v (Fin.succ 0) 0 + u 1 * v (Fin.succ 1) 0 + u 2 * v (Fin.succ 2) 0)) + (1 / 2 * (q 0 0 * s (Fin.succ 1) 0 0 + q 0 1 * s (Fin.succ 1) 0 1 + q 0 2 * s (Fin.succ 1) 0 2 + q 1 0 * s (Fin.succ 1) 1 0 + q 1 1 * s (Fin.succ 1) 1 1 + q 1 2 * s (Fin.succ 1) 1 2 + q 2 0 * s (Fin.succ 1) 2 0 + q 2 1 * s (Fin.succ 1) 2 1 + q 2 2 * s (Fin.succ 1) 2 2) - m * D (Fin.succ 1) N e) * (v 0 1 - (u 0 * v (Fin.succ 0) 1 + u 1 * v (Fin.succ 1) 1 + u 2 * v (Fin.succ 2) 1)) + (1 / 2 * (q 0 0 * s (Fin.succ 2) 0 0 + q 0 1 * s (Fin.succ 2) 0 1 + q 0 2 * s (Fin.succ 2) 0 2 + q 1 0 * s (Fin.succ 2) 1 0 + q 1 1 * s (Fin.succ 2) 1 1 + q 1 2 * s (Fin.succ 2) 1 2 + q 2 0 * s (Fin.succ 2) 2 0 + q 2 1 * s (Fin.succ 2) 2 1 + q 2 2 * s (Fin.succ 2) 2 2) - m * D (Fin.succ 2) N e) * (v 0 2 - (u 0 * v (Fin.succ 0) 2 + u 1 * v (Fin.succ 1) 2 + u 2 * v (Fin.succ 2) 2)))) - (D (Fin.succ 0) N e * fl 0 + D (Fin.succ 1) N e * fl 1 + D (Fin.succ 2) N e * fl 2)) * nn
end
end LCC10
