import LCC22_Den
import LCC22_Line
import LCC21_Allow2
/-! A ROUND WORLD AT REST: what its functions must satisfy, and the first change of its action at an event, written out. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC22
open LCC1 LCC2 LCC3 LCC13 LCC21
open LCC4 (HasD)
open LCC19.Whole (Big TT Chg Den Mat Mat_cd Den_cd big there see see_eq see1 slo slo_of)

/-- 4 pi G -/
noncomputable def gg (w : Law) : ℝ := 4 * Real.pi * w.c.G
lemma gg_pos (w : Law) : 0 < gg w := by have := w.c.hG; unfold gg; positivity
lemma kk_gg (w : Law) : kk w.c = gg w / w.c.a0 := rfl

/-- WHAT IS ASKED, at every distance r > 0 (some of it off a few spheres T). x, u, z: r times them are the slopes of ln N, -ln B and -N y/N along ln r. F: the flux through a sphere over r^2 -/
structure Eqs (w : Law) (b : Body) (tau : ℝ) (T : Set ℝ) (x u z F dx du dF : ℝ → ℝ) : Prop where
  lam0 : w.Lam = 0
  thr : HasDerivAt w.thr tau b.mu
  thr1 : ContDiffAt ℝ 1 w.thr b.mu
  T0 : T.Countable
  cN : Continuous b.N
  cB : Continuous b.B
  cy : Continuous b.y
  cx : Continuous x
  cu : Continuous u
  cz : Continuous z
  cF : Continuous F
  cQ : Continuous b.Q
  cZ : Continuous b.Z
  cX : Continuous b.Xi
  pos : ∀ r, 0 < b.N r ∧ 0 < b.B r
  F0 : ∀ r, 0 < r → 0 < F r
  P : ∀ r, b.P r = -(F r / b.B r ^ 3)
  dN : ∀ r, 0 < r → HasDerivAt b.N (b.N r * x r) r
  dB : ∀ r, 0 < r → HasDerivAt b.B (-(b.B r * u r)) r
  dy : ∀ r, 0 < r → HasDerivAt b.y (-(z r) - b.y r * x r) r
  kink : ∀ r, 0 < r → r ∉ T → HasDerivAt x (dx r) r ∧ HasDerivAt u (du r) r ∧ HasDerivAt F (dF r) r
  one : ∀ r, 0 < r → -2 * u r + r * u r ^ 2 + 2 * x r - 2 * r * u r * x r + w.c.eps * r * z r ^ 2 = 0
  two : ∀ r, 0 < r → r ∉ T → x r - u r + r * (dx r - du r) + r * x r ^ 2 - 2 * (w.c.a0 * w.thr b.mu) * r * b.B r * z r - w.c.eps * r * z r ^ 2 = 0
  flux : ∀ r, 0 < r → z r * (gg w * F r - b.B r * (w.c.a0 * w.thr b.mu * b.B r + w.c.eps * z r)) = 0
  push : ∀ r, 0 < r → pu w.c (w.thr b.mu) (F r / b.B r ^ 2) = z r / b.B r
  low : ∃ E1, (0 < E1 ∧ E1 < w.thr b.mu * (1 + E1)) ∧ ∀ r, 0 < r → kk w.c * (F r / b.B r ^ 2) < w.thr b.mu + w.c.eps * E1
  mM : ∀ r, 0 < r → r ∉ T → b.M r = b.B r * ((1 - r * u r) * x r + u r + r * du r) / (gg w * r) ∧ b.m r = (2 * F r + r * dF r) / r
  rest : ∀ r, 0 < r → b.M r * x r = b.m r * z r
  meas : Measurable b.M ∧ Measurable b.m
  tame : ∀ A : ℝ, ∃ C : ℝ, ∀ r, 0 < r → r ≤ A → r * |b.M r| ≤ C ∧ r * |b.m r| ≤ C
  dQ : ∀ r, 0 < r → r ∉ T → HasDerivAt (fun r => b.N r * b.B r ^ 3 * b.Q r) (b.N r * b.B r ^ 3 * b.mu + b.N r * b.B r ^ 3 * b.Q r * x r - b.m r * b.N r - 2 * (b.N r * b.B r ^ 3 * b.Q r) / r) r
  dZ : ∀ r, 0 < r → r ∉ T → HasDerivAt (fun r => b.N r * b.B r ^ 3 * b.Z r) (b.N r * b.B r ^ 3 * b.y r - 2 * (b.N r * b.B r ^ 3 * b.Z r) / r) r
  dXi : ∀ r, 0 < r → r ∉ T → HasDerivAt (fun r => b.N r * b.B r ^ 3 * b.Xi r) (b.N r * b.B r ^ 3 * (z r / b.B r * tau / kk w.c) - 2 * (b.N r * b.B r ^ 3 * b.Xi r) / r) r

section
variable {w : Law} {tau N B F x u z y μ qs zs xs : ℝ}
lemma pz_val (hB : 0 < B) (hF : 0 < F) {o : Space} (ho : o 0 ^ 2 + o 1 ^ 2 + o 2 ^ 2 = 1) : pz (B ^ 2) (-(F / B ^ 3) • o) = F / B ^ 2 := by
  unfold pz; simp only [PiLp.smul_apply, smul_eq_mul]
  rw [show B ^ 2 * ((-(F / B ^ 3) * o 0) ^ 2 + (-(F / B ^ 3) * o 1) ^ 2 + (-(F / B ^ 3) * o 2) ^ 2) = (F / B ^ 2) ^ 2 * (o 0 ^ 2 + o 1 ^ 2 + o 2 ^ 2) by field_simp, ho, mul_one, Real.sqrt_sq (by positivity)]
set_option maxHeartbeats 1600000 in
/-- the first change of the density in a round world -/
lemma vol_dL (hN : 0 < N) (hB : 0 < B) (hF : 0 < F) {o : Space} (ho : o 0 ^ 2 + o 1 ^ 2 + o 2 ^ 2 = 1) (hp : pu w.c (w.thr μ) (F / B ^ 2) = z / B) (hW : Wr w.c (w.thr μ) (F / B ^ 2) = w.c.eps * z ^ 2 / (2 * gg w * B ^ 2))
    (H : TT) (K : Fin 4 → TT) (fy fn fk fm : ℝ) (gy gn gk gm : Fin 3 → ℝ) (VP : Space) :
    N * √(B ^ 2) * B ^ 2 * dL w tau N (B ^ 2) (fun i => x * o i) (fun i => -(u * o i)) y (fun i => (-z - y * x) * o i) μ (-(F / B ^ 3) • o) (qs • o) (zs • o) (xs • o) H K fy fn fk fm gy gn gk gm VP =
      (B / N * (-2 * x * u - u ^ 2) / (4 * gg w) - F * z / (2 * N) + B * w.c.eps * z ^ 2 / (4 * gg w * N) - y * F * x / N) * H 0 0
      + (B * u / (2 * gg w * N) + F * y / (2 * N)) * (o 0 * K 1 0 0 + o 1 * K 2 0 0 + o 2 * K 3 0 0)
      + (-(N / B) * u ^ 2 / (4 * gg w) + N / (2 * B ^ 2) * F * z - N * w.c.eps * z ^ 2 / (4 * gg w * B)) * (H 1 1 + H 2 2 + H 3 3)
      + (N / B * x * u / (2 * gg w) - N * z * F / (2 * B ^ 2)) * (o 0 ^ 2 * H 1 1 + o 1 ^ 2 * H 2 2 + o 2 ^ 2 * H 3 3 + 2 * (o 0 * o 1 * H 1 2 + o 0 * o 2 * H 1 3 + o 1 * o 2 * H 2 3))
      + N * (x - u) / (4 * gg w * B) * (o 0 * (K 1 2 2 + K 1 3 3) + o 1 * (K 2 1 1 + K 2 3 3) + o 2 * (K 3 1 1 + K 3 2 2) - (o 1 * K 1 1 2 + o 2 * K 1 1 3 + o 0 * K 2 1 2 + o 2 * K 2 2 3 + o 0 * K 3 1 3 + o 1 * K 3 2 3))
      + B * (-3 * u - x) / (4 * gg w * N) * (o 0 * K 0 0 1 + o 1 * K 0 0 2 + o 2 * K 0 0 3)
      - N * F * x * fy - N * F * (o 0 * gy 0 + o 1 * gy 1 + o 2 * gy 2)
      + N * B ^ 3 * (y * fn + μ * fk + qs * x * fk + qs * (o 0 * gk 0 + o 1 * gk 1 + o 2 * gk 2) + zs * (o 0 * gn 0 + o 1 * gn 1 + o 2 * gn 2) + xs * (o 0 * gm 0 + o 1 * gm 1 + o 2 * gm 2) + z / B * (tau * fm / kk w.c)) := by
  have g0 := (gg_pos w).ne'; have k0 := (kk_pos w.c).ne'
  unfold dL bL
  rw [pz_val hB hF ho, hp, hW, Real.sqrt_sq hB.le, show 16 * Real.pi * w.c.G = 4 * gg w by unfold gg; ring]
  simp only [PiLp.smul_apply, smul_eq_mul, Matrix.of_apply]
  refine sub_eq_zero.1 ((?_ : _ = N * B ^ 3 * ((-2 * x * u - u ^ 2) * H 0 0 / (N ^ 2 * B ^ 2 * (4 * gg w)) - u ^ 2 * (H 1 1 + H 2 2 + H 3 3) / (B ^ 4 * (4 * gg w))
    + 1 / 2 * (-(H 0 0) / N ^ 2 + H 1 1 / B ^ 2 + (H 2 2 + H 3 3) / B ^ 2) * (F * z / B ^ 3) - F * x * fy / B ^ 3 - y * F * x * H 0 0 / (B ^ 3 * N ^ 2) + fk * qs * x) * (o 0 ^ 2 + o 1 ^ 2 + o 2 ^ 2 - 1)).trans (by rw [ho, sub_self, mul_zero]))
  generalize kk w.c = k at *
  field_simp
  ring
end

/-! ### what the density reads of the world -/
lemma story_g (b : Body) (e : Event) : b.story.F.g e = sg (b.N (far e)) (b.B (far e) ^ 2) (b.B (far e) ^ 2) := by
  ext i j
  show LCC10.mix (b.N (far e)) 0 (fun i j => if i = j then b.B (far e) ^ 2 else 0) i j = _
  rw [sg_apply]
  refine Fin.cases (Fin.cases ?_ (fun j => ?_) j) (fun i => Fin.cases ?_ (fun j => ?_) j) i
  · simp [LCC10.mix]
  · simp [LCC10.mix, (Fin.succ_ne_zero j).symm]
  · simp [LCC10.mix, Fin.succ_ne_zero i]
  · have : (![-b.N (far e) ^ 2, b.B (far e) ^ 2, b.B (far e) ^ 2, b.B (far e) ^ 2] : Fin 4 → ℝ) i.succ = b.B (far e) ^ 2 := by fin_cases i <;> rfl
    rw [this]; simp [LCC10.mix, Fin.succ_inj]
lemma vec_tip (e : Event) (x : ℝ) (c : Fin 4) : (![0, x * out e 0, x * out e 1, x * out e 2] : Fin 4 → ℝ) c = x * tip e c := by
  fin_cases c
  · simp [tip]
  · rfl
  · rfl
  · rfl
variable {w : Law} {b : Body} {tau : ℝ} {T : Set ℝ} {x u z F dx du dF : ℝ → ℝ}
noncomputable def bB (b : Body) (x u z : ℝ → ℝ) (r : ℝ) (o : Space) : Big :=
  rB (b.N r) (b.B r ^ 2) (fun i => x r * o i) (fun i => -(u r * o i)) (b.y r) (fun i => (-(z r) - b.y r * x r) * o i) b.mu (b.P r • o) (b.Q r • o) (b.Z r • o) (b.Xi r • o)
section
variable (E : Eqs w b tau T x u z F dx du dF)
include E
lemma story_big {e : Event} (h : 0 < far e) : big b.story.F b.story.l e = bB b x u z (far e) (out e) := by
  have c0 : ∀ (x : ℝ), (fun i : Fin 3 => D i.succ (fun _ : Event => x) e) = fun _ => 0 := fun x => funext fun i => by unfold D; simp
  refine Prod.ext (Prod.ext ?_ ?_) (Prod.ext (Prod.ext (Prod.ext rfl (funext fun i => ?_)) (Prod.ext (Prod.ext rfl (c0 _)) (Prod.ext (Prod.ext rfl (c0 _)) (Prod.ext rfl (c0 _))))) (Prod.ext rfl ?_))
  · funext i j; exact congrFun (congrFun (story_g b e) i) j
  · funext c i j
    show D c (fun z : Event => b.story.F.g z i j) e = bk (b.N (far e)) (b.B (far e) ^ 2) (fun i => x (far e) * out e i) (fun i => -(u (far e) * out e i)) c i j
    simp only [story_g]
    have m : HasDerivAt (fun r => sg (b.N r) (b.B r ^ 2) (b.B r ^ 2) i j) (if i = j then ![-(2 * b.N (far e) * (b.N (far e) * x (far e))), 2 * b.B (far e) * -(b.B (far e) * u (far e)), 2 * b.B (far e) * -(b.B (far e) * u (far e)), 2 * b.B (far e) * -(b.B (far e) * u (far e))] i else 0) (far e) := by
      have dn := E.dN _ h; have dB := (E.dB _ h).fun_pow 2
      simp only [sg_apply]
      split_ifs
      · fin_cases i
        · exact (dn.fun_pow 2).fun_neg.congr_deriv (by simp)
        · exact dB.congr_deriv (by simp)
        · exact dB.congr_deriv (by simp)
        · exact dB.congr_deriv (by simp)
      · exact hasDerivAt_const _ _
    rw [(rad_D h m c).v]
    have v1 := vec_tip e (x (far e)) c
    have v2 := vec_tip e (-(u (far e))) c
    simp only [neg_mul] at v2
    unfold bk
    by_cases q : i = j
    · simp only [q, ite_true]; rw [v1, v2]
      fin_cases j <;> simp <;> ring
    · simp [q]
  · show D i.succ (fun z : Event => b.y (far z)) e = _
    rw [(rad_D h (E.dy _ h) i.succ).v, tips]; rfl
  · show LCC9.spread (fun _ => (0 : Space)) e = 0
    unfold LCC9.spread D; simp
lemma pos2 (r : ℝ) : 0 < b.N r ∧ 0 < b.B r ^ 2 := ⟨(E.pos r).1, pow_pos (E.pos r).2 2⟩
lemma bB_cd (r : ℝ) (o : Space) : ContDiffAt ℝ 1 (Den w) (bB b x u z r o) := Den_cd (x := bB b x u z r o) (rB_runs (pos2 E r).1 (pos2 E r).2) (rB_real (pos2 E r).1 (pos2 E r).2) E.thr1
/-- the store of the push -/
lemma wr_val {r : ℝ} (h : 0 < r) : Wr w.c (w.thr b.mu) (F r / b.B r ^ 2) = w.c.eps * z r ^ 2 / (2 * gg w * b.B r ^ 2) := by
  obtain ⟨E1, l, hl⟩ := E.low
  have B0 := (E.pos r).2; have F0 := E.F0 r h; have a0 := w.c.ha; have e0 := w.c.he; have g0 := gg_pos w
  rw [Wr_low w.c (w.pos _) ⟨l.1.le, l.2.le⟩ (by positivity) (hl r h).le]
  have p := E.push r h
  unfold pu at p
  have m : max (kk w.c * (F r / b.B r ^ 2) - w.thr b.mu) 0 = w.c.eps * z r / (w.c.a0 * b.B r) := by
    field_simp at p ⊢; linarith
  rw [m, kk_gg]; field_simp
end
end LCC22
