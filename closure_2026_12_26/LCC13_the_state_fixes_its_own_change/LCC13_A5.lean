import LCC13_Once
/-! What two motions in one state owe each other cannot be paid: their helpers spread alike. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near)
open LCC9 (Glued cube slab door)
open LCC10 hiding Same Bump

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S S' : Story k} {t : ℝ}

/-- at one place: how much the flux pays of a slope, numbers only. T = |tau|, g = |P . d tau|, u = |d tau|^2, Q = 4 pi G p, B = a0 D -/
lemma pay {d T g u N lo Q B pl : ℝ} (d0 : 0 ≤ d) (l0 : 0 < lo) (lN : lo ≤ N) (dl : 8 * d ≤ lo) (u0 : 0 ≤ u) (Q0 : 0 ≤ Q) (p0 : 0 ≤ pl)
    (hg : g ^ 2 ≤ Q ^ 2 * u) (hQ : Q ^ 2 ≤ B ^ 2 + 4 * Q * pl) : 16 * d * T * g ≤ N * u + 64 * d ^ 2 * B ^ 2 / lo * T ^ 2 + 4 * N * Q * pl * T ^ 2 := by
  have N0 : 0 < N := l0.trans_le lN
  set y := 64 * d ^ 2 * T ^ 2 * Q ^ 2 / N with hy
  have y0 : 0 ≤ y := by positivity
  have a : (16 * d * T * g) ^ 2 ≤ (N * u + y) ^ 2 := by
    have e : 4 * (N * u) * y = 256 * d ^ 2 * T ^ 2 * (Q ^ 2 * u) := by rw [hy]; field_simp; ring
    have : 256 * d ^ 2 * T ^ 2 * g ^ 2 ≤ 256 * d ^ 2 * T ^ 2 * (Q ^ 2 * u) := by gcongr
    nlinarith [sq_nonneg (N * u - y)]
  have b := (abs_le_of_sq_le_sq' a (by positivity)).2
  have c : y ≤ 64 * d ^ 2 * B ^ 2 / lo * T ^ 2 + 4 * N * Q * pl * T ^ 2 := by
    have c1 : y ≤ 64 * d ^ 2 * T ^ 2 * (B ^ 2 + 4 * Q * pl) / N := by rw [hy]; gcongr
    have c2 : 64 * d ^ 2 * T ^ 2 * (B ^ 2 + 4 * Q * pl) / N = 64 * d ^ 2 * T ^ 2 * B ^ 2 / N + 64 * d ^ 2 * (4 * Q * pl * T ^ 2) / N := by ring
    have c3 : 64 * d ^ 2 * T ^ 2 * B ^ 2 / N ≤ 64 * d ^ 2 * T ^ 2 * B ^ 2 / lo := by gcongr
    have c4 : 64 * d ^ 2 * (4 * Q * pl * T ^ 2) / N ≤ N * (4 * Q * pl * T ^ 2) := by
      rw [div_le_iff₀ N0]
      have : 64 * d ^ 2 ≤ N * N := by nlinarith
      have := mul_le_mul_of_nonneg_right this (by positivity : 0 ≤ 4 * Q * pl * T ^ 2); linarith
    have c5 : 64 * d ^ 2 * T ^ 2 * B ^ 2 / lo = 64 * d ^ 2 * B ^ 2 / lo * T ^ 2 := by ring
    linarith
  linarith

section one
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (ht : t ∈ J)
include oJ hA hK M ht
/-- flux times slope of the potential: N p W' -/
lemma flux_slope {e : Event} (he : e 0 = t) : ∑ i, S.F.P e i * D i.succ S.Y e = S.N e * S.p e * S.pull w e := by
  have hJ : e 0 ∈ J := by rwa [he]
  have l : ∑ i, S.F.P e i * ∑ l, S.h e i l * S.F.P e l = S.p e ^ 2 := by
    rw [p_sq (M.h.2 e hJ), bil_low]; simp only [fun i l => M.symm hJ i l]
  have o : ∑ i, S.F.P e i * D i.succ S.Y e = S.N e * (S.pull w e / S.p e) * ∑ i, S.F.P e i * ∑ l, S.h e i l * S.F.P e l := by
    rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by rw [push_eq oJ hA hK M hJ i]; ring
  rw [o, l]
  by_cases z : S.p e = 0
  · rw [z]; simp
  · field_simp

/-- HOW MUCH THE PUSH'S ENERGY CAN WEIGH against a test tau -/
theorem weigh {lo d : ℝ} (l0 : 0 < lo) (rate : ∀ e, e 0 = t → lo ≤ S.N e) (dep : ∀ e e', e 0 = t → e' 0 = t → S.Y e - S.Y e' ≤ d) (e1 : w.c.eps ≤ 1) (dl : 8 * d ≤ lo)
    {τ : Event → ℝ} (T : Test A t τ) :
    32 * Real.pi * w.c.G * Sum A t (fun e => S.root e * (S.N e * S.p e * S.pull w e * τ e ^ 2))
      ≤ 2 * Sum A t (fun e => S.root e * (S.N e * bil (S.q e) (fun i => D i.succ τ e) fun i => D i.succ τ e))
        + (128 * d ^ 2 * (w.c.a0 * w.thr (charge K A t S)) ^ 2 / lo + 64 * Real.pi * w.c.G * calm K A t S * d) * Sum A t fun e => S.root e * τ e ^ 2 := by
  have G0 := w.c.hG; have pi := Real.pi_pos; have ha := w.c.ha
  have inJ : ∀ {e : Event}, e 0 = t → e 0 ∈ J := fun h => by rwa [h]
  have r0 : ∀ e, e 0 = t → 0 < S.root e := fun e he => root_pos M (inJ he)
  have r := (troot M ht).fn; have n := (tN M ht).fn; have y := (tY M ht).fn; have q := fun i j => (tq M ht i j).fn
  have p := fp M ht; have pl := fpull M ht; have P := fP M ht; have fτ := T.fn; have dτ := fun i : Fin 3 => T.dfn i.succ; have dY := fun i : Fin 3 => (tY M ht).dfn i.succ
  have nu0 := calm_nonneg hA hK M ht
  have d0 : 0 ≤ d := by have := dep (Fin.cons t 0) (Fin.cons t 0) rfl rfl; linarith
  -- the highest place of the potential
  have bdd : BddAbove (S.Y '' {e | e 0 = t}) := ⟨d, by rintro _ ⟨e, he, rfl⟩; exact (abs_le.1 (Y_le oJ hA hK M ht dep he)).2⟩
  let Ym := sSup (S.Y '' {e | e 0 = t})
  have m1 : ∀ e, e 0 = t → S.Y e ≤ Ym := fun e he => le_csSup bdd ⟨e, he, rfl⟩
  have m2 : ∀ e, e 0 = t → Ym - S.Y e ≤ d := fun e he => by
    have : Ym ≤ S.Y e + d := csSup_le ⟨_, Fin.cons t 0, rfl, rfl⟩ (by rintro _ ⟨e', he', rfl⟩; linarith [dep e' e he' he])
    linarith
  have Tφ : Test A t fun e => (τ e * τ e) * (S.Y e - Ym) := (T.mul T).mul ((tY M ht).sub (Test.const Ym))
  have c := charge_eq oJ hA hK M ht Tφ
  have c0 : ∑ j, Sum A t (fun e => (K j).m (place e) * (K j).f * (τ (spot (S.F.v j) e) * τ (spot (S.F.v j) e) * (S.Y (spot (S.F.v j) e) - Ym))) ≤ 0 :=
    Finset.sum_nonpos fun j _ => by
      have := Sum_nonneg (A := A) (t := t) (f := fun e => -((K j).m (place e) * (K j).f * (τ (spot (S.F.v j) e) * τ (spot (S.F.v j) e) * (S.Y (spot (S.F.v j) e) - Ym)))) fun e he => by
        have a := mul_nonneg (hK.pos j (place e)).2 (mul_nonneg (mul_self_nonneg (τ (spot (S.F.v j) e))) (sub_nonneg.2 (m1 (spot (S.F.v j) e) he)))
        linarith
      rw [Sum_neg] at this; linarith
  rw [← c] at c0
  set R2 := Sum A t fun e => S.root e * τ e ^ 2 with hR2
  set V := Sum A t fun e => S.root e * (S.N e * bil (S.q e) (fun i => D i.succ τ e) fun i => D i.succ τ e) with hV
  set X := Sum A t fun e => S.root e * (S.N e * S.p e * S.pull w e * τ e ^ 2) with hX
  set B := w.c.a0 * w.thr (charge K A t S) with hB
  -- at each place
  have at1 : ∀ e, e 0 = t → 64 * Real.pi * w.c.G * (S.root e * (S.N e * S.p e * S.pull w e * τ e ^ 2)) ≤ 64 * Real.pi * w.c.G * (S.root e * (∑ i, S.F.P e i * D i.succ (fun e => (τ e * τ e) * (S.Y e - Ym)) e + S.F.nu e * ((τ e * τ e) * (S.Y e - Ym))))
      + 2 * (S.root e * (S.N e * bil (S.q e) (fun i => D i.succ τ e) fun i => D i.succ τ e)) + (128 * d ^ 2 * B ^ 2 / lo + 64 * Real.pi * w.c.G * calm K A t S * d) * (S.root e * τ e ^ 2) + 32 * Real.pi * w.c.G * (S.root e * (S.N e * S.p e * S.pull w e * τ e ^ 2)) := fun e he => by
    have H := M.h.2 e (inJ he)
    have Dφ : ∀ i : Fin 3, D i.succ (fun e => (τ e * τ e) * (S.Y e - Ym)) e = 2 * τ e * (S.Y e - Ym) * D i.succ τ e + τ e ^ 2 * D i.succ S.Y e := fun i => by
      rw [(T.mul T).D_mul ((tY M ht).sub (Test.const Ym)) i.succ he, T.D_mul T i.succ he, (tY M ht).D_sub (Test.const Ym) i.succ he, D_num]; ring
    have s1 : ∑ i, S.F.P e i * D i.succ (fun e => (τ e * τ e) * (S.Y e - Ym)) e = 2 * τ e * (S.Y e - Ym) * (∑ i, S.F.P e i * D i.succ τ e) + τ e ^ 2 * (S.N e * S.p e * S.pull w e) := by
      rw [← flux_slope oJ hA hK M ht he, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
      exact Finset.sum_congr rfl fun i _ => by rw [Dφ i]; ring
    have mc := meet_cs H (S.F.P e) fun i => D i.succ τ e
    rw [← p_sq H] at mc
    have mc' : (∑ i, S.F.P e i * D i.succ τ e) ^ 2 ≤ S.p e ^ 2 * bil (S.q e) (fun i => D i.succ τ e) (fun i => D i.succ τ e) := mc
    have u0 : 0 ≤ bil (S.q e) (fun i => D i.succ τ e) fun i => D i.succ τ e := bil_nonneg (real_qi H) _
    have fl := flux_sq (w.par (S.F.mu e)) (p := S.p e) p_nonneg'
    rw [mu_num oJ hA hK M ht he] at fl
    have pl0 : 0 ≤ S.pull w e := pull_nonneg
    have pl1 : S.pull w e = (w.par (charge K A t S)).slope (S.p e) := by unfold Story.pull; rw [mu_num oJ hA hK M ht he]
    rw [← pl1] at fl
    have fl' : (4 * Real.pi * w.c.G * S.p e) ^ 2 ≤ B ^ 2 + 2 * (1 + w.c.eps) * (4 * Real.pi * w.c.G * S.p e) * S.pull w e := fl
    have pp : 0 ≤ S.p e := p_nonneg'
    have Q0 : 0 ≤ 4 * Real.pi * w.c.G * S.p e := by positivity
    have fl2 : (4 * Real.pi * w.c.G * S.p e) ^ 2 ≤ B ^ 2 + 4 * (4 * Real.pi * w.c.G * S.p e) * S.pull w e := by
      have := mul_nonneg (mul_nonneg Q0 pl0) (sub_nonneg.2 e1); linarith
    have py := pay (d := d) (T := |τ e|) (g := 4 * Real.pi * w.c.G * |∑ i, S.F.P e i * D i.succ τ e|) d0 l0 (rate e he) dl u0 Q0 pl0 (by
      have := mul_le_mul_of_nonneg_left mc' (sq_nonneg (4 * Real.pi * w.c.G)); rw [mul_pow, sq_abs]; linarith) fl2
    rw [sq_abs] at py
    -- the slope of tau against the flux
    have ab : -(d * (|τ e| * |∑ i, S.F.P e i * D i.succ τ e|)) ≤ τ e * (S.Y e - Ym) * (∑ i, S.F.P e i * D i.succ τ e) := by
      have a : |τ e * (S.Y e - Ym) * (∑ i, S.F.P e i * D i.succ τ e)| ≤ d * (|τ e| * |∑ i, S.F.P e i * D i.succ τ e|) := by
        rw [abs_mul, abs_mul]
        have : |S.Y e - Ym| ≤ d := abs_le.2 ⟨by linarith [m2 e he], by linarith [m1 e he]⟩
        have := mul_le_mul_of_nonneg_right this (mul_nonneg (abs_nonneg (τ e)) (abs_nonneg (∑ i, S.F.P e i * D i.succ τ e))); linarith
      linarith [(abs_le.1 a).1]
    have nn : -(calm K A t S * d * τ e ^ 2) ≤ S.F.nu e * ((τ e * τ e) * (S.Y e - Ym)) := by
      rw [nu_num oJ hA hK M ht he]
      have := mul_le_mul_of_nonneg_left (m2 e he) (mul_nonneg nu0 (sq_nonneg (τ e))); linarith
    rw [s1]
    generalize ∑ i, S.F.P e i * D i.succ τ e = g at *
    generalize bil (S.q e) (fun i => D i.succ τ e) (fun i => D i.succ τ e) = u at *
    generalize S.F.nu e * ((τ e * τ e) * (S.Y e - Ym)) = z at *
    have g0 : 0 ≤ 64 * Real.pi * w.c.G := by positivity
    have ab' := mul_le_mul_of_nonneg_left ab (by positivity : 0 ≤ 128 * Real.pi * w.c.G)
    have nn' := mul_le_mul_of_nonneg_left nn g0
    have dv : 128 * d ^ 2 * B ^ 2 / lo = 2 * (64 * d ^ 2 * B ^ 2 / lo) := by ring
    rw [dv]
    generalize 64 * d ^ 2 * B ^ 2 / lo = b at *
    have fin : 64 * Real.pi * w.c.G * (S.N e * S.p e * S.pull w e * τ e ^ 2) ≤ 64 * Real.pi * w.c.G * (2 * τ e * (S.Y e - Ym) * g + τ e ^ 2 * (S.N e * S.p e * S.pull w e) + z)
        + 2 * (S.N e * u) + (2 * b + 64 * Real.pi * w.c.G * calm K A t S * d) * τ e ^ 2 + 32 * Real.pi * w.c.G * (S.N e * S.p e * S.pull w e * τ e ^ 2) := by linarith
    have := mul_le_mul_of_nonneg_left fin (r0 e he).le
    linarith
  have fnu := (tnu M ht).fn; have dφ := fun i : Fin 3 => Tφ.dfn i.succ
  have fb : Fn A t fun e => bil (S.q e) (fun i => D i.succ τ e) fun i => D i.succ τ e := by unfold bil; fn
  have s := SFle (A := A) (t := t) (by fn) (by fn) at1
  rw [SFadd (by fn) (by fn), SFadd (by fn) (by fn), SFadd (by fn) (by fn), Sum_mul, Sum_mul, Sum_mul, Sum_mul, Sum_mul] at s
  have c1 := mul_le_mul_of_nonneg_left c0 (by positivity : 0 ≤ 64 * Real.pi * w.c.G)
  linarith
end one
end LCC13
