import LCC4_Sing
import LCC4_Ode
import LCC4_Text
/-! R3: such waves exist, for every start. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC4
open LCC1 LCC2 LCC3

section
variable {k : ℕ} {T : Set ℝ} {q : Space} {a nu mu : ℝ → ℝ} {h : Fin k → ℝ → ℝ} {w : Law} {M m f : Fin k → ℝ}

/-- the one potential -/
noncomputable def pot (g : ℝ) (M : Fin k → ℝ) (q : Space) (a : ℝ → ℝ) (h : Fin k → ℝ → ℝ) (t : ℝ) : ℝ := -(4 * Real.pi * g * ((∑ j, M j) / a t ^ 3) * a t ^ 2 * pull g (∑ j, M j) q a (mean M h) t / ‖q‖ ^ 2)
/-- the flow of all matter -/
noncomputable def runs (M : Fin k → ℝ) (q : Space) (a : ℝ → ℝ) (h : Fin k → ℝ → ℝ) (t : ℝ) : ℝ := a t ^ 2 * deriv (mean M h) t / ‖q‖ ^ 2
/-- the shift that lam asks for -/
noncomputable def shy (w : Law) (M : Fin k → ℝ) (q : Space) (a : ℝ → ℝ) (h : Fin k → ℝ → ℝ) (t : ℝ) : ℝ := if w.lam = 0 then 0 else
  2 * a t ^ 2 / (w.lam * ‖q‖ ^ 2) * ((1 + 3 * w.lam / 2) * (deriv (pot w.c.G M q a h) t + hub a t * pot w.c.G M q a h t) + 4 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3) * runs M q a h t)

lemma made (hO : IsOpen T) (ca : Cn T a) (pa : ∀ t ∈ T, 0 < a t) (hq : q ≠ 0) (A0 : 0 < ∑ j, M j) (hE : Expands w M m f T (fun _ => 1) a (fun _ => 0) nu (fun _ => 0) mu) (ch : ∀ j, Cn T (h j))
    (gr : ∀ j, ∀ t ∈ T, deriv (deriv (h j)) t + 2 * hub a t * deriv (h j) t = 4 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3) * pull w.c.G (∑ j, M j) q a (mean M h) t) :
    ∃ al be ga : ℝ → ℝ, Cn T al ∧ Cn T be ∧ Cn T ga ∧ Tones w M T q a al be ga h := by
  have g := w.c.hG
  have pi := Real.pi_pos
  have np : 0 < ‖q‖ := norm_pos_iff.2 hq
  have n := np.ne'
  have cHu : Cn T (hub a) := fun t ht => (ca.d t ht).div (ca t ht) (pa t ht).ne'
  have cm : Cn T (mean M h) := fun t ht => (ContDiffAt.sum fun j _ => contDiffAt_const.mul (ch j t ht)).div_const _
  have c3 : Cn T fun t => (∑ j, M j) / a t ^ 3 := fun t ht => contDiffAt_const.div ((ca t ht).pow 3) (pow_pos (pa t ht) 3).ne'
  have k0 : ∀ t ∈ T, 0 < 1 + wide w.c.G (∑ j, M j) q a t := fun t ht => by have p := pa t ht; unfold wide; positivity
  have cpu : Cn T (pull w.c.G (∑ j, M j) q a (mean M h)) := fun t ht =>
    ((cm t ht).sub ((((contDiffAt_const.mul (cHu t ht)).mul ((ca t ht).pow 2)).mul (cm.d t ht)).div_const _)).div (contDiffAt_const.add (((contDiffAt_const.mul (c3 t ht)).mul ((ca t ht).pow 2)).div_const _)) (k0 t ht).ne'
  have cp : Cn T (pot w.c.G M q a h) := fun t ht => ((((contDiffAt_const.mul (c3 t ht)).mul ((ca t ht).pow 2)).mul (cpu t ht)).div_const _).neg
  have cr : Cn T (runs M q a h) := fun t ht => (((ca t ht).pow 2).mul (cm.d t ht)).div_const _
  have cb : Cn T (shy w M q a h) := fun t ht => by
    by_cases l : w.lam = 0
    · have : shy w M q a h = fun _ => 0 := by funext t; simp [shy, l]
      rw [this]; exact contDiffAt_const
    · have : shy w M q a h = fun t => 2 * a t ^ 2 / (w.lam * ‖q‖ ^ 2) * ((1 + 3 * w.lam / 2) * (deriv (pot w.c.G M q a h) t + hub a t * pot w.c.G M q a h t) + 4 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3) * runs M q a h t) := by
        funext t; simp [shy, l]
      rw [this]
      exact ((contDiffAt_const.mul ((ca t ht).pow 2)).div_const _).mul ((contDiffAt_const.mul ((cp.d t ht).add ((cHu t ht).mul (cp t ht)))).add ((contDiffAt_const.mul (c3 t ht)).mul (cr t ht)))
  -- the mean obeys the same law
  have md : ∀ s ∈ T, deriv (mean M h) s = (∑ j, M j * deriv (h j) s) / ∑ j, M j := fun s hs => ((HasDerivAt.fun_sum fun j _ => ((ch j).sl s hs).const_mul (M j)).div_const _).deriv
  have mg : Grows w.c.G (∑ j, M j) q T a (mean M h) := fun t ht => by
    have e : deriv (mean M h) =ᶠ[𝓝 t] fun s => (∑ j, M j * deriv (h j) s) / ∑ j, M j := by filter_upwards [hO.mem_nhds ht] with s hs using md s hs
    have e2 : deriv (deriv (mean M h)) t = (∑ j, M j * deriv (deriv (h j)) t) / ∑ j, M j := by
      rw [e.deriv_eq]; exact ((HasDerivAt.fun_sum fun j _ => ((ch j).d.sl t ht).const_mul (M j)).div_const _).deriv
    rw [e2, md t ht]
    have s : ∑ j, M j * deriv (deriv (h j)) t = (∑ j, M j) * (4 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3) * pull w.c.G (∑ j, M j) q a (mean M h) t) - 2 * hub a t * ∑ j, M j * deriv (h j) t := by
      rw [Finset.sum_mul, Finset.mul_sum, ← Finset.sum_sub_distrib]
      exact Finset.sum_congr rfl fun j _ => by rw [← gr j t ht]; ring
    rw [s]; field_simp; ring
  -- what the shift is for
  have key : ∀ t ∈ T, w.lam * (‖q‖ ^ 2 * shy w M q a h t) / a t ^ 2 = (2 + 3 * w.lam) * (deriv (pot w.c.G M q a h) t + hub a t * pot w.c.G M q a h t) + 8 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3) * runs M q a h t := fun t ht => by
    have p := pa t ht
    by_cases l : w.lam = 0
    · have d := pull_slope l hO ca pa hE A0 hq cm mg t ht
      have e : pot w.c.G M q a h =ᶠ[𝓝 t] fun t => -(4 * Real.pi * w.c.G * (∑ j, M j) / ‖q‖ ^ 2) * ((a t)⁻¹ * pull w.c.G (∑ j, M j) q a (mean M h) t) := by
        filter_upwards [hO.mem_nhds ht] with s hs
        have := pa s hs
        unfold pot; field_simp
      rw [e.deriv_eq, ((((ca.sl t ht).fun_inv p.ne').fun_mul d).const_mul (-(4 * Real.pi * w.c.G * (∑ j, M j) / ‖q‖ ^ 2))).deriv, l]
      unfold pot runs hub; field_simp; ring
    · simp only [shy, l, ite_false]; field_simp; ring
  have H1 : ∀ t ∈ T, (1 + 3 * w.lam / 2) * deriv (hub a) t = -(4 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3)) := fun t ht => by
    have e := hE.second t ht
    have r : rate (fun _ => 1) a = hub a := by funext t; simp [rate, hub]
    rwa [r, div_one] at e
  refine ⟨fun t => pot w.c.G M q a h t - deriv (shy w M q a h) t, shy w M q a h, fun t => -pot w.c.G M q a h t - hub a t * shy w M q a h t, fun t ht => (cp t ht).sub (cb.d t ht), cb, fun t ht => (cp t ht).neg.sub ((cHu t ht).mul (cb t ht)), ?_⟩
  have gd : ∀ t ∈ T, deriv (fun t => -pot w.c.G M q a h t - hub a t * shy w M q a h t) t = -deriv (pot w.c.G M q a h) t - (deriv (hub a) t * shy w M q a h t + hub a t * deriv (shy w M q a h) t) := fun t ht =>
    ((cp.sl t ht).fun_neg.fun_sub ((cHu.sl t ht).fun_mul (cb.sl t ht))).deriv
  have s2 : ∀ t ∈ T, ∑ j, M j * flo q a (shy w M q a h) (h j) t = (∑ j, M j) * (shy w M q a h t + runs M q a h t) := fun t ht => by
    have : ∀ j, M j * flo q a (shy w M q a h) (h j) t = M j * shy w M q a h t + M j * deriv (h j) t * (a t ^ 2 / ‖q‖ ^ 2) := fun j => by unfold flo; ring
    simp only [this, Finset.sum_add_distrib, ← Finset.sum_mul]
    unfold runs; rw [md t ht]; field_simp
  have sh : ∀ t ∈ T, theta w.lam q a (fun t => pot w.c.G M q a h t - deriv (shy w M q a h) t) (shy w M q a h) (fun t => -pot w.c.G M q a h t - hub a t * shy w M q a h t) t = 8 * Real.pi * w.c.G * (∑ j, M j * flo q a (shy w M q a h) (h j) t) / a t ^ 3 := fun t ht => by
    unfold theta
    rw [gd t ht, key t ht, s2 t ht]
    linear_combination (-2 * shy w M q a h t) * H1 t ht
  constructor
  · intro t ht
    have p := pa t ht
    have x := sh t ht
    have kp := k0 t ht
    unfold theta at x
    rw [s2 t ht] at x
    have s1 : ∑ j, M j * h j t = (∑ j, M j) * mean M h t := by unfold mean; field_simp
    have y : pull w.c.G (∑ j, M j) q a (mean M h) t * (1 + wide w.c.G (∑ j, M j) q a t) = mean M h t - 3 * hub a t * runs M q a h t := by unfold pull runs; field_simp
    have P : ‖q‖ ^ 2 * pot w.c.G M q a h t = -(4 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3) * a t ^ 2 * pull w.c.G (∑ j, M j) q a (mean M h) t) := by unfold pot; field_simp
    -- Poisson's equation with everything in it
    have z : ‖q‖ ^ 2 * pot w.c.G M q a h t / a t ^ 2 = -(4 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3) * (mean M h t - 3 * hub a t * runs M q a h t + 3 * pot w.c.G M q a h t)) := by
      rw [← y]
      have : pot w.c.G M q a h t = -(4 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3) * a t ^ 2 * pull w.c.G (∑ j, M j) q a (mean M h) t) / ‖q‖ ^ 2 := by rw [← P]; field_simp
      rw [this]; unfold wide; field_simp; ring
    rw [s1]
    beta_reduce at x ⊢
    linear_combination 3 / 2 * hub a t * x - z
  · exact sh
  · intro t ht; unfold sig; ring
  · intro t ht j
    have p := pa t ht
    have d := (cb.sl t ht).fun_add ((((ca.sl t ht).fun_pow 2).fun_mul ((ch j).d.sl t ht)).div_const (‖q‖ ^ 2))
    refine d.deriv.trans ?_
    have y := gr j t ht
    have ha : deriv a t = hub a t * a t := by unfold hub; field_simp
    have z : a t ^ 2 * deriv (deriv (h j)) t = -(‖q‖ ^ 2 * pot w.c.G M q a h t) - 2 * hub a t * a t ^ 2 * deriv (h j) t := by
      have : ‖q‖ ^ 2 * pot w.c.G M q a h t = -(4 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3) * a t ^ 2 * pull w.c.G (∑ j, M j) q a (mean M h) t) := by unfold pot; field_simp
      rw [this]; linear_combination a t ^ 2 * y
    rw [z, ha]; push_cast; field_simp; ring

lemma ex_mono {T' : Set ℝ} (s : T' ⊆ T) (hE : Expands w M m f T (fun _ => 1) a (fun _ => 0) nu (fun _ => 0) mu) : Expands w M m f T' (fun _ => 1) a (fun _ => 0) nu (fun _ => 0) mu :=
  ⟨fun t h => hE.y t (s h), fun t h => hE.kap t (s h), fun t h => hE.nu t (s h), fun t h => hE.mu t (s h), fun t h => hE.first t (s h), fun t h => hE.second t (s h)⟩
end

theorem r3 : R3 := by
  intro k w M m f T a nu mu q h0 h1 t0 hO hT pa hthr hk hM hE hq ht
  have A0 := sum_pos' hk hM
  obtain ⟨r, r0, sub, h, ch, st, gr⟩ := heights w.c.hG A0 hq hO hT pa h0 h1 ht
  have ca' : Cn (Ioo (t0 - r) (t0 + r)) a := fun t h => hT t (sub h)
  have pa' : ∀ t ∈ Ioo (t0 - r) (t0 + r), 0 < a t := fun t h => pa t (sub h)
  have hE' := ex_mono sub hE
  obtain ⟨al, be, ga, cA, cB, cC, X⟩ := made isOpen_Ioo ca' pa' hq A0 hE' ch gr
  have co : ∀ (q : ℝ) (φ : ℝ → ℝ), (∀ t ∈ T, φ t = q / a t ^ 3) → Cn (Ioo (t0 - r) (t0 + r)) φ := fun q φ h s hs => by
    have : ContDiffAt ℝ ∞ (fun t => q / a t ^ 3) s := contDiffAt_const.div ((ca' s hs).pow 3) (pow_pos (pa' s hs) 3).ne'
    refine this.congr_of_eventuallyEq ?_
    filter_upwards [hO.mem_nhds (sub hs)] with t ht using h t ht
  have cn := co _ _ hE.nu
  have cm := co _ _ hE.mu
  have S : Smooth (Ioo (t0 - r) (t0 + r)) (song m f q a nu mu al be ga h) := song_smooth hq ca' pa' cA cB cC ch cn cm
  have W : Wv (Ioo (t0 - r) (t0 + r)) q a al be ga h (song m f q a nu mu al be ga h) := ⟨isOpen_Ioo, hq, ca', pa', cA, cB, cC, ch, song_wave⟩
  exact ⟨r, r0, sub, song m f q a nu mu al be ga h, al, be, ga, h, S, song_wave, (r1 k w M m f _ a nu mu _ isOpen_Ioo ca' pa' hthr hM hE' S).2 (sings W X cn cm), st⟩
end LCC4
