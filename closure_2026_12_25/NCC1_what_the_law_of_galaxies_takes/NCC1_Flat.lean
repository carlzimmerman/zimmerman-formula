import NCC1_Build
import NCC1_Stars
import NCC1_Model
/-! G8: an exact galaxy with a flat curve. -/
open MeasureTheory Set Filter Topology
namespace NCC1

/-- numbers of the flat galaxy: W = V^2, T = a0 r, h = 2 r^2 e -/
lemma flat_alg {W T h z : ℝ} (W0 : 0 < W) (W1 : W ≤ 1 / 16) (h0 : 0 ≤ h) (h1 : h ≤ 2 * W ^ 2) (z0 : 0 ≤ z) (zz : z ^ 2 = 1 + W ^ 2 - h) (T2 : T ^ 2 ≤ W / 4) :
    1 - W ^ 2 ≤ z ∧ z ≤ 1 + W ^ 2 ∧ W < z - W ∧ 239 / 256 ≤ z - W ∧ z - W ≤ 1 ∧ T ^ 2 < W * z := by
  have w2 : W ^ 2 ≤ W / 16 := by have := mul_nonneg W0.le (sub_nonneg.2 W1); nlinarith
  have w20 : 0 < W ^ 2 := by positivity
  have a1 : 1 - W ^ 2 ≤ z := le_of_sq (by rw [zz]; nlinarith) z0
  have a2 : z ≤ 1 + W ^ 2 := le_of_sq (by rw [zz]; nlinarith) (by linarith)
  refine ⟨a1, a2, by linarith, by linarith, by linarith, ?_⟩
  have : W * (1 / 2) ≤ W * z := mul_le_mul_of_nonneg_left (by linarith) W0.le
  linarith

section
variable {a0 V : ℝ} (ha : 0 < a0) (hV : 0 < V) (hV1 : V ≤ 1 / 4)
include ha hV

lemma flat_push {r : ℝ} (r0 : 0 < r) : a0 * (V ^ 2 / r) / (a0 + V ^ 2 / r) = a0 * V ^ 2 / (a0 * r + V ^ 2) := by
  field_simp

lemma flat_slopes {r : ℝ} (r0 : 0 < r) : deriv (fun r : ℝ => V ^ 2 / r) r = -(V ^ 2 / r ^ 2) ∧ deriv (fun r : ℝ => a0 * (V ^ 2 / r) / (a0 + V ^ 2 / r)) r = -(a0 ^ 2 * V ^ 2 / (a0 * r + V ^ 2) ^ 2) := by
  have r1 := r0.ne'
  constructor
  · rw [((hasDerivAt_const r (V ^ 2)).fun_div (hasDerivAt_id' r) r1).deriv]; ring
  · have e : (fun r : ℝ => a0 * (V ^ 2 / r) / (a0 + V ^ 2 / r)) =ᶠ[𝓝 r] fun r => a0 * V ^ 2 / (a0 * r + V ^ 2) := by
      filter_upwards [isOpen_Ioi.mem_nhds r0] with s hs using flat_push ha hV hs
    have d0 : a0 * r + V ^ 2 ≠ 0 := by positivity
    rw [e.deriv_eq, ((hasDerivAt_const r (a0 * V ^ 2)).fun_div (((hasDerivAt_id' r).const_mul a0).add_const (V ^ 2)) d0).deriv]
    ring

include hV1
theorem flat_galaxy {G : ℝ} (hG : 0 < G) : ∃ B : Body, Galaxy G (fun s => a0 * s / (a0 + s)) (V / (2 * a0)) B ∧
    ∀ r ∈ Ioo 0 (V / (2 * a0)), B.pull r = V ^ 2 / r ∧ B.E r = V ^ 2 / r ∧ B.u r = 0 ∧ 0 < B.rc r ∧ 0 < B.rs r ∧ abs (B.v r ^ 2 - V ^ 2) ≤ 2 * V ^ 4 ∧ abs (G * B.stars r - V ^ 4 * r / (a0 * r + V ^ 2)) ≤ 6 * V ^ 4 * r := by
  have p0 := Real.pi_pos
  have hQ := model_fluid ha
  have R0 : 0 < V / (2 * a0) := by positivity
  have W0 : 0 < V ^ 2 := by positivity
  have W1 : V ^ 2 ≤ 1 / 16 := by calc V ^ 2 ≤ (1 / 4) ^ 2 := pow_le_pow_left₀ hV.le hV1 2
    _ = 1 / 16 := by norm_num
  set R := V / (2 * a0) with hR
  set Q : ℝ → ℝ := fun s => a0 * s / (a0 + s) with hQd
  set g : ℝ → ℝ := fun r => V ^ 2 / r with hgd
  have gp : ∀ r ∈ Ioo 0 R, 0 < g r := fun r hr => div_pos W0 hr.1
  have hg : ContDiffOn ℝ 1 g (Ioo 0 R) := contDiffOn_const.div contDiffOn_id fun r hr => hr.1.ne'
  have hq : ContDiffOn ℝ 1 (fun r => Q (g r)) (Ioo 0 R) := (contDiffOn_const.mul hg).div (contDiffOn_const.add hg) fun r hr => (add_pos ha (gp r hr)).ne'
  have qq : ∀ r ∈ Ioo 0 R, Q (g r) = a0 * V ^ 2 / (a0 * r + V ^ 2) := fun r hr => flat_push ha hV hr.1
  have rg : ∀ r ∈ Ioo 0 R, r * g r = V ^ 2 := fun r hr => mul_div_cancel₀ _ hr.1.ne'
  have T2 : ∀ r ∈ Ioo 0 R, (a0 * r) ^ 2 ≤ V ^ 2 / 4 := fun r hr => by
    have : a0 * r ≤ V / 2 := by
      calc a0 * r ≤ a0 * (V / (2 * a0)) := mul_le_mul_of_nonneg_left hr.2.le ha.le
        _ = V / 2 := by field_simp
    calc (a0 * r) ^ 2 ≤ (V / 2) ^ 2 := pow_le_pow_left₀ (mul_pos ha hr.1).le this 2
      _ = V ^ 2 / 4 := by ring
  have hb : ∀ r ∈ Ioo 0 R, 0 ≤ 2 * r ^ 2 * en Q (g r) ∧ 2 * r ^ 2 * en Q (g r) ≤ 2 * (V ^ 2) ^ 2 := fun r hr => by
    have r0 := hr.1
    have e := en_range hQ (gp r hr)
    refine ⟨by have := e.1; positivity, ?_⟩
    calc 2 * r ^ 2 * en Q (g r) ≤ 2 * r ^ 2 * (g r * Q (g r)) := mul_le_mul_of_nonneg_left e.2 (by positivity)
      _ ≤ 2 * r ^ 2 * (g r * g r) := by have := (model_less ha (gp r hr)).2.le; have := (gp r hr).le; gcongr
      _ = 2 * (r * g r) ^ 2 := by ring
      _ = _ := by rw [rg r hr]
  -- the numbers at r; z is the root
  have num := fun r (hr : r ∈ Ioo 0 R) => flat_alg (T := a0 * r) (z := √(1 + (r * g r) ^ 2 - 2 * r ^ 2 * en Q (g r))) W0 W1 (hb r hr).1 (hb r hr).2 (Real.sqrt_nonneg _)
    (by rw [Real.sq_sqrt (by rw [rg r hr]; have := (hb r hr).2; nlinarith), rg r hr]) (T2 r hr)
  have zX : ∀ r ∈ Ioo 0 R, √(1 + (r * g r) ^ 2 - 2 * r ^ 2 * en Q (g r)) = shr Q g r + V ^ 2 := fun r hr => by unfold shr; rw [rg r hr]; ring
  have num' : ∀ r ∈ Ioo 0 R, V ^ 2 < shr Q g r ∧ 239 / 256 ≤ shr Q g r ∧ shr Q g r ≤ 1 ∧ 1 - shr Q g r ≤ V ^ 2 + (V ^ 2) ^ 2 ∧ (a0 * r) ^ 2 < V ^ 2 * (shr Q g r + V ^ 2) := fun r hr => by
    have n := num r hr
    rw [zX r hr] at n
    obtain ⟨n1, n2, n3, n4, n5, n6⟩ := n
    exact ⟨by linarith, by linarith, by linarith, by linarith, n6⟩
  have room : ∀ r ∈ Ioo 0 R, r * g r < shr Q g r := fun r hr => by rw [rg r hr]; exact (num' r hr).1
  have dF : ∀ r ∈ Ioo 0 R, deriv (fun r => r ^ 2 * Q (g r)) r = V ^ 2 * ((a0 * r) ^ 2 + 2 * (a0 * r) * V ^ 2) / (a0 * r + V ^ 2) ^ 2 := fun r hr => by
    have r0 := hr.1
    have d0 : a0 * r + V ^ 2 ≠ 0 := by positivity
    rw [(((hasDerivAt_id' r).fun_pow 2).fun_mul (slope_of hq hr)).deriv, qq r hr, (flat_slopes ha hV r0).2]
    field_simp; ring
  have c0 : ∀ r ∈ Ioo 0 R, 0 < deriv (fun r => r ^ 2 * Q (g r)) r := fun r hr => by rw [dF r hr]; have := hr.1; positivity
  have s0 : ∀ r ∈ Ioo 0 R, 0 < lum Q g r := fun r hr => by
    have r0 := hr.1
    obtain ⟨n1, n2, n3, n4, n5⟩ := num' r hr
    have S := shr_slope hQ hg hq gp room hr
    have D0 : 0 < a0 * r + V ^ 2 := by positivity
    have e := (en_range hQ (gp r hr)).1
    rw [lum_eq hQ hg hq gp room hr, dF r hr, rg r hr]
    rw [(flat_slopes ha hV r0).1, (flat_slopes ha hV r0).2, rg r hr] at S
    have z0 : g r = V ^ 2 / r := rfl
    refine mul_pos (by linarith) ?_
    have x0 : 0 < shr Q g r + V ^ 2 := by linarith
    have key : (shr Q g r + V ^ 2) * (V ^ 2 - r * deriv (shr Q g) r - V ^ 2 * ((a0 * r) ^ 2 + 2 * (a0 * r) * V ^ 2) / (a0 * r + V ^ 2) ^ 2) =
        2 * r ^ 2 * en Q (g r) + (V ^ 2) ^ 2 * (V ^ 2 * (shr Q g r + V ^ 2) - (a0 * r) ^ 2) / (a0 * r + V ^ 2) ^ 2 := by
      have S' : (shr Q g r + V ^ 2) * deriv (shr Q g) r = -(2 * r * en Q (g r)) + r ^ 2 * (V ^ 2 / r * (a0 ^ 2 * V ^ 2 / (a0 * r + V ^ 2) ^ 2)) := by
        have e1 : g r + r * -(V ^ 2 / r ^ 2) = 0 := by rw [z0]; field_simp; ring
        rw [e1, z0] at S; rw [z0]
        linear_combination S / 2
      have : (shr Q g r + V ^ 2) * (V ^ 2 - r * deriv (shr Q g) r - V ^ 2 * ((a0 * r) ^ 2 + 2 * (a0 * r) * V ^ 2) / (a0 * r + V ^ 2) ^ 2) =
          (shr Q g r + V ^ 2) * (V ^ 2 - V ^ 2 * ((a0 * r) ^ 2 + 2 * (a0 * r) * V ^ 2) / (a0 * r + V ^ 2) ^ 2) - r * ((shr Q g r + V ^ 2) * deriv (shr Q g) r) := by ring
      rw [this, S']; field_simp; ring
    have pos : 0 < (shr Q g r + V ^ 2) * (V ^ 2 - r * deriv (shr Q g) r - V ^ 2 * ((a0 * r) ^ 2 + 2 * (a0 * r) * V ^ 2) / (a0 * r + V ^ 2) ^ 2) := by
      rw [key]
      have : 0 < V ^ 2 * (shr Q g r + V ^ 2) - (a0 * r) ^ 2 := sub_pos.2 n5
      positivity
    exact (pos_iff_pos_of_mul_pos pos).1 x0
  have near : ∀ᶠ r in 𝓝[>] (0 : ℝ), r ∈ Ioo 0 R := Ioo_mem_nhdsGT R0
  have gal : Galaxy G Q R (made G R Q g) := by
    refine made_galaxy hG R0 hQ hg hq gp room (fun r hr => (c0 r hr).le) (fun r hr => (s0 r hr).le) ?_ ?_
    · refine squeeze_zero' (g := fun r => r) ?_ ?_ (tendsto_id.mono_left nhdsWithin_le_nhds)
      · filter_upwards [near] with r hr
        obtain ⟨n1, n2, n3, _⟩ := num' r hr
        have : shr Q g r ^ 2 ≤ 1 := pow_le_one₀ (by linarith) n3
        exact mul_nonneg hr.1.le (by linarith)
      · filter_upwards [near] with r hr
        exact mul_le_of_le_one_right hr.1.le (by linarith [sq_nonneg (shr Q g r)])
    · refine squeeze_zero' (g := fun r => r ^ 2 * a0) ?_ ?_ ?_
      · filter_upwards [near] with r hr
        exact mul_nonneg (sq_nonneg _) (hQ.nonneg _ (gp r hr))
      · filter_upwards [near] with r hr
        refine mul_le_mul_of_nonneg_left ?_ (sq_nonneg _)
        have := gp r hr
        show a0 * g r / (a0 + g r) ≤ a0
        rw [div_le_iff₀ (by positivity)]; nlinarith
      · have c : Continuous fun r : ℝ => r ^ 2 * a0 := by fun_prop
        have := (c.tendsto 0).mono_left (nhdsWithin_le_nhds (s := Ioi 0))
        simpa using this
  have pl : ∀ r ∈ Ioo 0 R, (made G R Q g).pull r = g r := fun r hr => made_pull R0 hQ hg hq gp room hr
  have rcp : ∀ r ∈ Ioo 0 R, 0 < (made G R Q g).rc r := fun r hr => by
    have r0 := hr.1
    exact div_pos (mul_pos (shr_pos gp room hr) (c0 r hr)) (by positivity)
  have vb : ∀ r ∈ Ioo 0 R, |(made G R Q g).v r ^ 2 - V ^ 2| ≤ 2 * V ^ 4 := fun r hr => by
    obtain ⟨n1, n2, n3, n4, _⟩ := num' r hr
    have x0 := shr_pos gp room hr
    rw [made_v gp room hr, rg r hr]
    have e : V ^ 2 / shr Q g r - V ^ 2 = V ^ 2 * (1 - shr Q g r) / shr Q g r := by field_simp
    have e4 : V ^ 4 = (V ^ 2) ^ 2 := by ring
    rw [e, e4, abs_of_nonneg (div_nonneg (mul_nonneg W0.le (by linarith)) x0.le), div_le_iff₀ x0]
    generalize V ^ 2 = W at *
    calc W * (1 - shr Q g r) ≤ W * (W + W ^ 2) := mul_le_mul_of_nonneg_left n4 W0.le
      _ = W ^ 2 * (1 + W) := by ring
      _ ≤ W ^ 2 * (2 * (239 / 256)) := mul_le_mul_of_nonneg_left (by linarith) (sq_nonneg _)
      _ ≤ W ^ 2 * (2 * shr Q g r) := mul_le_mul_of_nonneg_left (by linarith) (sq_nonneg _)
      _ = _ := by ring
  refine ⟨_, gal, fun r hr => ⟨pl r hr, rfl, rfl, rcp r hr, ?_, vb r hr, ?_⟩⟩
  · have r0 := hr.1
    have x0 := shr_pos gp room hr
    have : r * g r / shr Q g r < 1 := by rw [div_lt_one x0]; exact room r hr
    exact div_pos (mul_pos (by linarith) (s0 r hr)) (by positivity)
  · have r0 := hr.1
    have inn : ∀ s, 0 < s → s ≤ r → s ∈ Ioo 0 R := fun s h1 h2 => ⟨h1, h2.trans_lt hr.2⟩
    have e4 : V ^ 4 = (V ^ 2) ^ 2 := by ring
    have w4 : V ^ 4 ≤ V ^ 2 / 16 := by rw [e4]; nlinarith
    have K := sum_rule hG hQ gal hr (fun s h1 h2 => rcp s (inn s h1 h2)) (fun s h1 h2 => (model_less ha (gp s (inn s h1 h2))).2.le) (w := V ^ 2 + 2 * V ^ 4) (by linarith)
      (fun s h1 h2 => ⟨by linarith [(abs_le.1 (vb s (inn s h1 h2))).2], by show (0 : ℝ) ≤ _; positivity⟩)
    have eE : (made G R Q g).E r = g r := rfl
    rw [pl r hr, eE] at K
    have m : r * (g r - Q (g r)) = V ^ 4 / (a0 * r + V ^ 2) := by
      rw [mul_sub, rg r hr, qq r hr]; field_simp; ring
    rw [m] at K
    have e : G * (made G R Q g).stars r - V ^ 4 * r / (a0 * r + V ^ 2) = r * (G * (made G R Q g).stars r / r - V ^ 4 / (a0 * r + V ^ 2)) := by field_simp
    rw [e, abs_mul, abs_of_pos r0]
    have b : 4 * (V ^ 2 + 2 * V ^ 4) ^ 2 ≤ 6 * V ^ 4 := by
      rw [e4]
      generalize V ^ 2 = W at *
      have : (1 + 2 * W) ^ 2 ≤ 3 / 2 := by nlinarith
      calc 4 * (W + 2 * W ^ 2) ^ 2 = 4 * W ^ 2 * (1 + 2 * W) ^ 2 := by ring
        _ ≤ 4 * W ^ 2 * (3 / 2) := mul_le_mul_of_nonneg_left this (by positivity)
        _ = _ := by ring
    calc r * |G * (made G R Q g).stars r / r - V ^ 4 / (a0 * r + V ^ 2)| ≤ r * (6 * V ^ 4) := mul_le_mul_of_nonneg_left (K.trans b) r0.le
      _ = _ := by ring
end

theorem g8 : G8 := fun _ _ _ hG ha hV hV1 => ⟨model_equal ha, flat_galaxy ha hV hV1 hG⟩
end NCC1
