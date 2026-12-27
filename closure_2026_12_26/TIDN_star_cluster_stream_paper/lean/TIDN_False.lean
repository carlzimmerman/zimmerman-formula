/-
TIDN_False: statements like those of the other files with one sign, factor or condition changed are FALSE. They guard against slips. That the true ones are not empty is shown by four examples: `held_is_not_empty`, `law_keeps_250_is_not_empty`, `thins_is_not_empty`, `a_cluster_in_balance`.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* are FITTED.
-/
import Mathlib
import TIDN_Tide
import TIDN_Law
import TIDN_Seen
import TIDN_Shape
import TIDN_Mond
open Real Filter Topology Set MeasureTheory
namespace TIDN
noncomputable section

/-- the squeeze is 4 pi G rho MINUS 2(A^2-B^2). (Around a point of mass, where nothing is spread out, this gives a squeeze of the wrong sign.) -/
theorem false_minus_in_the_squeeze : ¬ ∀ (V : ℝ → ℝ) (R0 V' nu2 fourPiGrho : ℝ), 0 < R0 → HasDerivAt V V' R0 → deriv (fun R => R * (V R ^ 2 / R)) R0 / R0 + nu2 = fourPiGrho →
    nu2 = fourPiGrho - 2 * (oortA (V R0) V' R0 ^ 2 - oortB (V R0) V' R0 ^ 2) := by
  intro h
  have hV : HasDerivAt (fun R : ℝ => 1 / √R) (-(1 / 2) : ℝ) 1 := by
    have := (Real.hasDerivAt_sqrt (one_ne_zero)).fun_inv (by simp : √(1 : ℝ) ≠ 0)
    have e : (fun R : ℝ => 1 / √R) = fun R => (√R)⁻¹ := by funext R; rw [one_div]
    rw [e]
    refine this.congr_deriv ?_
    norm_num
  have d : deriv (fun R : ℝ => R * ((1 / √R) ^ 2 / R)) 1 = -1 := by
    have e : (fun R : ℝ => R * ((1 / √R) ^ 2 / R)) =ᶠ[𝓝 1] fun R => R⁻¹ := by
      filter_upwards [lt_mem_nhds one_pos] with R hR
      rw [div_pow, Real.sq_sqrt (le_of_lt hR)]
      have : R ≠ 0 := ne_of_gt hR
      field_simp
    rw [e.deriv_eq, (hasDerivAt_inv one_ne_zero).deriv]; norm_num
  have k := h _ 1 _ 1 0 one_pos hV (by rw [d]; norm_num)
  unfold oortA oortB at k
  norm_num at k

/-- a tide that also pulls outward along the turning -/
theorem false_stretch_along_the_turning : ¬ ∀ (V : ℝ → ℝ) (R0 V' : ℝ), 0 < R0 → HasDerivAt V V' R0 →
    HasFDerivAt (tide V R0) (((4 * oortA (V R0) V' R0 * (oortA (V R0) V' R0 - oortB (V R0) V' R0)) • ContinuousLinearMap.fst ℝ ℝ ℝ).prod
      ((4 * oortA (V R0) V' R0 * (oortA (V R0) V' R0 - oortB (V R0) V' R0)) • ContinuousLinearMap.snd ℝ ℝ ℝ)) (0, 0) := by
  intro h
  have hV : HasDerivAt (fun _ : ℝ => (1 : ℝ)) 0 1 := hasDerivAt_const 1 1
  have e := (h _ 1 0 one_pos hV).unique (stretch one_pos hV)
  have := congrArg (fun f => (f (0, 1)).2) e
  unfold oortA oortB at this
  norm_num at this

/-- the energy of the door is the depth of the cluster's own pull there, without the tide's share. (Refuted by a star in the tide alone, with no cluster.) -/
theorem false_door_energy_without_the_tide : ¬ ∀ (k P x y z u v w : ℝ → ℝ), Path 1 0 0 k x y z u v w → (∀ t, HasDerivAt P (k (x t ^ 2 + y t ^ 2 + z t ^ 2) / 2) (x t ^ 2 + y t ^ 2 + z t ^ 2)) →
    x 0 ^ 2 + y 0 ^ 2 + z 0 ^ 2 < 2 ^ 2 → energy 1 0 P x y z u v w 0 < P (2 ^ 2) → ∀ t, x t ^ 2 + y t ^ 2 + z t ^ 2 < 2 ^ 2 := by
  intro h
  have p : Path 1 0 0 (fun _ => 0) cosh (fun _ => 0) (fun _ => 0) sinh (fun _ => 0) (fun _ => 0) := by
    constructor <;> intro t
    · exact Real.hasDerivAt_cosh t
    · exact hasDerivAt_const t (0 : ℝ)
    · exact hasDerivAt_const t (0 : ℝ)
    · exact (Real.hasDerivAt_sinh t).congr_deriv (by ring)
    · exact (hasDerivAt_const t (0 : ℝ)).congr_deriv (by ring)
    · exact (hasDerivAt_const t (0 : ℝ)).congr_deriv (by ring)
  have := h _ (fun _ => 0) _ _ _ _ _ _ p (fun t => (hasDerivAt_const _ (0 : ℝ)).congr_deriv (by ring)) (by norm_num) (by unfold energy; norm_num) 2
  have e : (2.7 : ℝ) < exp 1 := lt_trans (by norm_num) Real.exp_one_gt_d9
  have e2 : exp 2 = exp 1 * exp 1 := by rw [← Real.exp_add]; norm_num
  have c : cosh 2 = (exp 2 + exp (-2)) / 2 := Real.cosh_eq 2
  have q := Real.exp_pos (-2 : ℝ)
  have : 2 < cosh 2 := by rw [c]; nlinarith
  nlinarith

/-- the door stands at the tidal radius under the galaxies' law too -/
theorem false_laws_door_at_newtons : ¬ ∀ a0 GM T rN : ℝ, 0 < a0 → 0 < GM → 0 < T → IsTidalRadius GM T rN → Law a0 (GM / rN ^ 2) (T * rN) := by
  intro h
  have t : IsTidalRadius 1 1 1 := ⟨one_pos, by norm_num⟩
  have l := (law_at_least one_pos (by norm_num) (h 1 1 1 1 one_pos one_pos one_pos t)).2
  norm_num at l

/-- the last surface is half as long along the turning as along the line to the centre -/
theorem false_last_surface_half : ¬ ∀ GM T rN : ℝ, 0 < GM → IsTidalRadius GM T rN → PN GM ((rN / 2) ^ 2) = PN GM (rN ^ 2) - T * rN ^ 2 / 2 := by
  intro h
  have := ((last_surface one_pos ⟨one_pos, by norm_num⟩).1 (1 / 2) (by norm_num)).1 (h 1 1 1 one_pos ⟨one_pos, by norm_num⟩)
  norm_num at this

/-- two stars that move apart -/
def pair (a : Fin 2) : ℝ := if a = 0 then -1 else 1
theorem mid_pair (c : ℝ) : mid Finset.univ (fun i => c * pair i) = 0 := by simp [mid, pair]
theorem together_pair (c d : ℝ) : together Finset.univ (fun i => c * pair i) (fun i => d * pair i) = 2 * c * d := by
  unfold together; rw [mid_pair, mid_pair]; simp [pair]; ring

/-- the slope is the growth of the SQUARE of the size -/
theorem false_growth_of_the_square : ¬ ∀ (S : Finset (Fin 2)) (l v : Fin 2 → ℝ → ℝ) (t : ℝ), (∀ i ∈ S, HasDerivAt (l i) (v i t) t) → 0 < together S (fun i => l i t) (fun i => l i t) →
    HasDerivAt (fun t => log (together S (fun i => l i t) (fun i => l i t))) (lineSlope S (fun i => l i t) (fun i => v i t)) t := by
  intro h
  have hl : ∀ i ∈ (Finset.univ : Finset (Fin 2)), HasDerivAt (fun t => exp t * pair i) (exp 0 * pair i) 0 := fun i _ => (Real.hasDerivAt_exp 0).mul_const _
  have pos : 0 < together Finset.univ (fun i => exp 0 * pair i) (fun i => exp 0 * pair i) := by rw [together_pair]; norm_num
  have a := h Finset.univ (fun i t => exp t * pair i) (fun i t => exp t * pair i) 0 hl pos
  have b := slope_is_growth (l := fun i t => exp t * pair i) (v := fun i t => exp t * pair i) (t := 0) hl pos
  have s : lineSlope Finset.univ (fun i => exp 0 * pair i) (fun i => exp 0 * pair i) = 1 := by unfold lineSlope; exact div_self pos.ne'
  rw [s] at a b
  have c := b.const_mul 2
  have e : (fun t : ℝ => 2 * log √(together Finset.univ (fun i => exp t * pair i) (fun i => exp t * pair i))) = fun t => log (together Finset.univ (fun i => exp t * pair i) (fun i => exp t * pair i)) := by
    funext t
    rw [Real.log_sqrt (by rw [together_pair]; positivity)]; ring
  rw [e] at c
  have := a.unique c
  norm_num at this

/-- the slope is the same against the fixed sky as in the turning frame. (Refuted by two stars at rest in the turning frame, on a line that leans.) -/
theorem false_the_frame_does_not_matter : ¬ ∀ (S : Finset (Fin 2)) (x y u v : Fin 2 → ℝ) (W f : ℝ),
    lineSlope S (fun i => x i * cos f + y i * sin f) (fun i => (u i - W * y i) * cos f + (v i + W * x i) * sin f) = lineSlope S (fun i => x i * cos f + y i * sin f) (fun i => u i * cos f + v i * sin f) := by
  intro h
  have k := h Finset.univ (fun i => 1 * pair i) (fun i => -1 * pair i) (fun _ => 0) (fun _ => 0) 1 0
  have e1 : (fun i => (1 * pair i) * cos 0 + (-1 * pair i) * sin 0) = fun i => 1 * pair i := by funext i; simp
  have e2 : (fun i => (0 - 1 * (-1 * pair i)) * cos 0 + (0 + 1 * (1 * pair i)) * sin 0) = fun i => 1 * pair i := by funext i; simp
  have e3 : (fun _ : Fin 2 => (0 : ℝ) * cos 0 + 0 * sin 0) = fun i => 0 * pair i := by funext i; simp
  rw [e1, e2, e3] at k
  unfold lineSlope at k
  rw [together_pair, together_pair] at k
  norm_num at k

/-- field stars add a slope that goes as cos 2f, along the line to the centre -/
theorem false_field_stars_along_the_line : ¬ ∀ A B f s : ℝ, (-(A - B) * (s * sin f)) * cos f + (-(A + B) * (s * cos f)) * sin f = s * (-A * cos (2 * f)) := by
  intro h
  have := h 1 0 0 1
  norm_num at this

/-- the plain mean of cos 2a over a ring drawn out by q is (q-1)/2 -/
theorem false_ring_half : ¬ ∀ q : ℝ, 0 < q → (2 * π)⁻¹ * ∫ t in (0 : ℝ)..2 * π, cos2a q t = (q - 1) / 2 := by
  intro h
  have := h 3 (by norm_num)
  rw [mean_cos2a (by norm_num)] at this
  norm_num at this

/-- Q is above zero for every ring that is not round -/
theorem false_Q_without_direction : ¬ ∀ q : ℝ, 0 < q → q ≠ 1 → 0 < ringQ q := by
  intro h
  have := (Q_tells (q := 1 / 2) (by norm_num)).1.1 (h (1 / 2) (by norm_num) (by norm_num))
  norm_num at this

/-- what is left of MOND inside a small cluster is round -/
theorem false_a_round_pull : ¬ ∀ GM mue L x y z : ℝ, 0 < 1 + L → x ≠ 0 ∨ y ≠ 0 ∨ z ≠ 0 →
    (1 + L) * dx (dx (depthBM GM mue 0)) x y z + dy (dy (depthBM GM mue 0)) x y z + dz (dz (depthBM GM mue 0)) x y z = 0 := by
  intro h
  have off : (1 : ℝ) ≠ 0 ∨ (0 : ℝ) ≠ 0 ∨ (0 : ℝ) ≠ 0 := Or.inl one_ne_zero
  have a := h 1 1 1 1 0 0 (by norm_num) off
  have b := depthBM_solves (GM := 1) (mue := 1) (L := 0) (by norm_num) off
  have X : dx (dx (depthBM 1 1 0)) 1 0 0 = -2 := by
    have := root_twice (a := 1) (b := 0) (t := 1) (-1) (by norm_num)
    have e : ∀ s : ℝ, depthBM 1 1 0 s 0 0 = -1 * (1 / √(1 * s ^ 2 + 0)) := fun s => by unfold depthBM; norm_num
    unfold dx
    simp only [e]
    rw [this]; norm_num
  rw [X] at a b
  linarith

/-- a cluster in balance in the uneven pull is drawn out by 1 + L, not by its root. (Refuted with Plummer's cluster and L = 1, at its middle.) -/
theorem false_drawn_out_by_one_plus_L : ¬ ∀ (GN L mue : ℝ) (rho psi p : ℝ → ℝ → ℝ → ℝ), 0 < 1 + L → 0 < mue → Balance GN 1 0 rho psi p →
    Balance GN mue L (drawnRho (1 + L) rho) (drawnPsi mue (1 + L) psi) (drawnP mue (1 + L) p) := by
  intro h
  have k := (h 1 1 1 plRho plPsi plP (by norm_num) one_pos a_cluster_in_balance.2).source 0 0 0
  obtain ⟨X, Y, Z⟩ := plPsi_twice 0 0 0
  have e : √((0 : ℝ) ^ 2 + (0 ^ 2 + 0 ^ 2 + 1)) = 1 := by norm_num
  rw [e] at X Y Z
  unfold drawnPsi drawnRho at k
  rw [scaled_xx, scaled_yy, scaled_zz, mul_zero, X, Y, Z] at k
  have r : plRho 0 0 0 = 3 / (4 * π) := by unfold plRho; rw [e]; norm_num
  rw [r] at k
  have hp := Real.pi_pos
  field_simp at k
  norm_num at k

/-- in Milgrom's second theory the pull across is 1 + K times the pull along, not 1 + K/2 -/
theorem false_whole_K : ¬ ∀ GM nue K r : ℝ, 0 < r → dy (depthM GM nue K) 0 r 0 = nue * GM / r ^ 2 * (1 + K) := by
  intro h
  have := h 1 1 1 1 one_pos
  rw [(pulls_M one_pos).2.1] at this
  norm_num at this

/-- through a plane go nue (1 + K/2) times 2 pi GM of the lines of the second theory's pull, not nue (1 + K) times as many -/
theorem false_half_K_through_the_plane : ¬ ∀ GM nue K c : ℝ, 0 < c → ∫ r in Ioi (0 : ℝ), 2 * π * r * dx (depthM GM nue K) c r 0 = nue * (1 + K / 2) * (2 * π * GM) := by
  intro h
  have := h 1 1 1 1 one_pos
  rw [(depthM_mass one_pos).1] at this
  norm_num at this

end
end TIDN
