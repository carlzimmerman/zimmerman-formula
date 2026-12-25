import LCC7_Last
import LCC7_Cells
/-! Beyond the frozen targets, added after an independent reading of the page: the quantity rises strictly; cells may not come back moved or mirrored either; and straight across the push there is no ripple. -/
open Set Filter Topology
namespace LCC7
open LCC1

/-- S3 without "or stays": from one time to a later one the quantity has risen, or all was even and stayed as it was -/
theorem rises {c : Par} {lam : ℝ} {b : Space} {J : Set ℝ} {F : Plane} {L t0 t1 : ℝ} (hJ : IsOpen J) (hl : 0 < lam) (hR : Ripple b J F) (hO : Obeys c lam b J F) (hP : Ring L J F) (h01 : t0 < t1) (hI : Icc t0 t1 ⊆ J) :
    lift L F t0 < lift L F t1 ∨ ∀ t ∈ Icc t0 t1, ∀ z, dt F.T t z = dt F.T t 0 ∧ dz F.y t z = dz F.y t0 0 ∧ theta F t z = theta F t0 0 := by
  have m := lift_mono hJ hl hR hO hP hI
  have l := left_mem_Icc.2 h01.le
  have r := right_mem_Icc.2 h01.le
  rcases (m l r h01.le).lt_or_eq with h | h
  · exact Or.inl h
  · exact Or.inr (still_of_flat hJ hl hR hO hP h01 hI fun t ht => le_antisymm ((m ht r ht.2).trans h.ge) (m l ht ht.1))

/-- S7 (c) for cells that come back in any other order, so also moved round the ring or mirrored: they were at rest -/
theorem cells_moved {n : ℕ} [NeZero n] {p : ℝ → ℝ} {K Q h : ℝ} (hp : Rule p) (hK : 0 < K) (hQ : 0 < Q) (hh : 0 < h) {x th : ℝ → Fin n → ℝ} {t0 t1 : ℝ} (c : Cells p K Q h (Icc t0 t1) x th) (h01 : t0 < t1)
    (s : Equiv.Perm (Fin n)) (hx : ∀ i, x t1 i = x t0 (s i)) (ht : ∀ i, th t1 i = th t0 (s i)) : ∀ t ∈ Icc t0 t1, ∀ i, x t i = x t0 0 ∧ th t i = th t0 0 :=
  (cells_both hp hK hQ hh c).1 h01 (by
    rw [climb_eq, climb_eq]; simp only [hx, ht]
    rw [Equiv.sum_comp s fun i => th t0 i * x t0 i, Equiv.sum_comp s (th t0), Equiv.sum_comp s (x t0)])

/-- where nothing of the push's flux runs along the ripple there is no ripple -/
theorem straight_across {c : Par} {lam : ℝ} {b : Space} {J : Set ℝ} {F : Plane} {L t : ℝ} (hJ : IsOpen J) (hl : 0 < lam) (h : Smooth J F) (hb : b 2 = 0) (run : ∀ t ∈ J, ∀ z, 0 < dt F.T t z)
    (hO : Obeys c lam b J F) (hP : Ring L J F) (ht : t ∈ J) (P0 : (F.P t 0) 2 = 0) : ∀ z, dz F.y t z = 0 ∧ theta F t z = theta F t 0 := by
  have P : ∀ z, (F.P t z) 2 = 0 := fun z => by
    have := hO.flux t ht z 0
    rw [P0, mul_zero] at this
    exact (mul_eq_zero.1 this).resolve_left (run t ht z).ne'
  have k0 : 0 < lam / (8 * Real.pi * c.G) := by have := c.hG; have := Real.pi_pos; positivity
  have d : ∀ z, HasDerivAt (theta F t) (dz (theta F) t z) z := fun z => has_dz' ((at_pt hJ (fine hJ h).th ht z).differentiableAt (by simp))
  -- somewhere round the ring theta stands still, so everywhere
  obtain ⟨y, -, hy⟩ := exists_deriv_eq_zero hP.pos (f := theta F t) (fun z _ => (d z).continuousAt.continuousWithinAt) (by have := hP.spread t ht 0; rw [zero_add] at this; exact this.symm)
  have hy : dz (theta F) t y = 0 := hy
  have z0 : ∀ z, dz (theta F) t z = 0 := fun z => by
    have := hO.clock t ht z y
    rw [P z, P y, hy] at this
    simp only [mul_zero, zero_mul, zero_add] at this
    exact (mul_eq_zero.1 this).resolve_left (mul_pos k0 (pow_pos (run t ht z) 2)).ne'
  refine fun z => ⟨?_, is_const_of_deriv_eq_zero (fun z => (d z).differentiableAt) z0 z 0⟩
  have e := congrArg (fun V : Space => V 2) (hO.push t ht z)
  have f : (grade b F t z) 2 = dz F.y t z := add_up_coord hb _
  simp only [f] at e
  rw [e]; simp [Par.w, P z]

end LCC7
