import LCC18_Later2
/-! THE CLOCK'S SLOPE IS NOWHERE STEEP, told by the clock's own equation (as tests read it) and by matter that is nowhere crowded. LCC18 took this from two continuous slopes of the clock's rate, which need not be there at a moment at which a layer springs up in which the push acts. -/
open MeasureTheory Set Filter Topology
namespace LCC19.Later
open LCC1 LCC2 LCC3 LCC13 LCC18 LCC18.Fm
open LCC15 hiding Fm
variable {ι : Type*} {k : ℕ} {A : ℝ} {c : Par} {m h : Fin k → ℝ → ℝ} {l : Filter ι} {e o : ι → ℝ} {F1 F2 : Fm ι k}
/-- the pressing energy of the push is bounded -/
lemma bdH (D : Duo A c m h l e o F1 F2) : Bd l (F1.H c) := by
  have a := (D.E1.bp D.bg D.bth); have b := D.bg.mul a
  refine b.le fun i x => ?_
  have u := Hs_nonneg c (D.E1.th0 i) (F1.p i x)
  have v := LCC15.NearF.Ws_nonneg c (D.E1.th0 i) (F1.p i x)
  unfold Hs at u
  show |Hs c (F1.th i) (F1.p i x)| ≤ |gs c (F1.th i) (F1.p i x) * F1.p i x|
  unfold Hs
  rw [abs_of_nonneg u]; exact (by linarith : _ ≤ gs c (F1.th i) (F1.p i x) * F1.p i x).trans (le_abs_self _)
/-- energy per rest mass is bounded where there is matter -/
lemma bdga (D : Duo A c m h l e o F1 F2) : Bd l fun i (p : Bit m) => F1.ga i p.1.1 p.1.2 := by
  have a := D.bw; have b := D.lb.at fun i (p : Bit m) => F1.X i p.1.1 p.1.2
  have t : Bd l fun i (p : Bit m) => 1 + F1.w i p.1.1 p.1.2 ^ 2 / F1.b i (F1.X i p.1.1 p.1.2) ^ 2 := by sz
  refine t.le fun i p => ?_
  have q : (1 : ℝ) ≤ 1 + F1.w i p.1.1 p.1.2 ^ 2 / F1.b i (F1.X i p.1.1 p.1.2) ^ 2 := le_add_of_nonneg_right (by positivity)
  rw [abs_of_nonneg (show 0 ≤ F1.ga i p.1.1 p.1.2 from Real.sqrt_nonneg _), abs_of_nonneg (by linarith : (0 : ℝ) ≤ 1 + F1.w i p.1.1 p.1.2 ^ 2 / F1.b i (F1.X i p.1.1 p.1.2) ^ 2)]
  exact Real.sqrt_le_iff.2 ⟨by linarith, by nlinarith⟩
theorem lpN' (D : Duo A c m h l e o F1 F2) (sr : Lp l F1.r) : Lp l F1.N' := by
  have E := D.E1; have hA := D.hA
  have br := D.br; have lr := D.lr; have bb := D.bb; have lb := D.lb; have bN := D.bN; have bN' := D.bN'; have bQ := D.bQ; have bY := D.bY
  have bka := D.bka; have bnu := D.bnu; have bc := D.bc; have bB := D.bB; have bB' := D.bB'; have bH := bdH D; have bga := bdga D
  -- what stands at every height
  have bR : Bd l fun i x => F1.r i x * F1.b i x ^ 3 * (2 * F1.N i x * (F1.ka i + 6 * F1.Q i x ^ 2 / F1.b i x ^ 6) - F1.c1 i + 24 * Real.pi * c.G * F1.nu i * F1.Y i x + 16 * Real.pi * c.G * F1.N i x * F1.H c i x) := by sz
  -- what stands where the bits are
  have xN := bN.at fun i (p : Bit m) => F1.X i p.1.1 p.1.2
  have lga : Lo l fun i (p : Bit m) => F1.ga i p.1.1 p.1.2 := ⟨1, one_pos, .of_forall fun i p => ga1 F1 i _ _⟩
  have bT : Bd l fun i (p : Bit m) => (2 * F1.ga i p.1.1 p.1.2 - 1 / F1.ga i p.1.1 p.1.2) * F1.N i (F1.X i p.1.1 p.1.2) := by sz
  have bf : Bd l fun i x => F1.b i x / F1.r i x * F1.N' i x := by sz
  have sf : Lp l fun i x => F1.b i x / F1.r i x * F1.N' i x := by
    obtain ⟨R, R0, d⟩ := D.d1; obtain ⟨C, C0, bR⟩ := bR; obtain ⟨B, B0, bT⟩ := bT
    have G := c.hG; have pi := Real.pi_pos
    refine ⟨(C + 8 * Real.pi * c.G * (B * R)) / 2, by positivity, ?_⟩
    filter_upwards [bR, bT, d] with i a b d
    have cb := E.cb i; have cr := E.cr i; have cN' := E.cN' i; have cN := E.cN i; have cv := E.cv i; have cQ := E.cQ i; have cY := E.cY i; have cH := E.cH i
    have cf : Continuous fun x => F1.b i x / F1.r i x * F1.N' i x := (cb.div cr fun x => (E.r0 i x).ne').mul cN'
    have cR : Continuous fun x => 2 * F1.N i x * (F1.ka i + 6 * F1.Q i x ^ 2 / F1.b i x ^ 6) - F1.c1 i + 24 * Real.pi * c.G * F1.nu i * F1.Y i x + 16 * Real.pi * c.G * F1.N i x * F1.H c i x := by
      have : Continuous fun x => 6 * F1.Q i x ^ 2 / F1.b i x ^ 6 := (continuous_const.mul (cQ.pow 2)).div (cb.pow 6) fun x => (pow_pos (F1.b0 i x) 6).ne'
      fun_prop
    refine lip_weak hA cf (fun x => by simp only [E.pb i x, E.pr i x, (E.tN i).p' x]) fun φ φ' T => ?_
    have cφ := T.cont; have c' := T.c
    have eq := E.clock i φ φ' T
    have b1 : |Rd A fun x => F1.v i x * φ x * (2 * F1.N i x * (F1.ka i + 6 * F1.Q i x ^ 2 / F1.b i x ^ 6) - F1.c1 i + 24 * Real.pi * c.G * F1.nu i * F1.Y i x + 16 * Real.pi * c.G * F1.N i x * F1.H c i x)| ≤ C * Rd A fun x => |φ x| := by
      rw [← Rd_mul]
      refine Rd_le hA.le ((cv.mul cφ).mul cR) (by fun_prop) fun x => ?_
      have := mul_le_mul_of_nonneg_right (a x) (abs_nonneg (φ x))
      rw [← abs_mul] at this
      refine le_of_eq_of_le ?_ this
      congr 1; unfold LCC18.Fm.v; ring
    have b2 : |∑ j, Rd A fun q => m j q * (2 * F1.ga i j q - 1 / F1.ga i j q) * F1.N i (F1.X i j q) * φ (F1.X i j q)| ≤ B * (R * Rd A fun x => |φ x|) := by
      refine le_trans ?_ (mul_le_mul_of_nonneg_left (dens_abs hA.le D.m0 D.mc (E.cX i) R0 d T) B0)
      rw [Finset.mul_sum]
      refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun j _ => ?_)
      have := D.mc j; have := E.cX i j; have cg := E.cga i j
      have ci : Continuous fun q => 1 / F1.ga i j q := continuous_const.div cg fun q => (zero_lt_one.trans_le (ga1 F1 i j q)).ne'
      rw [← Rd_mul]
      refine Rd_le hA.le (by fun_prop) (by fun_prop) fun q => ?_
      by_cases z : m j q = 0
      · simp [z]
      have := mul_le_mul_of_nonneg_right (b ⟨(j, q), z⟩) (mul_nonneg (D.m0 j q) (abs_nonneg (φ (F1.X i j q))))
      rw [show m j q * (2 * F1.ga i j q - 1 / F1.ga i j q) * F1.N i (F1.X i j q) * φ (F1.X i j q) = m j q * (((2 * F1.ga i j q - 1 / F1.ga i j q) * F1.N i (F1.X i j q)) * φ (F1.X i j q)) by ring, abs_mul, abs_mul, abs_of_nonneg (D.m0 j q)]
      refine le_of_eq_of_le ?_ this; ring
    have p8 : 0 < 8 * Real.pi * c.G := by positivity
    have b3 : |8 * Real.pi * c.G * ∑ j, Rd A fun q => m j q * (2 * F1.ga i j q - 1 / F1.ga i j q) * F1.N i (F1.X i j q) * φ (F1.X i j q)| ≤ 8 * Real.pi * c.G * (B * (R * Rd A fun x => |φ x|)) := by
      rw [abs_mul, abs_of_pos p8]; exact mul_le_mul_of_nonneg_left b2 p8.le
    have := abs_le.1 b1; have := abs_le.1 b3
    exact abs_le.2 ⟨by linarith, by linarith⟩
  have T : ∀ i x, HasDerivAt (fun x => Real.exp (-F1.B i x)) (Real.exp (-F1.B i x) * -F1.B' i x) x := fun i x => (((E.tB i).d x).neg).exp
  have b2 : Bd l fun i x => Real.exp (-F1.B i x) := by sz
  have s2 : Lp l fun i x => Real.exp (-F1.B i x) := .slope T (by sz)
  obtain ⟨L, L0, z⟩ := (sf.mul bf (br.mul b2) (sr.mul br b2 s2))
  refine ⟨L, L0, z.mono fun i hi x y => ?_⟩
  have q : ∀ x, F1.b i x / F1.r i x * F1.N' i x * (F1.r i x * Real.exp (-F1.B i x)) = F1.N' i x := fun x => by
    have := (E.r0 i x).ne'; have : Real.exp (F1.B i x) ≠ 0 := (Real.exp_pos _).ne'
    rw [Real.exp_neg]; unfold LCC18.Fm.b; field_simp
  have := hi x y; beta_reduce at this; rwa [q, q] at this
end LCC19.Later
