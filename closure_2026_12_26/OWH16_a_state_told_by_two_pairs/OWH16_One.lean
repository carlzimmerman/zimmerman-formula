import OWH16_Core
import OWH16_Statement_2
/-! OWH16, proofs, part 6: the least volume (A2, W2) and one state (A3, W3). Information only; adopts nothing; kappa = 1/2 and 5.41 are FITTED; footings never pooled. -/
open MeasureTheory Set
open scoped RealInnerProductSpace
namespace OWH16
open OWH15

variable {Ω : Type} [MeasurableSpace Ω] {K : ℕ} {S : Shape Ω} {r : Rule} {G : Given S K}

lemma comb {μ : Measure Ω} [IsFiniteMeasure μ] {a b c d e f : Ω → ℝ} (ha : Good a) (hb : Good b) (hc : Good c) (hd : Good d) (he : Good e) (hf : Good f) (k l : ℝ) :
    Good (fun x => a x - b x - c x + k * (d x - e x) + l * f x) ∧ ∫ x, (a x - b x - c x + k * (d x - e x) + l * f x) ∂μ = ∫ x, a x ∂μ - ∫ x, b x ∂μ - ∫ x, c x ∂μ + k * (∫ x, d x ∂μ - ∫ x, e x ∂μ) + l * ∫ x, f x ∂μ := by
  have g1 := ha.sub hb
  have g2 := g1.sub hc
  have g3 := good_cmul k (hd.sub he)
  have g4 := good_cmul l hf
  refine ⟨(g2.add g3).add g4, ?_⟩
  rw [integral_add (g2.add g3).int g4.int, integral_add g2.int g3.int, integral_sub g1.int hc.int, integral_sub ha.int hb.int, integral_const_mul, integral_const_mul, integral_sub hd.int he.int]

lemma comb3 {μ : Measure Ω} [IsFiniteMeasure μ] {a b c : Ω → ℝ} (ha : Good a) (hb : Good b) (hc : Good c) (i j k : ℝ) :
    Good (fun x => i * a x + j * b x - k * c x) ∧ ∫ x, (i * a x + j * b x - k * c x) ∂μ = i * ∫ x, a x ∂μ + j * ∫ x, b x ∂μ - k * ∫ x, c x ∂μ := by
  have g1 := good_cmul i ha; have g2 := good_cmul j hb; have g3 := good_cmul k hc
  refine ⟨(g1.add g2).sub g3, ?_⟩
  rw [integral_sub (g1.add g2).int g3.int, integral_add g1.int g2.int, integral_const_mul, integral_const_mul, integral_const_mul]

lemma some_place (h : S.vol ≠ 0) : Nonempty Ω := by
  by_contra c
  rw [not_nonempty_iff] at c
  exact h (Measure.eq_zero_of_isEmpty _)

/-- the clock's even number is not small -/
lemma level (X : State S r G) {m M y : ℝ} (hv : S.vol ≠ 0) (hm : 0 < m) (hc : ∀ x, m ≤ (X.N : Ω → ℝ) x ∧ (X.N : Ω → ℝ) x ≤ M) (hy : ∀ x, -y ≤ (X.Y : Ω → ℝ) x) (hn : 0 ≤ X.nu) :
    m * G.be + m * (X.mean + 2 * X.stir) - 6 * (r.a * X.nu * y) ≤ X.c1 := by
  have v1 := room_pos hv X.toHeld
  have a1 := good_pow X.gphi 6
  have a2 : Good fun x => (X.phi : Ω → ℝ) x ^ 6 * G.rho ((X.phi : Ω → ℝ) x) x := a1.mul X.grho
  have a3 : Good fun x => (X.phi : Ω → ℝ) x ^ 6 * (‖X.bend x‖ ^ 2 / (X.phi : Ω → ℝ) x ^ 12) := by
    have h1 := X.gA; have h2 := X.iphi
    have e : (fun x => (X.phi : Ω → ℝ) x ^ 6 * (‖X.bend x‖ ^ 2 / (X.phi : Ω → ℝ) x ^ 12)) = fun x => (X.phi : Ω → ℝ) x ^ 6 * (‖X.bend x‖ ^ 2 * (((X.phi : Ω → ℝ) x)⁻¹) ^ 12) := by funext x; rw [inv_pow, div_eq_mul_inv]
    rw [e]; good
  obtain ⟨g, c⟩ := X.clock1 1
  have o : ∀ x, ((1 : S.Fn) : Ω → ℝ) x = 1 := fun x => rfl
  have e2 : ∫ x, (X.phi : Ω → ℝ) x ^ 6 * ((1 : S.Fn) : Ω → ℝ) x ∂S.vol = room S X.phi := by simp only [o, mul_one]; rfl
  rw [e2] at c
  obtain ⟨g3, e3⟩ := comb3 (μ := S.vol) a1 a2 a3 (m * G.be - 6 * (r.a * X.nu * y)) m (-(2 * m))
  have le : ∫ x, ((m * G.be - 6 * (r.a * X.nu * y)) * (X.phi : Ω → ℝ) x ^ 6 + m * ((X.phi : Ω → ℝ) x ^ 6 * G.rho ((X.phi : Ω → ℝ) x) x) - -(2 * m) * ((X.phi : Ω → ℝ) x ^ 6 * (‖X.bend x‖ ^ 2 / (X.phi : Ω → ℝ) x ^ 12))) ∂S.vol ≤ X.c1 * room S X.phi := by
    rw [← c]
    refine integral_mono g3.int g.int fun x => ?_
    show _ ≤ 2 * (X.phi : Ω → ℝ) x ^ 2 * ⟪S.grad X.N x, S.grad 1 x⟫ + (X.phi : Ω → ℝ) x ^ 6 * (X.well x * (X.N : Ω → ℝ) x + 6 * r.a * X.nu * (X.Y : Ω → ℝ) x) * 1
    simp only [S.grad_one, inner_zero_right, mul_zero, zero_add, mul_one, sub_zero]
    have p := X.pos x
    have p6 : 0 < (X.phi : Ω → ℝ) x ^ 6 := by positivity
    have rh := rho_nonneg G p x
    have st := str_nonneg G p x
    have wt := wt_nonneg X.law (norm_nonneg (X.F x))
    have b0 : 0 ≤ ‖X.bend x‖ ^ 2 / (X.phi : Ω → ℝ) x ^ 12 := by positivity
    have wl : G.be + G.rho ((X.phi : Ω → ℝ) x) x + 2 * (‖X.bend x‖ ^ 2 / (X.phi : Ω → ℝ) x ^ 12) ≤ X.well x := by
      have : 2 * ‖X.bend x‖ ^ 2 / (X.phi : Ω → ℝ) x ^ 12 = 2 * (‖X.bend x‖ ^ 2 / (X.phi : Ω → ℝ) x ^ 12) := by ring
      have : 0 ≤ 4 * r.a ^ 2 * X.law.wt ‖X.F x‖ := by positivity
      rw [Held.well]; linarith
    have b1 : (G.be + G.rho ((X.phi : Ω → ℝ) x) x + 2 * (‖X.bend x‖ ^ 2 / (X.phi : Ω → ℝ) x ^ 12)) * m ≤ X.well x * (X.N : Ω → ℝ) x :=
      mul_le_mul wl (hc x).1 hm.le ((add_nonneg (add_nonneg G.hbe rh) (by positivity)).trans wl)
    have b2 : -(6 * (r.a * X.nu * y)) ≤ 6 * r.a * X.nu * (X.Y : Ω → ℝ) x := by
      have := mul_le_mul_of_nonneg_left (hy x) (show 0 ≤ 6 * r.a * X.nu by have := r.ha; positivity)
      linarith
    have := mul_le_mul_of_nonneg_left (add_le_add b1 b2) p6.le
    linarith
  rw [e3] at le
  have mn : X.mean * room S X.phi = ∫ x, (X.phi : Ω → ℝ) x ^ 6 * G.rho ((X.phi : Ω → ℝ) x) x ∂S.vol := by rw [Held.mean, div_mul_cancel₀ _ v1.ne']
  have mt : X.stir * room S X.phi = ∫ x, (X.phi : Ω → ℝ) x ^ 6 * (‖X.bend x‖ ^ 2 / (X.phi : Ω → ℝ) x ^ 12) ∂S.vol := by rw [Held.stir, div_mul_cancel₀ _ v1.ne']
  rw [← mn, ← mt] at le
  refine le_of_mul_le_mul_right ?_ v1
  have : ∫ x, (X.phi : Ω → ℝ) x ^ 6 ∂S.vol = room S X.phi := rfl
  rw [this] at le; linarith

theorem core0 (X : State S r G) (Z : Held S r G) {m M y q tau : ℝ} (hv : S.vol ≠ 0) (hm : 0 < m) (y0 : 0 ≤ y) (hs : r.Slow tau) (hc : ∀ x, m ≤ (X.N : Ω → ℝ) x ∧ (X.N : Ω → ℝ) x ≤ M)
    (hy : ∀ x, -y ≤ (X.Y : Ω → ℝ) x ∧ (X.Y : Ω → ℝ) x ≤ 0) (hn : Near X.toHeld Z q) (hS : 64 * y ^ 2 * q ^ 2 * toll q tau ≤ m ^ 2)
    (hD : G.be * (M - m) + (6 + 8 * toll q tau) * (r.a * X.nu * y) + 64 * r.a ^ 2 * y ^ 2 * q ^ 2 * toll q tau ^ 2 * X.law.D0 ^ 2 / m < m * (X.mean + 2 * X.stir)) (hV : room S Z.phi ≤ room S X.phi) :
    (∀ᵐ x ∂S.vol, (X.phi : Ω → ℝ) x = (Z.phi : Ω → ℝ) x) ∧ ∀ᵐ x ∂S.vol, X.F x = Z.F x := by
  have v1 := room_pos hv X.toHeld
  have v2 := room_pos hv Z
  obtain ⟨x0⟩ := some_place hv
  have pX := X.pos
  have pZ := Z.pos
  -- the numbers
  have q0 : 0 < q := by
    have h := (hn x0).1; have a := pX x0; have b := pZ x0
    by_contra c; push Not at c
    have : q * (X.phi : Ω → ℝ) x0 ^ 2 ≤ 0 := mul_nonpos_of_nonpos_of_nonneg c (by positivity)
    have : 0 < (Z.phi : Ω → ℝ) x0 ^ 2 := by positivity
    linarith
  have q1 : 1 ≤ q ^ 2 := by
    have h := hn x0; have a : 0 < (X.phi : Ω → ℝ) x0 ^ 2 := by have := pX x0; positivity
    have := mul_le_mul_of_nonneg_left h.1 q0.le
    refine le_of_mul_le_mul_right ?_ a
    linarith [h.2]
  have v3 : room S X.phi ≤ q ^ 3 * room S Z.phi := by
    rw [room, room, ← integral_const_mul]
    refine integral_mono (good_pow X.gphi 6).int (good_cmul _ (good_pow Z.gphi 6)).int fun x => ?_
    have h := pow_le_pow_left₀ (sq_nonneg _) (hn x).2 3
    show (X.phi : Ω → ℝ) x ^ 6 ≤ q ^ 3 * (Z.phi : Ω → ℝ) x ^ 6
    calc _ = ((X.phi : Ω → ℝ) x ^ 2) ^ 3 := by ring
      _ ≤ _ := h
      _ = _ := by ring
  have n1 : 0 ≤ X.nu := div_nonneg (integral_nonneg G.hs) v1.le
  have n2 : X.nu ≤ Z.nu := div_le_div_of_nonneg_left (integral_nonneg G.hs) v2 hV
  let t := tau * (room S X.phi / room S Z.phi - 1)
  have w0 : 0 ≤ room S X.phi / room S Z.phi - 1 := by rw [sub_nonneg, le_div_iff₀ v2]; linarith
  have w1' : room S X.phi / room S Z.phi ≤ q ^ 3 := by rw [div_le_iff₀ v2]; exact v3
  have t0 : 0 ≤ t := mul_nonneg hs.1 w0
  have tl : t ≤ tau * q ^ 3 := mul_le_mul_of_nonneg_left (by linarith) hs.1
  have tV : t * room S X.phi ≤ tau * q ^ 3 * (room S X.phi - room S Z.phi) := by
    have e : t * room S X.phi = tau * (room S X.phi - room S Z.phi) * (room S X.phi / room S Z.phi) := by simp only [t]; field_simp
    rw [e]
    have := mul_le_mul_of_nonneg_left w1' (mul_nonneg hs.1 (sub_nonneg.2 hV))
    linarith
  -- the functions
  obtain ⟨lp, lpx, lpg⟩ := Shp.log S X.phi X.low
  obtain ⟨lv, lvx, lvg⟩ := Shp.log S Z.phi Z.low
  let u : S.Fn := lv - lp
  have ux : ∀ x, (u : Ω → ℝ) x = Real.log ((Z.phi : Ω → ℝ) x) - Real.log ((X.phi : Ω → ℝ) x) := fun x => by show (lv : Ω → ℝ) x - (lp : Ω → ℝ) x = _; rw [lvx, lpx]
  have gu : ∀ x, S.grad u x = ((Z.phi : Ω → ℝ) x)⁻¹ • S.grad Z.phi x - ((X.phi : Ω → ℝ) x)⁻¹ • S.grad X.phi x := fun x => by rw [S.grad_sub, lvg, lpg]
  obtain ⟨gi, gix, gig⟩ := Shp.exp S (-u)
  obtain ⟨E, Ex', Eg'⟩ := Shp.exp S ((4 : ℝ) • u)
  let g : Ω → ℝ := fun x => Real.exp ((u : Ω → ℝ) x)
  have g0 : ∀ x, 0 < g x := fun x => Real.exp_pos _
  have hZ : ∀ x, (Z.phi : Ω → ℝ) x = (X.phi : Ω → ℝ) x * g x := fun x => by
    have := pX x
    show _ = _ * Real.exp _
    rw [ux, Real.exp_sub, Real.exp_log (pZ x), Real.exp_log (pX x)]; field_simp
  have gix' : ∀ x, (gi : Ω → ℝ) x = (g x)⁻¹ := fun x => by rw [gix]; exact Real.exp_neg _
  have Ex : ∀ x, (E : Ω → ℝ) x = g x ^ 4 := fun x => by
    rw [Ex', show g x ^ 4 = Real.exp ((u : Ω → ℝ) x) ^ 4 from rfl, ← Real.exp_nat_mul]; norm_num
  let H : S.Fn := E - 1 - (4 : ℝ) • u + t • E
  have Hx : ∀ x, (H : Ω → ℝ) x = (E : Ω → ℝ) x - 1 - 4 * (u : Ω → ℝ) x + t * (E : Ω → ℝ) x := fun x => rfl
  let f1 : S.Fn := X.N * (X.phi * gi)
  let f2 : S.Fn := X.N * X.phi
  let YH : S.Fn := X.Y * H
  have gv : ∀ x, S.grad Z.phi x = g x • (S.grad X.phi x + (X.phi : Ω → ℝ) x • S.grad u x) := fun x => by
    have a := (pX x).ne'; have b := (pZ x).ne'
    rw [gu, smul_sub, smul_smul, smul_smul, mul_inv_cancel₀ a, one_smul, add_sub_cancel, smul_smul]
    have : g x * ((X.phi : Ω → ℝ) x * ((Z.phi : Ω → ℝ) x)⁻¹) = 1 := by
      rw [← mul_assoc, mul_comm (g x), ← hZ, mul_inv_cancel₀ b]
    rw [this, one_smul]
  have gf1 : ∀ x, S.grad f1 x = (g x)⁻¹ • ((X.phi : Ω → ℝ) x • S.grad X.N x + (X.N : Ω → ℝ) x • S.grad X.phi x - ((X.N : Ω → ℝ) x * (X.phi : Ω → ℝ) x) • S.grad u x) := fun x => by
    have e1 : S.grad gi x = -(g x)⁻¹ • S.grad u x := by
      rw [gig, ← gix, gix', map_neg]; show (g x)⁻¹ • (-S.grad u x) = _; rw [smul_neg, neg_smul]
    have e2 : S.grad f1 x = (X.N : Ω → ℝ) x • S.grad (X.phi * gi) x + ((X.phi : Ω → ℝ) x * (gi : Ω → ℝ) x) • S.grad X.N x := S.leib _ _ x
    rw [e2, S.leib, e1, gix']; module
  have gf2 : ∀ x, S.grad f2 x = (X.phi : Ω → ℝ) x • S.grad X.N x + (X.N : Ω → ℝ) x • S.grad X.phi x := fun x => by
    have e2 : S.grad f2 x = (X.N : Ω → ℝ) x • S.grad X.phi x + (X.phi : Ω → ℝ) x • S.grad X.N x := S.leib _ _ x
    rw [e2, add_comm]
  have g4u : ∀ x, S.grad ((4 : ℝ) • u) x = (4 : ℝ) • S.grad u x := fun x => by rw [map_smul]; rfl
  have gE : ∀ x, S.grad E x = (E : Ω → ℝ) x • ((4 : ℝ) • S.grad u x) := fun x => by rw [Eg', ← Ex', g4u]
  have gH : ∀ x, S.grad H x = (4 * ((E : Ω → ℝ) x - 1) + 4 * (t * (E : Ω → ℝ) x)) • S.grad u x := fun x => by
    have : S.grad H x = S.grad E x - S.grad 1 x - S.grad ((4 : ℝ) • u) x + t • S.grad E x := by simp only [H, map_add, map_sub, map_smul]; rfl
    rw [this, gE, S.grad_one, g4u]; module
  have gYH : ∀ x, S.grad YH x = (X.Y : Ω → ℝ) x • ((4 * ((E : Ω → ℝ) x - 1) + 4 * (t * (E : Ω → ℝ) x)) • S.grad u x) + (H : Ω → ℝ) x • S.grad X.Y x := fun x => by
    have : S.grad YH x = (X.Y : Ω → ℝ) x • S.grad H x + (H : Ω → ℝ) x • S.grad X.Y x := S.leib _ _ x
    rw [this, gH]
  have Eq : ∀ x, (E : Ω → ℝ) x ≤ q ^ 2 := fun x => by
    have h := (hn x).1
    have a : 0 < (X.phi : Ω → ℝ) x ^ 2 := by have := pX x; positivity
    have : g x ^ 2 ≤ q := by
      refine le_of_mul_le_mul_right ?_ a
      calc _ = ((X.phi : Ω → ℝ) x * g x) ^ 2 := by ring
        _ = (Z.phi : Ω → ℝ) x ^ 2 := by rw [hZ]
        _ ≤ _ := h
    rw [Ex]
    calc g x ^ 4 = (g x ^ 2) ^ 2 := by ring
      _ ≤ q ^ 2 := pow_le_pow_left₀ (sq_nonneg _) this 2
  -- what is summed
  have bE := w1 Ω K S r G X.toHeld Z
  obtain ⟨ga, ia⟩ := Z.energy1 f1
  obtain ⟨gb, ib⟩ := X.energy1 f2
  obtain ⟨gc, ic⟩ := X.clock1 ((4 : ℝ) • u)
  obtain ⟨gd, id'⟩ := X.gauss1 X.Y
  obtain ⟨ge, ie⟩ := Z.gauss1 X.Y
  obtain ⟨gf, if'⟩ := X.gauss1 YH
  obtain ⟨gL, iL⟩ := comb (μ := S.vol) ga gb gc gd ge gf (4 * r.a) (8 * r.a)
  rw [ia, ib, ic, id', ie, if'] at iL
  have p6 := good_pow X.gphi 6
  have gu' := S.good u
  have gE' := S.good E
  have gps : Good fun x => psi ((u : Ω → ℝ) x) := by
    have : (fun x => psi ((u : Ω → ℝ) x)) = fun x => (E : Ω → ℝ) x - 1 - 4 * (u : Ω → ℝ) x := by
      funext x; rw [psi, Ex, show g x ^ 4 = Real.exp ((u : Ω → ℝ) x) ^ 4 from rfl, ← Real.exp_nat_mul]; norm_num
    rw [this]; good
  have psE : ∀ x, psi ((u : Ω → ℝ) x) = (E : Ω → ℝ) x - 1 - 4 * (u : Ω → ℝ) x := fun x => by
    rw [psi, Ex, show g x ^ 4 = Real.exp ((u : Ω → ℝ) x) ^ 4 from rfl, ← Real.exp_nat_mul]; norm_num
  have gI := p6.mul gps
  have gJ := p6.mul (S.good H)
  have gN := S.good X.N
  have gD := (X.gF.sub Z.gF).norm.sq
  have gK : Good fun x => (X.N : Ω → ℝ) x * (X.phi : Ω → ℝ) x ^ 6 * (E : Ω → ℝ) x * ‖X.F x - Z.F x‖ ^ 2 := ((gN.mul p6).mul gE').mul gD
  obtain ⟨gR', iR⟩ := comb3 (μ := S.vol) gI gJ gK (G.be * M) (8 * (r.a * X.nu * y) + 64 * r.a ^ 2 * y ^ 2 * q ^ 2 * toll q tau * X.law.D0 ^ 2 / m) (2 * r.a ^ 2 * r.eps)
  have le := integral_mono_ae (μ := S.vol) gL.int gR'.int (by
    filter_upwards [bE] with x hx
    have := pt_all (g := g x) (u := (u : Ω → ℝ) x) (H := (H : Ω → ℝ) x) (E := (E : Ω → ℝ) x) (t := t) hm (hc x) (hy x) hx n1 n2 rfl (hZ x) (Ex x) (Hx x) (gv x) (gf1 x) (gf2 x) (gYH x) (cost hs X.toHeld Z v1 v2 hV x) t0 tl q1 (Eq x) hS
    rw [← g4u, ← gix', ← Ex] at this
    exact this)
  rw [iL, iR] at le
  set I := ∫ x, (X.phi : Ω → ℝ) x ^ 6 * psi ((u : Ω → ℝ) x) ∂S.vol
  set J := ∫ x, (X.phi : Ω → ℝ) x ^ 6 * (H : Ω → ℝ) x ∂S.vol
  set U := ∫ x, (X.phi : Ω → ℝ) x ^ 6 * (((4 : ℝ) • u : S.Fn) : Ω → ℝ) x ∂S.vol with hU
  set Kk := ∫ x, (X.N : Ω → ℝ) x * (X.phi : Ω → ℝ) x ^ 6 * (E : Ω → ℝ) x * ‖X.F x - Z.F x‖ ^ 2 ∂S.vol
  have pp : ∀ x, 0 < (X.phi : Ω → ℝ) x ^ 6 := fun x => by have := pX x; positivity
  have Ip : ∀ x, 0 ≤ (X.phi : Ω → ℝ) x ^ 6 * psi ((u : Ω → ℝ) x) := fun x => mul_nonneg (pp x).le (psi_nonneg _)
  have E0 : ∀ x, 0 < (E : Ω → ℝ) x := fun x => by rw [Ex]; have := g0 x; positivity
  have N0 : ∀ x, 0 < (X.N : Ω → ℝ) x := fun x => hm.trans_le (hc x).1
  have Kp : ∀ x, 0 ≤ (X.N : Ω → ℝ) x * (X.phi : Ω → ℝ) x ^ 6 * (E : Ω → ℝ) x * ‖X.F x - Z.F x‖ ^ 2 := fun x => mul_nonneg (mul_nonneg (mul_nonneg (N0 x).le (pp x).le) (E0 x).le) (sq_nonneg _)
  have I0 : 0 ≤ I := integral_nonneg Ip
  have K0 : 0 ≤ Kk := integral_nonneg Kp
  have g4 : Good (((4 : ℝ) • u : S.Fn) : Ω → ℝ) := S.good _
  have x4 : ∀ x, (((4 : ℝ) • u : S.Fn) : Ω → ℝ) x = 4 * (u : Ω → ℝ) x := fun x => rfl
  have gU := p6.mul g4
  -- the volume's misfit
  have uU : U ≤ -(2 / 3) * (room S X.phi - room S Z.phi) - I := by
    obtain ⟨g5, i5⟩ := comb3 (μ := S.vol) p6 (gU.add gI) (Good.const 0) 1 (3 / 2) 0
    have h : ∫ x, (1 * (X.phi : Ω → ℝ) x ^ 6 + 3 / 2 * ((X.phi : Ω → ℝ) x ^ 6 * (((4 : ℝ) • u : S.Fn) : Ω → ℝ) x + (X.phi : Ω → ℝ) x ^ 6 * psi ((u : Ω → ℝ) x)) - 0 * 0) ∂S.vol ≤ room S Z.phi :=
      integral_mono g5.int (good_pow Z.gphi 6).int fun x => by
        have h6 := psi_six ((u : Ω → ℝ) x)
        have e6 : Real.exp (6 * (u : Ω → ℝ) x) = g x ^ 6 := by rw [show g x ^ 6 = Real.exp ((u : Ω → ℝ) x) ^ 6 from rfl, ← Real.exp_nat_mul]; norm_num
        rw [e6] at h6
        show _ ≤ (Z.phi : Ω → ℝ) x ^ 6
        rw [hZ, x4, mul_pow]
        have := mul_le_mul_of_nonneg_left h6 (pp x).le
        linarith
    rw [i5, integral_add gU.int gI.int] at h
    have : ∫ x, (X.phi : Ω → ℝ) x ^ 6 ∂S.vol = room S X.phi := rfl
    rw [this] at h; linarith
  have uJ : J ≤ (1 + t) * I + tau * q ^ 3 * (room S X.phi - room S Z.phi) := by
    obtain ⟨g5, i5⟩ := comb3 (μ := S.vol) gI (p6.add gU) (Good.const 0) (1 + t) t 0
    have h : J = ∫ x, ((1 + t) * ((X.phi : Ω → ℝ) x ^ 6 * psi ((u : Ω → ℝ) x)) + t * ((X.phi : Ω → ℝ) x ^ 6 + (X.phi : Ω → ℝ) x ^ 6 * (((4 : ℝ) • u : S.Fn) : Ω → ℝ) x) - 0 * 0) ∂S.vol := by
      refine integral_congr_ae (ae_of_all _ fun x => ?_)
      show (X.phi : Ω → ℝ) x ^ 6 * (H : Ω → ℝ) x = (1 + t) * ((X.phi : Ω → ℝ) x ^ 6 * psi ((u : Ω → ℝ) x)) + t * ((X.phi : Ω → ℝ) x ^ 6 + (X.phi : Ω → ℝ) x ^ 6 * (((4 : ℝ) • u : S.Fn) : Ω → ℝ) x) - 0 * 0
      rw [Hx, psE, x4]; ring
    rw [i5, integral_add p6.int gU.int] at h
    have e : ∫ x, (X.phi : Ω → ℝ) x ^ 6 ∂S.vol = room S X.phi := rfl
    have U0 : U ≤ 0 := by linarith
    have := mul_nonpos_of_nonneg_of_nonpos t0 U0
    rw [e] at h; rw [h]; linarith
  have lev := level X hv hm hc (fun x => (hy x).1) n1
  have M0 : 0 ≤ M := hm.le.trans ((hc x0).1.trans (hc x0).2)
  have k0 : 0 ≤ toll q tau := by rw [toll]; have := hs.1; positivity
  have a0 := r.ha
  have fin := last (Q := 8 * (r.a * X.nu * y) + 64 * r.a ^ 2 * y ^ 2 * q ^ 2 * toll q tau * X.law.D0 ^ 2 / m) (l := tau * q ^ 3) (t := t) (n6 := 6 * (r.a * X.nu * y)) (Kk := 2 * r.a ^ 2 * r.eps * Kk)
    I0 (sub_nonneg.2 hV) (by have := r.he; positivity) G.hbe M0 (by positivity) (by have := hs.1; positivity) tl lev (by
      have e : (8 * (r.a * X.nu * y) + 64 * r.a ^ 2 * y ^ 2 * q ^ 2 * toll q tau * X.law.D0 ^ 2 / m) * (1 + 2 * (tau * q ^ 3))
          = 8 * toll q tau * (r.a * X.nu * y) + 64 * r.a ^ 2 * y ^ 2 * q ^ 2 * toll q tau ^ 2 * X.law.D0 ^ 2 / m := by rw [toll]; ring
      rw [e]; linarith) uU uJ (by linarith)
  constructor
  · have z := (integral_eq_zero_iff_of_nonneg Ip gI.int).1 fin.1
    filter_upwards [z] with x hx
    have h0 : psi ((u : Ω → ℝ) x) = 0 := (mul_eq_zero.1 hx).resolve_left (pp x).ne'
    have : (u : Ω → ℝ) x = 0 := psi_zero h0
    rw [hZ, show g x = Real.exp ((u : Ω → ℝ) x) from rfl, this, Real.exp_zero, mul_one]
  · have kz : Kk = 0 := (mul_eq_zero.1 fin.2).resolve_left (by have := r.he; positivity)
    have z := (integral_eq_zero_iff_of_nonneg Kp gK.int).1 kz
    filter_upwards [z] with x hx
    have h0 : ‖X.F x - Z.F x‖ ^ 2 = 0 := (mul_eq_zero.1 hx).resolve_left (mul_pos (mul_pos (N0 x) (pp x)) (E0 x)).ne'
    exact sub_eq_zero.1 (norm_eq_zero.1 (pow_eq_zero_iff two_ne_zero |>.1 h0))

lemma room_ae {X Z : Held S r G} (h : ∀ᵐ x ∂S.vol, (X.phi : Ω → ℝ) x = (Z.phi : Ω → ℝ) x) : room S X.phi = room S Z.phi := integral_congr_ae (h.mono fun x hx => by show _ ^ 6 = _ ^ 6; rw [hx])

/-- all of it, when the other slice is not larger -/
theorem core (X : State S r G) (Z : Held S r G) {m M y q tau : ℝ} (hv : S.vol ≠ 0) (hm : 0 < m) (y0 : 0 ≤ y) (hs : r.Slow tau) (hc : X.Calm m M y) (hn : Near X.toHeld Z q) (hM : Mild2 X m M y q tau)
    (hV : room S Z.phi ≤ room S X.phi) :
    (∀ᵐ x ∂S.vol, (X.phi : Ω → ℝ) x = (Z.phi : Ω → ℝ) x) ∧ (∀ᵐ x ∂S.vol, X.bend x = Z.bend x) ∧ (∀ᵐ x ∂S.vol, X.F x = Z.F x) ∧ ∀ᵐ x ∂S.vol, X.F x ≠ 0 → X.P x = Z.P x := by
  obtain ⟨X', e1, e2, h⟩ := X.shift hc
  have c := core0 X' Z hv hm y0 hs (fun x => by rw [e2]; exact hc.1 x) h (by rw [e1]; exact hn) hM.shallow (by rw [e1]; exact hM.dense) (by rw [e1]; exact hV)
  rw [e1] at c
  refine ⟨c.1, w1 Ω K S r G X.toHeld Z, c.2, ?_⟩
  have L : X.law = Z.law := by show r.law _ = r.law _; rw [room_ae c.1]
  filter_upwards [c.1, c.2] with x hp hF h0
  have a := (X.fit x).resolve_left fun h => h0 h.1
  have b := (Z.fit x).resolve_left fun h => h0 (hF ▸ h.1)
  rw [X.P_eq, Z.P_eq, a.2, b.2, hp, hF, L]

theorem a2 : A2 := by
  intro Ω _ K S r G X Z m M y q tau hv hm y0 hs hc hn hM
  have main := fun h => core X Z hv hm y0 hs hc hn hM h
  refine ⟨?_, fun h => main h.le⟩
  by_contra c
  push Not at c
  exact c.ne (room_ae (main c.le).1).symm

theorem a3 : A3 := by
  intro Ω _ K S r G X Z m M y q tau hv hm y0 hs hX hZ hn hMX hMZ
  have sym : Near Z.toHeld X.toHeld q := fun x => ⟨(hn x).2, (hn x).1⟩
  have main : (∀ᵐ x ∂S.vol, (X.phi : Ω → ℝ) x = (Z.phi : Ω → ℝ) x) ∧ (∀ᵐ x ∂S.vol, X.bend x = Z.bend x) ∧ (∀ᵐ x ∂S.vol, X.F x = Z.F x) ∧ ∀ᵐ x ∂S.vol, X.F x ≠ 0 → X.P x = Z.P x := by
    rcases le_total (room S Z.phi) (room S X.phi) with h | h
    · exact core X Z.toHeld hv hm y0 hs hX hn hMX h
    · obtain ⟨a, b, c, d⟩ := core Z X.toHeld hv hm y0 hs hZ sym hMZ h
      refine ⟨a.mono fun x h => h.symm, b.mono fun x h => h.symm, c.mono fun x h => h.symm, ?_⟩
      filter_upwards [c, d] with x hc hd h0
      exact (hd (by rw [hc]; exact h0)).symm
  obtain ⟨eP, eB, eF, eQ⟩ := main
  refine ⟨eP, eB, eF, eQ, fun C1 hC hpo hk hpace => ?_⟩
  have L : X.law = Z.law := by show r.law _ = r.law _; rw [room_ae eP]
  have Nu : X.nu = Z.nu := by show _ / _ = _ / _; rw [room_ae eP]
  let n : S.Fn := X.N - Z.N
  let w : S.Fn := X.Y - Z.Y
  have nx : ∀ x, (n : Ω → ℝ) x = (X.N : Ω → ℝ) x - (Z.N : Ω → ℝ) x := fun x => rfl
  have wx : ∀ x, (w : Ω → ℝ) x = (X.Y : Ω → ℝ) x - (Z.Y : Ω → ℝ) x := fun x => rfl
  have v1 := room_pos hv X.toHeld
  have n1 : 0 ≤ X.nu := div_nonneg (integral_nonneg G.hs) v1.le
  have p6 := good_pow X.gphi 6
  have p2 := good_pow X.gphi 2
  have gn := S.good n
  have gw := S.good w
  have pp : ∀ x, 0 < (X.phi : Ω → ℝ) x ^ 6 := fun x => by have := X.pos x; positivity
  have n0 : ∫ x, (X.phi : Ω → ℝ) x ^ 6 * (n : Ω → ℝ) x ∂S.vol = 0 := by
    simp only [nx, mul_sub]
    rw [integral_sub (p6.mul (S.good X.N)).int (p6.mul (S.good Z.N)).int, hpace, sub_self]
  have n0' : ∫ x, (Z.phi : Ω → ℝ) x ^ 6 * (n : Ω → ℝ) x ∂S.vol = 0 := by
    rw [← n0]; exact integral_congr_ae (eP.mono fun x hx => by show _ ^ 6 * _ = _ ^ 6 * _; rw [hx])
  -- the potential's slope follows the clock
  have sl : ∀ᵐ x ∂S.vol, S.grad w x = -(r.a * (n : Ω → ℝ) x * (X.phi : Ω → ℝ) x ^ 2) • X.F x := by
    filter_upwards [eP, eF] with x hp hF
    rw [S.grad_sub, X.slope, Z.slope, ← hp, ← hF, ← sub_smul, nx]; congr 1; ring
  let G2 := ∫ x, (X.phi : Ω → ℝ) x ^ 2 * ‖S.grad n x‖ ^ 2 ∂S.vol
  let Hh := ∫ x, (X.phi : Ω → ℝ) x ^ 2 * ‖S.grad w x‖ ^ 2 ∂S.vol
  let J := ∫ x, (X.phi : Ω → ℝ) x ^ 6 * ((w : Ω → ℝ) x * (n : Ω → ℝ) x) ∂S.vol
  have gG := p2.mul (S.goodg n).norm.sq
  have gH := p2.mul (S.goodg w).norm.sq
  have gJ := p6.mul (gw.mul gn)
  have G20 : 0 ≤ G2 := integral_nonneg fun x => by positivity
  have H0 : 0 ≤ Hh := integral_nonneg fun x => by positivity
  -- the two clocks, tested with their difference
  have cl : 2 * G2 + 2 * r.eps * Hh + 6 * (r.a * X.nu) * J ≤ 0 := by
    obtain ⟨ga, ia⟩ := X.clock1 n
    obtain ⟨gb, ib⟩ := Z.clock1 n
    rw [n0, mul_zero] at ia
    rw [n0', mul_zero] at ib
    have iab := integral_sub (μ := S.vol) ga.int gb.int
    rw [ia, ib, sub_zero] at iab
    obtain ⟨g3, i3⟩ := comb3 (μ := S.vol) (good_cmul 2 gG |>.add (good_cmul (2 * r.eps) gH)) gJ (Good.const 0) 1 (6 * (r.a * X.nu)) 0
    have le := integral_mono_ae (μ := S.vol) g3.int (ga.sub gb).int (by
      filter_upwards [eP, eB, eF, sl] with x hp hb hF hs'
      have w1 : Z.well x = X.well x := by rw [Held.well, Held.well, ← hp, ← hb, ← hF, L]
      show 1 * (2 * ((X.phi : Ω → ℝ) x ^ 2 * ‖S.grad n x‖ ^ 2) + 2 * r.eps * ((X.phi : Ω → ℝ) x ^ 2 * ‖S.grad w x‖ ^ 2)) + 6 * (r.a * X.nu) * ((X.phi : Ω → ℝ) x ^ 6 * ((w : Ω → ℝ) x * (n : Ω → ℝ) x)) - 0 * 0 ≤
        (2 * (X.phi : Ω → ℝ) x ^ 2 * ⟪S.grad X.N x, S.grad n x⟫ + (X.phi : Ω → ℝ) x ^ 6 * (X.well x * (X.N : Ω → ℝ) x + 6 * r.a * X.nu * (X.Y : Ω → ℝ) x) * (n : Ω → ℝ) x)
        - (2 * (Z.phi : Ω → ℝ) x ^ 2 * ⟪S.grad Z.N x, S.grad n x⟫ + (Z.phi : Ω → ℝ) x ^ 6 * (Z.well x * (Z.N : Ω → ℝ) x + 6 * r.a * Z.nu * (Z.Y : Ω → ℝ) x) * (n : Ω → ℝ) x)
      rw [w1, ← hp, ← Nu]
      have e1 : ⟪S.grad X.N x, S.grad n x⟫ - ⟪S.grad Z.N x, S.grad n x⟫ = ‖S.grad n x‖ ^ 2 := by
        rw [← inner_sub_left, ← real_inner_self_eq_norm_sq, show S.grad n x = S.grad X.N x - S.grad Z.N x from S.grad_sub X.N Z.N x]
      have e2 : ‖S.grad w x‖ ^ 2 = r.a ^ 2 * (n : Ω → ℝ) x ^ 2 * (X.phi : Ω → ℝ) x ^ 4 * ‖X.F x‖ ^ 2 := by rw [hs', norm_smul, norm_neg, mul_pow, Real.norm_eq_abs, sq_abs]; ring
      have p := X.pos x
      have b1 : 2 * r.a ^ 2 * r.eps * ‖X.F x‖ ^ 2 ≤ X.well x := by
        have h1 := wt_eps X.law (norm_nonneg (X.F x))
        have h2 := rho_nonneg G p x; have h3 := str_nonneg G p x; have h4 := G.hbe
        have h5 : 0 ≤ 2 * ‖X.bend x‖ ^ 2 / (X.phi : Ω → ℝ) x ^ 12 := by positivity
        have h6 := mul_le_mul_of_nonneg_left h1 (show 0 ≤ 4 * r.a ^ 2 by positivity)
        have h7 : X.law.eps = r.eps := rfl
        rw [h7] at h6
        rw [Held.well]; linarith
      have b2 := mul_le_mul_of_nonneg_right b1 (show 0 ≤ (X.phi : Ω → ℝ) x ^ 6 * (n : Ω → ℝ) x ^ 2 by positivity)
      rw [e2, wx]
      have e3 : ⟪S.grad X.N x, S.grad n x⟫ = ⟪S.grad Z.N x, S.grad n x⟫ + ‖S.grad n x‖ ^ 2 := by linarith
      rw [e3, nx] at *
      nlinarith)
    rw [i3, iab, integral_add (good_cmul 2 gG).int (good_cmul (2 * r.eps) gH).int, integral_const_mul, integral_const_mul] at le
    show 2 * G2 + 2 * r.eps * Hh + 6 * (r.a * X.nu) * J ≤ 0
    linarith
  -- the potential against the clock
  let c := (∫ x, (X.phi : Ω → ℝ) x ^ 6 * (w : Ω → ℝ) x ∂S.vol) / room S X.phi
  let w' : S.Fn := w - algebraMap ℝ S.Fn c
  have wx' : ∀ x, (w' : Ω → ℝ) x = (w : Ω → ℝ) x - c := fun x => rfl
  have w0 : ∫ x, (X.phi : Ω → ℝ) x ^ 6 * (w' : Ω → ℝ) x ∂S.vol = 0 := by
    have e : ∀ x, (X.phi : Ω → ℝ) x ^ 6 * (w' : Ω → ℝ) x = (X.phi : Ω → ℝ) x ^ 6 * (w : Ω → ℝ) x - c * (X.phi : Ω → ℝ) x ^ 6 := fun x => by rw [wx']; ring
    simp only [e]
    rw [integral_sub (p6.mul gw).int (good_cmul c p6).int, integral_const_mul]
    have : ∫ x, (X.phi : Ω → ℝ) x ^ 6 ∂S.vol = room S X.phi := rfl
    rw [this]; simp only [c]; field_simp; ring
  have J' : J = ∫ x, (X.phi : Ω → ℝ) x ^ 6 * ((w' : Ω → ℝ) x * (n : Ω → ℝ) x) ∂S.vol := by
    have e : ∀ x, (X.phi : Ω → ℝ) x ^ 6 * ((w' : Ω → ℝ) x * (n : Ω → ℝ) x) = (X.phi : Ω → ℝ) x ^ 6 * ((w : Ω → ℝ) x * (n : Ω → ℝ) x) - c * ((X.phi : Ω → ℝ) x ^ 6 * (n : Ω → ℝ) x) := fun x => by rw [wx']; ring
    simp only [e]
    rw [integral_sub gJ.int (good_cmul c (p6.mul gn)).int, integral_const_mul, n0, mul_zero, sub_zero]
  have po1 := hpo n n0
  have po2 := hpo w' w0
  have gg : ∀ x, S.grad w' x = S.grad w x := fun x => S.grad_shift w c x
  simp only [gg] at po2
  have J2 : J ^ 2 ≤ (C1 ^ 2 * √(Hh * G2)) ^ 2 := by
    have q := cs (μ := S.vol) (p6.mul (S.good w').sq) (p6.mul gn.sq) (p6.mul ((S.good w').mul gn)) (fun x => mul_nonneg (pp x).le (sq_nonneg _)) (fun x => mul_nonneg (pp x).le (sq_nonneg _)) fun x => le_of_eq (by ring)
    rw [← J'] at q
    refine q.trans ?_
    rw [mul_pow, Real.sq_sqrt (mul_nonneg H0 G20)]
    calc _ ≤ (C1 ^ 2 * Hh) * (C1 ^ 2 * G2) := mul_le_mul po2 po1 (integral_nonneg fun x => mul_nonneg (pp x).le (sq_nonneg _)) (by positivity)
      _ = _ := by ring
  have J3 : |J| ≤ C1 ^ 2 * √(Hh * G2) := abs_le_of_sq_le_sq J2 (by positivity)
  have a0 := r.ha
  have zero := deep_num (H := Hh) (G2 := G2) (J := √(Hh * G2)) (k := 3 * (r.a * X.nu * C1 ^ 2)) r.he (by positivity) G20 H0 (by rw [Real.sq_sqrt (mul_nonneg H0 G20)]) (by
    rw [abs_of_nonneg (Real.sqrt_nonneg _)]
    have h1 := (abs_le.1 J3).1
    have h2 := mul_le_mul_of_nonneg_left h1 (show 0 ≤ 6 * (r.a * X.nu) by positivity)
    linarith) hk
  have n2 : ∫ x, (X.phi : Ω → ℝ) x ^ 6 * (n : Ω → ℝ) x ^ 2 ∂S.vol = 0 := by
    refine le_antisymm (po1.trans ?_) (integral_nonneg fun x => mul_nonneg (pp x).le (sq_nonneg _))
    show C1 ^ 2 * G2 ≤ 0
    rw [zero, mul_zero]
  have z := (integral_eq_zero_iff_of_nonneg (fun x => mul_nonneg (pp x).le (sq_nonneg _)) (p6.mul gn.sq).int).1 n2
  filter_upwards [z, sl] with x hx hs'
  have h0 : (n : Ω → ℝ) x = 0 := pow_eq_zero_iff two_ne_zero |>.1 ((mul_eq_zero.1 hx).resolve_left (pp x).ne')
  rw [h0, mul_zero, zero_mul, neg_zero, zero_smul, show S.grad w x = S.grad X.Y x - S.grad Z.Y x from S.grad_sub X.Y Z.Y x] at hs'
  rw [nx] at h0
  exact ⟨sub_eq_zero.1 h0, sub_eq_zero.1 hs'⟩

/-- the first set's conditions are the stricter ones -/
lemma Mild.two {X : State S r G} {m M y q tau : ℝ} (hm : 0 < m) (h : Mild X m M y q tau) : Mild2 X m M y q tau := ⟨h.shallow, h.dense.trans_le (mul_le_mul_of_nonneg_left (by
  have : 0 ≤ X.stir := div_nonneg (integral_nonneg fun x => by positivity) (integral_nonneg fun x => by positivity)
  linarith) hm.le)⟩

theorem w2 : W2 := fun Ω _ K S r G X Z m M y q tau hv hm y0 hs hc hn hM => a2 Ω K S r G X Z m M y q tau hv hm y0 hs hc hn (hM.two hm)

theorem w3 : W3 := fun Ω _ K S r G X Z m M y q tau hv hm y0 hs hX hZ hn hMX hMZ => a3 Ω K S r G X Z m M y q tau hv hm y0 hs hX hZ hn (hMX.two hm) (hMZ.two hm)

end OWH16
