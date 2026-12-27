import LCC15_Core
/-! THE CORE, second half: the squares are at most first order in the moving data times what they are squares of; so they are first order themselves. -/
open MeasureTheory Set Filter Topology
namespace LCC15
open LCC1 LCC2 LCC3 LCC13
section cont
variable {r b L N1 N2 β β' Q Y1 Y2 H1 H2 W1 W2 g1 g2 p1 p2 : ℝ → ℝ} (G κ c1 ν : ℝ) (hr : Continuous r) (r0 : ∀ x, r x ≠ 0) (hb : Continuous b) (b0 : ∀ x, b x ≠ 0) (hL : Continuous L) (L0 : ∀ x, L x ≠ 0) (h1 : Continuous N1) (h2 : Continuous N2) (hβ : Continuous β) (hβ' : Continuous β')
include hr r0 hb h1 hβ hβ' in
lemma cont_pL (y1 : Continuous Y1) (e1 : Continuous H1) : Continuous fun x => pL G (r x) (b x) (N1 x) (β x) (β' x) κ c1 ν (Y1 x) (H1 x) := by
  have a : Continuous fun x => b x * N1 x / r x := (hb.mul h1).div₀ hr r0
  unfold pL; fun_prop
include hr hb b0 hL L0 h1 h2 hβ in
lemma cont_pQ (hQ : Continuous Q) : Continuous fun x => pQ (r x) (b x) (L x) (N1 x) (N2 x) (β x) (Q x) := by
  have a : Continuous fun x => 6 * r x * Q x ^ 2 / b x ^ 3 := (by fun_prop : Continuous fun x => 6 * r x * Q x ^ 2).div₀ (hb.pow 3) fun x => pow_ne_zero 3 (b0 x)
  have a2 : Continuous fun x => N2 x / L x ^ 3 := h2.div₀ (hL.pow 3) fun x => pow_ne_zero 3 (L0 x)
  have a3 : Continuous fun x => 1 / L x ^ 4 := continuous_const.div₀ (hL.pow 4) fun x => pow_ne_zero 4 (L0 x)
  unfold pQ; fun_prop
include hr hb hL h1 h2 in
lemma cont_pC (w1 : Continuous W1) (w2 : Continuous W2) (q1 : Continuous g1) (q2 : Continuous g2) (e1 : Continuous p1) (e2 : Continuous p2) : Continuous fun x => pC G (r x) (b x) (L x) (N1 x) (N2 x) (W1 x) (W2 x) (g1 x) (g2 x) (p1 x) (p2 x) := by
  unfold pC; fun_prop
include hr r0 hb hL L0 h1 h2 hβ hβ' in
lemma cont_pR (y1 : Continuous Y1) (y2 : Continuous Y2) (e1 : Continuous H1) (e2 : Continuous H2) : Continuous fun x => pR G (r x) (b x) (L x) (N1 x) (N2 x) (β x) (β' x) κ c1 ν (Y1 x) (Y2 x) (H1 x) (H2 x) := by
  have a : Continuous fun x => (b x * L x * N2 x - b x * N1 x) / r x := (by fun_prop : Continuous fun x => b x * L x * N2 x - b x * N1 x).div₀ hr r0
  have a2 : Continuous fun x => 1 / L x ^ 2 := continuous_const.div₀ (hL.pow 2) fun x => pow_ne_zero 2 (L0 x)
  have a3 : Continuous fun x => 1 / L x ^ 3 := continuous_const.div₀ (hL.pow 3) fun x => pow_ne_zero 3 (L0 x)
  unfold pR; fun_prop
end cont
/-- seven sums in one -/
lemma Rd7 {A : ℝ} {f1 f2 f3 f4 f5 f6 f7 : ℝ → ℝ} (a b c' : ℝ) (c1 : Continuous f1) (c2 : Continuous f2) (c3 : Continuous f3) (c4 : Continuous f4) (c5 : Continuous f5) (c6 : Continuous f6) (c7 : Continuous f7) :
    Rd A (fun x => f1 x + f2 x + f3 x + f4 x + a * f5 x - b * f6 x - c' * f7 x) = Rd A f1 + Rd A f2 + Rd A f3 + Rd A f4 + a * Rd A f5 - b * Rd A f6 - c' * Rd A f7 := by
  rw [Rd_sub (by fun_prop) (by fun_prop), Rd_sub (by fun_prop) (by fun_prop), Rd_add (by fun_prop) (by fun_prop), Rd_add (by fun_prop) c4, Rd_add (by fun_prop) c3, Rd_add c1 c2, Rd_mul, Rd_mul, Rd_mul]
namespace Fm
variable {ι : Type*} {k : ℕ}
namespace Duo
variable {A : ℝ} {c : Par} {m h : Fin k → ℝ → ℝ} {l : Filter ι} {e o : ι → ℝ} {F1 F2 : Fm ι k} (D : Duo A c m h l e o F1 F2)
include D
lemma cLL (i : ι) : Continuous (L F1 F2 i) := (D.tbe i).cont.rexp
omit D in
lemma LL0 (F1 F2 : Fm ι k) (i : ι) (x : ℝ) : L F1 F2 i x ≠ 0 := (Real.exp_pos _).ne'
/-- what the second's two defects read of the two tests -/
lemma small_D : On l (fun i => e i * ω A c e F1 F2 i) fun i => (mid c F1 F2).en A c m i (fun x => F2.N i x - F1.N i x * (1 / L F1 F2 i x)) (fun x => F2.N' i x - (F1.N' i x * (1 / L F1 F2 i x) + F1.N i x * (1 / L F1 F2 i x * -be' F1 F2 i x)))
    + (mid c F1 F2).cl A c m i (fun x => 2 * be F1 F2 i x) fun x => 2 * be' F1 F2 i x := by
  have hA := D.hA.le
  have zω : On l (ω A c e F1 F2) (z A F1 F2) := D.sz'.trans D.ωs
  have hz : Od l (ω A c e F1 F2) (be F1 F2) := (hn_od D.hA D.tbe).trans zω
  have hz' : O1 A l (ω A c e F1 F2) (be' F1 F2) := (hn_o1 D.hA D.tbe).trans zω
  -- one over the ratio
  have iL : Tw l (ω A c e F1 F2) (fun i x => 1 / L F1 F2 i x) fun _ _ => 1 := by
    have a : Tw l (ω A c e F1 F2) (fun i x => -be F1 F2 i x) fun _ _ => 0 := ⟨(D.nB.bd (.one D.ol (.self o))).neg, .const 0, hz.neg.congr fun i x => (sub_zero _).symm⟩
    have b := a.exp
    simp only [Real.exp_zero, Real.exp_neg] at b
    simp only [one_div]; exact b
  have ciL : ∀ i, Continuous fun x => 1 / L F1 F2 i x := fun i => continuous_const.div₀ (D.cLL i) (LL0 F1 F2 i)
  have f1 : Od l (ω A c e F1 F2) fun i x => F2.N i x - F1.N i x * (1 / L F1 F2 i x) := ((D.yN.trans D.ωy).sub (Od.bd_mul D.bN iL.d)).congr fun i x => by unfold nn; ring
  have f2 : O1 A l (ω A c e F1 F2) fun i x => F2.N' i x - (F1.N' i x * (1 / L F1 F2 i x) + F1.N i x * (1 / L F1 F2 i x * -be' F1 F2 i x)) := by
    have a : O1 A l (ω A c e F1 F2) fun i x => -(F1.N' i x * (1 / L F1 F2 i x - 1)) := ((Od.bd_mul D.bN' iL.d).neg).o1 hA
    have b : O1 A l (ω A c e F1 F2) fun i x => (F1.N i x * (1 / L F1 F2 i x)) * be' F1 F2 i x := O1.bd_mul hA (fun i => (D.E1.cN i).mul (ciL i)) (fun i => (D.tbe i).c) (D.bN.mul iL.bl) hz'
    have cn' : ∀ i, Continuous (nn' F1 F2 i) := fun i => (D.tnn i).c
    have ca : ∀ i, Continuous fun x => -(F1.N' i x * (1 / L F1 F2 i x - 1)) := fun i => ((D.E1.cN' i).mul ((ciL i).sub continuous_const)).neg
    have cb : ∀ i, Continuous fun x => (F1.N i x * (1 / L F1 F2 i x)) * be' F1 F2 i x := fun i => ((D.E1.cN i).mul (ciL i)).mul (D.tbe i).c
    exact (O1.add hA (f := fun i x => nn' F1 F2 i x + -(F1.N' i x * (1 / L F1 F2 i x - 1))) (fun i => (cn' i).add (ca i)) cb (O1.add hA cn' ca (D.yN'.trans D.ωy) a) b).congr fun i x => by unfold nn'; ring
  have a := D.en_mid.at D.t2 f1 f2
  have g1 : Od l (ω A c e F1 F2) fun i x => 2 * be F1 F2 i x := .bd_mul (.const 2) hz
  have g2 : O1 A l (ω A c e F1 F2) fun i x => 2 * be' F1 F2 i x := O1.bd_mul hA (fun _ => continuous_const) (fun i => (D.tbe i).c) (.const 2) hz'
  exact a.add (D.cl_mid.at (fun i => (D.tbe i).smul 2) g1 g2)
/-- the flux's difference against the pull that is left -/
lemma small_P : On l (fun i => e i * ω A c e F1 F2 i) fun i => Rd A fun x => ((mid c F1 F2).P i x - (low c F1 F2).P i x) * (F2.N i x * F1.r i x * F2.b i x * (mid c F1 F2).g c i x - F1.N i x * F1.r i x * F1.b i x * (low c F1 F2).g c i x - dY' c F1 F2 i x) := by
  have hA := D.hA.le
  have a : Od l (ω A c e F1 F2) fun i x => (mid c F1 F2).P i x - (low c F1 F2).P i x := by
    have t : Tw l (ω A c e F1 F2) (fun i x => (mid c F1 F2).p i x * F2.b i x ^ 2) fun i x => (low c F1 F2).p i x * F1.b i x ^ 2 := (D.tp.trans D.ωt).mul ((D.twb.trans (D.sz'.trans D.ωs)).pow 2)
    refine t.d.congr fun i x => ?_
    have h1 : (mid c F1 F2).p i x * F2.b i x ^ 2 = (mid c F1 F2).P i x := div_mul_cancel₀ _ (pow_pos (F2.b0 i x) 2).ne'
    have h2 : (low c F1 F2).p i x * F1.b i x ^ 2 = (low c F1 F2).P i x := div_mul_cancel₀ _ (pow_pos (F1.b0 i x) 2).ne'
    rw [h1, h2]
  have b : Od l e fun i x => F2.N i x * F1.r i x * F2.b i x * (mid c F1 F2).g c i x - F1.N i x * F1.r i x * F1.b i x * (low c F1 F2).g c i x - dY' c F1 F2 i x := by
    have t : Od l e fun i x => (F2.N i x * F2.b i x) * (-((F2.r i x - F1.r i x) * (mid c F1 F2).g c i x) + F2.r i x * ((mid c F1 F2).g c i x - F2.g c i x)) :=
      .bd_mul (D.twN.bl.mul D.twb.bl) ((D.r.mul_bd D.mlg.bl).neg.add (.bd_mul D.twr.bl D.mg))
    refine t.congr fun i x => ?_
    rw [D.lowg]; unfold dY'; ring
  have ca : ∀ i, Continuous fun x => (mid c F1 F2).P i x - (low c F1 F2).P i x := fun i => (D.cmP i).sub (D.clP i)
  have cb : ∀ i, Continuous fun x => F2.N i x * F1.r i x * F2.b i x * (mid c F1 F2).g c i x - F1.N i x * F1.r i x * F1.b i x * (low c F1 F2).g c i x - dY' c F1 F2 i x := fun i =>
    ((((((D.E2.cN i).mul (D.E1.cr i)).mul (D.E2.cb i)).mul (D.cmid.g c i))).sub ((((D.E1.cN i).mul (D.E1.cr i)).mul (D.E1.cb i)).mul (D.clow.g c i))).sub (D.tdY i).c
  exact (On.sum hA ca cb a (b.o1 hA)).trans (.le fun i => by rw [mul_comm])
/-- THE INEQUALITY: the squares, summed, are at most small -/
theorem squares : ∃ c0 > 0, ∃ T : ι → ℝ, (∀ᶠ i in l, c0 * (z A F1 F2 i ^ 2 + Rd A fun x => ((mid c F1 F2).g c i x - (low c F1 F2).g c i x) ^ 2) ≤ T i)
    ∧ On l (fun i => e i * ω A c e F1 F2 i + |o i| * (ω A c e F1 F2 i * ω A c e F1 F2 i)) T := by
  have hA := D.hA.le
  obtain ⟨c0, c00, kB⟩ := D.kB
  have lL : Lo l fun i x => L F1 F2 i x ^ 2 := (Lo.exp (D.nB.bd (.one D.ol (.self o)))).pow 2
  obtain ⟨a0, a00, low1⟩ := (D.lv.mul D.lN).mul lL
  have ee := c.he; have G := c.hG; have pi := Real.pi_pos
  have ω0 := D.ω0; have e0 := D.e0
  have big' : ∀ i, 0 ≤ e i * ω A c e F1 F2 i + |o i| * (ω A c e F1 F2 i * ω A c e F1 F2 i) := fun i => by have := ω0 i; have := e0 i; positivity
  have k1 : On l (fun i => e i * ω A c e F1 F2 i + |o i| * (ω A c e F1 F2 i * ω A c e F1 F2 i)) fun i => e i * ω A c e F1 F2 i := .le fun i => by
    rw [abs_of_nonneg (big' i), abs_of_nonneg (mul_nonneg (e0 i) (ω0 i))]; have : 0 ≤ |o i| * (ω A c e F1 F2 i * ω A c e F1 F2 i) := by have := ω0 i; positivity
    linarith
  have zz : ∀ i, z A F1 F2 i * z A F1 F2 i ≤ ω A c e F1 F2 i * ω A c e F1 F2 i := fun i => by
    have a := z0 A F1 F2 i
    have b : z A F1 F2 i ≤ ω A c e F1 F2 i := by have := e0 i; have := j0 A c F1 F2 i; have := y0 A F1 F2 i; unfold ω σ s; linarith
    exact mul_le_mul b b a (ω0 i)
  have k2 : On l (fun i => e i * ω A c e F1 F2 i + |o i| * (ω A c e F1 F2 i * ω A c e F1 F2 i)) fun i => o i * (z A F1 F2 i * z A F1 F2 i) := .le fun i => by
    have p := mul_self_nonneg (z A F1 F2 i)
    rw [abs_of_nonneg (big' i), abs_mul, abs_of_nonneg p]
    have := mul_le_mul_of_nonneg_left (zz i) (abs_nonneg (o i)); have := mul_nonneg (e0 i) (ω0 i); linarith
  have cL := D.cLL; have cb := fun i => (D.tbe i).cont; have cb' := fun i => (D.tbe i).c
  have r0 := fun i x => (D.E1.r0 i x).ne'; have b0 := fun i x => (F1.b0 i x).ne'
  have cR := fun i => cont_pR c.G (F1.ka i) (F1.c1 i) (F1.nu i) (D.E1.cr i) (r0 i) (D.E1.cb i) (cL i) (LL0 F1 F2 i) (D.E1.cN i) (D.E2.cN i) (cb i) (cb' i) (D.E1.cY i) (D.E2.cY i) (D.clow.H c i) (D.cmid.H c i)
  have cLd := fun i => cont_pL c.G (F1.ka i) (F1.c1 i) (F1.nu i) (D.E1.cr i) (r0 i) (D.E1.cb i) (D.E1.cN i) (cb i) (cb' i) (D.E1.cY i) (D.clow.H c i)
  have cQ := fun i => cont_pQ (D.E1.cr i) (D.E1.cb i) (b0 i) (cL i) (LL0 F1 F2 i) (D.E1.cN i) (D.E2.cN i) (cb i) (D.E1.cQ i)
  have cC := fun i => cont_pC c.G (D.E1.cr i) (D.E1.cb i) (cL i) (D.E1.cN i) (D.E2.cN i) (D.clow.W c i) (D.cmid.W c i) (D.clow.g c i) (D.cmid.g c i) (D.clow.p i) (D.cmid.p i)
  -- what is small
  have S1 := D.small_D.trans k1
  have S2 := (Dq.on hA cR D.cqq D.small_R D.zq).trans k2
  have S3 : On l (fun i => e i * ω A c e F1 F2 i + |o i| * (ω A c e F1 F2 i * ω A c e F1 F2 i)) fun i => (F2.c1 i - F1.c1 i) * Rd A fun x => be F1 F2 i x * (mid c F1 F2).v i x := by
    obtain ⟨C, C0, a⟩ := D.dc.mul D.even_vol
    obtain ⟨C', C0', b⟩ := D.ωo
    refine ⟨C * (1 + C'), by positivity, ?_⟩
    filter_upwards [a, b] with i a b
    refine a.trans ?_
    have w0 := ω0 i; have q0 := e0 i; have z' := mul_self_nonneg (z A F1 F2 i)
    rw [abs_of_nonneg w0] at b
    rw [abs_of_nonneg (big' i), abs_of_nonneg (mul_nonneg w0 (add_nonneg q0 z')), mul_assoc]
    refine mul_le_mul_of_nonneg_left ?_ C0
    have h1 := mul_le_mul_of_nonneg_left (zz i) w0
    have h2 := mul_le_mul_of_nonneg_right b (mul_nonneg w0 w0)
    have h3 := mul_nonneg C0' (mul_nonneg q0 w0)
    have h4 : 0 ≤ |o i| * (ω A c e F1 F2 i * ω A c e F1 F2 i) := by positivity
    nlinarith
  have S4 := D.pairing.trans k1
  have S5 := D.small_P.trans k1
  refine ⟨min c0 (2 * c.eps * a0), by positivity, _, ?_, (((S1.sub S2).sub (S3.cmul 2)).add (S4.cmul (16 * Real.pi * c.G))).add (S5.cmul (16 * Real.pi * c.G))⟩
  filter_upwards [kB, low1] with i kB low1
  have key := D.key i
  have cd : ∀ x, dens c F1 F2 i x = _ := fun x => rfl
  have mv := D.cmid.v i; have v1 := D.E1.cv i; have dy := (D.tdY i).cont; have dy' := (D.tdY i).c; have P1 := D.clP i; have P2 := D.cmP i
  have g1 := D.clow.g c i; have g2 := D.cmid.g c i; have n1 := D.E1.cN i; have n2 := D.E2.cN i; have rr := D.E1.cr i; have bb1 := D.E1.cb i; have bb2 := D.E2.cb i; have b1 := cb i
  have sum := Rd7 (A := A) (2 * (F2.c1 i - F1.c1 i)) (16 * Real.pi * c.G) (16 * Real.pi * c.G) (cLd i) (cQ i) (cC i) (cR i) (show Continuous fun x => be F1 F2 i x * (mid c F1 F2).v i x from b1.mul mv)
    (show Continuous fun x => ((mid c F1 F2).P i x - (low c F1 F2).P i x) * dY' c F1 F2 i x + F1.nu i * (((mid c F1 F2).v i x - F1.v i x) * dY F1 F2 i x) by fun_prop)
    (show Continuous fun x => ((mid c F1 F2).P i x - (low c F1 F2).P i x) * (F2.N i x * F1.r i x * F2.b i x * (mid c F1 F2).g c i x - F1.N i x * F1.r i x * F1.b i x * (low c F1 F2).g c i x - dY' c F1 F2 i x) by fun_prop)
  have dn : Rd A (dens c F1 F2 i) = _ := sum
  have pr : Rd A (fun x => ((mid c F1 F2).P i x - (low c F1 F2).P i x) * dY' c F1 F2 i x + F1.nu i * (((mid c F1 F2).v i x - F1.v i x) * dY F1 F2 i x)) = Rd A (fun x => ((mid c F1 F2).P i x - (low c F1 F2).P i x) * dY' c F1 F2 i x) + F1.nu i * Rd A fun x => ((mid c F1 F2).v i x - F1.v i x) * dY F1 F2 i x := by
    rw [Rd_add (by fun_prop) (by fun_prop), Rd_mul]
  rw [pr] at dn
  -- the leading part
  have lead : c0 * z A F1 F2 i ^ 2 ≤ Rd A fun x => pL c.G (F1.r i x) (F1.b i x) (F1.N i x) (be F1 F2 i x) (be' F1 F2 i x) (F1.ka i) (F1.c1 i) (F1.nu i) (F1.Y i x) ((low c F1 F2).H c i x) := by
    have a := kB _ _ (D.tbe i)
    have hz : z A F1 F2 i ^ 2 = Rd A fun x => be F1 F2 i x ^ 2 + be' F1 F2 i x ^ 2 := hn_sq hA
    rw [hz]
    refine a.trans_eq ?_
    have a1 : Continuous fun x => F1.b i x * F1.N i x / F1.r i x := (bb1.mul n1).div₀ rr (r0 i)
    have hh := D.E1.cH i; have yy := D.E1.cY i; have bb' := cb' i
    rw [← Rd_mul, ← Rd_add (by fun_prop) (by fun_prop), D.lowH]
    exact Rd_congr fun x => by unfold pL v; ring
  -- unequal growth
  have grow : 0 ≤ Rd A fun x => pQ (F1.r i x) (F1.b i x) (L F1 F2 i x) (F1.N i x) (F2.N i x) (be F1 F2 i x) (F1.Q i x) := Rd_nonneg hA fun x => by
    have h1 := Real.add_one_le_exp ((4 : ℕ) * be F1 F2 i x)
    have h2 := Real.add_one_le_exp (-(4 : ℕ) * be F1 F2 i x)
    rw [← (pow_ex _ 4).1] at h1; rw [← (pow_ex _ 4).2] at h2
    push_cast at h1 h2
    have p1 : 0 ≤ L F1 F2 i x ^ 4 - 1 - 4 * be F1 F2 i x := by unfold L; linarith
    have p2 : 0 ≤ 1 / L F1 F2 i x ^ 4 - 1 + 4 * be F1 F2 i x := by unfold L; linarith
    have q1 := D.E1.r0 i x; have q2 := F1.b0 i x; have q3 := D.E1.N0 i x; have q4 := D.E2.N0 i x; have q5 : 0 < L F1 F2 i x := Real.exp_pos _
    unfold pQ; positivity
  -- the push
  have push' : 2 * c.eps * a0 * Rd A (fun x => ((mid c F1 F2).g c i x - (low c F1 F2).g c i x) ^ 2) ≤ Rd A fun x => pC c.G (F1.r i x) (F1.b i x) (L F1 F2 i x) (F1.N i x) (F2.N i x) ((low c F1 F2).W c i x) ((mid c F1 F2).W c i x) ((low c F1 F2).g c i x) ((mid c F1 F2).g c i x) ((low c F1 F2).p i x) ((mid c F1 F2).p i x) := by
    rw [← Rd_mul]
    refine Rd_mono hA (by fun_prop) (cC i) fun x => ?_
    have t := D.E1.th0 i
    have w1 := Ws_convex c t ((mid c F1 F2).p i x) ((low c F1 F2).p i x)
    have w2 := Ws_convex c t ((low c F1 F2).p i x) ((mid c F1 F2).p i x)
    have w1' : c.eps / (8 * Real.pi * c.G) * ((low c F1 F2).g c i x - (mid c F1 F2).g c i x) ^ 2 ≤ (low c F1 F2).W c i x - (mid c F1 F2).W c i x - (mid c F1 F2).g c i x * ((low c F1 F2).p i x - (mid c F1 F2).p i x) := w1
    have w2' : c.eps / (8 * Real.pi * c.G) * ((mid c F1 F2).g c i x - (low c F1 F2).g c i x) ^ 2 ≤ (mid c F1 F2).W c i x - (low c F1 F2).W c i x - (low c F1 F2).g c i x * ((mid c F1 F2).p i x - (low c F1 F2).p i x) := w2
    have q0 : 0 ≤ c.eps / (8 * Real.pi * c.G) * ((low c F1 F2).g c i x - (mid c F1 F2).g c i x) ^ 2 := by positivity
    have q1 := D.E1.r0 i x; have q2 := F1.b0 i x; have q3 := D.E1.N0 i x; have q4 := D.E2.N0 i x; have q5 : 0 < L F1 F2 i x := Real.exp_pos _
    have l1 : a0 ≤ F1.r i x * F1.b i x ^ 3 * F1.N i x * L F1 F2 i x ^ 2 := low1 x
    set d := ((mid c F1 F2).g c i x - (low c F1 F2).g c i x) ^ 2 with hd
    have d0 : 0 ≤ d := sq_nonneg _
    unfold pC
    have s1 : 0 ≤ F2.N i x * L F1 F2 i x * ((low c F1 F2).W c i x - (mid c F1 F2).W c i x - (mid c F1 F2).g c i x * ((low c F1 F2).p i x - (mid c F1 F2).p i x)) := mul_nonneg (by positivity) (q0.trans w1')
    have s2 := mul_le_mul_of_nonneg_left w2' (show 0 ≤ F1.N i x * L F1 F2 i x ^ 2 by positivity)
    have s3 := mul_le_mul_of_nonneg_left (show F1.N i x * L F1 F2 i x ^ 2 * (c.eps / (8 * Real.pi * c.G) * d) ≤ F2.N i x * L F1 F2 i x * ((low c F1 F2).W c i x - (mid c F1 F2).W c i x - (mid c F1 F2).g c i x * ((low c F1 F2).p i x - (mid c F1 F2).p i x)) + F1.N i x * L F1 F2 i x ^ 2 * ((mid c F1 F2).W c i x - (low c F1 F2).W c i x - (low c F1 F2).g c i x * ((mid c F1 F2).p i x - (low c F1 F2).p i x)) by linarith) (show 0 ≤ 16 * Real.pi * c.G * (F1.r i x * F1.b i x ^ 3) by positivity)
    refine le_trans ?_ s3
    have e1 : 16 * Real.pi * c.G * (F1.r i x * F1.b i x ^ 3) * (F1.N i x * L F1 F2 i x ^ 2 * (c.eps / (8 * Real.pi * c.G) * d)) = 2 * c.eps * (F1.r i x * F1.b i x ^ 3 * F1.N i x * L F1 F2 i x ^ 2) * d := by field_simp; ring
    rw [e1]
    gcongr
  have m1 : min c0 (2 * c.eps * a0) * z A F1 F2 i ^ 2 ≤ c0 * z A F1 F2 i ^ 2 := mul_le_mul_of_nonneg_right (min_le_left _ _) (sq_nonneg _)
  have m2 : min c0 (2 * c.eps * a0) * Rd A (fun x => ((mid c F1 F2).g c i x - (low c F1 F2).g c i x) ^ 2) ≤ 2 * c.eps * a0 * Rd A (fun x => ((mid c F1 F2).g c i x - (low c F1 F2).g c i x) ^ 2) := mul_le_mul_of_nonneg_right (min_le_right _ _) (Rd_nonneg hA fun x => sq_nonneg _)
  rw [mul_add]
  rw [dn] at key
  linarith
end Duo
end Fm
end LCC15
