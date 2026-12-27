import LCC15_Both
/-! THE CLOCK: the clocks' rates of two families are no further apart than their moving data, shapes and pulls. -/
open MeasureTheory Set Filter Topology
namespace LCC15
open LCC1 LCC2 LCC3 LCC13
section general
variable {ι : Type*} {l : Filter ι} {e z o : ι → ℝ} {A : ℝ} {f : ι → ℝ → ℝ}
lemma O2.on (hA : 0 ≤ A) (h : O2 A l e f) : On l (fun i => e i * e i) fun i => Rd A fun x => f i x ^ 2 := by
  obtain ⟨C, C0, h⟩ := h
  refine ⟨C ^ 2, by positivity, h.mono fun i hi => ?_⟩
  rw [abs_of_nonneg (Rd_nonneg hA fun x => sq_nonneg _), abs_mul]; exact hi.trans_eq (by ring)
/-- divided by a number that stays above zero -/
lemma On.over {a V : ι → ℝ} (h : On l e fun i => a i * V i) (v : ∃ v0 > 0, ∀ᶠ i in l, v0 ≤ V i) : On l e a := by
  obtain ⟨C, C0, h⟩ := h; obtain ⟨v0, p, v⟩ := v
  refine ⟨C / v0, by positivity, ?_⟩
  filter_upwards [h, v] with i a b
  rw [abs_mul, abs_of_pos (p.trans_le b)] at a
  rw [div_mul_eq_mul_div, le_div_iff₀ p]
  exact (mul_le_mul_of_nonneg_left b (abs_nonneg _)).trans a
lemma Lo.sum (hA : 0 < A) (cf : ∀ i, Continuous (f i)) (h : Lo l f) : ∃ v0 > 0, ∀ᶠ i in l, v0 ≤ Rd A (f i) := by
  obtain ⟨c, c0, h⟩ := h
  exact ⟨A * c, by positivity, h.mono fun i hi => by rw [← Rd_const]; exact Rd_mono hA.le continuous_const (cf i) hi⟩
end general
namespace Fm
variable {ι : Type*} {k : ℕ}
/-- the first with rate, potential and c1 of the second -/
noncomputable def lowN (c : Par) (F1 F2 : Fm ι k) : Fm ι k := { low c F1 F2 with N := F2.N, N' := F2.N', Y := F2.Y, c1 := F2.c1 }
/-- the weight of the rate in the clock's equation -/
noncomputable def aa (c : Par) (F : Fm ι k) (i : ι) (x : ℝ) : ℝ := F.v i x * (2 * (F.ka i + 6 * F.Q i x ^ 2 / F.b i x ^ 6) + 16 * Real.pi * c.G * F.H c i x)
/-- the clock's equation without potential and c1, for the rate n -/
noncomputable def L0 (A : ℝ) (c : Par) (m : Fin k → ℝ → ℝ) (F : Fm ι k) (i : ι) (n n' φ φ' : ℝ → ℝ) : ℝ :=
  -2 * Rd A (fun x => F.b i x / F.r i x * n' x * φ' x) - Rd A (fun x => aa c F i x * (n x * φ x))
    - 8 * Real.pi * c.G * Mat A m (fun j q => (2 * F.ga i j q - 1 / F.ga i j q) * n (F.X i j q)) (F.X i) φ
section L0
variable {A : ℝ} {c : Par} {m : Fin k → ℝ → ℝ} {F : Fm ι k} (cF : F.Cts)
include cF
lemma Cts.cn (c : Par) (i : ι) : Continuous (aa c F i) := by
  have a1 := cF.b i; have a2 := cF.Q i; have a5 := cF.H c i; have a6 := cF.v i
  have a7 : Continuous fun x => 6 * F.Q i x ^ 2 / F.b i x ^ 6 := (continuous_const.mul (a2.pow 2)).div₀ (a1.pow 6) fun x => (pow_pos (F.b0 i x) 6).ne'
  unfold aa; fun_prop
lemma Cts.cq (i : ι) (j : Fin k) : Continuous fun q => 2 * F.ga i j q - 1 / F.ga i j q := (continuous_const.mul (cF.ga i j)).sub (continuous_const.div₀ (cF.ga i j) fun q => (lt_of_lt_of_le one_pos (F.ga1 i j q)).ne')
lemma cl_L0 (i : ι) {φ φ' : ℝ → ℝ} (T : Tst A φ φ') : F.cl A c m i φ φ' = L0 A c m F i (F.N i) (F.N' i) φ φ' + F.c1 i * Rd A (fun x => F.v i x * φ x) - 24 * Real.pi * c.G * F.nu i * Rd A (fun x => F.v i x * F.Y i x * φ x) := by
  have cφ := T.cont; have a1 := cF.cn c i; have a2 := cF.N i; have a3 := cF.v i; have a4 := cF.Y i
  have e : Rd A (fun x => F.v i x * φ x * (2 * F.N i x * (F.ka i + 6 * F.Q i x ^ 2 / F.b i x ^ 6) - F.c1 i + 24 * Real.pi * c.G * F.nu i * F.Y i x + 16 * Real.pi * c.G * F.N i x * F.H c i x))
      = Rd A (fun x => aa c F i x * (F.N i x * φ x)) - F.c1 i * Rd A (fun x => F.v i x * φ x) + 24 * Real.pi * c.G * F.nu i * Rd A (fun x => F.v i x * F.Y i x * φ x) := by
    rw [← Rd_mul, ← Rd_mul, ← Rd_sub (by fun_prop) (by fun_prop), ← Rd_add (by fun_prop) (by fun_prop)]
    exact Rd_congr fun x => by unfold aa; ring
  unfold cl L0; rw [e]; ring
lemma L0_sub (mc : ∀ j, Continuous (m j)) (i : ι) {n1 n1' n2 n2' φ φ' : ℝ → ℝ} (T1 : Tst A n1 n1') (T2 : Tst A n2 n2') (T : Tst A φ φ') :
    L0 A c m F i (fun x => n2 x - n1 x) (fun x => n2' x - n1' x) φ φ' = L0 A c m F i n2 n2' φ φ' - L0 A c m F i n1 n1' φ φ' := by
  have cφ := T.cont; have c' := T.c; have a1 := cF.cn c i; have b1 := T1.cont; have b2 := T2.cont; have d1 := T1.c; have d2 := T2.c; have br := cF.br i; have cX := cF.X i
  have M := Mat_sub (A := A) mc (R1 := fun j q => (2 * F.ga i j q - 1 / F.ga i j q) * n1 (F.X i j q)) (R2 := fun j q => (2 * F.ga i j q - 1 / F.ga i j q) * n2 (F.X i j q)) (X := F.X i) (fun j => (cF.cq i j).mul (b1.comp (cX j))) (fun j => (cF.cq i j).mul (b2.comp (cX j))) cX cφ
  have e1 : Rd A (fun x => F.b i x / F.r i x * (n2' x - n1' x) * φ' x) = Rd A (fun x => F.b i x / F.r i x * n2' x * φ' x) - Rd A fun x => F.b i x / F.r i x * n1' x * φ' x := by
    rw [← Rd_sub (by fun_prop) (by fun_prop)]; exact Rd_congr fun x => by ring
  have e2 : Rd A (fun x => aa c F i x * ((n2 x - n1 x) * φ x))
      = Rd A (fun x => aa c F i x * (n2 x * φ x)) - Rd A fun x => aa c F i x * (n1 x * φ x) := by
    rw [← Rd_sub (by fun_prop) (by fun_prop)]; exact Rd_congr fun x => by ring
  unfold L0
  rw [e1, e2]
  have e3 : (fun j q => (2 * F.ga i j q - 1 / F.ga i j q) * n2 (F.X i j q) - (2 * F.ga i j q - 1 / F.ga i j q) * n1 (F.X i j q)) = fun j q => (2 * F.ga i j q - 1 / F.ga i j q) * (n2 (F.X i j q) - n1 (F.X i j q)) := by funext j q; ring
  rw [e3] at M
  rw [M]; ring
end L0
namespace Duo
variable {A : ℝ} {c : Par} {m h : Fin k → ℝ → ℝ} {l : Filter ι} {e o : ι → ℝ} {F1 F2 : Fm ι k} (D : Duo A c m h l e o F1 F2)
include D
lemma clowN : (lowN c F1 F2).Cts := ⟨D.E1.cr, D.E1.r0, D.E1.cB, D.E1.cB', D.E2.cN, D.E2.cN', D.E1.cQ, D.clP, D.E2.cY, D.E1.th0, D.E1.cX, D.E1.cw⟩
lemma nr1N : Nr A m l (s A e F1 F2) (mid c F1 F2) (lowN c F1 F2) := ⟨D.cmid, D.clowN, .self D.br, D.twb.trans D.sz', .self D.bQ, .self D.bka, D.lr, D.lr, D.lb2, D.lb, Od.zero.congr fun i p => (sub_self (F1.X i p.1.1 p.1.2)).symm, .self D.bw, D.lpb1, D.d1⟩
omit D in
lemma Nr.trans' {e e' : ι → ℝ} {F G : Fm ι k} (h : Nr A m l e F G) (k' : On l e' e) : Nr A m l e' F G := ⟨h.cF, h.cG, h.r.trans k', h.b.trans k', h.Q.trans k', h.ka.trans k', h.lr, h.lr', h.lb, h.lb', h.X.trans k', h.w.trans k', h.lpb, h.dens⟩
/-- THE DIFFERENCE OF THE TWO CLOCK EQUATIONS -/
theorem wL : Wk A l (σ A c e F1 F2) fun i φ φ' => L0 A c m (low c F1 F2) i (nn F1 F2 i) (nn' F1 F2 i) φ φ' + (F2.c1 i - F1.c1 i) * Rd A (fun x => F1.v i x * φ x) - 24 * Real.pi * c.G * F1.nu i * Rd A (fun x => F1.v i x * dY F1 F2 i x * φ x) := by
  have hA := D.hA.le
  have a := cl_near (c := c) hA D.m0 D.mc (Nr.trans' D.nr1N D.σs) (.self D.bnu) (show Tu A l (σ A c e F1 F2) ((mid c F1 F2).H c) ((lowN c F1 F2).H c) from D.uH) D.twN.bl D.twN'.bl D.lpN2 D.twY.bl D.bc2 rfl rfl rfl rfl
  have b := (D.cl_mid.trans D.se).trans D.σs
  refine (b.sub a).congr fun i φ φ' T => ?_
  have z := D.cl_low i T
  have e1 := cl_L0 (A := A) (c := c) (m := m) D.clowN i T
  have e2 := cl_L0 (A := A) (c := c) (m := m) D.clow i T
  have e3 := L0_sub (c := c) D.clow D.mc i (D.E1.tN i) (D.E2.tN i) T
  have v1 := D.E1.cv i; have y1 := D.E1.cY i; have y2 := D.E2.cY i; have cφ := T.cont
  have e4 : Rd A (fun x => F1.v i x * dY F1 F2 i x * φ x) = Rd A (fun x => F1.v i x * F2.Y i x * φ x) - Rd A fun x => F1.v i x * F1.Y i x * φ x := by
    rw [← Rd_sub (by fun_prop) (by fun_prop)]; exact Rd_congr fun x => by unfold dY; ring
  have e1' : (lowN c F1 F2).cl A c m i φ φ' = L0 A c m (low c F1 F2) i (F2.N i) (F2.N' i) φ φ' + F2.c1 i * Rd A (fun x => F1.v i x * φ x) - 24 * Real.pi * c.G * F1.nu i * Rd A (fun x => F1.v i x * F2.Y i x * φ x) := e1
  have e2' : (low c F1 F2).cl A c m i φ φ' = L0 A c m (low c F1 F2) i (F1.N i) (F1.N' i) φ φ' + F1.c1 i * Rd A (fun x => F1.v i x * φ x) - 24 * Real.pi * c.G * F1.nu i * Rd A (fun x => F1.v i x * F1.Y i x * φ x) := e2
  have e3' : L0 A c m (low c F1 F2) i (nn F1 F2 i) (nn' F1 F2 i) φ φ' = L0 A c m (low c F1 F2) i (F2.N i) (F2.N' i) φ φ' - L0 A c m (low c F1 F2) i (F1.N i) (F1.N' i) φ φ' := e3
  rw [z] at e2'
  rw [e1', e3', e4]; linarith
/-- the mean of the rates' difference -/
lemma mN : On l (s A e F1 F2) fun i => Rd A fun x => F1.v i x * nn F1 F2 i x := by
  have a := ((D.twv.d.mul_bd D.twN.bl).o1 D.hA.le).on D.hA.le
  refine ((D.pace.trans D.se).sub a).congr fun i => ?_
  have v1 := D.E1.cv i; have v2 := D.E2.cv i; have n1 := D.E1.cN i; have n2 := D.E2.cN i
  rw [← Rd_sub (by fun_prop) (by fun_prop), ← Rd_sub (by fun_prop) (by fun_prop)]
  exact Rd_congr fun x => by unfold nn; ring
lemma lV : ∃ v0 > 0, ∀ᶠ i in l, v0 ≤ Rd A (F1.v i) := D.lv.sum D.hA D.E1.cv
lemma yu : Od l (y A F1 F2) (uu F1 F2) := hn_od D.hA D.tuu
lemma nu_eq (i : ι) (x : ℝ) : F1.N i x * uu F1 F2 i x = nn F1 F2 i x := by unfold uu; have := (D.E1.N0 i x).ne'; field_simp
lemma yN' : O1 A l (y A F1 F2) (nn' F1 F2) := by
  have hA := D.hA.le
  have a : O1 A l (y A F1 F2) fun i x => F1.N' i x * uu F1 F2 i x := (Od.bd_mul D.bN' D.yu).o1 hA
  have b : O1 A l (y A F1 F2) fun i x => F1.N i x * uu' F1 F2 i x := O1.bd_mul hA D.E1.cN (fun i => (D.tuu i).c) D.bN (hn_o1 D.hA D.tuu)
  refine (O1.add hA (fun i => (D.E1.cN' i).mul (D.tuu i).cont) (fun i => (D.E1.cN i).mul (D.tuu i).c) a b).congr fun i x => ?_
  have := (D.E1.N0 i x).ne'
  show F1.N' i x * uu F1 F2 i x + F1.N i x * uu' F1 F2 i x = nn' F1 F2 i x
  unfold uu uu'; field_simp; ring
/-- c1 of the two -/
theorem dc : On l (ω A c e F1 F2) fun i => F2.c1 i - F1.c1 i := by
  have hA := D.hA.le
  have a := (D.wL.at (z := fun _ => 1) (φ := fun _ _ => 1) (φ' := fun _ _ => 0) (fun _ => .const 1) (Bd.const 1).od1 (Od.zero.o1 hA)).trans (e' := σ A c e F1 F2) (.le fun i => by simp)
  have bg := (D.nr1.ga (m := m)).br
  have q : Od l (y A F1 F2) fun i (p : Bit m) => (2 * F1.ga i p.1.1 p.1.2 - 1 / F1.ga i p.1.1 p.1.2) * nn F1 F2 i (F1.X i p.1.1 p.1.2) := Od.bd_mul (((Bd.const 2).mul bg).sub ((Bd.const 1).div (ga_lo F1))) (D.yN.at _)
  have M := (Wk.mat (X := F1.X) (A := A) (R := fun i j q => (2 * F1.ga i j q - 1 / F1.ga i j q) * nn F1 F2 i (F1.X i j q)) hA D.m0 D.mc q).at (z := fun _ => 1) (φ := fun _ _ => 1) (φ' := fun _ _ => 0) (fun _ => .const 1) (Bd.const 1).od1 (Od.zero.o1 hA)
  have M := (M.trans (e' := y A F1 F2) (.le fun i => by simp)).cmul (8 * Real.pi * c.G)
  have bH : Bd l ((low c F1 F2).H c) := D.bHl
  have b1 := D.bka; have b3 := D.bQ; have b4 := D.lb
  have t : Bd l (aa c (low c F1 F2)) :=
    D.twv.br.mul (((Bd.const 2).mul (b1.add (((Bd.const 6).mul (b3.pow 2)).div (b4.pow 6)))).add ((Bd.const (16 * Real.pi * c.G)).mul bH))
  have S := ((Od.bd_mul t D.yN).o1 hA).on hA
  have Y := On.bd_mul (f := fun i => 24 * Real.pi * c.G * F1.nu i) (((Bd.const (24 * Real.pi * c.G)).mul D.bnu).od1.num) ((D.mY.trans D.σs).trans D.ωσ)
  have all := (((a.trans D.ωσ).add (S.trans D.ωy)).add (M.trans D.ωy)).add Y
  refine On.over (V := fun i => Rd A (F1.v i)) (all.congr fun i => ?_) D.lV
  unfold L0
  have e1 : Rd A (fun x => (low c F1 F2).b i x / (low c F1 F2).r i x * nn' F1 F2 i x * 0) = 0 := by simp [Rd_const]
  have e2 : Rd A (fun x => aa c (low c F1 F2) i x * (nn F1 F2 i x * 1))
      = Rd A fun x => aa c (low c F1 F2) i x * nn F1 F2 i x := Rd_congr fun x => by rw [mul_one]
  have e3 : Mat A m (fun j q => (2 * (low c F1 F2).ga i j q - 1 / (low c F1 F2).ga i j q) * nn F1 F2 i ((low c F1 F2).X i j q)) ((low c F1 F2).X i) (fun _ => 1) = Mat A m (fun j q => (2 * F1.ga i j q - 1 / F1.ga i j q) * nn F1 F2 i (F1.X i j q)) (F1.X i) fun _ => 1 := rfl
  rw [e1, e2, e3]
  simp only [mul_one]
  ring
/-- the part of the test for the second equation -/
noncomputable def _root_.LCC15.Fm.mu_ (A : ℝ) (F1 F2 : Fm ι k) (i : ι) : ℝ := Rd A (fun x => F1.v i x * (F1.Y i x * uu F1 F2 i x - dY F1 F2 i x)) / Rd A (F1.v i)
/-- THE EXACT IDENTITY behind the clock's estimate -/
theorem clock_id (i : ι) : 2 * Rd A (fun x => F1.b i x / F1.r i x * F1.N i x ^ 2 * uu' F1 F2 i x ^ 2) + F1.c1 i * Rd A (fun x => F1.v i x * F1.N i x * uu F1 F2 i x ^ 2)
      - 24 * Real.pi * c.G * F1.nu i * Rd A (fun x => F1.v i x * F1.N i x * uu F1 F2 i x * (F1.Y i x * uu F1 F2 i x - dY F1 F2 i x - mu_ A F1 F2 i))
    = (F2.c1 i - F1.c1 i + 24 * Real.pi * c.G * F1.nu i * mu_ A F1 F2 i) * Rd A (fun x => F1.v i x * nn F1 F2 i x)
      - (L0 A c m (low c F1 F2) i (nn F1 F2 i) (nn' F1 F2 i) (nn F1 F2 i) (nn' F1 F2 i) + (F2.c1 i - F1.c1 i) * Rd A (fun x => F1.v i x * nn F1 F2 i x) - 24 * Real.pi * c.G * F1.nu i * Rd A (fun x => F1.v i x * dY F1 F2 i x * nn F1 F2 i x)) := by
  have Tn := D.tnn i; have Tu' := D.tuu i; have Ty := D.tdY i
  have T := Tn.mul Tu'
  have z := D.cl_low i T
  have e := cl_L0 (A := A) (c := c) (m := m) D.clow i T
  rw [z] at e
  have v1 := D.E1.cv i; have n1 := D.E1.cN i; have cn := Tn.cont; have cu := Tu'.cont; have cy := D.E1.cY i; have cd := Ty.cont; have cn' := Tn.c; have cu' := Tu'.c; have br := D.E1.cts.br i; have N1' := D.E1.cN' i
  have N0 : ∀ x, F1.N i x ≠ 0 := fun x => (D.E1.N0 i x).ne'
  have ue := D.nu_eq i
  -- L0 for the two rates
  have k1 : L0 A c m (low c F1 F2) i (F1.N i) (F1.N' i) (fun x => nn F1 F2 i x * uu F1 F2 i x) (fun x => nn' F1 F2 i x * uu F1 F2 i x + nn F1 F2 i x * uu' F1 F2 i x)
      - L0 A c m (low c F1 F2) i (nn F1 F2 i) (nn' F1 F2 i) (nn F1 F2 i) (nn' F1 F2 i) = 2 * Rd A (fun x => F1.b i x / F1.r i x * F1.N i x ^ 2 * uu' F1 F2 i x ^ 2) := by
    unfold L0
    have m1 : Mat A m (fun j q => (2 * (low c F1 F2).ga i j q - 1 / (low c F1 F2).ga i j q) * F1.N i ((low c F1 F2).X i j q)) ((low c F1 F2).X i) (fun x => nn F1 F2 i x * uu F1 F2 i x) = Mat A m (fun j q => (2 * (low c F1 F2).ga i j q - 1 / (low c F1 F2).ga i j q) * nn F1 F2 i ((low c F1 F2).X i j q)) ((low c F1 F2).X i) (nn F1 F2 i) := by
      unfold Mat
      refine Finset.sum_congr rfl fun j _ => Rd_congr fun q => ?_
      rw [← ue ((low c F1 F2).X i j q)]; ring
    have m2 : Rd A (fun x => aa c (low c F1 F2) i x * (F1.N i x * (nn F1 F2 i x * uu F1 F2 i x)))
        = Rd A fun x => aa c (low c F1 F2) i x * (nn F1 F2 i x * nn F1 F2 i x) := Rd_congr fun x => by
      rw [← ue x]; ring
    rw [m1, m2]
    have m3 : 2 * Rd A (fun x => F1.b i x / F1.r i x * F1.N i x ^ 2 * uu' F1 F2 i x ^ 2) = -2 * Rd A (fun x => F1.b i x / F1.r i x * F1.N' i x * (nn' F1 F2 i x * uu F1 F2 i x + nn F1 F2 i x * uu' F1 F2 i x)) - -2 * Rd A fun x => F1.b i x / F1.r i x * nn' F1 F2 i x * nn' F1 F2 i x := by
      rw [← Rd_mul, ← Rd_mul, ← Rd_mul, ← Rd_sub (by fun_prop) (by fun_prop)]
      refine Rd_congr fun x => ?_
      have := N0 x; have r0 := (D.E1.r0 i x).ne'
      unfold uu uu'; field_simp; ring
    rw [m3]
    show -2 * Rd A (fun x => F1.b i x / F1.r i x * F1.N' i x * (nn' F1 F2 i x * uu F1 F2 i x + nn F1 F2 i x * uu' F1 F2 i x)) - _ - _ - (-2 * Rd A (fun x => F1.b i x / F1.r i x * nn' F1 F2 i x * nn' F1 F2 i x) - _ - _) = _
    ring
  have e' : 0 = L0 A c m (low c F1 F2) i (F1.N i) (F1.N' i) (fun x => nn F1 F2 i x * uu F1 F2 i x) (fun x => nn' F1 F2 i x * uu F1 F2 i x + nn F1 F2 i x * uu' F1 F2 i x)
      + F1.c1 i * Rd A (fun x => F1.v i x * (nn F1 F2 i x * uu F1 F2 i x)) - 24 * Real.pi * c.G * F1.nu i * Rd A (fun x => F1.v i x * F1.Y i x * (nn F1 F2 i x * uu F1 F2 i x)) := e
  have s1 : Rd A (fun x => F1.v i x * (nn F1 F2 i x * uu F1 F2 i x)) = Rd A fun x => F1.v i x * F1.N i x * uu F1 F2 i x ^ 2 := Rd_congr fun x => by rw [← ue x]; ring
  have s2 : Rd A (fun x => F1.v i x * F1.N i x * uu F1 F2 i x * (F1.Y i x * uu F1 F2 i x - dY F1 F2 i x - mu_ A F1 F2 i)) = Rd A (fun x => F1.v i x * F1.Y i x * (nn F1 F2 i x * uu F1 F2 i x)) - Rd A (fun x => F1.v i x * dY F1 F2 i x * nn F1 F2 i x) - mu_ A F1 F2 i * Rd A fun x => F1.v i x * nn F1 F2 i x := by
    rw [← Rd_mul, ← Rd_sub (by fun_prop) (by fun_prop), ← Rd_sub (by fun_prop) (by fun_prop)]
    exact Rd_congr fun x => by rw [← ue x]; ring
  rw [s1] at e'
  rw [s2]; linarith
/-- THE CLOCKS' RATES are no further apart than moving data, shapes and pulls -/
theorem yσ : On l (σ A c e F1 F2) (y A F1 F2) := by
  have hA := D.hA.le
  obtain ⟨c0, c00, C0, C00, kN⟩ := D.kN
  have lV := D.lV
  -- the mean taken off
  have hm : On l (ω A c e F1 F2) (mu_ A F1 F2) := by
    refine On.over (V := fun i => Rd A (F1.v i)) ?_ lV
    have a := (((Od.bd_mul (D.twv.br.mul D.bY) D.yu).o1 hA).on hA).trans D.ωy
    refine (a.sub (D.mY.trans D.ωs)).congr fun i => ?_
    have v1 := D.E1.cv i; have cu := (D.tuu i).cont; have cy := D.E1.cY i; have cd := (D.tdY i).cont
    have V0 : Rd A (F1.v i) ≠ 0 := (Rd_pos D.hA v1 (fun y => (D.E1.v0 i y).le) ⟨le_rfl, hA⟩ (D.E1.v0 i 0)).ne'
    unfold mu_
    rw [div_mul_cancel₀ _ V0, ← Rd_sub (by fun_prop) (by fun_prop)]; exact Rd_congr fun x => by ring
  -- the slope that is left
  have f1 : O2 A l (σ A c e F1 F2) fun i x => (F1.N i x * F1.r i x * F1.b i x * F1.g c i x * uu F1 F2 i x + F1.Y i x * uu' F1 F2 i x - dY' c F1 F2 i x - 0) - F1.Y i x * uu' F1 F2 i x := by
    have w : Tw l (σ A c e F1 F2) (fun i x => F2.r i x * F2.b i x) fun i x => F1.r i x * F1.b i x := ((D.twr.trans D.se).mul (D.twb.trans D.sz')).trans D.σs
    have a : O2 A l (σ A c e F1 F2) fun i x => -(F2.N i x * ((F2.r i x * F2.b i x - F1.r i x * F1.b i x) * F2.g c i x)) := (Od.bd_mul D.twN.bl (w.d.mul_bd D.twg.bl)).neg.o2 hA
    have b : O2 A l (σ A c e F1 F2) fun i x => F2.N i x * (F1.r i x * F1.b i x) * dg c F1 F2 i x := O2.bd_mul hA (fun i => (D.E2.cN i).mul ((D.E1.cr i).mul (D.E1.cb i))) D.cdg (D.twN.bl.mul w.br) ((rt_o2 hA (dg c F1 F2)).trans D.σj)
    refine (O2.add hA (f := fun i x => -(F2.N i x * ((F2.r i x * F2.b i x - F1.r i x * F1.b i x) * F2.g c i x))) (g := fun i x => -(F2.N i x * (F1.r i x * F1.b i x) * dg c F1 F2 i x)) (fun i => ((D.E2.cN i).mul ((((D.E2.cr i).mul (D.E2.cb i)).sub ((D.E1.cr i).mul (D.E1.cb i))).mul (D.E2.cg i))).neg) (fun i => (((D.E2.cN i).mul ((D.E1.cr i).mul (D.E1.cb i))).mul (D.cdg i)).neg) a b.neg).congr fun i x => ?_
    have := D.nu_eq i x
    have e : F1.N i x * F1.r i x * F1.b i x * F1.g c i x * uu F1 F2 i x = F1.r i x * F1.b i x * F1.g c i x * (F2.N i x - F1.N i x) := by
      have h : F1.N i x * uu F1 F2 i x = F2.N i x - F1.N i x := this
      rw [← h]; ring
    rw [e]; unfold dY' dg; ring
  have n1 := D.wL.at D.tnn D.yN D.yN'
  have T4 := (f1.on hA).cmul C0
  have nub : On l (fun _ => 1) fun i => 24 * Real.pi * c.G * F1.nu i := ((Bd.const (24 * Real.pi * c.G)).mul D.bnu).od1.num
  have T1 := (D.dc.add (nub.bd_mul hm)).mul D.mN
  have big' : ∀ i, 0 ≤ y A F1 F2 i * σ A c e F1 F2 i + σ A c e F1 F2 i * σ A c e F1 F2 i + |o i| * (y A F1 F2 i * y A F1 F2 i) := fun i => by have := D.σ0 i; have := y0 A F1 F2 i; positivity
  have k1 : On l (fun i => y A F1 F2 i * σ A c e F1 F2 i + σ A c e F1 F2 i * σ A c e F1 F2 i + |o i| * (y A F1 F2 i * y A F1 F2 i)) fun i => ω A c e F1 F2 i * s A e F1 F2 i := .le fun i => by
    have a := D.σ0 i; have b := y0 A F1 F2 i; have c1 := D.s0 i; have c2 := j0 A c F1 F2 i
    rw [abs_of_nonneg (big' i), abs_of_nonneg (mul_nonneg (D.ω0 i) c1)]
    have d : s A e F1 F2 i ≤ σ A c e F1 F2 i := by unfold σ; linarith
    have e1 : ω A c e F1 F2 i = σ A c e F1 F2 i + y A F1 F2 i := rfl
    rw [e1]
    have := mul_le_mul_of_nonneg_left d (add_nonneg a b)
    have : 0 ≤ |o i| * (y A F1 F2 i * y A F1 F2 i) := by positivity
    linarith
  have k2 : On l (fun i => y A F1 F2 i * σ A c e F1 F2 i + σ A c e F1 F2 i * σ A c e F1 F2 i + |o i| * (y A F1 F2 i * y A F1 F2 i)) fun i => σ A c e F1 F2 i * y A F1 F2 i := .le fun i => by
    have a := D.σ0 i; have b := y0 A F1 F2 i
    rw [abs_of_nonneg (big' i), abs_of_nonneg (mul_nonneg a b)]
    have : 0 ≤ |o i| * (y A F1 F2 i * y A F1 F2 i) := by positivity
    have := mul_nonneg a a; linarith
  have k3 : On l (fun i => y A F1 F2 i * σ A c e F1 F2 i + σ A c e F1 F2 i * σ A c e F1 F2 i + |o i| * (y A F1 F2 i * y A F1 F2 i)) fun i => σ A c e F1 F2 i * σ A c e F1 F2 i := .le fun i => by
    have a := D.σ0 i; have b := y0 A F1 F2 i
    rw [abs_of_nonneg (big' i), abs_of_nonneg (mul_nonneg a a)]
    have : 0 ≤ |o i| * (y A F1 F2 i * y A F1 F2 i) := by positivity
    have := mul_nonneg b a; linarith
  refine absorb (y0 A F1 F2) D.σ0 D.ol c00 (T := fun i => ((F2.c1 i - F1.c1 i + 24 * Real.pi * c.G * F1.nu i * mu_ A F1 F2 i) * Rd A (fun x => F1.v i x * nn F1 F2 i x)
      - (L0 A c m (low c F1 F2) i (nn F1 F2 i) (nn' F1 F2 i) (nn F1 F2 i) (nn' F1 F2 i) + (F2.c1 i - F1.c1 i) * Rd A (fun x => F1.v i x * nn F1 F2 i x) - 24 * Real.pi * c.G * F1.nu i * Rd A (fun x => F1.v i x * dY F1 F2 i x * nn F1 F2 i x)))
      + C0 * Rd A fun x => ((F1.N i x * F1.r i x * F1.b i x * F1.g c i x * uu F1 F2 i x + F1.Y i x * uu' F1 F2 i x - dY' c F1 F2 i x - 0) - F1.Y i x * uu' F1 F2 i x) ^ 2) (kN.mono fun i kN => ?_) (((T1.trans k1).sub (n1.trans k2)).add (T4.trans k3))
  have k := kN _ _ _ _ (D.tuu i) ((((D.E1.tY i).mul (D.tuu i)).sub (D.tdY i)).sub (.const (mu_ A F1 F2 i))) (by
    have v1 := D.E1.cv i; have cu := (D.tuu i).cont; have cy := D.E1.cY i; have cd := (D.tdY i).cont
    have V0 : Rd A (F1.v i) ≠ 0 := (Rd_pos D.hA v1 (fun y => (D.E1.v0 i y).le) ⟨le_rfl, hA⟩ (D.E1.v0 i 0)).ne'
    have e : Rd A (fun x => F1.v i x * (F1.Y i x * uu F1 F2 i x - dY F1 F2 i x - mu_ A F1 F2 i)) = Rd A (fun x => F1.v i x * (F1.Y i x * uu F1 F2 i x - dY F1 F2 i x)) - mu_ A F1 F2 i * Rd A (F1.v i) := by
      rw [← Rd_mul, ← Rd_sub (by fun_prop) (by fun_prop)]; exact Rd_congr fun x => by ring
    rw [e]; unfold mu_; rw [div_mul_cancel₀ _ V0, sub_self])
  rw [← D.clock_id i]
  have hy : y A F1 F2 i ^ 2 = Rd A fun x => uu F1 F2 i x ^ 2 + uu' F1 F2 i x ^ 2 := hn_sq hA
  rw [hy]; exact k
end Duo
end Fm
end LCC15
