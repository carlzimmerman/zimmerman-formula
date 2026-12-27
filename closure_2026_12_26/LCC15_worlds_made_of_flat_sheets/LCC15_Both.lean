import LCC15_Defect
import LCC15_PushThree
/-! BOTH FAMILIES: the second with the moving data of the first meets the equations nearly; how flux and pull go together round the circle; how far apart the potentials are. -/
open MeasureTheory Set Filter Topology
namespace LCC15
open LCC1 LCC2 LCC3 LCC13
section general
variable {ι : Type*} {l : Filter ι} {e z o : ι → ℝ} {A : ℝ} {f g R : ι → ℝ → ℝ}
/-- what is at most a fixed number times |f| -/
lemma Dq.o1 (hA : 0 ≤ A) (cR : ∀ i, Continuous (R i)) (cf : ∀ i, Continuous (f i)) (h : Dq l (fun _ => 1) (fun i x => |f i x|) R) (k : O1 A l e f) : O1 A l e R := by
  obtain ⟨C, C0, h⟩ := h; obtain ⟨C', C0', k⟩ := k
  refine ⟨C * C', by positivity, ?_⟩
  filter_upwards [h, k] with i a b
  have c1 := cR i; have c2 := cf i
  calc Rd A (fun x => |R i x|) ≤ Rd A fun x => C * |f i x| := Rd_mono hA (by fun_prop) (by fun_prop) fun x => by simpa using a x
    _ = C * Rd A fun x => |f i x| := Rd_mul _ _
    _ ≤ C * (C' * |e i|) := mul_le_mul_of_nonneg_left b C0
    _ = _ := by ring
lemma Dq.od (h : Dq l (fun _ => 1) (fun i x => |f i x|) R) (k : Od l e f) : Od l e R := by
  obtain ⟨C, C0, h⟩ := h; obtain ⟨C', C0', k⟩ := k
  refine ⟨C * C', by positivity, ?_⟩
  filter_upwards [h, k] with i a b x
  have := a x
  rw [abs_one, mul_one] at this
  exact this.trans ((mul_le_mul_of_nonneg_left (b x) C0).trans_eq (by ring))
/-- the sum of what is small times what is small in the sum -/
lemma On.sum (hA : 0 ≤ A) (cf : ∀ i, Continuous (f i)) (cg : ∀ i, Continuous (g i)) (h : Od l e f) (k : O1 A l z g) : On l (fun i => e i * z i) fun i => Rd A fun x => f i x * g i x := (O1.od_mul hA cf cg h k).on hA
end general
namespace Fm
variable {ι : Type*} {k : ℕ}
namespace Duo
variable {A : ℝ} {c : Par} {m h : Fin k → ℝ → ℝ} {l : Filter ι} {e o : ι → ℝ} {F1 F2 : Fm ι k} (D : Duo A c m h l e o F1 F2)
include D
lemma cmid : (mid c F1 F2).Cts := ⟨D.E1.cr, D.E1.r0, D.E2.cB, D.E2.cB', D.E2.cN, D.E2.cN', D.E1.cQ, D.cmP, D.E2.cY, D.E1.th0, D.E1.cX, D.E1.cw⟩
lemma clow : (low c F1 F2).Cts := ⟨D.E1.cr, D.E1.r0, D.E1.cB, D.E1.cB', D.E1.cN, D.E1.cN', D.E1.cQ, D.clP, D.E1.cY, D.E1.th0, D.E1.cX, D.E1.cw⟩
lemma lpb1 : Lp l F1.b := by
  have := D.bB; have := D.bB'
  exact .slope (f' := fun i x => Real.exp (F1.B i x) * F1.B' i x) (fun i x => ((D.E1.tB i).d x).exp) (by sz)
lemma lpb2 : Lp l F2.b := by
  have := D.twB.bl; have := D.twB'.bl
  exact .slope (f' := fun i x => Real.exp (F2.B i x) * F2.B' i x) (fun i x => ((D.E2.tB i).d x).exp) (by sz)
lemma lpN2 : Lp l F2.N := .slope (fun i x => (D.E2.tN i).d x) D.twN'.bl
/-- the second, and the second with the first's moving data -/
lemma nr2 : Nr A m l e F2 (mid c F1 F2) := ⟨D.E2.cts, D.cmid, D.twr, .self D.twb.bl, D.twQ, D.tka, D.lr2, D.lr, D.lb2, D.lb2, D.X, .of D.bw D.w D.e1, D.lpb2, D.d1⟩
/-- that, and the first -/
lemma nr1 : Nr A m l (s A e F1 F2) (mid c F1 F2) (low c F1 F2) := ⟨D.cmid, D.clow, .self D.br, D.twb.trans D.sz', .self D.bQ, .self D.bka, D.lr, D.lr, D.lb2, D.lb, Od.zero.congr fun i p => (sub_self (F1.X i p.1.1 p.1.2)).symm, .self D.bw, D.lpb1, D.d1⟩
/-! ### energies are bounded -/
lemma bWm : Bd l ((mid c F1 F2).W c) := by
  obtain ⟨C, C0, a⟩ := D.mlg.bl
  have ee := c.he; have G := c.hG; have pi := Real.pi_pos
  refine ⟨(1 + c.eps) / (4 * Real.pi * c.G) * (0 + C) * C, by positivity, a.mono fun i a x => ?_⟩
  have k := Ws_by c (D.E1.th0 i) 0 ((mid c F1 F2).p i x)
  have z : Ws c (F1.th i) 0 = 0 := by simp [Ws, Wr]
  rw [z, gs_zero c, sub_zero, sub_zero, abs_zero] at k
  refine LE.le.trans k ?_
  have a : |gs c (F1.th i) ((mid c F1 F2).p i x)| ≤ C := a x
  gcongr
lemma bWl : Bd l ((low c F1 F2).W c) := by
  have a := (D.mlW.od D.mlg.d).bd ((D.e1.add D.z1).add D.y1)
  exact (D.bWm.sub a).congr fun i x => by ring
lemma bHm : Bd l ((mid c F1 F2).H c) := (D.mlg.bl.mul D.tp.bl).sub D.bWm
lemma bHl : Bd l ((low c F1 F2).H c) := (D.mlg.br.mul D.tp.br).sub D.bWl
lemma bW2 : Bd l (F2.W c) := ((D.mW.bd D.e1).add D.bWm).congr fun i x => by ring
lemma bH2 : Bd l (F2.H c) := ((D.mH.bd D.e1).add D.bHm).congr fun i x => by ring
/-- the pulls at one threshold, in the sum round the circle -/
lemma og : O1 A l (σ A c e F1 F2) fun i x => (mid c F1 F2).g c i x - (low c F1 F2).g c i x := D.mlg2.o1 D.hA.le fun i => (D.cmid.g c i).sub (D.clow.g c i)
lemma uW : Tu A l (σ A c e F1 F2) ((mid c F1 F2).W c) ((low c F1 F2).W c) := ⟨D.bWm, D.bWl, D.cmid.W c, D.clow.W c, D.mlW.o1 D.hA.le (fun i => (D.cmid.W c i).sub (D.clow.W c i)) (fun i => (D.cmid.g c i).sub (D.clow.g c i)) D.og⟩
lemma uH : Tu A l (σ A c e F1 F2) ((mid c F1 F2).H c) ((low c F1 F2).H c) := ⟨D.bHm, D.bHl, D.cmid.H c, D.clow.H c, D.mlH.o1 D.hA.le (fun i => (D.cmid.H c i).sub (D.clow.H c i)) (fun i => (D.cmid.g c i).sub (D.clow.g c i)) D.og⟩
/-! ### the first meets its equations with the flux left out too -/
lemma lowW : (low c F1 F2).W c = F1.W c := by funext i x; exact (low_all c F1 F2 D.E1.th0 i x).2.1
lemma lowH : (low c F1 F2).H c = F1.H c := by funext i x; exact (low_all c F1 F2 D.E1.th0 i x).2.2
lemma lowg : (low c F1 F2).g c = F1.g c := by funext i x; exact (low_all c F1 F2 D.E1.th0 i x).1
lemma en_low (i : ι) {φ φ' : ℝ → ℝ} (T : Tst A φ φ') : (low c F1 F2).en A c m i φ φ' = 0 := by
  rw [← D.E1.en0 i T]; unfold en; rw [D.lowW]; rfl
lemma cl_low (i : ι) {φ φ' : ℝ → ℝ} (T : Tst A φ φ') : (low c F1 F2).cl A c m i φ φ' = 0 := by
  rw [← D.E1.cl0 i T]; unfold cl; rw [D.lowH]; rfl
/-- ENERGY: the second with the first's moving data -/
theorem en_mid : Wk A l e fun i φ φ' => (mid c F1 F2).en A c m i φ φ' := by
  have hA := D.hA.le
  have a := en_near (c := c) hA D.m0 D.mc D.nr2 (.of hA (.self D.twB'.bl) D.E2.cB' D.E2.cB') ⟨D.bW2, D.bWm, D.E2.cW, D.cmid.W c, D.mW.o1 hA⟩
  have br : Tw l e (fun i x => F2.b i x / F2.r i x) fun i x => F2.b i x / F1.r i x := (Tw.self D.twb.bl).div D.twr D.lr2 D.lr
  have b := Wk.lin (A := A) hA (F := fun _ _ => 0) (G := fun i x => 4 * (F2.b i x / F2.r i x * F2.B' i x) - 4 * (F2.b i x / F1.r i x * F2.B' i x)) (fun _ => continuous_const)
    (fun i => (continuous_const.mul ((D.E2.cts.br i).mul (D.E2.cB' i))).sub (continuous_const.mul ((D.cmid.br i).mul (D.E2.cB' i)))) (Od.zero.o1 hA) (((Od.bd_mul (.const 4) (br.d.mul_bd D.twB'.bl))).congr fun i x => by ring)
  refine (a.add b).neg.congr fun i φ φ' T => ?_
  have z := D.E2.en0 i T
  unfold Lin
  simp only [zero_mul, zero_add]
  rw [z]
  show -(0 - (mid c F1 F2).en A c m i φ φ' - Rd A (fun x => (4 * (F2.b i x / F2.r i x * F2.B' i x) - 4 * (F2.b i x / F1.r i x * F2.B' i x)) * φ' x) + _) = _
  ring
/-- c1 of the second is bounded -/
lemma bc2 : Bd l fun i (_ : ℝ) => F2.c1 i := by
  have hA := D.hA.le
  have b1 := D.twN.bl; have b2 := D.tka.bl; have b3 := D.twQ.bl; have b4 := D.lb2; have b5 := D.tnu.bl; have b6 := D.twY.bl; have b7 := D.bH2; have b8 := D.twv.bl
  have t : Bd l fun i x => F2.v i x * (2 * F2.N i x * (F2.ka i + 6 * F2.Q i x ^ 2 / F2.b i x ^ 6) + 24 * Real.pi * c.G * F2.nu i * F2.Y i x + 16 * Real.pi * c.G * F2.N i x * F2.H c i x) := by
    refine b8.mul (((((Bd.const 2).mul b1).mul (b2.add (((Bd.const 6).mul (b3.pow 2)).div (b4.pow 6)))).add (((Bd.const (24 * Real.pi * c.G)).mul b5).mul b6)).add (((Bd.const (16 * Real.pi * c.G)).mul b1).mul b7))
  have ct : ∀ i, Continuous fun x => F2.v i x * (2 * F2.N i x * (F2.ka i + 6 * F2.Q i x ^ 2 / F2.b i x ^ 6) + 24 * Real.pi * c.G * F2.nu i * F2.Y i x + 16 * Real.pi * c.G * F2.N i x * F2.H c i x) := fun i => by
    have a1 := D.E2.cb i; have a2 := D.E2.cQ i; have a3 := D.E2.cN i; have a4 := D.E2.cY i; have a5 := D.E2.cH i; have a6 := D.E2.cv i
    have a7 : Continuous fun x => 6 * F2.Q i x ^ 2 / F2.b i x ^ 6 := (continuous_const.mul (a2.pow 2)).div₀ (a1.pow 6) fun x => (pow_pos (F2.b0 i x) 6).ne'
    fun_prop
  have gb := (D.nr2.ga (m := m)).bl
  have q : Bd l fun i (p : Bit m) => (2 * F2.ga i p.1.1 p.1.2 - 1 / F2.ga i p.1.1 p.1.2) * F2.N i (F2.X i p.1.1 p.1.2) := (((Bd.const 2).mul gb).sub ((Bd.const 1).div (ga_lo F2))).mul (b1.at _)
  have M := Wk.mat (X := F2.X) (A := A) (l := l) (e := fun _ => 1) (R := fun i j q => (2 * F2.ga i j q - 1 / F2.ga i j q) * F2.N i (F2.X i j q)) hA D.m0 D.mc q.od1
  obtain ⟨C, C0, M⟩ := M; obtain ⟨C', C0', T⟩ := t.lin hA; obtain ⟨v0, v00, V⟩ := D.lv2
  have pi := Real.pi_pos; have G := c.hG; have A0 := D.hA
  refine ⟨(C' + 8 * Real.pi * c.G * (C * 1 * 1)) / (A * v0), by positivity, ?_⟩
  filter_upwards [M, T, V] with i M T V _
  have z := D.E2.cl0 i (.const 1)
  have M := M (fun _ => 1) (fun _ => 0) 1 (.const 1) ⟨fun _ => by simp, by simp [Rd_const]⟩
  rw [abs_one] at M
  unfold cl at z
  have cv := D.E2.cv i; have ct := ct i
  have e1 : Rd A (fun x => F2.v i x * 1 * (2 * F2.N i x * (F2.ka i + 6 * F2.Q i x ^ 2 / F2.b i x ^ 6) - F2.c1 i + 24 * Real.pi * c.G * F2.nu i * F2.Y i x + 16 * Real.pi * c.G * F2.N i x * F2.H c i x))
      = Rd A (fun x => F2.v i x * (2 * F2.N i x * (F2.ka i + 6 * F2.Q i x ^ 2 / F2.b i x ^ 6) + 24 * Real.pi * c.G * F2.nu i * F2.Y i x + 16 * Real.pi * c.G * F2.N i x * F2.H c i x)) - F2.c1 i * Rd A (F2.v i) := by
    rw [← Rd_mul, ← Rd_sub ct (by fun_prop)]; exact Rd_congr fun x => by ring
  have e2 : Rd A (fun x => F2.b i x / F2.r i x * F2.N' i x * 0) = 0 := by simp [Rd_const]
  rw [e1, e2] at z
  have vl : A * v0 ≤ Rd A (F2.v i) := by rw [← Rd_const]; exact Rd_mono hA continuous_const cv V
  have vp : 0 < Rd A (F2.v i) := lt_of_lt_of_le (by positivity) vl
  rw [abs_one, mul_one] at T
  rw [le_div_iff₀ (by positivity)]
  have e3 : F2.c1 i * Rd A (F2.v i) = Rd A (fun x => F2.v i x * (2 * F2.N i x * (F2.ka i + 6 * F2.Q i x ^ 2 / F2.b i x ^ 6) + 24 * Real.pi * c.G * F2.nu i * F2.Y i x + 16 * Real.pi * c.G * F2.N i x * F2.H c i x)) + 8 * Real.pi * c.G * Mat A m (fun j q => (2 * F2.ga i j q - 1 / F2.ga i j q) * F2.N i (F2.X i j q)) (F2.X i) fun _ => 1 := by linarith
  calc |F2.c1 i| * (A * v0) ≤ |F2.c1 i| * Rd A (F2.v i) := mul_le_mul_of_nonneg_left vl (abs_nonneg _)
    _ = |F2.c1 i * Rd A (F2.v i)| := by rw [abs_mul, abs_of_pos vp]
    _ ≤ _ := by
      rw [e3]
      refine (abs_add_le _ _).trans (add_le_add T ?_)
      rw [abs_mul, abs_of_pos (show 0 < 8 * Real.pi * c.G by positivity)]
      exact mul_le_mul_of_nonneg_left M (by positivity)
/-- CLOCK: the second with the first's moving data -/
theorem cl_mid : Wk A l e fun i φ φ' => (mid c F1 F2).cl A c m i φ φ' := by
  have hA := D.hA.le
  have a := cl_near (c := c) hA D.m0 D.mc D.nr2 D.tnu ⟨D.bH2, D.bHm, D.E2.cH, D.cmid.H c, D.mH.o1 hA⟩ D.twN.bl D.twN'.bl D.lpN2 D.twY.bl D.bc2 rfl rfl rfl rfl
  exact a.neg.congr fun i φ φ' T => by rw [D.E2.cl0 i T]; ring
/-! ### potentials -/
/-- the slopes of the potentials, in the sum round the circle -/
lemma oY' : O1 A l (ω A c e F1 F2) (dY' c F1 F2) := by
  have hA := D.hA.le
  have w := (D.twN.trans D.ωy).mul ((D.twr.trans D.ωe).mul (D.twb.trans (D.sz'.trans D.ωs)))
  have u : Tu A l (ω A c e F1 F2) (fun i x => F2.N i x * (F2.r i x * F2.b i x)) fun i x => F1.N i x * (F1.r i x * F1.b i x) := .of hA w (fun i => (D.E2.cN i).mul ((D.E2.cr i).mul (D.E2.cb i))) fun i => (D.E1.cN i).mul ((D.E1.cr i).mul (D.E1.cb i))
  have g : Tu A l (ω A c e F1 F2) (F2.g c) (F1.g c) := ⟨D.twg.bl, D.bg, D.E2.cg, D.E1.cg, (sq_o1 (f := dg c F1 F2) hA D.cdg).trans (D.σj.trans D.ωσ)⟩
  exact (u.mul hA g).d.congr fun i x => by unfold dY'; ring
/-- the first's mean of the difference -/
lemma mY : On l (s A e F1 F2) fun i => Rd A fun x => F1.v i x * dY F1 F2 i x := by
  have a := ((D.twv.d.mul_bd D.twY.bl).o1 D.hA.le).on D.hA.le
  refine a.neg.congr fun i => ?_
  have v1 := D.E1.cv i; have v2 := D.E2.cv i; have y1 := D.E1.cY i; have y2 := D.E2.cY i
  have m1 := D.E1.mean i; have m2 := D.E2.mean i
  have e1 : Rd A (fun x => (F2.v i x - F1.v i x) * F2.Y i x) = Rd A (fun x => F2.v i x * F2.Y i x) - Rd A fun x => F1.v i x * F2.Y i x := by rw [← Rd_sub (by fun_prop) (by fun_prop)]; exact Rd_congr fun x => by ring
  have e2 : Rd A (fun x => F1.v i x * dY F1 F2 i x) = Rd A (fun x => F1.v i x * F2.Y i x) - Rd A fun x => F1.v i x * F1.Y i x := by rw [← Rd_sub (by fun_prop) (by fun_prop)]; exact Rd_congr fun x => by unfold dY; ring
  rw [e1, e2, m1, m2]; ring
/-- THE POTENTIALS are at most ω apart -/
lemma oY : Od l (ω A c e F1 F2) (dY F1 F2) := by
  refine .of_osc D.hA (fun i => (D.tdY i).cont) D.E1.cv ?_ D.lv (D.mY.trans D.ωs)
  obtain ⟨C, C0, h⟩ := D.oY'
  exact ⟨C, C0, h.mono fun i hi p => (osc' D.hA (D.tdY i) p.1 p.2).trans hi⟩
/-- where nothing is pulled both potentials are zero -/
lemma dead_Y {i : ι} (h : dead c F1 F2 i) (x : ℝ) : dY F1 F2 i x = 0 := by
  have key : ∀ {F : Fm ι k} {h' : Fin k → ℝ → ℝ}, F.Eqs A c m h' → (∀ x, F.g c i x = 0) → ∀ x, F.Y i x = 0 := fun {F h'} E g x => by
    have k : ∀ y, F.Y i y = F.Y i x := fun y => by
      have a := osc' D.hA (E.tY i) y x
      simp only [g, mul_zero, abs_zero] at a
      rw [Rd_const, mul_zero] at a
      exact sub_eq_zero.1 (abs_nonpos_iff.1 a)
    have a := E.mean i
    simp only [k] at a
    have b : Rd A (fun y => F.Y i x * F.v i y) = 0 := by rw [← a]; exact Rd_congr fun y => mul_comm _ _
    rw [Rd_mul] at b
    exact (mul_eq_zero.1 b).resolve_right (Rd_pos D.hA (E.cv i) (fun y => (E.v0 i y).le) ⟨le_rfl, D.hA.le⟩ (E.v0 i 0)).ne'
  unfold dY
  rw [key D.E1 (fun x => (h x).1), key D.E2 (fun x => (h x).2), sub_zero]
/-- FLUX MEETS PULL: summed round the circle, the fluxes' difference times that of the potentials' slopes is told by the volumes -/
theorem pairing : On l (fun i => e i * ω A c e F1 F2 i) fun i => Rd A (fun x => ((mid c F1 F2).P i x - (low c F1 F2).P i x) * dY' c F1 F2 i x) + F1.nu i * Rd A fun x => ((mid c F1 F2).v i x - F1.v i x) * dY F1 F2 i x := by
  have hA := D.hA.le
  have a := D.wC.at D.tdY D.oY D.oY'
  have t : Od l e fun i x => F2.nu i * F2.v i x - F1.nu i * (mid c F1 F2).v i x := by
    have h : Tw l e (fun i x => F2.nu i * F2.v i x) fun i x => F1.nu i * (mid c F1 F2).v i x := D.tnu.mul (D.twr.mul ((Tw.self D.twb.bl).pow 3))
    exact h.d
  have cm := D.cmid.v
  have b := On.sum hA (f := fun i x => F2.nu i * F2.v i x - F1.nu i * (mid c F1 F2).v i x) (g := dY F1 F2) (fun i => (continuous_const.mul (D.E2.cv i)).sub (continuous_const.mul (cm i))) (fun i => (D.tdY i).cont) t (D.oY.o1 hA)
  refine (a.sub b).congr fun i => ?_
  have v1 := D.E1.cv i; have v2 := D.E2.cv i; have y1 := (D.tdY i).cont; have cm := cm i
  have s1 : Rd A (fun x => (F2.nu i * F2.v i x - F1.nu i * F1.v i x) * dY F1 F2 i x) = Rd A (fun x => (F2.nu i * F2.v i x - F1.nu i * (mid c F1 F2).v i x) * dY F1 F2 i x) + F1.nu i * Rd A fun x => ((mid c F1 F2).v i x - F1.v i x) * dY F1 F2 i x := by
    rw [← Rd_mul, ← Rd_add (by fun_prop) (by fun_prop)]; exact Rd_congr fun x => by ring
  by_cases hd : dead c F1 F2 i
  · have z := D.dead_Y hd
    have z' : ∀ x, dY' c F1 F2 i x = 0 := fun x => by unfold dY'; rw [(hd x).1, (hd x).2]; ring
    simp only [z, z', mul_zero, Rd_const, sub_self, Finset.sum_const_zero, add_zero]
  · have w := D.wP_eq i (D.tdY i)
    have e : ∀ x, (mid c F1 F2).P i x - (low c F1 F2).P i x = F2.P i x - F1.P i x := fun x => by
      unfold mid low; simp only [hd, ite_false]
    simp only [e]
    rw [w, s1]; ring
end Duo
end Fm
end LCC15
