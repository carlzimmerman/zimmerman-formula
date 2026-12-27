import LCC18_Core2
import LCC15_Close
/-! CLOSE, as in LCC15: slices whose moving data are at most e apart have shapes, clocks, potentials and pulls at most a fixed number times e apart -/
open MeasureTheory Set Filter Topology
namespace LCC18
open LCC1 LCC2 LCC3 LCC13 LCC15
namespace Fm
variable {ι : Type*} {k : ℕ}
namespace Duo
variable {A : ℝ} {c : Par} {m h : Fin k → ℝ → ℝ} {l : Filter ι} {e o : ι → ℝ} {F1 F2 : Fm ι k} (D : Duo A c m h l e o F1 F2)
include D
/-- SHAPES AND PULLS are no further apart than the moving data -/
theorem zj : On l e fun i => z A F1 F2 i + j A c F1 F2 i := by
  have hA := D.hA.le
  obtain ⟨c0, c00, T, h, hT⟩ := D.squares
  have Z := z0 A F1 F2; have J := j0 A c F1 F2
  have e0 := D.e0
  -- the pull at the first's threshold instead of the second's
  have M : On l (fun i => e i * e i) fun i => Rd A fun x => ((mid c F1 F2).g c i x - F2.g c i x) ^ 2 := O2.on hA (D.mg.o2 hA)
  -- all scales by the moving data and the squares' roots
  have hω : On l (fun i => e i + (z A F1 F2 i + j A c F1 F2 i)) (ω A c e F1 F2) := by
    have a : On l (fun i => e i + (z A F1 F2 i + j A c F1 F2 i)) (σ A c e F1 F2) := .le fun i => by unfold σ s; rw [add_assoc]
    exact a.add (D.yσ.trans a)
  have S : On l (fun i => (z A F1 F2 i + j A c F1 F2 i) * e i + e i * e i + |o i| * ((z A F1 F2 i + j A c F1 F2 i) * (z A F1 F2 i + j A c F1 F2 i))) fun i => e i * ω A c e F1 F2 i + |o i| * (ω A c e F1 F2 i * ω A c e F1 F2 i) := by
    obtain ⟨C, C0, a⟩ := hω
    have ho : ∀ᶠ i in l, |o i| ≤ 1 := by
      have t : Tendsto (fun i => |o i|) l (𝓝 0) := by simpa using D.ol.abs
      exact (t.eventually (gt_mem_nhds one_pos)).mono fun i hi => hi.le
    refine ⟨C + 2 * C ^ 2, by positivity, ?_⟩
    filter_upwards [a, ho] with i a ho
    have w := D.ω0 i; have q := e0 i; have n := add_nonneg (Z i) (J i)
    set ν := z A F1 F2 i + j A c F1 F2 i with hν
    rw [abs_of_nonneg w, abs_of_nonneg (add_nonneg q n)] at a
    have b1 : 0 ≤ e i * ω A c e F1 F2 i + |o i| * (ω A c e F1 F2 i * ω A c e F1 F2 i) := by positivity
    have b2 : 0 ≤ ν * e i + e i * e i + |o i| * (ν * ν) := by positivity
    rw [abs_of_nonneg b1, abs_of_nonneg b2]
    have t1 : e i * ω A c e F1 F2 i ≤ C * (ν * e i + e i * e i) := (mul_le_mul_of_nonneg_left a q).trans_eq (by ring)
    have t2 : ω A c e F1 F2 i * ω A c e F1 F2 i ≤ 2 * C ^ 2 * (e i * e i + ν * ν) := by
      have := mul_le_mul a a w (by positivity)
      have : (C * (e i + ν)) * (C * (e i + ν)) ≤ 2 * C ^ 2 * (e i * e i + ν * ν) := by nlinarith [mul_nonneg (sq_nonneg C) (sq_nonneg (e i - ν))]
      linarith
    have t3 := mul_le_mul_of_nonneg_left t2 (abs_nonneg (o i))
    have t4 : |o i| * (2 * C ^ 2 * (e i * e i + ν * ν)) ≤ 2 * C ^ 2 * (e i * e i + |o i| * (ν * ν)) := by
      have := mul_le_mul_of_nonneg_right ho (show 0 ≤ 2 * C ^ 2 * (e i * e i) by positivity)
      nlinarith
    have t5 : 0 ≤ C * (|o i| * (ν * ν)) := by positivity
    have t6 : 0 ≤ 2 * C ^ 2 * (ν * e i) := by positivity
    nlinarith
  have M' : On l (fun i => (z A F1 F2 i + j A c F1 F2 i) * e i + e i * e i + |o i| * ((z A F1 F2 i + j A c F1 F2 i) * (z A F1 F2 i + j A c F1 F2 i))) fun i => e i * e i := .le fun i => by
    have q := e0 i; have n := add_nonneg (Z i) (J i)
    rw [abs_of_nonneg (mul_nonneg q q), abs_of_nonneg (by positivity)]
    have := mul_nonneg n q; have : 0 ≤ |o i| * ((z A F1 F2 i + j A c F1 F2 i) * (z A F1 F2 i + j A c F1 F2 i)) := by positivity
    linarith
  refine absorb (T := fun i => T i + c0 * Rd A fun x => ((mid c F1 F2).g c i x - F2.g c i x) ^ 2) (fun i => add_nonneg (Z i) (J i)) e0 D.ol (c0 := c0 / 4) (by positivity) (h.mono fun i h => ?_) ((hT.trans S).add ((M.cmul c0).trans M'))
  have g1 := D.clow.g c i; have g2 := D.cmid.g c i; have g3 := D.E2.cg i
  have hj : j A c F1 F2 i ^ 2 = Rd A fun x => dg c F1 F2 i x ^ 2 := Real.sq_sqrt (Rd_nonneg hA fun x => sq_nonneg _)
  have dgc := D.cdg i
  have b : Rd A (fun x => dg c F1 F2 i x ^ 2) ≤ 2 * Rd A (fun x => ((mid c F1 F2).g c i x - (low c F1 F2).g c i x) ^ 2) + 2 * Rd A fun x => ((mid c F1 F2).g c i x - F2.g c i x) ^ 2 := by
    rw [← Rd_mul, ← Rd_mul, ← Rd_add (by fun_prop) (by fun_prop)]
    refine Rd_mono hA (by fun_prop) (by fun_prop) fun x => ?_
    have : dg c F1 F2 i x = ((mid c F1 F2).g c i x - (low c F1 F2).g c i x) - ((mid c F1 F2).g c i x - F2.g c i x) := by rw [D.lowg]; unfold dg; ring
    rw [this]; nlinarith [sq_nonneg (((mid c F1 F2).g c i x - (low c F1 F2).g c i x) + ((mid c F1 F2).g c i x - F2.g c i x))]
  rw [← hj] at b
  have n0 := mul_nonneg c00.le (sq_nonneg (z A F1 F2 i - j A c F1 F2 i))
  have n1 := mul_nonneg c00.le (sq_nonneg (z A F1 F2 i))
  have b' := mul_le_mul_of_nonneg_left b (show 0 ≤ c0 / 2 by positivity)
  nlinarith
lemma ez : On l e (z A F1 F2) := D.zj.trans (e' := e) (.self e) |>.trans (.self e) |> fun h => (On.left (l := l) (z0 A F1 F2) (j0 A c F1 F2)).trans h
lemma ej : On l e (j A c F1 F2) := (On.right (l := l) (z0 A F1 F2) (j0 A c F1 F2)).trans D.zj
lemma es : On l e (s A e F1 F2) := (On.self e).add D.ez
lemma eσ : On l e (σ A c e F1 F2) := D.es.add D.ej
lemma ey : On l e (y A F1 F2) := D.yσ.trans D.eσ
lemma et : On l e (t A e F1 F2) := D.es.add D.ey
lemma eω : On l e (ω A c e F1 F2) := D.eσ.add D.ey
/-- the slope of the shape -/
lemma cB' : Od l e (be' F1 F2) := by
  have hA := D.hA.le
  have uB : Tu A l e (mid c F1 F2).B' (low c F1 F2).B' := ⟨D.twB'.bl, D.bB', D.E2.cB', D.E1.cB', (hn_o1 D.hA D.tbe).trans D.ez⟩
  have a := en_near (c := c) hA D.m0 D.mc (Nr.trans' D.nr1 D.es) uB (D.uW.trans D.eσ)
  have b : Wk A l e fun i _ φ' => Rd A fun x => (4 * (F2.b i x / F1.r i x * F2.B' i x) - 4 * (F1.b i x / F1.r i x * F1.B' i x)) * φ' x := (D.en_mid.sub a).congr fun i φ φ' T => by
    rw [D.en_low i T]
    show (mid c F1 F2).en A c m i φ φ' - ((mid c F1 F2).en A c m i φ φ' - 0 - Rd A fun x => (4 * (F2.b i x / F1.r i x * F2.B' i x) - 4 * (F1.b i x / F1.r i x * F1.B' i x)) * φ' x) = _
    ring
  have br2 := D.cmid.br; have br1 := D.clow.br
  have cρ : ∀ i, Continuous fun x => 4 * (F2.b i x / F1.r i x * F2.B' i x) - 4 * (F1.b i x / F1.r i x * F1.B' i x) := fun i => (continuous_const.mul ((br2 i).mul (D.E2.cB' i))).sub (continuous_const.mul ((br1 i).mul (D.E1.cB' i)))
  have os := b.osc D.hA (ρ := fun i x => 4 * (F2.b i x / F1.r i x * F2.B' i x) - 4 * (F1.b i x / F1.r i x * F1.B' i x)) cρ fun i x => by
    simp only [D.E2.pb i x, D.E1.pb i x, D.E1.pr i x, (D.E2.tB i).p' x, (D.E1.tB i).p' x]
  -- the ratio
  have lb1 := D.lb; have br := D.br; have lr1 := D.lr
  have rb : Lo l fun i x => F1.r i x / F1.b i x := by
    obtain ⟨c1, p1, h1⟩ := lr1; obtain ⟨C, C0, h2⟩ := D.bb
    refine ⟨c1 / (C + 1), by positivity, ?_⟩
    filter_upwards [h1, h2] with i h1 h2 x
    have : F1.b i x ≤ C + 1 := by have := (le_abs_self _).trans (h2 x); linarith
    exact div_le_div₀ (p1.le.trans (h1 x)) (h1 x) (F1.b0 i x) this
  have crb : ∀ i, Continuous fun x => F1.r i x / F1.b i x := fun i => (D.E1.cr i).div₀ (D.E1.cb i) fun x => (F1.b0 i x).ne'
  have hL : Od l e fun i x => L F1 F2 i x - 1 := by
    have a : Tw l e (be F1 F2) fun _ _ => 0 := ⟨D.nB.bd (.one D.ol (.self o)), .const 0, ((hn_od D.hA D.tbe).trans D.ez).congr fun i x => (sub_zero _).symm⟩
    have b := a.exp.d
    simp only [Real.exp_zero] at b; exact b
  have pt : ∀ i x, F1.r i x / F1.b i x * (4 * (F2.b i x / F1.r i x * F2.B' i x) - 4 * (F1.b i x / F1.r i x * F1.B' i x)) = 4 * be' F1 F2 i x + 4 * ((L F1 F2 i x - 1) * F2.B' i x) := fun i x => by
    have h1 := (D.E1.r0 i x).ne'; have h2 := (F1.b0 i x).ne'
    rw [bL F1 F2 i x]; unfold be'; field_simp; ring
  have mean : On l e fun i => Rd A fun x => F1.r i x / F1.b i x * (4 * (F2.b i x / F1.r i x * F2.B' i x) - 4 * (F1.b i x / F1.r i x * F1.B' i x)) := by
    have a := (((Od.bd_mul (.const 4) (hL.mul_bd D.twB'.bl)).o1 hA).on hA)
    refine a.congr fun i => ?_
    have c1 := D.cLL i; have c2 := D.E2.cB' i; have c3 := (D.tbe i).c
    have z := Rd_slope (D.tbe i)
    rw [Rd_congr (pt i), Rd_add (by fun_prop) (by fun_prop), Rd_mul 4 (be' F1 F2 i), z]; ring
  have ρ := Od.of_osc D.hA cρ crb os rb mean
  refine (Od.bd_mul (.const (1 / 4)) ((Od.bd_mul (D.br.div D.lb) ρ).sub (Od.bd_mul (.const 4) (hL.mul_bd D.twB'.bl)))).congr fun i x => ?_
  rw [pt i x]; ring
/-- the slope of the rate -/
lemma cN' : Od l e (nn' F1 F2) := by
  have hA := D.hA.le
  have n := D.yN.trans D.ey
  have a := D.wL.trans D.eσ
  have bg := (D.nr1.ga (m := m)).br
  have q : Od l e fun i (p : Bit m) => (2 * F1.ga i p.1.1 p.1.2 - 1 / F1.ga i p.1.1 p.1.2) * nn F1 F2 i (F1.X i p.1.1 p.1.2) := Od.bd_mul (((Bd.const 2).mul bg).sub ((Bd.const 1).div (ga_lo F1))) (n.at _)
  have M := Wk.mat (X := F1.X) (A := A) (R := fun i j q => (2 * F1.ga i j q - 1 / F1.ga i j q) * nn F1 F2 i (F1.X i j q)) hA D.m0 D.mc q
  have M' : Wk A l e fun i φ _ => 8 * Real.pi * c.G * Mat A m (fun j q => (2 * F1.ga i j q - 1 / F1.ga i j q) * nn F1 F2 i (F1.X i j q)) (F1.X i) φ := by
    obtain ⟨C, C0, M⟩ := M
    exact ⟨|8 * Real.pi * c.G| * C, by positivity, M.mono fun i hi φ φ' M T S => by rw [abs_mul]; exact (mul_le_mul_of_nonneg_left (hi φ φ' M T S) (abs_nonneg _)).trans_eq (by ring)⟩
  have b1 := D.bka; have b3 := D.bQ; have b4 := D.lb
  have t : Bd l (aa c (low c F1 F2)) := D.twv.br.mul (((Bd.const 2).mul (b1.add (((Bd.const 6).mul (b3.pow 2)).div (b4.pow 6)))).add ((Bd.const (16 * Real.pi * c.G)).mul D.bHl))
  have ca := D.clow.cn c
  have cn := fun i => (D.tnn i).cont; have cv := D.E1.cv; have cd := fun i => (D.tdY i).cont
  have f : Od l e fun i x => aa c (low c F1 F2) i x * nn F1 F2 i x - (F2.c1 i - F1.c1 i) * F1.v i x + 24 * Real.pi * c.G * F1.nu i * (F1.v i x * dY F1 F2 i x) :=
    ((Od.bd_mul t n).sub (((D.dc.trans D.eω).fn).mul_bd D.twv.br)).add (.bd_mul ((Bd.const (24 * Real.pi * c.G)).mul D.bnu) (.bd_mul D.twv.br (D.oY.trans D.eω)))
  have cf : ∀ i, Continuous fun x => aa c (low c F1 F2) i x * nn F1 F2 i x - (F2.c1 i - F1.c1 i) * F1.v i x + 24 * Real.pi * c.G * F1.nu i * (F1.v i x * dY F1 F2 i x) := fun i => by
    have := ca i; have := cn i; have := cv i; have := cd i; fun_prop
  have W := Wk.lin (A := A) hA (G := fun _ _ => 0) cf (fun _ => continuous_const) (f.o1 hA) .zero
  have br1 := D.E1.cts.br; have cn' := fun i => (D.tnn i).c
  have b : Wk A l e fun i _ φ' => Rd A fun x => (-2 * (F1.b i x / F1.r i x * nn' F1 F2 i x)) * φ' x := ((a.add W).add M').congr fun i φ φ' T => by
    have cφ := T.cont; have c' := T.c; have a1 := ca i; have a2 := cn i; have a3 := cv i; have a4 := cd i; have a5 := br1 i; have a6 := cn' i
    have e1 : Lin A (fun x => aa c (low c F1 F2) i x * nn F1 F2 i x - (F2.c1 i - F1.c1 i) * F1.v i x + 24 * Real.pi * c.G * F1.nu i * (F1.v i x * dY F1 F2 i x)) (fun _ => 0) φ φ'
        = Rd A (fun x => aa c (low c F1 F2) i x * (nn F1 F2 i x * φ x)) - (F2.c1 i - F1.c1 i) * Rd A (fun x => F1.v i x * φ x) + 24 * Real.pi * c.G * F1.nu i * Rd A fun x => F1.v i x * dY F1 F2 i x * φ x := by
      unfold Lin
      rw [← Rd_mul, ← Rd_mul, ← Rd_sub (by fun_prop) (by fun_prop), ← Rd_add (by fun_prop) (by fun_prop)]
      exact Rd_congr fun x => by ring
    have e2 : Rd A (fun x => (-2 * (F1.b i x / F1.r i x * nn' F1 F2 i x)) * φ' x) = -2 * Rd A fun x => F1.b i x / F1.r i x * nn' F1 F2 i x * φ' x := by rw [← Rd_mul]; exact Rd_congr fun x => by ring
    rw [e1, e2]; unfold L0
    show -2 * Rd A (fun x => F1.b i x / F1.r i x * nn' F1 F2 i x * φ' x) - Rd A (fun x => aa c (low c F1 F2) i x * (nn F1 F2 i x * φ x)) - 8 * Real.pi * c.G * Mat A m (fun j q => (2 * F1.ga i j q - 1 / F1.ga i j q) * nn F1 F2 i (F1.X i j q)) (F1.X i) φ + _ - _ + _ + _ = _
    ring
  have cρ : ∀ i, Continuous fun x => -2 * (F1.b i x / F1.r i x * nn' F1 F2 i x) := fun i => continuous_const.mul ((br1 i).mul (cn' i))
  have os := b.osc D.hA (ρ := fun i x => -2 * (F1.b i x / F1.r i x * nn' F1 F2 i x)) cρ fun i x => by simp only [D.E1.pb i x, D.E1.pr i x, (D.tnn i).p' x]
  have rb : Lo l fun i x => F1.r i x / F1.b i x := by
    obtain ⟨c1, p1, h1⟩ := D.lr; obtain ⟨C, C0, h2⟩ := D.bb
    refine ⟨c1 / (C + 1), by positivity, ?_⟩
    filter_upwards [h1, h2] with i h1 h2 x
    have : F1.b i x ≤ C + 1 := by have := (le_abs_self _).trans (h2 x); linarith
    exact div_le_div₀ (p1.le.trans (h1 x)) (h1 x) (F1.b0 i x) this
  have crb : ∀ i, Continuous fun x => F1.r i x / F1.b i x := fun i => (D.E1.cr i).div₀ (D.E1.cb i) fun x => (F1.b0 i x).ne'
  have pt : ∀ i x, F1.r i x / F1.b i x * (-2 * (F1.b i x / F1.r i x * nn' F1 F2 i x)) = -2 * nn' F1 F2 i x := fun i x => by
    have h1 := (D.E1.r0 i x).ne'; have h2 := (F1.b0 i x).ne'
    field_simp
  have mean : On l e fun i => Rd A fun x => F1.r i x / F1.b i x * (-2 * (F1.b i x / F1.r i x * nn' F1 F2 i x)) := On.zero.congr fun i => by
    rw [Rd_congr (pt i), Rd_mul, Rd_slope (D.tnn i)]; ring
  have ρ := Od.of_osc D.hA cρ crb os rb mean
  exact (Od.bd_mul (.const (-1 / 2)) (Od.bd_mul (D.br.div D.lb) ρ)).congr fun i x => by rw [pt i x]; ring
/-- TWO FAMILIES WHOSE MOVING DATA ARE e APART, both near one slice where the two equations have one sign: all the rest is at most a fixed number times e apart too -/
theorem close : (Od l e (be F1 F2) ∧ Od l e (be' F1 F2)) ∧ (Od l e (nn F1 F2) ∧ Od l e (nn' F1 F2)) ∧ (Od l e (dY F1 F2) ∧ Od l e (dY' c F1 F2)) ∧ Od l e (dg c F1 F2) ∧
      (Od l e fun i x => F2.Q i x - F1.Q i x) ∧ On l e fun i => F2.c1 i - F1.c1 i := by
  refine ⟨⟨(hn_od D.hA D.tbe).trans D.ez, D.cB'⟩, ⟨D.yN.trans D.ey, D.cN'⟩, ⟨D.oY.trans D.eω, ?_⟩, D.gt.trans D.et, D.twQ.d, D.dc.trans D.eω⟩
  have g : Tw l e (F2.g c) (F1.g c) := .of D.bg (D.gt.trans D.et) D.e1
  exact ((((D.twN.trans D.ey).mul D.twr).mul (D.twb.trans D.ez)).mul g).d
end Duo
end Fm
end LCC18
