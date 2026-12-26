import LCC14_Clod
/-! The whole action at one event, less a sum of slopes: its second order is moving - holding, evenly on bounded pieces. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC14
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near emb spot_emb)
open LCC9 (spread grad)
open LCC10
set_option linter.unusedSectionVars false
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {S : Rest} {Z : Set Space} {J : Set ℝ} {G G' : Rip k} {D' : Set Event}

lemma Two.at0 {ι : Type*} {A : Set ι} {f : ι → ℝ → ℝ} {a b c : ι → ℝ} (h : Two A f a b c) {i : ι} (hi : i ∈ A) : a i = f i 0 := by
  obtain ⟨K, d, K0, d0, d1, k⟩ := h.bd
  have := (k i hi).2.2 0 (by simpa using d0.le)
  simp only [mul_zero, sub_zero, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, abs_nonpos_iff] at this
  linarith

/-- with no ripple the action does not know which ripple -/
lemma core_zero (e : Event) : core w K S G' 0 e = core w K S G 0 e := by
  have z : ∀ (x : Event → Space), spot (fun z => (0 : ℝ) • x z) e = e := fun x => by rw [spot_emb]; simp
  have d1 : (Matrix.of fun i j : Fin 3 => if i = j then (1 : ℝ) else 0).det = 1 := by rw [← sheet_zero (G.s e)]; exact sheet_det0 _
  have c : curved (cjet S G' e) 0 = curved (cjet S G e) 0 := by
    unfold curved cjet; simp only [sheet_zero, d1, qi_one, zero_mul, add_zero, zero_smul]
  have b : bowed (w.par S.mu) (S.n (place e)) (G'.a e) (S.f (place e)) (G'.d e) (G'.s e) (S.P (place e)) (G'.p e) 0 = bowed (w.par S.mu) (S.n (place e)) (G.a e) (S.f (place e)) (G.d e) (G.s e) (S.P (place e)) (G.p e) 0 := by
    unfold bowed fs; simp only [sheet_zero, d1, zero_mul, add_zero]
  have l : ∀ (G : Rip k) j, clod K S G j 0 e = lump ((K j).M (place e)) ((K j).m (place e)) (K j).f 0 (S.n (place e) / S.f (place e)) (fun i j => S.f (place e) ^ 4 * ((if i = j then 1 else 0) + 0)) (S.Y (place e)) fun _ => 0 := fun G j => by
    unfold clod; rw [z]; unfold tick size shape size
    simp only [zero_mul, add_zero, zero_smul, PiLp.zero_apply, (HasD.const (c := 0) (e := e) 0).v]
  unfold core flow; simp only [c, b, l, zero_mul, add_zero, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow]

variable (hS : Home (w.par S.mu) K S Z) (oJ : IsOpen J) (hG : Fair Z J G) (cD : IsCompact D') (hD : D' ⊆ {e | e 0 ∈ J})
include hS oJ hG cD hD

/-- one bound for all that is read -/
lemma all_bd : ∃ B, 0 ≤ B ∧ ∀ e ∈ D', (|S.n (place e)| ≤ B ∧ |G.a e| ≤ B ∧ |S.f (place e)| ≤ B ∧ |G.d e| ≤ B) ∧ (|D 0 G.d e| ≤ B ∧ |spread G.l e| ≤ B)
    ∧ (∀ i : Fin 3, |G.b e i| ≤ B ∧ |D i.succ (fun z => S.n (place z)) e| ≤ B ∧ |D i.succ G.a e| ≤ B ∧ |D i.succ (fun z => S.f (place z)) e| ≤ B ∧ |D i.succ G.d e| ≤ B ∧ |S.P (place e) i| ≤ B ∧ |G.p e i| ≤ B ∧ |D i.succ (fun z => S.Y (place z)) e| ≤ B ∧ |D i.succ G.u e| ≤ B)
    ∧ (∀ i j : Fin 3, |G.s e i j| ≤ B ∧ |D 0 (fun z => G.s z i j) e| ≤ B ∧ |D i.succ (fun z => G.b z j) e| ≤ B ∧ ∀ m : Fin 3, |D m.succ (fun z => G.s z i j) e| ≤ B) ∧ ‖S.P (place e)‖ ≤ B ∧ ‖G.p e‖ ≤ B := by
  have u : D' ⊆ {e : Event | e 0 ∈ univ} := fun _ _ => trivial
  obtain ⟨Bn, n0, hn⟩ := (hS.n.kink isOpen_univ).Dbd isOpen_univ cD u
  obtain ⟨Bf, f0, hf⟩ := (hS.f.kink isOpen_univ).Dbd isOpen_univ cD u
  obtain ⟨By, y0, hy⟩ := (hS.Y.kink isOpen_univ).Dbd isOpen_univ cD u
  obtain ⟨Ba, a0, ha⟩ := hG.a.Dbd oJ cD hD
  obtain ⟨Bd, d0, hd⟩ := hG.d.Dbd oJ cD hD
  obtain ⟨Bu, u0, hu⟩ := hG.u.Dbd oJ cD hD
  choose Bb b0 hb using fun i => ((hG.b.i oJ i).kink oJ).Dbd oJ cD hD
  choose Bl l0 hl using fun i => ((hG.l.i oJ i).kink oJ).Dbd oJ cD hD
  choose Bs s0 hs using fun i j => ((hG.s.ij oJ i j).kink oJ).Dbd oJ cD hD
  obtain ⟨BP, hP⟩ := hS.P.2 D' u cD
  obtain ⟨Bp, hp⟩ := hG.p.2 D' hD cD
  have sb : ∀ i, Bb i ≤ ∑ i, Bb i := fun i => Finset.single_le_sum (fun i _ => b0 i) (Finset.mem_univ i)
  have ssb : ∀ i j, Bs i j ≤ ∑ i, ∑ j, Bs i j := fun i j => (Finset.single_le_sum (f := fun j => Bs i j) (fun j _ => s0 i j) (Finset.mem_univ j)).trans (Finset.single_le_sum (f := fun i => ∑ j, Bs i j) (fun i _ => Finset.sum_nonneg fun j _ => s0 i j) (Finset.mem_univ i))
  have pb := Finset.sum_nonneg fun i (_ : i ∈ Finset.univ) => b0 i
  have pl := Finset.sum_nonneg fun i (_ : i ∈ Finset.univ) => l0 i
  have ps := Finset.sum_nonneg fun i (_ : i ∈ Finset.univ) => Finset.sum_nonneg fun j (_ : j ∈ Finset.univ) => s0 i j
  have qP := le_max_right BP 0; have qp := le_max_right Bp 0; have rP := le_max_left BP 0; have rp := le_max_left Bp 0
  set X := ∑ i, Bb i; set L := ∑ i, Bl i; set Y := ∑ i, ∑ j, Bs i j; set P1 := max BP 0; set P2 := max Bp 0
  refine ⟨Bn + Bf + By + Ba + Bd + Bu + X + L + Y + P1 + P2, by positivity, fun e he => ⟨⟨?_, ?_, ?_, ?_⟩, ⟨?_, ?_⟩, fun i => ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩, fun i j => ⟨?_, ?_, ?_, fun m => ?_⟩, ?_, ?_⟩⟩
  · linarith [(hn e he).1]
  · linarith [(ha e he).1]
  · linarith [(hf e he).1]
  · linarith [(hd e he).1]
  · linarith [(hd e he).2 0]
  · have : |spread G.l e| ≤ L := (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun i _ => (hl i e he).2 _)
    linarith
  · linarith [(hb i e he).1, sb i]
  · linarith [(hn e he).2 i.succ]
  · linarith [(ha e he).2 i.succ]
  · linarith [(hf e he).2 i.succ]
  · linarith [(hd e he).2 i.succ]
  · linarith [(vabs (S.P (place e)) i).trans (hP e he)]
  · linarith [(vabs (G.p e) i).trans (hp e he)]
  · linarith [(hy e he).2 i.succ]
  · linarith [(hu e he).2 i.succ]
  · linarith [(hs i j e he).1, ssb i j]
  · linarith [(hs i j e he).2 0, ssb i j]
  · linarith [(hb j e he).2 i.succ, sb j]
  · linarith [(hs i j e he).2 m.succ, ssb i j]
  · linarith [hP e he]
  · linarith [hp e he]

/-- THE SECOND ORDER OF THE ACTION AT ONE EVENT IS moving - holding, evenly on every bounded piece -/
theorem two_core : ∃ a b, Two {e ∈ D' | place e ∉ Z} (fun e r => core w K S G r e) a b fun e => moving (w.par S.mu) K S G e - holding (w.par S.mu) K S G e := by
  set A := {e ∈ D' | place e ∉ Z} with hA
  obtain ⟨B, B0, hB⟩ := all_bd hS oJ hG cD hD
  obtain ⟨m, m0, hm⟩ := low_nf hS cD
  have sh : ∀ e ∈ A, ‖G.s e‖ ≤ B := fun e he => (pi_norm_le_iff_of_nonneg B0).2 fun i => (pi_norm_le_iff_of_nonneg B0).2 fun j => ((hB e he.1).2.2.2.1 i j).1
  have tr' : ∀ (e : Event), e 0 ∈ J → place e ∉ Z → ∀ c, ∑ i, D c (fun z => G.s z i i) e = 0 := fun e he hz c => by
    have s := (smooth_at hS oJ hG he hz).2.2.2.1
    rw [← (HasD.sum Finset.univ fun i => HasD.of (c := c) (s i i)).v, D_near (by filter_upwards [(isOpen_time oJ).mem_nhds he] with z hz; exact hG.even z hz) c]
    exact (HasD.const 0).v
  have st' : ∀ (e : Event), e 0 ∈ J → ∀ c i j, D c (fun z => G.s z i j) e = D c (fun z => G.s z j i) e := fun e he c i j => D_near (by filter_upwards [(isOpen_time oJ).mem_nhds he] with z hz; exact hG.sym z hz i j) c
  -- bending and helper
  set KK : Set KJ := Metric.closedBall 0 B ∩ {p | m ≤ p.1.1 ∧ m ≤ p.1.2.2.1} with hKK
  have c1 : IsClosed {p : KJ | m ≤ p.1.1} := isClosed_le continuous_const (by fun_prop)
  have c2 : IsClosed {p : KJ | m ≤ p.1.2.2.1} := isClosed_le continuous_const (by fun_prop)
  have cK : IsCompact KK := (isCompact_closedBall _ _).inter_right (c1.inter c2)
  have kc := Two.cont (A := A) (j := fun e => kjet S G e) cK (Φ := kin) (fun p hp => kin_ca (m0.trans_le hp.2.1).ne' (m0.trans_le hp.2.2).ne') fun e he => by
    obtain ⟨⟨a1, a2, a3, a4⟩, ⟨b1, b2⟩, c, d, _⟩ := hB e he.1
    refine ⟨?_, (hm e he.1).1, (hm e he.1).2.1⟩
    rw [mem_closedBall_zero_iff]
    simp only [kjet, Prod.norm_def, max_le_iff, pi_norm_le_iff_of_nonneg B0, Real.norm_eq_abs]
    exact ⟨⟨a1, a2, a3, a4⟩, ⟨b1, b2⟩, ⟨fun i => (c i).1, fun i => (c i).2.2.2.1, fun i => (c i).2.2.2.2.1⟩, ⟨fun i j => (d i j).1, fun i j => (d i j).2.1, fun i j => (d i j).2.2.1⟩, fun m i j => (d i j).2.2.2 m⟩
  -- curvature
  have T : Tame A (fun e => cjet S G e) B := by
    refine ⟨fun e he => (hB e he.1).1, fun e he i => ?_, sh, fun e he => ?_, fun e he => hG.sym e (hD he.1), fun e he m a b => st' e (hD he.1) _ a b, fun e he => hG.even e (hD he.1), fun e he m => tr' e (hD he.1) he.2 _⟩
    · obtain ⟨_, a, b, c, d, _⟩ := (hB e he.1).2.2.1 i; exact ⟨a, b, c, d⟩
    · exact (pi_norm_le_iff_of_nonneg B0).2 fun m => (pi_norm_le_iff_of_nonneg B0).2 fun i => (pi_norm_le_iff_of_nonneg B0).2 fun j => ((hB e he.1).2.2.2.1 i j).2.2.2 m
  obtain ⟨a1, b1, cu⟩ := two_curved T
  -- flux times slope
  have fl := Two.sum (A := A) (Finset.univ : Finset (Fin 3)) fun i _ => (two_lin (A := A) (u := fun e => S.P (place e) i) (v := fun e => G.p e i) ⟨B, fun e he => ((hB e he.1).2.2.1 i).2.2.2.2.2.1⟩ ⟨B, fun e he => ((hB e he.1).2.2.1 i).2.2.2.2.2.2.1⟩).mul
    (two_lin (A := A) (u := fun e => D i.succ (fun z => S.Y (place z)) e) (v := fun e => D i.succ G.u e) ⟨B, fun e he => ((hB e he.1).2.2.1 i).2.2.2.2.2.2.2.1⟩ ⟨B, fun e he => ((hB e he.1).2.2.1 i).2.2.2.2.2.2.2.2⟩)
  -- the push's energy
  have M : Mild A (fun e => S.n (place e)) G.a (fun e => S.f (place e)) G.d G.s (fun e => S.P (place e)) G.p B m :=
    ⟨m0, fun e he => (hB e he.1).1, fun e he => ⟨(hm e he.1).1, (hm e he.1).2.1⟩, sh, fun e he => hG.sym e (hD he.1), fun e he => hG.even e (hD he.1), fun e he => (hB e he.1).2.2.2.2⟩
  obtain ⟨b2, bo⟩ := two_bowed (w.par S.mu) M hS.low (fun e he => hS.door _ he.2) fun e he => hS.edge _ he.2
  choose b3 cl using fun j => two_clod hS oJ hG cD hD j
  refine ⟨_, _, ((((kc.add cu).cmul (1 / (16 * Real.pi * w.c.G))).add fl).sub bo |>.sub (Two.sum Finset.univ fun j _ => cl j)).congr one_pos (fun e _ r _ => ?_) (fun _ _ => rfl) (fun _ _ => rfl) fun e he => ?_⟩
  · unfold core flow; ring
  · obtain ⟨n0, f0⟩ := And.intro (hS.n0 (place e)) (hS.f0 (place e))
    have z := kin_zero (p := kjet S G e) n0.ne' f0.ne' (st' e (hD he.1) 0) (tr' e (hD he.1) he.2 0)
    have fd : DifferentiableAt ℝ S.f (place e) := (home_f hS _).1.diff
    have tw : ∑ i, ∑ j, ((kjet S G e).2.2.2.1.2.1 i j - (kjet S G e).2.2.2.1.2.2 i j - (kjet S G e).2.2.2.1.2.2 j i + 2 / 3 * LCC10.one i j (∑ l, (kjet S G e).2.2.2.1.2.2 l l)) ^ 2 = ∑ i, ∑ j, twist G e i j ^ 2 := rfl
    have sw : (kjet S G e).1.2.2.1 / (kjet S G e).1.1 * (6 * (kjet S G e).2.1.1 / (kjet S G e).1.2.2.1 - (∑ l, (kjet S G e).2.2.2.1.2.2 l l) - 6 * (∑ l, (kjet S G e).2.2.1.1 l * (kjet S G e).2.2.1.2.1 l) / (kjet S G e).1.2.2.1 - 3 * (kjet S G e).2.1.2 / (kjet S G e).1.2.2.1 ^ 6) = swell S G e := by
      unfold swell; simp only [dot_grad]
      have : ∀ l : Fin 3, D l.succ (fun z => S.f (place z)) e = fderiv ℝ S.f (place e) (EuclideanSpace.single l 1) := fun l => D_place fd l
      simp only [← this]; rfl
    rw [tw, sw] at z
    have be : bentR (cjet S G e) = bent S G e := rfl
    have st : strainR (w.par S.mu) (S.n (place e)) (G.a e) (S.f (place e)) (G.d e) (G.s e) (S.P (place e)) (G.p e) = strain (w.par S.mu) S G e := rfl
    have pg : ⟪G.p e, grad G.u e⟫ = ∑ i, G.p e i * D i.succ G.u e := by rw [PiLp.inner_apply]; exact Finset.sum_congr rfl fun i _ => by simp [grad, mul_comm]
    have mt : ∑ j, (K j).M (place e) * (S.f (place e) ^ 5 / (2 * S.n (place e))) * ‖gait G j e‖ ^ 2 - ∑ j, ((K j).M (place e) * (twice (fun x => S.n x / S.f x) (place e) (G.x j e) / 2 + ⟪G.x j e, grad (beat S G) e⟫ - G.d e / S.f (place e) * beat S G e)
        + (K j).m (place e) * (K j).f * (twice S.Y (place e) (G.x j e) / 2 + ⟪G.x j e, grad G.u e⟫)) = -∑ j, ((K j).M (place e) * (twice (fun x => S.n x / S.f x) (place e) (G.x j e) / 2 + ⟪G.x j e, grad (beat S G) e⟫ - G.d e / S.f (place e) * beat S G e - S.f (place e) ^ 5 / (2 * S.n (place e)) * ‖gait G j e‖ ^ 2)
        + (K j).m (place e) * (K j).f * (twice S.Y (place e) (G.x j e) / 2 + ⟪G.x j e, grad G.u e⟫)) := by
      rw [← Finset.sum_sub_distrib, ← Finset.sum_neg_distrib]; exact Finset.sum_congr rfl fun j _ => by ring
    have G1 : (w.par S.mu).G = w.c.G := rfl
    unfold moving holding
    simp only [z, be, st, pg, G1]
    have z1 : (kjet S G e).1.2.2.1 = S.f (place e) := rfl
    have z2 : (kjet S G e).1.1 = S.n (place e) := rfl
    simp only [z1, z2, mul_zero, zero_mul, zero_add, add_zero]
    linear_combination -mt
end LCC14
