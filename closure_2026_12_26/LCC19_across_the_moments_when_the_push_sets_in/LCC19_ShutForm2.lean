import LCC19_ShutN
import LCC19_ShutForm1
import LCC19_Cores
/-! NEAR A MOMENT OF Z THE CLOCK'S AND THE SHAPE'S EQUATIONS HAVE ONE SIGN, with numbers that do for all slices near it. They come from the limits at that moment (`Inside`) and, where these are not strict, from those of each slice near it. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19
open LCC1 LCC2 LCC3 LCC13
open LCC9 (Glued cube)
open LCC15 (pt pt1 pt_cont go_round Rd Rd_congr Tst LN LY Lk Hs Within)
open LCC18 (Sheets Lb Lr LP)
open LCC18.Rate (bb)
open LCC18.NearF (rr pp)
namespace Shut
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J Z : Set ℝ} {A z : ℝ} {S : Story k}
namespace Flat
variable (H : Flat w K J Z A S)
include H
/-- a field above zero is, near z, nearly in proportion to what it is at z -/
lemma ratio {f : Event → ℝ} (hf : Cont J A f) (p : ∀ e, e 0 ∈ J → 0 < f e) (hz : z ∈ J) {ε : ℝ} (hε : 0 < ε) : ∀ᶠ s in 𝓝 z, ∀ x, f (pt s x) ≤ (1 + ε) * f (pt z x) ∧ f (pt z x) ≤ (1 + ε) * f (pt s x) := by
  obtain ⟨c, c0, l⟩ := hf.low H.hA hz p
  have l0 := l.self_of_nhds
  filter_upwards [l, H.close hf hz (mul_pos hε c0)] with s l h x
  have a := abs_le.1 (h x)
  have b := mul_le_mul_of_nonneg_left (l x) hε.le; have b0 := mul_le_mul_of_nonneg_left (l0 x) hε.le
  constructor <;> linarith [a.1, a.2]
lemma c_v : Cont J A fun e => rr S e * bb S e ^ 3 := (cr H.j).mul ((cb H.j).pow 3)
lemma v_p (e : Event) (he : e 0 ∈ J) : 0 < rr S e * bb S e ^ 3 := mul_pos (r_pos' H.j he) (pow_pos (b_pos H.j he) 3)
lemma c_p : Cont J A fun e => bb S e / rr S e := (cb H.j).div (cr H.j) H.r0
lemma p_p (e : Event) (he : e 0 ∈ J) : 0 < bb S e / rr S e := div_pos (b_pos H.j he) (r_pos' H.j he)
lemma along {f : Event → ℝ} (hf : Cont J A f) {s : ℝ} (hs : s ∈ J) : Continuous fun x => f (pt s x) := LCC15.NearF.along fun x => hf.ca (pt s x) hs
/-- THE CLOCK'S FORM, near z -/
theorem kN_near (hz : z ∈ J) (W : ∀ s ∈ J \ Z, Within w K A s S) (I : Inside w K A z S) :
    ∃ c0 > 0, ∃ C0, 0 ≤ C0 ∧ ∀ᶠ s in 𝓝[≠] z, ∀ u u' f f' : ℝ → ℝ, Tst A u u' → Tst A f f' → Rd A (fun x => Lr S s x * Lb S s x ^ 3 * f x) = 0 →
      c0 * Rd A (fun x => u x ^ 2 + u' x ^ 2) ≤ 2 * Rd A (fun x => Lb S s x / Lr S s x * LN S s x ^ 2 * u' x ^ 2) + S.c1 w s * Rd A (fun x => Lr S s x * Lb S s x ^ 3 * LN S s x * u x ^ 2)
        - 24 * Real.pi * w.c.G * S.F.nu (pt s 0) * Rd A (fun x => Lr S s x * Lb S s x ^ 3 * LN S s x * u x * f x) + C0 * Rd A fun x => (f' x - LY S s x * u' x) ^ 2 := by
  obtain ⟨lo, hi, d, C, ⟨⟨l0, rate⟩, dep, -, long, thin⟩, -⟩ := I
  have G0 := w.c.hG; have pi := Real.pi_pos
  change 9 * Real.pi * w.c.G * calm K A z S ^ 2 * hi * (C * d) ^ 2 < lo ^ 3 * mass K A z S at thin
  have r := rate (pt z 0) rfl
  have hi0 : 0 < hi := l0.trans_le (r.1.trans r.2)
  have d0 : 0 ≤ d := by have := dep (pt z 0) (pt z 0) rfl rfl; linarith
  have nu0 := H.calm_p hz
  have m0 : 0 < mass K A z S := by
    have : 0 ≤ 9 * Real.pi * w.c.G * calm K A z S ^ 2 * hi * (C * d) ^ 2 := by positivity
    exact (pos_iff_pos_of_mul_pos (this.trans_lt thin)).1 (by positivity)
  -- a little room
  have cF : ContinuousAt (fun ε : ℝ => 9 * Real.pi * w.c.G * (calm K A z S + ε) ^ 2 * (hi + ε) * ((1 + ε) * C * (d + ε)) ^ 2 - (lo - ε) ^ 3 * (mass K A z S - ε)) 0 := by fun_prop
  have F0 : ∀ᶠ ε : ℝ in 𝓝 0, 9 * Real.pi * w.c.G * (calm K A z S + ε) ^ 2 * (hi + ε) * ((1 + ε) * C * (d + ε)) ^ 2 - (lo - ε) ^ 3 * (mass K A z S - ε) < 0 :=
    cF.tendsto.eventually (gt_mem_nhds (by simp only [add_zero, sub_zero, one_mul]; linarith))
  obtain ⟨ε, ⟨⟨h1, h2⟩, h3⟩, e0⟩ := (((((gt_mem_nhds l0).and (gt_mem_nhds m0)).and F0).filter_mono nhdsWithin_le_nhds).and (self_mem_nhdsWithin (s := Ioi (0 : ℝ)))).exists
  have e0 : 0 < ε := e0
  -- bounds
  obtain ⟨v1, v10, hv1⟩ := H.c_v.low H.hA hz H.v_p
  obtain ⟨p1, p10, hp1⟩ := H.c_p.low H.hA hz H.p_p
  obtain ⟨p2, p20, hp2⟩ := H.c_p.fine.bdd H.oJ H.ap H.hA hz
  have l0' : 0 < lo - ε := by linarith
  have m0' : 0 < mass K A z S - ε := by linarith
  obtain ⟨c0, c00, C0, C00, key⟩ := Cores.clock_all H.hA (κ1 := 24 * Real.pi * w.c.G * (calm K A z S + ε)) (c1 := 8 * Real.pi * w.c.G * (lo - ε) * (mass K A z S - ε)) (lo := lo - ε) (hi := hi + ε) (d := d + ε) (C := (1 + ε) * C) (v1 := v1) (p1 := p1) (p2 := p2)
    l0' (by linarith) v10 p10 p20 (by positivity) (by
      have := mul_lt_mul_of_pos_left h3 (by positivity : 0 < 64 * Real.pi * w.c.G); linarith)
  refine ⟨c0, c00, C0, C00, ?_⟩
  filter_upwards [near_off H.oJ H.ap hz, nhdsWithin_le_nhds hv1, nhdsWithin_le_nhds hp1, hp2, nhdsWithin_le_nhds (H.rate_near hz rate e0), nhdsWithin_le_nhds (H.dep_near hz dep e0), nhdsWithin_le_nhds (H.ratio H.c_v H.v_p hz e0), nhdsWithin_le_nhds (H.ratio H.c_p H.p_p hz e0),
    nhdsWithin_le_nhds ((H.c_calm hz).tendsto.eventually (gt_mem_nhds (by linarith : calm K A z S < calm K A z S + ε))), nhdsWithin_le_nhds ((H.c_mass hz).tendsto.eventually (lt_mem_nhds (by linarith : mass K A z S - ε < mass K A z S)))]
    with s hs hv1 hp1 hp2 rate' dep' rv rp cs ms u u' f f' hu hf m
  obtain ⟨_, _, _, _, R', -⟩ := W s hs
  have cN : Continuous (LN S s) := H.along (cN H.j) hs.1
  have cY : Continuous (LY S s) := H.along (cY H.j) hs.1
  have cv : Continuous fun x => Lr S s x * Lb S s x ^ 3 := H.along H.c_v hs.1
  have cp : Continuous fun x => Lb S s x / Lr S s x := H.along H.c_p hs.1
  have n0 := calm_nonneg (K := K) H.hA H.hK H.M hs
  refine key _ _ _ _ _ _ cv cp cN cY hv1 hp1 (fun x => (le_abs_self _).trans (hp2 x)) (fun x => (rate' (pt s x) rfl).1) (fun x => (rate' (pt s x) rfl).2) (fun x => Y_le H.U H.hA H.hK H.M hs dep' (e := pt s x) rfl) ?_ ?_ ?_ u u' f f' hu hf m
  · rw [H.nu_all (e := pt s 0) hs.1]
    show |24 * Real.pi * w.c.G * calm K A s S| ≤ _
    rw [abs_of_nonneg (by positivity)]; exact mul_le_mul_of_nonneg_left cs.le (by positivity)
  · refine le_trans ?_ (clock_low H.U H.hA H.hK H.M hs l0' (fun e he => (rate' e he).1) R'.grows)
    exact mul_le_mul_of_nonneg_left ms.le (by positivity)
  · intro f f' h m
    exact long_move H.hA e0.le (H.along H.c_v hz) (H.along H.c_p hz) cv cp (fun x => H.v_p (pt z x) hz) (fun x => H.v_p (pt s x) hs.1) (fun x => (rv x).1) (fun x => (rp x).2) (fun f f' h m => H.long_z hz long h m) h m
/-- THE SHAPE'S FORM, near z -/
theorem kB_near (hz : z ∈ J) (th : ContinuousAt w.thr (S.F.mu (pt z 0))) (W : ∀ s ∈ J \ Z, Within w K A s S) (I : Inside w K A z S) :
    ∃ c0 > 0, ∀ᶠ s in 𝓝[≠] z, ∀ τ τ' : ℝ → ℝ, Tst A τ τ' → c0 * Rd A (fun x => τ x ^ 2 + τ' x ^ 2) ≤ 4 * Rd A (fun x => Lb S s x * LN S s x / Lr S s x * τ' x ^ 2)
      + Rd A fun x => Lr S s x * Lb S s x ^ 3 * τ x ^ 2 * (-8 * (Lk S s ^ 2 / 3 - w.Lam) * LN S s x - 64 * Real.pi * w.c.G * LN S s x * Hs w.c (w.thr (S.F.mu (pt s 0))) (LP S s x / Lb S s x ^ 2) + 6 * S.c1 w s - 144 * Real.pi * w.c.G * S.F.nu (pt s 0) * LY S s x) := by
  obtain ⟨lo, hi, d, C, ⟨⟨l0, rate⟩, dep, -, -, -⟩, e1, -, -, thin⟩ := I
  have G0 := w.c.hG; have pi := Real.pi_pos
  change 17 * calm K A z S * d + 16 * (w.c.a0 * w.thr (charge K A z S) * d) ^ 2 / (Real.pi * w.c.G * lo) < 3 * lo * mass K A z S at thin
  have d0 : 0 ≤ d := by have := dep (pt z 0) (pt z 0) rfl rfl; linarith
  have nu0 := H.calm_p hz
  have m0 : 0 < mass K A z S := by
    have : 0 ≤ 17 * calm K A z S * d + 16 * (w.c.a0 * w.thr (charge K A z S) * d) ^ 2 / (Real.pi * w.c.G * lo) := by positivity
    exact (pos_iff_pos_of_mul_pos (this.trans_lt thin)).1 (by positivity)
  rw [H.mu_all (e := pt z 0) hz] at th
  have th : ContinuousAt w.thr (charge K A z S) := th
  have t0 := w.pos (charge K A z S)
  -- a little room
  let Bε : ℝ → ℝ := fun ε => 2 * (128 * (d + ε) ^ 2 * (w.c.a0 * (w.thr (charge K A z S) + ε)) ^ 2 / (lo - ε) + 64 * Real.pi * w.c.G * (calm K A z S + ε) * (d + ε))
  let qε : ℝ → ℝ := fun ε => 48 * Real.pi * w.c.G * (lo - ε) * (mass K A z S - ε) - 144 * Real.pi * w.c.G * (calm K A z S + ε) * (d + ε)
  have cF : ContinuousAt (fun ε : ℝ => Bε ε - qε ε) 0 := by
    have : ContinuousAt (fun ε : ℝ => 128 * (d + ε) ^ 2 * (w.c.a0 * (w.thr (charge K A z S) + ε)) ^ 2 / (lo - ε)) 0 := ContinuousAt.div (by fun_prop) (by fun_prop) (by rw [sub_zero]; exact l0.ne')
    simp only [Bε, qε]; fun_prop
  have F0 : ∀ᶠ ε : ℝ in 𝓝 0, Bε ε - qε ε < 0 := cF.tendsto.eventually (gt_mem_nhds (by
    simp only [Bε, qε, add_zero, sub_zero]
    have a := mul_lt_mul_of_pos_left thin (by positivity : 0 < 16 * Real.pi * w.c.G)
    have x : 16 * Real.pi * w.c.G * (16 * (w.c.a0 * w.thr (charge K A z S) * d) ^ 2 / (Real.pi * w.c.G * lo)) = 2 * (128 * d ^ 2 * (w.c.a0 * w.thr (charge K A z S)) ^ 2 / lo) := by field_simp; ring
    rw [mul_add, x] at a; linarith))
  obtain ⟨ε, ⟨⟨h1, h2⟩, h3⟩, e0⟩ := (((((gt_mem_nhds l0).and (gt_mem_nhds m0)).and F0).filter_mono nhdsWithin_le_nhds).and (self_mem_nhdsWithin (s := Ioi (0 : ℝ)))).exists
  have e0 : 0 < ε := e0
  have l0' : 0 < lo - ε := by linarith
  -- bounds
  obtain ⟨v1, v10, hv1⟩ := H.c_v.low H.hA hz H.v_p
  have cpN : Cont J A fun e => bb S e / rr S e * S.N e := H.c_p.mul (cN H.j)
  obtain ⟨p1, p10, hp1⟩ := cpN.low H.hA hz fun e he => mul_pos (H.p_p e he) (N0 H.j he)
  have cflux : Cont J A fun e => pp S e / bb S e ^ 2 := H.c_pp.div ((cb H.j).pow 2) fun e he => pow_ne_zero 2 (H.b0 e he)
  obtain ⟨Bp, Bp0, hBp⟩ := cflux.fine.bdd H.oJ H.ap H.hA hz
  obtain ⟨Bn, Bn0, hBn⟩ := (cN H.j).fine.bdd H.oJ H.ap H.hA hz
  have e00 := w.c.he
  have B0 : 0 ≤ Bε ε := by simp only [Bε]; positivity
  obtain ⟨c0, c00, key⟩ := Cores.shape_all H.hA (g := 64 * Real.pi * w.c.G) (B := Bε ε) (q := qε ε) (v1 := v1) (p1 := p1) (h1 := Bn * (4 * Real.pi * w.c.G / w.c.eps * Bp ^ 2)) (by positivity) B0 v10 p10 (by positivity) (by linarith)
  refine ⟨c0, c00, ?_⟩
  have thn : ∀ᶠ s in 𝓝 z, w.thr (charge K A s S) < w.thr (charge K A z S) + ε := (ContinuousAt.comp (f := fun s => charge K A s S) th (H.c_charge hz)).tendsto.eventually (gt_mem_nhds (by simp only [Function.comp]; linarith))
  filter_upwards [near_off H.oJ H.ap hz, nhdsWithin_le_nhds hv1, nhdsWithin_le_nhds hp1, hBp, hBn, nhdsWithin_le_nhds (H.rate_near hz rate e0), nhdsWithin_le_nhds (H.dep_near hz dep e0), nhdsWithin_le_nhds thn,
    nhdsWithin_le_nhds ((H.c_calm hz).tendsto.eventually (gt_mem_nhds (by linarith : calm K A z S < calm K A z S + ε))), nhdsWithin_le_nhds ((H.c_mass hz).tendsto.eventually (lt_mem_nhds (by linarith : mass K A z S - ε < mass K A z S)))]
    with s hs hv1 hp1 hBp hBn rate' dep' ts cs ms τ τ' hτ
  obtain ⟨lo1, hi1, d1, _, R1, S1⟩ := W s hs
  obtain ⟨⟨l1, rate1⟩, dep1, grows, -, -⟩ := R1
  obtain ⟨-, hl1, dl1, -⟩ := S1
  -- the better of the two limits, one by one
  set lo2 := max lo1 (lo - ε) with hlo
  set hi2 := min hi1 (hi + ε) with hhi
  set d2 := min d1 (d + ε) with hd
  have l2 : 0 < lo2 := lt_max_of_lt_left l1
  have r2 : ∀ e : Event, e 0 = s → lo2 ≤ S.N e ∧ S.N e ≤ hi2 := fun e he => ⟨max_le (rate1 e he).1 (rate' e he).1, le_min (rate1 e he).2 (rate' e he).2⟩
  have p2 : ∀ e e' : Event, e 0 = s → e' 0 = s → S.Y e - S.Y e' ≤ d2 := fun e e' he he' => le_min (dep1 e e' he he') (dep' e e' he he')
  have dl2 : 8 * d2 ≤ lo2 := by have := min_le_left d1 (d + ε); have := le_max_left lo1 (lo - ε); linarith
  have hl2 : 2 * hi2 ≤ 3 * lo2 := by have := min_le_left hi1 (hi + ε); have := le_max_left lo1 (lo - ε); linarith
  have d20 : 0 ≤ d2 := by have := p2 (pt s 0) (pt s 0) rfl rfl; linarith
  have d2e : d2 ≤ d + ε := min_le_right _ _
  have l2e : lo - ε ≤ lo2 := le_max_right _ _
  have n0 := calm_nonneg (K := K) H.hA H.hK H.M hs
  have ts0 := w.pos (charge K A s S)
  have cN' : Continuous (LN S s) := H.along (cN H.j) hs.1
  have cY' : Continuous (LY S s) := H.along (cY H.j) hs.1
  have cv : Continuous fun x => Lr S s x * Lb S s x ^ 3 := H.along H.c_v hs.1
  have cp : Continuous fun x => Lb S s x / Lr S s x := H.along H.c_p hs.1
  have cH : Continuous fun x => S.H w (pt s x) := LCC15.Fn_rd (fH (w := w) H.M hs)
  have up : 2 * (128 * d2 ^ 2 * (w.c.a0 * w.thr (charge K A s S)) ^ 2 / lo2 + 64 * Real.pi * w.c.G * calm K A s S * d2) ≤ Bε ε := by
    have a0 := w.c.ha
    have x1 : 128 * d2 ^ 2 * (w.c.a0 * w.thr (charge K A s S)) ^ 2 / lo2 ≤ 128 * (d + ε) ^ 2 * (w.c.a0 * (w.thr (charge K A z S) + ε)) ^ 2 / (lo - ε) := by gcongr
    have x2 : 64 * Real.pi * w.c.G * calm K A s S * d2 ≤ 64 * Real.pi * w.c.G * (calm K A z S + ε) * (d + ε) := by gcongr
    simp only [Bε]; linarith
  have dn : qε ε ≤ 48 * Real.pi * w.c.G * lo2 * mass K A s S - 144 * Real.pi * w.c.G * calm K A s S * d2 := by
    have x1 : 48 * Real.pi * w.c.G * (lo - ε) * (mass K A z S - ε) ≤ 48 * Real.pi * w.c.G * lo2 * mass K A s S := by
      have : 0 < mass K A z S - ε := by linarith
      gcongr
    have x2 : 144 * Real.pi * w.c.G * calm K A s S * d2 ≤ 144 * Real.pi * w.c.G * (calm K A z S + ε) * (d + ε) := by gcongr
    simp only [qε]; linarith
  have fin := key (fun x => Lr S s x * Lb S s x ^ 3) (fun x => Lb S s x / Lr S s x) (LN S s) (fun x => S.H w (pt s x)) (fun x => -8 * (Lk S s ^ 2 / 3 - w.Lam) * LN S s x + 6 * S.c1 w s - 144 * Real.pi * w.c.G * calm K A s S * LY S s x)
    cv cp cN' cH (by fun_prop) hv1 hp1 (fun x => by
      obtain ⟨w0, w1⟩ := weight_le (w := w) H.U H.hA H.hK H.M H.F' hs x
      have n1 : LN S s x ≤ Bn := (le_abs_self _).trans (hBn x)
      have b1 : (LP S s x / Lb S s x ^ 2) ^ 2 ≤ Bp ^ 2 := by rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) (hBp x) 2
      have g0 : 0 ≤ 4 * Real.pi * w.c.G / w.c.eps := by positivity
      exact mul_le_mul n1 (w1.trans (mul_le_mul_of_nonneg_left b1 g0)) w0 Bn0)
    (fun τ τ' h => by
      have a := weigh_flat H.U H.hA H.hK H.M H.F' hs l2 (fun e he => (r2 e he).1) p2 e1 dl2 h
      have r0 : 0 ≤ Rd A fun x => Lr S s x * Lb S s x ^ 3 * τ x ^ 2 := LCC15.Rd_nonneg H.hA.le fun x => mul_nonneg (H.v_p (pt s x) hs.1).le (sq_nonneg _)
      have := mul_le_mul_of_nonneg_right up r0; linarith)
    (fun x => dn.trans (rest_low H.U H.hA H.hK H.M hs l2 r2 p2 grows hl2 x)) τ τ' hτ
  refine fin.trans (le_of_eq ?_)
  have fHx : ∀ x, Hs w.c (w.thr (S.F.mu (pt s 0))) (LP S s x / Lb S s x ^ 2) = S.H w (pt s x) := fun x => (flat_H H.U H.hA H.hK H.M H.F' hs x).symm
  rw [show S.F.nu (pt s 0) = calm K A s S from H.nu_all (e := pt s 0) hs.1]
  congr 1
  · congr 1; exact Rd_congr fun x => by ring
  · exact Rd_congr fun x => by rw [fHx]; ring
end Flat
end Shut
end LCC19
