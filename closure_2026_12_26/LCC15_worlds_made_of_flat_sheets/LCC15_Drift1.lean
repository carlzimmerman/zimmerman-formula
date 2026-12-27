import LCC13_Two6
/-! The action at one event when the slices drift: clock's rate N, drift V and shape h need one continuous slope each and no more. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC15.Drift
open LCC1 LCC2 LCC3 LCC13
open LCC4 (HasD D_near)
open LCC9 (spread)
open LCC10 hiding Same Bump

section theta
variable {N : Event → ℝ} {V : Event → Space} {h : Event → Shape} {e : Event} {q : Shape}
/-- the clock's spreading: the bending rate's trace over N -/
lemma Theta_mix1 (hp : 0 < N e) (H : Inv (h e) q) (hd : 0 < (Matrix.of (h e)).det) (hz : ∀ᶠ z in 𝓝 e, ∀ i j, h z i j = h z j i) (qs : ∀ i j, q i j = q j i)
    (hN : ContDiffAt ℝ 1 N e) (hV : ∀ i, ContDiffAt ℝ 1 (fun z => V z i) e) (hh : ∀ i j, ContDiffAt ℝ 1 (fun z => h z i j) e) :
    Theta (mix (N e) (V e) (h e)) (slopes (fun z => mix (N z) (V z) (h z)) e) = (∑ i, up q (Ee V h e) i i) / N e := by
  -- a shape symmetric everywhere, the same near e
  let h' : Event → Shape := fun z i j => (h z i j + h z j i) / 2
  have near : ∀ᶠ z in 𝓝 e, h' z = h z := hz.mono fun z k => by funext i j; simp only [h', k j i]; ring
  have at_e : h' e = h e := near.self_of_nhds
  have hh' : ∀ i j, ContDiffAt ℝ 1 (fun z => h' z i j) e := fun i j => ((hh i j).add (hh j i)).div_const 2
  have sl : slopes (fun z => mix (N z) (V z) (h z)) e = slopes (fun z => mix (N z) (V z) (h' z)) e := by
    funext c a b; exact (D_near (near.mono fun z k => by simp only [k]) c).symm
  have sD' : sD h' e = sD h e := by funext c i j; exact D_near (near.mono fun z k => by simp only [k]) c
  have Ee' : Ee V h' e = Ee V h e := by unfold Ee; rw [sD', at_e]
  have dN := hN.differentiableAt (by simp); have dV := fun i => (hV i).differentiableAt (by simp); have dh := fun i j => (hh' i j).differentiableAt (by simp)
  have H' : Inv (h' e) q := by rw [at_e]; exact H
  have hd' : 0 < (Matrix.of (h' e)).det := by rw [at_e]; exact hd
  have gc : ∀ a b, ContDiffAt ℝ 1 (fun z => mix (N z) (V z) (h' z) a b) e := fun a b => by
    have n1 := hN.of_le (m := 1) (by simp); have v1 := fun i => (hV i).of_le (m := 1) (by simp); have h1 := fun i j => (hh' i j).of_le (m := 1) (by simp)
    refine Fin.cases (Fin.cases ?_ (fun j => ?_) b) (fun i => Fin.cases ?_ (fun j => ?_) b) a
    · exact (n1.pow 2).neg.add (ContDiffAt.sum fun i _ => ContDiffAt.sum fun j _ => ((h1 i j).mul (v1 i)).mul (v1 j))
    · show ContDiffAt ℝ 1 (fun z => ∑ i, h' z i j * V z i) e; exact ContDiffAt.sum fun i _ => (h1 i j).mul (v1 i)
    · show ContDiffAt ℝ 1 (fun z => ∑ j, h' z i j * V z j) e; exact ContDiffAt.sum fun j _ => (h1 i j).mul (v1 j)
    · exact h1 i j
  have g0 : (mix (N e) (V e) (h' e)).det < 0 := by rw [mix_det]; have := mul_pos (pow_pos hp 2) hd'; linarith
  have i0 : (mix (N e) (V e) (h' e))⁻¹ 0 0 < 0 := by rw [mix_inv hp.ne' _ H', inm00]; have := inv_pos.2 (pow_pos hp 2); linarith
  have u := u2.1 (fun z => mix (N z) (V z) (h' z)) e (fun z => mix_symm _ _ fun i j => by simp only [h']; ring) gc g0 i0
  rw [sl, ← at_e, ← Ee']
  -- vol times the clock's direction
  have pos : ∀ᶠ z in 𝓝 e, 0 < N z ∧ 0 < (Matrix.of (h' z)).det := by
    have c1 := continuousAt_const.eventually_lt hN.continuousAt hp
    have c2 : ContinuousAt (fun z => (Matrix.of (h' z)).det) e := by
      simp only [Matrix.det_fin_three, Matrix.of_apply]
      have k := fun i j => (hh' i j).continuousAt
      exact ((((((k 0 0).mul (k 1 1)).mul (k 2 2)).sub (((k 0 0).mul (k 1 2)).mul (k 2 1))).sub (((k 0 1).mul (k 1 0)).mul (k 2 2))).add (((k 0 1).mul (k 1 2)).mul (k 2 0))).add (((k 0 2).mul (k 1 0)).mul (k 2 1)) |>.sub (((k 0 2).mul (k 1 1)).mul (k 2 0))
    exact c1.and (continuousAt_const.eventually_lt c2 hd')
  have one1 : ∀ z, 0 < N z → 0 < (Matrix.of (h' z)).det → vol (mix (N z) (V z) (h' z)) * clock (mix (N z) (V z) (h' z)) 0 = Fo (fun _ => 1) h' z := fun z n d => by
    unfold clock Fo; rw [mix_vol n, mix_lapse n _ (qi_inv d), mix_inv n.ne' _ (qi_inv d), inm00]; field_simp
  have one2 : ∀ (i : Fin 3) z, 0 < N z → 0 < (Matrix.of (h' z)).det → vol (mix (N z) (V z) (h' z)) * clock (mix (N z) (V z) (h' z)) i.succ = -(Fo (fun _ => 1) h' z * V z i) := fun i z n d => by
    unfold clock Fo; rw [mix_vol n, mix_lapse n _ (qi_inv d), mix_inv n.ne' _ (qi_inv d), inms0]; field_simp
  have F1 := fun c => Fo_D (N := fun _ => 1) (h := h') (e := e) one_pos H' hd' qs (differentiableAt_const _) dh c
  rw [Fin.sum_univ_succ, D_near (pos.mono fun z k => one1 z k.1 k.2) 0, (F1 0).v] at u
  have k2 : ∀ i : Fin 3, D i.succ (fun z => vol (mix (N z) (V z) (h' z)) * clock (mix (N z) (V z) (h' z)) i.succ) e = _ := fun i =>
    (D_near (pos.mono fun z k => one2 i z k.1 k.2) i.succ).trans (hmul (F1 i.succ) (hof ((hV i).differentiableAt (by simp)))).neg.v
  simp only [k2] at u
  rw [mix_vol hp] at u
  have hs' : ∀ i j, h' e i j = h' e j i := fun i j => by simp only [h']; ring
  rw [tr_E H' hs' qs]
  have r0 : 0 < √(Matrix.of (h' e)).det := Real.sqrt_pos.2 hd'
  have z1 : ∀ c, D c (fun _ : Event => (1 : ℝ)) e = 0 := fun c => (HasD.const 1).v
  have f1 : Fo (fun _ => 1) h' e = √(Matrix.of (h' e)).det := by simp [Fo]
  simp only [z1, f1] at u
  have vd : ∀ c i, D c (fun z => V z i) e = vD V e c i := fun _ _ => rfl
  simp only [vd] at u
  rw [eq_div_iff hp.ne']
  refine mul_left_cancel₀ r0.ne' ?_
  calc _ = N e * √(Matrix.of (h' e)).det * Theta (mix (N e) (V e) (h' e)) (slopes (fun z => mix (N z) (V z) (h' z)) e) := by ring
    _ = _ := by rw [u]; simp only [Fin.sum_univ_three]; ring

/-- gravity's part, before the sum of slopes is split off -/
lemma Lag_drift (hp : 0 < N e) (H : Inv (h e) q) (hz : ∀ᶠ z in 𝓝 e, ∀ i j, h z i j = h z j i) (qs : ∀ i j, q i j = q j i)
    (dN : DifferentiableAt ℝ N e) (dV : ∀ i, DifferentiableAt ℝ (fun z => V z i) e) (dh : ∀ i j, DifferentiableAt ℝ (fun z => h z i j) e) :
    Lag (mix (N e) (V e) (h e)) (slopes (fun z => mix (N z) (V z) (h z)) e) = N e * √(Matrix.of (h e)).det * (
      (N e)⁻¹ ^ 2 * (∑ i, ∑ j, up q (Ee V h e) i j * up q (Ee V h e) j i - (∑ i, up q (Ee V h e) i i) ^ 2) + L3 q (sD h e) - (N e)⁻¹ * ∑ k : Fin 3, D k.succ N e * Fl q (sD h e) k
      + (N e)⁻¹ ^ 2 * (-(∑ i : Fin 3, ∑ j : Fin 3, vD V e j.succ i * vD V e i.succ j) - (∑ i, up q (Ee V h e) i i) * (∑ i : Fin 3, vD V e i.succ i)
        + (N e)⁻¹ * (D 0 N e - ∑ i : Fin 3, V e i * D i.succ N e) * (∑ i : Fin 3, vD V e i.succ i)
        + ∑ i : Fin 3, (∑ l, ga q (sD h e) l i l - (N e)⁻¹ * D i.succ N e) * (vD V e 0 i - ∑ l : Fin 3, V e l * vD V e l.succ i))) := by
  have hs := hz.self_of_nhds
  have ss : ∀ c i j, sD h e c i j = sD h e c j i := fun c i j => D_near (hz.mono fun z k => k i j) c
  rw [slopes_mix dN dV dh, mix_eq, Lag_move _ (sh_sh (V e)) (sh_det _) _ fun c => kb_tl (N e) (V e) (h e) (fun c => D c N e) (vD V e) (sD h e) c,
    Lag_kb hp.ne' H hs qs (n := tl (V e) fun c => D c N e) (v := fun d i => tl (V e) (fun c => vD V e c i) d) (s := fun d i j => tl (V e) (fun c => sD h e c i j) d)
      (fun c i j => by congr 1; funext d; exact ss d i j) hp]
  have e1 : Eb (h e) (fun d i => tl (V e) (fun c => vD V e c i) d) ((fun d i j => tl (V e) (fun c => sD h e c i j) d) 0) = Ee V h e := by
    funext i j; simp only [Ee, Eb, tl0, tls]
  have e2 : ga q (fun d i j => tl (V e) (fun c => sD h e c i j) d) = ga q (sD h e) := by funext k i j; simp only [ga, tls]
  have e3 : L3 q (fun d i j => tl (V e) (fun c => sD h e c i j) d) = L3 q (sD h e) := by simp only [L3, e2]
  have e4 : ∀ k, Fl q (fun d i j => tl (V e) (fun c => sD h e c i j) d) k = Fl q (sD h e) k := fun k => by simp only [Fl, e2]
  rw [e1, e2, e3]; simp only [e4, tl0, tls]
end theta

/-- what is taken along by the clock's rate, and by its slopes -/
noncomputable def Aa (w : Law) {k : ℕ} (F : World k) (h : Event → Shape) (e : Event) : ℝ :=
  √(Matrix.of (h e)).det * (along (F.P e) F.y e - Wr w.c (w.thr (F.mu e)) √(sq (h e) (F.P e)) + F.y e * F.nu e + F.kap e * F.mu e + along (F.Q e) F.kap e + along (F.Z e) F.nu e + along (F.Xi e) F.mu e)
    - 2 * w.Lam * √(Matrix.of (h e)).det / (16 * Real.pi * w.c.G)
noncomputable def Bb {k : ℕ} (F : World k) (h : Event → Shape) (e : Event) (i : Fin 3) : ℝ := √(Matrix.of (h e)).det * (F.y e * F.P e i + F.kap e * F.Q e i)

/-- THE WHOLE ACTION AT ONE EVENT, with a drift -/
theorem dens_drift {k : ℕ} (w : Law) (K : Fin k → Kind) {F : World k} {N : Event → ℝ} {V : Event → Space} {h : Event → Shape} (l : Event → Space) {e : Event}
    (hg : ∀ᶠ z in 𝓝 e, F.g z = mix (N z) (V z) (h z) ∧ 0 < N z ∧ 0 < (Matrix.of (h z)).det ∧ ∀ i j, h z i j = h z j i)
    (cN : ContDiffAt ℝ 1 N e) (cV : ∀ i, ContDiffAt ℝ 1 (fun z => V z i) e) (ch : ∀ i j, ContDiffAt ℝ 1 (fun z => h z i j) e) :
    LCC11.dens w K F l e = (N e)⁻¹ * √(Matrix.of (h e)).det * (∑ i, ∑ j, up (qi (h e)) (Ee V h e) i j * up (qi (h e)) (Ee V h e) j i - (∑ i, up (qi (h e)) (Ee V h e) i i) ^ 2) / (16 * Real.pi * w.c.G)
      + √(Matrix.of (h e)).det * (N e * L3 (qi (h e)) (sD h e) - ∑ k : Fin 3, D k.succ N e * Fl (qi (h e)) (sD h e) k) / (16 * Real.pi * w.c.G)
      + (N e)⁻¹ * √(Matrix.of (h e)).det * (-(∑ i : Fin 3, ∑ j : Fin 3, vD V e j.succ i * vD V e i.succ j) - (∑ i, up (qi (h e)) (Ee V h e) i i) * (∑ i : Fin 3, vD V e i.succ i)
        + (N e)⁻¹ * (D 0 N e - ∑ i : Fin 3, V e i * D i.succ N e) * (∑ i : Fin 3, vD V e i.succ i)
        + ∑ i : Fin 3, (∑ l, ga (qi (h e)) (sD h e) l i l - (N e)⁻¹ * D i.succ N e) * (vD V e 0 i - ∑ l : Fin 3, V e l * vD V e l.succ i)) / (16 * Real.pi * w.c.G)
      + (N e)⁻¹ * (4 * (∑ i, up (qi (h e)) (Ee V h e) i i) * spread l e - 6 * (spread l e ^ 2 / √(Matrix.of (h e)).det)) / (16 * Real.pi * w.c.G)
      + N e * Aa w F h e + ∑ i : Fin 3, D i.succ N e * Bb F h e i
      - ∑ j, bit ((K j).M (place e)) ((K j).m (place e)) (K j).f (F.g (spot (F.v j) e)) (F.y (spot (F.v j) e)) (F.kap (spot (F.v j) e)) (pace (F.v j) e) := by
  obtain ⟨g0, hp, hd, hz⟩ := hg.self_of_nhds
  have H := qi_inv hd
  have qs := qi_symm hz
  have sy : ∀ᶠ z in 𝓝 e, ∀ i j, h z i j = h z j i := hg.mono fun z k => k.2.2.2
  have lap : ∀ᶠ z in 𝓝 e, lapse (F.g z) = N z := hg.mono fun z k => by rw [k.1]; exact mix_lapse k.2.1 _ (qi_inv k.2.2.1)
  have dl : ∀ c, D c (fun z => lapse (F.g z)) e = D c N e := fun c => D_near lap c
  have sl : slopes F.g e = slopes (fun z => mix (N z) (V z) (h z)) e := by
    funext c a b; exact D_near (hg.mono fun z k => by simp only [k.1]) c
  have ln : len (F.g e) (F.P e) = √(sq (h e) (F.P e)) := by rw [g0]; rfl
  have rt : LCC11.root (F.g e) = √(Matrix.of (h e)).det := by rw [g0]; rfl
  have vl : vol (F.g e) = N e * √(Matrix.of (h e)).det := by rw [g0, mix_vol hp]
  have Th : Theta (F.g e) (slopes F.g e) = (∑ i, up (qi (h e)) (Ee V h e) i i) / N e := by rw [sl, g0]; exact Theta_mix1 hp H hd sy qs cN cV ch
  have La := Lag_drift hp H sy qs (cN.differentiableAt (by simp)) (fun i => (cV i).differentiableAt (by simp)) fun i j => (ch i j).differentiableAt (by simp)
  rw [← g0, ← sl] at La
  unfold LCC11.dens LCC9.dens LCC3.dens
  simp only [LCC9.lift, LCC11.lift, along, dl, lap.self_of_nhds, ln, rt, vl, Th, La, Wr_eq, Aa, Bb]
  generalize ∑ i, ∑ j, up (qi (h e)) (Ee V h e) i j * up (qi (h e)) (Ee V h e) j i = EE
  generalize ∑ i, up (qi (h e)) (Ee V h e) i i = θ
  generalize ∑ j : Fin k, bit _ _ _ _ _ _ _ = B
  generalize Wr w.c _ _ = W
  generalize L3 _ _ = l3
  generalize Fl (qi (h e)) (sD h e) = fl
  generalize ∑ i : Fin 3, ∑ j : Fin 3, vD V e j.succ i * vD V e i.succ j = vv
  generalize ∑ i : Fin 3, vD V e i.succ i = v1
  generalize ∑ i : Fin 3, (∑ l, ga (qi (h e)) (sD h e) l i l - (N e)⁻¹ * D i.succ N e) * (vD V e 0 i - ∑ l : Fin 3, V e l * vD V e l.succ i) = v2
  generalize D 0 N e - ∑ i : Fin 3, V e i * D i.succ N e = v3
  have r0 := (Real.sqrt_pos.2 hd).ne'
  generalize √(Matrix.of (h e)).det = r at *
  have pg : 16 * Real.pi * w.c.G ≠ 0 := by have := w.c.hG; have := Real.pi_pos; positivity
  have pn := hp.ne'
  simp only [Fin.sum_univ_three]
  field_simp
  ring
end LCC15.Drift
