import LCC11_Same
import LCC13_Law
/-! The action at one event as a function of the fields there and of their slopes, where there is no drift. Clock and shape need one slope each and no more. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near)
open LCC9 (spread)
open LCC10 hiding Same

/-! ### gravity's part and the clock's spreading, at a point -/
section point
variable {N : ℝ} {h q : Shape} {n : Fin 4 → ℝ} {s : Fin 4 → Shape}
lemma still_E (h : Shape) (s0 : Shape) : Eb h (fun _ _ => 0) s0 = fun i j => s0 i j / 2 := by funext i j; simp [Eb]
/-- the clock's spreading where there is no drift -/
lemma Theta_kb (hN : 0 < N) (H : Inv h q) (hs : ∀ i j, h i j = h j i) (qs : ∀ i j, q i j = q j i) (ss : ∀ c i j, s c i j = s c j i) :
    Theta (mix N 0 h) (fun c => kb N h (n c) (fun _ => 0) (s c)) = (∑ i, up q (fun i j => s 0 i j / 2) i i) / N := by
  have k0 := g000 hN.ne' H (n := n) (v := fun _ _ => 0) (s := s)
  have k1 := fun i j : Fin 3 => (Gam_sym hs ss (N := N) (n := n) (v := fun _ _ => 0) i.succ j.succ 0).trans (gs0s hN.ne' H hs qs (n := n) (v := fun _ _ => 0) (s := s) i j)
  rw [blk_mix] at k0; simp only [blk_mix, still_E] at k1
  unfold Theta clock dinv
  simp only [mix_lapse hN 0 H, mix_inv hN.ne' 0 H, Fin.sum_univ_succ (n := 3), inm00, inm0s, inms0, inmss, kb00, kb0s, kbs0, kbss, k0, k1, PiLp.zero_apply, add_zero]
  generalize up q (fun i j => s 0 i j / 2) = U
  simp only [Fin.sum_univ_three]
  simp
  have := hN.ne'
  field_simp
  ring
/-- gravity's part where there is no drift -/
lemma Lag_still (hN : 0 < N) (H : Inv h q) (hs : ∀ i j, h i j = h j i) (qs : ∀ i j, q i j = q j i) (ss : ∀ c i j, s c i j = s c j i) :
    Lag (mix N 0 h) (fun c => kb N h (n c) (fun _ => 0) (s c)) = √(Matrix.of h).det / N * (∑ i, ∑ j, up q (fun i j => s 0 i j / 2) i j * up q (fun i j => s 0 i j / 2) j i - (∑ i, up q (fun i j => s 0 i j / 2) i i) ^ 2)
      + √(Matrix.of h).det * (N * L3 q s - ∑ i : Fin 3, n i.succ * Fl q s i) := by
  have k := Lag_kb hN.ne' H hs qs (n := n) (v := fun _ _ => 0) (s := s) ss hN
  rw [blk_mix, still_E] at k
  rw [k]
  generalize √(Matrix.of h).det = r
  generalize ∑ i, ∑ j, up q (fun i j => s 0 i j / 2) i j * up q (fun i j => s 0 i j / 2) j i = EE
  generalize ∑ i, up q (fun i j => s 0 i j / 2) i i = θ
  simp
  have := hN.ne'
  field_simp
  ring
end point

/-! ### what the action reads -/
/-- the fields that the action reads at an event, and those of their slopes that it reads: clock's rate N; shape h and its slopes in time and space; the helper's spreading; Y = N y, nu, N kap, mu, each with its slopes in space; flux P and the vectors Q, Z, Xi -/
abbrev Jets := (ℝ × (Fin 3 → ℝ)) × (Shape × (Fin 4 → Shape)) × ℝ × ((ℝ × (Fin 3 → ℝ)) × (ℝ × (Fin 3 → ℝ)) × (ℝ × (Fin 3 → ℝ)) × (ℝ × (Fin 3 → ℝ))) × (Space × Space × Space × Space)
/-- gravity's and the even clock's part, times 16 pi G -/
noncomputable def Grav (Lam N : ℝ) (n : Fin 3 → ℝ) (h : Shape) (s : Fin 4 → Shape) (ς : ℝ) : ℝ :=
  √(Matrix.of h).det / N * (∑ i, ∑ j, up (qi h) (fun i j => s 0 i j / 2) i j * up (qi h) (fun i j => s 0 i j / 2) j i - (∑ i, up (qi h) (fun i j => s 0 i j / 2) i i) ^ 2)
    + (4 * (∑ i, up (qi h) (fun i j => s 0 i j / 2) i i) * ς - 6 * ς ^ 2 / √(Matrix.of h).det) / N
    + √(Matrix.of h).det * (N * L3 (qi h) s - ∑ i, n i * Fl (qi h) s i) - 2 * Lam * N * √(Matrix.of h).det
/-- the action at an event, all but matter -/
noncomputable def Act (w : Law) : Jets → ℝ := fun ((N, n), (h, s), ς, ((Y, y'), (nu, nu'), (kp, kp'), (mu, mu')), (P, Q, Z, Xi)) =>
  Grav w.Lam N n h s ς / (16 * Real.pi * w.c.G)
    + √(Matrix.of h).det * (∑ i, P i * y' i - N * Wr w.c (w.thr mu) √(sq h P) + Y * nu + kp * mu + ∑ i, Q i * kp' i + N * ∑ i, Z i * nu' i + N * ∑ i, Xi i * mu' i)
/-- a bit of matter: N, h, Y, N kap where it stands, u = dx/dt -/
noncomputable def Lump (M m f N : ℝ) (h : Shape) (Y kp : ℝ) (u : Space) : ℝ := M * √(N ^ 2 - sq h u) + m * (f * Y + kp)

variable {k : ℕ}
/-- what the action reads at e, from N, h, the helper l and the other fields -/
noncomputable def jets (N : Event → ℝ) (h : Event → Shape) (l : Event → Space) (F : World k) (e : Event) : Jets :=
  ((N e, fun i => D i.succ N e), (h e, sD h e), spread l e,
    ((N e * F.y e, fun i => N e * D i.succ F.y e + F.y e * D i.succ N e), (F.nu e, fun i => D i.succ F.nu e), (N e * F.kap e, fun i => N e * D i.succ F.kap e + F.kap e * D i.succ N e), (F.mu e, fun i => D i.succ F.mu e)),
    (F.P e, F.Q e, F.Z e, F.Xi e))

/-- the bits' speeds -/
noncomputable def dash (v : Event → Space) (e : Event) : Space := WithLp.toLp 2 fun i => D 0 (fun z => v z i) e

/-- THE WHOLE ACTION AT ONE EVENT, no drift -/
theorem dens_told (w : Law) (K : Fin k → Kind) {F : World k} {N : Event → ℝ} {h : Event → Shape} (l : Event → Space) {e : Event}
    (hg : ∀ᶠ z in 𝓝 e, F.g z = mix (N z) 0 (h z) ∧ 0 < N z ∧ 0 < (Matrix.of (h z)).det ∧ ∀ i j, h z i j = h z j i)
    (dN : DifferentiableAt ℝ N e) (dh : ∀ i j, DifferentiableAt ℝ (fun z => h z i j) e)
    (hs : ∀ j, F.g (spot (F.v j) e) = mix (N (spot (F.v j) e)) 0 (h (spot (F.v j) e)) ∧ 0 < N (spot (F.v j) e) ∧ 0 < (Matrix.of (h (spot (F.v j) e))).det) :
    LCC11.dens w K F l e = Act w (jets N h l F e)
      - ∑ j, Lump ((K j).M (place e)) ((K j).m (place e)) (K j).f (N (spot (F.v j) e)) (h (spot (F.v j) e)) (N (spot (F.v j) e) * F.y (spot (F.v j) e)) (N (spot (F.v j) e) * F.kap (spot (F.v j) e)) (dash (F.v j) e) := by
  obtain ⟨g0, hp, hd, hz⟩ := hg.self_of_nhds
  have H := qi_inv hd
  have qs := qi_symm hz
  have ss : ∀ c i j, sD h e c i j = sD h e c j i := fun c i j => D_near (hg.mono fun z k => k.2.2.2 i j) c
  have lap : ∀ᶠ z in 𝓝 e, lapse (F.g z) = N z := hg.mono fun z k => by rw [k.1]; exact mix_lapse k.2.1 _ (qi_inv k.2.2.1)
  have dl : ∀ c, D c (fun z => lapse (F.g z)) e = D c N e := fun c => D_near lap c
  have sl : slopes F.g e = fun c => kb (N e) (h e) (D c N e) (fun _ => 0) (sD h e c) := by
    have a : slopes F.g e = slopes (fun z => mix (N z) 0 (h z)) e := by
      funext c a b; exact D_near (hg.mono fun z k => by simp only [k.1]) c
    rw [a, slopes_mix (V := fun _ => 0) dN (fun i => by simp) dh]
    funext c
    have b : vD (fun _ => 0) e c = fun _ => 0 := funext fun i => (HasD.const 0).v
    rw [LCC11.sh_zero, b]; simp
  have bits : ∀ j, bit ((K j).M (place e)) ((K j).m (place e)) (K j).f (F.g (spot (F.v j) e)) (F.y (spot (F.v j) e)) (F.kap (spot (F.v j) e)) (pace (F.v j) e)
      = Lump ((K j).M (place e)) ((K j).m (place e)) (K j).f (N (spot (F.v j) e)) (h (spot (F.v j) e)) (N (spot (F.v j) e) * F.y (spot (F.v j) e)) (N (spot (F.v j) e) * F.kap (spot (F.v j) e)) (dash (F.v j) e) := fun j => by
    obtain ⟨a, b, c⟩ := hs j
    unfold bit Lump sq
    rw [a, mix_lapse b 0 (qi_inv c)]
    congr 1
    · congr 2
      simp only [pair, pace, dash, Fin.sum_univ_succ (n := 3), Fin.cons_zero, Fin.cons_succ, mix00, mix0s, mixs0, mixss, PiLp.zero_apply, mul_zero, Finset.sum_const_zero]
      simp only [Fin.sum_univ_three]; ring
    · ring
  have ln : len (F.g e) (F.P e) = √(sq (h e) (F.P e)) := by rw [g0]; rfl
  have rt : LCC11.root (F.g e) = √(Matrix.of (h e)).det := by rw [g0]; rfl
  have vl : vol (F.g e) = N e * √(Matrix.of (h e)).det := by rw [g0, mix_vol hp]
  have Th : Theta (F.g e) (slopes F.g e) = (∑ i, up (qi (h e)) (fun i j => sD h e 0 i j / 2) i i) / N e := by rw [sl, g0]; exact Theta_kb hp H hz qs ss
  have La := Lag_still hp H hz qs (n := fun c => D c N e) ss
  rw [← g0, ← sl] at La
  unfold LCC11.dens LCC9.dens LCC3.dens
  simp only [bits]
  simp only [LCC9.lift, LCC11.lift, along, dl, lap.self_of_nhds, ln, rt, vl, Th, La, Act, Grav, jets, Wr_eq]
  generalize ∑ i, ∑ j, up (qi (h e)) (fun i j => sD h e 0 i j / 2) i j * up (qi (h e)) (fun i j => sD h e 0 i j / 2) j i = EE
  generalize ∑ i, up (qi (h e)) (fun i j => sD h e 0 i j / 2) i i = θ
  generalize ∑ j : Fin k, Lump _ _ _ _ _ _ _ _ = B
  generalize Wr w.c _ _ = W
  generalize L3 _ _ = l3
  generalize Fl (qi (h e)) (sD h e) = fl
  have r0 := (Real.sqrt_pos.2 hd).ne'
  generalize √(Matrix.of (h e)).det = r at *
  have pg : 16 * Real.pi * w.c.G ≠ 0 := by have := w.c.hG; have := Real.pi_pos; positivity
  have pn := hp.ne'
  simp only [Fin.sum_univ_three]
  field_simp
  ring
end LCC13
