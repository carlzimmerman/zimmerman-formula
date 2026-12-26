import LCC14_Packet
/-! With no galaxy the waves are there: the second half of S6; and F1 to F4 are false. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC14
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near emb D_comm)
open LCC9 (dir stiff door spread grad lap)
open LCC10 (Shape mix hmul)
set_option linter.unusedSectionVars false
variable {k : ℕ} {e : Event} {F F' : Event → ℝ}

/-! ### ripples of one field, and how fast they change -/
lemma ebb0 : ebb (fun _ => (0 : ℝ)) = fun _ => 0 := funext fun e => by unfold ebb; exact deriv_const _ _
lemma vec0 : (WithLp.toLp 2 fun _ : Fin 3 => (0 : ℝ) : Space) = 0 := by ext i; rfl
lemma rate_Ps (s : Event → Shape) : rate (Ps (k := k) s) = Ps fun e i l => D 0 (fun z => s z i l) e := by
  unfold rate Ps; simp only [ebb0, PiLp.zero_apply, D00, vec0]
lemma rate_Pb (b : Event → Space) : rate (Pb (k := k) b) = Pb fun e => WithLp.toLp 2 fun i => D 0 (fun z => b z i) e := by
  unfold rate Pb; simp only [ebb0, PiLp.zero_apply, Pi.zero_apply, D00, vec0]; rfl
lemma rate_Pp (p : Event → Space) : rate (Pp (k := k) p) = Pp fun e => WithLp.toLp 2 fun i => D 0 (fun z => p z i) e := by
  unfold rate Pp; simp only [ebb0, PiLp.zero_apply, Pi.zero_apply, D00, vec0]; rfl
lemma id0 : Id' fun _ => (0 : ℝ) := ⟨_, _, .num 0, .num 0, by funext e; ring⟩
lemma grad0 : grad (fun _ => (0 : ℝ)) e = 0 := by ext i; exact D00 _
lemma far_Ps {s : Event → Shape} (h : ∀ i l, Id' fun e => s e i l) (J : Set ℝ) : Far J (Ps (k := k) s) where
  a := id0.fades J
  d := id0.fades J
  s i l := (h i l).fades J
  s' i l := ((h i l).D 0).drops J
  b _ := id0.fades J
  u := id0.fades J
  p _ := id0.drops J
lemma far_Pp {p : Event → Space} (h : ∀ i, Id' fun e => p e i) (J : Set ℝ) : Far J (Pp (k := k) p) where
  a := id0.fades J
  d := id0.fades J
  s _ _ := id0.fades J
  s' _ _ := by rw [show (D 0 fun e => (Pp (k := k) p).s e _ _) = fun _ => 0 from funext fun e => D00 0]; exact id0.drops J
  b _ := id0.fades J
  u := id0.fades J
  p i := (h i).drops J
lemma spread00 (e : Event) : spread (fun _ => (0 : Space)) e = 0 := Finset.sum_eq_zero fun i _ => D00 _
lemma sm_shape {s : Event → Shape} (h : ∀ i l, ContDiff ℝ ∞ fun e => s e i l) : ContDiff ℝ ∞ s := contDiff_pi.2 fun i => contDiff_pi.2 fun l => h i l
lemma sm_vec {p : Event → Space} (h : ∀ i, ContDiff ℝ ∞ fun e => p e i) : ContDiff ℝ ∞ p := (contDiff_piLp 2).2 h
lemma home0 {c : Par} (hD : c.D0 < 1) (K : Fin 0 → Kind) (mu : ℝ) : Home c K (empty mu) ∅ := home_empty hD (fun j => j.elim0) (fun j => j.elim0) (R := 0) fun j => j.elim0

/-! ### a shape made of third slopes: symmetric, no trace, no slopes that add up -/
noncomputable def U : Fin 3 → (Event → ℝ) → Event → ℝ := ![fun F => D 2 F, fun F e => -1 * D 1 F e, fun _ _ => 0]
noncomputable def W : Fin 3 → (Event → ℝ) → Event → ℝ := ![fun F => D 1 (D 3 F), fun F => D 2 (D 3 F), fun F e => -1 * D 1 (D 1 F) e + -1 * D 2 (D 2 F) e]
noncomputable def sh (F : Event → ℝ) (e : Event) : Shape := fun i l => U i (W l F) e + U l (W i F) e
lemma swp (h : ContDiff ℝ ∞ F) (c d : Fin 4) : D c (D d F) = D d (D c F) := funext fun e => (D_comm h.contDiffAt d c).symm
lemma ofC (h : ContDiff ℝ ∞ F) (c : Fin 4) (e : Event) : HasD c F (D c F e) e := .of h.contDiffAt
lemma D_add (h : ContDiff ℝ ∞ F) (h' : ContDiff ℝ ∞ F') (c : Fin 4) : D c (fun e => F e + F' e) = fun e => D c F e + D c F' e := ofD fun e => (ofC h c e).add (ofC h' c e)
lemma D_mul (q : ℝ) (h : ContDiff ℝ ∞ F) (c : Fin 4) : D c (fun e => q * F e) = fun e => q * D c F e := ofD fun e => (ofC h c e).cmul q
lemma D_0 (c : Fin 4) : D c (fun _ => (0 : ℝ)) = fun _ => 0 := funext fun e => D00 c
lemma U_id (h : Id' F) (i : Fin 3) : Id' (U i F) := by fin_cases i; exacts [h.D 2, (h.D 1).mul (.num _), id0]
lemma W_id (h : Id' F) (i : Fin 3) : Id' (W i F) := by fin_cases i; exacts [(h.D 3).D 1, (h.D 3).D 2, (((h.D 1).D 1).mul (.num _)).add (((h.D 2).D 2).mul (.num _))]
lemma U_D (h : ContDiff ℝ ∞ F) (i : Fin 3) (c : Fin 4) : D c (U i F) = U i (D c F) := by
  fin_cases i
  · exact swp h c 2
  · change D c (fun e => -1 * D 1 F e) = fun e => -1 * D 1 (D c F) e; rw [D_mul _ (D_cd h 1), swp h c 1]
  · exact D_0 c
lemma W_D (h : ContDiff ℝ ∞ F) (i : Fin 3) (c : Fin 4) : D c (W i F) = W i (D c F) := by
  have a := fun d d' => (swp (D_cd h d) c d').trans (congrArg (D d') (swp h c d))
  fin_cases i
  · exact a 3 1
  · exact a 3 2
  · change D c (fun e => -1 * D 1 (D 1 F) e + -1 * D 2 (D 2 F) e) = fun e => -1 * D 1 (D 1 (D c F)) e + -1 * D 2 (D 2 (D c F)) e
    rw [D_add (contDiff_const.mul (D_cd (D_cd h 1) 1)) (contDiff_const.mul (D_cd (D_cd h 2) 2)), D_mul _ (D_cd (D_cd h 1) 1), D_mul _ (D_cd (D_cd h 2) 2), a, a]
lemma U_add (h : ContDiff ℝ ∞ F) (h' : ContDiff ℝ ∞ F') (i : Fin 3) : U i (fun e => F e + F' e) = fun e => U i F e + U i F' e := by
  fin_cases i
  · exact D_add h h' 2
  · change (fun e => -1 * D 1 (fun e => F e + F' e) e) = fun e => -1 * D 1 F e + -1 * D 1 F' e; rw [D_add h h']; funext e; ring
  · change (fun _ => (0 : ℝ)) = fun _ => 0 + 0; funext e; ring
lemma W_add (h : ContDiff ℝ ∞ F) (h' : ContDiff ℝ ∞ F') (i : Fin 3) : W i (fun e => F e + F' e) = fun e => W i F e + W i F' e := by
  have a := fun d d' => (congrArg (D d') (D_add h h' d)).trans (D_add (D_cd h d) (D_cd h' d) d')
  fin_cases i
  · exact a 3 1
  · exact a 3 2
  · change (fun e => -1 * D 1 (D 1 (fun e => F e + F' e)) e + -1 * D 2 (D 2 (fun e => F e + F' e)) e) = fun e => (-1 * D 1 (D 1 F) e + -1 * D 2 (D 2 F) e) + (-1 * D 1 (D 1 F') e + -1 * D 2 (D 2 F') e)
    rw [a, a]; funext e; ring
lemma sh_id (h : Id' F) (i l : Fin 3) : Id' fun e => sh F e i l := (U_id (W_id h l) i).add (U_id (W_id h i) l)
lemma sh_D (h : Id' F) (i l : Fin 3) (c : Fin 4) : (D c fun e => sh F e i l) = fun e => sh (D c F) e i l := by
  unfold sh; rw [D_add (U_id (W_id h l) i).cd (U_id (W_id h i) l).cd, U_D (W_id h l).cd, U_D (W_id h i).cd, W_D h.cd, W_D h.cd]
lemma sh_add (h : Id' F) (h' : Id' F') (e : Event) (i l : Fin 3) : sh (fun e => F e + F' e) e i l = sh F e i l + sh F' e i l := by
  unfold sh; rw [W_add h.cd h'.cd, W_add h.cd h'.cd, U_add (W_id h l).cd (W_id h' l).cd, U_add (W_id h i).cd (W_id h' i).cd]; ring
lemma sh_sym (F : Event → ℝ) (e : Event) (i l : Fin 3) : sh F e i l = sh F e l i := by unfold sh; ring
lemma sh_even (h : Id' F) (e : Event) : ∑ i, sh F e i i = 0 := by
  have a : D 2 (D 1 (D 3 F)) = D 1 (D 2 (D 3 F)) := swp (D_cd h.cd 3) 2 1
  rw [Fin.sum_univ_three]
  change (D 2 (D 1 (D 3 F)) e + D 2 (D 1 (D 3 F)) e) + (-1 * D 1 (D 2 (D 3 F)) e + -1 * D 1 (D 2 (D 3 F)) e) + (0 + 0) = 0
  rw [a]; ring
lemma sh_across (h : Id' F) (e : Event) (l : Fin 3) : ∑ i : Fin 3, D i.succ (fun z => sh F z i l) e = 0 := by
  have a : ∑ i : Fin 3, D i.succ (U i (W l F)) e = 0 := by
    have c := (W_id h l).cd
    rw [Fin.sum_univ_three]; change D 1 (D 2 (W l F)) e + D 2 (fun e => -1 * D 1 (W l F) e) e + D 3 (fun _ => (0 : ℝ)) e = 0
    rw [D_mul _ (D_cd c 1), D00, swp c 1 2]; ring
  have b : ∑ i : Fin 3, D i.succ (W i F) e = 0 := by
    have c := h.cd
    rw [Fin.sum_univ_three]; change D 1 (D 1 (D 3 F)) e + D 2 (D 2 (D 3 F)) e + D 3 (fun e => -1 * D 1 (D 1 F) e + -1 * D 2 (D 2 F) e) e = 0
    rw [D_add (contDiff_const.mul (D_cd (D_cd c 1) 1)) (contDiff_const.mul (D_cd (D_cd c 2) 2)), D_mul _ (D_cd (D_cd c 1) 1), D_mul _ (D_cd (D_cd c 2) 2), swp (D_cd c 1) 3 1, swp c 3 1, swp (D_cd c 2) 3 2, swp c 3 2]; ring
  have b' : ∀ e, ∑ i : Fin 3, D i.succ (W i F) e = 0 := fun e => by
    have c := h.cd
    rw [Fin.sum_univ_three]; change D 1 (D 1 (D 3 F)) e + D 2 (D 2 (D 3 F)) e + D 3 (fun e => -1 * D 1 (D 1 F) e + -1 * D 2 (D 2 F) e) e = 0
    rw [D_add (contDiff_const.mul (D_cd (D_cd c 1) 1)) (contDiff_const.mul (D_cd (D_cd c 2) 2)), D_mul _ (D_cd (D_cd c 1) 1), D_mul _ (D_cd (D_cd c 2) 2), swp (D_cd c 1) 3 1, swp c 3 1, swp (D_cd c 2) 3 2, swp c 3 2]; ring
  have d : ∑ i : Fin 3, D i.succ (U l (W i F)) e = 0 := by
    have q : ∀ i : Fin 3, D i.succ (U l (W i F)) = U l (D i.succ (W i F)) := fun i => U_D (W_id h i).cd l _
    have s := fun i : Fin 3 => D_cd (W_id h i).cd i.succ
    simp only [q, Fin.sum_univ_three]
    have t := congrFun (U_add ((s 0).add (s 1)) (s 2) l) e; have t' := congrFun (U_add (s 0) (s 1) l) e
    have z : (fun e => (D (0 : Fin 3).succ (W 0 F) e + D (1 : Fin 3).succ (W 1 F) e) + D (2 : Fin 3).succ (W 2 F) e) = fun _ => 0 := funext fun e => by have := b' e; rwa [Fin.sum_univ_three] at this
    rw [z] at t
    have o : U l (fun _ => (0 : ℝ)) e = 0 := by fin_cases l; exacts [D00 2, by change -1 * D 1 (fun _ => (0 : ℝ)) e = 0; rw [D00, mul_zero], rfl]
    rw [o] at t; linarith
  have q : ∀ i : Fin 3, D i.succ (fun z => sh F z i l) e = D i.succ (U i (W l F)) e + D i.succ (U l (W i F)) e := fun i => ((ofC (U_id (W_id h l) i).cd _ e).add (ofC (U_id (W_id h i) l).cd _ e)).v
  rw [Finset.sum_congr rfl fun i _ => q i, Finset.sum_add_distrib, a, d, add_zero]
lemma sh_wave (i l : Fin 3) : D 0 (D 0 fun z => sh g1 z i l) = lap fun z => sh g1 z i l := by
  have o := Id'.one
  have a : ∀ c, D c (D c fun z => sh g1 z i l) = fun e => sh (D c (D c g1)) e i l := fun c => by rw [sh_D o, sh_D (o.D c)]
  funext e
  have b : lap (fun z => sh g1 z i l) e = sh (lap g1) e i l := by
    unfold LCC9.lap; simp only [a, Fin.sum_univ_three]
    rw [sh_add ((((o.D _).D _)).add ((o.D _).D _)) ((o.D _).D _), sh_add ((o.D _).D _) ((o.D _).D _)]
  rw [b, a, g1_wave]

/-! ### the ripple -/
noncomputable def wave : Rip 0 := Ps (sh g1)
section
variable {w : Law} {K : Fin 0 → Kind} {mu : ℝ}
lemma twist_Ps (s : Event → Shape) (e : Event) (i l : Fin 3) : twist (Ps (k := k) s) e i l = D 0 (fun z => s z i l) e := by
  have : spread (Ps (k := k) s).b e = 0 := spread00 e
  unfold twist; rw [this, one0]; change _ - D i.succ (fun _ => (0 : ℝ)) e - D l.succ (fun _ => (0 : ℝ)) e + _ = _; rw [D00, D00, mul_zero, add_zero, sub_zero, sub_zero]; rfl
theorem wave_around (hL : w.Lam = 0) (hD : (w.par mu).D0 < 1) : Around w K (empty mu) ∅ univ wave := by
  have o := Id'.one
  have cs := fun i l => (sh_id o i l).cd
  have fa : Fair ∅ univ wave := fPs isOpen_univ (Soft.sm isOpen_univ (sm_shape cs)) (sh_sym g1) (sh_even o)
  have r : rate wave = Ps (sh (D 0 g1)) := by
    unfold wave; rw [rate_Ps]; congr 1; funext e i l; rw [sh_D o]
  refine { allowed := ?_, fair := fa, fair' := ?_, far := far_Ps (sh_id o) univ, far' := ?_, helper := fun t _ => ?_, across := fun e _ l => sh_across o e l }
  · refine flat_allowed hL (home0 hD K mu) (fun j => j.elim0) (fun j => j.elim0) fa (fun _ => rfl) (fun _ => rfl) (fun _ => rfl) (fun _ => rfl) (sh_across o) spread00 (fun e i l => ?_) (fun e l => ?_) (fun j => j.elim0) (fun e => Finset.sum_eq_zero fun i _ => D00 _) fun e => ?_
    · have : (fun z => twist wave z i l) = D 0 fun z => sh g1 z i l := funext fun z => twist_Ps _ z i l
      rw [this, sh_wave]; rfl
    · have : ∀ i : Fin 3, D i.succ (fun z => twist wave z i l) e = D 0 (D i.succ fun z => sh g1 z i l) e := fun i => by
        rw [show (fun z => twist wave z i l) = D 0 fun z => sh g1 z i l from funext fun z => twist_Ps _ z i l, swp (cs i l)]
      rw [Finset.sum_congr rfl fun i _ => this i, ← (HasD.sum Finset.univ fun i : Fin 3 => ofC (D_cd (cs i l) i.succ) 0 e).v, funext fun e => sh_across o e l, D00]; simp
    · simp only [Finset.univ_eq_empty (α := Fin 0), Finset.sum_empty]; exact Finset.sum_eq_zero fun i _ => D00 _
  · rw [r]; exact fPs isOpen_univ (Soft.sm isOpen_univ (sm_shape fun i l => (sh_id (o.D 0) i l).cd)) (sh_sym _) (sh_even (o.D 0))
  · rw [r]; exact far_Ps (sh_id (o.D 0)) univ
  · have : (fun x : Space => spread wave.l (Fin.cons t fun i => x i)) = fun _ => 0 := funext fun x => spread00 _
    rw [this]; exact tendsto_const_nhds
end

/-! ### it is not nothing: its value on the slice t = 0 -/
noncomputable def ro (e : Event) : ℝ := (1 + (e 1 ^ 2 + e 2 ^ 2 + e 3 ^ 2))⁻¹
lemma ro_x (i : Fin 3) (e : Event) : HasD i.succ ro (-2 * e i.succ * ro e ^ 2) e := by
  have p : 0 < 1 + (e 1 ^ 2 + e 2 ^ 2 + e 3 ^ 2) := by positivity
  have := hinv ((HasD.const (c := i.succ) (e := e) 1).add (((hp (co i.succ 1 e)).add (hp (co i.succ 2 e))).add (hp (co i.succ 3 e)))) p.ne'
  refine ⟨this.d, this.v.trans ?_⟩; unfold ro; fin_cases i <;> · simp [Fin.ext_iff]; field_simp
lemma ro_cd : ContDiff ℝ ∞ ro := by unfold ro; exact (by fun_prop : ContDiff ℝ ∞ fun e : Event => 1 + (e 1 ^ 2 + e 2 ^ 2 + e 3 ^ 2)).inv fun e => by positivity
lemma on_slice (h : ContDiff ℝ ∞ F) {v : Event → ℝ} {i : Fin 3} (q : ∀ e, e 0 = 0 → F e = F' e) (h' : ∀ e, HasD i.succ F' (v e) e) : ∀ e, e 0 = 0 → D i.succ F e = v e := fun e he => by
  have p : pt 0 (place e) = e := by have := pt_place e; rwa [he] at this
  have a := D_slice' (t := 0) (place e) (by rw [p]; exact h.differentiable (by simp) e) i (F := F)
  have b := D_slice' (t := 0) (place e) (by rw [p]; exact (h' e).d) i (F := F')
  rw [p] at a b; rw [← a, ← (h' e).v, ← b]; congr 2; exact funext fun x => q _ rfl
lemma g1_on : ∀ e : Event, e 0 = 0 → g1 e = ro e := fun e he => by
  have q := (qq_pos e).ne'
  have w : ww e = 1 + (e 1 ^ 2 + e 2 ^ 2 + e 3 ^ 2) := by unfold ww; rw [he]; ring
  have p : 0 < 1 + (e 1 ^ 2 + e 2 ^ 2 + e 3 ^ 2) := by positivity
  have : qq e = ww e ^ 2 := by unfold qq; rw [he]; ring
  unfold g1 ro; rw [this, w]; field_simp
lemma d2_on : ∀ e : Event, e 0 = 0 → D 2 g1 e = -2 * e 2 * ro e ^ 2 := on_slice (i := 1) g1_cd g1_on (ro_x 1)
lemma ro_p (n : ℕ) (i : Fin 3) (e : Event) : HasD i.succ (fun e => ro e ^ (n + 1)) (-2 * (n + 1) * e i.succ * ro e ^ (n + 2)) e := by
  induction n with
  | zero => have := ro_x i e; simpa using this
  | succ n h =>
    have := hmul h (ro_x i e)
    have q : (fun e => ro e ^ (n + 1 + 1)) = fun e => ro e ^ (n + 1) * ro e := funext fun e => pow_succ _ _
    rw [q]; refine ⟨this.d, this.v.trans ?_⟩; push_cast; ring
lemma s00_on : ∀ e : Event, e 0 = 0 → sh g1 e 0 0 = -96 * (e 1 * e 2 * e 3) * ro e ^ 4 := by
  have a1 : ∀ e : Event, e 0 = 0 → D 3 g1 e = -2 * e 3 * ro e ^ 2 := on_slice (i := 2) g1_cd g1_on (ro_x 2)
  have a2 : ∀ e : Event, e 0 = 0 → D 1 (D 3 g1) e = 8 * (e 1 * e 3) * ro e ^ 3 := on_slice (i := 0) (F' := fun e => -2 * e 3 * ro e ^ 2) (D_cd g1_cd 3) a1 fun e => by
    have := hmul ((co (0 : Fin 3).succ 3 e).cmul (-2)) (ro_p 1 0 e)
    refine ⟨this.d, this.v.trans ?_⟩; simp [Fin.ext_iff]; ring
  have a3 : ∀ e : Event, e 0 = 0 → D 2 (D 1 (D 3 g1)) e = -48 * (e 1 * e 2 * e 3) * ro e ^ 4 := on_slice (i := 1) (F' := fun e => 8 * (e 1 * e 3) * ro e ^ 3) (D_cd (D_cd g1_cd 3) 1) a2 fun e => by
    have := hmul ((hmul (co (1 : Fin 3).succ 1 e) (co (1 : Fin 3).succ 3 e)).cmul 8) (ro_p 2 1 e)
    refine ⟨this.d, this.v.trans ?_⟩; simp [Fin.ext_iff]; ring
  intro e he
  change D 2 (D 1 (D 3 g1)) e + D 2 (D 1 (D 3 g1)) e = _; rw [a3 e he]; ring
/-- a place: one step along each way, at the time 0 -/
def e1 : Event := fun c => if c = 0 then 0 else 1
lemma e1_ro : ro e1 = 1 / 4 := by unfold ro e1; norm_num [Fin.ext_iff]
lemma e1_v : e1 0 = 0 ∧ e1 1 = 1 ∧ e1 2 = 1 ∧ e1 3 = 1 := by unfold e1; norm_num [Fin.ext_iff]
lemma s00_e1 : sh g1 e1 0 0 ≠ 0 := by
  obtain ⟨a, b, c, d⟩ := e1_v
  rw [s00_on e1 a, e1_ro, b, c, d]; norm_num
lemma lap_e1 : lap (fun z => sh g1 z 0 0) e1 ≠ 0 := by
  have cs := (sh_id Id'.one 0 0).cd
  have a1 : ∀ e : Event, e 0 = 0 → D 1 (fun z => sh g1 z 0 0) e = -96 * (e 2 * e 3) * ro e ^ 4 + 768 * (e 1 ^ 2 * (e 2 * e 3)) * ro e ^ 5 := on_slice (i := 0) (F' := fun e => -96 * (e 1 * e 2 * e 3) * ro e ^ 4) cs s00_on fun e => by
    have := hmul ((hmul (hmul (co (0 : Fin 3).succ 1 e) (co (0 : Fin 3).succ 2 e)) (co (0 : Fin 3).succ 3 e)).cmul (-96)) (ro_p 3 0 e)
    refine ⟨this.d, this.v.trans ?_⟩; simp [Fin.ext_iff]; ring
  have a2 : ∀ e : Event, e 0 = 0 → D 2 (fun z => sh g1 z 0 0) e = -96 * (e 1 * e 3) * ro e ^ 4 + 768 * (e 2 ^ 2 * (e 1 * e 3)) * ro e ^ 5 := on_slice (i := 1) (F' := fun e => -96 * (e 1 * e 2 * e 3) * ro e ^ 4) cs s00_on fun e => by
    have := hmul ((hmul (hmul (co (1 : Fin 3).succ 1 e) (co (1 : Fin 3).succ 2 e)) (co (1 : Fin 3).succ 3 e)).cmul (-96)) (ro_p 3 1 e)
    refine ⟨this.d, this.v.trans ?_⟩; simp [Fin.ext_iff]; ring
  have a3 : ∀ e : Event, e 0 = 0 → D 3 (fun z => sh g1 z 0 0) e = -96 * (e 1 * e 2) * ro e ^ 4 + 768 * (e 3 ^ 2 * (e 1 * e 2)) * ro e ^ 5 := on_slice (i := 2) (F' := fun e => -96 * (e 1 * e 2 * e 3) * ro e ^ 4) cs s00_on fun e => by
    have := hmul ((hmul (hmul (co (2 : Fin 3).succ 1 e) (co (2 : Fin 3).succ 2 e)) (co (2 : Fin 3).succ 3 e)).cmul (-96)) (ro_p 3 2 e)
    refine ⟨this.d, this.v.trans ?_⟩; simp [Fin.ext_iff]; ring
  obtain ⟨z, b, c, d⟩ := e1_v
  have b1 := on_slice (i := 0) (F' := fun e => -96 * (e 2 * e 3) * ro e ^ 4 + 768 * (e 1 ^ 2 * (e 2 * e 3)) * ro e ^ 5) (D_cd cs 1) a1 (fun e => (hmul ((hmul (co (0 : Fin 3).succ 2 e) (co (0 : Fin 3).succ 3 e)).cmul (-96)) (ro_p 3 0 e)).add (hmul ((hmul (hp (co (0 : Fin 3).succ 1 e)) (hmul (co (0 : Fin 3).succ 2 e) (co (0 : Fin 3).succ 3 e))).cmul 768) (ro_p 4 0 e))) e1 z
  have b2 := on_slice (i := 1) (F' := fun e => -96 * (e 1 * e 3) * ro e ^ 4 + 768 * (e 2 ^ 2 * (e 1 * e 3)) * ro e ^ 5) (D_cd cs 2) a2 (fun e => (hmul ((hmul (co (1 : Fin 3).succ 1 e) (co (1 : Fin 3).succ 3 e)).cmul (-96)) (ro_p 3 1 e)).add (hmul ((hmul (hp (co (1 : Fin 3).succ 2 e)) (hmul (co (1 : Fin 3).succ 1 e) (co (1 : Fin 3).succ 3 e))).cmul 768) (ro_p 4 1 e))) e1 z
  have b3 := on_slice (i := 2) (F' := fun e => -96 * (e 1 * e 2) * ro e ^ 4 + 768 * (e 3 ^ 2 * (e 1 * e 2)) * ro e ^ 5) (D_cd cs 3) a3 (fun e => (hmul ((hmul (co (2 : Fin 3).succ 1 e) (co (2 : Fin 3).succ 2 e)).cmul (-96)) (ro_p 3 2 e)).add (hmul ((hmul (hp (co (2 : Fin 3).succ 3 e)) (hmul (co (2 : Fin 3).succ 1 e) (co (2 : Fin 3).succ 2 e))).cmul 768) (ro_p 4 2 e))) e1 z
  unfold LCC9.lap; rw [Fin.sum_univ_three]
  have h1 : (0 : Fin 3).succ = (1 : Fin 4) := rfl; have h2 : (1 : Fin 3).succ = (2 : Fin 4) := rfl; have h3 : (2 : Fin 3).succ = (3 : Fin 4) := rfl
  rw [h1] at b1; rw [h2] at b2; rw [h3] at b3; rw [h1, h2, h3, b1, b2, b3, e1_ro, b, c, d]; norm_num [Fin.ext_iff]

/-- S6 -/
theorem s6 : S6 := fun w K mu hL hD => ⟨fun J G oJ oc A e he => s6a w K mu hL hD J G oJ oc A e he, wave, wave_around hL hD, e1, 0, 0, s00_e1⟩
end LCC14
