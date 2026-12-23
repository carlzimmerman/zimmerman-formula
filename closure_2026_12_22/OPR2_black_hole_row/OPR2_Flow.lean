import OPR2_Statement

/-!
# OPR2_Flow: the geometry of a flat space falling with a curl-free flow N_i(x), in Lean from first principles

Inverse metric G^00 = -1, G^0i = N_i, G^ij = delta_ij - N_i N_j. With B_ij = d_j N_i symmetric and C_ijk = d_k B_ij:
det = -1, the lowered metric, the Christoffel symbols and the Ricci tensor in closed form (`ricG_flow`).
Information only; adopts nothing; moves no gate word.
-/

noncomputable section
namespace OPR2
open BHS1.A5 BHS1.A6 HIL1
open scoped ContDiff

/-- 1 at index 0, else 0. -/
def e0 (i : Fin 4) : ℝ := if i = 0 then 1 else 0

/-- the inverse metric of a flow. -/
def nG (N : Fin 4 → X → ℝ) : Field := fun a b x =>
  if a = 0 then (if b = 0 then -1 else N b x)
  else (if b = 0 then N a x else (if a = b then 1 else 0) - N a x * N b x)

lemma cG_eq (s M Lam : ℝ) : cG s M Lam = nG (flow s M Lam) := rfl

/-- the lowered metric. -/
def nL (n : Fin 4 → ℝ) (a b : Fin 4) : ℝ :=
  if a = 0 then (if b = 0 then -1 + (n 1 ^ 2 + n 2 ^ 2 + n 3 ^ 2) else n b)
  else (if b = 0 then n a else (if a = b then 1 else 0))

variable {N : Fin 4 → X → ℝ}

lemma det_nG (x : X) : det4 (mat (nG N) x) = -1 := by
  simp [det4, mat, nG]; ring

lemma low_nG (x : X) (a b : Fin 4) : low (nG N) a b x = nL (fun i => N i x) a b := by
  unfold low gl
  rw [det_nG]
  fin_cases a <;> fin_cases b <;> simp [cof, mat, nG, nL, Matrix.cons_val] <;> ring

/-- N . B -/
def cNB (n : Fin 4 → ℝ) (b : Fin 4 → Fin 4 → ℝ) (i : Fin 4) : ℝ := ∑ k, n k * b k i
/-- N . B . N -/
def cNBN (n : Fin 4 → ℝ) (b : Fin 4 → Fin 4 → ℝ) : ℝ := ∑ i, n i * cNB n b i

/-- the Christoffel symbols in closed form. -/
def cGam (n : Fin 4 → ℝ) (b : Fin 4 → Fin 4 → ℝ) (p i j : Fin 4) : ℝ :=
  (n p - e0 p) * (b i j + cNB n b i * e0 j + e0 i * cNB n b j + cNBN n b * (e0 i * e0 j)) -
    cNB n b p * (e0 i * e0 j)

/-- d_q (N . B)_i -/
def dNB (n : Fin 4 → ℝ) (b : Fin 4 → Fin 4 → ℝ) (c : Fin 4 → Fin 4 → Fin 4 → ℝ) (i q : Fin 4) : ℝ :=
  ∑ k, (b k q * b k i + n k * c k i q)
/-- d_q (N . B . N) -/
def dNBN (n : Fin 4 → ℝ) (b : Fin 4 → Fin 4 → ℝ) (c : Fin 4 → Fin 4 → Fin 4 → ℝ) (q : Fin 4) : ℝ :=
  ∑ i, (b i q * cNB n b i + n i * dNB n b c i q)

/-- d_q of the closed form. -/
def dcGam (n : Fin 4 → ℝ) (b : Fin 4 → Fin 4 → ℝ) (c : Fin 4 → Fin 4 → Fin 4 → ℝ) (q p i j : Fin 4) : ℝ :=
  b p q * (b i j + cNB n b i * e0 j + e0 i * cNB n b j + cNBN n b * (e0 i * e0 j)) +
    (n p - e0 p) * (c i j q + dNB n b c i q * e0 j + e0 i * dNB n b c j q + dNBN n b c q * (e0 i * e0 j)) -
    dNB n b c p q * (e0 i * e0 j)

/-- th B + N . C -/
def cS (n : Fin 4 → ℝ) (b : Fin 4 → Fin 4 → ℝ) (c : Fin 4 → Fin 4 → Fin 4 → ℝ) (i j : Fin 4) : ℝ :=
  (∑ k, b k k) * b i j + ∑ k, n k * c i j k
/-- B : B + N . tr C -/
def cBB (n : Fin 4 → ℝ) (b : Fin 4 → Fin 4 → ℝ) (c : Fin 4 → Fin 4 → Fin 4 → ℝ) : ℝ :=
  (∑ i, ∑ j, b i j ^ 2) + ∑ i, ∑ k, n k * c i i k

/-- first derivatives of the lowered metric. -/
def dL (n : Fin 4 → ℝ) (b : Fin 4 → Fin 4 → ℝ) (q i j : Fin 4) : ℝ :=
  if i = 0 then (if j = 0 then 2 * (n 1 * b 1 q + n 2 * b 2 q + n 3 * b 3 q) else b j q)
  else (if j = 0 then b i q else 0)

/-- the metric's Christoffel combination is the closed form (algebra). -/
lemma gam_alg (n : Fin 4 → ℝ) (b : Fin 4 → Fin 4 → ℝ) (hn : n 0 = 0) (h0 : ∀ i, b 0 i = 0)
    (hs : ∀ i j, b i j = b j i) (p i j : Fin 4) :
    ∑ d, (if p = 0 then (if d = 0 then -1 else n d)
        else (if d = 0 then n p else (if p = d then 1 else 0) - n p * n d)) *
          (dL n b i d j + dL n b j d i - dL n b d i j) / 2 = cGam n b p i j := by
  have h0' : ∀ i, b i 0 = 0 := fun i => by rw [hs, h0]
  have h21 := hs 2 1
  have h31 := hs 3 1
  have h32 := hs 3 2
  fin_cases p <;> fin_cases i <;> fin_cases j <;>
    simp [Fin.sum_univ_four, dL, cGam, cNB, cNBN, e0, hn, h0, h0', h21, h31, h32] <;> ring

/-- the trace of the closed form vanishes (algebra). -/
lemma tr_alg (n : Fin 4 → ℝ) (b : Fin 4 → Fin 4 → ℝ) (hn : n 0 = 0) (h0 : ∀ i, b 0 i = 0)
    (hs : ∀ i j, b i j = b j i) (i : Fin 4) : ∑ a, cGam n b a i a = 0 := by
  have h0' : ∀ i, b i 0 = 0 := fun i => by rw [hs, h0]
  have h21 := hs 2 1
  have h31 := hs 3 1
  have h32 := hs 3 2
  fin_cases i <;> simp [Fin.sum_univ_four, cGam, cNB, cNBN, e0, hn, h0, h0', h21, h31, h32] <;> ring

/-- the Ricci tensor (algebra). -/
lemma ric_alg (n : Fin 4 → ℝ) (b : Fin 4 → Fin 4 → ℝ) (c : Fin 4 → Fin 4 → Fin 4 → ℝ) (hn : n 0 = 0)
    (h0 : ∀ i, b 0 i = 0) (hs : ∀ i j, b i j = b j i) (c0 : ∀ i j, c 0 i j = 0) (cs : ∀ i j k, c i j k = c j i k)
    (ct : ∀ i j k, c i j k = c i k j) (i j : Fin 4) :
    (∑ a, dcGam n b c a a i j) - ∑ a, ∑ e, cGam n b a j e * cGam n b e i a =
      cS n b c i j + e0 i * (∑ k, n k * cS n b c k j) + e0 j * (∑ k, n k * cS n b c i k) +
        e0 i * e0 j * ((∑ k, ∑ l, n k * n l * cS n b c k l) - cBB n b c) := by
  have h0' : ∀ i, b i 0 = 0 := fun i => by rw [hs, h0]
  have c0' : ∀ i j, c i 0 j = 0 := fun i j => by rw [cs, c0]
  have c0'' : ∀ i j, c i j 0 = 0 := fun i j => by rw [ct, c0']
  have h21 := hs 2 1
  have h31 := hs 3 1
  have h32 := hs 3 2
  have t121 : c 1 2 1 = c 1 1 2 := ct _ _ _
  have t211 : c 2 1 1 = c 1 1 2 := by rw [cs, ct]
  have t131 : c 1 3 1 = c 1 1 3 := ct _ _ _
  have t311 : c 3 1 1 = c 1 1 3 := by rw [cs, ct]
  have t212 : c 2 1 2 = c 1 2 2 := cs _ _ _
  have t221 : c 2 2 1 = c 1 2 2 := by rw [ct, cs]
  have t232 : c 2 3 2 = c 2 2 3 := ct _ _ _
  have t322 : c 3 2 2 = c 2 2 3 := by rw [cs, ct]
  have t313 : c 3 1 3 = c 1 3 3 := cs _ _ _
  have t331 : c 3 3 1 = c 1 3 3 := by rw [ct, cs]
  have t323 : c 3 2 3 = c 2 3 3 := cs _ _ _
  have t332 : c 3 3 2 = c 2 3 3 := by rw [ct, cs]
  have t132 : c 1 3 2 = c 1 2 3 := ct _ _ _
  have t213 : c 2 1 3 = c 1 2 3 := cs _ _ _
  have t231 : c 2 3 1 = c 1 2 3 := by rw [ct, cs]
  have t312 : c 3 1 2 = c 1 2 3 := by rw [cs, ct]
  have t321 : c 3 2 1 = c 1 2 3 := by rw [cs, ct, cs]
  fin_cases i <;> fin_cases j <;>
    simp [Fin.sum_univ_four, dcGam, cGam, dNB, dNBN, cS, cBB, cNB, cNBN, e0, hn, h0, h0', c0, c0', c0'', h21, h31, h32,
      t121, t211, t131, t311, t212, t221, t232, t322, t313, t331, t323, t332, t132, t213, t231, t312, t321] <;> ring

/-! ## the calculus -/

/-- a curl-free flow with two derivatives named. -/
structure IsFlow (U : Set X) (N : Fin 4 → X → ℝ) (B : Fin 4 → Fin 4 → X → ℝ) (C : Fin 4 → Fin 4 → Fin 4 → X → ℝ) :
    Prop where
  hU : IsOpen U
  n0 : ∀ x, N 0 x = 0
  dN : ∀ x ∈ U, ∀ i k, HasDerivAt (fun t => N i (Function.update x k t)) (B i k x) (x k)
  dB : ∀ x ∈ U, ∀ i j k, HasDerivAt (fun t => B i j (Function.update x k t)) (C i j k x) (x k)
  b0 : ∀ x i, B 0 i x = 0
  bs : ∀ x i j, B i j x = B j i x
  c0 : ∀ x i j, C 0 i j x = 0
  cs : ∀ x i j k, C i j k x = C j i k x
  ct : ∀ x i j k, C i j k x = C i k j x

variable {U : Set X} {B : Fin 4 → Fin 4 → X → ℝ} {C : Fin 4 → Fin 4 → Fin 4 → X → ℝ}

lemma pd_low_flow (h : IsFlow U N B C) {x : X} (hx : x ∈ U) (q i j : Fin 4) :
    pd q (low (nG N) i j) x = dL (fun i => N i x) (fun i j => B i j x) q i j := by
  have e : low (nG N) i j = fun y => nL (fun i => N i y) i j := funext fun y => low_nG y i j
  rw [e]
  refine pd_of_hasDerivAt ?_
  have d := h.dN x hx
  have key : HasDerivAt (fun t => -1 + (N 1 (Function.update x q t) ^ 2 + N 2 (Function.update x q t) ^ 2 +
      N 3 (Function.update x q t) ^ 2)) (2 * (N 1 x * B 1 q x + N 2 x * B 2 q x + N 3 x * B 3 q x)) (x q) := by
    have := ((((d 1 q).pow 2).add ((d 2 q).pow 2)).add ((d 3 q).pow 2)).const_add (-1)
    refine this.congr_deriv ?_
    simp only [Function.update_eq_self]; push_cast; ring
  fin_cases i <;> fin_cases j <;>
    first
    | (simpa [nL, dL] using key)
    | (simpa [nL, dL] using d 1 q)
    | (simpa [nL, dL] using d 2 q)
    | (simpa [nL, dL] using d 3 q)
    | (simpa [nL, dL] using hasDerivAt_const (x q) (1:ℝ))
    | (simpa [nL, dL] using hasDerivAt_const (x q) (0:ℝ))

lemma GamG_flow (h : IsFlow U N B C) {x : X} (hx : x ∈ U) (p i j : Fin 4) :
    GamG (nG N) p i j x = cGam (fun i => N i x) (fun i j => B i j x) p i j := by
  unfold GamG
  simp only [pd_low_flow h hx]
  exact gam_alg (fun i => N i x) (fun i j => B i j x) (h.n0 x) (h.b0 x) (h.bs x) p i j

lemma cNB_hasDeriv (h : IsFlow U N B C) {x : X} (hx : x ∈ U) (i q : Fin 4) :
    HasDerivAt (fun t => cNB (fun i => N i (Function.update x q t)) (fun i j => B i j (Function.update x q t)) i)
      (dNB (fun i => N i x) (fun i j => B i j x) (fun i j k => C i j k x) i q) (x q) := by
  unfold cNB dNB
  refine HasDerivAt.fun_sum fun k _ => ?_
  exact ((h.dN x hx k q).mul (h.dB x hx k i q)).congr_deriv (by simp only [Function.update_eq_self])

lemma cNBN_hasDeriv (h : IsFlow U N B C) {x : X} (hx : x ∈ U) (q : Fin 4) :
    HasDerivAt (fun t => cNBN (fun i => N i (Function.update x q t)) (fun i j => B i j (Function.update x q t)))
      (dNBN (fun i => N i x) (fun i j => B i j x) (fun i j k => C i j k x) q) (x q) := by
  unfold cNBN dNBN
  refine HasDerivAt.fun_sum fun i _ => ?_
  exact ((h.dN x hx i q).mul (cNB_hasDeriv h hx i q)).congr_deriv (by simp only [Function.update_eq_self])

lemma pd_GamG_flow (h : IsFlow U N B C) {x : X} (hx : x ∈ U) (q p i j : Fin 4) :
    pd q (GamG (nG N) p i j) x =
      dcGam (fun i => N i x) (fun i j => B i j x) (fun i j k => C i j k x) q p i j := by
  rw [pd_congr h.hU (fun y hy => GamG_flow h hy p i j) hx q]
  refine pd_of_hasDerivAt ?_
  have h1 := ((h.dN x hx p q).sub_const (e0 p)).mul
    ((((h.dB x hx i j q).add ((cNB_hasDeriv h hx i q).mul_const (e0 j))).add
      ((cNB_hasDeriv h hx j q).const_mul (e0 i))).add ((cNBN_hasDeriv h hx q).mul_const (e0 i * e0 j)))
  have h2 := h1.sub ((cNB_hasDeriv h hx p q).mul_const (e0 i * e0 j))
  refine h2.congr_deriv ?_
  simp only [Function.update_eq_self, dcGam, Pi.add_apply]

/-- the Ricci tensor of a curl-free flow, from first principles. -/
theorem ricG_flow (h : IsFlow U N B C) {x : X} (hx : x ∈ U) (i j : Fin 4) {n : Fin 4 → ℝ} {b : Fin 4 → Fin 4 → ℝ}
    {c : Fin 4 → Fin 4 → Fin 4 → ℝ} (hn : n = fun i => N i x) (hb : b = fun i j => B i j x)
    (hc : c = fun i j k => C i j k x) :
    RicG (nG N) i j x = cS n b c i j + e0 i * (∑ k, n k * cS n b c k j) + e0 j * (∑ k, n k * cS n b c i k) +
        e0 i * e0 j * ((∑ k, ∑ l, n k * n l * cS n b c k l) - cBB n b c) := by
  subst hn hb hc
  rw [← ric_alg _ _ _ (h.n0 x) (h.b0 x) (h.bs x) (h.c0 x) (h.cs x) (h.ct x) i j]
  have tr0 : ∀ y ∈ U, ∑ a, GamG (nG N) a i a y = 0 := fun y hy => by
    simp only [GamG_flow h hy]; exact tr_alg _ _ (h.n0 y) (h.b0 y) (h.bs y) i
  have dtr : ∑ a, pd j (GamG (nG N) a i a) x = 0 := by
    have e : pd j (fun y => ∑ a, GamG (nG N) a i a y) x = ∑ a, pd j (GamG (nG N) a i a) x := by
      refine pd_of_hasDerivAt (HasDerivAt.fun_sum fun a _ => ?_)
      have hev : (fun y => GamG (nG N) a i a y) =ᶠ[nhds x] fun y => cGam (fun i => N i y) (fun i j => B i j y) a i a :=
        Filter.eventuallyEq_of_mem (h.hU.mem_nhds hx) fun y hy => GamG_flow h hy a i a
      have hc : Filter.Tendsto (fun t => Function.update x j t) (nhds (x j)) (nhds x) := by
        have := (hasDerivAt_update x j (x j)).continuousAt.tendsto
        rwa [Function.update_eq_self] at this
      have h1 := ((h.dN x hx a j).sub_const (e0 a)).mul
        ((((h.dB x hx i a j).add ((cNB_hasDeriv h hx i j).mul_const (e0 a))).add
          ((cNB_hasDeriv h hx a j).const_mul (e0 i))).add ((cNBN_hasDeriv h hx j).mul_const (e0 i * e0 a)))
      have h2 := h1.sub ((cNB_hasDeriv h hx a j).mul_const (e0 i * e0 a))
      have hd : DifferentiableAt ℝ (fun t => GamG (nG N) a i a (Function.update x j t)) (x j) :=
        (h2.congr_of_eventuallyEq (hc.eventually hev)).differentiableAt
      exact hd.hasDerivAt
    rw [← e, pd_congr h.hU tr0 hx j]; exact pd_const 0 j x
  have tr2 : ∀ e, ∑ a, GamG (nG N) a a e x = 0 := fun e => by
    have hs : ∀ a, GamG (nG N) a a e x = GamG (nG N) a e a x := fun a => by
      rw [GamG_flow h hx, GamG_flow h hx]; unfold cGam; simp only [h.bs x a e]; ring
    simp only [hs, GamG_flow h hx]; exact tr_alg _ _ (h.n0 x) (h.b0 x) (h.bs x) e
  unfold RicG
  rw [Finset.sum_sub_distrib, dtr, sub_zero]
  have q0 : ∑ a, ∑ e, GamG (nG N) a a e x * GamG (nG N) e i j x = 0 := by
    rw [Finset.sum_comm]
    simp only [← Finset.sum_mul, tr2, zero_mul, Finset.sum_const_zero]
  simp only [GamG_flow h hx] at q0
  simp only [Finset.sum_sub_distrib, pd_GamG_flow h hx, GamG_flow h hx]
  rw [q0]; ring

/-- when S = Lam delta and B : B + N . tr C = Lam the metric is vacuum with cosmological constant Lam. -/
theorem einG_flow (h : IsFlow U N B C) {x : X} (hx : x ∈ U) (Lam : ℝ)
    (hS : ∀ i j, cS (fun i => N i x) (fun i j => B i j x) (fun i j k => C i j k x) i j =
      if i = 0 then 0 else if i = j then Lam else 0)
    (hBB : cBB (fun i => N i x) (fun i j => B i j x) (fun i j k => C i j k x) = Lam) (i j : Fin 4) :
    EinG (nG N) Lam i j x = 0 := by
  have hR : ∀ i j, RicG (nG N) i j x = Lam * low (nG N) i j x := by
    intro i j
    rw [ricG_flow h hx i j rfl rfl rfl, hBB, low_nG]
    simp only [hS]
    fin_cases i <;> fin_cases j <;> simp [Fin.sum_univ_four, e0, nL] <;> ring
  have hRs : RsG (nG N) x = 4 * Lam := by
    unfold RsG
    simp only [hR, low_nG]
    simp [Fin.sum_univ_four, nG, nL]; ring
  unfold EinG
  rw [hR, hRs]; ring

end OPR2
end
