/-
NOGO1_MUTATE twin (2026-11-24): MUST FAIL TO COMPILE. Two hypotheses are dropped and the same conclusion is claimed:
  MT1 H6 dropped: the supply may cover the demand (S <= 1000 instead of S <= 59.5), so the tail route is allowed;
  MT2 H5 dropped: negative dust charge allowed (Nd >= -1 instead of Nd >= 0), so the edge route is allowed.
The original header follows.
NOGO1 logical skeleton (2026-11-24). Lane closure_2026_11_24/NOGO1_counted_once_halo_no_go.
kappa = 1/2 FITTED; not theory closed. Adopts nothing. Self-contained: Mathlib only, no lane file imported.

What is certified here is LOGIC, not physics. Each lane's result enters either as a short lemma re-proved in simplified
form (L1-L7) or as a hypothesis field of `Hyp` (named H1..H12 as in THEOREM.md). Numbers that enter (60, 59.5, 0.05,
1.32, 10, 3.5e8, 3115, 180071) are copied from the lanes' output files and checked by nogo1_check.py, not here.

Units: charge in M_b (visible baryon masses), radius in r_M = sqrt(G M_b / a0); X(x) is the law's enclosed charge.

  L1 edge_needs_negative      (HRE1 T1): spherical static edge shell, div P <= 0 with M > 0 forces N_dust < 0.
  L2 X_strictMono, supply_wall (TDK1 S2): X strictly increasing on x >= 0; x >= 60 gives X(x) > 59.5.
  L3 keyless_double_count     (DEC1 T3): a field part not keyed on the local charge cannot be counted once.
  L4 photons_slower           (DEC1 T6) and kids_or_gw: a lensing field part delays photons; a non-lensing one leaves
                              KiDS to the charge. With the lanes' numbers no branch meets both lines.
  L5 window                   (TDK1 W1): a nonincreasing stiffness is stiff early and soft in galaxies only if the
                              early key value is below the galaxy one.
  L6 no_asymptotic_approach   (RAD1 L3): a conserved, continuous energy that differs from the target's forbids
                              tending to the target.
  L7 rest_mass_cannot_pay     (MDF1 P1-P3): a timelike source (rest-mass decrement) never equals a spacelike
                              four-vector (the front's).
  NOGO main theorem `no_go`: under Hyp, no route (edge / tail / field / arrive) meets its requirement; with
  `no_tested_key` (W1) and `kids_or_gw` it gives `nogo1`.
-/
import Mathlib

namespace NOGO1_MUTATE

open Filter Topology

/-- The law's enclosed charge at x r_M, in M_b. -/
noncomputable def X (x : ℝ) : ℝ := (Real.sqrt (1 + 4 * x ^ 2) - 1) / 2

/-! ## Lemmas re-proved in simplified form -/

/-- L1 (HRE1 T1). Spherical static shell: K N_d r^2 (r^2+M)^2 = M'[(r^2+M)^2 - r^4] - 2 M^2 r. Where div P <= 0
(M' r^4 + 2 M^2 r <= 0) and M > 0, the dust charge is negative. -/
theorem edge_needs_negative (K r M Mp Nd : ℝ) (hK : 0 < K) (hr : 0 < r) (hM : 0 < M)
    (hdiv : Mp * r ^ 4 + 2 * M ^ 2 * r ≤ 0)
    (hid : K * Nd * r ^ 2 * (r ^ 2 + M) ^ 2 = Mp * ((r ^ 2 + M) ^ 2 - r ^ 4) - 2 * M ^ 2 * r) :
    Nd < 0 := by
  have hr4 : 0 < r ^ 4 := by positivity
  have hMp : Mp < 0 := by
    by_contra hc0
    have hc : 0 ≤ Mp := not_lt.mp hc0
    have : 0 < 2 * M ^ 2 * r := by positivity
    nlinarith [mul_nonneg hc hr4.le]
  have hq : 0 < (r ^ 2 + M) ^ 2 - r ^ 4 := by
    have : (r ^ 2 + M) ^ 2 - r ^ 4 = M * (2 * r ^ 2 + M) := by ring
    rw [this]; positivity
  have h1 : Mp * ((r ^ 2 + M) ^ 2 - r ^ 4) < 0 := mul_neg_of_neg_of_pos hMp hq
  have h2 : 0 < 2 * M ^ 2 * r := by positivity
  have hpos : 0 < K * r ^ 2 * (r ^ 2 + M) ^ 2 := by positivity
  by_contra hN0
  have hN : 0 ≤ Nd := not_lt.mp hN0
  have : 0 ≤ K * Nd * r ^ 2 * (r ^ 2 + M) ^ 2 := by
    have := mul_nonneg hN hpos.le
    nlinarith [this]
  linarith

/-- L2a. X is strictly increasing on x >= 0: charge demanded beyond any radius keeps rising (DEC1 T8). -/
theorem X_strictMono (x1 x2 : ℝ) (h0 : 0 ≤ x1) (h12 : x1 < x2) : X x1 < X x2 := by
  unfold X
  have : Real.sqrt (1 + 4 * x1 ^ 2) < Real.sqrt (1 + 4 * x2 ^ 2) := by
    apply Real.sqrt_lt_sqrt (by positivity)
    nlinarith
  linarith

/-- L2b (TDK1 S2). Out to 60 r_M or beyond the law holds more than 59.5 M_b. -/
theorem supply_wall (x : ℝ) (hx : 60 ≤ x) : (59.5 : ℝ) < X x := by
  unfold X
  have h2 : 2 * x < Real.sqrt (1 + 4 * x ^ 2) := by
    apply Real.lt_sqrt_of_sq_lt
    nlinarith
  linarith

/-- L3 (DEC1 T3). A field part F that does not depend on the local charge cannot make the total equal the law's
demand L both where the charge is 0 and where it fills the law, unless L = 0. -/
theorem keyless_double_count (F0 FL L : ℝ) (hkey : F0 = FL) (hL : 0 < L)
    (h0 : F0 + 0 = L) (h1 : FL + L = L) : False := by
  subst hkey; linarith

/-- L4a (DEC1 T6). A field part that lenses (0 < B < 1) makes photons slower than gravitons. -/
theorem photons_slower (B : ℝ) (h0 : 0 < B) (h1 : B < 1) : Real.sqrt (1 - B) < 1 := by
  have h := Real.sqrt_lt_sqrt (by linarith : (0 : ℝ) ≤ 1 - B) (by linarith : 1 - B < 1)
  simpa using h

/-- L4b (DEC1, graded as a rule). Conformal branch (B = 0): beyond the supply the lensing is the charge only, which
misses KiDS by kidsT0 dex. Lensing branch (B > 0): the photon-graviton delay is at least dMin seconds. With
kidsLine < kidsT0 and gwLine < dMin, no branch meets both lines. -/
theorem kids_or_gw (B kidsOff delay kidsT0 kidsLine dMin gwLine : ℝ) (hB : 0 ≤ B)
    (hconf : B = 0 → kidsT0 ≤ kidsOff) (hlens : 0 < B → dMin ≤ delay)
    (hk : kidsLine < kidsT0) (hg : gwLine < dMin) :
    ¬ (kidsOff ≤ kidsLine ∧ delay ≤ gwLine) := by
  rintro ⟨h1, h2⟩
  rcases hB.eq_or_lt with h | h
  · have := hconf h.symm; linarith
  · have := hlens h; linarith

/-- L5 (TDK1 W1). Any nonincreasing stiffness f: stiff early (f qE >= A) and soft in galaxies (f qG <= B < A)
forces qE < qG. -/
theorem window (f : ℝ → ℝ) (hf : Antitone f) (qE qG A B : ℝ) (hAB : B < A)
    (hA : A ≤ f qE) (hB : f qG ≤ B) : qE < qG := by
  by_contra h0
  have h : qG ≤ qE := not_lt.mp h0
  have := hf h
  linarith

/-- L6 (RAD1 L3). Conserved energy, continuous at the target, different from the target's: no approach. -/
theorem no_asymptotic_approach {Ξ : Type*} [TopologicalSpace Ξ] (En : Ξ → ℝ) (xs : Ξ)
    (hE : ContinuousAt En xs) (traj : ℝ → Ξ) (hcons : ∀ t, En (traj t) = En (traj 0))
    (hne : En (traj 0) ≠ En xs) : ¬ Tendsto traj atTop (𝓝 xs) := by
  intro hT
  have h1 : Tendsto (fun t => En (traj t)) atTop (𝓝 (En xs)) := hE.tendsto.comp hT
  have h2 : Tendsto (fun t => En (traj t)) atTop (𝓝 (En (traj 0))) := by
    have : (fun t => En (traj t)) = fun _ => En (traj 0) := funext hcons
    rw [this]; exact tendsto_const_nhds
  exact hne (tendsto_nhds_unique h2 h1)

/-- L7 (MDF1 P1-P3). J u with u timelike (u0^2 - u1^2 = 1) never equals a front four-vector (W V, W) with V^2 < 1. -/
theorem rest_mass_cannot_pay (J u0 u1 W V : ℝ) (hu : u0 ^ 2 - u1 ^ 2 = 1) (hW : W ≠ 0) (hV : V ^ 2 < 1) :
    ¬ (J * u0 = W * V ∧ J * u1 = W) := by
  rintro ⟨h0, h1⟩
  have key : J ^ 2 = (W * V) ^ 2 - W ^ 2 := by
    rw [← h0, ← h1]
    calc J ^ 2 = J ^ 2 * (u0 ^ 2 - u1 ^ 2) := by rw [hu]; ring
      _ = (J * u0) ^ 2 - (J * u1) ^ 2 := by ring
  have hW2 : 0 < W ^ 2 := lt_of_le_of_ne (sq_nonneg W) (Ne.symm (pow_ne_zero 2 hW))
  have hsp : (W * V) ^ 2 < W ^ 2 := by
    calc (W * V) ^ 2 = W ^ 2 * V ^ 2 := by ring
      _ < W ^ 2 * 1 := mul_lt_mul_of_pos_left hV hW2
      _ = W ^ 2 := by ring
  nlinarith [sq_nonneg J]

/-! ## The candidate, the hypotheses and the requirements -/

/-- One candidate completion at one galaxy cell. -/
structure Candidate where
  K : ℝ      -- K-sector normalisation
  r : ℝ      -- radius of the edge shell (r_M)
  M : ℝ      -- Einstein-frame (polarisation) mass at the shell; M > 0 because g != 0 there
  Mp : ℝ     -- dM/dr at the shell
  Nd : ℝ     -- non-polarisation (dust) charge density in the shell
  x : ℝ      -- radius (r_M) to which the law must be carried (KiDS reach / turnaround)
  S : ℝ      -- charge the patch supplies per kept baryon (M_b)
  L : ℝ      -- the law's local demand where the field part would act
  F0 : ℝ     -- field part where the local charge is 0
  FL : ℝ     -- field part where the local charge fills the law

/-- The four routes a counted-once halo could take. -/
inductive Route
  | edge    -- bounded: a static held region whose field falls to 0 at an edge shell (g != 0 there)
  | tail    -- unbounded: the law carried as conserved charge out to the reach
  | field   -- the phantom beyond the supply carried by a field part, not by charge
  | arrive  -- a non-static state that reaches the static held law by its own (outlet-free) dynamics
  deriving DecidableEq

/-- Hypotheses H1..H12 of THEOREM.md, as they enter the logic. -/
structure Hyp (c : Candidate) {Ξ : Type*} [TopologicalSpace Ξ] (En : Ξ → ℝ) (xs : Ξ) (traj : ℝ → Ξ) : Prop where
  /-- H1 + H3 + H12: gravity sees the total conserved charge (counted once); static slaving keeps P on the law of the
  local total field; Newtonian, spherical, single-stream static. Together: the edge-shell identity (HRE1 E1(d)). -/
  hK : 0 < c.K
  hr : 0 < c.r
  hM : 0 < c.M
  hId : c.K * c.Nd * c.r ^ 2 * (c.r ^ 2 + c.M) ^ 2 = c.Mp * ((c.r ^ 2 + c.M) ^ 2 - c.r ^ 4) - 2 * c.M ^ 2 * c.r
  /-- H5: no negative charge (Q >= 1, no negative K-sector energy). -/
  hPos : -1 ≤ c.Nd   -- MT2: H5 dropped (negative charge allowed)
  /-- H4: the law must reach at least 60 r_M (turnaround x_ta >= 84; KiDS needs the profile to 1-3 Mpc). -/
  hReach : 60 ≤ c.x
  /-- H6: supply per kept baryon at most the fair share 59.5 M_b. -/
  hSupply : c.S ≤ 1000   -- MT1: H6 dropped (demand <= supply allowed)
  /-- H7: the law's demand is positive where a field part would act. -/
  hL : 0 < c.L
  /-- H10: no open key distinguishes the local charge (own density is closed): the field part is keyless. -/
  hKeyless : c.F0 = c.FL
  /-- H8: conservative, outlet-free dynamics: energy conserved and continuous at the static held law xs, and the
  arriving state's energy differs from it (RAD1 0(b)). -/
  hEc : ContinuousAt En xs
  hCons : ∀ t, En (traj t) = En (traj 0)
  hNe : En (traj 0) ≠ En xs

/-- What each route requires. -/
def Req (c : Candidate) {Ξ : Type*} [TopologicalSpace Ξ] (xs : Ξ) (traj : ℝ → Ξ) : Route → Prop
  | Route.edge => c.Mp * c.r ^ 4 + 2 * c.M ^ 2 * c.r ≤ 0          -- r^2 P falls to 0: div P <= 0 in the shell
  | Route.tail => X c.x ≤ c.S                                       -- charge the law needs <= supply
  | Route.field => c.F0 + 0 = c.L ∧ c.FL + c.L = c.L               -- counted once at N = 0 and N = L
  | Route.arrive => Tendsto traj atTop (𝓝 xs)                      -- reaches the static held law

/-- NOGO main theorem: under H1..H12 no route meets its requirement. -/
theorem no_go (c : Candidate) {Ξ : Type*} [TopologicalSpace Ξ] (En : Ξ → ℝ) (xs : Ξ) (traj : ℝ → Ξ)
    (h : Hyp c En xs traj) : ∀ ρ : Route, ¬ Req c xs traj ρ := by
  intro ρ
  cases ρ with
  | edge =>
    intro hdiv
    have := edge_needs_negative c.K c.r c.M c.Mp c.Nd h.hK h.hr h.hM hdiv h.hId
    linarith [h.hPos]
  | tail =>
    intro hT
    change X c.x ≤ c.S at hT
    have := supply_wall c.x h.hReach
    linarith [h.hSupply]
  | field =>
    rintro ⟨h0, h1⟩
    exact keyless_double_count c.F0 c.FL c.L h.hKeyless h.hL h0 h1
  | arrive =>
    exact no_asymptotic_approach En xs h.hEc traj h.hCons h.hNe

/-- W1 (TDK1 instance): with the tidal key's numbers (early q at least 180071 at z 3400, galaxy q at most 3115 (2844 canonical, 3114 alt; each footing on its own) over
the law-on set), no nonincreasing stiffness is stiff early and soft in galaxies. -/
theorem no_tested_key (f : ℝ → ℝ) (hf : Antitone f) (qE qG A B : ℝ) (hAB : B < A)
    (hE : 180071 ≤ qE) (hG : qG ≤ 3115) : ¬ (A ≤ f qE ∧ f qG ≤ B) := by
  rintro ⟨hA, hB⟩
  have := window f hf qE qG A B hAB hA hB
  linarith

/-- NOGO1: the conjunction. The four routes fail (no_go); the tested key fails W1 (no_tested_key); the field part
graded as a rule meets KiDS or GW170817, never both (kids_or_gw with DEC1's numbers: conformal off by >= 1.32 dex
against 0.05; lensing delay >= 3.5e8 s against 10 s); and a rest-mass payer cannot carry the edge's momentum (L7). -/
theorem nogo1 (c : Candidate) {Ξ : Type*} [TopologicalSpace Ξ] (En : Ξ → ℝ) (xs : Ξ) (traj : ℝ → Ξ)
    (h : Hyp c En xs traj)
    (f : ℝ → ℝ) (hf : Antitone f) (qE qG A B : ℝ) (hAB : B < A) (hE : 180071 ≤ qE) (hG : qG ≤ 3115)
    (Bc kidsOff delay : ℝ) (hBc : 0 ≤ Bc)
    (hconf : Bc = 0 → (1.32 : ℝ) ≤ kidsOff) (hlens : 0 < Bc → (3.5e8 : ℝ) ≤ delay) :
    (∀ ρ : Route, ¬ Req c xs traj ρ) ∧ ¬ (A ≤ f qE ∧ f qG ≤ B) ∧ ¬ (kidsOff ≤ 0.05 ∧ delay ≤ 10) ∧
      (∀ J u0 u1 W V : ℝ, u0 ^ 2 - u1 ^ 2 = 1 → W ≠ 0 → V ^ 2 < 1 → ¬ (J * u0 = W * V ∧ J * u1 = W)) :=
  ⟨no_go c En xs traj h, no_tested_key f hf qE qG A B hAB hE hG,
    kids_or_gw Bc kidsOff delay 1.32 0.05 3.5e8 10 hBc hconf hlens (by norm_num) (by norm_num),
    fun J u0 u1 W V hu hW hV => rest_mass_cannot_pay J u0 u1 W V hu hW hV⟩

end NOGO1_MUTATE

#print axioms NOGO1_MUTATE.no_go
#print axioms NOGO1_MUTATE.nogo1
#print axioms NOGO1_MUTATE.no_tested_key
#print axioms NOGO1_MUTATE.kids_or_gw
