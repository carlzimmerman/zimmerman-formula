import LCC5_Statement
/-! LCC6, frozen statements: are there any other waves? Every small ripple of the expanding universe, from RFM3's relativistic action. Nothing is proved here: every `def N... : Prop` is a target.
c = 1, signs (- + + +), time is the clock's time, N = 1. LCC4 had the ripples that go with density, LCC5 the gravity waves. Here all ten parts of the metric and all other fields ripple as they like.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED (every a0 > 0 is allowed here); footings never pooled. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC6
open LCC1 LCC2 LCC3 LCC4 LCC5

/-! ## A. Any small ripple at all -/

/-- what is added to the fields of a uniform world by a ripple of height 1. h: to all ten parts of the metric. No field is asked to have any shape -/
structure Small (k : ℕ) where
  h : Event → Tab
  (y nu kap mu : Event → ℝ)
  (P Q Z Xi : Event → Space)
  v : Fin k → Event → Space

/-- the world F with r times the ripple R laid on it -/
noncomputable def lay {k : ℕ} (F : World k) (R : Small k) (r : ℝ) : World k where
  g e := F.g e + r • R.h e
  y e := F.y e + r * R.y e
  nu e := F.nu e + r * R.nu e
  kap e := F.kap e + r * R.kap e
  mu e := F.mu e + r * R.mu e
  P e := F.P e + r • R.P e
  Q e := F.Q e + r • R.Q e
  Z e := F.Z e + r • R.Z e
  Xi e := F.Xi e + r • R.Xi e
  v j e := F.v j e + r • R.v j e

/-- the metric's part is symmetric, everything is smooth at the times T, and no bit is thrown arbitrarily far -/
structure Kept {k : ℕ} (T : Set ℝ) (R : Small k) : Prop where
  symm : ∀ e, e 0 ∈ T → ∀ i j, R.h e i j = R.h e j i
  h : ∀ i j e, e 0 ∈ T → ContDiffAt ℝ ∞ (fun z => R.h z i j) e
  y : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ R.y e
  nu : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ R.nu e
  kap : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ R.kap e
  mu : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ R.mu e
  P : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ R.P e
  Q : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ R.Q e
  Z : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ R.Z e
  Xi : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ R.Xi e
  v : ∀ j e, e 0 ∈ T → ContDiffAt ℝ ∞ (R.v j) e
  bound : ∀ I ⊆ T, IsCompact I → ∃ L : ℝ, ∀ j e, e 0 ∈ I → ‖R.v j e‖ ≤ L

/-! ## B. The equations of any small ripple -/
section
variable {k : ℕ}

/-- the ten parts by their work: how much slower the clock runs (g_00 = -(1 + 2 tick)), -/
noncomputable def tick (R : Small k) (e : Event) : ℝ := -(R.h e 0 0) / 2
/-- the shift, -/
def drag (R : Small k) (i : Fin 3) (e : Event) : ℝ := R.h e 0 i.succ
/-- how much larger space is (g_ij = a^2 ((1 + 2 swell) delta_ij + skew_ij)), -/
noncomputable def swell (a : ℝ → ℝ) (R : Small k) (e : Event) : ℝ := (∑ i : Fin 3, R.h e i.succ i.succ) / (6 * a (e 0) ^ 2)
/-- and how its shape is bent, with trace 0 -/
noncomputable def skew (a : ℝ → ℝ) (R : Small k) (i j : Fin 3) (e : Event) : ℝ := R.h e i.succ j.succ / a (e 0) ^ 2 - if i = j then 2 * swell a R e else 0

/-- the divergence of three functions -/
noncomputable def dive (X : Fin 3 → Event → ℝ) (e : Event) : ℝ := ∑ i : Fin 3, D i.succ (X i) e
/-- the divergence of the bending of shape -/
noncomputable def comb (a : ℝ → ℝ) (R : Small k) (i : Fin 3) : Event → ℝ := dive fun l => skew a R l i
/-- how fast the shift drags on: w' + H w -/
noncomputable def haul (a : ℝ → ℝ) (R : Small k) (i : Fin 3) (e : Event) : ℝ := D 0 (drag R i) e + hub a (e 0) * drag R i e
/-- the momentum of the stream j per rest mass -/
noncomputable def flow (a : ℝ → ℝ) (R : Small k) (j : Fin k) (i : Fin 3) (e : Event) : ℝ := R.h e 0 i.succ + a (e 0) ^ 2 * D 0 (fun z => R.v j z i) e
/-- the ripple of the clock's theta that a flow of matter must feed -/
noncomputable def spin (lam : ℝ) (a : ℝ → ℝ) (R : Small k) (e : Event) : ℝ :=
  (2 + 3 * lam) * (D 0 (swell a R) e - hub a (e 0) * tick R e) - lam * dive (drag R) e / a (e 0) ^ 2
/-- what the size of space asks -/
noncomputable def bulk (w : Law) (M : Fin k → ℝ) (a nu mu : ℝ → ℝ) (R : Small k) (e : Event) : ℝ :=
  D 0 (spin w.lam a R) e + 3 * hub a (e 0) * spin w.lam a R e + 8 * Real.pi * w.c.G * ((∑ j, M j) / a (e 0) ^ 3 * tick R e + nu (e 0) * R.y e + mu (e 0) * R.kap e)
/-- the wave equation of LCC5, left less right -/
noncomputable def chime (a : ℝ → ℝ) (F : Event → ℝ) (e : Event) : ℝ := D 0 (D 0 F) e + 3 * hub a (e 0) * D 0 F e - lap F e / a (e 0) ^ 2
end

/-- the equations, at every place and every time in T -/
structure Follows {k : ℕ} (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (R : Small k) : Prop where
  clock : ∀ e, e 0 ∈ T → (1 + 3 * w.lam / 2) * hub a (e 0) * (3 * (D 0 (swell a R) e - hub a (e 0) * tick R e) - dive (drag R) e / a (e 0) ^ 2) - lap (swell a R) e / a (e 0) ^ 2 + dive (comb a R) e / (4 * a (e 0) ^ 2)
    = -(4 * Real.pi * w.c.G * (∑ j, M j * (div (R.v j) e + 3 * swell a R e)) / a (e 0) ^ 3)
  shift : ∀ e, e 0 ∈ T → ∀ i : Fin 3, D i.succ (spin w.lam a R) e + (lap (drag R i) e - D i.succ (dive (drag R)) e) / (2 * a (e 0) ^ 2) - D 0 (comb a R i) e / 2
    = 8 * Real.pi * w.c.G * (∑ j, M j * flow a R j i e) / a (e 0) ^ 3
  space : ∀ e, e 0 ∈ T → ∀ i j : Fin 3, D i.succ (D j.succ fun z => tick R z + swell a R z) e + (D i.succ (haul a R j) e + D j.succ (haul a R i) e) / 2
      - a (e 0) ^ 2 * chime a (skew a R i j) e / 2 - (D i.succ (comb a R j) e + D j.succ (comb a R i) e) / 2
      + (if i = j then a (e 0) ^ 2 * bulk w M a nu mu R e - lap (fun z => tick R z + swell a R z) e - dive (haul a R) e + dive (comb a R) e / 2 else 0) = 0
  bits : ∀ e, e 0 ∈ T → ∀ (j : Fin k) (i : Fin 3), D 0 (flow a R j i) e = -D i.succ (tick R) e
  no_push : ∀ e, e 0 ∈ T → ∀ i : Fin 3, D i.succ R.y e = 0 ∧ D i.succ R.kap e = 0
  even : ∀ e, e 0 ∈ T → ∀ i : Fin 3, D i.succ R.nu e = 0 ∧ D i.succ R.mu e = 0
  holds : ∀ e, e 0 ∈ T → R.y e = div R.Z e ∧ R.kap e = div R.Xi e
  flux : ∀ e, e 0 ∈ T → div R.P e = R.nu e + 3 * nu (e 0) * swell a R e + (∑ j, m j * f j * div (R.v j) e) / a (e 0) ^ 3
  charge : ∀ e, e 0 ∈ T → div R.Q e = R.mu e + 3 * mu (e 0) * swell a R e + (∑ j, m j * div (R.v j) e) / a (e 0) ^ 3

/-- N1. THE EQUATIONS OF EVERY SMALL RIPPLE, of any shape and in all fields at once: on an expanding universe the action allows it if and only if these equations hold -/
def N1 : Prop := ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (R : Small k), Home w M m f T a nu mu → Kept T R →
  (Allows w (spread M m f) T (lay (cosmos k a nu mu) R) ↔ Follows w M m f T a nu mu R)

/-! ## C. What is no ripple: other names for the same places and times -/

/-- what the metric of the uniform world gets when the place x is called x - xi and the time t is called t - ze, to first order -/
noncomputable def name (a : ℝ → ℝ) (xi : Event → Space) (ze : Event → ℝ) (e : Event) : Tab := fun i j =>
  Fin.cases (motive := fun _ => ℝ) (Fin.cases (motive := fun _ => ℝ) (-(2 * D 0 ze e)) (fun j => a (e 0) ^ 2 * D 0 (fun z => xi z j) e - D j.succ ze e) j)
    (fun i => Fin.cases (motive := fun _ => ℝ) (a (e 0) ^ 2 * D 0 (fun z => xi z i) e - D i.succ ze e)
      (fun j => a (e 0) ^ 2 * (D i.succ (fun z => xi z j) e + D j.succ (fun z => xi z i) e) + if i = j then 2 * a (e 0) * deriv a (e 0) * ze e else 0) j) i

/-- R is the gravity wave gam seen with other names, and nothing else. No push; nu and mu even; each stream rides along with the names, up to a slide of its even sheet along itself that never changes;
    P, Q, Z and Xi may still go round in rings that nothing feels -/
structure Only {k : ℕ} (T : Set ℝ) (a nu mu : ℝ → ℝ) (xi : Event → Space) (ze : Event → ℝ) (gam : Event → Fin 3 → Fin 3 → ℝ) (R : Small k) : Prop where
  h : ∀ e, e 0 ∈ T → R.h e = tilt a gam e + name a xi ze e
  no_push : ∀ e, e 0 ∈ T → R.y e = 0 ∧ R.kap e = 0
  even : ∀ e, e 0 ∈ T → ∀ i : Fin 3, D i.succ R.nu e = 0 ∧ D i.succ R.mu e = 0
  holds : ∀ e, e 0 ∈ T → div R.Z e = 0 ∧ div R.Xi e = 0
  flux : ∀ e, e 0 ∈ T → div R.P e = R.nu e - ze e * deriv nu (e 0) ∧ div R.Q e = R.mu e - ze e * deriv mu (e 0)
  ride : ∀ e, e 0 ∈ T → ∀ (j : Fin k) (i : Fin 3), D 0 (fun z => R.v j z i + xi z i) e = 0
  sheet : ∀ e, e 0 ∈ T → ∀ j : Fin k, div (R.v j) e + div xi e = 0

/-- smooth names at the times T -/
def Fair (T : Set ℝ) (xi : Event → Space) (ze : Event → ℝ) : Prop := ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ xi e ∧ ContDiffAt ℝ ∞ ze e

/-- N2. NAMES COST NOTHING, whatever their shape: in any universe of the theory the action allows every gravity wave of LCC5 under other names of the places, and under another reading of the clock if this is the same
    everywhere, or if lam = 0. With lam the clock is a real thing, and its reading may not differ from place to place (altered statement F2) -/
def N2 : Prop := ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (xi : Event → Space) (ze : Event → ℝ) (gam : Event → Fin 3 → Fin 3 → ℝ) (R : Small k), Home w M m f T a nu mu → Kept T R →
  Fair T xi ze → Cross T gam → Waves T a gam → (w.lam = 0 ∨ ∀ e, e 0 ∈ T → ∀ i : Fin 3, D i.succ ze e = 0) → Only T a nu mu xi ze gam R → Allows w (spread M m f) T (lay (cosmos k a nu mu) R)

/-! ## D. There is nothing else -/

/-- F has the one wave number q: c(t) cos(q x) + s(t) sin(q x), c and s any functions of time -/
def Beat (q : Space) (T : Set ℝ) (F : Event → ℝ) : Prop := ∃ c s : ℝ → ℝ, ∀ e, e 0 ∈ T → F e = c (e 0) * Real.cos (phase q e) + s (e 0) * Real.sin (phase q e)
/-- all fields of R have it, each with functions of time of its own -/
structure One {k : ℕ} (q : Space) (T : Set ℝ) (R : Small k) : Prop where
  h : ∀ i j, Beat q T fun e => R.h e i j
  y : Beat q T R.y
  nu : Beat q T R.nu
  kap : Beat q T R.kap
  mu : Beat q T R.mu
  P : ∀ i, Beat q T fun e => R.P e i
  Q : ∀ i, Beat q T fun e => R.Q e i
  Z : ∀ i, Beat q T fun e => R.Z e i
  Xi : ∀ i, Beat q T fun e => R.Xi e i
  v : ∀ j i, Beat q T fun e => R.v j e i

/-- R is one of LCC5's gravity waves, under other names, and nothing else; the clock may be read otherwise only if lam = 0 -/
def Nothing {k : ℕ} (w : Law) (q : Space) (T : Set ℝ) (a nu mu : ℝ → ℝ) (R : Small k) : Prop :=
  ∃ (xi : Event → Space) (ze : Event → ℝ) (gam : Event → Fin 3 → Fin 3 → ℝ), Fair T xi ze ∧ Cross T gam ∧ Waves T a gam ∧ (∀ i j, Beat q T fun e => gam e i j) ∧ (w.lam ≠ 0 → ∀ e, e 0 ∈ T → ze e = 0) ∧ Only T a nu mu xi ze gam R

/-- N3. EMPTY UNIVERSES, still or driven by Lambda: a ripple of one wave number is allowed if and only if it is a gravity wave of LCC5 under other names. No field of the theory has a wave of its own -/
def N3 : Prop := ∀ (w : Law) (M m f : Fin 0 → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (q : Space) (R : Small 0), Home w M m f T a nu mu → 1 + 3 * w.lam / 2 ≠ 0 → q ≠ 0 → Kept T R → One q T R →
  (Allows w (spread M m f) T (lay (cosmos 0 a nu mu) R) ↔ Nothing w q T a nu mu R)

/-- the ripple R less the ripple R' -/
def less {k : ℕ} (R R' : Small k) : Small k where
  h e := R.h e - R'.h e
  y e := R.y e - R'.y e
  nu e := R.nu e - R'.nu e
  kap e := R.kap e - R'.kap e
  mu e := R.mu e - R'.mu e
  P e := R.P e - R'.P e
  Q e := R.Q e - R'.Q e
  Z e := R.Z e - R'.Z e
  Xi e := R.Xi e - R'.Xi e
  v j e := R.v j e - R'.v j e

/-- at the time t0 the matter of both stands and moves alike: the same density, volume counted, and the same momentum, stream by stream -/
def Alike {k : ℕ} (a : ℝ → ℝ) (t0 : ℝ) (R R' : Small k) : Prop := ∀ e, e 0 = t0 → ∀ j : Fin k,
  div (R.v j) e + 3 * swell a R e = div (R'.v j) e + 3 * swell a R' e ∧ ∀ i : Fin 3, flow a R j i e = flow a R' j i e
/-- how much the slice is being sheared lengthwise. With lam = 0 the clock is nothing real and the slices are free; so there this is asked too -/
noncomputable def shear {k : ℕ} (a : ℝ → ℝ) (R : Small k) (e : Event) : ℝ := D 0 (dive (comb a R)) e - 4 / 3 * lap (dive (drag R)) e / a (e 0) ^ 2

/-- N4. UNIVERSES WITH MATTER, any number of streams: two ripples of one wave number that the action allows and whose matter is alike at one single time differ, at all times, by a gravity wave of LCC5 and names, and by
    nothing else. So a ripple holds only what its matter and its gravity waves put there: metric, clock, y, P, nu, mu, kap, Q, zeta and xi start nothing of their own -/
def N4 : Prop := ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (q : Space) (R R' : Small k) (t0 : ℝ), Home w M m f T a nu mu → IsPreconnected T → 0 < k → q ≠ 0 →
  Kept T R → Kept T R' → One q T R → One q T R' → Allows w (spread M m f) T (lay (cosmos k a nu mu) R) → Allows w (spread M m f) T (lay (cosmos k a nu mu) R') →
  t0 ∈ T → Alike a t0 R R' → (w.lam = 0 → ∀ e, e 0 = t0 → shear a R e = shear a R' e) → Nothing w q T a nu mu (less R R')

/-- N5. (a) SWIRLS DO NOT WAVE, whatever their shape: the swirl of each stream's momentum never changes. (b) THE ONLY FREQUENCY. In still empty space every allowed ripple of the wave number q is, under other names,
    gam(0) cos(|q| t) + gam'(0) sin(|q| t)/|q|: it rings at light's own frequency |q| and at no other -/
def N5 : Prop :=
  (∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (R : Small k), Home w M m f T a nu mu → Kept T R → Allows w (spread M m f) T (lay (cosmos k a nu mu) R) →
    ∀ e, e 0 ∈ T → ∀ (j : Fin k) (i l : Fin 3), D 0 (fun z => D i.succ (flow a R j l) z - D l.succ (flow a R j i) z) e = 0) ∧
  ∀ (w : Law) (M m f : Fin 0 → ℝ) (q : Space) (R : Small 0), Home w M m f univ (fun _ => 1) (fun _ => 0) (fun _ => 0) → 1 + 3 * w.lam / 2 ≠ 0 → q ≠ 0 → Kept univ R → One q univ R →
    Allows w (spread M m f) univ (lay (cosmos 0 (fun _ => 1) (fun _ => 0) (fun _ => 0)) R) →
    ∃ (xi : Event → Space) (ze : Event → ℝ) (gam : Event → Fin 3 → Fin 3 → ℝ), Fair univ xi ze ∧ Cross univ gam ∧ (w.lam ≠ 0 → ∀ e, ze e = 0) ∧ Only univ (fun _ => 1) (fun _ => 0) (fun _ => 0) xi ze gam R ∧
      ∀ (e : Event) (i j : Fin 3), let e0 : Event := Fin.cons 0 fun l => e l.succ
        gam e i j = gam e0 i j * Real.cos (‖q‖ * e 0) + D 0 (fun z => gam z i j) e0 * (Real.sin (‖q‖ * e 0) / ‖q‖)

end LCC6
