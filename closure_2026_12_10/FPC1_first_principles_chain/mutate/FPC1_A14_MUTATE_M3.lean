import FPC1_A14

/-!
FPC1 addendum A14, MUTATE twin G-M3 (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. Imports the main file's olean; every definition is A10's.
Planted error: the share n/n_b claimed constant on I for ANY n_b (baryon premise n_b a^3 = B0 dropped), "proved" by
the main file's own G4 theorem (`share_const_action_I`) with the baryon premise filled by `linarith`.
-/

namespace FPC1A14

open FPC1A10

theorem share_no_baryon_M3 {μ K : ℝ} {I : Set ℝ} {a a' tau v v' nb : ℝ → ℝ} (hI : IsOpen I)
    (hIc : IsPreconnected I)
    (ha : ∀ t ∈ I, 0 < a t) (hda : ∀ t ∈ I, HasDerivAt a (a' t) t)
    (htau : ∀ t ∈ I, HasDerivAt tau (v t) t) (hv : ∀ t ∈ I, HasDerivAt v (v' t) t)
    (hEL : ∀ t ∈ I, ELtau (Lred (fq μ K)) a tau t = 0)
    {t s : ℝ} (ht : t ∈ I) (hs : s ∈ I) :
    nF (fq μ K) a tau t / nb t = nF (fq μ K) a tau s / nb s :=
  share_const_action_I (B0 := 1) hI hIc ha hda htau hv hEL one_pos (fun r _ => by linarith) ht hs

end FPC1A14
