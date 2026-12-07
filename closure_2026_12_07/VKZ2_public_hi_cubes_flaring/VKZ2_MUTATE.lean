/- VKZ2 MUTATE: the count moved across the line: claims fewer than 5 AVAILABLE under the frozen reading. Must FAIL. -/
namespace VKZ2M
structure Row where
  pub : Nat
  bz : Nat
  inc : Nat
  chan : Nat
  rc : Nat
  mb : Nat
def avail (r : Row) : Bool :=
  r.pub == 1 && decide (r.bz ≤ 1000) && decide (r.inc ≥ 850) && decide (r.chan ≤ 1000) && r.rc == 1 && decide (r.mb ≤ 4000)
def rows : List Row := [⟨1, 780, 900, 824, 1, 789⟩, ⟨1, 630, 900, 412, 1, 415⟩, ⟨1, 450, 900, 412, 1, 289⟩,
  ⟨1, 460, 900, 412, 1, 247⟩, ⟨1, 350, 900, 412, 0, 71⟩, ⟨1, 930, 900, 412, 0, 668⟩, ⟨1, 1180, 850, 412, 0, 600⟩,
  ⟨1, 2300, 900, 412, 0, 103⟩, ⟨1, 1170, 890, 412, 0, 415⟩, ⟨1, 710, 900, 258, 1, 2133⟩, ⟨1, 1116, 880, 2060, 1, 39⟩,
  ⟨0, 0, 890, 0, 1, 0⟩]
theorem not_evaluable : (rows.filter avail).length < 5 := by decide
end VKZ2M
