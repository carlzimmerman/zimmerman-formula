/- SFR1 addendum A5: advective gain of form B's bounded lobe mode; word logic on e-folds x 100 at the slow end of each
v band (sfr1_a5.out). Information only; no word of form B changes. kappa = 1/2, 5.41, L*, ell FITTED. -/
namespace SFR1_A5_MUTATE
def rows : List (String × Nat × Bool) := [("canonical|cluster member", 56, true), ("canonical|satellite of 1e12 host, 0.1 a0", 386, true), ("canonical|satellite of 1e12 host, 1 a0", 88, true), ("canonical|field galaxy 0.1 a0 (dust bound)", 0, false), ("canonical|field galaxy 0.1 a0 (rho_d = 0)", 685, true), ("canonical|slow dwarf, 0.1 a0", 1771, true), ("canonical|slow dwarf, 1 a0", 176, true), ("alt|cluster member", 58, true), ("alt|satellite of 1e12 host, 0.1 a0", 601, true), ("alt|satellite of 1e12 host, 1 a0", 92, true), ("alt|field galaxy 0.1 a0 (dust bound)", 0, false), ("alt|field galaxy 0.1 a0 (rho_d = 0)", 718, true), ("alt|slow dwarf, 0.1 a0", 1202, true), ("alt|slow dwarf, 1 a0", 185, true)]
def big : List String := (rows.filter (fun r => r.2.2 && decide (r.2.1 > 1000))).map (fun r => r.1)
theorem only_alt_slow_dwarf : big = ["alt|slow dwarf, 0.1 a0"] := by decide
end SFR1_A5_MUTATE
