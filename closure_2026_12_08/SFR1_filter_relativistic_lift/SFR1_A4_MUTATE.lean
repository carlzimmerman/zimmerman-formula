/- SFR1 addendum A4: form B's G4 row on galaxies in an external field; word logic on integer-scaled numbers.
rho_tau min in units of 1e-35 s^-2 (sfr1_a4.out uniform field; sfr1_a4_ext.out host tide), Theta on in the lobe?
(q < 0 there, so Theta = f''(q) = 0). Adopts nothing; no word of form B changes. kappa = 1/2, 5.41, L*, ell FITTED. -/
namespace SFR1_A4_MUTATE
def uniform : List (Int × Bool) := [(38, false), (24, false), (-732, true), (37, false), (-103, false), (-7323, false), (38, false), (19, false), (-973, false), (36, false), (-187, false), (-9729, false)]
def hosted : List (Int × Bool) := [(38, false), (31, false), (-362, false), (37, false), (-32, false), (-3618, false), (38, false), (29, false), (-481, false), (37, false), (-93, false), (-4807, false)]
def word (cs : List (Int × Bool)) : String :=
  if cs.all (fun c => decide (c.1 >= 0)) then "G8 FLAG CLEARED"
  else if cs.any (fun c => decide (c.1 < 0) && c.2) then "G8 FLAG STANDS: NEGATIVE CHARGE, UNBOUNDED"
  else "G8 FLAG STANDS, BOUNDED"
theorem uniform_word : word uniform = "G8 FLAG STANDS, BOUNDED" := by decide
theorem hosted_word : word hosted = "G8 FLAG STANDS, BOUNDED" := by decide
end SFR1_A4_MUTATE
