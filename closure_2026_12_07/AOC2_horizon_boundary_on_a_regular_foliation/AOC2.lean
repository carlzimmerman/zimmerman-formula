/-
AOC2: the like-for-like horizon outputs lie outside the band. kappa_can^2 = (8 pi/3)/h^2, band top 0.607^2 = 0.368449.
pi in (31415/10000, 31416/10000). Integers only; decide only; no sorry, no axiom. Adopts nothing.
h = 1 (temperature, Euclidean period, horizon distance, Wien peak, like for like): kappa_can^2 = 8 pi / 3.
h = sqrt 3 (Nariai, Newtonian acceleration at its own horizon): kappa_can^2 = 8 pi / 9.
h = pi/2 (proper distance to the horizon): kappa_can^2 = 32 / (3 pi).
-/
namespace AOC2
theorem h_one_out : 8 * 31415 * 1000000 > 3 * 10000 * 368449 := by decide
theorem h_sqrt3_out : 8 * 31415 * 1000000 > 9 * 10000 * 368449 := by decide
theorem h_halfpi_out : 32 * 10000 * 1000000 > 3 * 31416 * 368449 := by decide
end AOC2
