# NWT10 CANDIDATES (committed alone, before any script or graded number)

Rules: `../FROZEN_CRITERIA_NWT8_17.md`, `../AMENDMENT_NWT8_17_A1.md`. Information only; adopts nothing. kappa = 1/2, 5.41 and L* FITTED.
Footings canonical 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. Not used and not repeated: NWT2, MBF.

## 0. Record check

Searched for: gyroscopic, non-passive, active medium, negative-energy mode, Bondi-Hoyle, gravitational focusing, cosmic rotation, spin
parameter. The question is not answered on record. Nearest: NWT1 (passive bound), NWT1R section 2 (stable gyroscopic example, 2.0 to 8.7
x the bound, "rising without limit towards marginal stability"), CFG347 and CFG944 (gyroscopic terms inside particular actions), NOGO1 and SWE1 (supply
59.49 / 59.50 M_b). Not ALREADY DONE.

## 1. Hand work done before this file (disclosed, not blind)

Notation of NWT1: chi = sum s_i/(O_i^2 - w^2), sum s_i = S (f-sum), band W0 = l w/r, gain R = (1-eps) chi(0) W0^2/(2S). Passive: R <= 1.

- **T1.** With the band average of NWT1, R <= 1 + N/S, N = total negative weight ABOVE W0. So N/S >= R - 1.
- **T2.** Medium with positive kinetic energy and equation q'' = -K q + B q', B antisymmetric with norm b (b = 2 x rotation rate for a
  rotating frame; for steady flow it is 2 u.grad). A mode of negative weight has O < b/2. So **if b/2 <= W0 there is no gain at all.**
- **T3.** For b/2 > W0 there is no finite limit from b alone that I expect to find: the three-coordinate family of NWT1R gives
  R near k/(12 W0^2), k <= b^2/5, rising as (b/W0)^2, at a price: tuning to about 1/(2R).
- **T4.** A rotation held by the medium's own gravity has O_rot^2 <= (4 pi G/3) rho_mean(<r). With T2 a gain then needs
  rho >= 3 W0^2/(4 pi G), which is at least as much as the passive bound asks unless (1-eps)(nu-1) > 6.
- **T5 (non-linear, any conserved medium, active or not).** Uniform at the start, every element's speed <= v < w in the medium's frame. The time an
  element spends inside the moving ball of radius r is at most 2r/(w-v), and only elements that start within r + vT of the track can
  enter. So the time-averaged mass obeys <M> T <= [2r/(w-v)] rho [pi (r+vT)^2 wT + (4/3) pi (r+vT)^3].
- **T6 (momentum).** A body that takes up a halo M_x from a medium at rest, with no other source of momentum, slows by 1 + M_x/M_b = nu.
- Rough sizes: W0 at 30 kpc, 100 km/s is about 95 H0; tube radius for T5 about 4 Mpc at log M_b 10.45.

## 2. Steps

- **S1** T1 to T4: proof, plus numerical checks (random stable gyroscopic systems; the NWT1R family optimised over its parameters; a
  search with five coordinates). Print the gain against b/(2 W0).
- **S2** What the medium must hold: rate, flow speed, energy per mass, its own weight (u^2/c^2), what holds it in place, tuning.
- **S3** Drivers, each against the needed rate b/2 >= W0, l = 2 (primary) and the kindest reading (rate counted (l+1) times): D1 cosmic rotation (CMB limit
  omega/H0 < 7.6e-10, from memory, PROVISIONAL; also the loosest one, omega = H0); D2 halo spin (lambda 0.035, and 0.1 as an extreme); D3 large-scale
  flow and shear (about H0); D4 gravitomagnetic turning by the galaxy; D5 random or eddying motion of the medium itself at speed u, against
  the clustering line "own power at k = 10 per Mpc, z = 3 not suppressed" (NWT4's row) by the Jeans length; D6 rotation held by the
  medium's own weight at the mean density (T4). D7, micro-gyroscopes built into the medium, has no known source; it is listed, not graded.
- **S4** Non-linear: N1 free through-flow (focusing by the law's own potential, taken out to 3 Mpc): largest mass inside r against M_x(r).
  N2 pressure-held through-flow from the mean density: needs signal speed > w, the clustering line of D5, and a mass out to where it meets
  the mean density below the supply 59.5 M_b. N3 any medium: T5's least element speed, as a static estimate over 13.8 Gyr and a
  generous comoving one from the big bang (constant w). N4 a halo that came along: outside "medium at the mean density"; T6 and the
  passive bound at the halo's own density are printed for information.
- **S5** Word.

## 3. Grid and controls

NWT1's grid: log M_b 9.4, 10.45, 11.5; r 10, 30, 100 kpc; w 100, 200, 600 km/s; l = 2; eps 0.1 (0.5 printed); cosmic mean 5.41 x 0.0224
(h-free). PRIMARY cells: r = 30 kpc. Controls: C1 NWT1's shortfall table reproduced from `nwt1.json`-independent code to 5 % (local
formula and l = 2 shell); C2 NWT1R's six best ratios reproduced; C3 a passive system (K > 0) never passes R = 1; C4 T5 against a direct particle
sum for a toy flow; C5 Newtonian focusing b^2 = r^2 (1 + v_esc^2/w^2).

## 4. Word rule (per footing)

- **ESCAPE CLOSED** if at every primary cell: every graded driver D1 to D6 fails (rate below W0, hence no gain by T2; or it breaks the
  clustering line), AND N1 and N2 both fail. Scope that must be printed with the word: closed for these drivers, not a theorem for every
  non-passive medium; D7 and what N3 leaves open are named.
- **ESCAPE OPEN** if any graded driver gives the needed gain without breaking a line, or N1 or N2 passes at any primary cell.
- A hand-made stable medium with the needed gain but no source is printed as MATHEMATICALLY OPEN beside the word; it does not make the word OPEN.
- **NOT EVALUABLE** if a control fails.

MUTATE: multiply the cosmic mean density by 1e6 in S3 and S4 (a medium dense enough); must exit 1 and change the word.
Breaker of my own favourite (CLOSED): search for a named driver or a non-linear flow that passes; the kindest readings above are used
for that. Expected: CLOSED 0.75 (frozen parent file).

Termination line: NWT10; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
