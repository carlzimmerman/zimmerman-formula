**NOT WANTED BY THE WHOLE DISC, AND NO EQUATION GIVES IT.** Beyond two disc lengths a round extra pull fits set A better than the round relation (+17.5, size 1.09 +- 0.28), but only +4.0 is left without the three best galaxies; inside it loses 21.4.
No local medium with the one constant a0 is round around a disc: under the assumptions of section 2 the only stress that works is AQUAL's own, which is the flattened field.

# E7: a real medium whose extra pull is round
2026-12-21. Set A only; every score is in `../parts/trials_E7.tsv`. Information only, no gate word moves, kappa = 1/2 FITTED, footings never pooled, not blind. "Round relation" = baseline; "round extra" = this lane's shape.

## 1. Scores (gain in -2 ln L over the round relation; positive = better)
| tried | constants | clean | clean inside | beyond | size beyond |
|---|---|---|---|---|---|
| round extra, shared shape (`s39_round.py`) | a0 | -10.4 | -9.7 | +16.5 | 1.03 +- 0.29 |
| same, gas only | a0 | +7.7 | +0.5 | +15.9 | 1.02 +- 0.31 |
| same, stars only | a0 | -20.1 | -10.2 | -3.9 | -0.83 +- 1.04 |
| all pull round | a0 | -78.8 | -54.8 | +3.5 | 0.52 +- 0.19 |
| round extra, SHO23's mass model | a0 | -21.7 | -21.4 | +17.5 | 1.09 +- 0.28 |
| medium on equipotentials, self-consistent | a0, mass of each shell by hand | -9.1 | -12.8 | +17.2 | 1.15 +- 0.29 |
| isothermal, self-consistent, edge 5.89 r_M | a0, total mass by hand | -2842 | -2018 | -822 | 0.06 +- 0.03 |
| superfluid, phonons only | a0 | -64.0 | -10.8 | -48.2 | -0.84 +- 0.26 |
| superfluid with its weight | a0, m 0.6 eV, alpha 2.51, beta 2 (published, not tuned) | -62.2 | -11.0 | -46.7 | -0.79 +- 0.24 |

- Leftover T beyond two lengths is -0.12 +- 0.25 for the round extra: it does remove the -0.91. Inside it is +1.06 +- 0.45.
- Beyond, without the best three: +4.0 (gradient 0: +3.9; a0 canonical +0.3; a0 alt +3.0). Rule 4 of the brief fails on this and on the inner zone.

**What earns the +17** (`e7_who.py`): not ripples (+1.3; smooth part alone +16.9), not the last points (+16.1 without the last two). The broad shape of an ideal disc earns -5.3 (one curve for all, GM/(Rd^2 a0) = 0.3).
The gain is in each galaxy's departure from an exponential disc (+18.4) and in the gas (+15.9 against -3.9 for stars); the gas-rich half carries +14.2. The best galaxy, UGC00731, gives 7.6.
**What costs the -21**: radii inside one disc length (clean inside, beyond 1 length: +0.3), smooth (-19.4), and the 17 galaxies whose gas pulls outwards somewhere inside (central gas holes): -18.4, against 0.0 for the other 17.
Two readings of "enclosed mass" differ by 12 there. So much of the loss, and probably the gain, hangs on how the gas mass is laid out. **Reading: more like bookkeeping than gravity; not proved.**
A cut at one length gives +16.9 on the clean sample (chosen after seeing the numbers), and -4.4 without the best three.

## 2. Which theory gives it
**(a) Balance.** Outside a point mass g_x^2 + g_x g_N = a0 g_N gives 4 pi G rho_x = -a0 g'/(a0+g).
- *p(rho): none.* At one density the law asks for a sound speed that grows as M^(1/4): at 1e5 Msun/kpc^3, 13, 24, 43, 76 and 138 km/s for 1e7 to 1e11 Msun (`e7_law.out`). A single p(rho) has one value there, whatever the central density. So the mass goes in by hand; sigma^2 = sqrt(G M a0)/2 is that.
- *p(g): the lead's formula is right.* p = (a0/4 pi G)[g - a0 ln(1 + g/a0)] balances outside a point mass with a0 alone. Repeated with sympy (`e7_stress.py`).
- *But it fails inside matter.* There rho_x gains rho_b a0/g, and a force a0 rho_b per volume is left over. Isotropic pressure cannot hold even a round galaxy's medium.

**(b) Adding shear.** P_ij = A(g) delta_ij + B(g) n_i n_j, gravity the only force.
- Round law for all spheres, matter included: B = -a0 g^2/(4 pi G (a0+g)) and A = p(g). Unique, and it is AQUAL's stress.
- Outside matter only: a general disturbance phi of a uniform field needs A' = -B/g, else phi_xz = 0. With the round law this leaves mu(g) times a constant, and the constant is 1 where gravity is Newton's. AQUAL again.
- **So no member of the family is static around a general disc and rounder than AQUAL.** Assumptions: stress a local function of the total pull only; isotropic apart from the pull's direction; static; no contact force; the round law exact.
  Not covered: a stress that also reads g_N, a second field, a density history or a length. Argued by hand and sympy; not in Lean, not reviewed.

**(c) Superfluid.** The number in this lane's task, arXiv:1507.01013 is a paper on dust grains in plasma. The right one is **arXiv:1507.01019**, opened. Its phonon pull is a field sourced by the baryons (eq. 51, 59), so it is flat like the action's.
Its weight has p ~ rho^3 (eq. 30); near the baryons rho follows the phonon pull (eq. 75), adding 0.0046 r/kpc of that pull. It is a small term that rises outwards, the wrong way. Outside a point mass the law is g_N + sqrt(a0 g_N), not x/(1+x).

**(d) Equipotentials.** A medium in balance lies on them. Flattening removes at most a quarter of the round shape beyond two lengths, so a real medium would be nearly round, if its mass were given.

**(e) Smoothing over a length well above the disc.** The extra pull collapses: -24 to -32 per cent in ln V at two lengths for 3 Rd, -61 to -89 for 10 Rd at low acceleration. It does not tend to "enclosed mass", which needs an average over angles about a chosen centre: non-local, no equation here.
With a length of one Rd it is close to the round extra beyond 2.5 Rd, but that is a length per galaxy (lane E3).

Ideal exponential disc, GM/(Rd^2 a0) = 0.3, ln V minus round relation, per cent (`e7_media.out`):
| R/Rd | 0.5 | 1 | 2 | 3 | 5 | 8 |
|---|---|---|---|---|---|---|
| action | -14.7 | -8.5 | -3.2 | -0.9 | +0.7 | +0.7 |
| round extra | +6.7 | +1.0 | -3.4 | -4.8 | -4.3 | -2.1 |
| medium on equipotentials | +5.8 | +0.9 | -3.0 | -4.3 | -4.0 | -2.0 |
| superfluid with its weight | -7.2 | -2.1 | +2.4 | +4.4 | +5.9 | +6.8 |

## 3. Health and cost of a real medium that is given the right mass
- **Collapse.** With pressure p(rho), baryons held fixed and a rigid wall, it is unstable to radial collapse once its edge passes 11.6 r_M (r_M = sqrt(GM/a0)): 141 / 129 kpc (canonical / alt) for 1e11 Msun. Lensing follows the law to about 1 Mpc, 82 / 90 r_M.
- **Amount.** Cold dark energy of 5.41 M_b is used up at 5.89 r_M: 72 / 65 kpc for 1e11, 7.2 / 6.5 kpc for 1e9. The law to 1 Mpc needs 81 / 90 M_b for 1e11. The record already has this shortfall (`../../SHO17_g0b_recount/RESULT.md`:26).
- **Light.** A real mass bends light as it pulls, so lensing equals dynamics as far as the medium reaches; beyond, the extra pull falls as 1/r^2.
- **Solar System.** One galaxy-wide medium does not gather round the Sun: safe. For the same reason a dwarf or a binary inside a larger galaxy gets no boost of its own. The superfluid claims loss of coherence near the Sun (eq. 86); the record fails it on Cassini (QX28).
- **Friction.** Speed over sound speed is sqrt(2) on a flat curve; gas drag is then stronger than for collisionless matter (arXiv:astro-ph/9810324). Collisionless estimate, 1.17 r^2 V/(G M ln L), ln L = 3: 1e10 Msun at 50 kpc sinks in about 4 Gyr.
- **Vertical pull.** At 0.1 Rd above the plane, 2.5 Rd out, K_z over Newton's: round 1.1, 1.4, 2.4, 5.7; action 2.1, 5.2, 15, 47 (GM/(Rd^2 a0) = 3, 0.3, 0.03, 0.003). Thin layers would be 1.4 to 3.2 times thicker than in the action. This is a strong test; not run here on data.
- **Milky Way column to 1.1 kpc.** Round 43.9-64.3 / 44.8-65.7, action 70.8-84.9 / 75.0-89.3 (`../../SHO24_cold_shape/RESULT.md`:64), measured 66.0 +- 4.5. DR4LIT6 has 91.3 / 94.3 for the action (`closure_2026_12_20/DR4LIT6_scan_and_mwb1_score/RESULT.md`:49). It leans to round, but on the lightest baryons round is far too low.

**Already on record:** superfluid class fails five gates (`closure_2026_11_06/QX28_superfluid_two_phase/README.md`:59); its law and lensing (`particle_path_a/PA1_phonon_sector_triage/RESULT.md`:17, 21); media are outside CNG1's no-go (`closure_2026_12_19/CNG1_conditional_nogo_scalar/CNG1_RESULT.md`:54).
Equipotential shape = SHO24's C1, "not in the action"; "round by hand" (RM-v): "No equation of the record gives it" (SHO24 section 1).

## 4. Shared tools
1. `s39_ord.height` balances the gas layer with (Vc^2 - Vb^2)/R^2, the vertical pull of a ROUND extra. In the action's field layers are thinner. With half the thickness the action does worse, not better (beyond: 60 behind instead of 51), so the table's verdict stands.
2. `s39_round.menc` exceeds the enclosed mass of SHO23's model by a median 31 per cent inside 0.5 Rd (flat rings against spheres in a thick disc); within 1 per cent beyond 1 Rd. Inner scores of this shape depend on it.
3. The task text of this lane cites arXiv:1507.01013; it should be 1507.01019.

## 5. What would change the verdict
A gain beyond two lengths that survives without UGC00731, UGC02259 and DDO170; measured gas-layer thickness in low-acceleration discs; or a stress that reads a second vector, with an action.

Rerun, from this folder: `python3 e7_step1.py`, `e7_menc_check.py`, `e7_law.py`, `e7_stress.py`, `e7_media.py`, `e7_vertical.py`, `e7_last.py`, `e7_who.py 1` to `4`, and `bash run.sh`. Each `.out` has the numbers.
