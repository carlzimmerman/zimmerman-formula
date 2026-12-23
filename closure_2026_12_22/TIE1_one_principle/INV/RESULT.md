# INV: MISS (canonical) / MISS (alt). Fifteen new-sounding reasons were tried; none ties a0 to the energy of empty space

2026-12-22. Route INV of TIE1. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* stay FITTED. Footings are never pooled. **Not blind**: the wanted size was known and most numbers were roughed out by hand while choosing (`PLAN.md`). Not reviewed.

## What was done

All 887 rows of the register were read by mechanism. Fifteen candidates from different parts of physics went into the plan. Twelve were dropped there with a reason each, one of them (space at its melting point, 16 pi) because it is row K862 already. Three were worked out.

| worked route | the reason in one sentence | kappa canonical / alt | word |
|---|---|---|---|
| CRIT | Empty space sits at a continuous change of phase, so all details are forgotten and only the class is left | 8.68 / 7.19 | MISS / MISS |
| HOLES | New vacuum grows from random seeds until what is left of the old one no longer hangs together | 0.364 / 0.302 | VOID / VOID, though the number lands |
| LUMPS | Pull arrives in whole counts at random times, and a body feels the root mean square | 4.34 / 3.59 | MISS / MISS |

In alt the vacuum energy is the dark part only, 0.685 of the critical density.

## 1. CRIT: universal ratios of a phase change

Near a continuous change of phase, energy x softness / order^2 is one pure number per class. Set order = a0/(4 pi G), softness = 1/(4 pi G), energy = rho c^2. Then kappa^2 = 4 pi/R, and hbar and heat drop out. The sky needs R of about 60 on both footings; 1/2 needs 50.3 / 34.4.

| class | R | kappa canonical / alt |
|---|---|---|
| **third power (main): the only one here with the deep law's exponent** | 1/6 | 8.68 / 7.19 |
| fourth power, ordered / disordered softness | 1/8, 1/4 | 10.0, 7.09 / 8.30, 5.87 |
| Ising, ordered / disordered | 0.122, 0.578 | 10.2, 4.66 / 8.42, 3.86 |
| XY, disordered | 4.0 | 1.77 / 1.47 |
| Heisenberg, disordered | 0.37 | 5.85 / 4.84 |

Amplitudes from Pelissetto and Vicari, tables 2, 11, 27 and the XY table (https://arxiv.org/abs/cond-mat/0012164; tables read in the PDF, not the whole text). R is my conversion of their R_c and U_0; errors not carried through.

Why it fails, beyond the number:
1. **The law picks its own class.** Weak pulls obey b = g^2/a0, so the answer goes as the drive to the power 1/2. Only the plain third-power class does that. Ising has 1/4.8. So there is no freedom left, and that class gives 8.68.
2. **At the change of phase the law is there, but the energy is not.** The energy falls as the third power of the distance r from it. If the deep law holds down to 0.03 a0, then r < 0.03 and kappa > 1,600.
3. **A constant can be added.** Only the part that is not smooth is universal. Gravity weighs the smooth part too.
4. R near 60 occurs where that part becomes smooth (an XY-like class with |alpha| near 0.001). There "universal" loses its meaning.

This closes amplitude ratios of this kind for the classes listed. It is not a theorem for every class.

## 2. HOLES: the share that just stops hanging together

Premises: the old phase is hot light with the same energy density as the new vacuum, and a0^2 = 4 pi G P (premise of MGE1). Overlapping equal balls leave connected gaps until 3.17 +- 0.04 per cent is left (https://arxiv.org/abs/1208.0328, seen in a search summary only; another value quoted there is 3.01).
- Main: kappa = 0.364 / 0.302, 1.7 errors low on both. With 3.01: 0.355 / 0.294. With a stiff old phase: 0.631 / 0.522, outside.

This is no near-win. The two choices were made knowing the target, and one simple number in seven lands there.
- **It does not last.** The old phase thins as space grows, so a0 would be 4 times larger at redshift 1. The share is also a passing moment, not a resting state.
- If something feeds it, w = -0.958. By FDE1's table that is still allowed on canonical, close to the line. Nothing here feeds it.
- Equal energy density is a guess with no reason. Left free, the route is a TRADE.
- Nothing forbids a constant.
- At the threshold the gaps have every size, so a0 should differ from place to place. Not computed.

## 3. LUMPS: noise of whole counts

If pull comes in counts of size a0 with mean b/a0, the mean square is b^2 + a0 b. This gives **both** limits of a galaxy law with nothing put in, but it is not form B: it lies up to 13 per cent below it near b = 0.3 to 1 a0.
- **Number.** A count needs a target area and a lump mass. Taking both from the vacuum inside the horizon length gives 4.34 / 3.59. The measured size needs lumps 565 / 386 Mpc across.
- **Time.** One lump takes 1.8 / 1.3 Gyr to pass. A galaxy has 0.2 Gyr.
- **Shaking.** At b = 0.03 a0 a body would feel nothing for 97 per cent of the counts, then a kick of a0. Stars do not move like that.

## Gates

| | P0 reason | P1 names all four | P2 no constant | P3 number | P4 time | P5 no harm | P6 past | P7 test |
|---|---|---|---|---|---|---|---|---|
| CRIT | pass | pass | **fail** | **fail** | not decided | not decided | not decided | fail |
| HOLES | pass | pass, with MGE1's premise | **fail** | in the window, not blind | not decided | not decided (w near its limit) | **fail** | pass: w = -0.958 if fed |
| LUMPS | fail: no reason for root mean square | pass | **fail** | **fail** | **fail** | **fail** | not decided | fail |

## What came closest, and what it lacks

**CRIT has the best reason; HOLES has the best number. Neither has both.** CRIT's missing piece is a phase change that keeps its energy while the softness is lost: a jump rather than a smooth change. A jump has no universal numbers, so the reason goes with it.

All three fail P2. A rule that forbids a constant is the harder half of the question, not the number.

**A pattern.** When the vacuum's whole energy is the energy of the order that also makes the law, kappa came out between 1.8 and 10 in every case tried. The sky needs an energy about 60 times larger than order^2/softness. So most of the energy of empty space would have nothing to do with the law. That is a list of cases, not a proof.

**A remark, not a result.** If the vacuum can spend on a pull no more than it holds, the law ends at a pull g_end with a0 x g_end = 4 pi G rho c^2. That is 50 / 34 a0, round the Sun about 1,120 / 1,230 AU. It links the law's end to a0 but does not fix kappa: TRADE (near K045, K040). A reason for g_end from elsewhere would be needed.

## Every value of kappa tried (canonical / alt)

- In the program, 14: the seven of CRIT; HOLES 0.364, 0.631, 0.355, 0.615 / 0.302, 0.522, 0.294, 0.509; LUMPS 4.34 / 3.59; GLASS 4.06 / 3.36; FALL 3.54 / 2.93.
- By hand while choosing, 9, all dropped (value with the full density; alt x 0.83): space tears at a strain of 1/(2 pi), 0.564; heat pressure between two plates, 0.548 and 0.775; free energy per correlation ball (Ising), 1.15; 1/120 as a share of Lambda, 0.458; a gas ball at its collapse edge, 5.03; mass of the horizon in the deep law, 5.79; melting 0.5 and 0.537 (K862).
- Four of these 23 lie within 2 errors on canonical apart from melting. None is evidence.

## Not checked

- No covariant action for any of the three. No independent review.
- The classes in CRIT are the five best known; the energies of the glass (GLASS) are from memory.
- Row K862 was read in the register, not its page.
- "New" means: no such mechanism found in the register or in a word search of the closure folders of 20 to 22 December. The web was not searched for it.

## Files
`PLAN.md`; `inv.py`, `inv.out` (exit 0); `inv_MUTATE.out` (third power swapped for fourth, noise removed; fails three checks, exit 1).

Termination line: TIE1 INV; information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
