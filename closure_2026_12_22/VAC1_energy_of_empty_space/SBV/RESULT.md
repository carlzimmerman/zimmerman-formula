# SBV: **TRADE** on canonical, **TRADE** on alt (at balance instead of the edge: MISS on both)

2026-12-22. Premises: `PREMISES.md`, written before the program, not blind. Not reviewed. kappa = 1/2 stays FITTED. Footings are never pooled.

## Verdict

At its edge a self-bound vacuum can weigh positive. But there the ratio is free, a constant can be added, and it does not last. At balance a reason fixes the ratio, and kappa is 3.5. No version survives.

## 1. The sign

**A substance with a rest frame: no.**
- Energy plus pressure is mu n + T s, and w = -1 needs that to vanish. Self-bound at rest means p = 0: it weighs like dust.
- Stretched, it has tension. If its number is kept and sound is not faster than light, 1 + w >= 2/(1 + a^6), a = the stretch in size from balance.
- With cold power-law forces (attraction n^a, repulsion n^b, b > a > 1) it breaks before a stretch of e^(1/3) = 1.40. So **w stays above -0.76**. Excluded: dark energy needs w near -1, and the expansion has sped up over a stretch of about 1.63.

**A vacuum in Volovik's sense: yes.** Its density looks the same to every observer. What weighs is e - q e' = -p, and w = -1 exactly.
- At balance it weighs nothing. At its critical point it weighs **negative**, as does any medium stable at all lower densities.
- Only the stretched side of the edge weighs positive.

**But then it cannot be the galaxy medium.** What has p = -rho feels no pull. MGE1's heat needs a second component, at FDE1's price.

## 2. The number

| case | P/(rho c^2) | kappa canonical | kappa alt |
|---|---|---|---|
| cold edge, repulsion in place of heat: a/(b - a) | 4 (droplet), 2 (three-body), 1 (6-12) | 7.09, 5.01, 3.54 | 5.87, 4.15, 2.93 |
| edge with heat, fixed powers; van der Waals too | **every value above 0** | free | free |

At fixed powers one number is left, heat against binding. It is kappa renamed; 0.6 is reached as easily as 1/2. Without heat, 1/2 needs b/a = 51.3, and MGE1's shape is lost.

## 3. Three repairs

1. **Critical point**, to fix the temperature. Breaks: the weight is negative.
2. **Make MGE1's edge and the substance's own edge one.** They agree exactly if the attraction has gravity's strength and the range kT/(m a0). Breaks: the pressure is +nkT/2, so the weight is negative. By size alone kappa = 5.01 / 4.15.
3. **Balance instead of the edge.** The vacuum's tension holds the heat pressure: rho_vac = P for every interaction (Klinkhamer and Volovik, Eq. 38 to 40). **kappa = sqrt(4 pi) = 3.54 / 2.93, both 58 errors high.** If the bound direction does not push: 4.34 / 3.59. In a closed static space (Volovik, Eq. 7.5): 1.90 to 2.51 / 1.57 to 2.08. All MISS. Zero total pressure also means no speeding up.

## 4. Would it stay at the edge?

- **A partial reason.** Stability and causality give 0 <= stiffness <= (1 + w) rho. This bounds a difference, not the heat, so the ratio stays free.
- **Against.** At the edge nothing hinders holes from opening, and empty space lies lower. Standing off costs a free number. Volovik's vacuum relaxes to balance, not to the edge.

## 5. Walls

| wall | result |
|---|---|
| 1 c | enters through the energy density |
| 2 pi | cold edge and even balance: kappa^2 = 4 pi x rational for rational powers, never exactly 1/2 |
| 3 Planck | absent when written in pressures; the temperature stays free |
| 4 constant | **fails at the edge**: it moves the weight one for one and leaves the edge in place. Passed only at balance |
| 5 time, 6 price | not passed; MGE1 and FDE1 stand |
| 7 chance | no number in the window |
| 8 data | rest frame fails on w; balance fails on the expansion |

Sound: zero at the cold edge. Hot van der Waals with heat capacity c per piece needs 1 + w >= 2/c there (0.67 for c = 3), else sound passes light.

**Independent prediction.** Rest frame: w > -0.76, ruled out. Volovik's sense: w = -1, decay at once.

## 6. What would change the word

A reason, without kappa in it, that fixes heat against attraction at about 0.004 (droplet powers), and something that forbids an added constant away from balance. What cancels it drives the medium to balance.

## 7. Checks

- `sbv.py` passes; its control (wrong pressure) exits 1.
- `SBV.lean`: 14 theorems, 10 altered copies proved false, standard axioms. They certify algebra, not the medium. Barrier and van der Waals are not in Lean. That heat does not widen the 1.40 is only a numerical scan.
- **Numbers tried:** 9 kappa values per footing, 3 more ratios by hand (8/9, 1/2; a slab, a0^2 = 8 pi G P). None in the window.

**Read, through a page reader:** https://arxiv.org/abs/0711.3170, https://arxiv.org/abs/gr-qc/0405012, https://arxiv.org/abs/1506.08419.
**Nearest rows:** K872 (same ratio, free), K225, K285, K744 (self-bound lattice weighs as dust), K862, K865, K871, K873, K874. KDL1's C6 already has 3.545 and 4.342.

---

## Corrections after review, 2026-12-22

The text above stays as handed in. Where the two differ, this section rules. Review: `../REVIEW_A/REVIEW.md`. Verdict: UPHELD WITH CORRECTIONS.

1. **The last sentence of section 6 is too strong.** What cancels an added constant drives the vacuum to balance in Volovik's case, not in every case. Sequestering cancels it without balance; what it leaves has the wrong sign for an ordinary medium. IND proves in Lean that a third kind of rule exists (`third_kind`).
2. **The first reason why balance fails is the expansion**, not the number: at balance the total pressure is zero, so nothing speeds the expansion up, whatever kappa is.
3. Balance shared by several sectors is a TRADE: kappa^2 = 4 pi f, and 1/2 needs a share f = 0.020.
4. The closed static space is a TRADE, not a MISS: the source's equation 7.5 allows kappa from 0 to 2.51.
5. "A substance with a rest frame: no" was shown for fluids with power-law forces only. A rigid medium can be stable at w = -0.95, with a free stiffness (TRADE).
