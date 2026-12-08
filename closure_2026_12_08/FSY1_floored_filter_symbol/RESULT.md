# FSY1 result: a floored filter symbol, Mars line against growth line

Criteria: `FSY1_CRITERIA.md`, committed alone in 5241f13005. Departures D1-D2: `DEPARTURES.md`, committed alone in
7a286d5414, before any script or number. Opened on Carl's words "Yes, freeze it" and "Yes, run FSY1". Information only:
adopts nothing, changes no gate word (G8 stays as recorded). kappa = 1/2, 5.41 and ell FITTED. Footings never pooled.

## 1. Words

| | canonical | alt |
|---|---|---|
| frozen word, as computed | A FLOOR WINDOW EXISTS (eta 7.2e-5 to 1.9e-3) | A FLOOR WINDOW EXISTS (same) |
| **status of the frozen word** | **WITHDRAWN**: the frozen planet measure is wrong (section 2) | **WITHDRAWN** |
| **post hoc reading (labelled; no word)** | **NO FLOOR WINDOW**: planets allow eta <= 5.2e-6, growth needs >= 7.2e-5, short by 1.14 dex | **NO FLOOR WINDOW**: eta <= 3.7e-6 against >= 7.2e-5, short by 1.29 dex |

**The simple floor does not work.** A floor large enough to keep the clock mode's growth under 10 e-folds across
the Sun's band puts a constant force of about eta a0 on the planets. That is 5-6 times Mars's line on canonical and
6.5 times on alt. The handoff's paper estimate (eta below about 1.5e-5 / 1.2e-5 from Mars) was right in scaling. With
SFA1's own Gaussian term already using 0.53 / 0.65 of Mars's line, the true allowance is tighter still.

## 2. Why the frozen word is withdrawn

The criteria (section 3, M_P) split F m F phi into four brackets weighted (1-eta)^2, eta(1-eta), eta(1-eta) and
eta^2. That split treats the phantom m as a **linear** operator. It is not. SFA1's phantom is the nonlinear
functional Phi_ph[g] = (nu(|g|/a0) - 1) g of the inner field.

With a floor, the inner field at the planets is about eta g_Sun. For any eta above about 1e-7 that is still far
above a0, so the phantom there saturates at a0, not at eta^2 a0 as the linear split has it. The outer filter's eta
piece then hands the planets eta a0, a term linear in eta that the frozen split misses. The frozen split scaled
the floor's effect as eta^2 and so opened a window that is not there.

The mistake was mine, in the criteria. It was found after the frozen numbers were seen, so the corrected reading is
post hoc and carries no word. It is stated beside the withdrawn word, not in place of it.

## 3. Post hoc computation (`fsy1_posthoc.py`, `fsy1_posthoc.out`)

The anomaly at each planet is:

eta x <(nu(|g_in|/a0) - 1) g_in . r^> + (1 - eta)^2 x [SFA1's GA term],

with g_in = eta g_Sun + g_e (2.32e-10 m/s^2 at every angle), averaged over angle with 200-point Gauss-Legendre.

- The Gaussian-smoothed Sun's own field inside ell is dropped (about (r/ell)^3 of g_Sun).
- The (1 - eta) G piece is taken at its eta = 0 value, SFA1's GA term.

Every piece points inward, so this is a lower bound on the anomaly and **an upper bound on the eta the planets allow**.
More exact treatment can only shrink eta_P, which widens the gap.

| footing | eta | Earth | Mars | Saturn (fraction of line) |
|---|---|---|---|---|
| canonical | 1e-7 | 0.058 | 0.538 | 0.681 |
| canonical | 5.18e-6 (largest passing) | 0.113 | 0.878 | 0.730 |
| canonical | 7.20e-5 (smallest healthy) | 0.840 | **5.34** | **1.64** |
| alt | 1e-7 | 0.071 | 0.657 | 0.832 |
| alt | 3.73e-6 (largest passing) | 0.118 | 0.950 | 0.865 |
| alt | 7.20e-5 (smallest healthy) | **1.02** | **6.46** | **1.98** |

## 4. Frozen measures, as computed (`fsy1.out`)

- **D1 (sympy, departure D1): PASS.** On all four law-keeping branches of A2's class, kinetic = F^2 k^2 w and the
  static law is SFA1's. At F = 1 it is the unfiltered k^2 w. With the background charge fixed,
  omega^2 = rho~ / (w F(k)^2). No symbol that keeps SFA1's law does better than its own floor.
- **Growth (M_H):** gain = (sqrt(|rho~|/w) / eta) x 2 r_band / 370 km/s, from A2's recorded band (29.7 kAU,
  1.093 / 1.111 Myr). The gain is at most 10 for eta >= 7.2e-5 on both footings (eta_H). At 300 / 450 km/s and at
  chord r_band, the gains are in `fsy1.json`.
- **Planet brackets** (frozen split; signed, inward; m/s^2, canonical at Mars):
  - GmG 7.5e-16 (SFA1's GA);
  - Gm 1.8e-15;
  - mG 2.1e-15;
  - m 9.36e-11 (= a0, the unfiltered law).

  The two cross brackets are small because the external field dominates inside the smoothed core. The frozen
  split put the large bracket only in eta^2, which is where it goes wrong.

## 5. Controls

| control | result |
|---|---|
| D1 | PASS |
| K0 (SFA1's seven pins) | PASS |
| K1 (eta 0 = SFA1's GA at 6.978 kAU) | PASS both footings, to the printed digit (0.0570 / 0.5340 / 0.6811; 0.0697 / 0.6521 / 0.8317) |
| K2 (eta 1 = analytic a0 y (nu - 1), departure D2) | PASS: 9.3603e-11 / 1.1312e-10 at all three planets |
| K3 (A2's growth time) | PASS (1.0929 / 1.1106 Myr) |
| MUTATE (no 1/eta) | reads A FLOOR WINDOW EXISTS on both footings, as required. It cannot discriminate here, because the frozen word already read that |
| Lean | `FSY1.lean` exit 0 (the frozen as-computed codes and the post hoc readings); `FSY1_MUTATE.lean` exit 1 |

**Not run:** the information member with the P2 floor (criteria section 3). SFA1's sliced operators carry only the
Gaussian and Y1 kernels. The post hoc mechanism (eta a0 from the floor's identity piece) does not depend on the
kernel's shape.

## 6. What it means

- The handoff's simplest candidate, a constant floor under the Gaussian symbol, is closed. Its identity piece
  re-admits the unfiltered law's saturated a0 at the planets, in proportion to eta.
- A viable symbol has to make the high-k limit of the **potential and kinetic operators together**, as the handoff
  asked, so that the planets do not see the identity piece while the clock's kinetic term stays bounded. That is
  outside A2's law-keeping class: D1 shows that inside it the rate is tied to 1/F. No such action is on the record.
- G8 and every gate word stay as they were.

## 7. Files

`FSY1_CRITERIA.md`, `DEPARTURES.md`, `fsy1.py`, `fsy1.json` / `.out`, `run_fsy1.txt`, `fsy1_MUTATE.json` / `.out`,
`run_fsy1_MUTATE.txt`, `fsy1_posthoc.py`, `fsy1_posthoc.json` / `.out`, `fsy1_lean.py`, `FSY1.lean`,
`FSY1_MUTATE.lean` and their `.out` exit records.
