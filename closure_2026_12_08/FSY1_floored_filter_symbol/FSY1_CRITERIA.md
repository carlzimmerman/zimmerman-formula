# FSY1 frozen criteria: a floored filter symbol, Mars line against growth line

Written 2026-12-08, before any FSY1 script or number. Committed alone. Opened on Carl's words "Yes, freeze it", in
answer to freezing the filter-symbol lane named in the theory handoff of 2026-12-08: "replace the vanishing Gaussian
symbol by F_eta(k) = eta + (1 - eta) exp(-ell^2 k^2 / 2)".

Information only: adopts nothing, changes no gate word (G8 stays as recorded). kappa = 1/2, 5.41 and ell FITTED.
Footings never pooled. No particle is used. No new fetch.

**Not blind.** Read before writing:
- SFR1 RESULT, RESULT_A2_A3, RESULT_A5 and `sfr1_a2.py` / `sfr1_a2.out`;
- SFA1 RESULT and its A1 RESULT (the GA member reads Mars 0.534 / 0.652 of the line and Saturn 0.681 / 0.832 at
  6.978 kAU);
- the handoff's paper estimates: eta below about 1.5e-5 / 1.2e-5 from Mars, if the floor's inner force is eta a0, and
  "amplification by 1/eta" for the growth rate.

My own guess is in section 8.

## 1. Question

SFR1 found that the Gaussian filter, placed in W (the only placement that keeps SFA1's law, A2), makes the clock
mode's growth rate in the negative-charge band unbounded: the rate goes as 1/F(k). A floor eta keeps F >= eta, so the
rate is bounded. But the floor also lets part of the unfiltered law back in at small scales, and the planets feel
that.

**Is there an eta that meets the planetary lines (Mars, Saturn, Earth) and A5's 10 e-fold growth line at the same
time, on each footing?**

## 2. D1: the constraint, derived (sympy)

`closure_2026_12_08/SFR1_filter_relativistic_lift/sfr1_a2.py`'s `analyse` is used unchanged; it is read and executed
after a sha256 check, with no output files written. On A2's law-keeping branch (F_A = +-1, F_W = F F_C), compute the
pencil ratio Pi / kinetic, symbolically, as a function of F, and show it carries the factor 1 / F^2. That means the
growth rate is the unfiltered rate times 1/F, with the charge read through the same symbol: a theorem for every symbol
in A2's class that keeps SFA1's law exactly.

The script prints the expression. **D1 PASS** if the factor is exactly 1/F^2. Otherwise the lane stops: the
section 3 health measure assumes it, and every word reads NOT EVALUABLE (D1).

## 3. The member and its two measures

**Member (primary).**
- Symbol: F_eta(k) = eta + (1 - eta) G(k), with G SFA1's Gaussian kernel, in SFA1's symmetric placement:
  Phi = phi_N + F m F phi_N.
- Length: ell = 6.978 kAU on both footings (RGT2's common length).
- Information: SFA1's A1b points (6.732 kAU canonical, 7.105 kAU alt), and the P2 floor
  F = eta + (1 - eta)(1 + k^2 ell^2 / 2)^-2 at 6.978 kAU, with the same measures.
- eta grid: log-spaced, 7 points per decade from 1e-7 to 1e-1, plus eta = 0 and eta = 1.

**M_P (planets), exact decomposition.**

F m F phi = (1 - eta)^2 [G m G phi] + eta (1 - eta) [G m phi + m G phi] + eta^2 [m phi].

- Each bracket is computed with SFA1's own operators, from `sfa1.py`, imported or text-sliced unchanged after a
  sha256 check, on SFA1's grid, with the Sun in the 2.32e-10 m/s^2 external field exactly as SFA1 graded G3.
- The anomalous radial acceleration at Earth, Mars and Saturn is the eta-weighted sum of the bracket accelerations,
  over the lines Earth 8.6e-15, Mars 1.40e-15 and Saturn 6.9e-15 m/s^2 (TWR1's PLAN, as `sfa1.py` carries it).
- **PLANETS PASS at eta** if all three ratios are <= 1.
- eta_P is the largest grid eta that passes, and every grid eta below it must pass too. If the passing set is not an
  interval, the result says so and the words use the set itself.

**M_H (growth).** The worst growth rate is the unfiltered band rate divided by min_k F = eta:

Gamma_max = sqrt(|rho~_min| / w) / eta.

- rho~_min, w and the band radius r_band are taken from `sfr1_a2.json`'s recorded numbers at the same ell and
  footing. The O(eta) change of the charge itself is neglected; its size is printed as eta times the recorded charge.
- Gain e = Gamma_max L / v, with:
  - L = 2 r_band, A5's longest-chord convention;
  - v = 370 km/s, the Sun's speed relative to the cosmic frame, A3's choice.
- **GROWTH PASSES at eta** if e <= 10 (A5's line).
- eta_H is the smallest grid eta that passes.
- Information: the same gain at v = 300 km/s and 450 km/s, and at L = r_band.

## 4. Words, per footing (primary member, ell 6.978 kAU)

| word | condition |
|---|---|
| **A FLOOR WINDOW EXISTS** | some grid eta passes PLANETS and GROWTH; the window [eta_H, eta_P] is printed |
| **NO FLOOR WINDOW** | no grid eta passes both; the shortfall log10(eta_H / eta_P) is printed |
| **NOT EVALUABLE** | D1 or a control fails |

Beside the word, as information:
- the anomalous acceleration's power law in eta at small eta (fitted slope of log ratio against log eta over the
  three smallest nonzero grid points that are above round-off);
- the eta at which each bracket dominates.

## 5. Controls

- **K1 (eta = 0 is SFA1).** At eta = 0 the planet ratios equal SFA1's recorded GA values at 6.978 kAU
  (`sfa1_a1.json`) within 1 % on both footings. If K1 fails, the import is wrong and every word reads NOT EVALUABLE.
- **K2 (eta = 1 is the unfiltered law).** At eta = 1 the planet ratios equal the unscreened law's values on the
  record within 5 %. The script names the record file it compares with, before reading the number.
- **K3 (growth at eta = 1).** The growth time 1 / Gamma_max equals A2's recorded bounded time (1.09 / 1.11 Myr at
  6.978 kAU) within 1 %.
- **MUTATE.** Drop the 1/eta in M_H (the unfiltered rate everywhere). GROWTH then passes at every eta, so the word
  must become A FLOOR WINDOW EXISTS wherever PLANETS passes anywhere on the grid. If it does not, the mutant has not
  bitten and the result says so.
- **Lean.** `FSY1.lean` re-derives each footing's word with decide on integer twins (x 1e4) of log10 eta_H and
  log10 eta_P and must exit 0. `FSY1_MUTATE.lean` claims the other word and must exit 1.

## 6. What FSY1 does not do

- It does not derive a new action. F_eta stays inside A2's class on the law-keeping branch. D1 shows the rate stays
  tied to 1/F there, so no symbol in that class does better than its own floor.
- The handoff's harder ask, a finite characteristic speed from potential and kinetic operators derived together, is
  outside A2's class. FSY1 only says whether the simple floor has a window. A NO FLOOR WINDOW word closes that
  candidate only.
- It does not refit DR4. A floor below about 1e-3 moves the binaries' law by a fraction of order eta, which is
  printed but not graded.
- The growth is WKB and linear, the charge is SFR1's computed band, and v is the cosmic-frame speed, which is
  inferred, as in A5. Saturation and nonlinear terms are not modelled.
- No G8 word changes. FSY1 is a pointer for the floor candidate only.

## 7. Files

- `fsy1.py` writes `fsy1.json` and `fsy1.out`; `FSY1_MUTATE=1` writes `fsy1_MUTATE.json`.
- `fsy1_lean.py` writes `FSY1.lean` and `FSY1_MUTATE.lean`, with their `.out` exit records.
- `RESULT.md`.

## 8. By hand, before any number

- Growth line: Gamma_unf is about 1 / 1.09 Myr, and L/v = 2 x 29.7 kAU / 370 km/s is about 760 yr. So
  eta_H is about 760 / (10 x 1.09e6), or 7e-5.
- Planets: the eta^1 cross term against the unfiltered law's planetary anomaly. ARA6 records about 2e3 of the line
  at Earth and Saturn for the unscreened law. That would allow eta_P of about (1 - 0.83) / (2 x 2e3), or 4e-5 on
  alt (Saturn), and somewhat more on canonical.
- **Guess: NO FLOOR WINDOW on alt, marginal on canonical, with eta_H and eta_P within a factor of a few of each
  other.** If the cross term cancels and the anomaly goes as eta^2, eta_P rises to about 1e-2, and a wide window
  opens. Which one holds is what this lane decides.
