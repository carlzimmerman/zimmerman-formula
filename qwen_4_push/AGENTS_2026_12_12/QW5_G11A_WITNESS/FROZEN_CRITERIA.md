# QW5_G11A_WITNESS · FROZEN CRITERIA

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_G11A_WITNESS`, qwen_4_push wave 2026-12-12.
This file is committed ALONE, before any script, number, capture or result JSON exists in
this folder. It is the frozen question, the frozen prescription, the frozen conditions and
thresholds, the frozen words and the frozen failure rules. Nothing in it may be changed
after this commit; departures are recorded in `DEPARTURES.md`, never by editing this file.

Footings are never pooled: canonical `a0 = 9.3603e-11 m/s^2`, alt `a0 = 1.1312e-10 m/s^2`.
Every footing-dependent number is reported per footing. kappa = 1/2, the share 5.41 and L*
are FITTED. Rule 6 is ADOPTED, not derived. No network; no fabricated numbers; an honestly
reported FAIL is a deliverable. Pathspec commits only; `_scratch/` stays untracked.

## 1 · The frozen question

The record owns two pieces that each pass a test and have never been joined:

- `QW5_INNER_MATCH` (commit `0ee9ada7cc`): ONE full carrier member `0 -> 3.5 x_ta` per cell
  (six cells, both footings separate) that passes every frozen carrier test, including the
  six W1 CENTRAL rows, whose charge perturbation by mass row equals the record's
  compensated table (`ONE_SHOT.md`, commit `74fbabafbb`) to `<= 2.1e-14`.
- `QW5_FORMATION_CONT` (commit `f63dc6b0f7`): the same action continues past the shell
  crossing (multi-stream), with a fold-tracking moving surface defined and measured at the
  device scale by `QW5_G0B_SURFACE` (commit `7c7dc42cc4`) and a phase-averaged delivery
  `D_bar = 0.025495 canonical / 0.023443 alt` (`QW5_G0B_PHASE`, commit `156e40edbf`).

**Frozen question.** Does ONE prescription exist that uses the full carrier member as the
donor field, the record's W1 target population as recipients, the formation continuation's
fold-tracking surface as the moving surface, and the signed delivery
`dQ/dtau = 4 pi R^2 (N R' - J_r) + S`, and that satisfies the six frozen conditions C1-C6
below — on each footing separately, never pooled?

The answer is one of the three frozen words of section 4, decided mechanically from the
condition table. The six fitted W1 scores stay CONTROLS: passing them is a regression, not
evidence, because the member's charge is the record's fitted table.

## 2 · The combined prescription P*, frozen

P* has exactly four clauses. Each is a record object, read-only, named with its commit.

**(P1) Recipients.** The record's W1 target population: the four mass intervals
`10 <= log10(M_b/M_sun) < 11.3` with edges `10.0, 10.477117573797676, 10.846733971313824,
11.06169800325293, 11.3` (`astra_63_push/compensated.json`), each body receiving its own
mass row of the record's compensated table, `tenths_of_XMb` rows
`[0,0,0,5,5]`, `[2,2,2,0,4]`, `[0.5,0.5,3.5,2,3.5]`, `[0,1,1,2,4]` (sums 10, 10, 10, 8
tenths of `X M_b`), i.e. a total addition of `1.0 X M_b` per lens for the first three mass
rows and `0.8 X M_b` for the fourth. `X = 59.486123673272104` canonical /
`59.50285020948403` alt at the frozen node (`log10 M_b = 10.75`, `z = 0.3`, RGK1 layout,
commit `2b49fa87e9`).

**(P2) Donor field.** The full carrier member of `QW5_INNER_MATCH`, per cell: the record's
annulus member on `[0.20 x_ta, 3.5 x_ta]` joined at `u_m = 0.20 x_ta` to the carrier-first
degree-7 central pair on `[0, 0.20 x_ta]` with `q2 = 0` (`c2 = c4 = 0`), `C(0) = C'(0) =
C''(0) = C''''(0) = 0`, `C(3.5 x_ta) = 0`, `C`, `C'`, `C''` continuous at `u_m`, and
`Q(u_m) = Q_rec(u_m)`, `Q(0.12 x_ta) = Q_rec(0.12 x_ta)`. Its charge perturbation by mass
row IS the record's compensated table (P1). Its carrier density is
`rho_C = C_u / (4 pi u^2)`.

**(P3) Moving surface.** The formation continuation's fold-tracking surface
(`QW5_G0B_SURFACE` section 1, commit `7c7dc42cc4`): the outermost fold point of the
turned-around material, `R_fold(t) = max{R_i <= R_ta}`, `J_i = (r_{i+1}-r_i)/(X_{i+1}-X_i)`,
fold = `J_{i-1} J_i < 0`. At the frozen benchmark (`log10 M_b = 10.75`, `z = 0.3`):
`R_fold = 3.136827307215016 kpc` canonical / `23.430993638507363 kpc` alt; phase range
over `z = 0.20-0.55`: `0.88-25.76 kpc` canonical, `0.85-256.96 kpc` alt.

**(P4) Signed delivery.** `dQ/dtau = 4 pi R^2 (N R' - J_r) + S` (README work order item 1;
`CLOSURE.md` step 3), with `N` and `J_r = N V` from the carrier member (P2) and `R'`, `V`
and the explicit source `S` from the formation continuation (P3). On the member's certified
slice `V = 0`, `j = 0`, `Q_tau = 0`, `J_0 = 0` (`QW5_CERT_MOTION`, commit `c14d29ab66`), so
`J_r = 0` and `S = 0`; the delivery is `4 pi R^2 N R'`.

## 3 · The six frozen conditions

Every condition is evaluated on each footing separately. A condition PASSES only if it
passes on BOTH footings; the per-footing values are printed regardless.

**C1 — the six W1 CENTRAL rows (CONTROLS).** For each of the six cells (variant c, m, p x
footing): `chi2_48 <= 73.68263852` (the `chi2_48(0.99)` line, `p >= 0.01`) AND all five
group `|z| <= 2.0`, graded by the record's own machinery (`astra_63_push/population.py`
then `response.py`, run unchanged into a scratch directory outside the repository). Plus the
charge-match clause: the member's `dQ/X` at the record's 12 edges equals the record's
compensated table with `max|dev| <= 1e-5`. Frozen reference values (`ONE_SHOT.md`):
`70.591 / 68.409 / 72.352 / 71.853 / 72.916 / 68.451` (c|can, c|alt, m|can, m|alt, p|can,
p|alt). PASS here is a CONTROL, never evidence.

**C2 — the supply inequality at m = 0.90.** With `F = 0.56178` (the fraction of cosmic cold
charge in the primary population above the minimum mass) and `A = 1 - F = 0.43822` at
`z = 0.3` (`LENSING.md` section 3, FDP1 population accounting), the necessary condition for
an addition of `m` times the region's own `X M_b` is `m F <= A`. Frozen numbers: the
`m`-ceiling is `A/F = 0.78004`; at `m = 0.90` the maximum fraction of `F` that can receive it
is `A/(0.90 F) = 0.86670`; the fixed shape (`shells.json`) needs `m >= 0.836789` canonical /
`0.787286` alt for `chi2 = 73.68263852` (`LENSING.md` section 3). PASS iff
`0.90 F <= A` (i.e. `0.505602 <= 0.43822`) — measured on both footings, and reported beside
the six cell scores at `m = 0.90` (both the m- and c-variant rows), computed by the same
machinery. The frozen reading is a UNIVERSAL addition (P1 applies the same table to every
target); a matched debit does not evade the bound because the debit must come from outside
the primary population (`A`), the population's own outer shells holding no cold charge in
the record's layout (see C3).

**C3 — the donor ledger.** Four clauses:
 (a) **matched**: `|sum(delivered) - sum(debit)| <= 1e-12 * sum(delivered)` per cell;
 (b) **no second copy of the phantom**: the member's total charge perturbation at
     `3.5 x_ta` is zero (`|C(3.5 x_ta)| <= 1e-12`, and the perturbation integrated over
     `[0, 3.5 x_ta]` equals 0), and every unit is counted exactly once (a doubled ledger
     leaves `2x`, an absent debit leaves `1x` — both must fire in the twins);
 (c) **nonnegative density**: the member's density on `(0, x_ta]` is `> 0` (the record's
     carrier test), AND the final density on the full support `[0, 3.5 x_ta]` is `>= 0`.
     The full-support clause is the README's "nonnegative density" read literally; the
     record's own matched-donor convention already reports a negative region on
     `(x_z, 3.5 x_ta]` (`QW5_INNER_MATCH` C5), so this clause is expected to bite;
 (d) **energy balance**: the rest mass moved equals the rest mass debited
     (`22.604738 M_b` canonical / alt at `X` above), the potential-energy book is
     `Q c^2` plus `Phi_3/c^2 = 3.104e-07 canonical / 3.397e-07 alt` (`QW5_G0B_POST`
     P9), the residual of the book is `<= 1e-12`, and the formation continuation's own
     energy drift is `<= 1e-4` (its frozen M2/R3 gate).

**C4 — the actual rule-6 amount.** Rule 6 (ADOPTED): inside `R_3` the cold component is the
law's own halo, unscaled. At the frozen benchmark `C_law/M_b = 8.9683 canonical / 9.8998 alt`
(`QW4_G0B_FLUX`, commit `cadf1c7f78`); the delivered charge at `R_3` is
`0.76858 / 0.76921 M_b` and `D_3 = 0.08570 / 0.07770`. The rule-6 amount is therefore
`Q_req = C_law - 5.41 M_b = 3.5583 M_b = 2.0006e11 M_sun` canonical /
`4.4898 M_b = 2.5246e11 M_sun` alt (`QW5_G0B_POST` section 5); the record's patch is
`P_patch = 59.5 M_b = 3.3459e12 M_sun`. PASS iff the charge enclosed at `R_3` equals
`C_law(R_3)` (`D_3 >= 1 - 1e-6`) on each footing, by the prescription's own delivery.

**C5 — the moving surface is the fold surface and carries C4.** Two clauses:
 (a) the surface used for the delivery is P3's fold-tracking surface, at the frozen
     benchmark `3.1368 / 23.4310 kpc`;
 (b) the rule-6 demand at THAT surface is evaluated on its own terms: the law's halo there
     is `C_law(R_fold)/M_b = 0.10480642219576335 canonical / 2.3562687121537547 alt`
     (`QW5_G0B_SURFACE` `bench`), hence `Q_req(R_fold) = C_law - 5.41 M_b < 0`
     (`-2.9833e11 / -1.7172e11 M_sun`, its P6), and the measured delivery at it is
     `D_fold = 0.0935316469025393 / 0.004192728874592202` against 1 (its P4).
     PASS iff `D_fold >= 1 - 1e-6` on each footing. Reported beside: `D_bar =
     0.025495 / 0.023443` (`QW5_G0B_PHASE`) and the phase maximum
     `1.03431 canonical / 0.90857 alt`.

**C6 — the signed-delivery integral with the member as donor field.** Integrate P4 over the
continuation's fold trajectory: `Delta Q = integral 4 pi R_fold(tau)^2 N(R_fold) R_fold'
dtau`, with `N` the member's charge density at `R_fold` (`N = Q_u/(4 pi u^2)`, `Q` the
member's enclosed charge) and `R_fold'` from the P3 trajectory. Two frozen numbers:
 (a) the per-cycle net (a full outward-and-back excursion) must satisfy
     `|Delta Q_net| <= 1e-6 * max|Delta Q|` — a breathing surface delivers no net charge;
 (b) the one-sided (half-cycle) cumulative must reach `Q_req` from C4:
     `Delta Q_half >= Q_req` on each footing. PASS iff both hold.

## 4 · The words, and the mechanical decision table

Vocabulary (exactly): **COMBINED PRESCRIPTION** / **INCOMPATIBILITY** / **OPEN (exact
missing ingredient)**, plus per-condition PASS / FAIL.

- **COMBINED PRESCRIPTION** iff C1 PASS (6/6 per footing) AND C2 PASS AND C3 PASS AND
  C4 PASS AND C5 PASS AND C6 PASS.
- **INCOMPATIBILITY** iff at least one of the three frozen pairs is in direct numeric
  conflict, defined as:
  - **(K1) C1 vs C2**: the amount the record's passing configurations require exceeds the
    `z = 0.3` supply ceiling on at least one footing: `m_pass > A/F = 0.78004`, with
    `m_pass` taken from the record (`0.836789 / 0.787286`, fixed shape) and at the frozen
    `m = 0.90` (`0.90 > 0.78004`);
  - **(K2) C4 vs C5**: `Q_req(R_3) > 0` while `Q_req(R_fold) <= 0` on at least one footing —
    the two surfaces demand opposite-signed amounts, so no single delivery surface can be
    both;
  - **(K3) C1 vs C3**: the debit the six rows require exceeds the donor stock the record's
    own layout holds in the debit shell: `debit = 22.604738 M_b` canonical /
    `22.611083 M_b` alt against `M3(3.5 x_ta) - M3(1.0 x_ta) = 0` in the record's mode-1
    layout.
- **OPEN** iff none of K1-K3 fires and exactly one condition fails without a numeric
  conflict; the missing ingredient is named exactly.

Priority: if two pairs fire, the report names both and puts the pair first whose two
conditions are both required clauses of P* (C1/C4 are required, C2/C3/C5 are conditions on
the same delivery). The word is decided before the report is written and is printed in the
mechanical assembly step.

## 5 · Twins and controls

Twins must FAIL on content (a twin that passes means the criteria are wrong and is recorded
in `DEPARTURES.md`); controls must compile/pass.

| id | mutation | must fire |
|---|---|---|
| T1 | count the phantom twice (delivered = 2 x brought) | C3(b): ledger residual = +1.0 of the total |
| T2 | unmatch the donor (debit = 0) | C3(a): residual = +1.0 of the total |
| T3 | allow negative density (carrier rho on the full support read as the final density) | C3(c): `rho_min < 0` on `(x_z, 3.5 x_ta]` |
| T4 | substitute the record's `R_3` for the fold surface and call it the fold-tracked surface | C5(a)/C5(b): `C_law/M_b = 8.9683` vs `0.1048`, `D` 0.0857 vs 0.0935 |
| T5 | count the fold sweep twice per cycle (a doubled `R'` trajectory) | C6(a): `|Delta Q_net| > 1e-6 max|Delta Q|` |

Controls: C1 rebuild the record machinery (base chi2 vs `variants.json` within 1e-6);
C2 reproduce the six compensated scores from the record's own table (within 1e-3);
C3 reproduce the record's `Q_req`, `P_patch`, `C_law/M_b`, `D_3` from the read-only
numbers; C4 reproduce the member's charge at the record shell edges (max dev `<= 1e-5`).

## 6 · Numeric protocol

- Machine-rebuilt record machinery only: `astra_63_push/population.py` then `response.py`,
  run unchanged, output into `_scratch/` inside this folder (untracked) or an outside-repo
  scratch directory; nothing re-implements the surveys.
- Member inputs: the committed `QW5_INNER_MATCH_results.json` cells (coefficients `c`,
  `eta`, `x_ta`, `u_m`, `X`, `rM`), reproduced against the record's charge
  `Q_rec(u) = M3(pp,u) + sum_j w_j X vf(u; a_j x, b_j x) - (sum_j w_j) X vf(u; 1.0x, 3.5x)`
  (`RGK1` `M3`, `compensated.json`) at the shell edges.
- Surface inputs: the committed `QW5_G0B_SURFACE_results.json` (`bench`, `phase`,
  `P6_rows`, `P9_rows`) and `QW5_G0B_PHASE_results.json`; read-only, pinned in
  `SOURCES.md`. No device re-run is attempted (its cost is QW5_G0B_SURFACE's; a re-run is
  a named open step, not this lane's).
- Every number printed with its script and its hypothesis set; every stepping script
  writes its capture `.out` and the machine-readable `QW5_G11A_WITNESS_results.json`.
- Units: radii in `r_M` inside the member, kpc for the device, `M_b = 10^10.75 M_sun` for
  the benchmark; conversions pinned (pc = 3.0856775814913673e16 m; M_sun = 1.989e30 kg;
  c = 2.99792458e8 m/s; G = 6.674e-11). No absolute repo paths in committed outputs.

## 7 · Failure rules

- Any condition FAIL is reported with its number; no gate is waived, no threshold moved.
- A twin that passes → `DEPARTURES.md` records the criteria error and the twin's word is
  restated; the lane word is not changed silently.
- The first kill (the first firing pair in the K1-K3 priority order) is named in the report.
- Nothing is adopted; no gate word of the record changes; 5.41, L*, kappa stay FITTED.

## 8 · What is not claimed

Not claimed: any derivation of the member's inner charge profile (it is a data input,
`q2 = 0`, carrier-first); any derivation of the share, L* or kappa; any global stationarity
of the member; any device re-run at a new surface; any gate word for the record; any
out-of-sample support for the six fitted scores. A negative result is a deliverable.

## 9 · Hypothesis sets

- Every scoring number: the record's adopted stack machinery, the six stored `static`
  records at `log10 M_b = 10.75`, `z = 0.3`, both footings separate, the frozen cuts and
  group definitions (`KRR1`), no averaging of scores and no mixing of footings.
- Every supply number: FDP1's population accounting at `z = 0.3` (`F = 0.56178`,
  `A = 0.43822`), the record's `X` at the frozen node, a universal addition of `m X M_b`
  with no extra reservoir and no second copy of any exterior mass.
- Every member number: the `QW5_INNER_MATCH` construction and its six cells, MKV1
  conditional stiffness `mu = 198/Mpc`, `RGK1` node machinery, the record's compensated
  table.
- Every surface number: the 2400-shell S-cos device (`fable52_push/FLD1_fold_reach`), CSD1's
  insertions, `A = 11.3`, `z_i = 10`, `EPS = 1 kpc`, MS arm, footings through KD1's
  settings, as pinned by `QW5_G0B_SURFACE`.
- Environment: python 3.13.9, numpy 1.26.4, scipy 1.14.1; no network; no random draws.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
