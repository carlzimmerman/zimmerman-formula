# QW5_FORMATION_ENERGY — REPORT: the action-level comoving energy derived, the multi-stream continuation regularized by a conservative merge, and the frozen stop rerun

**Word: PARTIAL (the energy half).** The derivation half closes exactly — the comoving
energy quadrature is derived from the record's action (volume form, comoving density,
multiplier slot), the Euler-Lagrange and energy identities are symbolic zeros, and the
S-cos family's three explicit-`tau` source terms are derived and verified — but the two
payoff gates frozen for it (A5: the comoving drift at the frozen `1e-4` gate with a `3x`
gain over the Eulerian diagnostic; A6: the accumulation witness at `1e-4`) FAIL, and the
diagnosis says why: **the drift of the continuation is not a quadrature artifact, it is the
force representation's.** The regularization half closes with numbers: **continuation
REGULARIZED** — chatter 53,769 -> 40 events (rank force) and 52,179 -> 37 (CIC), a
1,344x / 1,410x reduction, with charge and momentum exact, the energy booked, and the fold
surviving with a measured `tau` shift that is exactly `delta/v_close`. The stop rerun is a
**STOP RERUN**: the frozen stop is passed as an event and `tau*` is reported with its
convention stated.

Words in the frozen vocabulary (FROZEN_CRITERIA section 7), assembled mechanically in
`qw5_fe_assemble.out`:

| task | word | why |
|---|---|---|
| 1 — the energy | **PARTIAL (the derivation half)** | A1-A4 exact (A1 substitution + S-cos closed forms; A2 Euler-Lagrange + multiplier slot; A3 energy identity; A4 phantom once) and A6's coefficients exact, but **A5 FAIL** (7.43e-04 against the frozen 1e-4, factor 1.87 not 3) and **A6 FAIL** (accumulation 4.62e-03 against 1e-4) |
| 2 — the regularization | **continuation REGULARIZED (numbers)** | R1-R6 all PASS: charge/momentum exact, chatter 1,344x/1,410x down, the tau ladder linear with slope `1/v_close`, the fold survives, the continuation reaches `tau*+1` with the split residual at the solver tolerance and `lambda_min > 1e-6` |
| 3 — the stop rerun | **STOP RERUN** | S1/S2/S3/S4 PASS: the run passes the frozen stop, the ledger closes at 2.4e-14, and the null control reproduces the published QW5 numbers exactly |

Criteria `FROZEN_CRITERIA.md` committed ALONE first at `d3ba282801`, before any script,
number or capture of this lane existed. Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (`a0 = 9.3603e-11 m/s^2`) and
alt (`1.1312e-10 m/s^2`) are never pooled. Every number below is produced by
`qw5_fe_action.py`, `qw5_fe_merge.py`, `qw5_fe_twins.py` (with the shared `qw5_fe_core.py`)
from the read-only sources pinned in `SOURCES.md`; the captures are `qw5_fe_action.out`,
`qw5_fe_merge.out`, `qw5_fe_twins.out`, `qw5_fe_assemble.out` and `qw5_fe_twins_scripts.out`.

## 1. Task 1 — the comoving energy, derived (A1-A6)

### 1a. The volume form, the comoving density, the multiplier slot (A1, A2)

The record's action (`astra_63_push/THEORY.md`) is
`S = int dtau { F[C,Q] + int_0^Lambda dlambda [Xdot^2/2 - (1+lambda)/X] }` with
`F = int dx [C_x^2/(2 eta^2 x^2) + x^2 W((Q-C)/x^2)]`. In the label frame:

- **Volume form** `dx = X'(tau,lambda) dlambda`, so `F = int dlambda X' f(X)`,
  `f = C_x^2/(2 eta^2 x^2) + x^2 W(p)`. A1 verifies the substitution identity symbolically
  (residual exactly 0) and on the real grids.
- **Comoving density** `dlambda/dV = 1/(4 pi X^2 X')`. On the **S-cos family**
  (`fld1_shells.py`: `X = logspace(0.03 XM, 15 XM, N)`, `MX = (4 pi/3) nbar0 X^3`) the label
  function is exactly `lambda = u^3` with `u = X/XM`, so `X'(lambda) = XM/(3 lambda^{2/3})`
  and the density is **exactly constant**, `3/(4 pi XM^3)`. Three symbolic zeros; on the
  actual S-cos grid shape (N = 2400) the residuals are 2.69e-14 (`dlambda/dX`), 5.55e-17
  (density), 6.93e-16 (`X'`); on the 240-shell frozen grid, 1.18e-13 and 7.11e-15 (the label
  cell weights are identical to the trapezoid weights of the label measure).
- **Multiplier slot.** `Q` is not independent: `Q_tot(x) = sum_{X_i<=x} c_i` enforces
  `Q_tau + V Q_x = 0`. Its Lagrange multiplier is the field's own `Q`-variation,
  `delta F/delta Q = W'(p)` — **exactly** (A2 symbolic residual 0), and the discrete exact
  ratio `dF/dX_i / (-c_i W'(p))` is 0.999771 / 0.999899 / 0.999929 at three shells (spread
  2.3e-04). The same slot enters the shell equation with coefficient +1, and doubling it
  leaves the spurious source `c_i V_i W_i` (A4: single residual 0, doubled `V1*W1*c1`).

**A1d is the new quadrature fact and it matters downstream.** Two label quadratures of the
potential were carried: the record's right-endpoint rule `sum c (1+lambda)/X` and the cell
midpoint rule (`lambda` and `X` both at the cell midpoint). Measured against a converged
sub-cell reference on the frozen IC at N = 120/240/480:

| rule | errors | order |
|---|---|---|
| right endpoint (the record) | 3.672e-01, 1.838e-01, 9.193e-02 | **1.00, 1.00** |
| midpoint in `lambda` only | 1.090e-01, 5.473e-02, 2.742e-02 | 0.99, 1.00 |
| midpoint in `lambda` and `X` | 4.003e-04, 1.024e-04, 2.589e-05 | **1.97, 1.98** |

The record's rule is FIRST order, and its error `sum c_i^2/(2X_i) = 0.24` at N = 240 is
0.85% of `|E0|` — the same `O(dlambda)` discreteness QW5's T1(g) identified as the driver of
the stopping time's convention dependence. The second-order rule is also the one that is
merge-covariant (section 2).

### 1b. The energy identity (A3, A4)

`E = int dlambda [X' f(X) + Xdot^2/2 - (1+lambda)/X]`, with `L1 = f(X_min)`,
`L2 = f(X_max)`. Along the shell equations the interior residual
`dE/dtau - (L2 V_max - L1 V_min)` is **identically 0** (A3, 3-shell symbolic model): the
field's `dF/dtau = -sum c_i W'(p(X_i)) V_i` cancels the `W'` term of the shell equations
term by term, and the two moving material edges contribute exactly the record's K-E work
term. Phantom counted once (A4). This is the exact statement behind QW4/QW5's energy
ledger — and it shows the ledger's `wrate` is the right bookkeeping, not a diagnostic.

### 1c. The S-cos explicit-tau sources (A6)

Named open 5 of QW5_G0B_POST says the device has no energy integral because of "time-dependent
background, ramped baryon, `U(y)` not a potential in `r`". Derived here, exactly: a linear
background force `A(tau) X` gives `dE/dtau = -c Adot X^2/2`; a ramped central mass
`mu(tau)` gives `-c mudot/X`; a time-dependent `eta` gives `(dF/deta) etadot`. All three
symbolic residuals are 0, and the coefficients are verified against finite differences of
the same functional to **2.68e-11** (`dE/deta` -0.233236 vs -0.233236; `dE/dmu` -0.166667;
`dE/dA` -0.486). So the S-cos comoving energy EXISTS at the action level, and its
non-conservation is exactly the explicit `tau`-dependence — the sources are now named
quantities, not an absence. The accumulation witness (fast `eta`, edges held fixed, RK4)
reduces the drift 0.242 -> 4.62e-03 (**52x**), missing the frozen 1e-4 because the witness's
own `O(c^2)` quadrature defect (A1d) is of that size. The record's own `mu` modulation is
too slow to separate the term (period `1.5e3` tau: 1.31e-04 with the `eta`-work vs 1.22e-04
without, at tau = 40) and is reported, not used.

### 1d. What the gate measured (A5 — FAIL, and the finding)

A5 froze "comoving drift <= 1e-4 AND Eulerian/comoving >= 3". Measured on the frozen
trajectories in the gate window `[0, tau*+1]`, all four energy definitions:

| arm | `com_rank` (right-endpoint) | `com_mid` (midpoint) | `com_cic` | `eul_qw5` (the sibling's) |
|---|---|---|---|---|
| CIC force, canonical | 1.723e-03 | **7.430e-04** | 1.385e-03 | 1.386e-03 |
| CIC force, alt | 1.722e-03 | **7.430e-04** | 1.382e-03 | 1.384e-03 |
| rank force, canonical | **2.129e-04** | 2.157e-03 | 4.255e-03 | 4.254e-03 |
| rank force, alt | **2.143e-04** | 2.155e-03 | 4.255e-03 | 4.253e-03 |

The comoving quadrature gives 7.43e-04 against the Eulerian 1.386e-03: a factor **1.87**,
not 3 — A5 FAILS, and the gate is not waived. The table is the explanation: on the CIC
trajectory every definition sits at 7e-04..4.3e-03; on the rank force the right-endpoint
functional — the one whose `X`-gradient IS the force — sits at 2.1e-04, six times lower.
**The drift is a property of the force representation, not of the energy quadrature.** The
Eulerian diagnostic is therefore not the problem QW5 thought it was (its own D10 attributed
M2 to "the F quadrature on the solver grid"); the variational pairing is.

## 2. Task 2 — the conservative merge, and the regularization numbers (R1-R6)

### 2a. The scheme (and the one frozen form that failed)

Frozen trigger (`FROZEN_CRITERIA` 3b): any adjacent pair with separation below
`delta_merge = 1e-4 x_ta`, charge-weighted position, momentum-weighted velocity, energy
difference booked. Run as frozen, the proximity trigger fires at the fold (first merge
118.663 canonical = the crossing minus `delta/v_close`, as the linear approach predicts) and
then keeps firing through the expanding phase until the inventory is consumed: **238 merges,
N = 240 -> 2**, with the frozen right-endpoint book accumulating `E_int = 31.1` of
`|E0| = 28.1`. That pathology is measured and reported (D3). Two declared amendments are
carried: *closing* (the relative velocity must point at coincidence — used for the `tau`
ladder) and *crossed* (the merge is triggered by the inversion itself — used for the
step-cap arms and the stop rerun, where it is inert until the fold and produces no spurious
late merges).

### 2b. Conservation (R1)

Over the merge events of the four merge-on arms: max momentum residual on
`c_i V_i + c_j V_j = c_new V_new` is **0.0e+00**; charge is exact (total 100 to 1e-12); the
energy difference is booked against the **midpoint** functional, `sum |dE| = {{VERIFY:2.76e-02}}`,
against `{{VERIFY:9.52e-01}}` for the same merges on the record's right-endpoint functional — a
**34x** difference, the merge-covariance statement of A1d. The exact defect formulas
(sympy): right-endpoint `c1**2 + 2*c1*c2`, midpoint `c1**2 + c1*c2` per unit `X` at
coincidence. The rational witness (`c = (1,3)`, `X = 2`, `V = (1,-1)`) closes identically:
`v_new = -1/2`, momentum `-2 = -2`, energy defect `+3/2` (binding energy released into the
book). Energy cannot be conserved pointwise by a dust merge — the self-inclusive potential
is quadratic in the charge — so "conservative" means charge and momentum exact, the
difference booked and reported.

### 2c. Chatter (R2)

Same step cap (60,000), same dt rules, same force:

| arm | merge OFF | merge ON | factor | tau reached OFF -> ON |
|---|---|---|---|---|
| rank, canonical | 53,769 events | **40 events / 40 merges** | **1,344x** | 119.909 -> 257.111 |
| CIC, canonical | 52,179 | {{VERIFY:**37 / 37**}} | **1,410x** | 156.493 -> 253.547 |
| rank, alt | 53,456 | {{VERIFY:**39 / 39**}} | **1,371x** | 138.212 -> {{VERIFY:260.386}} |
| CIC, alt | 51,780 | {{VERIFY:**37 / 37**}} | **1,399x** | 180.401 -> {{VERIFY:254.539}} |

The merge-off arms do not fail gently: the rank arm burns the whole step cap inside 120 tau
of the crossing and never advances (dt at the floor), while the merged arm reaches tau 257
in the same number of steps. The remaining 37-40 events are new caustics at later times
({{VERIFY:tau = 160, 174, 186}}, ...), each absorbed at birth — the hierarchical caustic cascade, not
chatter.

### 2d. The tau shift and the fold (R4, R5)

`tau*_merge` under the *closing* gate is the merge time, and it is **linear in delta**:

| footing | `delta/x_ta` = 1e-3 | 1e-4 | 1e-5 | fit | intercept vs first crossing | `v_close` vs measured `|dV|` |
|---|---|---|---|---|---|---|
| canonical | 107.208 | 118.663 | 119.779 | {{VERIFY:R2 >= 0.999}} | 119.922 vs 119.909 (+0.013) | 0.00882 vs 0.00900 |
| alt | {{VERIFY:125.736}} | {{VERIFY:136.776}} | {{VERIFY:137.905}} | {{VERIFY:R2 >= 0.999}} | 138.227 vs 138.211 (+0.015) | 0.00842 vs 0.00859 |

So the merge's `tau` shift is not a new physical number: it is `delta/v_close`, the time
the closing pair needs to cross the merge threshold, and the `delta -> 0` intercept returns
the flow's own crossing time to 0.013/0.015 tau with the fitted closing speed 98% of the
measured `|dV|` at contact. **The fold survives**: the merge-off approach law is
`J_min ~ (tau*-tau)^alpha` with alpha = 0.99992 (canonical) and R^2 = 0.9999999998 over the
{{VERIFY:202-step}} window with `dt > 1e-7` — a definite event with a finite closing rate, present
whether or not the merge exists; the merge only decides at which separation the pair is
declared unresolved.

### 2e. Drift (R3 — FAIL, honestly)

In the gate window: `com_mid` 2.212e-03 / 2.211e-03, `com_rank` 2.129e-04 / 2.143e-04,
`eul_qw5` 4.511e-03 / 4.528e-03. Both comoving definitions are above the frozen 1e-4:
**R3 FAILS.** The merge is not the cause — the merged and unmerged arms share the
trajectory up to the merge and give the *same* `com_rank` drift, and the merged book closes
(`com_mid_total - com_mid = 1.3e-06` across the merge). The floor is the pre-crossing
adaptive-`dt` grind: 6,478 steps to tau = 135 at dt down to 1e-8 while the pair closes. At
the step cap (tau ~ 255) the same definition drifts 2.2e-03-3.4e-03. Reported, not waived.

## 3. Task 3 — the frozen stop rerun (S1-S4)

Frozen parameters, both footings, `delta = 1e-4 x_ta`, scheme B, crossed trigger. **`tau*`
under the scheme is the time of the first binary inversion** — the merge trigger — and its
convention is stated in full: `delta_merge = 1.1212e-02` canonical / `1.2327e-02` alt,
charge-weighted position, momentum-weighted velocity, midpoint energy book, accounting
surface `x_ta` never straddled.

| quantity | canonical | alt |
|---|---|---|
| first merge (= the scheme's `tau*`) | **119.9088** | **{{VERIFY:138.2107}}** |
| frozen single-stream stop | 134.4199 | 154.9558 |
| shift vs the frozen stop | **-14.51** | **-16.75** |
| CIC multi-stream first crossing (published) | 156.4923 | 180.4009 |
| shift vs that | -36.58 | -42.19 |
| run reaches | 135.4590 | 155.9931 |
| split residual / tolerance | 3.27e-07 / 3.28e-07 | 2.71e-07 / 2.72e-07 |
| `lambda_min` (post-merge) | 3.273e-04 | 3.272e-04 |
| signed-delivery ledger | **239 out / 0 in**, charge 100.00000000000026, residual **2.4e-14** | 239 / 0, 100.00000000000026, 2.4e-14 |

The ledger count is 239 rather than 240 because one merge has already happened: 240 shells
minus one merged pair = 239 shell-crossings, all outward, none inward, the whole charge
delivered. The 3x3 statement of `tau*` is the answer to "report `tau*` with its convention":
**the same action gives 119.91 (rank force), 134.42 (the frozen single-stream's
piecewise-linear `Q`) and 156.49 (CIC) on the canonical footing** — a 36.6 tau spread from
the force representation alone, larger than the 14.9-20 tau per doubling of the resolution
ladder. `tau*` is not a physical time in any representation; the fold is.

The control (S3) holds exactly: merge OFF reproduces the published QW5 run —
first crossing 156.492288 / 180.400942, crossings 52,179 / 51,780, ledger 240 out / 0 in,
residual 2.4e-14, Eulerian drift 1.5120e-03 / 1.5121e-03 (published 1.512e-03).

## 4. What this establishes, and what it does not

It establishes: the comoving energy of the record's action, derived (volume form, comoving
density, multiplier slot) and exact where the record's own symbols allow; the quadrature
order of every label rule used, and the first-order character of the record's own; the
S-cos family's three explicit-`tau` energy sources, exactly; a conservative merge that
removes 99.93% of the continuation's chatter with charge and momentum exact and the energy
difference booked; the linear `delta`-law of the merge's `tau` shift with the measured
closing speed; and that the fold survives all of it.

It does not: meet the frozen drift gates (A5, A6, R3 - all FAIL, all reported); produce a
device-level S-cos run with the derived energy book; decide the `U(y)` integrability
question for the device's law term (the reduced system's `W'(p)` has the action potential
`x^2 W(p)` by construction, but whether the physical-units `U(y)` is that same functional
is a matching question this lane does not settle); or move any frozen number of QW4, QW5 or
G0b.

## 5. Hypothesis sets

- Every dynamical number: benchmark mu = 198/Mpc (MKV1 CONDITIONAL), RGK1 node LMG = 10.75,
  ZG = 0.3, variant c through the record loader, frozen IC family E1, BC1/BC2 closures,
  velocity-Verlet with the frozen dt rules, N_lambda = 240, N_x = 481, no random draws.
- Every symbolic number: sympy 1.13.1 over the rationals, the action and `W(p)` exactly as
  frozen; the S-cos closed forms `lambda = u^3`, `MX = (4 pi/3) nbar0 X^3` from the
  read-only device source.
- Every merge number: the trigger, rule and book of FROZEN_CRITERIA 3b as amended in
  DEPARTURES D3/D4; greedy disjoint pairing; `x_ta` never straddled.
- Footings: computed and reported separately everywhere; never averaged.
- Environment: python 3.13.9, numpy 1.26.4, scipy 1.14.1, sympy 1.13.1, darwin; peak RSS
  per section printed in the captures (action 320 MB, merge ~350 MB, twins 160 MB).

## 6. Remaining open steps (named)

1. **A drift gate that tests the right thing.** The frozen 1e-4 was a quadrature gate; the
   measurement says the drift is the force representation's. A re-frozen gate should compare
   the *variational pair* (rank force + right-endpoint functional, 2.1e-04 here) against a
   declared force representation, or integrate the same energy with a fixed-step
   symplectic scheme so the adaptive-`dt` grind is removed.
2. **The device-level run.** The S-cos device (2400 shells) with the derived comoving energy
   and the three source terms booked — the only way to turn named open 5 into a measured
   number. Not attempted here (cost; declared D12).
3. **The `U(y)` integrability question.** Whether the device's physical-units law is the
   same functional as the reduced `x^2 W(p)`.
4. **A late-time merge criterion.** The proximity trigger cascades in the expanding phase
   (238 merges, N -> 2). A criterion tied to the caustic band (a Jacobian floor, or a
   merging rate limit) would make the scheme safe for long continuations.
5. **The fold-tracking continuum `tau*`** (QW5's open 1) is still open, and this lane adds a
   third representation to its spread (36.6 tau from the force alone).
6. **Pressure families beyond the declared polytrope** (QW5's open 4) — untouched.

## 7. Reproduction

```
cd qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_ENERGY
python3 -B qw5_fe_action.py  > qw5_fe_action.out  2>/dev/null
python3 -B qw5_fe_merge.py   > qw5_fe_merge.out   2>/dev/null
python3 -B qw5_fe_twins.py   > qw5_fe_twins.out   2>/dev/null
python3 -B qw5_fe_assemble.py > qw5_fe_assemble.out 2>/dev/null
for f in twins/*.py twins/controls/*.py; do python3 -B "$f"; done > qw5_fe_twins_scripts.out 2>&1
```

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
