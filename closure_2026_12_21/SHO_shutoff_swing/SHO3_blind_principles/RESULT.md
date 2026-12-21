MISS: ten principles written down in advance, none puts kappa in the window; the best (detailed balance) gives kappa = 0.984

Information only. No gate word moves; kappa = 1/2 stays FITTED.

**Blindness: only partly kept.** The candidates were frozen (commit c48b51ac32) before any repo file was opened, but the
writer's starting context already held the kappa target. See DEPARTURES.md item 1. Read the list as "target known,
criteria unread". Since every candidate missed, there is no hit for this to have inflated.

## 1. All candidates

kappa = sqrt(8 pi / Delta) is the offset reading (P1 and P2 of the criteria), taken as given. Window 0.47 to 0.71.
Shape = largest departure from x/(1+x) for x from 0.01 to 10; the limit is 0.05 dex.

| # | principle | mu, or nu(s) | Delta | kappa | word | shape (dex) | leftover pull at the planets |
|---|---|---|---|---|---|---|---|
| C1 | Unruh / de Sitter difference | sqrt(1+1/4x^2) - 1/2x | infinite | 0 | MISS | 0.097 fails | 0.5 a0, excluded |
| C2 | detailed balance (Bose response) | nu = 1/(1-e^(-sqrt s)) | 4 pi^4/15 = 25.976 | 0.9836 | MISS | 0.022 passes | below 10^-300 a0 |
| C3 | fluctuation-dissipation | nu = coth sqrt s | pi^4/30 = 3.247 | 2.782 | MISS | 0.131 fails | smaller than C2 |
| C4 | two-state medium | tanh x | pi^2/12 = 0.822 | 5.528 | MISS | 0.184 fails | smaller than C2 |
| C5 | independent increments | 1 - e^(-x) | 2 | 3.545 | MISS | 0.113 fails | smaller than C2 |
| C6 | Born-Infeld boost | x/sqrt(1+x^2) | infinite (log) | 0 | MISS | 0.151 fails | 9e-7 a0 at Saturn |
| C7 | both bounds saturated, law ends at x = 1 | min(x,1) | 1/3 | 8.683 | MISS | 0.301 fails | 0 |
| C8 | self-dual winding sum | nu = Sum e^(-pi n^2 s) | 2 pi^2/45 = 0.439 | 7.569 | MISS | 0.252 fails | smaller than C2 |
| C9 | one compact dimension | nu = Sum (1+4n^2 s)^(-3/2) | infinite | 0 | MISS | 0.187 fails | 4e-4 a0 at Saturn |
| C10 | frozen horizon modes (1D Debye) | Debye integral | infinite | 0 | MISS | 0.133 fails | 0.41 a0, excluded |

C2 sits 3.3 sigma above the measured 0.59 +- 0.12; it is the only one that keeps the galaxy shape. That agreement is
not a new success: nu = 1/(1-e^(-sqrt s)) is the published fitting formula for the galaxy relation, known beforehand.

**Redshift.** For the finite candidates the principle itself says nothing about redshift. The offset reading does:
a0 goes as sqrt(rho_DE), so a0 is constant if the dark energy is. C1 ties a0 to the horizon acceleration instead.

**Trials.** N = 10: the chance of at least one random hit is 1 - (6/7)^10 = 0.79 (0.60 for the six finite ones).
Observed: none.

**What the list shows.** Principles that force the whole function put the turn-over at x of order one and give Delta
from 0.3 to 26, or a power tail and Delta infinite. The window needs 49.9 to 113.8. This is an observation about ten
cases, not a theorem.

## 2. Already on record?

Checked by keyword in the kappa attempts register (848 entries); a keyword search can miss a differently worded entry.

| # | register |
|---|---|
| C1 | on record: K139, K163, K173, K461 (temperature crossovers and differences) |
| C2 | number on record: K205 (kernel vacuum 4 pi^4/15, kappa 0.98); same kernel K026, K030, K151; also criteria section 2 |
| C3 | mechanism on record (K171, K447, other laws); this coth law not found |
| C4 | not found |
| C5 | number in criteria section 2; K819 has a related kernel 1 - exp(-4 asinh(Y/2)) |
| C6 | Born-Infeld / DBI on record: K219, K610, K634, K690 (other uses) |
| C7 | saturation arguments on record (K045, K357); this sharp end at x = 1 not found |
| C8 | heat-kernel sums on record (K083, K181, K356); this self-dual sum not found |
| C9 | not found |
| C10 | equipartition on record: K057, K134, K325, K377; Debye scales K104 |

## 3. Derivations in full (certified: C2, C3, C5)

Lean (SHO3.lean) certifies that the conclusions follow from the premises. It does not certify the premises.
All 42 theorems and lemmas use only propext, Classical.choice, Quot.sound. In SHO3_MUTATE.lean 14 statements carry a
wrong constant; each of them fails.

Definitions: s = gN/a0, x = g/a0 = s nu(s), mu(x) = 1/nu(s), h = x - s, Delta = 2 Int_0^inf x (1 - mu) dx.

### C2, detailed balance
Premises: (a) nu = 1 + n, n = 1/(e^Y - 1); (b) Y = c s^p with c, p > 0; (c) nu sqrt(s) -> 1 as s -> 0 (flat curves).
1. n Y -> 1 as Y -> 0+. [`em1_ratio`, `phi2_lim`]
2. With (c), sqrt(s)/(c s^p) -> 1, which forces p = 1/2 and c = 1. [`fix_argument`, `power_unique`]
3. Put y = sqrt(s): s = y^2, h = y^2/(e^y - 1), x = y^2 + h. dx/dy > 0 and x covers (0, inf) once.
   [`fp_pos`, `f_strictMono`, `f_image`]
4. 0 < h <= y e^(-y/2), so h -> 0 at both ends and all integrals converge. [`h_le`, `int_yh`, `int_hhp`]
5. Delta = 2 Int h (2y + h') dy = 4 Int y h dy + [h^2] = 4 Int y^3/(e^y - 1) dy. [`boundary`, `Delta_thermal`]
6. Expanding in e^(-(n+1)y): Int y^3/(e^y - 1) dy = 6 zeta(4) = pi^4/15. [`cube_integral`, `sum_exp`, `bose_integral`]
7. Delta = 4 pi^4/15. [`C2_detailed_balance`]
8. kappa^2 = 30/pi^3, so 0.983 < kappa < 0.984, outside the window. [`C2_kappa`]
The premises can all be met at once. [`C2_premises_met`]

### C3, fluctuation-dissipation
Premises: (a) nu = coth Y; (b), (c) as in C2.
1. coth Y = 1 + 2/(e^(2Y) - 1), and Y coth Y -> 1. [`coth_eq`, `phi3_lim`]
2. p = 1/2 and c = 1. [`fix_argument`]
3. h = 2 y^2/(e^(2y) - 1); steps 3 to 6 above with e^(ay), a = 2, give Delta = 4 pi^4/(15 a^3) = pi^4/30.
   [`Delta_thermal`, `C3_fluctuation_dissipation`]
4. 2.78 < kappa < 2.79. [`C3_kappa`; premises met: `C3_premises_met`]

### C5, independent increments
Premises: (a) u = 1 - mu obeys u(x+y) = u(x) u(y) for x, y > 0; (b) mu/x -> 1 as x -> 0+.
1. u(x) = u(x/n)^n. [`u_pow`]
2. By (b), n (u(x/n) - 1) -> -x, so u(x) = e^(-x). No continuity assumed. [`C5_law`]
3. Delta = 2 Int x e^(-x) dx = 2. [`C5_Delta`]
4. 3.54 < kappa < 3.55. [`C5_kappa`; premises met: `C5_premises_met`]

### Not certified in Lean
C4, C7, C8: closed forms derived in CANDIDATES.md and checked by integration in sho3.py (1e-5 relative).
C1, C6, C9, C10: divergence follows from the tail of h, checked numerically at one large x each.
The shape, Solar System and trial figures come from sho3.py only.

## 4. What the best candidate (C2) still assumes
- One bosonic mode carries the response, and Newton's force is its spontaneous part. No field or action is given for it.
- The mode's argument is a power of gN, and it is the source gN, not g, that sets it.
- P1 and P2 of the criteria, for the step from Delta to kappa.
- The choice between C2 and C3 (whether the zero point counts as Newton) changes kappa from 0.98 to 2.78.

## 5. POST-HOC (seen after unblinding; no word, not counted as a candidate)
`Delta_thermal` covers a family: nu = 1 + a/(e^(a sqrt s) - 1) gives Delta = 4 pi^4/(15 a^3) for every 0 < a <= 2.
If the Einstein relation (a = 1) is dropped, nothing selects a, and the window is reached for a from about 0.61 to 0.80.
A simple number in that range is easy to find: a = 2/pi gives Delta = pi^7/30 = 100.7, close to 32 pi. It was found by
solving for a, no premise gives it, and it should not be cited as a result.

## 6. Files
CANDIDATES.md (frozen), SHO3.lean and compile.txt (exit 0), SHO3_MUTATE.lean and compile_MUTATE.txt (exit 1),
sho3.py with sho3.out (exit 0) and sho3_MUTATE.out (all 10 mutated checks fail), DEPARTURES.md.
