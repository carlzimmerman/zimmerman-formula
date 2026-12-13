# QW5_CLUSTER_U_DYN · REPORT

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_CLUSTER_U_DYN`, wave 2026-12-12. Frozen criteria:
`FROZEN_CRITERIA.md`, commit **bd27f3caa5** (committed alone, before any script or number). Branch main;
pathspec commits only. Footings never pooled: canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2.
Information only; adopts nothing; changes no gate word.

**Question.** Give G13a's U-shape a dynamical realization from the record's own machinery, resolve the four
cluster keys it breaks, or prove a scoped no-go — the last framework-move on the G13a row.

## 1 · The answer

**W-mech (the lane word): NO-GO (scoped).** No mechanism of the record's own closed machinery produces the
U-shape layout, and the record's cold-transport class is excluded by an exact obstruction with the numbers
below. **W-keys: FOUR KEYS CANNOT HOLD WITH THE ROW.** **W-scan: FALLS SHORT reproduced** (the frozen 144-run
family of FXG13 A5, recomputed from its stored parts and re-run once per footing).

The scope, exactly: *the record's cold-transport class — the lock `rho = -(m/K) S` with `m` uniform in space,
one counted-once budget `C_rec` at `r_ta`, a comoving formation share, a spherical symmetric region, the
record's own profiles and the A4/A5 accretion history with the gas held and no Lambda; and the static/hold
classes of the record's own equations.* **Not claimed:** a new force, a keyed gate or a new component outside
the lock — CCC1's gated core is exactly such a NEW ASSUMPTION and is reported as one (§4, M5); non-spherical or
multi-dimensional transport; mergers and tides; the Eulerian path with a carrier whose density genuinely rises
outward (FDP1 A1's own "outside the class" clause).

The three frozen words and their numbers:

| word | footing | result |
|---|---|---|
| W-mech | both | **NO-GO (scoped)** |
| W-keys | both | **FOUR KEYS CANNOT HOLD WITH THE ROW** (grid: alpha_req 0.75 / 0.60 > alpha_hold 0.15 / 0.30; interpolated: row 0.62 / 0.51 versus X-COP 0.25 / 0.35) |
| W-scan | both | **FALLS SHORT reproduced**, 0 of 5 KiDS reach in every (mu, phi) cell |

## 2 · The row and what was reproduced (controls K0-K4)

G13a = ZN4's `G-OUT-M3`, |Z| <= 2 in both h cells (h0672, h0686) at an f\*. Base and U-shape cells re-run through
OTA1's driver (read-only, exactly A3's route), both footings side by side:

| footing | job | f\* | h0672 | h0686 | keys passing |
|---|---|---|---|---|---|
| canonical | base | 0.034 | **+4.408134** | **+4.073681** | 12/15 |
| canonical | base | 0.0615 | +4.130 | +3.809 | 12/15 |
| alt | base | 0.034 | +4.407 | +4.070 | 12/15 |
| canonical | U | 0.034 | **+0.551** | **+0.328** | 13/15 |
| canonical | U | 0.0615 | +0.278 | +0.057 | 13/15 |
| alt | U | 0.034 | **-0.299** | **-0.447** | 12/15 |
| alt | U | 0.0615 | -0.629 | -0.775 | 12/15 |

K0 reproduces ZN4's +4.408134 / +4.073681 (1e-6) and X-COP +0.0129 / 0.0750 (1e-4); K1 (IDENT) reproduces the
base to max |dZ| = 0; K3 reproduces A3's four U cells and X-COP (+0.1918 / 0.2090 can, +0.1342 / 0.1561 alt) to
1e-3; K4 total counted once: max |C(r_ta)/C_rec - 1| = 0.0 over every reached cluster. X-COP is identical on
both footings because ZN1's "fs" mode does not take the footing for the KiDS prediction (OTA1), as the record
states.

## 3 · What the U-shape requires (frozen section 1, stated exactly)

U(r) = min(M_b,t Mph(min(r, r_ta)/r_M), C_rec), Mph(x) = sqrt(1/4 + x^2) - 1/2. It is five profile conditions
R1-R5 (C(r_s) = C_rec; zero density on (r_s, r_ta); the law's Mph inside r_s; C(r_ta) = C_rec; non-negative
density) and one dynamical condition: **an inward transfer of the outer charge across r_s at fixed total.**

**It is not a sign-changing profile.** U's density is positive inside r_s and zero outside; no negative charge
is needed anywhere. **It is not intrinsically a two-population mixture.** One population with the right
transport would do; a mixture (A5's phi split, FDP1 A2's carrier) is allowed but not forced. **It is a formation
order plus a transport:** the whole counted-once charge must be inside r_s at z = 0, which means the charge
inside the material near r_s must GAIN relative to its comoving share. Equivalently, the region's charge factor
inside r_s must exceed 1.

Measured requirement (this lane, `u_dyn_chain.py` 652-cluster chain and `u_dyn_profile.py` profile probe; the two
sets give the same picture, r_s 1.13-1.25 Mpc canonical and 1.00-1.14 Mpc alt):

| quantity | canonical | alt |
|---|---|---|
| r_s (chain median) | 1.249 Mpc = 0.215 r_ta | 1.136 Mpc = 0.195 r_ta |
| record C(<r_s)/C_rec | 0.485 (probe 0.494) | 0.460 (probe 0.468) |
| M_b(<r_s)/M_b,t | 0.380 | 0.349 |
| **f_need = C_rec/(X M_b(<r_s))** | **1.84** (probe 1.81; max 3.59) | **2.03** (probe 2.00; max 4.07) |
| required transfer = 1 - C(<r_s)/C_rec | 0.506 | 0.532 |
| edge d ln rho / d ln r at r_s (0.85-1.15 r_s) | median -2.81; max **-1.34** | median -2.55; max **-2.16** |
| density log-slope on (r_s, r_ta) | median -2.58 | median -2.62 |
| rising-density intervals, charge fraction | 0.277 (max 0.907) | 0.254 (max 0.891) |

The last row is reported, not used: the record's stored profile is piecewise linear in ln r, so most local
"rises" are its knots (the interval log-slope is -3 there); the obstruction below uses the *boundary* slope,
which is negative in every cluster (max -1.34 canonical, -2.16 alt).

**The shape's origin is a hybrid.** The inner branch is the static law's own response: Mph(x) is what the
record's static field gives around the baryons, and the static response at r_ta totals Mph(x_ta) ~ 20 per baryon
against C_rec ~ 3.79 — i.e. ~16 per baryon of response beyond r_s that rule 5's counting removes (M6). U-shape
is the static response's inner part plus a budget cut; no single dynamical process of the record produces both.

## 4 · The mechanism search (record's own machinery)

**Hypothesis set used by every number below (printed once, here).** (H1) The record's own cluster chain:
OTA1's driver (084ebe7a54) over ZN4's shapes (beb7848376), gas +0.005 (GS4), f\* 0.034 primary and 0.0615
secondary, h0672/h0686, footings separate. (H2) U-shape exactly as A3's FROZEN_CRITERIA defines it
(e18ae13214). (H3) The one-parameter transfer family C_alpha, a diagnostic. (H4) A5's accretion model and all
its own hypotheses (e3650d4724): Lagrangian shells + Gamma = 2 carrier fluid, the EdS point-seed history, gas
held, no Lambda, mu in {3, 1, 0.3}/Mpc, phi in {1, 0.5}, 384 cells, 0.005-3 r_ta. (H5) FDP1 A1's 1+1 system
and lock, m uniform in space. (H6) The held relation with the baryon potential only (no cold self-gravity).

Seven named mechanisms were searched and measured; every one fails, with numbers:

| id | mechanism (source) | result |
|---|---|---|
| M1 | the record's accretion history: Lagrangian cold shells + Gamma = 2 carrier fluid, the record's EdS point-seed infall, gas held, no Lambda (FXG13 A4/A5, 144 runs; `FXG13_g13a_fix/A5` 6db0d53879) | **FALLS SHORT reproduced.** Best (mu = 3/Mpc, phi = 1): median lift +0.096 / -0.065 canonical against needed +0.439 / +0.269; +0.090 / -0.068 alt against +0.433 / +0.263; short by 0.343 / 0.334; 0 of 5 KiDS reach in every cell; longest time inside U's layout 4.13 / 1.52 Gyr. Attainability alpha(1.42) median -0.169 / -0.189, max +1.773 / +0.974; alpha(3.0) median -0.370 / -0.386; the best SINGLE run's two-sided transfer is 0.550 / 0.550 — one low-mass cluster, while the median moves charge OUTWARD relative to the record's layout |
| M2 | the record's lock/transport: a_c - g_b = S_x = -(K/m) rho_x, any W, m uniform (FDP1 A1 78971c9b92; FDP1 cc11a8aa1d) | **EXACT OBSTRUCTION (matter frame).** FDP1 A1's shellwise bound: with a comoving start, N >= 0 and rho_x <= 0 at each shell, the cold inside a shell that moves with free-falling matter never grows. U needs +0.44/+0.46 of C_rec inside 1.42 Mpc (A1's own quote of A3); f_need = 1.84/2.03 > 1 against FDP1's proved f <= 1 ceiling; the record's edge density falls outward in every cluster (max -1.34/-2.16), so the bound's hypothesis holds there. A1 leaves the Eulerian path with HELD gas NOT DECIDED by sign; that is the path M1 decides numerically |
| M3 | the caustic/formation transport: charge-label map, d_t mu + d_r(v mu) = 0 with no boundary term; the fold an atom at the inner material edge with integrable divergence beta <= 0.9; the formation normalisation delivers the brought charge exactly and selects no amount (QW5_CAUSTIC_TRANSPORT 18b1c63de5; QW5_FORMATION_CONT f63dc6b0f7; QW5_FORMATION_NORM 2bda0187b7) | **NO TRANSFER CHANNEL.** Charge crosses a fixed radius only by material flow; the transport identity has no source; the fold's pile-up is at the inner edge of the falling shell, not a transfer of the outer 0.5 C_rec; the formation normalisation is transport and fixes no layout |
| M4 | the carrier profile: QW5_CARRIER_DYN's derived held carrier C = T^2/(T+u^2) - 1 with compact support u_max = z1/eta, z1 = 4.493409457909064 (9a2f96ec72); QW5_CARRIER_NONHELD / QW5_INNER_MATCH (9db154b619, 183b5fcafa) | **CANNOT BE THE U-SHAPE.** At mu = 198/Mpc and r_ta = 6 Mpc, u_max/r_ta = z1/(mu r_ta) = 3.8e-3, ~50x inside the required 0.2 r_ta; the family's own two-radius window [64/125, 1] already fails the record's six stored pairs (0.2215-0.2221 canonical, -0.1783..-0.1793 alt) |
| M5 | the record's derivable centre-concentrated held component: rho = rho_0 - (m/K)(Phi-Phi_0), Helmholtz core pi/mu (CCC1 97a08d0ad6) | **A NEW ASSUMPTION AND STILL NOT U-SHAPE.** The shape is derivable, but the gate (hot systems only) is not in (A): m is one constant. Its fit wants eta = 10.73 / 9.72 (> the 5.41 budget), scale 0.5-0.8 Mpc, half-mass 1.3-1.9 Mpc (only ~0.4-0.5 of C_rec inside r_s), and it breaks G-OUT-all in every cell (-2.88 .. -3.51) |
| M6 | the static law response itself (SRA1/TPS1; FXG13 A2 d2c77912ea, A3 5a8ad22eed) | **SHAPE YES, TOTAL NO.** The response total at r_ta is Mph(x_ta) ~ 20 per baryon versus C_rec ~ 3.79: ~16 per baryon of response beyond r_s that the budget rule must delete. The response cannot stop at r_s; U-shape is a shape/budget hybrid |
| M7 | the held state of the record's own equations: FDP1 A1 item 4's named next step, rho = rho_0 - (m/K)(Phi-Phi_0), m = mu^2, mu = 198/Mpc (this lane, `u_dyn_held.py`) | **NOT U-SHAPE, BOTH READINGS.** With the baryon potential only (the most spread-out reading, no self-gravity) the held state is a near-uniform ball: C(<r_s)/C(<r_ta) median **0.040 / 0.031** (max 0.178 / 0.142), and at the record's mu its amount is **5.8e4 / 5.6e4 C_rec**; matching the amount needs mu ~ 0.8 / 0.8 per Mpc (a 100-660x ladder below MKV1; X-COP similar). With self-gravity the record's own Helmholtz core is pi/mu = **15.9 kpc = 0.013 r_s**, so the profile fails criterion (d) instead. A1's open step is closed with a number |

**The exact obstruction, stated with its scope.** (i) The lock is exact for any W with m uniform: differentiating
rho = -(m/K)S gives S_x = -(K/m) rho_x, and FDP1 A1's Bernoulli identity gives a_c - g = S_x (both verified as
literal sympy zeros, `u_dyn_sympy.py`). (ii) The record's own layout has its density falling outward at the
transfer boundary in every measured cluster (edge slope max -1.34 canonical, -2.16 alt), so relative to
free-falling matter the cold is pushed OUTWARD exactly where U-shape needs it to overtake inward; the proved
shellwise bound then forbids the required gain, and the demand is f_need > 1 (1.84 / 2.03, max 3.59 / 4.07)
against the proved ceiling f <= 1 in that class. (iii) The Eulerian alternative with held gas is NOT DECIDED by
sign (A1's own word); the record's own accretion family decides it numerically as FALLS SHORT (M1), and the
other five mechanisms supply no transfer channel.

## 5 · The four cluster keys, with numbers (`u_dyn_chain.py`, `u_dyn_results.py`)

The four keys and their frozen thresholds are in the criteria (§3): G-MID-b, G-OUT-all, G-MID-T1 (|Z| <= 2 in
both h cells at f\* 0.034) and X-COP (|mean| <= 0.05, rms <= 0.10). At alpha = 1 they fail exactly as A3
measured: G-MID-b **+2.64 / +2.72** canonical and **+2.46 / +2.56** alt (short); G-OUT-all **-2.04 / -2.08** and
**-2.31 / -2.34** (overshoot); X-COP **+0.192 / 0.209** and **+0.134 / 0.156**; G-MID-T1 **-2.22** (alt, h0672).
The one-parameter transfer family C_alpha = (1-alpha) C_rec + alpha U (budget exact at every alpha) gives:

| alpha | M3 can (h672/h686) | M3 alt | G-MID-b can | G-OUT-all can | G-MID-T1 alt | X-COP can mean/rms | keys4 hold can / alt |
|---|---|---|---|---|---|---|---|
| 0 | +4.41 / +4.07 | +4.41 / +4.07 | +1.07 / +1.24 | +0.82 / +0.81 | +0.39 / +0.59 | +0.013 / 0.075 | yes / yes |
| 0.15 | +3.83 / +3.51 | +3.70 / +3.39 | +1.31 / +1.46 | +0.39 / +0.37 | -0.00 / +0.21 | +0.035 / 0.078 | yes / yes |
| 0.30 | +3.25 / +2.95 | +2.99 / +2.71 | +1.54 / +1.68 | -0.04 / -0.06 | -0.39 / -0.17 | +0.058 / 0.089 | **no** / yes |
| 0.45 | +2.67 / +2.39 | +2.29 / +2.04 | +1.78 / +1.91 | -0.46 / -0.50 | -0.78 / -0.55 | +0.082 / 0.105 | no / **no** |
| 0.60 | +2.09 / +1.82 | +1.58 / +1.36 | +2.01 / +2.13 | -0.89 / -0.93 | -1.17 / -0.94 | +0.109 / 0.127 | no / no |
| 0.75 | +1.51 / +1.26 | +0.88 / +0.68 | +2.25 / +2.35 | -1.32 / -1.36 | -1.57 / -1.32 | +0.138 / 0.154 | no / no |
| 0.90 | +0.94 / +0.70 | +0.17 / +0.00 | +2.48 / +2.57 | -1.75 / -1.79 | -1.96 / -1.71 | +0.169 / 0.185 | no / no |
| 1 | +0.55 / +0.33 | -0.30 / -0.45 | +2.64 / +2.72 | -2.04 / -2.08 | -2.22 / -1.96 | +0.192 / 0.209 | no / no |

**Grid frontier.** canonical: alpha_req = **0.75** (first grid point with both h <= 2), alpha_hold = **0.15**
(X-COP's mean crosses 0.05 between 0.15 and 0.30); alt: alpha_req = **0.60**, alpha_hold = **0.30**. No alpha
passes both; the frozen word is issued on both footings.

**Interpolated crossings (information).** G-OUT-M3 crosses 2 at alpha = 0.553 (h0686) and 0.624 (h0672) canonical,
0.511 and 0.458 alt; X-COP crosses 0.05 at alpha = 0.250 canonical, 0.349 alt; G-MID-b crosses 2 at 0.592 / 0.514
canonical and 0.669 / 0.576 alt. So the row needs alpha >= 0.62 (can) / 0.51 (alt) and X-COP already fails at
0.25 (can) / 0.35 (alt). The gap is 0.37 / 0.16 in alpha.

**Why the four keys cannot follow the row.**
- **X-COP binds first.** Its graded radii lie inside r_s, so it reads U's inner cusp directly; its mean rises
  almost linearly with alpha (0.013 -> 0.192 canonical) and crosses the 0.05 line at 0.25/0.35 — a third to a
  half of the transfer the row needs. This is A3's own reading ("U's inner profile, not its total").
- **G-MID-b binds next on canonical.** The mid-band key reads the annulus that U empties: it rises monotonically
  from +1.07 to +2.64 and crosses 2 at 0.51-0.59 (canonical). Canonical is therefore excluded by G-MID-b as well
  as X-COP. On alt, G-MID-b alone would tolerate the row's crossing (window [0.511, 0.576]); there X-COP alone
  does the excluding — and X-COP is the key whose line has an alternative gas-scale reading (below).
- **G-OUT-all and G-MID-T1 fail later** (near alpha 0.9-1.0): the all-cluster stack overshoots because U's
  Mph(x) ~ x envelope lifts the lower-mass clusters more than the M3 tercile (A2's reading), and G-MID-T1 is the
  weakly-bound alt key.

## 6 · Twins, controls, checks

- **Checks: 33 stored, 0 fail** (`QW5_CLUSTER_U_DYN_results.json`), plus the checker recomputing every word and
  key-table entry (`u_dyn_check.py`: 0 mismatches, CHECKER PASS). K0-K7 as frozen: base, IDENT, the 144-run
  reproduction (K2), an independent rerun of the median KiDS cluster at mu = 3/Mpc, phi = 1 on both footings
  (K2b: d_frac = 0.0e+00), U-shape reproduction (K3), counted-once (K4), endpoint reproduction (K5), the sympy
  zeros and the record's boundary slope (K6), and the held-state test (K7).
- **Twins 3/3 FAIL on content** (`twins/`, `twins.out`):
  - T1 inverted U (C_twin = 2 C_rec - U, negative density): the real chain moves G-OUT-M3 to **+13.19 / +13.15**,
    G-MID-b to +3.06, G-OUT-all to +5.01; rejected on criterion (e) and on the recomputed row;
  - T2 drop a key (G-OUT-all removed): rejected (four-key table incomplete);
  - T3 force the scan (TRANSIENT REACHES U-SHAPE): rejected (the stored runs give 0/5).
- **Controls 2/2 PASS**: byte copy and no-op re-save of the primary results (`CHECKER PASS`).
- **Machinery:** `u_dyn_sympy.py` prints the Bernoulli identity and the lock's sign as literal zeros. Peak RSS
  <= 0.70 GB per chain job; no network; one thread per job. Wall: chain 52 s + 577 s (11 jobs) + 65 s (the twin
  run); scan 116 s; profile probe 69 s; held-state 66 s.

## 7 · What this means for G13a, and what is not claimed

- **The row stays FAILS in the record.** This lane changes no gate word; it supplies the number the ranked
  path P_CLUSTER_U was missing: its one postulate ("a dynamical realization of the inward transfer at f = 1")
  is now tested against the record's own machinery and is **not supplied**. P_CLUSTER_U's falsifier ("A5: no
  dynamical realization in 144 runs") is confirmed, and its key conflicts are quantified: X-COP binds at alpha
  0.25/0.35 while the row needs 0.62/0.51.
- **The only remaining framework-move is a new keyed component** — a cold component keyed on the hot-system
  branch with U's inner shape (not CCC1's fit) and a budget-compatible amount. On the record that is a NEW
  ASSUMPTION (the gate is not in (A); m is one constant), and CCC1's version of it still breaks G-OUT-all.
- **Open, named exactly.** (1) The Eulerian held-gas path with a carrier whose density genuinely rises outward
  over (r_s, r_ta) — a pile-up state outside FDP1 A1's class — is not tested; M1 decides only the record's own
  accretion family. (2) A multi-dimensional (non-spherical) inflow, where the radial density need not fall
  outward everywhere, is outside every statement here. (3) X-COP's line has an alternative reading: the chain
  used GS4's gas scale +0.005; on ZN4's X-COP-gas cell (+0.111) the same chain passes 15/15. Re-reading X-COP
  there would move the binding key on alt (a window [0.511, 0.576] would open on that footing); it would not
  move G-MID-b, which still binds on canonical. That is the owner's re-read, not this lane's. (4) The
  held-state test used the baryon potential only; a self-gravitating held state is bounded by the Helmholtz
  core and fails (d) instead — a full nonlinear held-state solve is the next exact step.
- **What would make it a DYNAMICS FOUND** (not done here): a mechanism meeting criteria (a)-(f) of the frozen
  file on both footings — at least 95% of C_rec inside r_s, the law's inner branch to 10%, no negative density,
  the row passing and all four keys holding. Nothing in the record does; the frontier says the row and X-COP
  cannot both be satisfied by any member of the transfer family.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
