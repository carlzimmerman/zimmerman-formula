# RFF1 result: no relativistic moving front at a fold under the action on record. Behind the fold a front can stop streams that run against each other, but no front adds charge. The clock does not fold at all

2026-12-31, lane 1 of Carl's closure audit. [Frozen page](FROZEN_CRITERIA.md) c4d460213a, sha256 34e5ed303087b7e4e26988925dee9b6a37ff34fdbd0ae6912898ec3d7c15d1ae, committed alone before any program. [Departures](DEPARTURES.md) D1 to D7; none turns a word, but D2 says how F1's word came about. **Information only: adopts nothing, moves no gate word.** kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt, never pooled. Cold dark energy, never a particle. No data were read.

**The word, canonical and alt: A RELATIVISTIC MOVING-FRONT NO-GO,** under the hypotheses K1 to K4 below. a0 enters none of the checks. It enters only one number printed without a vote (Sigma_b*, below).

## What came out

| check (task) | canonical | alt | tag |
|---|---|---|---|
| F1 (1.1): the even clock at a fold of the cold streams | **CLOCK SINGLE-VALUED AT A FOLD** | same | COMPUTED (program fixed after the first run, D2) |
| F1 (1.1): a rule for the state where streams meet | **POSTULATED** (collision law, beside the action) | same | reading of the action |
| F2 (1.2, i): the separatrix d tau/dt' = 1 given by the action? | **POSTULATED** | same | reading of the action |
| F2 (1.2, ii): does it separate falling from trapped charge? | **DOES NOT SEPARATE**: 0 of the falling branch at rate >= 1, at every time, under both normalizations | same | COMPUTED, two programs; PROVED T2, T3 |
| F3 (1.3a): charge through a front | **THE FRONT ADDS NONE** | same | PROVED T1a to T1c (discrete form); Stokes by hand |
| F4 (1.3b): nabla_mu T^{mu nu} = 0 across the front, no surface layer | **NO FRONT AT THE FOLD** | same | PROVED T4a, T4b, T5; COMPUTED (sympy, 3D too) |
| F5 (1.3c): new characteristic directions (G8) | **NO NEW DIRECTION** (nearly a tautology, D6) | same | COMPUTED |
| kill switch (G1, G3, G4, G5, G8, G14) | nothing added, nothing stopped, no NULL | same | |

Lean: `RFF1.lean`, 10 theorems, exit 0, no sorry, only the three standard axioms; `RFF1_TWIN.lean`, each with one sign or inequality turned: 10 of 10 fail ([lean_check.out](lean_check.out)). Sabotages 3 of 3 caught on each footing. A second script with other methods agrees on every word (same author, not blind).

## 1.1 What is dropped, and the equations across a fold

**Dropped from the 29 November no-go (NOGO1 v1.2, zenodo.24651726):** Newtonian order (all below is covariant, with c); spherical symmetry (jump conditions are local, for a front of any shape; the numbers are planar); a single stream (H12). NOGO1's other hypotheses were about v3s's clock charge and are not used.

**The action on record** (Carl's decision of 26 December): S = Int sqrt(-g) [ (R[k] - 2 Lambda)/(16 pi G) + P^m (D_m y + y a_m) - W(|P|) + y nu + kap mu + Q^m D_m kap + zeta^m D_m nu + xi^m D_m mu + (chi P^m + om Q^m) n_m ] + sum over streams Int [ (p_m + m (f y + kap) n_m) dx^m - m j f dphi - (e/2)(g^{mn} p_m p_n + M^2) ds ] + S_matter, with R[k] the slice form of gravity in which K_ij is replaced by k_ij = K_ij - h_ij D_m Lam^m / N. Its equations:

- gravity: Einstein's equations with k in the place of K, sourced by T_streams + T_push + T_matter; T_streams = sum M U U, pressureless (the pools u are rest energy, M = m (1 + u));
- clock: k even on each slice, and -D^2 N + N [k_ij k^ij + 4 pi G (E + S)] = const on each slice;
- push: div P = f rho - nu (calm charge less its mean) and D_m(N y)/N = a0 E(D) P_m/|P| (D = 4 pi G |P|/a0), fixed on each slice;
- streams: speed below 1 against the clock; force of gravity and of f times the push; **f constant along a stream;** m constant;
- beside the action, by hand: the collision law, which at each meeting point keeps the sum of m and of pi_m = p_m + m (f y + kap) n_m.

**Across a fold.** The cold charge is streams, so a fold is where one stream folds over into two; the momenta become many-valued, which the kinetic form allows. **The clock does not fold:** it is not the cold field's phase, as v3s's was, but a field of its own fixed by the elliptic equation above. At a fold E + S grows like |x - x_c|^(-1/2) on one side, which is integrable, so N is continuous with a continuous slope. On a planar slice with Q0 L^2 = 10 and a fold of unit strength, N lies between 0.852671 and 1.424962 at four grids (n = 1e3 to 1e6), the slope's jump across the caustic falls as d^(1/2) (by 2.97 and 3.11 per factor 10 in d; a folded slope would not fall), N is positive everywhere ([out](rff1_lapse_canonical.out)). The second script, with an integral equation in place of differences, gives 2.97 and 2.78 ([out](rff1_check2_canonical.out)). ECS1's C7 saw the same in round clouds.

So the object of NOGO1's loophole, a clock gradient that becomes many-valued behind a fold, does not exist in the action on record. **What the action does not say is where a stream's state changes.** f changes only at meeting points, by the collision law, which stands beside the action: **every junction from falling to standing is POSTULATED.** This matches what ECS1 and LCC24 found at singular points: there the action leaves the clock free; here it leaves the state free.

## 1.2 The separatrix d tau/dt' = 1

A stream's exact clock rate is d tau/dt' = N sqrt(1 - |v - u|^2); to first order, d tau/dt' = 1 is (1/2)|v - u|^2 + H = P with H = 1 - N. **Nothing in the action reads it:** the stream's proper time sets no term that changes f. POSTULATED.

**As a rule it does not separate.** Where N < 1, every stream has a rate below one, whatever its speed (T3). And N <= 1 wherever the slice's source is at least its background value: a discrete maximum principle for the clock's own equation (T2a, T2b; checked on 50 random sources, largest N 0.4945). In a planar collapse (4096 sheets, exact until the first crossing, then a sheet program, energy kept to 1.5e-7) the branch still falling into the fold has d tau/dt' < 1 for **every** sheet, at crossed fractions 0.1, 0.3 and 0.5, under both normalizations of the clock (N = 1 at the background source; N averaging 1 over the box). Rate - 1 on it runs from -1.8e-9 to -4.7e-10. Trapped charge is below one too (all of it). The second script (RK4, Fourier lapse, 2048 sheets) gives the same ([out](rff1_separatrix_canonical.out)).

So the rule would call the infall trapped before it meets anything. But on such charge the action allows no change of state at all (no meeting). As a junction at the fold, the separatrix is empty.

## 1.3 The three checks

**(a) Charge: THE FRONT ADDS NONE.** The cold charge current is conserved off meeting points (m constant on each stream) and at them (K2). Stokes' theorem on the world tube of the flow lines of an uncrossed shell fixes the charge inside on every slice, for any front inside it, at any speed (faster than light too), of any shape, in any space-time. Discrete form in Lean: T1a to T1c. In the sheet program, a random change of state at every meeting (512 sheets) leaves the charge between the innermost uncrossed sheets equal to their Lagrangian charge, difference 0 ([out](rff1_charge_canonical.out)). If a change of state also changes m (sabotage S3), the check fails: the charge inside is off by 6.4e5 of itself, since m grows at every meeting.

So a front cannot mend a shortfall of the AMOUNT of cold charge a body holds; only the flow brings charge. The 0.95 to 6.8 / 1 to 12 per cent of the brief are CSD1's numbers for v3s's clock charge, which is not the charge of this action; they are quoted beside, not graded. Printed without a vote: a standing calm sheet on the law (planar) needs more than the cosmic 5.41 per baryon below 4 pi G Sigma_b / a0 = 0.0295, **Sigma_b* = 1.58 Msun/pc^2 (canonical) / 1.90 Msun/pc^2 (alt)**. Below that no front can supply it.

**(b) Energy and momentum: NO FRONT AT THE FOLD.** With no surface layer, nabla_mu T^{mu nu} = 0 across a front is [T^{mu nu}] N_nu = 0 and [J^mu] N_mu = 0. Bounded forces (gravity, the push on calm charge) drop out of the jumps. The push and clock fields are continuous there (K4). At a fold the two branches that meet move with one velocity. With pressureless standing charge behind the front, the only solution is **V = v, sigma = 0, n' = 0** (T4a, T4b; sympy, also with a velocity along the front in three dimensions). A front at the fold stands no charge. The root-finder of the second script, from 1500 random starts on 300 random states, finds only roots with |sigma|, |n'| < 1.2e-9. If a pressure is put in by hand behind the front (sabotage S1), a front appears (V = -v). So the no-go hangs on K1, the record's pools having no pressure. Known answer: an ideal gas behind the front gives the strong shock on a wall, compression 4.0000 and front speed -0.3333 v.

**Behind the fold** two streams run against each other, and fronts exist: V = sum e g v^2 / sum e g v, with sigma > 0, n' > 0 and |V| < 1 in 2000 of 2000 random pairs. Their pools run from 2.6e-11 to 4.9e-7, about v^2/2 and never negative. They are the collision law's sticking. They stand only charge that is already there (a). When the pair's momentum is zero they do not move at all: all of it stops in place at once. The energy of infall goes into the pools as rest energy (T5: p' = p + delta n gives M'^2 = M^2 + 2 delta E + delta^2). It stays in the body and leaves nowhere, so RFM3's known weak point, heat turned into field and pool energy, stands.

**(c) Well-posedness: NO NEW DIRECTION.** A change of state changes only sources: f stands in no principal part of the gravity, clock, helper or push equations (sympy: their derivative with respect to f is 0). f is carried along streams, so its characteristics are stream lines, slower than light against the clock. This adds nothing to G8, whose word for the action itself stays NOT DECIDED. **Kill switch:** no junction here needs a new term, so none can touch G1, G3, G4, G5, G8 or G14. Nothing is stopped and no NULL is logged.

## 1.4 The no-go, with its hypotheses

**Hypotheses.** K1: the matter of the action on record, pressureless streams, pools as rest energy. K2: the collision law's class, with the sum of m and of pi kept at each meeting. K3: no surface layer on the front. K4: push and clock continuous across it, as elliptic fields with integrable sources. No symmetry, no Newtonian order, any number of streams.

**Statement.** (i) No front changes the charge in a world tube bounded by uncrossed flow lines. (ii) No front at a fold stands charge behind it. (iii) Behind the fold, fronts exist only where streams run against each other; they stop charge already there. (iv) The clock does not fold. The clock-rate separatrix is not in the action and, as a rule, labels the falling branch trapped.

So NOGO1's last door, "a relativistic moving-front solution is not computed", is closed for the action on record under K1 to K4.

**Outside it, not covered:**
- a standing state with pressure: a front then exists (S1), and pressure then carries the weight off the law, as SHK1 found for v3s;
- a surface layer: the stopped charge would be a sheet, not the law's spread-out layout;
- a new term: then every gate named in the kill switch must be read again;
- cusp lines and higher folds in three dimensions, whose density is still integrable but whose regularity I did not work out;
- the full three-dimensional evolution;
- the existence of solutions.

## What it changes, and what not

- No failure on record moves (small satellites, the Milky Way, galaxies in clusters). By (i), no front can mend one that is a shortfall of amount; a failure of layout within the charge a body holds is not addressed here.
- No gate word moves. CLO1, the kicked-clock lanes, CSD1 and CPF1 are not rerun.
- Not a derivation of anything. The law, a0 and kappa are untouched.

## Expected before, and found

| | expected | found |
|---|---|---|
| CLOCK SINGLE-VALUED | 0.9 | yes (after D2) |
| POSTULATED (both) | 0.95 | yes |
| DOES NOT SEPARATE | 0.8 | yes, by the widest margin (0 of the falling branch) |
| THE FRONT ADDS NONE | 0.95 | yes |
| NO FRONT AT THE FOLD | 0.8 | yes |
| NO NEW DIRECTION | 0.85 | yes |
| lane word: the no-go | 0.7 | yes |

## Limits

- F1's word came from the program as fixed after its first run. The first run missed line (b) by rounding on its finest grid: 2.64e-6 against 1e-6 (D2). By the letter of the first program it read CLOCK FOLDS; a strict reader may keep that. The slope line was met in both runs, and the second script agrees.
- The numbers are planar. The jump conditions hold for a front of any shape, because they are local. Stokes' theorem and the derivation of the field equations are by hand, not in Lean. The Lean file covers the algebra and finite sums only.
- The planar collapse runs in a static background; its times (27 to 39 Gyr) are not a history (D5). Only signs are read.
- F3's sheet check and F5's symbol check are close to tautologies (D6). Their content is the proofs.
- No reader other than the author has checked this page.

## Files

`rff1.py` (sha256 588778957c29b948c690eb9a8aaf32edf229b11bbba61b5f8c91dc97c634c0c9), `rff1_check2.py` (86840919c5fcf5821507daf645aa2b12dd07a62c4d488f5befd33cc62b6317e0), `RFF1.lean` (67b4b94d0b71ef5df7d97601d76bbc61b024b53a46647ae702d2cedbe84db2fd), `RFF1_TWIN.lean` (528db6a7f5bbd32a0b11c28dca075ba8600d52befd1857bc3b1b2fe97a1e2099), `lean_check.py`, `run_all.sh`. Outputs: `rff1_{lapse,separatrix,charge,jump,symbol,sabotage}_{canonical,alt}.out`, `rff1_check2_{canonical,alt}.out`, `lean_check.out`. Run again: `./run_all.sh` from this folder, about 3 minutes.

Termination line: RFF1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
