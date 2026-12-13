# QW4 HCK1 JUNCTION — departures from FROZEN_CRITERIA.md (criteria origin 5bb5e36a80)

Each entry names what the criteria said, what was done, and why. No threshold, no graded word, and no footing
changed. A departure that weakens a check is not allowed; none here weakens one — D1 and D3 replace a check with a
stronger exact one and D3 adds a twin that bites where the frozen twin cannot.

## D1 (Method B: Schur-Cohn, not Routh-Hurwitz)

The criteria named Method B as "exact Routh-Hurwitz on P = p * conj(p o conj)". Routh is implemented
(`qw4_core.routh_rhp`, validated on the M4 controls) and is computed at every graded point, but it is
**degenerate everywhere in the graded sets**: every junction polynomial has real roots in ± pairs, so the norm
polynomial P is self-reciprocal and the Routh first column carries an exact zero (the classical zero-row signal,
which here means "± pair", not "axis root"). Its count is therefore undefined at those points and is reported as
`routh_degenerate = True`, `nC = None`.

Method B is therefore the exact **Schur-Cohn** count: Möbius `lambda = (w+1)/(w-1)` maps `Re lambda < 0` to
`|w| < 1`; the Schur-Cohn recursion counts the zeros in the disc with exact Gaussian-rational comparisons and no
floating point; a `|a0| = |an|` tie is resolved by the exact ±eps strip certificate (count roots with
`Re < -eps` and with `Re < +eps` for `eps = 1e-8, 1e-16, 1e-24, 1e-32`; equality certifies no root in the strip).
This is a standard exact root-count with the same status as Routh (each count is an exact integer decided by
rational comparisons), and it is independent of Method A (Rouché certification of Newton-polished seeds).
Methods A and B agree at **every** graded point (5,740 points: C1 5,580, C2 512, C3 32, plus the M4 controls).
No threshold changed.

## D2 (C2 ran over 64 states, a superset of the frozen 16)

The criteria's C2 said "the 16 corner states of the binary factors (a, H_l, gamma, P0, A0 at both values)". Five
binary factors are 32 states, and the run's loop over the frozen grid includes H_t and Q0 at their frozen values:
it evaluated **64** states x 2 eta x 4 s-corners = 512 points, a strict superset of the frozen set. All pass
(`nA = nB = nd = 3`, every root certified). The criteria's "16" was an arithmetic slip; the word is unchanged and
the extra states only strengthen it.

## D3 (M1: the frozen transverse kinetic flip does NOT bite; the ghost is planted in the propagated field)

Frozen M1: flip the transverse sign in `W = -(1/2)(H_l u_x^2 + H_t u_y^2)`. Measured: `kin` (A5's clock-block
leading coefficient) 3.5228e3 -> 3.5228e3, the diagonal s^2 coefficients [-1, 0, 0, -0.125] unchanged, R-S1
BOUNDED, KL subset ratio 1.000 -> **NO BITE**. The same is true of the longitudinal flip (M1l): `kin` 3.4397e3,
diagonal unchanged, KL 1.000 -> **NO BITE**.

Reason: in this frozen model `u_x` and `u_y` carry **no time kinetic term** — their diagonal s^2 coefficients are
0 at `eta = lam = 0` (`W` is a potential/mass term, not a kinetic one), so a sign flip in `W` is a tachyonic
potential sign, not a ghost. The ghost direction of the model is the metric proxy's kinetic term. The criteria
were wrong in choosing the transverse field; this departure says so, as the brief requires.

Added twin **M1g** (the ghost that a propagated field can carry): flip the metric proxy,
`(sE/16K)(h_t^2 - |grad h|^2) -> -(sE/16K)(h_t^2 - |grad h|^2)`. Measured: diagonal h coefficient -0.125 ->
**+0.125** (a sign flip against the healthy model), and the KL subset ratio falls to **6.221e-7**, below the 1e-6
zero line -> **BITES** on both the ghost check and the KL rule. M1t and M1l are reported NO BITE in MUTATE.md.

## D4 (M2: superluminality is not an instability; the catcher is the spectral speed)

Frozen M2 hoped the R-S1 growth class or the KL verdict would catch the planted `c_h = 2`. A superluminal mode has
`s = ± i c k` (no growth), so it **cannot** flip a growth class and **cannot** make the Lopatinskii determinant
vanish; R-S1 stays BOUNDED and the KL verdict stays HOLDS by construction. Measured: the KL subset ratio moves
1.000 -> 0.8578 (14.2% relative), so the KL determinant does see the change, but the decisive check is the
**spectral fastest speed** `v_max = max |Im s| / k` over the dispersion roots at k = 1e4: healthy **1.000000**,
M2 **2.000000** (threshold <= 1) -> **BITES**. The criteria's "R-S1 flips or KL moves" is satisfied only in the
"KL moved" half; the graded number for superluminality is `v_max`, added here as a stated extension.

## D5 (h-sector c_h^2 diagonal proxy is contaminated; not graded)

The naive diagonal ratio `c_h^2 = (k^2 coefficient)/(s^2 coefficient)` of `M[3,3]` reads **2.76** for the healthy
model, not 1, because `h` mixes with `phi` through `K(Q) = a(Q-1)^2` (`h` enters `(Q0 + eps phi_t)^2 (1 + eps h)`).
It is reported as a beside number only and never graded; the graded superluminality number is the spectral
`v_max` (D4), which reads exactly 1.000000 for the record's L2.

## D6 (the coalescence locus has no exact double root)

The criteria's coalescence rule anticipated a double root at `lambda0 = -sqrt(H_l/H_t) eta` and a generalized
Lopatinskii determinant `Delta_J`. Exact evaluation in `Q(sqrt 2)` gives `p(lambda0) != 0` and `p'(lambda0) != 0`
at every ladder eta, and `deg gcd(p, p') = 0` at every eta: the A4-D2(ii) "coalescence" at `s-hat = 1` is an
**avoided crossing**, not a degeneracy, in the exact pencil. No generalized determinant is therefore needed; the
standard certificate at the locus is reported and `Delta_J` in the results JSON is that standard determinant.
This is a departure from the anticipated mechanism, not from the pass rule.

## D7 (the ladder's minimiser sits on the frozen box boundary)

At every eta the minimum of `|Delta|` on the frozen scan is at a corner of the box, `s-hat = (1.000, -1.50)`, and
the local refinement (9 x 11 points within ±0.02 / ±0.05 of it, clipped to the frozen box) found no smaller value.
No minimisation outside the frozen box was performed (the criteria confine the window).

## D8 (runtime and precision)

The exact path costs about 0.01 s per root count (Method A + B + Routh) and about 0.03-0.06 s per certified
determinant at 60 digits; C1 (5,580 counts) took 87 s, the Q2 run 125 s (with the two beside sections), the MUTATE run 65 s
per pass, the verification run 7 s. Determinants are evaluated at 60 and 100 digits; the relative agreement at every graded
minimiser is 0.0e+00 to the printed precision (line 1e-25). `abs(Delta)` is checked to be basis-independent
(reordering and a fixed unitary mix of the stable basis: worst relative 1.75e-75, line 1e-20; `qw4_verify` V4). The residual `|M(lambda_i) v_i| / (|M| |v_i|)` at the
certified roots is <= 1e-74 at 60 digits (line 1e-40).

## D9 (termination line in every deliverable; .out footers)

The wave brief requires the termination line at the end of every deliverable file. The prose files, the scripts
and the captured `.out` files carry it verbatim; in the `.out` files it is a footer appended after the run (no
line of captured output was altered, and no number moved). The machine-readable JSON files cannot carry a comment:
the aggregate `QW4_HCK1_JUNCTION_results.json` carries the line in its `termination` key, and the phase JSONs
(`qw4_counts*.json`, `qw4_kl.json`, `qw4_mutate.json`, `qw4_verify.json`) are raw data with the line omitted.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
