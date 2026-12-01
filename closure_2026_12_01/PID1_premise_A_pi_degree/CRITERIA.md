# PID1 frozen criteria: can premise A (the a0 sector sees G rho, not 8 pi G rho / 3 or 4 pi G rho) come out of GR plus rho?

Frozen 2026-12-01, committed alone before any script or number of this lane exists. Never edited; any change is a new
dated section in AMENDMENTS.md, marked "before any graded number" or POST HOC. A derivation search under
`campaign_fresh_gravity/CFG894_kappa_campaign_ledger/KAPPA_CAMPAIGN_RULES.md`. Footing: rho = rho_DE (symbolic). kappa =
1/2 and 5.41 FITTED. Cold dark energy is a gravitating field component, never a particle. Footings never pooled. Rule 6
stays ADOPTED. Adopts nothing. Premise A is not used as an input; it is the thing tested.

## 0. Why, and what the record holds

SGL1 (closure_2026_11_30/SGL1_surface_gravity_at_L, origin 06b4a1a125) showed D4F1's last premise is premise A in
spacetime form. The owner asked to attack premise A.

Record, checked first:
- KAPPA_CLOSURE_2026-11-03 (KC1) section 1: every field equation that supplies a length from rho supplies it with a
  geometric factor (8 pi G / 3, 4 pi G, J = 3/(8 pi)); premise A "would need a non-geometric principle" (section 6,
  K843: "structural observation, not a theorem").
- CFG263 / L4 and the rules' class `odd`: routes using only a0 and H have kappa^2 in Q pi^odd, so exact 1/2 is impossible.
  Density routes are class `any` (kappa^2 in Q pi^k) and "can give 1/2", i.e. only if k = 0.
- KT2 / KT3: in the chi^2-portal action kappa = 1/(2b), b = 1 is premise A; fixing b needs DU = 8 pi, unset.
- KPE1: premise A is D = 4 specific (force-law coupling = G only at D = 4).
- SGL1: every rho-sourced horizon has kappa^2 in Q pi.

What is new: a theorem, not an observation, over a stated grammar of every way rho enters through GR (local curvature
invariants of the background, Poisson / Gauss-law constructions, horizons), giving each construction its pi-degree j
(kappa^n = algebraic x pi^j); and a named list of the extra ingredients that would supply j = 0.

## 1. Grammar (fixed now). Units G = c = rho = 1; kappa = a / (c sqrt(G rho)).

Background: FRW with a single fluid of density rho and rational w in {-1, -2/3, -1/3, 0, 1/3, 2/3, 1}
(H^2 = 8 pi G rho / 3, dH/dt = -(3/2)(1+w) H^2), and the static uniform medium for Gauss constructions.

- **L (local curvature).** Accelerations c^2 |I|^(1/(2k)) for each background invariant I of length dimension -2k:
  L1 H^2 (k = 1), L2 |dH/dt| (k = 1), L3 Ricci scalar R, L4 R_ab R^ab (k = 2), L5 Kretschmann (k = 2), L6 Raychaudhuri
  (rho + 3p) term 4 pi G (rho + 3p) / 3 (k = 1), L7 c |dH/dt| / H, L8 Hayward-Kodama surface gravity. Each with
  rational prefactors {1, 1/2, 2} (prefactors do not change j).
- **G (Gauss / Poisson).** a = 4 pi G rho V / A for a region of volume V and boundary area A, at a length ell:
  regions ball, cube, cylinder (h = 2R), half-ball; lengths ell from the local list: Hubble c/H, de Sitter sqrt(3/Lambda),
  Einstein static c / sqrt(4 pi G rho), Jeans with c_s = c (sqrt(pi / (G rho)) c). Also the Poisson rate c sqrt(4 pi G rho).
- **H (horizons).** SGL1's fixed-parameter values, imported from sgl1.json (not recomputed).
- **C (control, circular).** The same Gauss constructions at ell = c / sqrt(G rho), flagged CIRCULAR: that length is
  premise A itself (rules section 2), so a j = 0 here does not count.

For each construction: kappa, the smallest n in {1, 2, 4} and integer j with kappa^n / pi^j free of pi (checked
symbolically: the quotient contains no pi), and whether kappa = 1/2.

## 2. Words (frozen)

- **PREMISE A NOT REACHABLE FROM GR + RHO**: every non-circular construction has j != 0. Then kappa = 1/2 would make pi^j
  algebraic, which Lindemann (1882, pi transcendental) forbids; the j = 1 rational case is certified in Lean from
  irrational_pi. Reported beside it: the j of each construction, the smallest j seen, and the list in section 3.
- **PREMISE A REACHABLE**: some non-circular construction has j = 0 (whatever its value). Then that construction is a
  candidate, and its value, determinacy and a second prediction (S4) are required before any claim.

## 3. What premise A would need (reported, graded by the same pi-degree, no word of its own)

Ingredients outside GR + rho that carry pi^-1 and could cancel GR's pi: N1 a Green's-function normalisation 1/(4 pi) in
the a0 sector's own field equation; N2 a unit convention (Gaussian G = 1 against reduced 8 pi G = 1); N3 a direct
algebraic portal lambda rho in the a0 sector (lambda free: TRADE under S6); N4 a solid-angle average 1/Omega_2 of a flux;
N5 Bekenstein-Hawking surface gravity c^4 / (4 G M) with a pi-free mass M. Each reported with: does it cancel pi, is the
cancelling factor forced or chosen, and which record row already holds it.

## 4. Known answers (all must pass, else NOT EVALUABLE)

- KA1 L1 at w = -1: c H = sqrt(8 pi / 3) = 2.894 (K327), j = 1 with n = 2.
- KA2 de Sitter Ricci scalar R = 4 Lambda = 32 pi G rho / c^2.
- KA3 de Sitter Kretschmann = 8 Lambda^2 / 3.
- KA4 Gauss ball at radius ell reproduces Newton's (4 pi / 3) G rho ell.
- KA5 one half of the Poisson rate, (1/2) c sqrt(4 pi G rho), gives sqrt(pi) = 1.772 (KC1).
- KA6 the H-part values match sgl1.json (A1 2.894, A3 1.447).

## 5. Twins (separate MUTATE run; the scorer exits 1 when every twin bites)

- TW1: Einstein's 8 pi G replaced by 8 G (pi removed from the field equation). Some L construction must then have j = 0.
- TW2: Gauss's 4 pi G replaced by G. Some G construction must then have j = 0.
- TW3: the circular control C counted as non-circular. The word must flip to PREMISE A REACHABLE.

## 6. Lean

PID1.lean (Mathlib, `lake env lean` in fable_independent_2026/lean_2026): for rational q, q pi != 1/4 and q pi != 1/2
(the j = 1 cases, from irrational_pi); V/A rational multiples of the length for ball (1/3), cube (1/6), cylinder h = 2R
(1/3), half-ball (2/9); the Gauss constructions' j at each length as exponent arithmetic. Higher j cases cite Lindemann
(not in Lean). PID1_MUTATE.lean (a fact flipped) must fail.

## 7. Register and reporting

One row K851 (family PS, class per word) in a separate commit; kappa_campaign_lee.py rerun.
Allowed: "premise A cannot come from GR plus rho over this grammar; it needs an ingredient carrying 1/pi". Forbidden:
"kappa derived", "premise A refuted" beyond the grammar.
