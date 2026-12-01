# ELM1 frozen criteria: does process of elimination leave kappa = 1/2 alone?

Frozen 2026-12-01, committed alone before any script or number of this lane exists. Never edited; any change is a new
dated section in AMENDMENTS.md, marked "before any graded number" or POST HOC. Under
`campaign_fresh_gravity/CFG894_kappa_campaign_ledger/KAPPA_CAMPAIGN_RULES.md`. kappa = 1/2 and 5.41 FITTED. Cold dark
energy is a gravitating field component, never a particle. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

## 0. Why

The owner (2026-12-01): "we need to use deductive reasoning and process of elimination to derive k 1/2 ... i dont care
if we have 1000+ attempts". The lanes so far each tested one mechanism. ELM1 instead takes the whole candidate space
and applies every constraint the record has established, one at a time, to see what survives.

Rules note, stated before any number: the measured window is data. Under rules section 2 a measured kappa may not sit
upstream of a derivation. An elimination that uses the window is therefore a SELECTION, registered as class `obs`. The
word "derived by elimination" is reserved below for the case where the data-free eliminators alone leave 1/2.

## 1. Candidate space

KPE1's grammar (closure_2026_11_30/KPE1_kappa_premise_engine/kpe1.py, imported unchanged) at D = 4: 7 couplings (c0
bare G, c1 Poisson, c2 Friedmann, c3 Raychaudhuri, c4 Lambda, c5 Ricci, c7 force law) x 6 conversions (V1 rate, V2
horizon surface gravity, V4 x 2 pi, V5 / 2 pi, V6 Gauss ball, V7 escape) x dressings. 2562 premises. Non-perturbative
factors e^(-X) with X free are continuous (TRADE under S6, record K080, K089, K144, K147, K358, K668) and are not in it.

## 2. Eliminators (each with its source and status)

| id | eliminator | source | status |
|---|---|---|---|
| X1 | D = 4 | D4F1 (7 data-free routes) | proven, conditional on named assumptions |
| X2 | one coupling, no dressing (a second coupling ratio is a second choice) | Occam, declared | assumption |
| X3 | pi-parity: a GR + rho construction has kappa^2 = algebraic x pi^odd | PID1 (84 constructions), QLR1 (loops) | proven over those grammars |
| X4A | the coupling is Newton's force constant (c0 / c7): premise A | KC1 | NOT proven (PID1: not reachable from GR + rho) |
| X4N | the coupling that turns a density into a Newtonian field (Poisson, c1) | g_N's own field equation | assumption |
| W | measured window, canonical: 0.417 +- 0.095 (CFG493), 2 sigma [0.227, 0.607]; alt: 0.345 +- 0.078, 2 sigma [0.189, 0.501]; 1 and 3 sigma as robustness | CFG493 | data |

Stacks, all evaluated:
- S0 data only: W on the full grammar.
- SP proven: X1 + X2 + X3 + W.
- SA premise A: X1 + X2 + X4A + W.
- SN density-Newtonian: X1 + X2 + X4N + W.
- SF data-free proven: X1 + X2 + X3 (no W).

## 3. Words (frozen)

- **1/2 DERIVED BY ELIMINATION**: SF leaves exactly {1/2}. (Data-free; this would be a derivation under the rules.)
- **1/2 SELECTED BY ELIMINATION**: SP leaves exactly {1/2} on both footings at 2 sigma.
- **SHORT LIST WITH 1/2**: 1/2 is in SP with other survivors.
- **1/2 ELIMINATED ON PROVEN PREMISES**: 1/2 is not in SP. Then reported: SP's survivors, SA's and SN's survivors, the
  one premise that separates them, and the precision a measurement needs to separate SP's survivors from 1/2
  (record k03: 2.8 % for 1/2 against 0.461).
For every stack: the surviving values, each with its premise label and its pull against each footing's measurement.

## 4. Known answers (all must pass, else NOT EVALUABLE)

- KA1 at D = 4: c0 = c7 = 1, c1 = 4 pi, c2 = 8 pi / 3, c3 = 4 pi / 3, c4 = 8 pi, c5 = 32 pi.
- KA2 c2.V5 = 0.460659 (KPE1 KA4; the Gibbons-Hawking reduced-wavelength value).
- KA3 c7.V2 = 1/2.
- KA4 X3 classifies c1.V1 (kappa^2 = 4 pi) as odd and c7.V2 (1/4) as even.
- KA5 the canonical 2 sigma window is [0.227, 0.607].
- KA6 KPE1's own known answers pass on import.

## 5. Twins (separate MUTATE run; the scorer exits 1 when every twin bites)

- TW1: SP without X3. 1/2 must reappear among the survivors.
- TW2: Einstein's 8 pi replaced by 4 pi (KPE1's MT1). SP's survivors must change.
- TW3: a planted window 0.5 +- 0.005. SA must leave {1/2} and SP must leave nothing.

## 6. Lean

ELM1.lean (Mathlib): the D = 4 couplings; c7.V2 = 1/2; X3 on the rational part (kappa^2 = q pi never 1/4, from
irrational_pi; kappa^2 = q / pi never 1/4); the window membership of the rational survivors. ELM1_MUTATE.lean (a fact
flipped) must fail.

## 7. Register and reporting

One row K853 (family PS, class obs if the word rests on W, else per word) in a separate commit; kappa_campaign_lee.py
rerun. Allowed: the word, with every eliminator's status. Forbidden: "kappa derived" unless the first word holds.
