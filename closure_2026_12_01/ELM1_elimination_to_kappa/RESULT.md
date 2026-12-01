# ELM1 RESULT: does process of elimination leave kappa = 1/2 alone?

**Word: 1/2 ELIMINATED ON PROVEN PREMISES.** Applying only the proven, data-free eliminators to the whole candidate
space (D = 4, one coupling, π-parity) leaves 25 values, and 1/2 is not one of them. Adding the measured window leaves
four: 0.326, 0.418, 0.461 and 0.564. kappa = 1/2 survives only if premise A (Newton's constant) is added. With premise A
and the window, 1/2 is the sole survivor on both footings at 2 sigma. So elimination does not derive 1/2. It reduces
the question to one binary premise: is the a0 sector's coupling π-even (Newton's constant, giving 1/2) or a
field-equation coupling (π-odd, giving one of the four)?

Criteria: CRITERIA.md, frozen and committed alone (e683f9fb99) before any script; sha256 in CRITERIA_SHA256.txt. No
amendments. Script elm1.py (imports KPE1's kpe1.py unchanged); output elm1.out / .json, exit 0. MUTATE run
elm1_MUTATE.out / .json exits 1 as required. Lean ELM1.lean compiles (compile.txt, exit 0); ELM1_MUTATE.lean (two facts
flipped) fails with 2 errors (exit 1). kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED.
Adopts nothing.

## The elimination, step by step

The candidate space is KPE1's grammar at D = 4: 2562 premises, 511 distinct kappa values.

| stack | eliminators | survivors, canonical 2 sigma [0.227, 0.607] | survivors, alt 2 sigma [0.189, 0.501] |
|---|---|---|---|
| S0 | window only | 51 values | 51 values |
| SF | D = 4, one coupling, π-parity (no data) | 25 values, from 0.326 to 63.0; **no 1/2** | (same, data-free) |
| SP | SF + window | **0.326, 0.418, 0.461, 0.564** | 0.326, 0.418, 0.461 |
| SA | D = 4, one coupling, premise A + window | **1/2** | 1/2 |
| SN | D = 4, one coupling, Poisson + window | 0.564 | none |

The survivors, with their premises and their pulls against each footing's measurement (CFG493: canonical
0.417 +- 0.095, alt 0.345 +- 0.078):

| kappa | premise | kappa^2 | pull, canonical | pull, alt |
|---|---|---|---|---|
| 0.326 | Raychaudhuri coupling, rate / 2 π | 1 / (3 π) | -0.96 | -0.25 |
| 0.418 | Ricci coupling, Gauss-ball field | π / 18 | +0.01 | +0.93 |
| 0.461 | Friedmann coupling, rate / 2 π (Gibbons-Hawking reduced wavelength) | 2 / (3 π) | +0.46 | +1.48 |
| 0.564 | Poisson coupling, rate / 2 π | 1 / π | +1.55 | +2.81 |
| **0.500** | **Newton's constant, horizon surface gravity (premise A)** | **1/4** | **+0.87** | **+1.99** |

At 1 sigma the canonical footing leaves SP {0.326, 0.418, 0.461} and SA {1/2}. The alt footing at 1 sigma leaves SP
{0.326, 0.418} and nothing under premise A. At 3 sigma, premise A also admits 1/(2 π) = 0.159.

## What this means

- **Deduction cuts against 1/2, not for it.** The only data-free eliminator that discriminates is π-parity, which PID1
  and QLR1 proved for GR + rho and for loops. It removes exactly the Newton's-constant family, which is the family that
  contains 1/2. Every other proven constraint (D = 4, ħ-free, one coupling) leaves 1/2 in.
- **The whole question is now one premise.** Is the a0 sector's density coupling π-even (Newton's force constant: the
  coupling the deep law g^2 = a0 g_N and the BTFR use for a point mass) or π-odd (any field-equation coupling, which is
  what a density actually enters GR through)? Premise A says the first. Nothing proven says either. The "one coupling
  the deep law uses" argument (D4F1) points at Newton's constant for point masses, but a density enters Newtonian
  gravity through Poisson's 4 π G, and that branch (SN) gives 0.564, not 1/2.
- **Data cannot decide yet.** All five candidates sit within 2 sigma on the canonical footing (0.564 at +1.55).
  Separating 1/2 from 0.461 at 3 sigma needs about 2.8 % on a0 (record k03). The current measurement is 25 % in kappa,
  roughly 3x too coarse at best (KC1 section 2).
- **Caution on 0.418.** It sits at +0.01 sigma, but it comes from an unusual pairing (Ricci coupling with a Gauss-ball
  field). It is one member of a menu that the window was applied to after the fact. It is reported, not proposed.

## Checks

- Known answers KA1-KA6 pass:
  - the D = 4 couplings (c7 = 1, c1 = 4 π, ...);
  - c2.V5 = 0.460659;
  - c7.V2 = 1/2;
  - parity: 4 π is odd and 1/4 is even;
  - the 2 sigma window [0.227, 0.607];
  - KPE1's own known answers.
- Twins bite:
  - TW1: dropping parity brings 1/2 back into SP.
  - TW2: 8 π -> 4 π moves SP to {0.230, 0.295, 0.326, 0.399, 0.564, 0.591}.
  - TW3: a planted window 0.5 +- 0.005 leaves SA {1/2} and SP empty, so the engine does isolate a value when one is
    isolated.
- One Lean fix: two theorem names clashed with Mathlib's odd_pos / odd_neg and were renamed. No statement changed.

## Limits

- The grammar is KPE1's: single-step constructions, a fixed list of conversions, and at most one dressing ratio (SF and
  SP use none).
- π-parity is proven over PID1's and QLR1's grammars, not over all of physics. Non-perturbative factors e^(-X) with X
  free are continuous and therefore a TRADE (K080, K089, K144, K147, K358, K668). A non-geometric normalisation that
  makes the coupling π-even is exactly premise A, and it is not ruled out.
- The window rows are a selection (data). The word rests on SF, which is data-free.

## Register

Row K853 (family PS, class menu with SP's four values, half 0) is appended to kappa_attempts_register.csv in a separate
commit.
