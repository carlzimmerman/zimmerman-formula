# SHO22 rounds 2 to 4: one premise changed at a time, each written before its number

## Round 2 (after the proof of A1 and the values of A2 to A6 were expected to be of order 1)

| id | parent | premise changed | V |
|---|---|---|---|
| A2c | A2 | a continuous flow in place of whole steps: V = Int_1^inf 2U(1/t) dt | number |
| A3c | A3 | start at the horizon field s = cH/a0, s^2 = V/3, not at infinity | root of Sum_{n>=0} (s/(1+ns))^2 = 3 s^2 |
| A5c | A5 | same change | V = s^2 = V/3: only V = 0 expected |
| A5d | A5c | three directions, each loses s^2 | V = V: expected free |
| B2z | B2 | loss of power 1 + n in place of 2 | shape x/(1+n x^n)^(1/n), scale adjusted; test with SHO14's n |
| B2v | B2 | the layer law is a smooth law for a VECTOR, so odd in the pull | does the quadratic term survive? |

## Round 3 (the loss as the source of V)

| id | parent | premise changed | V |
|---|---|---|---|
| B9 | B6 | the energy lost, x^2 - p^2, is stored and is the dark energy | needs a value at zero field |
| B9a | B9 | taken at the start "infinity after unit time", x = 1, all of it lost later | = A5, a repeat, not counted twice |
| B9b | B9 | loss RATE 2x^3 at x = 1, units a0/c, gathered over 1/(3H) | V = 2/(3 sqrt(V/3)) |
| B6e | B6 | T = 1/(3H): the clock is the full expansion rate, not the rate per direction | V = 1/3 |
| B6d | B6 | depth d free: a0 = cH/d | V = 3 d^2: free |
| B2N | B2 | N finite; each layer holds V_1 = 1 in its own units a0_layer = N a0 | V = N^2: free |

## Round 4 (the inhomogeneous rule)

| id | parent | premise changed | V |
|---|---|---|---|
| B6i | B6 | the dark energy acts on the expansion as in general relativity: dx/dt = h^2 - x^2, h^2 = V/3 | h must leave p(x)/x -> 1 at small x |
| B6j | B6i | opposite sign, dx/dt = -h^2 - x^2 | same |
| B6k | B6i | the value at zero field subtracted by hand | same |

Counting: every row that yields a number, a root or "free" is a trial, repeats included.
