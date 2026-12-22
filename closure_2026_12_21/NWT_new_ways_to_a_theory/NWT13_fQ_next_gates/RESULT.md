# NWT13 RESULT: FAILS AT 2 (expansion), both footings. The one rescue also fails

Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. f is solved backwards from the
law, so it is an INPUT. UNREVIEWED.

**The main fail was already on record.** `closure_2026_12_07/FQ1_fq_route/RESULT.md` (1852dbc854) took FPP2's cell further on 12-07 and found
FAILS AT 2 (its item 2, Cassini: 3.46x / 3.87x the line), and also fails at strong coupling around flat space (f'(0) = 0) and at expansion.
New here: the connection equations (gate 1), and the one escape FQ1 left open (a connection that does not expand inside a galaxy).

| gate | canonical | alt | source |
|---|---|---|---|
| 1 connection equations | PASSES (leading weak-field order) | same | new |
| 2 expansion | FAILS: best boost 1.083, law needs 3.702 at g_N = 0.1 a0 (-0.534 dex) | FAILS: 1.100 against 3.702 (-0.527 dex) | FQ1, and new for the escape |
| 3 moving sources and frames | not run | not run | |
| 4 strong coupling | not run here; FQ1: fails around flat space | same | FQ1 |
| 5 cold share | not run | not run | |

H0 = 67.4 km/s/Mpc; with 73 the boosts are 1.076 / 1.092.

## In plain words

In this theory gravity gets stronger where one number, Q, is small. A galaxy's weak outer field makes Q small, and that is how the theory
copies the galaxy law. But the expansion of the universe feeds the same number, and it alone is 147 (canonical) or 101 (alt) times larger than the
value at which the law switches on. The switch is held almost fully off everywhere. We asked whether the theory could ignore the expansion
inside a galaxy and feel it only outside. It can, but only in the bright centre, where the galaxy's own pull is above about 12 a0
(canonical) or 10 a0 (alt). Further out, where the law is needed, gravity is ordinary and at most 8 or 10 percent stronger. The law
needs it 3.7 times stronger there.

## Gate 1: the static result is real, not a choice of coordinates

- One round body, three free metric functions, connection equations included: the radial equation reduces to r (b - c) dF/dr = 0, with
  F = f'(Q). So where F varies, the isotropic form with equal potentials is forced, and the remaining equation is (r^2 F Phi')' = source.
- Two bodies: for any Phi(x, y, z) and any F, the connection equation holds identically at leading order.
- Not checked: the next order in Phi/c^2, and existence in strong fields.

## Gate 2: the equation that carries the word

Let the connection be any round one, X^0 = T(t, r), X^i = R(t, r) n^i. In all four metric equations the connection appears only multiplied by
dF/dr. In a static galaxy, wherever dF/dr is not zero, they force R = r e^{w(t)}: one expansion rate v = dw/dt, the same at every radius.
Then

    Q = -(6 v^2/c^2 + 2 g^2/c^4),     and outside     Q = -6 H^2/c^2.

F is constant wherever it is not of this form, and it never rises outward around an isolated body. Since it must end at the cosmic value,

    F(inside) >= F(cosmic)   for every v,     so     boost = 1/F <= 1/mu(sqrt(3) c H0/a0) = 1.083 / 1.100.

- v = 0 (the rescue): the law lives only where g > 12.1 a0 / 10.0 a0; beyond that, Newton with a fixed constant.
- v = -H (FQ1's case): FQ1's number, which is therefore the best case of the whole class. FQ1 used cosmic time for T. That leaves a
  first-order term in the tr equation; T_t proportional to a(t) removes it. Q and FQ1's number do not change.
- The metric cannot absorb a violation: at 50 kpc from 1e11 Msun the mass would have to change by about 5 million times itself per Hubble time.
- **Both at once?** Not in this class. For constant F the equations hold for every connection, and the theory is then general relativity.

## Not covered

Connections or galaxies without spherical symmetry; a galaxy that changes quickly; the other two flat-universe connection branches when Q
varies in time there (literature calls them strongly coupled or ghostly: PROVISIONAL, carried from FQ1); other actions than f(Q).

## Checks

`nwt13.py` 9/9, exit 0. `--mutate` (H = 0) turns both words to LAW KEPT, exit 1. `NWT13.lean` exit 0, no sorry, standard axioms (6 theorems);
`NWT13_MUTATE.lean` exit 1, all 4 altered statements fail. Lean certifies the algebra from the printed equations, not the equations.
Expected 0.9 for FAILS AT 2: it did, by a different equation than I expected (`DEPARTURES.md`).
