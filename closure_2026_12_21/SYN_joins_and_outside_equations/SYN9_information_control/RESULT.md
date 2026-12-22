# SYN9 RESULT: no LEAD. Twenty equations from information, control and scaling: 7 RENAMES, 13 FAILS

Criteria 99b687b7d8, candidates 4fff8072af, changes in `DEPARTURES.md` (one check was changed after it failed). Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED.
Footings never pooled. Unreviewed: nobody else has repeated these numbers. Statements about papers come from search summaries unless marked READ.

**In plain words.** Nothing here explains the law, its switch, or a number. The best candidate, the square-root market impact law, does produce the right curve shape from a medium that is
empty at zero field, but only in the first moments. The motion that empties the medium also refills it, and a source that has been there for a while is then answered almost as in Newton's law.

## Two filters that do most of the work

1. **Which side is the root on?** The law needs the root at WEAK source and a straight line at STRONG source. Counting noise with a floor, dim-light vision, returns to the origin, and the published crossover of market impact all have
   it the other way round: straight first, root later (`syn9.out` A). Any response with a finite slope at zero source is excluded (Lean `no_finite_slope`). A medium must have zero stiffness at zero field.
2. **A local curve cannot switch on law speed.** Every candidate below reads g at a point. Galaxies and groups share the same g, so none of them can part at a value of (G M_b a0)^(1/4). Question 4 is NO for all twenty.

## The special question (a): square-root impact (I1)

Source: Donier, Bonart, Mastromatteo, Bouchaud, arXiv:1412.0141 (READ); crossover: Bucci et al., arXiv:1811.05230 (READ); finite memory: Benzaquen and Bouchaud, arXiv:1710.03734 (read through the page reader).

- **Equations.** Buyers and sellers diffuse along price, are placed at rate lambda, withdraw at rate nu, and annihilate where they meet. Their difference obeys phi_t = D phi_yy - nu phi + lambda sign(p - y), with the price p at phi = 0.
  The resting book is |phi| = (lambda/nu)(1 - exp(-|y|/xi)), xi = sqrt(D/nu): empty at the price, linear close to it, flat far away. The linear zero is not put in; it follows from annihilation.
- **Dictionary.** y -> g, volume Q -> g_N, lambda/nu -> 1. Sweeping the resting book once gives **g_N = g - xi (1 - exp(-g/xi))**.
- **What comes out.** Weak: g^2 = 2 xi g_N, so **a0 = 2 xi = 2 sqrt(D/nu)**: how far a unit wanders in field before it is replaced. Strong: g = g_N + a0/2. Right shape, right sides; within 0.041 dex of the law
  at equal a0. On the 2002 published SPARC points (no errors, no galaxy terms): rms 0.1366 dex at its best a0 (1.29e-10) against 0.1355 for the law at its best (1.15e-10).
- **Premise it needs.** Gravity has no stiffness of its own; all of it is this medium. That half of the answer is assumed.
- **Why it FAILS.** The sweep is not a resting state. With the source left in place (`syn9.out` C):
  - if the book follows the present field, as a real order book does, the pull settles between 0.80 and 1.00 of g_N, with no root; as the source goes to zero it becomes exactly g_N (closed form). It also has no external field effect;
  - if the book stays pinned at zero field, the pull dies away.
  - The root at field g lives for (2g/a0)^2 of the time that built the book. If that was done by redshift 2.5, the root lasts 0.10 Gyr at g = 0.1 a0, less than one orbit in an outer disc.
  - Freezing the book after it formed keeps the root (that is the MUTATE run), but then the linear profile is an initial condition: RENAMES.
- **Three components.** A price has two sides; a field does not (Lean `no_two_sides`). A vector imbalance still gives a density linear at zero (a0 = 3.06 xi), so this alone does not kill it.
- **Attack of the frozen version.** Planets: leftover pull a0/2, 1279 / 1545 times the record's bound at Earth's orbit (canonical / alt), so it needs the same outside screen as every capped curve (CAP1). Two bodies and external field: as in any action that reads |g|. Linear web: same weak limit as the law, so
  the same growth problem. Groups: no switch.
- **The market's own crossover** runs the other way: linear for small or slow orders, root for large or fast ones. It is set by how fast the order is against the book's turnover, not by its size alone.

## The other special questions

**(b) Adaptation.** Perfect adaptation returns the output to its set point whatever the input, so g = a0 everywhere: exponent 0. A leaky loop on ln g gives g = g_N^(1/(1+K)) a0^(K/(1+K)): the root needs loop gain K exactly 1. The law itself is a loop with
K = a0/(a0+g) = 1 - mu (exact), so "gain control" is the law's mu renamed. As to the set point: a loop that reads the whole expansion gives a0 3.77 times larger at z = 2.5; constant a0 needs a loop that reads only the vacuum, which is the present premise. A loop
with leak H and gain 1 also takes about 7 Gyr to settle, too slow for discs at z = 2.5.

**(c) Optimal coding.** The best response has slope sqrt(J), Fisher information J ~ prior^alpha. The root does come out for a scale-free prior 1/g_N with alpha = 1 (information maximised, budget on the integral of J). But other standard choices give 0 (a logarithm), 2/3 and 3/4: the exponent is chosen with the cost.
With the prior of fields round isolated masses none of them gives 1/2. mu = x/(1+x) is a Wiener gain with signal to noise g/a0; the natural power ratio (g/a0)^2 gives an exponent 1/3 instead.

**(d) Networks and quarter powers.** A volume-filling supply network gives 1/(d+1); the law's quarter in d dimensions, from the d-Laplacian, is 1/(2(d-1)). They agree at d = 3 only (Lean `quarters_meet`; the twin at d = 4 fails). **The shared quarter is a coincidence of dimension.**
In cost terms the law is a network whose cost grows as load^(3/2). Pipes give load^(2/3), so force falls with load and flow gathers into trees. The law needs an upkeep that grows as conductance cubed; nothing found supplies that.

## Table (question 4, the switch, is NO throughout; question 5, a fixed number, is NO throughout)

| id | equation, source | dictionary | gives the law or its weak limit without containing it? | word |
|---|---|---|---|---|
| I1 | latent order book, 1412.0141, 1811.05230, 1710.03734 | price -> g, volume -> g_N, 2 sqrt(D/nu) -> a0 | for a moment only; at rest linear or zero | FAILS (the root does not last) |
| I2 | impact from dimensions plus leverage neutrality, Pohl et al., 1702.05434 (READ) | second scaling -> (t, r) -> s(t, r) | the exponent comes from one extra scaling symmetry; for gravity that is Milgrom's scale invariance | RENAMES |
| I3 | integral feedback, Shoval et al. 2010 (PMC2936624) | output -> g, set point -> a0 | no: g = a0 | FAILS (exponent 0) |
| I4 | automatic gain control (steady state derived here) | loop gain -> 1 - mu | root needs gain exactly 1 | RENAMES |
| I5 | fold-change detection, same source | background -> external field | no: the reply ignores a common factor p; the law's grows as sqrt(p) | FAILS |
| I6 | de Vries-Rose, Weber-Fechner, Stevens | light -> g_N | root on the wrong side, logarithm at strong source; Stevens' exponent is fitted | FAILS |
| I7 | efficient coding, Morais and Pillow 2018 | prior and cost -> exponent | exponent chosen with the cost | RENAMES |
| I8 | square-root transform of counts (Anscombe) | counts -> g_N | root at large counts, line at small once there is a noise floor | FAILS (wrong side) |
| I9 | dither, stochastic resonance, cond-mat/0309279 | threshold output -> g | noise makes weak response linear | FAILS |
| I10 | Bregman, Itakura-Saito | field energy = g^2/2 minus a0^2 times the divergence | exact, but already on record (RENP1) | RENAMES |
| I11 | large deviations, maximum entropy | rate function -> field energy | generic rate is quadratic (Newton); a cubic one has to be tuned; maximum entropy gives CAP1's Langevin case | FAILS |
| I12 | returns, renewals, records | steps -> g_N | root at large number, line at small | FAILS (wrong side) |
| I13 | volume-filling network, West et al. 1999, Banavar et al. 2010 | mass -> M, rate -> v | 1/(d+1) against 1/(2(d-1)) | FAILS (coincidence of dimension) |
| I14 | minimal-cost flux network, Bohn and Magnasco, cond-mat/0607819 | flux -> g_N, force -> g, conductance -> mu | cost load^(3/2) needs upkeep of conductance cubed | RENAMES |
| I15 | river networks, slope ~ area^(-1/2) | slope -> g, area -> g_N | a root with the wrong sign | FAILS |
| I16 | small-world and scale-free networks, spectral dimension 2, 1006.4005 | dimension 2 -> log potential | sets in at a length, not at an acceleration | FAILS |
| I17 | risk premium, utility | demand -> g_N, premium -> g | quadratic cost gives a line; a root needs a cubic cost put in | FAILS |
| I18 | information against signal to noise, cs/0412108; water filling | Wiener gain -> mu | signal to noise g/a0 put in; the natural square gives 1/3; water filling gives a threshold | RENAMES |
| I19 | marginal stability, local fields P(h) ~ h, 1501.03017 | local field -> g | linear zero follows from stability for two-valued spins; but driving sets off avalanches that refill it and the mean response is linear (my scaling estimate); with vector spins a gap is expected (2306.09228) | FAILS |
| I20 | linear density of states, graphene, 1001.4690 | Fermi level -> g, charge -> g_N | an equilibrium root, no refill problem; but the level is a potential, not a field, and the linear density is a choice of dimension | RENAMES |

Count: RENAMES I2, I4, I7, I10, I14, I18, I20 (7); FAILS the other 13.

## The most instructive failure

I1 and I19 are the two media found here that become empty at zero field for a reason. In both, that reason is active: annihilation, or avalanches. The same activity repairs the medium when a source sits in it, and the root is lost.
**So a medium that explains the law must be empty at zero field because of a constraint that holds at rest, not because of a process that is still running.** I20 has that property (an exclusion rule at equilibrium) and lacks the right variable. This is a
requirement read off two examples, not a theorem. It adds a sixth line to CAP1's list for a mechanism, next to its unexplained "slope exactly one".

## Limits

- The I1 equation was solved for a uniform local field, one point at a time; no moving source was computed. The three-component book was solved at rest only.
- The SPARC comparison is a plain scatter of published points, not a fit with errors, and is no evidence for or against either curve.
- Kleiber's law appears many times in older automated notes in this repository that are labelled unreliable. They are not used, and I13 is not claimed as new. For the other fields a keyword search found no earlier entry; that is not proof there is none.
- Expected before searching: at least one LEAD 0.2. Found: none. SYN10 receives nothing from this lane.

Files: `syn9.py`, `syn9.out` (exit 0), `syn9_MUTATE.out` (exit 1), `SYN9.lean` (three theorems, exit 0), `SYN9_MUTATE.lean` (exit 1).

Termination line: SYN9; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
