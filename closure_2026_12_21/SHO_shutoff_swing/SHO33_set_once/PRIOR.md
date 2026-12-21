# SHO33 prior: what is already dead, and why

Search of `kappa_attempts_register.csv` (848 rows) for: track, scaling, attractor, relax, freeze, froze, phase transition, tunnel, initial condition, quintessence,
epoch, drift, evolve, flux, four-form, sequester, self-tuning, de Sitter. "Freeze" mostly means "frozen criteria" there; "phase transition", "tunnel" and "nucleate" hit no row.

| row | idea | why it is dead | what it leaves for this lane |
|---|---|---|---|
| K649 | exponential potential, scaling attractor, a0 = cH | fixes only the ratio, kappa^2 = 8 pi lambda^2/(9(1+w)); lambda free | the known pattern |
| K102 | k-essence attractor in the deep law | kappa^2 = 8 pi/q, q free | same |
| K314 | F = M^2 + xi phi^2, quartic potential, stable de Sitter branch | Lambda/phi^2 = lambda/(4 xi), free; phi was not shown to be an acceleration | initial data are forgotten; the coupling is not |
| K754 | running couplings in K314 | an invariant keeps the initial condition | none |
| K755 | two scalars, exact scale symmetry | common rescaling of the quartics moves the vacuum | none |
| K771 | running vacuum screened at low energy | Lambda = A k^2 with k = xi H fixes xi, not H; no link to the law | none |
| K342 | kappa as an attractor value of a gravity flow | a0 is not a coupling of that flow | none |
| K817 | the field chi with its own vacuum | constant is a zero mode; the expansion has an attractor for every b | attractors exist, ratio free |
| K756 | projector that reads Lambda; cubic clock term | the cubic coefficient is zero on the homogeneous background and to second order | **close to the theorem of this lane** |
| K761, K764 | self-tuned vacuum with a response function | constant response over the range of vacua means a constant B, put in | none |
| K237 | well-tempered self-tuning | closed | none |
| K009, K144, K208, K538, K539, K594, K617, K618, K622 | a0 or Lambda as a conserved flux | flux fixes one of them, or both up to a free ratio | conserved numbers carry the initial data |
| K206, K279, K303 | global constraint on the average of the law's energy | five orders short, or a free flux ratio | SHO34's lane |
| K627 | nonlocal gravity, vacuum from the expansion history | needs the matter history; drifts | none |
| K738 | equality rho c^2 = a0^2/(8 pi G) | kappa^2 = 8 pi, 5.013, MISS | the natural "equality" value |
| K739 | scale-invariant vacuum | depends on Omega, a0 drifts | none |
| K731 | critical damping m = 3H/2 with m = a0/c | 4.342, MISS | a natural trigger value |
| K231, K296, K317, K708, K798 | relaxation of an auxiliary field or density | a constant stays free | static relaxation is no better |
| K231 to K798 use "relax" for static minimisation, not for cosmic history | | | the cosmic version is not in the register |

Swing: SHO1 (constant is a zero mode), SHO19 region A (law's own function drives the expansion: no solution for w <= 1; w = 2 gives 10.68, w = 3 gives 7.12),
SHO22 (constant free or zero under the scale rule), SHO26 (condition 7 not needed for epoch), SHO27 A3/B3 (exchange that stops starts too late; a fixed cold/dark ratio is not
dust), SHO27 B6 (one medium, two free numbers), SHO28 S1 (conserved contents thin out to the value of the empty state), SHO29 (a0 = C cH family).

**The pattern.** (1) Attractors make a0 proportional to H and leave the coefficient. (2) Relaxation to a minimum forgets the initial data and leaves the ratio of two
couplings. (3) Conserved numbers do not forget. No row is found in which a history gives a coupling-free ratio.

**Data used as limits.** `closure_2026_12_07/A0ZB3_a0z_on_halo_free_baryons`: d log10 a0/dz = -0.239, 95 per cent range -0.657 to +0.206; a0 proportional to H(z) has +0.258 and reads EXCLUDED
there (that word depends on the row of its robustness table). Change of G: 1e-13 per year, recalled from lunar ranging, not opened here.
Literature on vacuum scanning by a slowly rolling field that stops on a trigger (Abbott 1985; relaxion models from 2015): recalled, not opened.
