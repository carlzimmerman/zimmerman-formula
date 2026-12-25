# Quantum gravity: the short workings

46 routes. What each one claims in full: [list](../../list/13_QGRAV.md). What the words mean, how far this can be trusted, and what came out of all 569: [front page](../README.md). kappa "granted" is the number that would follow if the broken step were let through; it predicts nothing.

### 623. Critical surface predicts the push from the vacuum (QGRAV-001): DEAD

The claim: at an interacting fixed point of gravity the push scale is an irrelevant coupling and so is predicted from the vacuum energy. Finished: write the flux as a canonical field; the cubic push term then has a coupling 1/M^2 with M^2 about a0 times the Planck mass, in units hbar = c = 1. By power counting it is indeed irrelevant. But an irrelevant coupling is fixed where gravity becomes strong: M is of the order of the Planck mass, hence a0 is of the order of the Planck pull. The vacuum energy is a relevant direction and is dialled to its tiny value. Its effect on the push is of order 1e-122. So step 3 fails: a shift of the vacuum hardly moves the push. The result is kappa = w/sqrt(x), with w of order one and x = rho_DE over the Planck density, about 1e-123: about 1e61. Also, a smooth flow never makes the odd third power, so zero cubic push is itself a consistent solution.

- **Breaks at:** Step 3: a coupling that is irrelevant is fixed at the Planck scale and does not follow the vacuum energy, which is dialled separately; a0 comes out some 60 powers of ten too large. *(hopeless in size)*
- **kappa, granted:** `1/sqrt(x)`: 3.16e+61 to 1 canonical / 2.61e+61 to 0.826 alt for x from 1e-123 to 1; x is rho_DE over the Planck density: free position along the relevant direction, about 1e-123 today; a factor of order one from the flow is set to 1
- **Nearest repair:** If the push coupling is relevant the size can be right, but then it is a free number.
- **Rests on:** That being predicted means being predicted near the vacuum's scale.
- **Sources:** Relevant and irrelevant directions in gravity flows: from memory.

### 624. Counting modes, not momenta, on self-consistent spheres (QGRAV-002): DEAD

The claim: cut quantum fields at a number of modes N and let the sphere solve its own equation; the cold charge joins the same equation, which ties a0 to rho_DE. Finished, hbar = c = 1: a sphere of radius L has f = N^4/12 modes for large N. Their one-loop part changes with L only as -f ln L. The stationary radius obeys (pi/(6G)) (8 Lambda L^4 - 24 L^2) = f, so for large N L^4 = G N^4/(16 pi Lambda): the curvature falls to zero as N grows, and a constant indeed only relabels the sequence. But each mode adds ln L whatever number stands before its quadratic action. The coefficient of the push drops out, and that quadratic part, 2 pi G |P|^2, has no a0 in it anyway; the full W is zero on an empty sphere. If a0 is a fixed number put in, kappa = sqrt(8 pi/3) a0 L/c^2, which grows with N without limit, so the asked limit does not exist.

- **Breaks at:** Step 3: the self-consistency equation counts modes only. The strength of the push drops out of it, so it holds for every a0 and ties nothing. *(true for every a0)*
- **kappa, granted:** `x*sqrt(8*pi/3)`; x is a0 L/c^2: the bare push pull times the radius of the sphere, which grows in proportion to N; no natural range
- **Large number:** cancels: N^4/12, the number of modes on the four-sphere; it sets the radius and has no finite limit
- **Nearest repair:** Two-loop terms would contain a0, but only against the cutoff N, so the ratio then depends on N and on the bare push.
- **Rests on:** That a mode count knows how strongly the modes push.
- **Sources:** Mode-number cutoff on self-consistent spheres: from memory; the equation for the radius worked out here.

### 625. Nonlocal wave operator of a causal set (QGRAV-003): DEAD

The claim: the averaged wave operator of a causal set has fixed coefficients, leaves a curvature term with a known factor, and departs from the ordinary operator at a set pull. Finished: in four dimensions the coefficients are 1, -9, 16, -8, and for slow fields the operator tends to the ordinary one minus R/2, with R the curvature. It is linear in the field: double the field and all terms double. For a static 1/r field it departs from the usual form at a distance r near the nonlocality length, the same for every mass. The pull there is GM/r^2, different for each body. So no common a0 is named. Calling the curvature term vacuum energy is no result either: R/2 = 6 H^2 multiplies the field, and R was put in with the background. If the nonlocality length is taken from that term, 1/length = sqrt(6) H/c, and the pull as c^2/length, then a0 = sqrt(6) c H and kappa = 4 sqrt(pi), granted.

- **Breaks at:** Step 3: the operator is linear, so it departs at a distance and not at a pull. The pull at that distance is proportional to the mass of the body. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `sqrt(6)*sqrt(8*pi/3)` = 7.09 canonical / 5.86 alt
- **Other readings:** nonlocality length left free: x is c/H over that length: `x*sqrt(8*pi/3)`
- **Large number:** cancels: the coefficients 9, 16 and 8 of the layers; they only secure the ordinary limit and do not reach the result
- **Nearest repair:** A field rule that is nonlinear can name a pull, but it has to be invented, with its own scale.
- **Rests on:** That a length in a linear operator turns into a pull.
- **Sources:** Layer coefficients and the -R/2 term: from memory.

### 626. Causal order growing through many cycles (QGRAV-004): FREE

The claim: a causal order that has lived through many cycles depends on one parameter only, which gives both the size of the universe and the links per element. Finished for percolation with probability p, which is left unchanged by further cycles: a new element has on average (p/(1-p)) sum over m of (1-p)^m/(1-(1-p)^m) links to its past, for small p about ln(1/p) + 0.577. A simulation agrees. A cycle lasts N = t/(2 pi) exp(pi^2/(3t)) elements, t = -ln(1-p). Read the links per element over the grain length as the pull, and N^(1/4) grains as c/H: a0 = c H (links) N^(1/4). Both really are fixed by the same p, but their ratio runs without end as p falls. So kappa hangs on p. A universe as large as ours needs p near 0.006, where kappa is about 1e60; at 0.5 it is about seven. Reading cold charge as links is an invention, and that the order looks like smooth space is unproven.

- **kappa:** `sqrt(8*pi/3)*(log(1/x)+0.5772)*(-log(1-x)/(2*pi)*exp(-pi**2/(3*log(1-x))))**0.25`: 6.54e+59 to 6.94 canonical / 5.41e+59 to 5.74 alt for x from 0.006 to 0.5; x is p, the linking probability to which the history settles; 0 to 1, about 0.006 for a universe of our size with a Planck grain
- **Large number:** comes in: exp(pi^2/(3p)), the size of a cycle: enormous for small p, and it reaches kappa to the power 1/4
- **Nearest repair:** None: many cycles leave p where it is, so one number stays to be given.
- **Rests on:** That one shared parameter means a fixed ratio.
- **Sources:** Percolation as the family left unchanged by cycles: from memory; links and cycle length worked out here.
- **Second worker:** FREE. That something fixes the last remaining parameter p. kappa `sqrt(8*pi/3)*(1-exp(-x))*(x/(2*pi)*exp(pi**2/(3*x)-x/12))**(1/4)`: 364 to 2.76 canonical / 301 to 2.28 alt for x from 0.1 to 2.3.

### 627. Largest spin allowed by the cosmological constant (QGRAV-005): DEAD

With a cosmological constant the spins on the links stop at k/2, where the level is k = 6 pi/(G hbar Lambda) in suitable units, about 10^122. So a single link has a largest flux, that much is right. But the ceiling needed by the law is one on flux per area, 4 pi G |P| = a0. A link with spin j carries flux proportional to j and also has the area 8 pi g l_P^2 sqrt(j(j+1)). Flux per area is therefore about 1/(8 pi g l_P^2) for every large j; the level cancels. If m is the mass of cold charge carried by one unit of spin, a0 = 4 pi G m/(8 pi g l_P^2) = m c^3/(2 g hbar). Lambda is not in it. To get a pull of cosmic size one must choose m near hbar H_L/c^2. In terms of x = m c^2/(2 g hbar H_L), kappa = x sqrt(8 pi/3); an m of ordinary size makes a0 absurdly large.

- **Breaks at:** The largest spin limits the flux of one link, not the flux per area: flux and area both grow with the spin, the level cancels, and the ceiling on the density does not contain the vacuum energy. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `x*sqrt(8*pi/3)`; x is x = m c^2/(2 g hbar H_L), with m the mass of cold charge on one unit of spin and g the free parameter of the area formula; any size
- **Large number:** cancels: the level k, about 10^122, vacuum curvature radius squared over Planck area; it drops out of flux per area
- **Nearest repair:** None: letting the area be fixed while the spin runs to its maximum brings the level in, but that fixed area is then chosen.
- **Rests on:** That a ceiling per link is a ceiling per area.
- **Sources:** Level proportional to 1/(G hbar Lambda), area formula: from memory.

### 629. Volume profile of dynamically triangulated space (QGRAV-007): FREE

The simulations hold the four-volume fixed. In the smooth limit this means V4 = 24 pi^2/Lambda^2, so Lambda is not explained, only used as the ruler; that is allowed, since kappa is a ratio. A line of cold charge is laid in, and one looks for the pull at which its swelling stops being proportional. The measured profile is that of Einstein's theory, so the first reading of the large-volume limit is a mass M in de Sitter space. There the line's pull G M/r^2 meets the push of curvature H_L^2 r at r^3 = G M/H_L^2, where the pull is c H_L x^(1/3), with x = G M H_L/c^3. So the scale hangs on the strength of the line, which the row sets by hand as a lattice coupling. A pull that is the same for every mass would need something beyond Einstein's theory; no simulation has shown that, and none has excluded it. Until the line's strength is tied to something, any number can come out.

- **kappa:** `x**(1/3)*sqrt(8*pi/3)`: 0.000289 to 1.66 canonical / 0.000239 to 1.38 alt for x from 1e-12 to 0.19; x is G M H_L/c^3, the strength of the inserted line; from about 1e-12 for a galaxy to 1/(3 sqrt 3) = 0.19, the largest mass that fits
- **Nearest repair:** If a simulation found a swelling scale independent of the line strength, the row would become a clean measurement; the match with Einstein gravity speaks against it.
- **Rests on:** That the swelling scale does not depend on how strongly the line is coupled.
- **Sources:** ['volume profile of the de Sitter phase agrees with an Einstein-type action, from memory', 'largest black hole in de Sitter space, from memory']

### 630. Heavy vertices at the bifurcation transition (QGRAV-008): FREE

The route takes the line in triangulated gravity where vertices of huge order appear, and hopes that a lump there has a universal size compared with the correlation volume. The quick kill does not fire: the transition between the ordinary and the bifurcation phase has a fitted exponent 2.71 +- 0.34 instead of 1, so likely higher order. But a ratio (excess volume)/(xi^3) = u is a pure volume. To get a pull one needs a mass: a0 = G M/xi^2 with M = m u xi^3/l^3, where m is the mass given to one building cell of size l. Nothing in the model gives m. The vacuum curvature is not set by xi. In these simulations the total volume is held fixed by tuning the bare constant, and that sets the radius of the space, so H_L xi/c is dialled by the approach to the line. What is left is a0 = x c H_L, kappa = x sqrt(8 pi/3), with x made of two dials.

- **kappa:** `x*sqrt(8*pi/3)`; x is x = a0/(c H_L), made of the mass per building cell and of the ratio of correlation length to curvature radius; both are dials, no natural range
- **Nearest repair:** None found: giving the lump the volume deficit as its mass by Einstein's equation fixes the mass but leaves the ratio of correlation length to curvature radius free.
- **Rests on:** That a count of cells is a mass, with a known mass per cell.
- **Sources:** Order of the transition: looked up, arXiv 1704.04373 (abstract and summary). Fixed-volume method: from memory.

### 632. Charges that puff up in a background flux (QGRAV-010): DEAD

N point charges in a background flux f have the matrix energy (commutator squared, positive) minus f x (cubic term). They puff into a sphere with radius R proportional to f N and energy E_N = - const x f^4 N (N^2 - 1). The ratio of the two terms is fixed, as the row says. But the energy is negative and grows as N^3: per charge it is about -f^4 N^2. So each further charge lowers the energy of all: units want to gather in one ball, which is a pull and not a push. Nor is packing limited: the density of one ball falls as 1/N^2, but adding other balls costs nothing at this order. The scale contains the string length, the string coupling and f separately, while the vacuum term goes as f^2. So even with the sign ignored, a0^2/(4 pi G rho_DE c^2) = x is a dial and kappa = sqrt(4 pi x).

- **Breaks at:** The puffed state has energy proportional to -N^3, so charges gain by gathering: the effect is an attraction, not a push that resists packing. *(wrong sign, or bends the law the wrong way)*
- **kappa, granted:** `sqrt(4*pi*x)`; x is x = a0^2/(4 pi G rho_DE c^2), made of flux, string length, string coupling and N; no natural value
- **Nearest repair:** Adding a repulsive mass term makes a stable gas of balls, but its strength is one more dial.
- **Rests on:** That a growing radius means a repulsion between charges.
- **Sources:** Energy and radius of the puffed state of point branes in a flux: from memory.

### 633. Falling as growth of operator size (QGRAV-011): DEAD

The claim: a pull is the second time derivative of operator size; saturation begins when the growth by the pull equals the base growth of empty space. Finished in the simplest solvable form: the size obeys s'' = H^2 s + g. The solution is s = s0 cosh(Ht) + (g/H^2)(cosh(Ht) - 1), exactly linear in g. The two contributions can be equal, but nothing happens there: the response to g never leaves the linear regime. The correspondence was built to reproduce ordinary falling, so it returns Newton's pull for weak and strong forces alike. Step 2, that a cold charge resists while its operator is short, is an added assumption and follows from no model. The crossing also depends on where one stands: g = H^2 r, different at every radius. Only at the horizon, r = c/H, does it become a0 = c H, giving kappa = sqrt(8 pi/3), granted. A galaxy's orbit, moreover, is over long before 1/H.

- **Breaks at:** Step 2: equal growth by pull and by expansion marks no change of behaviour. The equation is linear in the pull, so the response never saturates. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(8*pi/3)` = 2.89 canonical / 2.39 alt
- **Nearest repair:** None: a nonlinear response has to be put in by hand, and the crossing pull H^2 r then still depends on the radius.
- **Rests on:** That the point where two growths are equal is a threshold.
- **Sources:** Momentum as growth rate of operator size: from memory.

### 634. Every vacuum must be able to end (QGRAV-013): DEAD

Near a wall that ends space a scalar runs to infinity at finite distance, and distance and curvature follow a scaling with one exponent delta. It fixes the ratio of gradient energy to running potential in that place. The route applies this to the halo's edge. There the load goes to zero and W goes to 0, so nothing runs to infinity; that happens, if at all, at the other end, D = 1. Even there the ratio does not touch the vacuum energy. Near the wall W = (a0^2/(4 pi G)) ln(1/(1-D)) grows without end, and a constant rho_DE c^2 beside it becomes negligible. The scaling compares two terms that both diverge, and every value of the constant gives the same exponent. So the potential it runs on is not the vacuum energy. Putting the ratio in as x = a0^2/(4 pi G rho_DE c^2) gives kappa = sqrt(4 pi x), x not fixed by the exponent.

- **Breaks at:** The scaling at an end-of-space wall relates the diverging terms only; a constant vacuum energy is negligible there, so any added constant leaves the exponent unchanged. *(nothing forbids an added constant)*
- **kappa, granted:** `sqrt(4*pi*x)`; x is x = a0^2/(4 pi G rho_DE c^2), which the scaling at the wall does not contain
- **Nearest repair:** Following the solution from the wall back to calm space brings the constant in, but there every value of it allows a smooth solution.
- **Rests on:** That the running potential near the wall is the vacuum energy.
- **Sources:** Universal scaling near end-of-space walls: from memory.

### 635. Charge convexity in a holographic boundary theory (QGRAV-014): DEAD

The claim: the lowest boundary dimension at charge n is convex, and just meeting that at one density ties push, gravity and curvature. Finished: on the sphere Dim(n) = A n^(3/2) + B n^(1/2) + ... Its second slope is (3/4) A n^(-1/2) - (1/4) B n^(-3/2), which vanishes only at n = B/(3A). For the best known model A is about 0.34 and B about 0.27, so n is about 0.3: less than one charge, where a series for large n means nothing. Adding gravity's attraction in the bulk does not help, because the boundary dimension already is the whole bulk energy, gravity included; it would be counted twice. The conjecture itself is an inequality, says nowhere that it is just met, and in its strong form has a published counterexample. What it compares is the push and the gravity of two whole charges, which bounds a coupling against a mass. No pull a0 appears, and for space that expands (positive curvature) the dimensions are complex.

- **Breaks at:** Step 3: the conjecture is an inequality and is not 'just met' at a density. The series' second difference vanishes only at n = B/(3A), below one charge, outside its range; adding bulk gravity counts it twice. *(the theorem or formula is false or does not apply)*
- **Nearest repair:** Keeping only the inequality gives a lower limit on charge against mass, with no a0 in it, so there is no nearby version with a number.
- **Rests on:** That a general inequality is an equality at one special density.
- **Sources:** Large-charge series and its two O(2) coefficients: from memory. Counterexample to the convexity conjecture (arXiv 2301.08262): looked up, abstract only.

### 636. Charge response over stress response at the boundary (QGRAV-015): FREE

The boundary theory has a strength of charge response C_J and of stress response C_T. C_T goes as c^3 l^2/(hbar G) with l = c/H_L, so it carries G times the vacuum energy. But C_J is the linear response and fixes only the stiffness of the weak push. There W = 2 pi G |P|^2: a0 has dropped out. So C_J/C_T alone cannot give a0, only whether push and gravity balance. The row's work list adds the four-point coefficient, and that does hold a0: the push bends when its potential over one curvature length reaches a fixed size, a0 l = x c^2. In models with N fields both saturation energy and vacuum energy go as N, so N drops out and the row's quick kill does not fire. What remains is kappa = x sqrt(8 pi/3), with x differing from one boundary theory to the next (free, critical, other spins), and with the reading of where the response counts as saturated. Nothing says which theory our space has.

- **kappa:** `x*sqrt(8*pi/3)`: 0.289 to 28.9 canonical / 0.239 to 23.9 alt for x from 0.1 to 10; x is x = a0/(c H_L), the four-point coefficient of the chosen boundary theory in units of its two-point ones; of order one, say 0.1 to 10
- **Nearest repair:** Using the four-point coefficient in place of C_J/C_T, as the work list does; it gives a number for each boundary theory, not one number.
- **Rests on:** The choice of the boundary theory.
- **Sources:** Scaling of C_J and C_T with bulk constants: from memory.

### 637. A flow of the boundary that stops at zero (QGRAV-016): DEAD

The claim: along the boundary flow the energy is a square root with charge under it, and the largest charge at which the root closes is the push's ceiling. Finished in four dimensions, where the flow is the bulk function f = 1 - 2GM/(c^2 r) + Q^2/r^2 - r^2/L^2, L = c/H and Q the charge as a length: the root closes where f has a double zero, Q^2 = r^2 (1 - 3 r^2/L^2). The push there is c^2 Q/r^2 = (c^2/r) sqrt(1 - 3 r^2/L^2). For a small body this goes as c^2/r, a different pull for every size, far above a0. Only the very largest charge, Q^2 = L^2/12 at r^2 = L^2/6, gives a pure number: a0 = sqrt(3) c H, kappa = sqrt(8 pi), granted. That is one body as large as the horizon, not a ceiling met inside every galaxy. The field equations in between are linear in the charge, so the push has no load curve.

- **Breaks at:** Step 3: the closing of the root is a limit on the total charge of a body of given size, with push c^2/r for small bodies. It is no common ceiling of the push. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `sqrt(8*pi)` = 5.01 canonical / 4.14 alt
- **Nearest repair:** Asking for the largest charge of all sizes gives sqrt(3) c H, a horizon-sized body, which says nothing about galaxies.
- **Rests on:** That a limit on a whole system's charge is a limit on the local field.
- **Sources:** Charged black hole in de Sitter space: from memory, its double root worked out here.

### 638. The soft dilaton must decouple (QGRAV-018): DEAD

A soft dilaton feels the rate at which each energy changes when the scale is changed. With dilaton weights w_V for the vacuum and w_W for the push, the vanishing condition reads w_V rho_DE c^2 + w_W W(|P|) = 0. But W differs from place to place, while rho_DE is the same everywhere. In empty space, and in even charge, P = 0 and W = 0, so the condition gives rho_DE = 0. At a galaxy it would give another value at every radius. A condition at one chosen load D gives rho_DE c^2 = r (a0^2/(4 pi G)) (-ln(1-D) - D), with r = -w_W/w_V chosen by hand and required to be positive, so kappa = sqrt(4 pi/x), x being r times the bracket. Also, a vacuum that sources the dilaton is not forbidden: the dilaton simply starts to roll. The vanishing is a demand on a static state, and does not follow from the soft limit itself.

- **Breaks at:** Step 3. The push energy is zero in empty space and varies through a galaxy, so it cannot cancel the source from a uniform vacuum energy; the condition there gives rho_DE = 0. *(empty space does not do what the row needs)*
- **kappa, granted:** `sqrt(4*pi/x)`: 69.5 to 2.51 canonical / 57.5 to 2.07 alt for x from 0.0026 to 2; x is weight ratio times (-ln(1-D) - D) at the chosen load; from 0.0026 at D = 0.07 to about 2
- **Nearest repair:** Averaging the condition over all space replaces W by its mean, which thins out as space grows while rho_DE does not.
- **Rests on:** That the push energy is present wherever the vacuum energy is.
- **Sources:** ['soft dilaton theorem and dilaton tadpole, from memory']

### 639. Memory left when the push lets go (QGRAV-019): DEAD

When calm charge breaks loose, the route sends the push energy away as gravity waves and charge waves, and wants the laws of flux balance, with Lambda in them, to tie the released energy to the vacuum term. A flux-balance law reads: change of mass (or charge) seen far away = minus what was radiated, plus a Lambda term times the wave shape. It is an identity that follows from the field equations. Every solution obeys it, whatever the energy law of the source is, so it holds for each a0 and restricts none. It also fixes amounts for one event: the released energy grows with the mass of the halo, about G^(1/2) a0^(1/2) M^(3/2) apart from a slowly varying factor, so any relation it gave would depend on M. Finally, no left-over charge is impossible, because the charge is conserved. In the setting's picture there is no charge wave either. No number follows; formally kappa = sqrt(4 pi x).

- **Breaks at:** Flux-balance laws are identities obeyed by every solution, for every a0; asking for them adds no condition on the source, and the extra demand of no charge left contradicts charge conservation. *(true for every a0)*
- **kappa, granted:** `sqrt(4*pi*x)`; x is x = a0^2/(4 pi G rho_DE c^2), depends on mass and history of the halo
- **Nearest repair:** None: dropping the demand of no left-over charge leaves only the identity.
- **Rests on:** That a balance law restricts the source instead of merely recording what it sends out.
- **Sources:** Form of flux-balance laws with a cosmological constant: from memory.

### 640. Charge leaking through the smallest wormhole (QGRAV-021): DEAD

The claim: a wormhole that carries off one unit of charge fixes push and vacuum energy together. Finished with hbar = c = 1, k^2 = 8 pi G and stiffness f: the throat obeys a'^2 = 1 - L^4/a^4 with L^4 = k^2 n^2/(24 pi^4 f^2), and the whole wormhole has action S = sqrt(6) pi n/(2 k f). So L^2 = 4 S G/(3 pi^2). Take a0 = c^2/L as the pull at the throat and exp(-S)/L^4 for the induced energy, with prefactor 1. Then kappa^2 = (4 S/(3 pi^2)) exp(S). The exponent does not cancel: the throat goes as a power of f, the vacuum energy as an exponential in 1/f. So 'one origin and one exponent' is false, and kappa hangs exponentially on f. There is more: the induced potential goes as -cos(theta), so its value at rest is negative, wrong for dark energy unless a constant is added. The leak also breaks the conservation of the calm charge, which the picture needs.

- **Breaks at:** Step 3: stiffness and vacuum energy do not share one exponent. The throat is a power of the stiffness, the induced energy goes as exp(-S), and exp(S) is left in the ratio. *(something else)*
- **kappa, granted:** `sqrt(4*x/(3*pi**2))*exp(x/2)`: 0.606 to 173 canonical / 0.501 to 143 alt for x from 1 to 10; x is S, the action of the smallest wormhole, set by the stiffness f; a dilute sum needs S above about 1, nothing gives an upper end
- **Large number:** comes in: 2 pi^2 = 19.7, the area of the unit three-sphere, folded into 4/(3 pi^2); and the exponential exp(S)
- **Nearest repair:** None without a reason for the value of f; with f left free kappa = sqrt(4 S/(3 pi^2)) exp(S/2).
- **Rests on:** That the exponential suppression of the leak drops out of the ratio.
- **Sources:** Wormhole solution from memory; throat and action worked out again here.

### 641. One state only for baby universes (QGRAV-022): FREE

The claim: if closed baby universes have only one state, no constant is free, and null states tie the vacuum bubble to a pair of cold-charge lines. Finished in the solvable two-dimensional model with end-of-world branes: the number of boundaries' states Z takes whole values d, and the overlaps of k kinds of brane states form a matrix. The inner product demands only that this matrix is positive and of rank at most d. Inside that condition its entries run over a continuous family; the model gives them a smooth distribution (Wishart). So picking one state gives every ratio a value, but nothing says which, and the null states bring inequalities, not the wanted equality. The general statement 'no adjustable parameters' may well be true, and I see no false step in it; it does not say how large the one value is. With rho_DE c^2 = x a0^2/(4 pi G), kappa = sqrt(4 pi/x), where x is the value of the ratio in that one state.

- **kappa:** `sqrt(4*pi/x)`; x is 4 pi G rho_DE c^2/a0^2 in the one state of the closed universes; the model allows a continuous range
- **Nearest repair:** A full four-dimensional theory with a proven single state could be asked for its value; no such theory is at hand.
- **Rests on:** That having only one state also tells which numbers it holds.
- **Sources:** Brane overlaps with a Wishart distribution and rank limited by Z: from memory; a web search confirmed only the general frame (arXiv 2002.08950).

### 642. Short waves that return as long forces (QGRAV-024): DEAD

The claim: on a noncommutative space one nonplanar integral gives both an infrared force term and a finite vacuum remainder. Finished: the star product does not alter the quadratic action, so the one-loop vacuum energy, (1/2) sum ln(p^2 + m^2), is exactly the ordinary one with its huge value. The nonplanar change begins only with two-loop vacuum graphs. The planar half of the self-energy diverges as before too; only the nonplanar half becomes a term lambda/(theta^2 p^2), up to loop numbers. So the two ends are not tied in the way the row needs, and a constant can be subtracted without touching the infrared term. What is left is a scale: p^4 about lambda/theta^2, a0 about c^2 p, that is c^2 lambda^(1/4)/sqrt(theta). With a two-loop energy about 1/theta^2, kappa^2 is about theta/(Planck length)^2 times unknown numbers. The noncommutativity length does not cancel. The new term is also linear in the field, so it marks a distance and not a pull, and it depends on the direction.

- **Breaks at:** Steps 1 and 3: the one-loop vacuum energy is planar and does not contain the noncommutativity at all, so the big constant stays and is not tied to the 1/p^2 term. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(x)`; x is theta over the Planck length squared, times couplings; no natural range (1 if the grain is the Planck length)
- **Nearest repair:** Using the two-loop graphs, the ratio still holds theta over the Planck length squared, which is free.
- **Rests on:** That the vacuum graph and the self-energy share one nonplanar integral.
- **Sources:** Infrared terms from nonplanar loops: from memory.

### 643. Scalar theory equal to its own Fourier transform (QGRAV-025): DEAD

The claim: at the self-dual point of the noncommutative scalar, position and momentum enter alike, so the confining term (curvature) and the kinetic term (push) are equal and a constant is excluded. Finished: at that point the action holds p^2 + 4 x^2/theta^2, and the coupling does not run. A constant times the volume, however, contains no field; the duality, which exchanges p and 2x/theta, leaves it unchanged. So it is not excluded, and the solved planar model does need its vacuum energy subtracted separately: the energy per cell diverges and is normalised away. Only field correlations are predicted. The sign is wrong as well: a confining term is an ordinary spring, while expanding space gives a body at rest an inverted spring. Finally theta stays: a0 is of order c^2/sqrt(theta) and rho_DE of order hbar/(c theta^2), so kappa^2 is about theta over the Planck length squared, times a function of the coupling. The spring also has a centre, so observers would notice where they are.

- **Breaks at:** Step 3: a field-independent constant is untouched by the exchange of position and momentum, so the duality does not forbid it; the exact solution needs it subtracted. *(nothing forbids an added constant)*
- **kappa, granted:** `sqrt(x)`; x is theta over the Planck length squared, times a function of the coupling; no natural range
- **Nearest repair:** None: even with the constant set to zero by hand, theta over the Planck length squared remains.
- **Rests on:** That a symmetry of the fields also fixes the energy of the vacuum.
- **Sources:** Self-dual point and the vanishing of the running: from memory.

### 644. Volume in whole units from two sphere maps (QGRAV-026): DEAD

The claim: four-volume is counted by two maps Y and Y' onto spheres, their constraint limits the gradient of one, and that gradient is the cold charge. Finished: the constraint is that the sum of the two Jacobians equals the volume density, det(dY) + det(dY') = sqrt(g). With it a constant in the action is only a whole number times a unit, and Lambda returns as an integration constant; that part is sound. Now take a static radial map round a mass. A map that does not change in time has no derivative along time, so its four-dimensional Jacobian is zero. If the charge map is static, it drops out of the constraint altogether and its gradient may be anything; the other map must then carry all the volume and depend on time. If both are static the constraint reads 0 = sqrt(g), which is impossible. So no largest gradient exists, and the integration constant Lambda is itself free.

- **Breaks at:** Step 3: the constraint binds only the sum of two Jacobians. A static map has zero Jacobian, so its spatial gradient is not limited at all. *(the theorem or formula is false or does not apply)*
- **Nearest repair:** None: binding the gradient itself (as in mimetic models) needs a further constraint with its own length, which is chosen.
- **Rests on:** That fixing a volume fixes a slope.
- **Sources:** Two-map volume condition: from memory.

### 645. Decaying brane as both dust and vacuum (QGRAV-029): DEAD

The claim: one action, L = -V(T) sqrt(1 + (dT)^2), holds cold dust (the rolled brane), dark energy (the brane still at the top) and the push. Finished for static gradients: the flux is V E/sqrt(1 + E^2), which never passes V. So there is a ceiling, set by the tension. The energy scale of the push is the tension itself, a0^2/(4 pi G) = V, and if V = rho_DE c^2 then s = 1 and kappa = sqrt(4 pi), granted. Two steps break. The top of V is unstable: the tachyon rolls off within about a string time, some 1e-13 seconds if the tension is today's dark energy, so that part does not last. And the root gives D = E/sqrt(1 + E^2) in place of E/(1 + E). For weak pulls g_N = g^3/(2 a0^2), so g goes as the cube root of g_N, which is not the measured law. Other vacuum energies, from the hidden space, can also be added.

- **Breaks at:** Step 2: the unrolled part at the top of the potential decays within a string time, so it cannot be today's lasting dark energy. *(does not last while space grows)*
- **kappa, granted:** `sqrt(4*pi)` = 3.54 canonical / 2.93 alt
- **Nearest repair:** A stable brane (constant V) lasts and gives s = 1, kappa = sqrt(4 pi), but with g going as the cube root of g_N: another law of galaxies.
- **Rests on:** That the brane can stay at the top of its potential for the age of the universe.
- **Sources:** Tachyon action with a potential times a square root: from memory.

### 646. Edge of stability of flux-dissolving antibranes (QGRAV-030): DEAD

The claim: antibranes in a warped throat puff up into a fivebrane; at the critical ratio p/M the energy is fixed, and the crowding of dissolved charge is the push. Finished by program from the known fivebrane potential: the resting state disappears at p/M = 0.0805, at angle pi/4, with energy 0.138 in tension units. Now the second slope of the resting energy with respect to p: it is -4.8 at p/M = 0.02, -16 at 0.06, and falls without limit towards the edge. It is negative: each further antibrane costs less than the one before, because the shape gives way. The charges attract; there is no push, and at the edge the response is infinite. Only with the shape held stiff by hand is the slope positive (6.69), which gives s = 3.19 and a granted number. Furthermore the energy is not fixed by tension and ratio: the warp factor hangs exponentially on another flux number, and the energy that holds the hidden volume adds a negative part.

- **Breaks at:** Step 2: the energy of the resting state is concave in the dissolved charge, so its second slope is negative and runs to minus infinity at the edge. Crowding attracts in place of pushing apart. *(wrong sign, or bends the law the wrong way)*
- **kappa, granted:** `sqrt(4*pi/3.1949)` = 1.98 canonical / 1.64 alt
- **Nearest repair:** Holding the shape stiff gives s = 3.19, but no state at rest does that, and the warp factor still makes the vacuum energy free.
- **Rests on:** That crowding of the dissolved charge costs energy.
- **Sources:** Fivebrane potential with b0^2 = 0.93266: from memory; the critical ratio of about 0.08 comes out as known.

### 647. Tension left over when brane charges cancel (QGRAV-031): DEAD

The claim: brane charges cancel but tensions do not, and the leftover is dark energy, while open strings on the same branes give the push. Finished for the simplest model, 32 antibranes on a mirror plane: charge -32 + 32 = 0, tension 32 + 32 = 64 units. The push of a current on one brane follows the square-root action, whose energy scale is that brane's tension T. The volume does cancel: rho_DE c^2 = 64 a0^2/(4 pi G), s = 64, kappa = sqrt(pi)/4, granted. If all 32 branes share the current, s = 2. Now the break: the leftover tension comes with a slope in the dilaton and nothing holds it. The string coupling and the hidden size run at the rate of the expansion itself, so G and rho_DE do not stand still and no lasting vacuum exists. The root has only even powers and limits the strength, not the load: D = E/sqrt(1 - E^2), the reverse of D = E/(1 + E).

- **Breaks at:** Step 2: the leftover tension is a runaway potential for the dilaton, not a constant. It has no static or lasting expanding solution with fixed G, so it is not a cosmological constant. *(does not last while space grows)*
- **kappa, granted:** `sqrt(4*pi/64)` = 0.443 canonical / 0.366 alt
- **Other readings:** the current is shared by all 32 branes: `sqrt(4*pi/2)` = 2.51 canonical / 2.07 alt
- **Large number:** comes in: 64 = 32 + 32, the count of branes and mirror charge from charge cancellation in ten dimensions; it reaches kappa as 1/8
- **Nearest repair:** Fixing the dilaton needs further energies of the same size, which destroy the count of 64; no version with nothing chosen was found.
- **Rests on:** That the leftover tension stays constant.
- **Sources:** Model with 32 antibranes and an orientifold plane, and the open-string square-root action: from memory.
- **Second worker:** DEAD. The push on a brane is said to be form B. The brane field has energy T(sqrt(1+D^2)-1), with even powers only and a capped field instead of a capped load, so it gives another law. kappa `sqrt(4*pi/64)` = 0.443 canonical / 0.366 alt.
- **Second worker:** DEAD. The leftover tension is not a constant vacuum energy: it is a slope for the dilaton, which begins to run, so the tension and the string coupling change with time.

### 648. Modular symmetry joins vacuum sum and coupling sum (QGRAV-032): FREE

In a closed string theory the one-loop vacuum energy is an integral over the fundamental domain, whose area is pi/3, and unfolding turns it into a regulated sum over physical states, rho ~ (M_s^2/24) x Str M^2 up to normalisation. A shift of a gauge coupling is a similar sum with charge squared as weight. These statements stand. But the second sum is a pure number, the shift of a coupling: it gives the stiffness of the weak push and holds no a0. A scale at which the push saturates comes only from the next sum, with charge to the fourth over mass to the fourth. For one light tower of mass m, rho is of order m^4/(64 pi^2) in natural units, and the saturation scale is set by m and the charge. So the ratio hangs on the charge, on the balance of bosons and fermions in the tower, and on which states dominate both sums. That is the choice of the model: kappa = sqrt(4 pi/x), x model-dependent.

- **kappa:** `sqrt(4*pi/x)`; x is x = rho_DE c^2 over a0^2/(4 pi G), fixed by the spectrum and charges of the chosen string model; no natural range without a model
- **Large number:** comes in: the loop factor 64 pi^2 in the vacuum energy of a light tower; it enters x together with the free charge
- **Nearest repair:** Replacing the coupling sum by the fourth-power sum gives the push a scale, but the tower's charge remains a choice.
- **Rests on:** The choice of the string model and its light tower.
- **Sources:** Vacuum energy as a regulated supertrace, domain area pi/3, unfolding: from memory.

### 649. Empty expanding space from string duality alone (QGRAV-033): DEAD

The claim: string duality leaves one even function F(H); where F and its slope both vanish, space expands without a constant, and the same function gives a static pull. Finished: with the dual dilaton Phi the equations are d/dt(exp(-Phi) F') = 0 and Phi'^2 = F - H F'. A double zero at H0 gives constant H and constant Phi. But Phi = 2 phi - 3 ln a, so the real dilaton grows as phi' = 3 H0/2, and Newton's G, which goes as exp(2 phi), grows as exp(3 H0 t). This is expansion only in string units, not a lasting vacuum with fixed G. Next, for a static gradient H^2 turns into -H^2, so the static double zero is a zero of F at negative argument; nothing ties it to the first. A constant multiplying exp(-Phi) also respects the duality, so a constant is not excluded. If the two zeros are at H0 and x H0, a0 = x c H0 and kappa = x sqrt(8 pi/3).

- **Breaks at:** Step 1: at the double zero the duality-invariant dilaton is constant, so the true dilaton runs and G grows as exp(3 H t). It is not a lasting empty space with constant G and rho_DE. *(does not last while space grows)*
- **kappa, granted:** `x*sqrt(8*pi/3)`: 0.289 to 28.9 canonical / 0.239 to 23.9 alt for x from 0.1 to 10; x is ratio of the static double zero to the one in time; of order one if both sit at the string scale
- **Nearest repair:** Solutions with a fixed true dilaton need F' = 0 with F = 9 H^2, a different condition on an unknown function; the ratio x stays free.
- **Rests on:** That one unknown function has two linked double zeros.
- **Sources:** Double-zero condition with constant duality-invariant dilaton: looked up, arXiv 1905.06583. Field equations from memory.

### 651. Fermi sea of eigenvalues in an inverted well (QGRAV-036): DEAD

The claim: eigenvalues in an inverted well repel with an energy exactly cubic in their density; the filling level mu gives the vacuum energy, and the pull that empties the sea gives a0. Finished for mass m and rate w: the density is sqrt(m^2 w^2 x^2 - 2 m mu)/(pi hbar). The turning point is x_t = sqrt(2 mu/m)/w, and the pull there is w^2 x_t, so its square is 2 mu w^2/m. The energy of the sea goes as mu^2/(hbar w) times ln(cutoff/mu). The ratio pull^2/energy goes as 1/(mu ln(cutoff/mu)). The match with the push also fails: here the energy is cubic in the density of the charge, there cubic in the flux and with a quadratic term in front. A constant can still be added to the Hamiltonian; it moves no eigenvalue, and it is not a shift of the filling. A number comes only by setting w = H and placing the turning point at the horizon c/H: a0 = c H, granted.

- **Breaks at:** Step 3 together with 'to work out': pull^2 over sea energy goes as 1/(mu ln(cutoff/mu)), so filling level and cutoff survive. Step 4 is false as well: an added constant does not move the filling. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `sqrt(8*pi/3)` = 2.89 canonical / 2.39 alt
- **Nearest repair:** Fixing the turning point at the horizon gives a0 = c H, but that is a choice of the filling level and no longer uses the cubic energy.
- **Rests on:** That the filling level drops out between the pull and the vacuum energy.
- **Sources:** Collective field theory of the inverted oscillator: from memory.

### 652. A potential joining two curvatures (QGRAV-037): DEAD

Reduced on spheres of area 4 pi r^2, gravity becomes two-dimensional with the area as dilaton. Its potential is, up to a factor, U = 1/r - (8 pi G/c^4) r (rho_DE c^2 + W(|P|)). Outside, W = 0; inside, W is that of the calm charge. The flux at radius r is P = M_calm(r)/(4 pi r^2), so the inner potential is a different function for each amount of enclosed charge, and so is the place of the join, near r = sqrt(G M/a0). Stability of heat balance is moreover an inequality on the sign of a slope, not an equation, and it speaks of a horizon in contact with the inner region, which a calm halo lacks. If one sets inner and outer energy equal at the join as a stand-in, rho_DE c^2 = (a0^2/(4 pi G))(-ln(1-x) - x) with x the load at the join, so kappa = sqrt(4 pi/(-ln(1-x) - x)), which slides over all values as x runs from 0 to 1.

- **Breaks at:** The reduced potential contains the enclosed calm charge, so the slope at the join depends on the mass of the galaxy; and thermal stability is an inequality, not a relation that fixes a slope. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `sqrt(4*pi/(-log(1-x)-x))`: 48.4 to 2.99 canonical / 40 to 2.47 alt for x from 0.1 to 0.9; x is x = load D at the join, anywhere between 0 and 1, depending on the source and where the join is put
- **Nearest repair:** None: holding the load at the join fixed gives a number for each load, and nothing chooses the load.
- **Rests on:** That one dilaton potential serves all galaxies.
- **Sources:** Spherical reduction of gravity: from memory.
- **Second worker:** DEAD. The reduced potential holds the galaxy's mass, so a condition on its slope gives a mass or a radius; and the curvatures are the reverse of those in the joined solution.

### 653. Chern-Simons state as the calm state (QGRAV-038): DEAD

The claim: in the Chern-Simons (Kodama) state the electric field is exactly the curvature of its connection over Lambda, and the field at which this fails is the law's ceiling. Finished: the semiclassical relation is F = (Lambda/3) Sigma up to sign, a linear equation. It says that the self-dual Weyl curvature is zero, so its solution is empty de Sitter space. A round mass has Weyl curvature GM/r^3, which is not zero, so the relation fails for every mass however small and not at a ceiling. If failing is taken to mean GM/r^3 = Lambda c^2/3 = H^2, the pull there is H^2 r = H^(4/3) (GM)^(1/3), which grows with the mass; galaxies would not share one a0. Only for the largest mass that fits into the horizon, GM = c^3/(3 sqrt(3) H), does a pure number come: g = c H/sqrt(3), kappa = sqrt(8 pi)/3, granted. Coupling a charge current would also add a coupling that has to be chosen.

- **Breaks at:** Step 4: the self-dual relation is linear and fails for any mass at all, since a mass has Weyl curvature GM/r^3. The pull at which that curvature reaches H^2 is H^(4/3) (GM)^(1/3), different for each mass. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `sqrt(8*pi)/3` = 1.67 canonical / 1.38 alt
- **Other readings:** the pull H^2 r taken at the horizon r = c/H: `sqrt(8*pi/3)` = 2.89 canonical / 2.39 alt
- **Nearest repair:** None: a state that also admits masses is no longer the exact state, and the scale then goes with the mass.
- **Rests on:** That an exact vacuum relation stays true with matter up to a certain field.
- **Sources:** Chern-Simons state and self-duality relation: from memory.

### 654. Face weight that restores smooth symmetry (QGRAV-039): DEAD

The claim: spin-foam sums have a face weight at which coordinate freedom returns; slightly off it one unstable direction makes one length, so the ratio of the charge's repulsion to the vacuum curvature is universal. Finished: published work with restricted shapes reports the weight near 0.6 to 0.7, and in the space of face weight, Lambda and G a fixed point with one repulsive and two attractive directions. But with a single unstable direction every dimensionless quantity on the way out is universal, also hbar G Lambda/c^3. That number then comes from exponents and amplitudes of ordinary size, while our universe has about 1e-122. To have both G and Lambda as observed, a second direction must be adjustable; then the repulsion scale compared with Lambda depends on where one leaves the fixed point, and kappa is free. Either way step 4 fails. With one length only, a0 = x c H, x an amplitude that nobody has computed for a charged link.

- **Breaks at:** Step 4: one unstable direction would also fix G times Lambda as a universal number of ordinary size, against the observed 1e-122; with a second direction to repair that, the ratio is no longer universal. *(hopeless in size)*
- **kappa, granted:** `x*sqrt(8*pi/3)`: 0.289 to 28.9 canonical / 0.239 to 23.9 alt for x from 0.1 to 10; x is amplitude ratio of repulsion scale to curvature scale, for a charged link whose rule must be chosen; of order one if universal
- **Nearest repair:** Two adjustable directions allow our G and Lambda, but then kappa depends on the trajectory.
- **Rests on:** That one unstable direction can serve a universe with two widely different lengths.
- **Sources:** Fixed point with one repulsive and two attractive directions, weight near 0.69: looked up, arXiv 1804.00023. No charged link was found there.

### 655. Melon diagrams at their critical coupling (QGRAV-040): DEAD

The sum of melon diagrams obeys G = 1 + lam G^(D+1). It ends at lam_c = D^D/(D+1)^(D+1), where G_c = (D+1)/D and G = G_c - K sqrt(1 - lam/lam_c), K = sqrt(2(D+1)/D^3). Integrating (G-1)/lam gives the free energy there, F = (D+1) ln((D+1)/D) - 1. For D = 4: K = 0.3953, F = 0.1157, ratio 3.416. A program confirms both. So the arithmetic closes and gives a pure number. The step that fails is the first: at this end point no extended space appears. The dominant melons are branched trees, with fractal dimension 2 and spectral dimension 4/3, not four-dimensional space; that is a proven result. F is also a non-universal constant, the value of a smooth function which any change of the weights shifts, while only the power 1/2 is universal. If the ratio is nevertheless read as a0^2/(4 pi G rho_DE c^2), kappa = sqrt(4 pi K/F) = 6.55.

- **Breaks at:** At the critical point melon diagrams form branched trees with fractal dimension 2, so no extended space with a vacuum energy per volume appears. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(4*pi*sqrt(10/64)/(5*log(5/4)-1))` = 6.55 canonical / 5.41 alt
- **Other readings:** three-dimensional cells, D = 3: `sqrt(4*pi*sqrt(8/27)/(4*log(4/3)-1))` = 6.74 canonical / 5.57 alt; square of the amplitude over the free energy: `sqrt(4*pi*(5/32)/(5*log(5/4)-1))` = 4.12 canonical / 3.4 alt
- **Large number:** cancels: 1/lam_c = 3125/256 = 12.2, the growth rate of melons with D = 4; it does not enter the ratio
- **Nearest repair:** Models tuned to other diagrams may give a sphere or a plane instead of trees, but not a four-dimensional space with one fixed ratio.
- **Rests on:** That critical melons are continuum space.
- **Sources:** Melonic equation and branched-tree result (fractal dimension 2, spectral dimension 4/3): from memory; amplitudes derived here.

### 656. Dressed scaling weights of the conformal factor (QGRAV-041): DEAD

The conformal factor sigma with its own four-derivative dynamics dresses every operator: an operator with bare weight p enters the action with exp(b sigma), where b - b^2/(2 Q^2) = p, so b = Q^2 (1 - sqrt(1 - 2p/Q^2)). For the volume p = 4, for the curvature p = 2. The law's weak energy is the third power of a gradient. Under a change of scale its density gets e^(4 sigma) e^(-3 sigma), so p = 1. The route then demands that this operator be marginal and solves for Q^2. But b is by construction the power that makes the operator marginal; the equation has a real solution for every Q^2 of 2 or more. The demand is already met and fixes nothing. Demanding instead that the weight stay undressed, b = 1, forces Q^2 to infinity, which switches the whole effect off. Besides, weights give powers of scale, never the amplitude in rho_DE c^2 = x a0^2/(4 pi G). So x stays open, kappa = sqrt(4 pi/x).

- **Breaks at:** Marginality does not fix Q^2: the dressing exponent is defined so that the operator is marginal, and for the three-halves energy it exists for every Q^2 of at least 2. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(4*pi/x)`; x is x = rho_DE c^2 over a0^2/(4 pi G), an amplitude that scaling weights do not contain
- **Nearest repair:** Demanding equal weights of two operators gives a condition only if their bare weights agree, and still no amplitude.
- **Rests on:** That marginality of the push is an extra condition on Q^2.
- **Sources:** Dressing relation for the conformal factor: from memory, checked against the known form alpha = (1 - sqrt(1 - 8/Q^2))/(4/Q^2).

### 657. Only allowable complex geometries count (QGRAV-042): DEAD

The rule says a complex metric counts only if the sum of the sizes of the phases of its metric entries stays below pi. The route hopes that too strong a push breaks it, and that the calm state sits at the edge. But every ordinary real space-time already sits exactly at the edge: one time direction gives a phase pi, the space directions give 0, sum = pi. So the edge is common to all real histories, with any a0, and picks out none. Nor does the push help in the saddle that makes empty space: that space is uniform, and by div P = density above the mean the flux is zero, so W = 0 and the contour is that of plain empty space. Putting in lumps changes the phases by an amount depending on how many lumps and how loaded they are. Granting an edge at some energy ratio a0^2/(4 pi G rho_DE c^2) = x gives kappa = sqrt(4 pi x), with x unfixed.

- **Breaks at:** Sitting at the edge of the phase bound does not select a push: every real space-time has phase sum exactly pi, whatever a0 is, and the uniform saddle carries no flux at all. *(true for every a0)*
- **kappa, granted:** `sqrt(4*pi*x)`; x is x = a0^2/(4 pi G rho_DE c^2) at the supposed edge; depends on the load and number of the lumps put in, no natural value
- **Nearest repair:** One could ask when a lumpy saddle first becomes inadmissible, but that depends on the lumps and is an upper bound, not a value.
- **Rests on:** That the calm state is singled out by lying on the bound.
- **Sources:** Phase criterion for allowable complex metrics: from memory.
- **Second worker:** DEAD. The push does not bend the complex path: in an even closed space P = 0 and W = 0, so the phase bound does not contain a0 and holds or fails alike for every a0.

### 658. Positive spectral weight in expanding space (QGRAV-043): DEAD

The claim: a density correlator in expanding space is a sum over representations with positive weight; the smallest push that keeps the weight positive gives a0. Finished at one loop: the correlator needs only the part of the energy that is quadratic in the flux. That part is W = (a0^2/(4 pi G)) D^2/2 with D = 4 pi G |P|/a0, so W = 2 pi G |P|^2: a0 has dropped out. This push matches gravity's own term for every a0. The next term, W3 = (4 pi G)^2 |P|^3/(3 a0), enters only when there is a mean flux, and then with that flux, which depends on the body. Moreover, positivity is automatic in any unitary theory. An attraction that is too strong does not turn a weight negative; it moves a pole and makes an instability. The only pure number at hand is the lower edge of the principal series, 3/2 in units of H. Read as a pull it would give a0 = (3/2) c H, granted.

- **Breaks at:** Steps 2 to 4: the one-loop correlator sees only the quadratic part 2 pi G |P|^2 of the push energy, which does not contain a0, so the condition holds or fails for every a0 alike. *(true for every a0)*
- **kappa, granted:** `1.5*sqrt(8*pi/3)` = 4.34 canonical / 3.59 alt
- **Nearest repair:** None: with a mean flux the cubic term enters, but the limit then depends on the density of the charge.
- **Rests on:** That a positivity condition on small ripples knows the scale of a nonlinear push.
- **Sources:** Spectral decomposition in de Sitter space, principal series m^2 = (9/4 + nu^2) H^2: from memory.

### 659. Phase of the sphere must cancel (QGRAV-045): DEAD

The claim: gravity on a four-sphere has a phase, an observer's negative modes can cancel it, and this fixes the stiffness of the cold charge's push. Finished: a worldline on a great circle of radius L has sideways ripples with weights m (n^2 - 1)/L^2. The mode n = 0 is negative in each of three directions, whatever the mass m. An observer therefore supplies his modes without any push. Adding a stiffness k gives n^2 - 1 + k L^2, so the count changes at k = 1/L^2: demanding a certain count allows a whole interval of k. Worse, k comes from the quadratic part of the push energy, W = 2 pi G |P|^2, which does not contain a0 at all. So the count is the same for every a0. The crossing marks a rate, w = H, and not a pull. A pull appears only after multiplying by a length; with L = c/H it is a0 = c H, kappa = sqrt(8 pi/3), granted.

- **Breaks at:** Steps 2 and 4: the mode count rests on the quadratic push energy, 2 pi G |P|^2, which is free of a0; and a wanted count holds on a whole interval of stiffness, not at a crossing. *(true for every a0)*
- **kappa, granted:** `sqrt(8*pi/3)` = 2.89 canonical / 2.39 alt
- **Nearest repair:** None: the count for a plain observer needs no push, so it says nothing about a0.
- **Rests on:** That a whole number of modes can fix a continuous strength.
- **Sources:** Phase of the sphere and its cancellation by an observer: from memory, existence of the argument looked up (arXiv 2412.14014, abstract).

### 660. Bound branes that fractionate and spread (QGRAV-047): DEAD

The route needs a fixed area for each unit of cold charge, so that charge per area, and with it the field, has a ceiling a0 = 4 pi G m/(area per unit). For bound branes the known sizes say otherwise. With three charges the area is A = 8 pi sqrt(n1 n2 n3) Planck areas, so for equal numbers A grows as n^(3/2): the area per unit grows as n^(1/2). The largest field then falls with the size of the body and is no constant of nature. With two charges A grows as n, and the area per unit is indeed fixed, but it is about one Planck area, which gives a0 of order m c^3/hbar with m the mass of a unit, a number unrelated to the vacuum energy. Nor does unspent tension fill all space: it lies where the branes are and adds to their mass. Granted, a0 = x c H_L with x = m c^2/(hbar H_L) times a factor of order one.

- **Breaks at:** The area of a three-charge bound state grows as the 3/2 power of the charge, so area per charge is not fixed; where it is fixed (two charges) it is the Planck area and unrelated to the vacuum energy. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `x*sqrt(8*pi/3)`; x is x = a0/(c H_L), about m c^2/(hbar H_L) with m the mass of one unit of charge; any size
- **Large number:** comes in: the number n of branes: the area per unit goes as the square root of n, and is counted in Planck areas
- **Nearest repair:** The two-charge case has a fixed area per unit but leaves the mass of a unit free and contains no vacuum energy.
- **Rests on:** That area grows in proportion to charge.
- **Sources:** Horizon area proportional to the square root of the product of the charges, two-charge size: from memory.

### 661. Shell where a brane's tension reaches zero (QGRAV-048): DEAD

A brane wrapped on a curved space carries an induced negative charge, and its tension is proportional to V(r) - V*, with V(r) the size of the wrapped space at distance r and V* a fixed microscopic size. Take the standard case with three open directions. The volume ratio is V(r) = V (1 - c2 N/r)/(1 + c6 N/r), so the tension vanishes at a shell radius r_e proportional to N, the number of branes. The field there is N/r_e^2, proportional to 1/N. So the shell does not name one pull: a body with twice the charge has half the pull at its shell. The law needs the same a0 for all bodies. Step 3 also fails. The tension far away belongs to the brane, not to the space around it; that space is flat, with vacuum energy zero, because the solution keeps part of its supersymmetry. Removing V between two such statements leaves the charge N, and no kappa.

- **Breaks at:** Step 2. The shell radius grows in proportion to the charge, so the field at the shell goes as 1/N and names no universal pull; step 3 is false too, since the space far from the brane has zero vacuum energy. *(the scale drops out, or depends on a body)*
- **Large number:** cancels: V* = (2 pi)^4 in string units, 1559, the self-dual size of the wrapped space; only its ratio to V enters
- **Nearest repair:** None: a cap that is the same for every body would need a radius growing as the root of the charge, which three open directions do not give.
- **Rests on:** That the field at the shell is the same for every charge.
- **Sources:** ['enhancon radius and running tension of wrapped branes, from memory']

### 662. Celestial symmetry algebra with a cosmological term (QGRAV-050): DEAD

The deformed algebra of soft gravitons is [w(p,m,a), w(q,n,b)] = (m(q-1) - n(p-1)) w(p+q-2) - Lambda (a(q-2) - b(p-2)) w(p+q-1). The route adds one tower S of charged fields with self-coupling e and hopes that closure ties e to Lambda. We did it: let w act on S by the same kind of rule, and set [S_i, S_j] = e eps_ijk S_k (p+q-1). A program tried 500 random triples of each type for several values: the Jacobi identities hold exactly for every e, with Lambda = 0, 1 or 3. The reason is simple. Rescaling S by a number changes e by that number, so its size has no meaning in the algebra. The same goes for Lambda: rescaling w(p) by u^(p-2) turns Lambda into u Lambda, so only its sign or its being zero counts. An algebra therefore cannot fix the ratio of two amounts here. A tower with a single charge has e = 0 anyway. Formally kappa = x sqrt(8 pi/3), x free.

- **Breaks at:** The Jacobi identities hold for any self-coupling of the charged tower; both the coupling and Lambda can be rescaled by renaming the generators. *(true for every a0)*
- **kappa, granted:** `x*sqrt(8*pi/3)`; x is x = a0/(c H_L), the self-coupling of the tower, any value, since a rescaling of the generators changes it
- **Nearest repair:** A norm on the generators, from two-point functions, would give the sizes meaning, but that norm holds G and the charge as separate inputs.
- **Rests on:** That closure of the algebra fixes the self-coupling.
- **Sources:** Deformed bracket: looked up, summary of arXiv 2606.24285 citing 2312.00876; the charged tower was added here.

### 664. Vacuum constant absorbed by the causal action (QGRAV-052): FREE

In causal fermion systems an action is minimised at fixed total volume, and Einstein's equations come out in the continuum limit. A volume constraint does make an added constant harmless inside the action. But the literature states the result plainly: the constant of gravity scales as the square of a microscopic length, G ~ delta^2, and the cosmological constant is not determined by the method. The multiplier of the volume constraint is a number of the minimiser and has not been shown to be the Lambda in the equations. The second half, a stiffness against extra static charge with a largest load, is not known there either: the limit gives ordinary linear Maxwell and Einstein fields. Both would have to come from higher orders, which depend on how the filled sea is cut off at short distance, and this cut-off is left open by the theory. With x = rho_DE c^2/(a0^2/(4 pi G)), kappa = sqrt(4 pi/x). No step is shown false, but x hangs on the regularisation.

- **kappa:** `sqrt(4*pi/x)`; x is x = rho_DE c^2 over a0^2/(4 pi G), set by the short-distance cut-off of the sea; no natural range known
- **Nearest repair:** A true minimiser of the causal action would supply the cut-off; none is known for a realistic system, so there is no calculation to set up yet.
- **Rests on:** That the regularisation, left open today, will turn out unique.
- **Sources:** G ~ delta^2 and Lambda not determined: looked up, summaries of arXiv 2109.05906 and 1605.04742.

### 665. Space as a network that froze into order (QGRAV-054): DEAD

The claim: space is a graph that froze into a regular lattice; leftover energy per site is dark energy, extra links are cold charge, and freezing ties the two. Finished with the usual cost for a site of valence v, g exp(p (v0 - v)^2): at the right valence each site still costs g, so the leftover energy is g per site. One extra link costs 2 g (exp(p) - 1). Two extra links that share a site cost g (exp(4p) - 2 exp(p) + 1) more than two far apart: they do repel. The ratio of repulsion to leftover energy is exp(4p) - 2 exp(p) + 1, which hangs on p. Freezing happens below some temperature for every p, so it fixes no coupling ratio. And the leftover g is only a matter of writing: with exp(...) - 1 as the cost it is zero, while freezing and repulsion remain the same. Granting energy per cell for energy per cell, s = 1/ratio.

- **Breaks at:** Steps 1 and 4: the leftover energy per site can be shifted by any constant without changing freezing or repulsion, and freezing occurs for every steepness p, so it fixes no ratio. *(nothing forbids an added constant)*
- **kappa, granted:** `sqrt(4*pi*(exp(4*x)-2*exp(x)+1))`: 1.88 to 25.1 canonical / 1.55 to 20.7 alt for x from 0.1 to 1; x is p, the steepness of the cost of a wrong valence in the graph energy; of order 0.1 to 1
- **Nearest repair:** Forbidding the constant by hand leaves the ratio exp(4p) - 2 exp(p) + 1, still free through p.
- **Rests on:** That the zero point of the graph's energy means something.
- **Sources:** Valence term of the graph Hamiltonian: from memory.

### 666. Angles and areas of curved building blocks (QGRAV-055): DEAD

The identity is right: for a block of constant curvature K in four dimensions, 3 K dV = sum of (triangle area) x d(angle). With K = Lambda/3 the block action is 3 K V/(8 pi G), and the coefficients are indeed rational. But an excess angle at a triangle is simply curvature, held at that triangle. Many small excess angles add up to ordinary Einstein gravity, whose static round solution is Newton's pull plus the vacuum's own; no new push appears. A largest pull arises only because an angle cannot exceed 2 pi: a bend of angle theta across a block of edge l is a pull of about c^2 theta/l. That is set by l. In the continuum limit l goes to 0 and the largest pull goes to infinity. If the block edge is taken as x times smaller than the vacuum curvature radius, a0 = x c H_L and kappa = x sqrt(8 pi/3), so the edge is the answer put in.

- **Breaks at:** The largest pull from an angle excess is about c^2 (angle)/(block edge); it depends on the block edge and has no limit in the continuum, where only Einstein gravity without a push remains. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `x*sqrt(8*pi/3)`; x is x = a0/(c H_L), the bend angle (up to 2 pi) times curvature radius over block edge; 2 pi for a block as big as the curvature radius, without upper end for finer blocks
- **Other readings:** full angle 2 pi on one block as large as the curvature radius: `2*pi*sqrt(8*pi/3)` = 18.2 canonical / 15 alt
- **Nearest repair:** Taking the block edge equal to the curvature radius gives a number, but that edge is chosen and space would be a handful of blocks.
- **Rests on:** That an angle excess has a largest pull independent of the block size.
- **Sources:** Schlaefli identity and Regge action with curved blocks: from memory.
- **Second worker:** DEAD. In the block action the angle variations cancel exactly against the volume variations through this identity, so it gives no force between an angle excess and volume. kappa `3*x*sqrt(8*pi/3)`: 0.0868 to 8.68 canonical / 0.0718 to 7.18 alt for x from 0.01 to 1.

### 668. Strings over p-adic numbers with exact lumps (QGRAV-057): DEAD

As p goes to 1 the field equation has the energy density (phi')^2/2 + V, V = phi^2/2 - phi^2 ln(phi) in natural units. The hill at phi = 1 has height 1/2; the lump A exp(-r^2/2) solves the equation exactly. So the ratio of lump tension to hill height is a pure number. We computed the energy of two lumps minus twice the energy of one, for distances 1 to 6. In one dimension it is -7.0, -3.8, -1.3, -0.26, -0.03, -0.002; in three it is -163, -87, -29, -5.9, -0.7, -0.05. It is always negative and dies off like a Gaussian: lumps attract, there is no push, and a gas of them clumps. The other leg fails too: the hill's height is the energy of an unstable state. The state empty space settles into, phi = 0, has V = 0, and a constant added to V changes no lump. Granted, with x the ratio of push scale to hill height, kappa = sqrt(4 pi x).

- **Breaks at:** Two lumps attract at every distance computed, from 1 to 6 widths, so a gas of them has no push. *(wrong sign, or bends the law the wrong way)*
- **kappa, granted:** `sqrt(4*pi*x)`; x is x = a0^2/(4 pi G) over the height of the potential; the computed force has the wrong sign, so no natural value
- **Nearest repair:** Lumps of opposite or complex phase can repel, but then the field is another one and the overlap force dies off as a Gaussian, not as the law asks.
- **Rests on:** That overlapping lumps push each other apart.
- **Sources:** Potential phi^2 log phi in the limit p to 1: looked up, summary of hep-th/0009103; lump and force derived here.

### 669. Gravity with no scale in its action (QGRAV-058): DEAD

The claim: with only pure-number couplings, the scalar's value s makes gravity's strength, a small vacuum remainder and the push. Finished, in units hbar = c = 1: 1/(8 pi G) = xi s^2, rho_DE = lambda s^4/4, and a push scale a0 = h s. So kappa^2 = a0^2/(G rho_DE) = 32 pi xi h^2/lambda. The mass s drops out, but xi, h and lambda stay. The vacuum energy vanishes only if the quartic lambda and its slope vanish at the same point. The scale s that quantum effects make takes care of one of these conditions; the other is a fine tuning, as with every vacuum constant. If the remainder were the second-order loop term, lambda would be about g^8/(16 pi^2)^2, near 1e-5 for ordinary couplings, while dark energy with s near the Planck mass needs about 1e-122. The miss is over a hundred powers of ten, and h would have to be as small as 1e-61 while the quasi-fixed ratios are of order one.

- **Breaks at:** Steps 2 and 3: nothing makes the quartic and its slope vanish together; that is a tuning. If the remainder really is a second-order loop term, the vacuum energy is more than a hundred powers of ten too large. *(hopeless in size)*
- **kappa, granted:** `sqrt(32*pi*x)`; x is xi h^2/lambda: gravity coupling times push coupling squared over the leftover quartic; no natural range, since lambda must be tuned
- **Large number:** comes in: (16 pi^2)^2, about 25,000, the loop factor squared in the leftover quartic; it would reach kappa as 16 pi^2, with unknown couplings beside it
- **Nearest repair:** Tuning lambda by hand keeps the theory and leaves kappa = sqrt(32 pi xi h^2/lambda) free.
- **Rests on:** That the vacuum energy at the scalar's value is nearly zero by itself.
- **Sources:** Structure of scale-free gravity with a scalar: from memory.

### 671. Free energy on the three-sphere only decreases (QGRAV-064): DEAD

The claim: the drop of the sphere free energy F along a boundary flow equals the bulk gradient energy, so push and vacuum share one budget. Finished for the named flow, free to critical vector model: the drop is zeta(3)/(8 pi^2) = 0.0152, of order one, while F itself is about 0.064 N. In the bulk both ends have the same curvature at leading order; they differ only in the boundary condition of one scalar field. There is no gradient in the bulk, so the wanted 'gradient energy per drop' is zero at that order and the drop is a one-loop effect. The integral identity needs a flow driven by a changing classical field, which is another case. For expanding space the flow runs in cosmic time, while the push flux lies within the slice, as the row fears; and a rolling field is not empty space with a constant vacuum energy. Finally F must be near 1e122 to give today's curvature, so the drop would be invisible.

- **Breaks at:** Step 3 for the named flow: the bulk stays the same classical space at both ends, only a boundary condition changes, so the drop of F is not an integral of a bulk gradient energy. *(the theorem or formula is false or does not apply)*
- **Large number:** comes in: 8 pi^2 = 79 in the drop zeta(3)/(8 pi^2), a one-loop number; there is no kappa for it to reach
- **Nearest repair:** With a classically driven flow the identity holds, but it is true for any strength of the flow and its gradient is in time.
- **Rests on:** That a gradient along the flow is the static push in space.
- **Sources:** Drop of F for the vector model and its dual description: from memory.

### 672. Our space as the wall of a growing bubble (QGRAV-065): DEAD

Our space is the wall between two five-dimensional vacua. Its vacuum energy is the shortfall of the wall's tension: rho_DE c^2 = s_crit - s. That is right. Strings that end on the wall are masses and bend it. The route now says that the bending is resisted by the shortfall. It is not. The energy of a slope h' is s (sqrt(1 + h'^2) - 1) with the full tension s, which is larger than the shortfall by the ratio of the five-dimensional to the four-dimensional curvature squared. The bending together with the field in the bulk is what makes ordinary four-dimensional gravity in this model, so it is already counted and is not an extra push. It becomes nonlinear when the slope reaches one, at pulls near c^2 times the five-dimensional curvature, far above any galaxy's. If the shortfall were the stiffness, W = rho_DE c^2 (sqrt(1 + E^2) - 1), so that rho_DE c^2 = a0^2/(4 pi G), kappa = sqrt(4 pi) = 3.545.

- **Breaks at:** The displacement of the wall is resisted by its full tension, not by the small shortfall; it is part of ordinary gravity in the model and bends nonlinearly only at the five-dimensional curvature. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(4*pi)` = 3.54 canonical / 2.93 alt
- **Large number:** chosen: ratio of the full wall tension to the shortfall, about the square of five- over four-dimensional curvature; a dial of the model which sets the true saturation pull
- **Nearest repair:** None: a wall whose whole tension equals the vacuum energy has no light gravity bound to it.
- **Rests on:** That the shortfall and not the tension is the stiffness of the wall.
- **Sources:** Tension shortfall as vacuum energy, strings as masses: looked up in outline, arXiv 2001.07433 and 2511.21362 (summaries); the slope energy from memory.

### 674. End-of-space wall picks the superpotential (QGRAV-068): DEAD

With w = -ln(1-D) - D the energy in units of a0^2/(4 pi G), the first-order equation is A Z'^2 = w + v + B Z^2, v being the vacuum energy. The route hopes that running smoothly from D = 0 to the wall at D = 1 picks v. We integrated it for B/A = 0, 1 and 3, and v = 0, 0.01, 0.5, 1, 3 and 30. Every run reaches D = 1 with finite Z, from 0.55 to 5.52 with B = 0. The reason: near D = 1 the slope grows only as sqrt(ln(1/(1-D))), which has a finite integral, and v is lost beside the logarithm. At D = 0 everything is smooth as long as v + B Z(0)^2 is not negative. If one also asks for rest at the start, Z' = 0, then v = -B Z(0)^2, with Z(0) free; Z(0) = 0 gives v = 0, no vacuum energy at all. So kappa = sqrt(4 pi/v) with any positive v.

- **Breaks at:** Regularity from D = 0 to D = 1 does not pick the vacuum energy: solutions with finite Z exist for every v of zero or more, all with the same behaviour at the wall. *(true for every a0)*
- **kappa, granted:** `sqrt(4*pi/x)`; x is x = v, the vacuum energy in units of a0^2/(4 pi G); every positive value works
- **Nearest repair:** Adding the demand of rest and zero superpotential at D = 0 does select a value, but it is v = 0, no dark energy.
- **Rests on:** That only one vacuum energy allows a smooth run to the wall.
- **Sources:** First-order form of the energy: as given in the row.

### over the count. Charge that must carry its string to infinity (QGRAV-077): DEAD (worked in full before; a row with a known outcome)

The claim: in massive ten-dimensional supergravity a flux number n0 is vacuum energy and ties n0 strings to each point charge; its constant pull squared over G times the energy is pure. Finished with c = 1: string tension 1/(2 pi l^2), charge mass 1/(g l), so the pull is a = n0 g/(2 pi l). The flux is F = n0/(2 pi l), with energy F^2 V6/(2 (2 pi)^7 l^8), and 16 pi G = (2 pi)^7 g^2 l^8/V6. Hence rho_DE = a^2/(32 pi G). All of n0, g, l, V6 and hbar do drop out: s = 1/8, kappa = sqrt(32 pi). The arithmetic holds; the physics does not. A string pulls the charge towards its other end; it cannot hold calm charge apart. A constant pull is also not the law, whose extra pull a0 g/(a0 + g) fades in weak fields. And the flux energy alone pushes the string coupling and the hidden volume away. Holding them needs other energies, so rho_DE is a sum.

- **Breaks at:** The string attracts, while calm charge must be held apart; the constant pull also does not have the form of the law. In addition the flux energy alone cannot be the vacuum energy, because the coupling and the hidden volume then run away. *(wrong sign, or bends the law the wrong way)*
- **kappa, granted:** `sqrt(32*pi)` = 10 canonical / 8.29 alt
- **Other readings:** a0 as the closing pull between two charges at the ends of the string, twice the pull on each: `sqrt(128*pi)` = 20.1 canonical / 16.6 alt
- **Large number:** comes in: (2 pi)^7 = 387,000 from the ten-dimensional Newton constant cancels; 32 pi = 100 is left and reaches kappa, being 16 pi of the gravity action times 2
- **Nearest repair:** None found: stabilising the hidden space adds energies that are not set by n0 alone, and the pure ratio is lost.
- **Rests on:** That the flux energy with everything else held fixed by hand is the whole vacuum energy.
- **Sources:** Tensions, flux quantum and Newton constant of the ten-dimensional theory: from memory.

*Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled.*
