# Theories of gravity: the short workings

44 routes. What each one claims in full: [list](../../list/12_GRAV.md). What the words mean, how far this can be trusted, and what came out of all 569: [front page](../README.md). kappa "granted" is the number that would follow if the broken step were let through; it predicts nothing.

### 569. Positivity bounds when a medium picks the rest frame (GRAV-001): DEAD

The route bounds the curvature of W by absorption at high energy, with the vacuum stress entering as the contact term. Finished: the response function of the stress is analytic in the upper half of the frequency plane, so a low-energy coefficient equals a positive integral over absorption. For the integral to close, the function must be divided by enough powers of frequency; the stress response grows as the fourth power, so more than four powers are needed. The contact term made by a uniform vacuum stress is a constant, with no power of frequency or wave number, and that division removes it. Hence rho_DE drops out. What stays is an inequality among the wave coefficients of the medium, not an equality, and it holds for every a0. Granted that P^2 W'' = rho_DE c^2 were the saturated bound: P^2 W'' = (a0^2/(4 pi G)) E^2, and at the strength x where the push lets go kappa = sqrt(4 pi)/x.

- **Breaks at:** The vacuum stress enters the two-point function only as a constant contact term, and the subtractions needed for convergence remove constants, so rho_DE does not appear in the bound. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(4*pi)/x`: 47.1 to 3.54 canonical / 38.9 to 2.93 alt for x from 0.0753 to 1; x is x is the strength E at which the bound is saturated; 0.075 if it is the load 0.07 where the push lets go, up to about 1
- **Nearest repair:** The bound that holds restricts signs and sizes of wave coefficients of the medium; it does not see rho_DE and gives no number.
- **Rests on:** That the contact term survives the subtraction.
- **Sources:** Bounds from current and stress two-point functions without boosts: looked up (abstract of arXiv 2207.14224); the subtraction argument: worked out here

### 570. Screened regions of all bodies tile space (GRAV-004): DEAD

The route says every body has a region where the fifth pull is screened, and that once these regions fill space the energy left over is uniform and constant: rho_DE. In a cubic theory the screened radius obeys r^3 proportional to M, so screening starts at a fixed density, and the pull there, G M/r^2, grows as M^(1/3). That gives no single a0. With the law of the setting the region ends where g = a0, at r = sqrt(2 G M/a0). There the mean of W inside can be worked out, with E = g/a0: it is 0.3815 a0^2/(4 pi G), the same for every mass, which would give kappa = 5.74. But the matter density at which such spheres touch goes as M^(-1/2), so different bodies fill space at different times. And after touching, the number of bodies per volume falls as space grows while the spheres keep their size. Gaps open, and the mean energy falls as one over volume.

- **Breaks at:** The energy does not stay constant after filling: the regions have fixed size and are fixed in number, so their mean energy density falls as one over the volume of space. *(does not last while space grows)*
- **kappa, granted:** `sqrt(4*pi/0.38153456049)` = 5.74 canonical / 4.74 alt
- **Other readings:** energy density at the edge of the regions, where g = a0, instead of the mean inside: `sqrt(4*pi/(log(2)-1/2))` = 8.07 canonical / 6.67 alt
- **Nearest repair:** None: keeping the regions touching for ever would need new bodies made at the pace of expansion.
- **Rests on:** That the state at the moment of filling is kept for ever.
- **Sources:** Vainshtein radius of a cubic theory, r^3 proportional to M: from memory

### 571. Preferred-frame effects vanish exactly (GRAV-005): DEAD

The clock field has three pure numbers alpha, beta, lambda. Both preferred-frame parameters are proportional to alpha - 2 beta, so set alpha = 2 beta. Cosmic and local G agree when (2 + beta + 3 lambda)/(2 - alpha) = 1, which then gives lambda = -beta. One number beta is still left, so the last constant is not fixed. Moreover the clock's wave speed is proportional to beta + lambda, which is now zero, and in the second parameter this same sum stands in the denominator, so the theory sits on a singular point. The measured speed of gravity waves asks for beta = 0, and then all three vanish. All conditions are between pure numbers: they contain neither a0 nor rho_DE and hold for every a0. Granting the row, the energy of clock acceleration at a = a0 is alpha a0^2/(16 pi G); set equal to rho_DE c^2 this is s = alpha/4 and kappa = sqrt(16 pi/x), x = alpha, which runs to infinity as alpha goes to zero.

- **Breaks at:** The three conditions do not fix the last constant, and being relations between pure numbers they say nothing on a0 or rho_DE; they hold for every a0. *(true for every a0)*
- **kappa, granted:** `sqrt(16*pi/x)`: 224 to 5.01 canonical / 185 to 4.14 alt for x from 0.001 to 2; x is x = alpha, the clock coupling, left free by the conditions; between almost 0 and 2
- **Nearest repair:** None: adding the gravity-wave speed fixes the constant, at zero, which leaves no clock stress to compare.
- **Rests on:** That conditions on dimensionless couplings can set a dimensional scale.
- **Sources:** Preferred-frame parameters and G ratio of khronometric gravity: looked up (search summaries of arXiv 1007.3503, 1501.07274, 1605.04168). Zero wave speed at beta + lambda = 0: looked up in the same place.

### 573. Torsion's double duality makes constant pulls (GRAV-009): DEAD

The torsion solutions with curvature tied to its double dual were said to give a constant extra pull and a vacuum curvature from one coupling ratio. In outline: the double-duality condition turns the field equations into Einstein's equations with an induced constant. The round solution therefore has the metric 1 - 2GM/(c^2 r) - L r^2/3, plus torsion. The so-called confining potential is the r^2 term. Its pull grows in proportion to distance, L c^2 r/3 = H_L^2 r; it is not constant. Bodies without spin follow the metric and see just Newton plus this term, which is the ordinary effect of a vacuum constant. So there is no a0-like pull, and no square-root law; even a truly constant added pull would give g = g_N + a0, which is not the law either. The induced constant is set by a free coupling ratio, and Lambda can be added. Granted that the linear pull is read at the horizon, a0 = c H_L and kappa = sqrt(8 pi/3).

- **Breaks at:** The extra pull of these solutions comes from a potential that goes as r^2, so it grows with distance like that of a vacuum constant; it is not a constant pull. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(8*pi/3)` = 2.89 canonical / 2.39 alt
- **Other readings:** the linear pull read at radius x times c/H_L: `sqrt(8*pi/3)*x`
- **Nearest repair:** The solution that holds is Schwarzschild-de Sitter with torsion, and it adds nothing for spinless bodies beyond a vacuum constant.
- **Rests on:** That the confining potential is linear in r.
- **Sources:** The metric of the solution is Schwarzschild-de Sitter, with a confining potential of order r^2: looked up (reviews and abstracts, arXiv 1708.00374, 2506.02301); the reduction by double duality: from memory
- **Second worker:** DEAD. The constant extra pull is not one scale for all bodies: it is proportional to the mass of the source, so it gives neither a universal a0 nor the measured square-root law. kappa `x*sqrt(8*pi/3)`: 0.289 to 5.79 canonical / 0.239 to 4.78 alt for x from 0.1 to 2.

### 574. Matter on a composite of two metrics (GRAV-011): DEAD

The route puts cold charge on a mix of two metrics, g_eff = (alpha + beta X)^2 g with X = sqrt(g^-1 f), and hopes the relative acceleration of the two metrics is the push. Vacuum energy on g_eff gives sqrt(-g) times the sum over n = 0..4 of alpha^(4-n) beta^n e_n(X). The terms n = 0 and n = 4 are plain cosmological constants, one for each metric, so 'never a lone constant' is wrong. At the symmetric point the static weak field of a mass M is the sum of a Newton part and a Yukawa part with range 1/m. Both are proportional to M, while the galaxy law needs sqrt(M). The only crossover comes from the nonlinear terms, inside r_V = (G M/(c^2 m^2))^(1/3). The pull there is G M/r_V^2 = (G M)^(1/3) (c m)^(4/3), which grows with the mass, so there is no universal a0. If a crossover a0 = x c^2 sqrt(Lambda) is granted, with Lambda c^2 = 8 pi G rho_DE, then kappa = x sqrt(8 pi), where x holds the graviton mass, the mixing weights and the body's mass.

- **Breaks at:** The static field has no universal crossover pull: the only one, at the Vainshtein radius, scales as M^(1/3). Also, the allowed terms contain e_0 and e_4, which are lone constants. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `x*sqrt(8*pi)`: 5.01e-05 to 5.01 canonical / 4.14e-05 to 4.14 alt for x from 1e-05 to 1; x is a0 in units of c^2 sqrt(Lambda); depends on graviton mass, mixing weights and the mass of the body; natural size for galaxies far below 1
- **Nearest repair:** None found: any ghost-free potential gives a crossover set by a radius that depends on the mass, not a pull.
- **Rests on:** That the relative acceleration of two metrics has one crossover pull, the same for all bodies.
- **Sources:** Composite metric and its loop terms: looked up (abstracts of arXiv 1408.1678, 1505.02616, 1505.02966). Vainshtein radius of bigravity: from memory.

### 575. Deformed algebra of time and space shifts (GRAV-013): DEAD

In this approach the bracket of two time shifts is multiplied by a function beta of the fields. For the usual correction, where a rate K is replaced by sin(dK)/d, closure gives beta = cos(2 d K); it turns negative beyond d K = pi/4. So closure ties beta to the shape of the correction, but it leaves the length d open. The route needs empty space at rest to lie on the curve beta = 0. But beta is also the square of the speed of gravity waves in units of c. At beta = 0 gravity waves would stand still in empty space. Gravity waves do cross nearly empty space at the speed of light, to one part in 10^15. Granting it, with one d for expansion rate and acceleration, d H_L/c = pi/4 and d a0/c^2 = pi/4 give a0 = c H_L and kappa = sqrt(8 pi/3); that two separate thresholds have the same d is itself a choice.

- **Breaks at:** Empty space at rest cannot lie on the sign-change curve: there gravity waves would have zero speed, while they are seen to travel at the speed of light through nearly empty space. *(empty space does not do what the row needs)*
- **kappa, granted:** `sqrt(8*pi/3)` = 2.89 canonical / 2.39 alt
- **Other readings:** separate lengths for expansion and acceleration, x their ratio: `x*sqrt(8*pi/3)`
- **Nearest repair:** Putting rest well inside the ordinary side is allowed, but then the curve no longer ties a0 to rho_DE.
- **Rests on:** That empty space sits exactly where time turns into space.
- **Sources:** beta = cos(2 d K) from closure, speed of waves squared proportional to beta, measured speed of gravity waves: from memory.

### 576. Change of type marks where the push lets go (GRAV-014): DEAD

The route looks for the field at which the equations of cold charge falling in its own push change from wave-like to static-like. The flow equations are d rho/dt + div(rho v) = 0 and dv/dt + v grad v = g + push, where the push comes from div P = density above the mean. The push depends on a sum over the density, not on its local gradient, so it enters the characteristic determinant only at lower order. The determinant is a power of (w - k.v): the only signal speed is the flow itself, at every field strength. The static equation for the push has stiffness proportional to (1 + E)^2 along the field and (1 + E) across it, both positive, so it stays static-like for all E. The determinant never changes sign and there is no sonic line, neither at 0.074 a0 nor elsewhere; the row's own kill applies. Granting a flow H_L r with pull 0.074 a0 = H_L^2 r gives a0 = x c H_L/0.074, with the size x = r H_L/c left in.

- **Breaks at:** The type change does not exist: the push enters cold flow without gradients of density, so the characteristics are the flow lines for every field, and the static equation is elliptic for every load below 1. *(the theorem or formula is false or does not apply; only in the calm-charge picture)*
- **kappa, granted:** `x/0.074*sqrt(8*pi/3)`: 0.000391 to 0.0391 canonical / 0.000323 to 0.0323 alt for x from 1e-05 to 0.001; x is x = r H_L/c, size of the region in Hubble lengths; about 0.00001 to 0.001
- **Nearest repair:** None in the picture: a push with inertia would have a signal speed, but its value would be a new free number, and 0.074 is put in by hand.
- **Rests on:** That cold flow with the push has a signal speed.

### 577. Second volume measure built from cold flow (GRAV-016): DEAD

Take a second volume measure Phi built from the labels of the cold charge, and the action integral of Phi L1 + sqrt(-g) R c^4/(16 pi G). A constant added to L1 multiplies a total derivative and drops out: correct. But varying the labels then gives grad L1 = 0, that is L1 = M, one constant throughout space. With W in L1, as the row says, this reads W(|P|) = -M everywhere. The size of the flux is frozen to a single value, whereas the galaxy law needs it to vary with place. And as empty space has P = 0 and W = 0, the constant must be M = 0 there, hence P = 0 everywhere: no push. Moving W to the ordinary measure frees the push, but then a constant beside W counts again and M no longer touches a0. If M is let stand for the vacuum, rho_DE c^2 = x a0^2/(4 pi G), kappa = sqrt(4 pi/x) with x an integration constant, free by its nature.

- **Breaks at:** The stiffness does not come out of the integration constant: the label equation forces W to one value throughout space, zero if there is an empty place, which destroys the galaxy law. *(gives another law of galaxies)*
- **kappa, granted:** `sqrt(4*pi/x)`: 11.2 to 1.12 canonical / 9.26 to 0.926 alt for x from 0.1 to 10; x is the integration constant M in units of a0^2/(4 pi G); any value, naturally about 0.1 to 10
- **Nearest repair:** W on the ordinary measure keeps the law, but then a0 is a parameter independent of M and an added constant counts again.
- **Rests on:** That W can sit on the second measure and still vary from place to place.
- **Sources:** Two-measure theory (Guendelman), L1 = M: from memory.
- **Second worker:** DEAD. With W on the label-built measure the label equation forces W to be the same constant everywhere, so the push cannot vary around a galaxy and the measured law does not follow. kappa `sqrt(4*pi/(-log(1-x)-x))`: 48.4 to 2.48 canonical / 40 to 2.05 alt for x from 0.1 to 0.95.

### 578. Reciprocal metric swaps stiff and thin (GRAV-019): DEAD

Buchdahl's map turns a static solution with lapse N into one with lapse 1/N. Rederived: the new pressure is p/N^4 and the new energy -(rho + 6 p)/N^4 (rho + 3p changes sign). For a system to be its own mirror at one radius, where N is set to 1, rho + 3p must vanish there in total. The push gives 2 (E P - W), the vacuum -2 rho_DE c^2. So rho_DE c^2 = E P - W = (a0^2/(4 pi G)) (E - ln(1 + E)), and at g = a0, E = 1, kappa = sqrt(4 pi/(1 - ln 2)) = 6.40. But the calm charge itself has rest energy, and this must be in the sum. At that radius, r = sqrt(2 G M/a0), it is larger than the push energy by a factor of order c^2/(a0 r), about a million for a galaxy, and it depends on M. Then the mirror condition gives a different a0 for each body.

- **Breaks at:** The rest energy of the calm charge was left out of rho + 3p; it exceeds the stress of the push about a millionfold and depends on the mass of the body, so the mirror condition fixes no common ratio. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `sqrt(4*pi/(1-log(2)))` = 6.4 canonical / 5.29 alt
- **Other readings:** mirror demanded where g = x a0 instead of a0: `sqrt(4*pi/(x-log(1+x)))`
- **Nearest repair:** Leaving the rest energy out gives 1 - ln 2 at g = a0, but no solution of the theory lacks it, and the radius is chosen.
- **Rests on:** That stress of the push and vacuum alone make up the halo.
- **Sources:** Reciprocal map: from memory, rederived from the static equations

### 579. Static equations as an integrable coset model (GRAV-020): DEAD

Static gravity with a Maxwell field is a harmonic map with a large symmetry. Written in three dimensions, Lambda adds a potential term, about 2 Lambda exp(-2U), which breaks the Harrison-type generators. The third-order part of W adds |grad phi|^3/a0. The route wants the two breakings to cancel. Under a Harrison generator, delta phi = epsilon + ..., delta U is about epsilon phi. The change of the Lambda term is epsilon phi Lambda exp(-2U), with no derivative; the change of the cubic term is epsilon phi |grad phi|^3/a0, with three. For arbitrary fields a term without gradients and a term with three cannot cancel, unless both coefficients vanish: Lambda = 0 and 1/a0 = 0. Generators with constant shifts only are respected by the push for every a0. So no ratio is selected. If the two are set equal at one uniform load x, rho_DE c^2 = (a0^2/(4 pi G)) x^3/3 and kappa = sqrt(12 pi/x^3), but a symmetry must hold for all fields, not at one value.

- **Breaks at:** 'The two breakings cancel for one ratio' is false: the variations contain zero and three gradients respectively and cancel only if both vanish. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(12*pi/x**3)`: 194 to 6.14 canonical / 160 to 5.07 alt for x from 0.1 to 1; x is the single load at which the two terms are equated by hand; between 0 and 1
- **Nearest repair:** None: a deformed generator that mixes orders in gradients would not be a point symmetry of the target space, and no such one is known with Lambda.
- **Rests on:** That terms with different numbers of gradients can compensate each other.
- **Sources:** Harrison transformations and the breaking by Lambda: from memory.
- **Second worker:** DEAD. The two breakings are said to cancel for one ratio. The change of the Lambda term has no gradients and the change of the cubic term has three, so they cannot cancel for all fields at any ratio. kappa `sqrt(12*pi/x**3)`: 194 to 6.14 canonical / 160 to 5.07 alt for x from 0.1 to 1.

### 580. Rigid balance of cold charge everywhere (GRAV-021): DEAD

Charged dust at rest everywhere needs charge density equal to mass density; the route adds the push energy and the vacuum and wants a size-free identity. In the slow limit the balance is a0 E = g on calm charge. Combining div P with Newton's equation gives back form B, with everything other than calm charge as source: g^2/(a0 + g) = g_N. The vacuum's active mass density is -2 rho_DE, so over a ball of radius r it gives g_N = (8 pi G/3) rho_DE r = H_L^2 r, pointing outward, the opposite way to matter. Both sides go to zero as the closed surface shrinks: g -> sqrt(a0 H_L^2 r) -> 0. At finite size there is one equation for g(r) which has a solution for every a0 and every rho_DE. Asking g = a0 at the surface gives a0/2 = H_L^2 r, that is a0 = 2 x c H_L with x = r H_L/c, so kappa = 2 x sqrt(8 pi/3). The size never leaves, as the row feared.

- **Breaks at:** 'The identity gives rho_DE from a0 with no size left' is false: vacuum active mass grows with volume, the push flux with area, so a0/(G rho_DE) is a length, the radius of the surface. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `2*x*sqrt(8*pi/3)`: 5.79e-05 to 5.79 canonical / 4.78e-05 to 4.78 alt for x from 1e-05 to 1; x is radius of the level surface in units of c/H_L; between a galaxy and the horizon
- **Other readings:** the level surface taken as the horizon itself, x = 1: `2*sqrt(8*pi/3)` = 5.79 canonical / 4.78 alt
- **Nearest repair:** Put the surface at the horizon: this is a choice, and the static slow-motion balance used here is not valid there.
- **Rests on:** That a volume term and a surface term can balance at every size.
- **Sources:** Theorem on static charged dust (Bonnor; De, Raychaudhuri): from memory.

### 581. Smallest cure for a frozen scalar wave (GRAV-022): DEAD

Some exact solutions in scalar gravity have a wave with zero stiffness, cured by a small extra term. The row takes the calm push on empty space to be such a hidden state. In this picture empty space holds no calm charge: P = 0 and W = 0. There is no hidden background, just nothing. Nor is there a wave needing a cure, because the energy of the push has no inertia and the flux follows the charge at once. Even in a theory that had the wave, the two bounds do not meet in a point. The lower bound, that strong coupling lie above the frequencies used, falls as a power of the ratio of the scalar's scale to the Planck scale, while the upper one, that ghosts be heavy, is of order one. The window spans many powers of ten and involves hbar, which kappa does not. Saturating both would be a further choice. By dimensions a0 = x c H_L, kappa = x sqrt(8 pi/3), with x the size of the cure.

- **Breaks at:** The push is no stealth state of empty space, which has no calm charge and hence neither flux nor a wave to be cured; and the lower and upper bounds do not coincide. *(empty space does not do what the row needs; only in the calm-charge picture)*
- **kappa, granted:** `x*sqrt(8*pi/3)`: 2.89e-06 to 2.89 canonical / 2.39e-06 to 2.39 alt for x from 1e-06 to 1; x is x, the cure size written as a0/(c H_L); anywhere in a window that spans many powers of ten
- **Nearest repair:** A scalar theory with a real stealth state would have a wide window, not a value.
- **Rests on:** That the calm push already fills empty space without stress.
- **Sources:** Scordatura mechanism (Motohashi, Mukohyama): from memory.

### 582. Gravitational waves must not shake the vacuum apart (GRAV-023): FREE

Waves of gravity that travel at light speed, do not decay into the clock and do not make it unstable leave few theories: in essence a free function P(phi, X) of the clock's rate X, with a coupling to matter. Finished: the background equation for a steady vacuum uses the value of P at the present rate, rho_DE c^2 = 2 X P' - P, and with P' = 0 there it is just -P. The static third-order term uses the third-order bend of the same function. But the value and the bends of a free function at a point are independent, and an added constant changes only the first. The no-decay relations concern mixing of the clock with gravity and never touch P itself. The flux energy W moreover depends on |P| of the flux within a slice, on which these relations are silent. So at least two constants remain, and rho_DE c^2 = x a0^2/(4 pi G) holds with any x.

- **kappa:** `sqrt(4*pi/x)`: 11.2 to 1.12 canonical / 9.26 to 0.926 alt for x from 0.1 to 10; x is x is rho_DE c^2 in units a0^2/(4 pi G), the ratio of two independent coefficients; of order 1 if nothing is tuned
- **Nearest repair:** The conditions on waves hold but leave a free function, whose value at a point (rho_DE) and whose bends (a0) are independent; a further rule for the shape of P would be needed.
- **Rests on:** That one surviving function means one surviving constant.
- **Sources:** Theories that survive the no-decay and stability conditions are of k-essence type: looked up (search summary of arXiv 1910.14035)

### 583. Mass loss must be positive with vacuum energy (GRAV-024): DEAD

The route demands a late-time mass which never rises once vacuum energy is present, and wants the mending boundary term to fix the push. The mend must make the flux a quadratic form that is never negative: news^2 + terms Lambda x shear^2 + possible push terms. But the quadratic part of the push energy is W = (a0^2/(4 pi G)) D^2/2 = 2 pi G P^2, in which a0 has cancelled. The scale a0 enters first at third order, W_3 = (4 pi G)^2 |P|^3/(3 a0), which a quadratic form does not contain. So whatever coefficient positivity asks for, it is a number times G or Lambda and never a0. Further, the push of the theory has no wave of its own and so carries nothing to late infinity, while the shear terms needed with Lambda are purely gravitational. The vacuum therefore puts no condition on a0. If one simply writes a0 = x c H_L by dimensions, kappa = x sqrt(8 pi/3), and x is unexplained.

- **Breaks at:** Positivity of the quadratic flux cannot fix a0: the quadratic part of W is 2 pi G P^2, free of a0. The mend with Lambda involves gravitational shear only. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `x*sqrt(8*pi/3)`: 0.289 to 28.9 canonical / 0.239 to 23.9 alt for x from 0.1 to 10; x is a0 in units of c H_L, left without any condition; natural range about 0.1 to 10
- **Nearest repair:** Going to third order would bring a0 in, but a cubic term cannot spoil or save positivity for small waves, so there is still no equation.
- **Rests on:** That the coefficient of a quadratic boundary term knows the scale a0.
- **Sources:** Mass and shear terms at infinity with Lambda (Compere, Fiorucci, Ruzziconi, arXiv 2004.10769): looked up in abstract only; the shear form from memory.
- **Second worker:** DEAD. The push contributes nothing to the balance at late infinity, because its energy falls as 1/r^4; the mend is purely gravitational and holds for every a0.

### 584. Weak limit of fast ripples (GRAV-025): DEAD

Short ripples can leave an average stress even as their height goes to zero. For ripples of the push with fixed flux through a surface, the pressure along the flux is -W and across it P W' - W, so averaged over directions p = -W + (2/3) P W'. With u = a0^2/(4 pi G), P W' = u E^2/(1 + E) and W = u (ln(1 + E) - E/(1 + E)). For weak ripples p = W/3, traceless like light. For stronger ones p/W only grows: 0.36 at E = 0.07, 0.73 at E = 1, 3.1 at E = 10. It is never negative, because P W' is at least 2 W. Split the stress into a cold part without pressure and a vacuum part with p = -rho c^2: the vacuum part has rho_vac c^2 = -p, below zero. That is the wrong sign, for every spectrum. Ripples also need calm charge, which thins out. Ignoring the sign, s = (2/3) E^2/(1 + E) - ln(1 + E) + E/(1 + E), which hangs on the ripple strength E = x and so on the spectrum.

- **Breaks at:** The vacuum-like part has the wrong sign: the average pressure of push ripples is at least W/3 and positive, so the part with p = -rho c^2 has negative energy. *(wrong sign, or bends the law the wrong way)*
- **kappa, granted:** `sqrt(4*pi/((2/3)*x**2/(1+x)-log(1+x)+x/(1+x)))`: 124 to 1.66 canonical / 103 to 1.37 alt for x from 0.07 to 10; x is ripple strength E in units of a0; about 0.07 to 10
- **Other readings:** ripple strength E = 1, sign ignored: `sqrt(4*pi/(5/6-log(2)))` = 9.47 canonical / 7.82 alt
- **Nearest repair:** None: a negative mean pressure needs P W' < (3/2) W, while this W has P W' >= 2 W at every load.
- **Rests on:** That a trace of ripple stress can stand for dark energy.
- **Sources:** Weak limits of ripples, traceless for pure gravity (Burnett; Green, Wald): from memory.

### 586. No time advance past a calm body (GRAV-027): DEAD

The route balances the ordinary delay of a signal past a mass, 4 G M/c^3 times a logarithm, against the gain or loss from the push. With the law, the extra potential round a calm galaxy is sqrt(G M a0) ln r. Its bending angle is constant, 2 pi sqrt(G M a0)/c^2, so its share of the delay at distance b has size 2 pi sqrt(G M a0) b/c^3. Set equal at the largest distance b = c/H_L, with the logarithm of order 1: a0 = (4/pi^2) (G M H_L/c^3) c H_L. The mass stays, because one delay goes as M and the other as sqrt(M). So a0 would differ from galaxy to galaxy. There is a deeper trouble: in the setting the flux of the push has no inertia and is no wave, so there is no push signal whose travel time could be compared. And the rule for signals says only that the total delay must not be negative; nothing asks for it to be zero.

- **Breaks at:** The two delays scale as M and sqrt(M), so the condition of zero net advance gives an a0 that depends on the mass of the body. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `(4*x/pi**2)*sqrt(8*pi/3)`: 1.17e-11 to 0.223 canonical / 9.69e-12 to 0.184 alt for x from 1e-11 to 0.19; x is x is G M H_L/c^3, the mass of the body over the horizon mass; about 1e-11 for a large galaxy, at most 0.19
- **Nearest repair:** None: a ratio of delays free of mass would need both to grow alike with M, which the square-root law forbids.
- **Rests on:** That the mass cancels between the two delays.
- **Sources:** Shapiro delay, causality rule on delays: from memory

### 587. Calm charge moves without a wake (GRAV-031): DEAD

The route wants calm charge to move without a wake, with the slowest wave of the push matched to the flow speed at the edge field 0.074 a0. Small ripples of calm charge of density rho_c in a field of strength E, along the field, obey w^2 = 4 pi G rho_c ((1 + E)^2 - 1). The push restores, gravity pulls, and the wavelength drops out. So the wave speed w/k goes to zero for short waves: there is no slowest speed above zero, and every moving disturbance finds a wave to excite. At E = 0 the frequency is zero. The condition 'no loss below a threshold' can never be met, for any a0. The frequency also contains only E, never a0 by itself. Matching at one length r, say flow speed H_L r with pull 0.074 a0 = H_L^2 r, gives a0 = x c H_L/0.074 with x = r H_L/c, so kappa = (x/0.074) sqrt(8 pi/3): the size of the region stays in, and the density differs from halo to halo as the row feared.

- **Breaks at:** There is no lowest phase speed to match: the push-wave frequency does not depend on wavelength, so w/k falls to zero for short waves and the cone condition is never met. *(the theorem or formula is false or does not apply; only in the calm-charge picture)*
- **kappa, granted:** `x/0.074*sqrt(8*pi/3)`: 0.000391 to 0.0391 canonical / 0.000323 to 0.0323 alt for x from 1e-05 to 0.001; x is x = r H_L/c, size of the calm region in Hubble lengths; about 0.00001 to 0.001
- **Nearest repair:** None within the picture: a pressure would give a true sound speed, but this is a new quantity that nothing fixes.
- **Rests on:** That push waves have a lowest speed, like sound.

### 590. Clock-driven parity term and its ghost scale (GRAV-036): DEAD

A clock theta multiplying the parity-odd curvature term gives one hand of gravity waves a negative energy above a wave number k_g = (gravity stiffness)/(coupling x clock rate). The route puts k_g where the push takes over, k_g = a0/c^2. But c^2/a0 is a length as large as the observable universe. All shorter waves of one hand would then be ghosts: every wave from a pair of merging stars, about twenty powers of ten above k_g. Empty space itself would decay into such ghosts, with no calm body exciting them. The safe demand is the reverse, k_g far above all known waves, and that says nothing on a0. The matching is also loose: static round bodies do not feel this term at all, so W has no reason to hold the coupling. And a clock with ordinary energy (rate squared)/2 thins out as a^-6 instead of staying constant. With the decay constant f open, a0 = x c H_L, kappa = x sqrt(8 pi/3).

- **Breaks at:** A ghost threshold at wave number a0/c^2, the size of the universe, makes one hand of every known gravity wave a ghost and empty space unstable; the condition does not avoid ghosts but guarantees them. *(something else)*
- **kappa, granted:** `x*sqrt(8*pi/3)`; x is x = a0/(c H_L), proportional to the decay constant of the clock, which may lie anywhere
- **Nearest repair:** Putting the threshold safely high removes the ghost and with it any tie to a0.
- **Rests on:** That the ghost wave number and the push share one scale.
- **Sources:** Ghost threshold for one hand in parity-odd gravity: from memory.

### 591. Long modes are changes of coordinates (GRAV-039): DEAD

Weinberg's theorem: a very long wave must include a solution made by a mere change of coordinates. Apply x -> (1 + lambda) x with a shift of time epsilon(t). A field that is zero in the background stays zero under this. In empty or even space the flux of the push is zero, so the coordinate-made mode has P = 0, all species displaced together, and Einstein's equations fix epsilon for any contents. This mode exists for every a0 and every rho_DE. The version with a uniform pull arises in the same way from an acceleration of the frame, again with P = 0. A uniform pull with a nonzero push is different: the push acts on calm charge and not on ordinary matter, so it makes a relative acceleration that no change of frame removes. Demanding that it be pure coordinates would require the push to vanish, or contradict the law. Also W'' at zero flux is 4 pi G, with a0 cancelled. No equation for a0 remains, hence no number.

- **Breaks at:** The demand does not tie rho_DE to W: the coordinate-made mode has zero push flux and exists for every a0; a uniform push is no change of frame, since ordinary matter does not feel it. *(true for every a0)*
- **Nearest repair:** None: the true theorem holds for any matter content and so cannot select a0.
- **Rests on:** That a uniform push can be undone by a falling frame.
- **Sources:** Adiabatic mode theorem (Weinberg): from memory.

### 592. Slow-motion limit of gravity with strong lapse (GRAV-040): DEAD

The leading order of gravity at large c, with clock slopes and Lambda both kept, is just the static part of general relativity. For the lapse N = exp(psi) and a pull g = c^2 grad psi it reads div g + g^2/c^2 = -Lambda c^2 in slices whose own curvature is R3 = 2 Lambda. For a uniform pull in flat slices, g^2 = -Lambda c^4: with a positive Lambda no such pull exists. Letting space curve does not help, since a steady pull then needs negative curvature, against R3 = 2 Lambda. If the pull may vary, solutions with every value of g exist, for example near a hole of any mass. So no pull is picked out. The quadratic term is the known small correction g^2/c^2 of relativity, not the law of galaxies, which needs a bend at weak pulls. Granted, with the sign ignored, g = c^2 sqrt(Lambda) = sqrt(3) c H_L, and kappa = sqrt(8 pi).

- **Breaks at:** The leading-order equations are those of static general relativity and are solved with any value of the pull; for a uniform pull they read g^2 = -Lambda c^4, which has no solution for positive Lambda. *(true for every a0)*
- **kappa, granted:** `sqrt(8*pi)` = 5.01 canonical / 4.14 alt
- **Nearest repair:** None: the equation that holds is the ordinary static one with Lambda, and it carries no scale of pull besides the wrong-signed uniform one.
- **Rests on:** That keeping the leading order creates a new law instead of ordinary static gravity.
- **Sources:** Large-c expansion with a twistless clock equals static general relativity at leading order: from memory, equations rederived
- **Second worker:** DEAD. The equation relating a uniform acceleration to Lambda has the sign a^2/c^4 = -Lambda/3; with the positive Lambda of dark energy no uniform pull exists. kappa `sqrt(8*pi/3)` = 2.89 canonical / 2.39 alt.

### 593. Solutions of the constraint vanish at a fold (GRAV-041): DEAD

On a round three-sphere the constraint for a uniform scale factor phi is R phi = B phi^5 + C phi^-3 for the energy of a flux, or + A phi^-7 for a flow, with B = 2 Lambda - (2/3) K^2 and K the mean curvature. With K = 0 two solutions merge at a fold, and there the energies are pure numbers, whatever the size of the sphere: flux energy = 1 x rho_DE c^2, flow energy = 1/2 x rho_DE c^2. Read with W = a0^2/(8 pi G), the weak form at full load, kappa = sqrt(8 pi). The fold exists only if B > 0. Our space expands, and at least as fast as H_L: K = 3H gives B = 2 Lambda - 6 H^2/c^2, zero or negative. Then the right side has one solution for every energy, and there is no fold. Besides, W has no largest value as the load nears 1, so not all calm flows can lie below a fold.

- **Breaks at:** The fold needs B = 2 Lambda - (2/3)K^2 above zero; in a space expanding at least as fast as the vacuum rate B is zero or negative, the solution is unique and there is no fold. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(8*pi)` = 5.01 canonical / 4.14 alt
- **Other readings:** fold for the flow term, energy half of the vacuum energy: `sqrt(4*pi)` = 3.54 canonical / 2.93 alt; full W at strength E = 1 set equal to the vacuum energy: `sqrt(4*pi/(log(2)-1/2))` = 8.07 canonical / 6.67 alt
- **Nearest repair:** On a slice of zero mean curvature the fold is real and gives the numbers quoted, but that is a closed universe at the moment of turning, uniformly full of push energy, not ours.
- **Rests on:** That data are given on a slice that does not expand.
- **Sources:** Constraint equation in conformal form: from memory; fold values derived here.

### 594. Two flows sliding through each other (GRAV-042): DEAD

Two fluids sliding through each other become unstable at a set relative speed. Here cold charge pushes itself with stiffness S = (1 + E)^2 and ordinary matter moves at speed v. With A = 4 pi G rho_c, B = 4 pi G rho_b, small ripples obey (w^2 - A(S - 1)) d_c = -A d_b and ((w - k v)^2 + B) d_b = -B d_c. A marginal static state, w = 0, needs d_b = (S - 1) d_c and so (k v)^2 (S - 1) = -B S. For S above 1 this has no real solution, and v appears only in the product k v, so it never drops out except at infinite wavelength. The strength a0 is seen only through E, and rho_DE only through the slow growth of space. No c occurs, whereas kappa contains c: without a speed or a size, a0 and G rho_DE cannot form a pure number. Entrainment in Carter's sense also depends on relative velocity, not on relative acceleration, so W is no entrainment energy. The chain gives no number.

- **Breaks at:** There is no marginal point at which the relative speed drops out: v enters only as k v, and w = 0 has no real solution; a0 enters only through the local load E. *(the scale drops out, or depends on a body)*
- **Nearest repair:** None: a true entrainment term would add a function that nothing fixes, and the speed or wavelength would still remain.
- **Rests on:** That marginal stability fixes a scale without speed or size.
- **Sources:** Two-stream instability and entrainment (Carter; Andersson, Comer): from memory.

### 595. Steady stretched space with a push field (GRAV-043): DEAD

The known steady state has a rolling scalar with a coupling f(phi) to a vector field. The surviving field energy is rho_field/V = (I/2) eps, with I = (c-1)/c between 0 and 1 set by the slope c of the coupling, and eps = -H'/H^2 the slowness of the roll. So the field lives off the change of the vacuum energy. For a true constant, eps = 0 and the surviving field is zero. With the clock in place of the scalar, the push's stiffness would have to fall at a rate put in by hand. In the setting's picture empty space carries no flux at all, since div P is the charge above the mean. A uniform flux would also single out a direction on the sky. Granted, a0^2/(8 pi G) = x rho_DE c^2, so kappa = sqrt(8 pi x), with x = I eps/2, which goes to 0 for a cosmological constant.

- **Breaks at:** The attractor ratio is proportional to the rate at which the vacuum energy changes; with a true constant the surviving field in empty space is zero. *(empty space does not do what the row needs)*
- **kappa, granted:** `sqrt(8*pi*x)`: 0 to 0.501 canonical / 0 to 0.414 alt for x from 0 to 0.01; x is x = surviving field energy over vacuum energy, (I/2) eps; between 0 and eps/2, and 0 for a true constant
- **Other readings:** a true cosmological constant, no roll: `0` = 0 canonical / 0 alt
- **Nearest repair:** A steady clock with an exponential coupling keeps a field alive, but its energy ratio is a function of the coupling's slope, which is chosen, and the sky would show a preferred direction.
- **Rests on:** That empty space with constant vacuum energy keeps a steady field.
- **Sources:** Attractor of anisotropic inflation, ratio (I/2) eps: from memory.

### 596. Averages of an uneven universe must close (GRAV-044): DEAD

Averaged over a region, the expansion obeys 3 H^2 = 8 pi G rho - (R + Q)/2, with d(Q a^6)/dt + a^4 d(R a^2)/dt = 0. Constant Q with R = -3 Q solves this and acts as Lambda c^2 = Q, so 3 H_L^2 = Q. Here Q = (2/3) variance of the expansion rate minus shear. The premise is sound. Now let calm regions, volume share f, with flow speed v^2 = a0 r supply it: the flow gradient is 3 v/r, so Q is about 6 f a0/r. Then a0 = H_L^2 r/(2 f), which holds the size r of the region and its share f: kappa = (x/2) sqrt(8 pi/3) with x = r H_L/(c f). The pull a0 alone has no rate; it needs a length. Calm charge at rest moreover has no flow gradient. And in the slow limit Q is a pure surface term which averages to zero over a large box, leaving only corrections of order (v/c)^2, far too small. Finally f grows with time, so Q is not constant.

- **Breaks at:** The mean square flow gradient is not set by a0: it is a0/r, so size and filling of the regions stay in. Besides, Q of slow flow is a total divergence and averages out. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `x/2*sqrt(8*pi/3)`: 0.0289 to 2.89 canonical / 0.0239 to 2.39 alt for x from 0.02 to 2; x is x = r H_L/(c f): size of calm regions in Hubble lengths over their share of space; for r near 100 kpc and f from 0.001 to 0.00001 about 0.02 to 2
- **Nearest repair:** None: making the size drop out needs r proportional to c/H_L times f, which nothing supplies.
- **Rests on:** That flow in small calm regions sets the average of the whole of space.
- **Sources:** Buchert equations, and Q as a total divergence in Newtonian cosmology (Buchert, Ehlers): from memory.

### 597. Charged dust must not cross itself (GRAV-045): DEAD

Ori's theorem says shells of weakly charged dust, charge below mass, always cross. The route asks which a0 against rho_DE prevents it. Calm charge is not weakly charged: for small loads its push exactly equals its pull, and beyond that it is stronger. A shell with excess mass m inside has load D = G m/(r^2 a0) and net outward acceleration a0 D^2/(1 - D) + H_L^2 r. Start at rest with G m = D0 a0 R^2 (r0/R)^(5/2). For small loads the acceleration at the start is proportional to r0, so all shells follow r = r0 b(t), with b'' = k/b^4 + H_L^2 b, and never cross. Nearby data do the same. This works for every a0 and every rho_DE, so there is no smallest ratio; a small program with the full law, a0 varied over six powers of ten, shows no crossing. Also the slow problem contains no c, while kappa does: a0 and G rho_DE alone give only a length, so a0 = x c H_L with x = size times H_L/c.

- **Breaks at:** There is no threshold ratio: calm charge has push at least equal to its pull, outside the theorem, and open sets of data without crossing exist for every a0 and rho_DE. *(true for every a0)*
- **kappa, granted:** `x*sqrt(8*pi/3)`: 2.89e-05 to 2.89 canonical / 2.39e-05 to 2.39 alt for x from 1e-05 to 1; x is x = size of the falling region in units of c/H_L; galaxy to horizon
- **Nearest repair:** None: for free charge, which does not push, crossing happens for every a0, so this case has no threshold either.
- **Rests on:** That avoidance of crossing begins at one value of a0^2/(G rho_DE).
- **Sources:** Ori theorem and its condition of charge below mass, also with Lambda: looked up (search summaries of gr-qc/0107087, gr-qc/0602090).

### 598. Solvability of the clock's instant equation (GRAV-049): DEAD

In clock gravity the rate of time N obeys an equation on each slice. Multiply by N and integrate: the gradient terms go away and what remains is the total energy balance, the integral of N (c^4 R/(16 pi G) + (c^2/(16 pi G))(K^2 - K_ij K^ij) - W - rho_DE c^2 - matter) = 0. The row kept only W and the vacuum. Expansion and curvature of the slice are left out, and just these take up any constant: adding Lambda raises K^2 = 9 H^2, exactly as in the ordinary expansion law 3 H^2 = 8 pi G rho. So a vacuum constant does not spoil solvability. Without the expansion the integral of W + rho_DE c^2 could not vanish anyway, both being positive. If the sizes alone are equated, rho_DE c^2 = x W(E = 1) with x the share of space filled by calm halos, then s = x (ln 2 - 1/2) and kappa = sqrt(4 pi/(x (ln 2 - 1/2))). And x changes as space grows while rho_DE does not.

- **Breaks at:** The orthogonality integral also contains the expansion K^2 and the curvature of the slice, which absorb any added constant; the claim that a constant breaks solvability is false. *(nothing forbids an added constant)*
- **kappa, granted:** `sqrt(4*pi/(x*(log(2)-1/2)))`: 2.55e+03 to 8.07 canonical / 2.11e+03 to 6.67 alt for x from 1e-05 to 1; x is share of the slice filled by calm halos at strength E = 1; from about 0.00001 today to 1
- **Nearest repair:** The full integral is the ordinary expansion law, which holds for every rho_DE and every a0.
- **Rests on:** That the slice integral contains only push energy and vacuum.
- **Sources:** Lapse equation of khronon gravity: from memory.
- **Second worker:** DEAD. A vacuum constant does not appear in the clock's equation, whose integral over a closed slice vanishes identically; nothing is constrained and nothing forbids the constant. kappa `sqrt(4*pi/x)`.

### 599. Hidden first-order form of expanding space (GRAV-050): DEAD

Expansion driven by a scalar can be written with a superpotential: H = Y(phi), phi' = -Y_phi/(4 pi G), and then 3 Y^2 - Y_phi^2/(4 pi G) = 8 pi G V, in units with c = 1. The route wants one Y to give both the expansion and the static push. Two things fail. This is a first-order equation for Y, so each V has a one-parameter family of Y. At a resting point Y_phi = 0 and Y^2 = 8 pi G V/3 = H_L^2: a constant added to V simply shifts Y there, so any rho_DE goes with any a0. The slope of Y near that point must be real, which asks only V'' <= (9/4) H_L^2, an inequality. Second, the radial flow E/(1+E) comes from W, which is zero at zero flux, so its continuation evaluated at the origin gives H = 0, no expansion at all. And going from walls to expansion turns V into -V, making Y imaginary. With a0 = x c H_L put in, kappa = x sqrt(8 pi/3).

- **Breaks at:** One superpotential does not lock the two scales: any constant can be added to V and the superpotential shifts to follow it; the one built from the push alone vanishes at the origin. *(nothing forbids an added constant)*
- **kappa, granted:** `x*sqrt(8*pi/3)`: 0.289 to 28.9 canonical / 0.239 to 23.9 alt for x from 0.1 to 10; x is a0 in units of c H_L, untouched by the construction; about 0.1 to 10
- **Nearest repair:** Saturating V'' = (9/4) H_L^2 would be an equation, but it is a choice and gives a mass for a scalar the push does not have, not a0.
- **Rests on:** That the superpotential has no room for a constant.
- **Sources:** Domain-wall and cosmology correspondence (Skenderis, Townsend): from memory.

### 600. Tidal stiffness of empty space (GRAV-051): DEAD

The route wants the push to cancel the vacuum's response to a static pull at the centre of the de Sitter patch. Finished for a static field with the linear law: (r^2 A')' = l(l+1) A/(1 - r^2), r in units c/H_L. The solution that is regular at the horizon is, for l = 1, exactly A = 1/r^2 - 1. Its expansion has no term in r, which would be the response. For l = 2 and 3 a numerical solution gives zero too, to eight digits. So the patch by itself already has no response at all; there is nothing for the push to cancel. The push makes none either, for in empty space there is no calm charge and W = 0. Every a0 meets the demand. If calm charge is added, its response starts at second order and grows with the applied pull, so any zero would sit at an a0 in proportion to that pull. Granted this, a0 = x c H_L.

- **Breaks at:** The vacuum patch has no static response of its own: the horizon-regular solution contains no growing part, so there is no term in rho_DE for the push to cancel. *(empty space does not do what the row needs)*
- **kappa, granted:** `x*sqrt(8*pi/3)`: 0.00289 to 2.89 canonical / 0.00239 to 2.39 alt for x from 0.001 to 1; x is x is the applied pull in units c H_L times a second-order coefficient; anything from far below 1 up to about 1
- **Nearest repair:** The nearby true statement is that the patch and the push in empty space both have zero response, for every a0 and every rho_DE; it gives no number.
- **Rests on:** That the static patch has a response which scales with rho_DE.
- **Sources:** Static electric equation in the de Sitter patch and its solution: worked out here

### 602. Matter's light cone touches the push's cone (GRAV-053): DEAD

Matter sees the metric g2 = C g + B dphi dphi. With X the squared gradient, the vacuum energy measured in g2 is rescaled by C^2 sqrt(1 + B X/C). Read 'the cones touch' as the field at which they coincide, B = 0, beyond which one lies outside the other. Equal vacuum energy there then asks C^2 = 1, so C = 1. (If touching meant the field where g2 degenerates, 1 + B X/C = 0, its vacuum energy would vanish and never match, unless C were infinite.) So the demand is: B vanishes and C = 1 at one field, called a0. These are two conditions on two functions nobody has given, and they can always be met. They contain no rho_DE: the vacuum energy cancels from both sides of its own equation. The stiffness of W does not help, for its unit is a0 itself. Only dimensions give a0 = x c H_L if B is built with rho_DE; then kappa = x sqrt(8 pi/3), with x the crossing point of the chosen B.

- **Breaks at:** The two light cones do not touch at one field value. A ray at right angles to the gradient of the field feels nothing of it and is light-like in both metrics, so they touch at every field strength. *(true for every a0)*
- **kappa, granted:** `x*sqrt(8*pi/3)`: 0.289 to 28.9 canonical / 0.239 to 23.9 alt for x from 0.1 to 10; x is x, the field in units of c H_L at which the chosen function B crosses zero; about 0.1 to 10
- **Other readings:** the same with the field measured in units of c^2 sqrt(Lambda): `x*sqrt(8*pi)`: 0.501 to 50.1 canonical / 0.414 to 41.4 alt for x from 0.1 to 10
- **Nearest repair:** The demand can be met by suitable B and C for every a0, so a principle that fixes both functions would be needed first.
- **Rests on:** The unknown form of the two functions B and C.
- **Sources:** Determinant of a disformal metric (Bekenstein): from memory.
- **Second worker:** DEAD. For a static field the two cones touch at every field strength, along rays at right angles to the gradient; where the second metric really degenerates its volume factor is zero, so equal vacuum energies are impossible there. kappa `sqrt(4*pi/x)`: 11.2 to 1.12 canonical / 9.26 to 0.926 alt for x from 0.1 to 10.
- **Changed after the second look:** FREE before. The first worker took 'touch' as 'coincide', which leaves two free functions; the second worker showed that touching itself picks nothing. Checked by algebra and accepted.

### 604. Action that depends on itself (GRAV-057): DEAD

In Herglotz's rule the Lagrangian may contain the action S gathered so far. Take L = L0 - k T S, linear, with T the expansion of the clock. The equations of motion get a friction term k T. If T were a given function, an added constant would still do nothing to them; since T belongs to the clock, S does enter the clock's equation, so the constant is not idle. In steady empty space S = L/(3 k H) and the two equations tie the constant, the rate H and k. But the push is not among them: in empty space W = 0, and the stiffness at zero load is 4 pi G, which does not contain a0. The scale a0 first shows in the third power of the flux, and empty space has no flux. The third quantity is k, not a0. Granted that friction at speed c is the pull, a0 = k c 3 H_L, so kappa = 3 k sqrt(8 pi/3).

- **Breaks at:** The steady state of empty space does not contain the scale of the push, because W and its flux vanish there; so its consistency cannot relate a0 to the constant. *(empty space does not do what the row needs; only in the calm-charge picture)*
- **kappa, granted:** `3*x*sqrt(8*pi/3)`: 2.89 to 8.68 canonical / 2.39 to 7.18 alt for x from 0.333 to 1; x is x is the friction coefficient k, action lost per unit of volume growth; about 1/3 to 1
- **Nearest repair:** Without the push the rule gives a relation between constant, rate and friction k; a0 has to be named by hand as a friction pull, and k stays free.
- **Rests on:** That the push stiffness appears in the equations of empty space.
- **Sources:** Herglotz rule and its equations: from memory

### 605. Cold charge's path as a Finsler length (GRAV-058): DEAD

A charge moves along paths that make a length plus the line integral of a potential extreme. The sum is a good length only while the potential A stays below the clock rate, A < c^2 sqrt(1 - r^2/L^2), L = c/H_L. Take a uniform radial field a0 and charge equal to mass. With the zero of A at the horizon, A = a0 (L - r), and the condition is a0 L/c^2 < sqrt((1 + r/L)/(1 - r/L)). Its smallest value is 1, reached at the centre and not at the horizon, giving a0 = c H_L and kappa = sqrt(8 pi/3) = 2.894. But it hangs on where the potential is called zero. Put the zero at the centre and the condition fails at the horizon for any field: a0 = 0. Adding a constant to A leaves every path unchanged and shifts the bound, so the bound is not a property of the motion. It is also only an upper limit; nothing makes nature reach it.

- **Breaks at:** Convexity is not a property of the paths: adding a constant to the potential changes no path but moves the bound anywhere from zero up, so it cannot limit the field. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(8*pi/3)` = 2.89 canonical / 2.39 alt
- **Other readings:** potential counted from the centre instead of the horizon: `0` = 0 canonical / 0 alt
- **Nearest repair:** The part that does not depend on the zero is that the drop in potential from centre to horizon stays below the rest energy, a0 L < c^2, which again gives sqrt(8 pi/3), but only as an upper limit.
- **Rests on:** That the zero of the potential has a meaning and that the bound is reached.
- **Sources:** Convexity condition of a Randers length: from memory.

### 606. Predictability inside charged holes (GRAV-059): DEAD

The route asks for the weakest bending of the push's law that brings back predictability inside every charged hole in expanding space. The test number is beta = decay rate outside / blueshift rate at the inner horizon, and predictability fails for beta above 1/2. As a hole nears its largest charge the slowest decay comes from the near-extremal modes, whose rate is itself a fixed multiple of the blueshift rate. For a massless neutral wave beta goes to 1 there. That holds for any horizon about to become double. The energy law of the static field changes the charge at which this happens, not the ratio. So no critical a0 exists: any W with an extremal hole keeps the failure. Granted that a0 is the field of the last charged hole of all, the one whose three horizons meet: r^2 = 1/(2 L), Q^2 = 1/(4 L), L = 3 H_L^2/c^2, field c^2 Q/r^2 = c^2 sqrt(L) = sqrt(3) c H_L, which would give kappa = sqrt(8 pi).

- **Breaks at:** No strength of the static nonlinearity restores predictability: near extremality decay and blueshift shrink together and their ratio does not contain a0, so there is no critical value. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(8*pi)` = 5.01 canonical / 4.14 alt
- **Nearest repair:** Other cures are discussed (rougher starting data, charged fields, back-reaction), but they do not involve W, so they fix no a0.
- **Rests on:** That there is a threshold value of the nonlinearity.
- **Sources:** beta at most 1, reaching 1 at extremal charge; nonlinear runs disputed: looked up (abstracts of arXiv 1810.00886 and 1910.01610); the size of the last hole: worked out here

### 607. Long horizons threaded by flux break up (GRAV-061): DEAD

Take a closed space S2 x dS2, sphere radius r, threaded by push flux P with fixed total. Einstein's equations give c^4/(8 pi G r^2) = rho_DE c^2 + W and, for the curvature 1/L^2 of the long part, c^4/(8 pi G L^2) = rho_DE c^2 + W - P W'. A uniform change of the sphere's size obeys a wave equation with mass squared -2/L^2, checked by a small program. The bad mode reaches zero exactly when rho_DE c^2 = P W' - W, that is s = E - ln(1 + E). So flux can remove it, just at the point where the long part becomes flat. This much is sound and exact. But the equation has a solution E for every s: whatever a0 is, some field does the job. Calling that field a0, E = 1, is the row's own wish; it would give s = 1 - ln 2 and kappa = sqrt(4 pi/(1 - ln 2)). Nor does anything require empty space to hold this state: in the picture empty space makes no flux at all, so the demand has no ground.

- **Breaks at:** 'The least flux is the field a0' is not a result: the least field solves E - ln(1 + E) = 4 pi G rho_DE c^2/a0^2 and exists for every a0. Empty space moreover holds no push flux. *(true for every a0)*
- **kappa, granted:** `sqrt(4*pi/(1-log(2)))` = 6.4 canonical / 5.29 alt
- **Other readings:** small-load (Maxwell) form s = E^2/2 used at E = 1: `sqrt(8*pi)` = 5.01 canonical / 4.14 alt; rho_DE c^2 set equal to W itself at E = 1 instead of P W' - W: `sqrt(4*pi/(log(2)-1/2))` = 8.07 canonical / 6.67 alt; threshold field left as x = E in units of a0: `sqrt(4*pi/(x-log(1+x)))`
- **Nearest repair:** What holds is the exact threshold s = E - ln(1 + E); kappa then hangs on the threshold field E, which nothing fixes.
- **Rests on:** The demand that empty space must hold the long limit at the field a0.
- **Sources:** Nariai space and its negative mode: from memory; the threshold for this W was worked out here.

### 608. Electric-magnetic rotation of weak gravity (GRAV-063): DEAD

Linear gravity on de Sitter space does keep an electric-magnetic rotation if the curvature is shifted by Lambda. The route extends this to the push and claims its law transforms properly only if W has a zero-field term equal to the shift. For a nonlinear field with Lagrangian L(F) the rotation is a symmetry when G times dual-G equals F times dual-F, where G = dL/dF. A constant added to L never appears in G, so the condition cannot see a zero-field term at all; Born-Infeld theory, for example, is just as self-dual with or without its constant. Nor does the condition pick a scale: replacing a0 by any multiple only rescales the fields. The Lambda shift concerns the background, order zero, and is already balanced by Einstein's equation, while W starts at second order with W(0) = 0. Hence no equation joins rho_DE and a0. One may split W = u(ln(1+E) + 1/(1+E) - 1), u = a0^2/(4 pi G), and call the constant 1 the vacuum. This grants s = 1 and kappa = sqrt(4 pi), but the split is a choice.

- **Breaks at:** 'The law transforms only if its zero-field term equals the Lambda shift' is false: the duality condition contains only derivatives of the Lagrangian, so any constant is allowed. *(nothing forbids an added constant)*
- **kappa, granted:** `sqrt(4*pi)` = 3.54 canonical / 2.93 alt
- **Other readings:** x is whatever zero-field term is added to W, in units of a0^2/(4 pi G): `sqrt(4*pi/x)`
- **Nearest repair:** None: a duality-symmetric extension of a static law exists for any value of a0 and any added constant.
- **Rests on:** That duality can see the zero of the energy of the push.
- **Sources:** Duality near de Sitter space (Julia, Levie, Ray) and the Gaillard-Zumino condition: from memory.
- **Second worker:** DEAD. Invariance under the rotation does not fix the zero-field term: any function of D^2 + B^2 plus any constant is invariant, for every a0.

### 609. Corners between calm and broken regions (GRAV-064): DEAD

The action of gravity needs an extra term where two boundary pieces meet at an angle, (1/(8 pi G)) times angle times area. The route uses it at the edge of calm charge, where the edge meets a time slice. But the edge of the calm region is not an edge of space-time: space goes on beyond it. The corner angles on the two sides are equal and opposite, since the metric is continuous, and the two corner terms cancel. What is left is the ordinary matching: pressures on both sides balance up to surface tension over radius. So the angle gives no equation. The tension is free and the radius belongs to the body, so the matching depends on its mass. Granted a bare balance of the push energy at the strength where it lets go, 0.074 a0, against rho_DE c^2: s = ln(1.074) - 0.074/1.074 = 0.0025, and kappa is about 71. The 0.074 was put into the law by hand.

- **Breaks at:** Corner terms belong to the outer boundary of space-time; at an inner surface the terms of the two sides cancel, so varying the action gives no condition on the angle. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(4*pi/(log(1.074)-0.074/1.074))` = 71.1 canonical / 58.7 alt
- **Large number:** chosen: 1/0.0025, about 400, from the small strength 0.074 put in by hand; it reaches the granted number
- **Nearest repair:** The correct condition at the border is the balance of pressure and surface tension, which contains the radius of the body and a free tension.
- **Rests on:** That the border of calm charge counts as a boundary with a corner.
- **Sources:** Corner term of the gravitational action: from memory

### 610. Shape dynamics: only the total volume is special (GRAV-065): FREE

In shape dynamics local size has no meaning; only the total volume and its partner, the mean expansion K, remain. Demand, as the row does, that the push be written with no scale of its own. Then a0 must be built from K and c: a0 = x c K. At late times K = 3 H_L, so a0 = 3 x c H_L and kappa = 3 x sqrt(8 pi/3) = x sqrt(24 pi). W is a function of the flux alone, without time derivatives of the metric, so it can be coupled to the volume pair with any coefficient. The constraints then still close: one global constraint generates time, the local ones generate changes of coordinates and of local size, and neither tests the number x. Nothing in the row or the setting fixes it. Two cautions. The demand is an assumption: the theory equals general relativity in a special slicing and would also accept a0 as a plain constant. And a0 would follow the mean expansion, being larger in the past, and settle only when rho_DE dominates. The volume itself would offer another length.

- **kappa:** `x*sqrt(24*pi)`: 0.868 to 8.68 canonical / 0.718 to 7.18 alt for x from 0.1 to 1; x is x = a0/(c K), the coupling of W to the mean expansion K = 3 H; natural range about 0.1 to 1
- **Other readings:** x defined with the Hubble rate H instead of the mean expansion 3 H: `x*sqrt(8*pi/3)`: 0.289 to 2.89 canonical / 0.239 to 2.39 alt for x from 0.1 to 1; x defined with sqrt(Lambda) c, where K^2 = 3 Lambda c^2: `x*sqrt(8*pi)`: 0.501 to 5.01 canonical / 0.414 to 4.14 alt for x from 0.1 to 1
- **Nearest repair:** It holds as a scaling a0 proportional to c H_L; a further principle would be needed for x.
- **Rests on:** The demand that the push has no scale of its own, which gives the scaling but not the number.
- **Sources:** Shape dynamics, constraint structure: from memory.

### 613. Boost medium with a spectrum set by operator growth (GRAV-070): DEAD

A framid breaks boosts only; its resting stress has the form -Lambda_f times the flat metric, because contributions of all frequencies cancel in the part that would break the form. The row adds a spectrum with tail exp(-pi w/(2 alpha)) from linear operator growth, joins it to the static response of the push, and wants the value of the stress. But the cancellation fixes only the form. The value Lambda_f stays open up to renormalisation: a constant times the metric is itself Lorentz invariant and may always be added. So the claim that the sum rule excludes a constant is false. The rate is doubtful too: vacuum energy drives space apart at rate H_L and makes no gravitational instability. If the sums are taken at face value, a quantum stress with frequencies cut near H_L is of order hbar H_L^4/c^5, some 120 powers of ten below rho_DE. By dimensions a0 = x c H_L, kappa = x sqrt(8 pi/3); with a0 = c alpha and alpha half the rate, x = 1/2, but this equality is not derived.

- **Breaks at:** The framid sum rule does not exclude a separate constant: it shows the stress is proportional to the metric, and its size is left to renormalisation. *(nothing forbids an added constant)*
- **kappa, granted:** `x*sqrt(8*pi/3)`: 0.289 to 28.9 canonical / 0.239 to 23.9 alt for x from 0.1 to 10; x is a0 in units of c H_L, set by how the two ends of the spectrum are joined; about 0.1 to 10
- **Other readings:** a0 = c alpha with alpha = H_L/2, by fiat: `sqrt(8*pi/3)/2` = 1.45 canonical / 1.2 alt
- **Nearest repair:** None: without the exclusion of a constant the value of the stress says nothing on a0.
- **Rests on:** That a sum rule for the form of the stress also fixes its size.
- **Sources:** Framid stress, invariant only up to renormalisation of Lambda: looked up (arXiv 2101.11620, abstract). Operator growth tail exp(-pi w/(2 alpha)): from memory.

### 614. Action that depends on itself, from gravity's own scaling (GRAV-071): DEAD

Scale all lengths and times by b. The Einstein action grows as b^2, so the term with Lambda respects the scaling only if Lambda goes as b^-2, and W only if a0 goes as b^-1. Treat both as variables, as mechanical similarity does. The reduced contact equations then contain only the scale-free ratio a0^2/(c^4 Lambda), and this ratio is a constant of the motion: the scaling moves a0 and sqrt(Lambda) together. A value handed over at the start is kept, none is preferred. The row looks for a condition in steady empty space, where the source from W must vanish. But there P = 0 and W = 0, so the source is zero for every a0. The steady point only gives the friction, 3 H_L = c sqrt(3 Lambda), which is the ordinary expansion law. That a constant acts as a force in the contact form is true, yet it fixes H_L from Lambda and does not touch a0. So a0 = x c H_L, kappa = x sqrt(8 pi/3), x arbitrary.

- **Breaks at:** 'The breaking must vanish in steady empty space' is no condition on a0: W is zero there for every a0, and the ratio of a0 to c H_L is merely conserved by the scaling. *(true for every a0)*
- **kappa, granted:** `x*sqrt(8*pi/3)`: 0.289 to 28.9 canonical / 0.239 to 23.9 alt for x from 0.1 to 10; x is the conserved ratio a0/(c H_L); any value, naturally about 0.1 to 10
- **Nearest repair:** The version that holds is a conservation law: a0^2/Lambda stays what it was; it explains tracking, not the value.
- **Rests on:** That empty space notices the scale of the push.
- **Sources:** Mechanical similarity and contact reduction (Sloan), Herglotz rule: from memory.

### 615. One Jacobi length for expansion and push (GRAV-072): DEAD

Treat space as one path in the plane (scale factor a, displacement of one density mode) at total energy zero. The Jacobi metric is the kinetic metric times F = -V, with V = a^3 (rho_DE c^2 + push - self-gravity) + rest energy of the cold charge. Since the expansion has kinetic energy, F is not zero at the calm point, so the feared divergence does not occur. The curvature there needs only first and second derivatives of V at zero displacement. For small loads the push energy is 2 pi G P^2 and the self-gravity of the same displaced charge is -2 pi G P^2: they cancel exactly, which is just the balance of the law. What remains is (a0^2/(4 pi G)) D^3/3, whose second derivative at D = 0 is zero. So a0 is absent from the curvature at the calm point. Setting the curvature to zero is then a condition on rho_DE, the density of cold charge and a, which changes as space grows; it says nothing on a0. No kappa follows.

- **Breaks at:** The marginal condition is not an equation between a0 and rho_DE: at the calm point the quadratic push cancels the self-gravity and the cubic rest has zero second derivative, so a0 drops out. *(the scale drops out, or depends on a body; only in the calm-charge picture)*
- **Nearest repair:** At a finite load a0 would enter, but the load and the scale factor would then have to be chosen.
- **Rests on:** That the curvature of the Jacobi metric at rest feels the scale a0.
- **Sources:** Jacobi metric and its curvature: from memory.
- **Second worker:** DEAD. Marginal focusing is taken as an equation between a0 and rho_DE. At the calm point the curvature is proportional to the net stiffness w, which is zero for every a0 because push and gravity cancel at first order.

### 616. Space rolling in flat space without slipping (GRAV-075): DEAD

Space-time is a surface in flat space and a de Sitter model rolls on it without slipping. For empty expanding space in five flat dimensions the bending tensor is K_ab = (H/c) g_ab. The embedding equations are E^ab K_ab = 0 with E^ab conserved, E^ab being the extra apparent matter. On this background they say E^ab g_ab = 0: the extra matter is traceless, like radiation, not like cold dust. The multiplier near empty space is therefore not the cold charge. Grip is lost where det K = 0. A mass M changes the curvature by G M/(c^2 r^3), about 2 (H/c) delta K, so delta K = H/c happens at r^3 of order G M/H^2. That is a condition on tide or density, not on pull: there g = H^2 r = (G M)^(1/3) H^(4/3), which depends on the mass. So a0 = x c H_L with x = r H_L/c, kappa = x sqrt(8 pi/3), and x near 0.0002 for a galaxy of 10^12 suns.

- **Breaks at:** The second fundamental form stops being invertible at a fixed tide, GM/r^3 about H^2, not at a fixed pull, so the bound differs from body to body. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `x*sqrt(8*pi/3)`: 2.89e-05 to 0.00579 canonical / 2.39e-05 to 0.00478 alt for x from 1e-05 to 0.002; x is x = (G M H_L/c^3)^(1/3), the grip-loss radius in Hubble lengths; from dwarf to cluster about 0.00001 to 0.002
- **Nearest repair:** None: any condition on the bending tensor is a condition on curvature, that is on GM/r^3, and more flat dimensions do not change that.
- **Rests on:** That loss of grip happens at one value of the pull.
- **Sources:** Embedding equations of Regge and Teitelboim, Gauss equation: from memory.

### 617. Superenergy kept by the dual rotation (GRAV-076): DEAD

The route builds a superenergy (a quantity quadratic in curvature, of Bel-Robinson type) for curvature shifted by Lambda plus the push, and demands that it be conserved and unchanged when electric and magnetic parts of gravity are rotated. In a space with only Lambda, the shifted curvature R_abcd - (Lambda/3)(g g - g g) is exactly the Weyl tensor C, so Lambda has already dropped out of the superenergy. A cross-term C times gradient of P must vanish by itself: the rotation turns the electric part of C into the magnetic part, and the push, which has no magnetic partner, does not turn with it. That says 'coefficient = 0' and holds for every a0 and rho_DE. Conservation does not help: the divergence of the Bel-Robinson tensor is C times gradients of the stress, zero only where there is no push stress. So one demand is empty and the other fails for every ratio. If a tie rho_DE c^2 = x a0^2/(4 pi G) is let through, kappa = sqrt(4 pi/x), with x a coefficient such as the 1/2 or 1/3 in the series of W.

- **Breaks at:** The cross-term coefficient does not relate a0 to Lambda: the shifted curvature is the Weyl tensor, which contains no Lambda, and invariance just sets the cross-term to zero for every a0. *(true for every a0)*
- **kappa, granted:** `sqrt(4*pi/x)`: 6.14 to 3.54 canonical / 5.07 to 2.93 alt for x from 0.333 to 1; x is rho_DE c^2 in units of a0^2/(4 pi G); between the series coefficients 1/3 and 1
- **Other readings:** vacuum energy matched to the cubic coefficient 1/3 of W: `sqrt(12*pi)` = 6.14 canonical / 5.07 alt; matched to the quadratic coefficient 1/2 of W: `sqrt(8*pi)` = 5.01 canonical / 4.14 alt
- **Nearest repair:** None: letting the push rotate too would need a magnetic partner field, and its law would again have a0 as a free unit.
- **Rests on:** That Lambda stays visible in the superenergy after the shift.
- **Sources:** Bel-Robinson tensor conserved only in Einstein spaces: from memory.
- **Second worker:** DEAD. The cross-terms are said to carry both a0 and Lambda, so that their vanishing fixes the ratio. On de Sitter space they vanish for every ratio, and at the next order the a0 term and the Lambda term have different forms and must vanish separately.

### 618. Lopsided metric that sets field scale and vacuum (GRAV-077): DEAD

The theory has a length r0 and a field strength q tied by r0^2 q^2 = c^4/(2 G); this was looked up and is right. For charge equal to mass the pull at field q is a0 = sqrt(G) q = c^2/(sqrt(2) r0). If the cosmological term is 1/r0^2, then c^2/r0^2 = 3 H_L^2, a0 = sqrt(3/2) c H_L and kappa = sqrt(4 pi) = 3.545. That is a clean first number. It fails on r0 itself. In the author's own account r0 is not a constant of nature: it varies between zero and infinity, is built from the electric and magnetic charges of the body through constants of integration, and is related to mass by M = c^2 r0/(2 G), so a proton, the earth and the universe each have their own. The pull a0 would then be c^4/(M G) up to a number, different for every body, whereas galaxies show one a0. And its field law is not the measured one.

- **Breaks at:** The length r0 is not one universal constant: in the theory it is set by the charges and the mass of each body (M = c^2 r0/(2G)), so a0 = c^2/(sqrt(2) r0) differs from body to body. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `sqrt(4*pi)` = 3.54 canonical / 2.93 alt
- **Other readings:** r0 read as the curvature radius c/H_L of empty space: `sqrt(4*pi/3)` = 2.05 canonical / 1.69 alt
- **Nearest repair:** Fixing r0 once for all by hand gives sqrt(4 pi) or sqrt(4 pi/3), depending on how the vacuum curvature is read from r0, and still another law of galaxies.
- **Rests on:** That one r0 serves all bodies and also the vacuum.
- **Sources:** r0^2 q^2 = c^4/(2G), r0 varying, M = c^2 r0/(2G): looked up, physics/0104087, full text.

### 621. Least curvature held by a multiplier (GRAV-081): DEAD

A field chi multiplies a curvature invariant I and has a potential V(chi); varying chi gives I = V'(chi). If V' never falls below a set value, curvature has a floor, and what empties out ends in de Sitter space. A bare constant added to V does not change V', so the floor is untouched. For I = R the theory is a gravity whose Lagrangian is a function of R, and it need not have a ghost. But look at the law round a body. The theory reacts to curvature, that is to G M/r^3, not to pull, G M/r^2. The change-over comes where G M/r^3 = H_L^2, at a radius growing as M^(1/3), and the pull there is (G M)^(1/3) H_L^(4/3) = c H_L x^(1/3), with x = G M H_L/c^3. It depends on the mass. Galaxies show the same a0 for all masses, change-over radius growing as M^(1/2). No choice of the potential between its ends cures this, since only curvature enters.

- **Breaks at:** One potential of a curvature invariant sets a scale of curvature, not of pull; the pull at the change-over grows as M^(1/3), so there is no common a0. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `sqrt(8*pi/3)*x**(1/3)`: 6.24e-05 to 1.66 canonical / 5.15e-05 to 1.38 alt for x from 1e-14 to 0.19; x is x is G M H_L/c^3 of the body; about 1e-14 for a small galaxy to 1e-11 for a large one, at most 0.19
- **Other readings:** if a pull x c H_L is put into the potential by hand: `sqrt(8*pi/3)*x`: 2.89e-14 to 0.55 canonical / 2.39e-14 to 0.454 alt for x from 1e-14 to 0.19
- **Nearest repair:** A floor on curvature immune to a constant does hold; to get a pull scale the multiplier must act on an acceleration (slope of the clock) as well, and then a second free function enters.
- **Rests on:** That a limit on curvature also makes a scale of pull.
- **Sources:** Limiting curvature with a multiplier field: from memory

### 622. Space whose basic measure is area (GRAV-082): DEAD

The route wants one tensor, a measure of areas, to give both the push and the steady stretching of empty space, with no constant written down. The published theory was looked up. Its action holds a single constant, that of gravity. In vacuum the extra degree of freedom acts like radiation (pressure one third of the energy), so empty space slows down and does not speed up. The acceleration that was found belongs to a universe filled with string dust: a(t)^2 = C + B (t - t0)^2, which gives a'' = B C/a^3. With a growing like t, the acceleration falls as t^-3 and the expansion tends to plain coasting. There is no steady rate H_L at all, so there is no rho_DE to compare a0 with. Nor is there a second scale that could be a0, since the action has only the constant of gravity. If some stretching rate were granted, a0 = x c H_L with nothing to fix x.

- **Breaks at:** The late acceleration of area metric cosmology is not steady: vacuum gives a radiation-like fluid, and the string-dust solution has an acceleration that falls as t^-3. *(does not last while space grows)*
- **kappa, granted:** `x*sqrt(8*pi/3)`; x is x = a0/(c H_L), which the action, holding only the constant of gravity, does not contain
- **Nearest repair:** None: a steady rate needs a constant of dimension 1/length^2 in the action, which is the constant the route wanted to avoid.
- **Rests on:** That area metric gravity makes empty space stretch at a steady rate.
- **Sources:** Cosmological solutions of area metric gravity: looked up, hep-th/0612133 and hep-th/0612141.

*Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled.*
