# Gauge fields and nonlinear electrodynamics: the short workings

31 routes. What each one claims in full: [list](../../list/11_GAUGE.md). What the words mean, how far this can be trusted, and what came out of all 569: [front page](../README.md). kappa "granted" is the number that would follow if the broken step were let through; it predicts nothing.

### 528. Stress-tensor flow makes push and vacuum together (GAUGE-002): FREE

The route grows the push out of the free field by a flow driven by its stress. For a static field the stress has two entries: the energy W and the sideways pressure L = E P - W. Write W = w(P sqrt(t))/t with flow time t proportional to 1/a0^2. Then t dW/dt = (L - W)/2, and this equals (a0^2/(4 pi G)) D^3/6 for small loads. An operator quadratic in the stress starts at D^4, so it cannot start this law from the free field: the operator would have to be (4/9) W^3/(L - W), which is infinite at the start. A repaired flow exists: with time 1/a0 and an operator of power 3/2, dW/d(1/a0) = W^(3/2) h(L/W), h is fixed by W for all L/W from 1 upward. But a constant energy has L/W = -1, outside that range, so how it is dressed is not fixed by W. And a constant can still be added at the end. The number is the dressed energy x itself.

- **kappa:** `sqrt(4*pi/x)`: 11.2 to 1.12 canonical / 9.26 to 0.926 alt for x from 0.1 to 10; x is x is the dressed vacuum energy in units a0^2/(4 pi G); of order 1 if anything
- **Nearest repair:** A flow with a power 3/2 operator does generate W in the static case, but the operator is unfixed for a pure vacuum energy, so rho_DE remains free.
- **Rests on:** That the operator is fixed by W also where only a vacuum energy is present.
- **Sources:** Born-Infeld from a stress-tensor flow in four dimensions: from memory
- **Changed after the second look:** DEAD here, FREE on the full page of the first round (../../worked/GAUGE-002.md), which counts more. Both found the same: simple flows cannot make the law, and a flow made to fit it exists for any vacuum energy.

### 529. Runaway conductivity of light charges in expansion (GAUGE-003): DEAD

A light charged field in de Sitter space spreads until <|phi|^2> = 3 H^4/(8 pi^2 m^2). In a steady field F it feels an effective mass e F/H, so with no mass of its own <|phi|^2> = 3 H^6/(8 pi^2 e^2 F^2), and the current is 2 e^2 (F/H) <|phi|^2> = 3 H^5/(4 pi^2 F). The charge does cancel, and the current grows as the field falls: so far the row is right. But this current runs along the field and wears it down, just as expansion does: dF/dt = -2 H F - 3 H^5/(4 pi^2 F). Both terms are negative. There is no steady field; it goes to zero faster than without the charges. Granted a change of sign, F^2 = 3 H^4/(8 pi^2). Turned into a pull, a0^2 = 4 pi G F^2 gives a0 = sqrt(3/(2 pi)) (H_L t_P) c H_L, with t_P the Planck time, so kappa = 2 H_L t_P, about 2e-61.

- **Breaks at:** Current and expansion both reduce the field, so they cannot balance; a steady field needs a current against the field. *(wrong sign, or bends the law the wrong way)*
- **kappa, granted:** `2*x`: 1.94e-61 to 1.98e-61 canonical / 1.6e-61 to 1.64e-61 alt for x from 9.7e-62 to 9.9e-62; x is x is H_L times the Planck time, 9.8e-62; not free, but known only as a measured number
- **Large number:** comes in: 1e61, the horizon over the Planck length; it enters as its inverse
- **Nearest repair:** A negative current was reported in some older calculations of the subtraction, but newer ones find it positive; even then the field would be smaller than c H_L by about 61 powers of ten.
- **Rests on:** That conduction props the field up instead of draining it.
- **Sources:** Current as one over the field for light scalars, and the debate on its sign: looked up (abstracts, arXiv 1408.4141 and 2503.01981); the coefficient: estimated here from the spread of a light field

### 531. Witten effect with the clock as axion (GAUGE-006): DEAD

With a coupling theta E.B a monopole carries electric charge n - theta/(2 pi). As the clock advances, the charge grows to one half at theta = pi, where two dyons have equal energy and the tower reorders. Finished with W: a point charge has load D = (r0/r)^2, and its field energy outside r0 is 4 pi r0^3 (a0^2/(4 pi G)) (1 + 2 ln 2)/3. Spread over a ball of radius b = x^(1/3) r0 for each dyon, this is rho_DE c^2 = (a0^2/(4 pi G)) (1 + 2 ln 2)/x. So the number is the monopole density in disguise. The density also thins as one over the volume when space grows, so the energy cannot act as a constant. And after a full period the levels come back to where they were: nothing stays stored per period. Finally the push has only an electric kind of flux, lying in the slice, with no wave and no magnetic partner, so no monopole is known.

- **Breaks at:** The energy sits on monopoles, whose number per volume falls as space grows; it is also periodic in the clock, so nothing is stored after a period. It cannot be a constant vacuum energy. *(does not last while space grows)*
- **kappa, granted:** `sqrt(4*pi*x/(1+2*log(2)))`: 2.29 to 72.6 canonical / 1.9 to 60 alt for x from 1 to 1e+03; x is x is the volume per dyon over the volume of its saturated core; 1 or more, 2.8 when the balls where the strength exceeds a0 touch
- **Nearest repair:** None: without monopoles E.B is a total derivative; with them the density is free and thins out.
- **Rests on:** A constant density of monopoles of the push in empty space.
- **Sources:** Witten effect: from memory

### 532. Bogomolny square of push and clock gradient (GAUGE-007): DEAD

For a flux with energy W(P) and a clock gradient q there is always a complete-square type split: W(P) + V(q) - P.q >= 0, with equality on the first-order law q = dW/dP, when V is the Legendre partner of W. The cross term P.q is a divergence plus source times clock. For the push V(q) = (a0^2/(4 pi G)) (E - ln(1 + E)), with q = a0 E. This is the superpotential the row asks for, and it is unique. But at zero field V(0) = 0 and W(0) = 0, so the potential left for empty space is zero, just the case the row names as its quickest kill. Then rho_DE = 0 and no kappa follows. Nor does a constant spoil the square: W + U >= P.q + U holds as well, with the same first-order law, and U simply rides along as energy per volume. Gravity does weigh U, but the square does not know it.

- **Breaks at:** 'The square exists only for one U, whose value in empty space is rho_DE c^2': the U demanded by the square is the Legendre partner of W, which is zero at zero field. *(empty space does not do what the row needs)*
- **Nearest repair:** None: the split exists for every convex W and always leaves zero at zero field.
- **Rests on:** That the self-dual point leaves some energy in empty space.
- **Sources:** Bogomolny argument, Legendre-Fenchel inequality: from memory

### 533. Born's programme: rest energy is all field (GAUGE-008): DEAD

The route makes the rest energy of the smallest calm unit equal to its own field energy. Round a point charge M the load is D = (r0/r)^2 with r0^2 = G M/a0. Cut out the core where it would pass 1; the field energy outside is (a0^2 r0^3/G) (1 + 2 ln 2)/3. The vacuum energy removed from the core is (4 pi/3) r0^3 rho_DE c^2 = s a0^2 r0^3/(3 G). Setting M c^2 equal to field energy minus displaced energy gives s = 1 + 2 ln 2 - 3/sqrt(y), with y = G M a0/c^4. M stays in. For any galaxy, and still more for a small unit, y is far below 1, and s comes out negative. A pressure balance at the core edge adds the core radius as a new unknown and does not remove M. Only in the limit of endless mass, where M c^2 drops out, is there a pure number: s = 1 + 2 ln 2.

- **Breaks at:** The condition does not fix the ratio: M stays in it as G M a0/c^4, and for any small unit the field energy is far too small to equal M c^2. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `sqrt(4*pi/(1+2*log(2)-3/sqrt(x)))`: 6.89 to 2.34 canonical / 5.69 to 1.94 alt for x from 2 to 1e+03; x is x is G M a0/c^4; the formula needs x above 1.58, while galaxies have about 1e-12 to 1e-11 and any small unit far less
- **Other readings:** M c^2 left out: field energy equals the vacuum energy displaced from the core: `sqrt(4*pi/(1+2*log(2)))` = 2.29 canonical / 1.9 alt; displaced vacuum energy added to M instead of taken away; needs x below 1.58: `sqrt(4*pi/(3/sqrt(x)-1-2*log(2)))`
- **Nearest repair:** If M c^2 is left out, field energy equal to displaced vacuum energy gives s = 1 + 2 ln 2 for every mass, but then Born's demand is gone and the equality has no reason.
- **Rests on:** That the mass drops out of the balance.

### 534. Duality defect exists only at special coupling (GAUGE-010): DEAD

Maxwell theory has the extra duality defect when gauging a Z_N subgroup followed by duality returns the same coupling, tau = i N, so the coupling is a number set by N. That much is right. But the coupling of the weak push is 1/(4 pi G) in units of its smallest charge, a mass, which nothing gives; and a0 is absent from the weak limit, since it only enters with the next term P^3 a0^-1. That term is not invariant under the duality and breaks the defect. Last, the constant: the same theory stands on both sides of the defect, so a term rho_DE times volume appears equally on both sides and drops out of the comparison, on the four-sphere as elsewhere. Agreement of the partition functions therefore says nothing about rho_DE. Neither a0 nor rho_DE is touched, and no number can be formed.

- **Breaks at:** 'Agreement on both sides removes a free vacuum constant' is false: the same constant stands on both sides of a duality defect and cancels in the comparison. *(nothing forbids an added constant)*
- **Nearest repair:** None: the defect fixes only a dimensionless coupling, and only in the limit in which a0 is absent.
- **Rests on:** That a symmetry comparing a theory with itself can see an added constant.
- **Sources:** non-invertible duality defects of Maxwell theory at tau = iN: from memory

### 535. Mixed one-form anomaly at finite charge density (GAUGE-011): DEAD

The push, seen as a field with electric and magnetic one-form symmetries, would have a mixed anomaly: a pure phase, a whole number times B dC/(2 pi). The route wants this to fix the energy of the border between calm and broken charge. Matching says which light modes or topological order must exist on both sides. It says nothing about how much energy they have: the anomaly term contains neither metric nor length, so any border energy can be added without touching it. The free energy across the border comes from W, which is put in by hand along with a0. Moreover charge that can move breaks the electric symmetry outright, and the flux of the push has no magnetic partner in the setting. Granted that the outer phase carries W at strength a0, where D jumps from 1/2 to 0: rho_DE c^2 = (ln 2 - 1/2) a0^2/(4 pi G). Taking the energy at fixed strength instead, E D - W, gives 1 - ln 2.

- **Breaks at:** Anomaly matching fixes phases and the kind of light modes, never a free energy: the anomaly term contains no metric and no scale, so the border energy stays arbitrary. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(4*pi/(log(2)-1/2))` = 8.07 canonical / 6.67 alt
- **Other readings:** free energy at fixed strength, E P - W at E = 1, instead of energy at fixed charge: `sqrt(4*pi/(1-log(2)))` = 6.4 canonical / 5.29 alt
- **Nearest repair:** What holds is that some gapless mode or topological order must exist if both symmetries do; that leaves a0 and rho_DE free.
- **Rests on:** That matching an anomaly sets an energy.
- **Sources:** Mixed anomaly of Maxwell theory: from memory

### 536. Defect condensation turns push into vacuum flux (GAUGE-014): DEAD

When defects of a field condense, the field is absorbed into one of the next rank, which comes out massive. For the push: string-like or particle-like defects of the flux condense and give a massive form of the next rank; a second step gives a massive three-form C with four-form strength F. The row wants F to carry rho_DE. But a constant F is possible only for a massless three-form. The mass term m^2 C^2 makes d*F proportional to m^2 *C, whose only constant solution is F = 0: a condensate of membranes screens the flux. So the finished chain gives no vacuum energy from F, and any energy of the condensate is an added constant of its own. The two steps also condense defects of different dimension, so their densities have different units and cannot be one number. If a ratio x between vacuum energy and a0^2/(4 pi G) is granted, kappa = sqrt(4 pi/x), x unfixed.

- **Breaks at:** The second step gives a massive three-form, and a massive three-form has no constant four-form flux (F = 0 in the ground state). The two condensates are also different kinds of density. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(4*pi/x)`: 11.2 to 1.12 canonical / 9.26 to 0.926 alt for x from 0.1 to 10; x is x stands for the vacuum energy in units a0^2/(4 pi G); it hangs on the two condensate densities; natural range 0.1 to 10
- **Nearest repair:** With only the first step the four-form stays massless, but then its flux is a free constant and there is no tie.
- **Rests on:** That a condensate makes the next form carry a constant flux.
- **Sources:** Julia-Toulouse mechanism in the Quevedo-Trugenberger form: from memory

### 537. Gribov horizon condition for the push potential (GAUGE-018): DEAD

The push is an Abelian flux, for which gauge fixing has no Gribov copies of this kind; a hidden group SU(N) must be assumed. Then the one-loop energy has the form V = A L^4 - B L^4 ln L^4, L the Gribov mass, and at the stationary point V = B L^4 with B = 3(N^2 - 1)/(64 pi^2). The gluon response turns over at momentum L. This ratio is the same in every scheme, better than the row fears. But two things are left. A field energy L^4/g^2 at the turnover, called a0^2/(4 pi G), gives rho_DE c^2 = B g^2 a0^2/(4 pi G), with the coupling g^2 at the scale L open and scheme-dependent. For SU(2), kappa = sqrt(256 pi^3/(9 x)) with x = g^2. And a constant added to V does not change dV/dL = 0, so it is not forbidden: the horizon condition fixes L, not the total energy.

- **Breaks at:** 'A constant is not free' is false: a constant added to the energy drops out of the condition that it be stationary in gamma, so any vacuum energy is compatible with the horizon condition. *(nothing forbids an added constant)*
- **kappa, granted:** `sqrt(256*pi**3/(9*x))`: 29.7 to 8.38 canonical / 24.5 to 6.92 alt for x from 1 to 12.6; x is g^2, the coupling of the hidden group at the Gribov scale, with N = 2 assumed; natural range 1 to 4 pi
- **Other readings:** SU(3) in place of SU(2): `sqrt(32*pi**3/(3*x))`: 18.2 to 5.13 canonical / 15 to 4.24 alt for x from 1 to 12.6
- **Large number:** comes in: 64 pi^2/9 = 70.2 for SU(2): the loop measure of four dimensions, 32 pi^2, over the number of field components; its root reaches kappa
- **Nearest repair:** None: the ratio energy/L^4 = 3(N^2-1)/(64 pi^2) holds at one loop, but group, coupling and added constant stay open.
- **Rests on:** That the energy made by the horizon condition is the whole vacuum energy.
- **Sources:** Gribov-Zwanziger one-loop form: from memory, stationary value recomputed here

### 539. Clock dualised into a two-form with strings (GAUGE-023): DEAD

The duality is right: a clock with pressure as a function of its rate and a two-form with energy as a function of its flux are Legendre partners. For the push, energy -ln(1 - D) - D goes over into E - ln(1 + E), in units a0^2/(4 pi G). The cap D = 1 maps to E without limit, so there is no critical finite rate. The string: with load D = r1/r the energy per length between r1 and X r1 is r1^2 (a0^2/(4 pi G)) (pi ln X + 3 pi/2) for large X, by a program. The cap makes the inner edge harmless, but the outer end grows as a logarithm. Demanding the same tension in both frames gives no equation, since the frames are one theory. And a constant in the energy is subtracted, because tension is the excess over the empty state; what a string does detect is only slopes. So neither a value for rho_DE nor a kappa comes out.

- **Breaks at:** 'A constant changes the Legendre zero, which strings detect through their tension' is false: tension is the excess over the state without the string, so the constant cancels in both frames. *(nothing forbids an added constant)*
- **Nearest repair:** None: duality rewrites one theory, so equality of the two tensions holds for every a0 and rho_DE.
- **Rests on:** That a string's tension depends on the absolute zero of energy.
- **Sources:** duality of a scalar and a two-form: from memory

### 542. Tadpole: closed space holds zero total push charge (GAUGE-029): DEAD

On a closed space all field lines that start must end, so the total charge of the push must be zero, and the route lets a vacuum flux times a slope of a scalar carry the missing charge. But here the flux obeys div P = density of calm charge above its mean. The integral of that over a closed space is zero by itself, whatever rho_DE is. Nothing is missing. If one insists on counting the whole charge, the partner term must thin out as the charge does. A conserved scalar slope can do so, but then the balance is a ratio of two free conserved numbers and rho_DE stays free. Granted, for a number: a static three-sphere with matter 2 rho_DE, radius R^2 = c^2/(8 pi G rho_DE), charge from one pole up to the equator pi^2 R^3 rho_cold, spread over 4 pi R^2, and load 1/2 there. Then a0 = 2 pi^2 G rho_cold R, and kappa = (4 pi^2/sqrt(8 pi)) (5.41/6.41). Our world is not static.

- **Breaks at:** The push is sourced by charge above the mean, whose total on a closed space is zero automatically; there is no missing charge for a vacuum flux to supply. *(something else; only in the calm-charge picture)*
- **kappa, granted:** `4*pi**2/sqrt(8*pi)*(5.41/6.41)` = 6.65 canonical / 5.49 alt
- **Other readings:** all matter counted as charge instead of the cold part: `4*pi**2/sqrt(8*pi)` = 7.87 canonical / 6.51 alt
- **Large number:** comes in: 4 pi^2 = 39.5, from the volume 2 pi^2 R^3 of the three-sphere; it reaches the granted number
- **Nearest repair:** With the whole charge counted, a conserved scalar slope can cancel it at all times, but then the flux depends on the ratio of two free charges.
- **Rests on:** That the vacuum flux is forced to carry a missing charge.
- **Sources:** Static Einstein world, rho_matter = 2 rho_DE: from memory

### 543. One flat direction in a push-filled product space (GAUGE-030): DEAD

In a product of a time-radius plane (curvature K1) and a sphere of radius R, a radial flux P has energy density W, the same tension along the field, and sideways pressure E.P - W. Einstein's equations give 1/R^2 = k (rho_DE c^2 + W) and K1 = k (rho_DE c^2 - (E.P - W)), k = 8 pi G/c^4. The plane is flat when rho_DE c^2 = E.P - W = (a0^2/(4 pi G)) (E - ln(1 + E)). The row wants the edge of stability to choose E. Let the radius change slightly with the flux held: box(dr) = -2 K1 dr. So the product is unstable for K1 > 0, stable for K1 < 0, and the edge is exactly the flat case itself, for every E. A program confirms it at E = 0.1, 1 and 10. The edge therefore repeats the flat condition and does not choose the field. With x = E one has kappa = sqrt(4 pi/(x - ln(1 + x))).

- **Breaks at:** 'The marginal product space fixes the field' is false: the edge of stability against a change of radius coincides with the flat case for every field, since the mass term is -2 K1. *(true for every a0)*
- **kappa, granted:** `sqrt(4*pi/(x-log(1+x)))`: 51.8 to 1.29 canonical / 42.8 to 1.06 alt for x from 0.1 to 10; x is the strength E of the uniform push in units of a0; natural range about 0.1 to 10
- **Other readings:** E = 1 put in by hand: `sqrt(4*pi/(1-log(2)))` = 6.4 canonical / 5.29 alt
- **Nearest repair:** None: flat case and stability edge are one condition for two unknowns, so a one-parameter family remains.
- **Rests on:** That stability picks one member out of the flat family.
- **Sources:** Plebanski-Hacyan product space: from memory; the equations were derived here

### 545. Massive three-form screens every vacuum constant (GAUGE-034): DEAD

A three-form eaten by an axion T has strength F = m T + n q, energy F^2/2, and T rolls until F = 0. So the part of the vacuum energy that is stored in the flux is screened. Two steps of the row then fail. First, a constant put directly into the action, without F, does not appear in the equations of T or C at all: it is weighed by gravity and stays. The three-form screens its own flux, not every constant. Second, nothing remains of the flux: steps of size q are screened too, over the distance 1/m, and the lowest state has F = 0. So the mechanism gives either rho_DE = 0 or rho_DE = the added constant. With the clock as the axion, which must run, F could not rest at zero without the clock stopping. If a leftover x a0^2/(4 pi G) is granted, kappa = sqrt(4 pi/x), with x set by the step q, for instance q^2/2.

- **Breaks at:** 'Any added constant is screened away' is false: only energy carried by the four-form is screened, while a constant in the action does not enter the equations of the three-form or the axion. *(nothing forbids an added constant)*
- **kappa, granted:** `sqrt(4*pi/x)`: 11.2 to 1.12 canonical / 9.26 to 0.926 alt for x from 0.1 to 10; x is x stands for the vacuum energy in units a0^2/(4 pi G); leftover energy of the smallest flux step; natural range 0.1 to 10
- **Nearest repair:** None: complete screening leaves zero, incomplete screening leaves a chosen amount.
- **Rests on:** That a constant in the action acts like a four-form flux.
- **Sources:** three-form Higgs phase after Dvali: from memory

### 546. Radiated power against field energy of a line (GAUGE-036): DEAD

The ratio of radiation to static stress is not universal. For Maxwell B = e^2/(12 pi^2) and h = e^2/(32 pi^2), so B = 8h/3; for lines in N = 2 supersymmetric theories B = 3h. Now the balance. A body M shaken at pull g loses 2 G M^2 g^2/(3 c^3) if the push radiates as Maxwell does with 1/(4 pi G) as stiffness. At the radius r where its own pull is a0, M = a0 r^2/G. Loss per volume of that ball is a0^4 r/(2 pi G c^3). Set it equal to rho_DE c^2 H_L = 3 H_L^3 c^2/(8 pi G): a0^4 r = (3/4) H_L^3 c^5. The radius stays, so each body has its own a0. With x = r H_L/c, kappa = (3/(4x))^(1/4) sqrt(8 pi/3). A calm charge at rest does not radiate at all, and the vacuum, whose density stays constant, gives no energy away.

- **Breaks at:** 'The universal ratio leaves one pull' is false: the balance contains the size of the body, a0^4 r = (3/4) H_L^3 c^5. The ratio itself is 8/3 for Maxwell and 3 for supersymmetric lines, not universal. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `(3/(4*x))**(1/4)*sqrt(8*pi/3)`: 85.2 to 2.69 canonical / 70.4 to 2.23 alt for x from 1e-06 to 1; x is radius of the chosen volume over the horizon radius; from a small galaxy (1e-6) to the horizon (1)
- **Other readings:** the volume is the horizon ball, x = 1: `(3/4)**(1/4)*sqrt(8*pi/3)` = 2.69 canonical / 2.23 alt
- **Nearest repair:** None: a universal ratio compares two numbers of one charge and holds no scale.
- **Rests on:** That loss and supply are compared in a volume that is the same for all bodies.
- **Sources:** B = 3h for N = 2 line defects and B for Maxwell: looked up (arXiv 1510.01332, 1805.04111, 2005.04019, search summaries only); h for Maxwell computed here

### 547. Self-pull of a charge from horizon images (GAUGE-037): DEAD

The route lets an off-centre charge be pulled by the reflection of its own field in the horizon. Solve the static field: (r^2 A')' = l(l+1) A/(1 - r^2). The solution regular at the horizon is A = 1/r^2 - 1 for l = 1, and numerically l = 2 and 3 behave alike: none contains the growing part that would be a reflected field. There is a general reason. A charge held at fixed distance has steady acceleration, de Sitter space is conformally flat, so the field leaves no echo, and the known self-force of a charge, which depends on the change of acceleration and on a curvature term that vanishes for pure Lambda, is zero. So there is no self-pull to balance the vacuum. Granted one of the naive size, G M^2 H_L^3 b/c^3 against M H_L^2 b, balance needs G M H_L/c^3 of order 1, the horizon mass, and the field at the horizon is x c H_L with x that ratio.

- **Breaks at:** The horizon reflects nothing: the horizon-regular static field has no induced part, and the self-force on a steadily accelerated charge in de Sitter space is zero. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `x*sqrt(8*pi/3)`: 2.89e-11 to 2.89 canonical / 2.39e-11 to 2.39 alt for x from 1e-11 to 1; x is x is G M H_L/c^3; 1 if the naive balance held, about 1e-11 for a galaxy
- **Nearest repair:** None: with zero self-pull the charge is simply carried outward, for every a0; other horizon conditions would be chosen by hand and leave the mass in.
- **Rests on:** That the horizon throws the field of the charge back at it.
- **Sources:** Self-force on a charge in curved space (steady acceleration and Ricci terms): from memory; static solutions: worked out here
- **Second worker:** DEAD. The surface on which the field equals a0 is closed for every value of a0, and the neutral balance fixes only the charge in terms of H_L; no step contains a condition on a0. kappa `x*sqrt(8*pi/3)`: 0.289 to 28.9 canonical / 0.239 to 23.9 alt for x from 0.1 to 10.

### 549. Push as the single copy of gravity (GAUGE-045): DEAD

The metric of a mass with vacuum energy has the Kerr-Schild form with phi = 2GM/(c^2 r) + Lambda r^2/3. Its single copy is a point charge in a uniform charge background; in units of pull the background has div g = Lambda c^2 = 8 pi G rho_DE. Put the law of the push in place of Maxwell: the load is then a0 D = 8 pi G rho_DE r/3 = H_L^2 r. It reaches its cap D = 1 at the radius r* = a0/H_L^2. That is all the map gives: for every a0 there is an r*, and the only quantity that does not depend on radius is rho_DE itself, which has no pull in it. A second length is needed. If one adds the demand that the cap is reached exactly at the horizon c/H_L, then a0 = c H_L and kappa = sqrt(8 pi/3). Nothing in the copy makes this demand. Besides, the copy is linear (Kerr-Schild), and W is not.

- **Breaks at:** 'The field at which W saturates against the background is a0' holds for every a0: the cap is reached at r* = a0/H_L^2, wherever that lies. No second condition follows from the copy. *(true for every a0)*
- **kappa, granted:** `sqrt(8*pi/3)` = 2.89 canonical / 2.39 alt
- **Other readings:** strength E = 1 (load one half) at the horizon in place of the cap: `2*sqrt(8*pi/3)` = 5.79 canonical / 4.78 alt
- **Nearest repair:** None without a choice: one may put r* at the horizon by hand, which gives a0 = c H_L.
- **Rests on:** That the cap is reached at one special radius, the horizon.
- **Sources:** Kerr-Schild form of Schwarzschild-de Sitter and its single copy: from memory
- **Second worker:** DEAD. The map is linear and holds for every Lambda without containing a0; the saturation field of W is an extra input that the background charge does not fix. kappa `sqrt(8*pi/3)` = 2.89 canonical / 2.39 alt.

### 550. Horizon as a resistor that drains the push (GAUGE-047): DEAD

A horizon does answer fields like a sheet of resistivity 4 pi/c. Loss needs a field along the sheet, which drives a current. Flux of a charge at rest crosses the horizon at a right angle: it puts surface charge there but no current, so the loss is zero. In exact de Sitter space a flux left alone fades within a time 1/H_L, heating the horizon once and not steadily. Empty space holds no calm charge that could renew it, and the vacuum does no work on a horizon of constant size. So both sides of the balance are zero. Granting a steady field a0 along the whole horizon: loss = 4 pi (c/H_L)^2 c a0^2/(4 pi G); granting that vacuum energy streams through at speed c: 4 pi (c/H_L)^2 c rho_DE c^2. The area cancels, rho_DE c^2 = a0^2/(4 pi G), so kappa = sqrt(4 pi). This number rests on two flows that are not there.

- **Breaks at:** There is no steady heating: static flux meets the horizon at a right angle and carries no current, and in exact de Sitter space the vacuum does no work on a horizon of constant size. *(empty space does not do what the row needs)*
- **kappa, granted:** `sqrt(4*pi)` = 3.54 canonical / 2.93 alt
- **Other readings:** lowest mode, field a0 sin(angle), mean square 2/3: `sqrt(6*pi)` = 4.34 canonical / 3.59 alt; loss taken as strength times load at E = 1: `sqrt(8*pi)` = 5.01 canonical / 4.14 alt
- **Nearest repair:** None: a kept-up current needs a charge source in empty space, which would be put in by hand.
- **Rests on:** That flux through a horizon at rest dissipates steadily.
- **Sources:** membrane paradigm resistivity 4 pi/c: from memory

### 551. Largest stable background flux under screening (GAUGE-048): DEAD

In one space dimension a background field F is stable up to half a charge unit. For a four-form with membranes the same sum holds in flat space: the energy changes by (F - q)^2/2 - F^2/2 = q^2/2 - q F, so F is safe up to q/2 and the largest lasting energy is q^2/8. Now let the same membranes carry the push. A sheet of charge sigma has flux sigma/2 on each face. If the four-form unit is matched to the push by q^2/2 = 2 pi G sigma^2, the marginal energy equals the small-load energy of the push at the face, (a0^2/(4 pi G)) D^2/2. Strength a0 means D = 1/2, so rho_DE c^2 = (1/8) a0^2/(4 pi G) and kappa = sqrt(32 pi). The matching was chosen. Worse, the stability condition contains F alone. A constant V0 added to the energy drops out of every difference, so it is not screened, and the vacuum energy is V0 + q^2/8 with any V0.

- **Breaks at:** Constants are not screened: membranes change only the four-form energy, and the marginal condition F = q/2 does not contain an added constant. *(nothing forbids an added constant)*
- **kappa, granted:** `sqrt(32*pi)` = 10 canonical / 8.29 alt
- **Other readings:** the same, with the full W at the face instead of its small-load part: `sqrt(4*pi/(log(2)-1/2))` = 8.07 canonical / 6.67 alt; the two couplings left separate, x = the marginal energy in units a0^2/(4 pi G): `sqrt(4*pi/x)`
- **Nearest repair:** With gravity the steps in F can offset a constant (Brown and Teitelboim), but the end value then depends on that constant, on the step and on the tension, so no number follows.
- **Rests on:** That membranes screen an ordinary vacuum constant as they screen the background field.
- **Sources:** Coleman half-unit bound and the four-form version: from memory

### 552. Diamagnetic inequality bounds the push response (GAUGE-049): DEAD

The diamagnetic inequality says that for charged Bose fields the lowest energy with a magnetic-type field is not below that without: E(A) >= E(0). Both sides belong to the same theory, so a constant added to the energy stands on both and drops out. The inequality is about the difference, which is the response W >= 0, and is satisfied by every positive W with every a0 and any rho_DE. The row's claim that a constant cannot be moved is thus the reverse of the truth. The inequality is an equality only at zero field (or pure gauge), not where W begins to saturate. Also it is for magnetic-type fields; the flux of the push from a charge is of the electric type, where the response has the other sign. If one still sets rho_DE c^2 = W at E = 1, then s = ln 2 - 1/2 and kappa = sqrt(4 pi/(ln 2 - 1/2)).

- **Breaks at:** 'A constant cannot be moved to one side' is false: E(A) >= E(0) compares two energies of one theory, and an added constant cancels between them. *(nothing forbids an added constant)*
- **kappa, granted:** `sqrt(4*pi/(log(2)-1/2))` = 8.07 canonical / 6.67 alt
- **Other readings:** response taken as E.P - W at E = 1: `sqrt(4*pi/(1-log(2)))` = 6.4 canonical / 5.29 alt
- **Nearest repair:** None: the true statement W >= 0 holds for all a0 and rho_DE.
- **Rests on:** That the bound knows the absolute zero of energy.
- **Sources:** diamagnetic inequality: from memory

### 553. Supercritical charge and fall to the centre (GAUGE-051): DEAD

With a far pull g = sqrt(GM a0)/r the potential grows as a logarithm, so the energy of a test charge does pass any limit far enough out. In quantum electrodynamics the vacuum then makes pairs, and the opposite charge screens. For that the vacuum must be able to supply push charge of the opposite sign. In the picture calm charge is conserved, of one sign, and absent from empty space: there is nothing to pull out. If screening did happen, the extra pull would end at the edge of the cloud, at g = a0, so the weak-pull law measured beyond that edge would never appear. Let the step through all the same: the cloud ends where the push energy at E = 1 equals the vacuum energy displaced, rho_DE c^2 = W(E=1) = (a0^2/(4 pi G)) (ln 2 - 1/2). Then kappa = sqrt(4 pi/(ln 2 - 1/2)).

- **Breaks at:** The vacuum has no opposite push charge to give: calm charge is conserved, of one sign, and absent from empty space. Screening at g = a0 would also remove the weak-pull law outside. *(empty space does not do what the row needs)*
- **kappa, granted:** `sqrt(4*pi/(log(2)-1/2))` = 8.07 canonical / 6.67 alt
- **Other readings:** field energy taken as E.P - W at E = 1: `sqrt(4*pi/(1-log(2)))` = 6.4 canonical / 5.29 alt; plain a0^2/(8 pi G) as field energy: `sqrt(8*pi)` = 5.01 canonical / 4.14 alt
- **Nearest repair:** None: with a vacuum that could screen, the law of galaxies itself would stop at the cloud's edge.
- **Rests on:** That empty space can release push charge of both signs.
- **Sources:** supercritical charge in quantum electrodynamics: from memory

### 554. Mixing angle from one simple group (GAUGE-055): DEAD

The smallest rotation-type group with SO(4,1) x U(1) inside is SO(6,1) or SO(4,3), complex form SO(7), with 21 directions. Both parts sit in it with the same normalisation, index 1, so at the breaking scale the two couplings are equal: a mixing angle of 45 degrees. In a gauge form of gravity with de Sitter length l, a push potential measured in units c^2/l then gets a stiffness of order 1/G. This is a real gain, but it fixes only the stiffness. The pull a0 belongs to the bend of W, which no quadratic gauge action contains; the natural guess is a0 = x c H_L with x free. And the vacuum energy: an invariant potential such as k (phi^2 - v^2)^2 + constant has free k, v and constant, for the constant is invariant under every group. So group numbers do not fix the energy at the minimum. Granted: kappa = x sqrt(8 pi/3).

- **Breaks at:** 'Group invariants fix all terms of the potential's minimum' is false: strengths and an added constant are invariant under any group and stay free. *(nothing forbids an added constant)*
- **kappa, granted:** `x*sqrt(8*pi/3)`: 0.868 to 8.68 canonical / 0.718 to 7.18 alt for x from 0.3 to 3; x is a0 in units of c H_L; the group gives no value because the bend of W is not in the gauge action; natural range 0.3 to 3
- **Other readings:** equal couplings read as a0 = c H_L: `sqrt(8*pi/3)` = 2.89 canonical / 2.39 alt
- **Large number:** cancels: 21, the number of directions of SO(7); it does not enter the angle
- **Nearest repair:** Only the stiffness relative to 1/G survives, at the breaking scale; it holds neither a0 nor rho_DE.
- **Rests on:** That a group fixes the coefficients of its invariants.
- **Sources:** gauge form of gravity after MacDowell-Mansouri, subgroups of SO(7): from memory

### 557. No global three-form symmetry allowed (GAUGE-061): DEAD

A constant four-form flux q = *F obeys dq = 0, so it is conserved, and quantum gravity is believed to allow no exact symmetry behind it. The row then breaks it with the cold charge's flow and the clock. Count the ranks: a three-form C couples in four dimensions to a one-form, C ^ j, with dj = 0. Flow wedge clock gradient is a two-form, so that coupling does not exist. The nearest that does is C ^ (m^2 dT), or C ^ (flow one-form) if the flow has no curl. With the flow the source vanishes where there is no cold charge, and thins as space grows; with the clock alone q drifts, q = m^2 T + constant, so it is not a constant. Moreover charged membranes break the symmetry without any clock or push, with charge and tension free. If a tie rho_DE c^2 = x a0^2/(4 pi G) is granted, kappa = sqrt(4 pi/x) with x free.

- **Breaks at:** 'The only current available is the cold flow wedge the clock' is false: that form has the wrong rank, it vanishes in empty space, and membranes break the symmetry without it. *(empty space does not do what the row needs)*
- **kappa, granted:** `sqrt(4*pi/x)`: 11.2 to 1.12 canonical / 9.26 to 0.926 alt for x from 0.1 to 10; x is x stands for the vacuum energy in units a0^2/(4 pi G); it is the coefficient of the breaking term; natural range 0.1 to 10
- **Nearest repair:** Breaking by membranes holds, but it gives rho_DE as a free membrane charge squared, with no a0 in it.
- **Rests on:** That the principle also fixes how the symmetry is broken.
- **Sources:** absence of global symmetries, completeness of charges: from memory

### 558. Push waves see their own metric (GAUGE-062): DEAD

Take the push as a field with Lagrangian (a0^2/(4 pi G)) (E - ln(1 + E)). Small waves on a radial background go at c along the field and at c/sqrt(1 + E) across it, so the effective metric is -c^2 dt^2 + dr^2 + r^2 (1 + E) dOmega^2. Waves fix it only up to an overall factor that may vary from place to place, so its curvature is not even defined without a choice. Take the factor as 1. With E^2/(1 + E) = GM/(a0 r^2) the Ricci scalar is a0/(GM) times a function of E alone. A program finds it negative at every radius sampled, for example -0.0926 a0/(GM) at E = 1, and falling as r^-4 far out: never constant, always carrying the mass. Empty space has positive curvature 4 Lambda, so the demand cannot be met even for one chosen mass. In the picture above the flux has no waves of its own, so there is not even an effective metric.

- **Breaks at:** The demand of equal curvature cannot hold: the effective curvature is a0/(GM) times a function of E, so it depends on the body, and at the balance field it has the opposite sign to that of empty space. *(the scale drops out, or depends on a body)*
- **Nearest repair:** None: another overall factor could be chosen to give any curvature, which is a free function.
- **Rests on:** That an effective metric for waves has a meaningful curvature scale.
- **Sources:** Boillat/Novello effective metric: from memory; the form used was derived here

### 559. Anomaly current at the edge of space (GAUGE-063): DEAD

Near a boundary the Weyl anomaly makes a current J_b = const b1 F_bn/x, with b1 the coefficient of the running charge, and in the bulk the same b1 fixes the trace of the stress, b1 F^2. The route equates that trace with the vacuum's 4 rho_DE c^2. Finished for a purely electric push, F_bn with n across the border is the electric field itself, so what appears is a layer of charge, not a current. The ratio of layer to trace is free of b1, but it is only charge x distance x field over field squared: an identity for every field strength. There is no second, independent value for the layer, so nothing fixes a0. The trace condition alone keeps b1: with F at strength a0, 4 rho_DE c^2 = 2 b1 a0^2/(4 pi G), giving kappa = sqrt(8 pi/b1). And it asks for a push field everywhere in empty space, where the field is zero and the anomaly trace with it.

- **Breaks at:** Empty space has no push field, so its anomaly trace F^2 is zero and cannot be the trace 4 rho_DE c^2 of the vacuum. *(empty space does not do what the row needs)*
- **kappa, granted:** `sqrt(8*pi/x)`: 159 to 15.9 canonical / 131 to 13.1 alt for x from 0.001 to 0.1; x is x is the anomaly coefficient b1 of the push, a loop number; roughly 0.001 to 0.1
- **Nearest repair:** If a field did fill space, b1 would cancel only in the ratio of edge charge to trace, which holds for every field strength, so a0 still stays free.
- **Rests on:** That the whole vacuum trace is the anomaly of a push field.
- **Sources:** Edge current as F_bn/x with the coefficient b1: looked up (abstracts of arXiv 1803.03068 and 1804.01648); 4d trace of a vacuum: from memory

### 560. Unitarity bound on the push operator (GAUGE-064): DEAD

The bound itself is right: in a relativistic scale-free theory a two-form operator has dimension at least 2, and equality means a free Maxwell field. The row needs the weak end to be scale-free with another dimension. For the push it is not so: at small load W = (a0^2/(4 pi G)) D^2/2, the plain Maxwell form; the unusual law of weak pulls comes from the balance with gravity. At the strong end W runs as a logarithm up to a cap, which is not scale-free at all. So there is no flow between two fixed points. Besides, the clock singles out a rest frame, so the relativistic bound does not apply. And even for a true flow the sum rule for the trace gives the change of the anomaly number, a pure number, while the vacuum energy depends on a counterterm that may be added freely. No tie between a0 and rho_DE and no number result.

- **Breaks at:** The theorem does not apply: the push has no relativistic scale-free ends (one end is Maxwell-like, the other has a cap), and the trace sum rule gives an anomaly number, not the vacuum energy. *(the theorem or formula is false or does not apply)*
- **Nearest repair:** None: also a relativistic version with two fixed points leaves the vacuum energy to a free counterterm.
- **Rests on:** That the push is a relativistic flow between two scale-free theories.
- **Sources:** unitarity bound for two-forms, dilaton/trace sum rule: from memory

### 561. Three-form eaten by the clock obeys a mass relation (GAUGE-076): DEAD

The three-form gets a mass by eating the clock, with stiffness x mass^2 = susceptibility of the vacuum. A static wall then has a first integral E P - W = V, and with the push's law E P - W = (a0^2/(4 pi G)) (E - ln(1 + E)). So the steepest field depends only on the top of V, and strength a0 there means V_top = (1 - ln 2) a0^2/(4 pi G). If V_top were rho_DE c^2, kappa = sqrt(4 pi/(1 - ln 2)) = 6.40. Two things break. The eaten three-form screens its own flux: at rest V = 0 for any starting flux, so the clock leaves no energy behind; V_top is the height of a barrier, not the energy of empty space. And a constant V0 that does not depend on the clock is not screened at all: it drops out of the wall equation and of the mass relation, yet it gravitates. That the steepest field equals a0 is a choice.

- **Breaks at:** The massive three-form screens its own flux, not a constant in the energy; an added V0 leaves wall and mass relation unchanged but shifts rho_DE. *(nothing forbids an added constant)*
- **kappa, granted:** `sqrt(4*pi/(1-log(2)))` = 6.4 canonical / 5.29 alt
- **Other readings:** steepest wall field x times a0 instead of a0: `sqrt(4*pi/(x-log(1+x)))`
- **Nearest repair:** What holds is the wall relation V_top = (1 - ln 2) a0^2/(4 pi G) for a wall whose steepest field is a0; it concerns a barrier, not the vacuum energy.
- **Rests on:** That the barrier height of the clock potential is the vacuum energy.
- **Sources:** Three-form eaten by an axion screens the four-form flux; Gell-Mann-Oakes-Renner relation: from memory

### 562. Response forbidden to a vacuum at rest (GAUGE-077): DEAD

A medium in its lowest state cannot have a static permittivity between 0 and 1; the push has one, so, says the route, empty space must hold energy to give. Finished: load over strength is D/E = 1 - D = 1/(1 + E), which does lie between 0 and 1 once there is a load. The sum rule then reads 1/eps - 1 = E, so absorption must be negative on balance by the amount E. But the theorem speaks of the weak response of the resting state. For empty space the load is zero and D/E = 1. Nothing forbidden is left there, and W = 0. Calm charge makes the forbidden response, so it must pay for it. Nor is there a least stored energy: a gain line at frequency f gives static response as 1/f^2, so for a fixed response the store goes as f and can be tiny. Granted, one may take the energy of the push beyond the plain D^2/2 at load x.

- **Breaks at:** Empty space has no load, and there D/E = 1, which the theorem allows; so the vacuum need hold no energy. The gain belongs to calm charge. *(empty space does not do what the row needs; only in the calm-charge picture)*
- **kappa, granted:** `sqrt(4*pi/(-log(1-x)-x-x**2/2))`: 323 to 3.55 canonical / 267 to 2.93 alt for x from 0.07 to 0.9; x is x is the load at which the extra energy is read; anything between 0 and 1
- **Other readings:** x = stored gain energy in units a0^2/(4 pi G), set by the unknown frequency of the gain line: `sqrt(4*pi/x)`: 13.4 to 3.74 canonical / 11.1 to 3.09 alt for x from 0.07 to 0.9
- **Nearest repair:** None: even in a theory where empty space itself gives the response, the least stored energy is zero, because a gain line at low frequency costs nothing.
- **Rests on:** That it is empty space, not the calm charge, that gives the odd response.
- **Sources:** Static sum rule and the ban on 0 < eps < 1: from memory

### 563. Capped flux as height on a sphere (GAUGE-078): DEAD

On a round sphere with coordinate z, ln(1 + |z|^2) is the Kaehler potential and |z|^2/(1 + |z|^2) the height. With E = |z|^2 that height is the load D and W is potential minus height. If the full rotation group is gauged, no constant may be added to the height, so it runs from -1/2 to 1/2 and is -1/2 at the pole P = 0. With the same weight as in W, energy (a0^2/(4 pi G)) h^2/2, the pole has 1/8 and kappa = sqrt(32 pi). The row's own quickest kill fails: with the full group all three heights count, and their squares add up to 1/4 everywhere on the sphere, so there is no lower place to roll to. But this constant is set by a free gauge coupling. The theorem forbids an added constant in the height, not in the energy. An action may contain any V0 besides; only unbroken supersymmetry without gravity forbids it, and this very energy breaks supersymmetry.

- **Breaks at:** The ban on an added constant holds for the height function, not for the energy; a constant V0 may be added to the action and shifts rho_DE at will. *(nothing forbids an added constant)*
- **kappa, granted:** `sqrt(32*pi)` = 10 canonical / 8.29 alt
- **Other readings:** energy (a0^2/(4 pi G)) h^2, without the half: `sqrt(16*pi)` = 7.09 canonical / 5.86 alt; x = weight of the squared height against W, set by the gauge coupling: `sqrt(32*pi/x)`
- **Nearest repair:** In globally supersymmetric theory without gravity V0 is forbidden, but then the gauge coupling still sets the weight, so the number is free.
- **Rests on:** That fixing the zero of the height also fixes the zero of energy.
- **Sources:** Kaehler potential and moment map of the sphere, D-term energy: from memory, squares of the three heights checked by hand

### 564. Volume read off the push itself (GAUGE-080): DEAD

It is true that a linear constitutive law fixes the light cones and leaves the unit of volume open, and that a law with a cap needs that unit. Write g = v^(1/2) g1, with g1 fixed by the cones and v the volume field. The push gives v (a0^2/(4 pi G)) l(E^2/v) with l(0) = 0. Varying v says that the trace of the push's stress vanishes; at zero flux it reads 0 = 0, so v is left open: the row's own quickest kill. Now add gravity with the same v. The term v x a0^2/(4 pi G) is allowed for any number x: it is the row's 'that same volume times a number', and an ordinary cosmological constant is exactly this. Varying v then gives R = 4 Lambda(x), an equation for the curvature and not for x. So x stays free, and kappa = sqrt(4 pi/x).

- **Breaks at:** 'Varying the volume then fixes the number' is false: at zero flux the equation is empty, and with gravity it fixes the curvature for a given number x. A constant times the same volume is allowed with every x. *(nothing forbids an added constant)*
- **kappa, granted:** `sqrt(4*pi/x)`: 11.2 to 1.12 canonical / 9.26 to 0.926 alt for x from 0.1 to 10; x is x stands for the vacuum energy in units a0^2/(4 pi G); the free factor in front of the volume term; natural range 0.1 to 10
- **Nearest repair:** None: using one volume instead of two only renames the added constant.
- **Rests on:** That sharing the volume forbids a free factor in front of it.
- **Sources:** premetric electrodynamics, cones up to a factor: from memory

### 565. The one tensor multiplet that carries a logarithm (GAUGE-081): DEAD

The improved tensor multiplet does carry L ln L, but L there is a scalar partner of the two-form, not its flux. In components the terms are of the kind (grad L)^2/L and E^2/L, with E the dual of the two-form's strength: quadratic in the flux, with no logarithm of it. Removing L does not help: with a potential m L the balance E^2/L^2 = constant gives an energy linear in |E|. The push energy -ln(1 - D) - D never appears. The second point is the vacuum. As compensator in supergravity the multiplet can indeed come with a cosmological term, but this is made by a gauging with its own free coupling, and unbroken supersymmetry makes it negative. The scale symmetry is no guard, since a compensator can dress any constant with the right power of L. Granting an energy x a0^2/(4 pi G), kappa = sqrt(4 pi/x), x the free gauging strength.

- **Breaks at:** 'The push energy is of that kind' is false: the logarithm sits on the scalar L, while the two-form's flux enters only squared, as E^2/L. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(4*pi/x)`: 11.2 to 1.12 canonical / 9.26 to 0.926 alt for x from 0.1 to 10; x is x stands for the vacuum energy in units a0^2/(4 pi G); set by the coupling of the gauging; natural range 0.1 to 10, and positive only with supersymmetry broken
- **Nearest repair:** None: a self-coupling of the flux itself needs higher-derivative terms, whose scale is then put in.
- **Rests on:** That the logarithm of L is a logarithm of the flux.
- **Sources:** improved tensor multiplet: from memory; its use as compensator with a cosmological term: looked up (arXiv 1104.2153, search summary only)

### 567. Pinned flux that creeps at the pace of expansion (GAUGE-088): DEAD

In a dirty superconductor the flux slope creeps as rate = f0 exp(-U/kT), with U falling as the slope nears its cap. After a time t the slope is cap x (1 - (kT/U0) ln(f0 t)). In a volume growing at H_L new slope is made at the rate H_L, so the slope settles where one hop takes one expansion time: load D = 1 - (kT/U0) ln(f0/H_L). It needs a temperature, a barrier and a try rate, which the setting lacks. Take the pinning energy equal to the energy of the push at that load, and rho_DE c^2 = (a0^2/(4 pi G)) (-ln(1 - x) - x), with x the crept load. The pinning texture lives in the field of the calm charge. That charge is conserved and thins out as space grows; new space has none and copies nothing. So the pinning energy falls as one over the volume. A texture of empty space itself would be a second vacuum stuff, put in by hand.

- **Breaks at:** The pinning texture is carried by calm charge, which thins out as space grows; new space holds no copy of it, so its energy per volume is not constant. *(does not last while space grows)*
- **kappa, granted:** `sqrt(4*pi/(-log(1-x)-x))`: 48.4 to 2.99 canonical / 40 to 2.47 alt for x from 0.1 to 0.9; x is x is the load left after creep, between 0 and 1; natural values 0.1 to 0.9
- **Large number:** chosen: number of hop tries per expansion time; it enters by its logarithm, inside x
- **Nearest repair:** A texture belonging to empty space would keep a constant energy, but its barrier, temperature and try rate are then free.
- **Rests on:** That new space copies the pinning texture.
- **Sources:** Kim-Anderson creep law: from memory

*Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled.*
