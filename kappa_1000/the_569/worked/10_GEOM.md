# Geometry, analysis, topology: the short workings

26 routes. What each one claims in full: [list](../../list/10_GEOM.md). What the words mean, how far this can be trusted, and what came out of all 569: [front page](../README.md). kappa "granted" is the number that would follow if the broken step were let through; it predicts nothing.

### 481. Largest body that hides no trapped surface (GEOM-003): DEAD

Schoen and Yau: where the energy density, as curvature, is at least Lambda, a region whose tube radius exceeds pi sqrt(3/(2 Lambda)) holds a trapped surface. With Lambda = 3 H_L^2/c^2 that is pi c/(sqrt 2 H_L) = 2.22 c/H_L. Setting c^2/a0 below it gives a0 at least (sqrt 2/pi) c H_L, that is kappa at least sqrt(16/(3 pi)). The sharper band width, 2 pi c/(3 H_L), gives sqrt(6/pi). Both are one-sided limits; equality is chosen by hand. The step before them fails too. c^2/a0 is a length made of constants, not the width of any calm region. Halos are smaller by a factor of ten thousand and stay untrapped for any a0, so the theorem never touches them. Only a calm region really c^2/a0 across would be limited, and none is claimed to exist. The push energy is positive, so it would shift the floor a little and closes nothing. In flat slices de Sitter space itself has trapped surfaces beyond its horizon without harm.

- **Breaks at:** Step 3: c^2/a0 is not the width of any calm region, so 'calm charge must stay untrapped' puts no limit on it; real halos meet the condition for every a0. *(true for every a0)*
- **kappa, granted:** `sqrt(16/(3*pi))` = 1.3 canonical / 1.08 alt
- **Other readings:** sharp band width 2 pi/3 for curvature 6 H_L^2/c^2 in place of the first tube radius: `sqrt(6/pi)` = 1.38 canonical / 1.14 alt
- **Nearest repair:** As a true statement one has only: no untrapped calm region is wider than 2.22 c/H_L, whatever a0 is.
- **Rests on:** That a calm region of width c^2/a0 exists and just fills the bound.
- **Sources:** Schoen-Yau tube radius sqrt(3/(2 Lambda)) pi as given in the row, band width 2 pi/n: from memory
- **Second worker:** DEAD. That calm charge must stay untrapped does not limit c^2/a0, because c^2/a0 is not the size of any region filled with calm charge; small halos are untrapped whatever a0 is. kappa `sqrt(8*pi/3)*sqrt(2)/pi` = 1.3 canonical / 1.08 alt.

### 482. Push as the field that stops a soap bubble (GEOM-004): DEAD

On a slice of space at rest filled with vacuum the scalar curvature is 2 Lambda. The band theorem in three dimensions uses (3/2) h^2 + 2 Lambda - 2 |dh| > 0. The equality case is h' = -(Lambda + (3/4) h^2), so h = -sqrt(4 Lambda/3) tan(sqrt(3 Lambda/4) x), and bands are narrower than 2 pi/sqrt(3 Lambda). But h is a function the geometer is free to choose in order to find a surface. The theorem limits the width of a band, not the size of h, and a tangent runs through all values: none is special. Nor is mean curvature the pull. The pull is the slope of the clock rate; a round shell has mean curvature 2/r even where nothing pulls. If one insists, the only scale in the solution is h = sqrt(4 Lambda/3) = 2 H_L/c, which with h = pull/c^2 gives a0 = 2 c H_L and kappa = 2 sqrt(8 pi/3).

- **Breaks at:** The identification of h with pull/c^2 is false (mean curvature is not the slope of the clock rate), and the theorem limits band widths for a chosen h; it does not select a value of h. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `2*sqrt(8*pi/3)` = 5.79 canonical / 4.78 alt
- **Other readings:** least slope Lambda of h times the horizon radius: `3*sqrt(8*pi/3)` = 8.68 canonical / 7.18 alt
- **Nearest repair:** None: the Riccati solution takes every value of h, so no pull is marked.
- **Rests on:** That mean curvature of a shell is a pull.
- **Sources:** Gromov band estimate and mu-bubble inequality: from memory

### 485. A well that holds exactly no bound state (GEOM-009): DEAD

The route wants a0 to be the largest push whose well still binds no wave of the calm field. So write the energy of a small disturbance of calm charge at rest. The push gives W = (a0^2/(4 pi G)) (-ln(1-D) - D); the charge's own gravity takes away a0^2 D^2/(8 pi G). What is left is (a0^2/(4 pi G)) (D^3/3 + ...). Its second derivative along the flux is 1/(1-D)^2 - 1, and across it D/(1-D). Neither is negative for any load between 0 and 1, and ordinary matter adds only a term of first order, which has no curvature. The operator is therefore positive round every body and for every a0: there is no well, so 'no bound state' is always met and picks nothing. If a well is granted with depth a0/(R c^2) and width R = c^2/a0, depth times width squared is 1 whatever a0 is, below the pi^2/4 needed to bind, and an expansion threshold makes binding harder still. No number comes out.

- **Breaks at:** Step 1-2: the push makes no well. The second variation of push energy less self-gravity is 1/(1-D)^2 - 1 along and D/(1-D) across the flux, never negative, so nothing binds for any a0. *(true for every a0)*
- **Nearest repair:** None: even a granted well of depth a0/(R c^2) and width c^2/a0 has a strength free of a0 and too weak to bind.
- **Rests on:** That the linearised push has a negative region at all.
- **Sources:** Zero-energy binding condition of a square well, V R^2 = pi^2/4: from memory

### 486. Only the round sphere carries this static clock (GEOM-011): DEAD

For a static space with clock rate V, Einstein's equations without trace read V Ric0 = (second derivatives of V)0 + (8 pi G/c^4) V T0, where 0 marks the trace-free part. In de Sitter space all three vanish. The row keeps (second derivatives of V)0 = 0 when the push is on. By Obata's theorem a complete space with such a function V is the round sphere, and there Ric0 = 0. Then T0 = 0 as well. For a push field T0 is made of E times P, along the field against across it, and vanishes only for E = 0. So the demand does not tie the push to the curvature; it forbids the push, just the case the row names. If one stays local and lets space deviate from the sphere, the equation only says Ric0 = (8 pi G/c^4) T0, which some space satisfies for any field and any a0. Lambda has only trace, so it never enters the trace-free equation.

- **Breaks at:** 'This links the slope of the push to Lambda/3' is false: Lambda is pure trace and is absent from the trace-free equation, and Obata's theorem then forces the round sphere and a push of zero. *(the theorem or formula is false or does not apply)*
- **Nearest repair:** None: asked locally, the condition is met by every field; asked globally, only by zero push.
- **Rests on:** That a trace-free condition can contain the cosmological constant.
- **Sources:** Obata's theorem, static Einstein equations: from memory

### 488. Curved vacuum admits monopoles only above a flux (GEOM-013): DEAD

The monopole equations on a four-space with positive curvature s allow a spinor only if the self-dual part of the background flux is large. The standard identity gives the least size |F+| = s/(2 sqrt 2). With s = 4 Lambda this is sqrt(2) Lambda; on a product of two spheres, each of curvature Lambda, the flux through each sphere is Lambda per area, 4 pi in all. A flux is one over a length squared, a pull over c^2 one over a length. Reading the flux as (a0/c^2)^2 = Lambda gives a0 = sqrt(3) c H_L. The chain breaks earlier. Euclidean de Sitter space is the four-sphere, and a four-sphere has no harmonic self-dual flux at all, so there is no background to raise to a threshold. The theorem gives only a lower limit below which nothing exists; it promises no solution above it. And the push is a density flow of charge, coupled to no spinor, so the conversion from flux to pull is a free choice.

- **Breaks at:** Step 2-3: the four-sphere has second Betti number zero, so no harmonic self-dual background exists, and the inequality only excludes solutions below a size, it does not supply one at the threshold. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(8*pi)` = 5.01 canonical / 4.14 alt
- **Other readings:** size |F+| = sqrt(2) Lambda itself read as (a0/c^2)^2: `sqrt(8*pi*sqrt(2))` = 5.96 canonical / 4.93 alt
- **Large number:** cancels: 4 pi, the flux through each sphere of radius 1/sqrt(Lambda) at the threshold; only the flux per area, Lambda, enters
- **Nearest repair:** On a product of two spheres a threshold exists, but that is not the vacuum's space and the conversion of flux to pull stays free.
- **Rests on:** That the push is a gauge flux felt by a spinor with a known charge.
- **Sources:** Weitzenboeck identity for the Seiberg-Witten equations and the vanishing for positive scalar curvature: from memory

### 489. Gravity with the background built in (GEOM-015): DEAD

In Monge-Ampere gravity det(1 + D^2 Phi) = density/mean density, and the pull is 4 pi G rho_mean times the shift. For a point mass M in an even background the solution is q^3 = r^3 + R_c^3 with (4 pi/3) rho_mean R_c^3 = M. The pull 4 pi G rho_mean (q - r) is Newton's far out and stays bounded at the centre, at 4 pi G rho_mean R_c. With 4 pi G rho_mean replaced by 8 pi G rho_DE = 3 H_L^2 this is 3 H_L^2 R_c, and R_c = (GM/H_L^2)^(1/3) grows with the cube root of the mass. So the bounded pull differs from body to body, and it bounds the strong pulls near a body, where Newton is well tested, while leaving Newton far out: the reverse of the law wanted. Choosing the mass whose own horizon 2GM/c^2 equals R_c gives R_c = c/(sqrt 2 H_L), pull 3 c H_L/sqrt 2, kappa = sqrt(12 pi).

- **Breaks at:** 'That bounded pull is a0' is false: it is 3 H_L^2 (GM/H_L^2)^(1/3), different for each mass. It also weakens strong pulls, not strengthens weak ones. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `sqrt(12*pi)` = 6.14 canonical / 5.07 alt
- **Other readings:** core radius equal to the cosmic horizon c/H_L: `sqrt(24*pi)` = 8.68 canonical / 7.18 alt
- **Nearest repair:** None: choosing one mass is a choice, and galaxies of all other masses would then have other values.
- **Rests on:** That one mass is singled out.
- **Sources:** Monge-Ampere gravity: from memory; radial solution derived here

### 491. Reach of a curved space with a bounded push (GEOM-017): DEAD

If curvature plus the bending of a potential is at least Lambda, and the potential's slope is at most k, the diameter is at most about pi/sqrt(Lambda) + 2k/Lambda, as the row quotes it. This is an upper limit, valid for every k: a larger a0 only makes the limit weaker. The two terms are equal at k = pi sqrt(Lambda)/2. With k = a0/c^2 and Lambda = 3 H_L^2/c^2 this gives a0 = (pi sqrt 3/2) c H_L and kappa = pi sqrt(2 pi). Does something happen there? The extremal spaces are one-dimensional profiles sin^(n-1) times exp(k r), with a kink where the slope changes sign; they vary smoothly with k, and no change of type occurs at that value or any other. So the equality is a demand added by hand. A constant counts in Lambda in full, as the row says, but no equation relates it to k.

- **Breaks at:** 'The push can hold only while its term does not exceed the curvature term' does not follow: the theorem is an upper limit on a diameter that holds for every slope k, and nothing changes at equality. *(true for every a0)*
- **kappa, granted:** `pi*sqrt(2*pi)` = 7.87 canonical / 6.51 alt
- **Other readings:** first term with the exact factor for three dimensions, pi sqrt(2/Lambda): `pi*sqrt(6)/2*sqrt(8*pi/3)` = 11.1 canonical / 9.2 alt
- **Nearest repair:** None: the sharp limit is smooth in k, so it marks no value.
- **Rests on:** That two terms of an upper limit must be equal.
- **Sources:** Wei-Wylie type diameter bound: from memory; a search confirmed the setting but not the constants, so the row's form was used

### 492. Collapse needs contraction faster than the vacuum's (GEOM-018): DEAD

The theorem says that space contracting everywhere faster than 3 H_L must end in a singularity, so the push should hold contraction below that. Take a ball of mass M. Falling from rest at infinity it has v^2 = 2GM/r + H_L^2 r^2, so v/r is above H_L at every radius from the start; the push would have to act before the fall begins. The nearest workable case is a ball released at the radius R0 where gravity and expansion balance, G M = H_L^2 R0^3, against a steady push a. Requiring v = H_L r at r = 2GM/c^2 gives, with x = H_L R0/c and r = 2 x^2 R0, a/(c H_L) = (1 - 3x^2)/(2x (1 - 2x^2)). It depends on the mass: thousands for a galaxy, and zero for the largest black hole that fits into the vacuum's horizon. Also the push has no greatest strength in the law, so there is no 'slowest safe push' common to all bodies.

- **Breaks at:** Step 3: there is no single slowest safe push. The least push is about c^2/(2 R0) with R0^3 = GM/H_L^2, so it hangs on the mass of the body. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `sqrt(8*pi/3)*(1 - 3*x**2)/(2*x*(1 - 2*x**2))`: 1.45e+04 to 1.45 canonical / 1.2e+04 to 1.2 alt for x from 0.0001 to 0.5; x is balance radius of the falling body in units of c/H_L, that is its mass; 0.0001 for galaxies, at most 1/sqrt(3)
- **Nearest repair:** None: the vacuum threshold is common to all bodies, but the fall that must be held back grows with compactness and not with a0.
- **Rests on:** That one push must save every body.
- **Sources:** Contraction threshold 3/horizon length of the singularity theorem with positive Lambda: from memory

### 493. Least complexity of a shrinking surface (GEOM-019): DEAD

The Gaussian entropy of the round sphere is 4/e, that of the cylinder sqrt(2 pi/e); both are right, and they rank shapes that shrink. The row needs a sphere that stands still in growing space. A sheet with tension s has energy 4 pi s r^2 sqrt(1 - H_L^2 r^2/c^2) in the static patch; it is stationary at r = sqrt(2/3) c/H_L. The pull of expansion there is H_L^2 r = sqrt(2/3) c H_L, so kappa = sqrt(2/3) sqrt(8 pi/3), if one calls this pull a0. But that point is the maximum of the energy: a slightly smaller sphere collapses, a slightly larger one is carried off, in about the time 1/H_L. So no such sheet lasts. Also the tension, the one place where a0 enters, drops out of the radius, and the entropy is a ratio of areas that says nothing about energy per volume.

- **Breaks at:** The static sphere does not last: it sits at the maximum of 4 pi s r^2 sqrt(1 - H_L^2 r^2/c^2). In addition the tension with a0 in it cancels from the radius. *(does not last while space grows)*
- **kappa, granted:** `sqrt(2/3)*sqrt(8*pi/3)` = 2.36 canonical / 1.95 alt
- **Other readings:** pull as felt by an observer resting on the sheet: `sqrt(2)*sqrt(8*pi/3)` = 4.09 canonical / 3.38 alt; sheet energy per ball volume times 4/e set equal to rho_DE c^2, tension a0 c^2/(4 pi G): `exp(1)*sqrt(2/3)/8*sqrt(8*pi/3)` = 0.803 canonical / 0.664 alt
- **Nearest repair:** None: a sphere held by something else would bring in that something's scale.
- **Rests on:** That a closed sheet can stand still against expansion.
- **Sources:** Colding-Minicozzi entropies 4/e and sqrt(2 pi/e): from memory

### 494. Mountain pass between calm and loose (GEOM-022): DEAD

A mountain pass needs two valleys. The static energy of calm charge is the push energy less its own gravity, (a0^2/(4 pi G)) (-ln(1-D) - D - D^2/2) per volume, plus a term of first order from ordinary matter and from the vacuum's repulsion. Its second derivative is 1/(1-D)^2 - 1 along the flux and D/(1-D) across it, both positive for every load. The energy is therefore a single bowl: exactly one resting state for given matter, and no second valley and no pass between two. The loose state is a separate branch, reached by a letting-go rule put in by hand, and it is not a resting state, since loose charge only falls. So the ball at unstable balance that was to be worked out does not exist, and no pass energy can be compared with rho_DE c^2. Even if it did, a state on a pass rolls off and could not hold a lasting vacuum. No honest number follows.

- **Breaks at:** Step 1: the static energy is convex for every load, so it has one valley only; the pass theorem needs two separated ones. *(the theorem or formula is false or does not apply; only in the calm-charge picture)*
- **Nearest repair:** Adding a second branch for loose charge makes a pass, but its height is then the letting-go load, which is put in by hand.
- **Rests on:** That calm and empty are two valleys of one energy.
- **Sources:** Mountain pass theorem: from memory

### 498. Two sides of an edge share one budget (GEOM-039): DEAD

For two functions that solve a linear equation on either side of an edge where both vanish, the product of their mean squared slopes over a ball never falls as the ball grows. The route sets the value at the edge equal to the value at the horizon: (let-go pull) times a0 = (c H_L)^2. With let-go pull x a0 this gives a0 = c H_L/sqrt(x). The deep part of the law has an energy with the third power of the slope and an equation of its own; the proof uses the linear equation, and no such growing product is known here. The potentials of push and pull do not vanish on the rim and are not two separate fields: the pull runs through the edge. And even in the linear case the rule is an inequality; equality needs both fields to be exact straight slopes all the way out to the horizon, which a halo's are not. Finally x is put into the theory by hand.

- **Breaks at:** Step 3: the growing product belongs to linear equations with both fields zero on the edge, and gives an inequality; here the equation is not linear, the fields do not vanish there, and equality would need straight slopes out to the horizon. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(8*pi/3)/sqrt(x)`: 12.9 to 2.89 canonical / 10.7 to 2.39 alt for x from 0.05 to 1; x is pull at which calm charge lets go in units of a0, put in by hand; about 0.05 to 1
- **Nearest repair:** For a linear pair one gets only let-go pull times a0 not above the horizon value, a one-sided limit with the let-go load still free.
- **Rests on:** Equality of the product at the edge and at the horizon.
- **Sources:** Alt-Caffarelli-Friedman monotonicity and the Friedland-Hayman inequality: from memory

### 502. Volume that remains after subtracting the edge (GEOM-043): DEAD

The finite part of an endless volume is to be stationary, with the push bending the edge of a calm ball. For an empty four-dimensional space obeying Einstein's equation with Lambda, the finite part is a whole-number property of the shape of space (4 pi^2/3 times the Euler number, up to a Weyl term), so varying it gives nothing. What remains when a ball is cut out is the plain volume next to its surface: moving the edge by a little gives rho_DE c^2 dV = sigma dA, so the bending 2/r equals rho_DE c^2/sigma, the soap-bubble law. This holds for any sigma and any radius. To reach a0 one must choose the radius c^2/a0 and an edge energy sigma = x a0 c^2/(4 pi G); then rho_DE c^2 = 2x a0^2/(4 pi G) and kappa = sqrt(2 pi/x). Neither choice follows from the finite volume: the law has a smooth push without an edge layer of known thickness, and other radii are just as stationary.

- **Breaks at:** Step 2: the finite part of the volume of an even-dimensional Einstein space is topological and gives no condition; the cut ball then obeys only the soap-bubble law, which holds for every a0. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(2*pi/x)`: 7.93 to 1.45 canonical / 6.55 to 1.2 alt for x from 0.1 to 3; x is thickness of the edge layer in units of c^2/a0, times the energy factor of the push there; nothing fixes it, about 0.1 to 3
- **Large number:** cancels: 4 pi^2/3 = 13.2, the finite volume per unit of Euler number; its variation is zero
- **Nearest repair:** The nearest true statement is the soap-bubble law 2/r = rho_DE c^2/sigma, which leaves both radius and edge energy free.
- **Rests on:** That the finite volume carries a stationarity condition of its own.
- **Sources:** Renormalised volume of a four-dimensional Einstein space, 4 pi^2/3 times the Euler number less a Weyl term: from memory

### 503. Critical growth helped by just enough linear term (GEOM-046): DEAD

In a three-dimensional ball the equation -Lap u = lam u + u^5 has a positive solution only if lam is above a threshold. On a ball of angle t in the unit three-sphere the threshold is 1 + lam = pi^2/(4 t^2). The route calls the vacuum the linear term and matter's push the critical one. Einstein's constraint for a moment at rest says otherwise: -8 Lap u + R0 u = 2 Lambda u^5 + matter. Lambda stands with the fifth power, the critical term; the linear term is the curvature of the background chosen. On the three-sphere lam = -3/4, and the threshold becomes t = pi, the whole sphere; no smaller ball reaches it. If the sign were turned, lam = +3/4, then t = pi/sqrt 7, and with ball radius c^2/a0 on a sphere of radius c/H_L one gets a0 = (sqrt 7/pi) c H_L. In flat space the same wrong sign gives (sqrt 3/pi) c H_L. The ball radius was itself a choice.

- **Breaks at:** Step 2: in the constraint -8 Lap u + R0 u = 2 Lambda u^5 the vacuum is the critical term and not the linear one; with the true linear term -3/4 the threshold ball is the whole sphere. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `(sqrt(7)/pi)*sqrt(8*pi/3)` = 2.44 canonical / 2.01 alt
- **Other readings:** flat ball, linear term Lambda/4 with the granted sign: `sqrt(8/pi)` = 1.6 canonical / 1.32 alt
- **Nearest repair:** With the right roles the threshold radius is pi, the full three-sphere, which holds without any a0.
- **Rests on:** That Lambda is the linear term of the conformal equation.
- **Sources:** Thresholds of Brezis-Nirenberg and Bandle-Benguria: from memory, rederived from the point where the regular part of the Green function vanishes

### 505. Lengths that drift when carried around (GEOM-048): DEAD

In an Einstein-Weyl space lengths drift by a one-form w when carried round. On a closed space, in the natural gauge, w is a symmetry of the space. On a squashed three-sphere with fibre length e the curvature is 2e^2 along the fibre and 4 - 2e^2 across, and the equation holds with |w|^2 = 4(1 - e^2) and curvature constant 2e^2. So drift squared over the constant is 2(1 - e^2)/e^2: anything from zero (round) to infinity (very squashed). Taking the constant as 2 H_L^2/c^2 and |w| = a0/c^2 gives a0 = 2 c H_L sqrt(1 - x^2)/x. Thus the family fixes nothing. The identification fails too. A pull at rest is the slope of a potential, so pull over c^2 is an exact form and can be scaled away. A symmetry that is also a slope on a closed simply connected space must vanish, since the potential has a highest point and the symmetry has constant length. The drift of these spaces swirls round and is no pull.

- **Breaks at:** Step 1: the pull at rest is the slope of a potential, whereas the drift one-form on a closed Einstein-Weyl sphere is a swirling symmetry of constant length; a slope that is such a symmetry is zero. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(8*pi/3)*2*sqrt(1-x**2)/x`: 116 to 0 canonical / 95.6 to 0 alt for x from 0.05 to 1; x is squash of the three-sphere, fibre length over the round one, anywhere from 0 to 1
- **Nearest repair:** On circle times sphere the drift can be curl-free and equals the curvature exactly, but there the curvature constant is zero and Lambda has gone.
- **Rests on:** That a pull can be the drift form of a closed Einstein-Weyl space.
- **Sources:** Einstein-Weyl equation with symmetric drift, Ric + w w - |w|^2 g = const g, and Berger sphere curvatures: from memory, solution checked by algebra
- **Second worker:** DEAD. On the Einstein-Weyl spheres the ordinary curvature never vanishes (it stays between 6 and 8), so the condition that picks the largest drift is never met; and the drift has swirl, which a static pull has not. kappa `sqrt(3)*sqrt(8*pi/3)` = 5.01 canonical / 4.14 alt.

### 506. Border response of a ball without inner push (GEOM-049): DEAD

In a flat ball the critical catenoid has t tanh t = 1, t = 1.19968, and neck radius 0.4605 of the ball. In the static patch the sheet's energy is weighted with the clock rate; a program that follows the sheet from neck to horizon finds that it meets the horizon at a right angle for neck radius 0.57735 c/H_L, that is 1/sqrt 3 to five digits. The shape does not contain the tension: it is a common factor. So the tension a0 c^2/(2 pi G) stays arbitrary. The pull of such a sheet on its surroundings is 2 pi G times its surface density, which is a0 by the way the tension was written, for every a0. To link it to the horizon one must declare the cosmic pull at the neck, H_L^2 r = c H_L/sqrt 3, to be a0. This gives kappa = sqrt(8 pi/9), but nothing demands it. The sheet is also unstable, so it would not stay.

- **Breaks at:** 'Neck pull is a0' is no condition: the tension is a common factor and drops out of the sheet's shape, and the sheet's own pull is a0 by definition for every a0. *(true for every a0)*
- **kappa, granted:** `sqrt(8*pi/9)` = 1.67 canonical / 1.38 alt
- **Other readings:** pull felt by an observer at rest at the neck, c H_L/sqrt 2: `sqrt(4*pi/3)` = 2.05 canonical / 1.69 alt; flat-ball catenoid: `0.460485*sqrt(8*pi/3)` = 1.33 canonical / 1.1 alt
- **Nearest repair:** With the sheet's own weight in Einstein's equations a0 would enter the shape, but as a free ratio a0/(c H_L), again a family.
- **Rests on:** That the cosmic pull at the neck must equal the sheet's own pull.
- **Sources:** critical catenoid and its index 4: from memory; static-patch neck computed here

### 508. Expansion forgets everything unless the push is strong (GEOM-056): DEAD

Take space growing at rate A along a uniform flux P and at rate B across it. The energy is W and the stress along the flux -W, across it D E a0^2/(4 pi G) - W. The latter exceeds W at every load, since D^2/(1-D) + 2 ln(1-D) + 2D = D^3/3 + ... is positive, so the theorem's energy condition does fail, as the route hopes. Lasting hair is another matter. Flux is conserved through a carried-along area, so |P| falls as that area grows, at the rate 2B. A steady state with P not zero needs B = 0. But Einstein's equation reads B^2 + 2AB = 8 pi G (rho_DE + W/c^2), a positive number, which B = 0 cannot meet. Thus there is no lopsided steady expansion for any a0. The round one is the only end state, at every load; the push fades like the inverse square of the scale and the shear with it. So there is no limit and no number.

- **Breaks at:** Step 2: no lopsided expansion lasts. Uniform flux thins at rate 2B, so a steady one needs B = 0, which contradicts B^2 + 2AB = 8 pi G (rho_DE + W/c^2) > 0. *(does not last while space grows)*
- **Nearest repair:** Lasting hair is known when a rolling field feeds the flux; here nothing feeds it, so there is no nearby version.
- **Rests on:** That a uniform push can outlast expansion.
- **Sources:** Einstein's constraint for an axially lopsided expansion: from memory

### 509. Fewer calm patches than waves (GEOM-058): DEAD

Pleijel: a wave of high order n has at most the share 9/(2 pi^2) = 0.456 of n patches in three dimensions. The number of patches of radius R per volume is 3/(4 pi R^3); the number of waves below wave number k is k^3/(6 pi^2). Their ratio is (9 pi/2)/(kR)^3. If k is the patch's own lowest value pi/R, the ratio is 0.456 and R, hence a0, has dropped out. To keep a0 one must take k from expansion, k = 1.5 H_L/c, and equate the ratio with the filled share 1 - x, where x is the vacuum's share of energy. With R = c^2/a0 that gives a0 = 1.5 c H_L (2(1-x)/(9 pi))^(1/3). But the vacuum's share is not a constant: it was near nothing early on and tends to one, where a0 would go to zero. The share 0.456 is moreover an upper limit for high waves which real waves do not reach, and a share of volume is not a share of energy.

- **Breaks at:** Step 4: a fixed count of patches is set equal to the vacuum's share of the energy, which changes with cosmic time and tends to 1; in space with vacuum alone it gives a0 = 0. *(does not last while space grows)*
- **kappa, granted:** `sqrt(8*pi/3)*1.5*(2*(1-x)/(9*pi))**(1/3)`: 1.8 to 0 canonical / 1.48 to 0 alt for x from 0 to 1; x is the vacuum's share of all energy, which runs from 0 to 1 as space grows
- **Large number:** comes in: 9 pi/2 = 14.1, from the volume of the unit ball squared against (2 pi)^3 in the wave count; enters as a cube root
- **Nearest repair:** Using the patch's own level instead of the expansion level removes the time but also a0: the ratio is 9/(2 pi^2) for every patch size.
- **Rests on:** That a count of nodal patches equals an energy share.
- **Sources:** Pleijel constant (2 pi)^n/(omega_n^2 j^n) for n = 3 with j = pi, and Weyl's count: from memory

### 511. Outward flow of surfaces whose mass never falls (GEOM-061): DEAD

The Hawking mass of a surface, carried outward by the flow, never falls if the energy density is not negative. For a round case write the mass function m(r) = (r/2)(1 - r'^2) in lengths, with the vacuum's part Lambda r^3/6 taken off. Then its growth is dm/dr = 4 pi G r^2 (energy density of matter and push)/c^4. Matter and push energy W are both positive, so m grows for every a0. If one also takes off the push's own part, the integral of 4 pi G r^2 W/c^4, what is left grows with ordinary matter alone, again for every a0. The coefficient of the flux term is indeed unique, but it is just the push's own stiffness: for small loads W = 2 pi G P^2, and the coefficient is 2 pi G whatever a0 is, exactly as for an electric charge. The coefficient of Lambda is fixed separately by Einstein's equation. The two are never set against each other, so no number comes out.

- **Breaks at:** Step 3: the flux coefficient is matched to W alone and the vacuum coefficient to Lambda alone; growth holds for every a0, as it does for any electric charge. *(true for every a0)*
- **Nearest repair:** The true version is a growing mass with both terms taken off, valid for all a0 and all Lambda.
- **Rests on:** That one condition ties the flux term to the vacuum term.
- **Sources:** Monotone Hawking mass under inverse mean curvature flow, with charge and Lambda: from memory; round case worked by algebra

### 514. Hopf flux at the edge of its own stiffness (GEOM-072): DEAD

The Hopf field on a three-sphere of radius L has even size and curl 2/L. The firehose limit is reached when pressure along lines exceeds that across by the line tension. The push field's own stress is -W along and D E a0^2/(4 pi G) - W across: along less across is -D E a0^2/(4 pi G), a tension, at every load, and it grows with load. So the field never loses its stiffness by itself; it needs a medium pressing along the lines, and cold calm charge has none. Nor does expansion make one: growth equal in all directions takes the pressures along and across down alike, by a^-5. So step 3 gives no load. Einstein's equation adds that the averaged stress (2DE a0^2/(4 pi G) - 3W)/3 equals -W only for D = 0, so a stretched field is no vacuum, and its flux thins as a^-2. Leaving the load as x, W(x) = rho_DE c^2 gives kappa = sqrt(4 pi/(-ln(1-x) - x)).

- **Breaks at:** Step 2-3: the push field's stress is a pure tension at every load and even expansion makes no lopsided pressure, so the firehose limit is never met and fixes no load. *(wrong sign, or bends the law the wrong way)*
- **kappa, granted:** `sqrt(4*pi/(-log(1-x)-x))`: 69.9 to 2.48 canonical / 57.8 to 2.05 alt for x from 0.07 to 0.95; x is load of the Hopf field, which no firehose condition fixes; between the hand-set 0.07 and the cap
- **Nearest repair:** None: with a hot medium added, its pressure is a new free quantity, and the averaged stress still is not that of a vacuum.
- **Rests on:** That push lines lose their stiffness at some load below the cap.
- **Sources:** Firehose condition, double-adiabatic scalings and the lowest curl value 2/L: from memory

### 515. Breaking and healing meet at the pass (GEOM-074): DEAD

The work done in a process and in its reverse have equal likelihood where the work equals the difference of free energy between the two end states. The route puts the critical ball, the top of the pass, at that crossing. But the crossing speaks about the difference of the two valleys and never about the height of a pass between them: the height sets how often passages occur, equally in both directions, and cancels from the comparison. So step 2 mixes two different energies. Two more steps fail in the picture used here. Equal traffic needs broken charge to become calm again, which it does not. And the static energy, with second derivatives 1/(1-D)^2 - 1 and D/(1-D), is a single bowl, so there is no critical ball to work out. Joining the two parent routes thus keeps the gap of each. Nothing sets an energy per volume equal to rho_DE c^2, and no honest number follows.

- **Breaks at:** Step 2: forward and backward work cross at the free energy difference of the end states, not at the height of the pass; the barrier cancels from that relation. *(the theorem or formula is false or does not apply)*
- **Nearest repair:** Using the true free energy difference per volume gives rho_DE c^2 = W at a chosen load, and nothing in the crossing selects the load.
- **Rests on:** That the pass height and the free energy difference are the same energy.
- **Sources:** Crooks work relation: from memory

### 516. Unstable rim mixed at the fastest-loss speed (GEOM-075): DEAD

The rim of a calm region is said to be heavy fluid on light vacuum, so it overturns and mixes at one speed. But 'on' matters. At the rim of a halo gravity points inward, towards the charge. The heavy side is therefore the lower side and the empty side the upper one: a stable layer, like water under air. No unstable layer, no convex hull with a mixing speed. Only beyond the radius where the vacuum's repulsion H_L^2 r beats the pull would it turn round, and there nothing is held at all. Grant the instability all the same. Mixing with v^2 = g w and v = H_L w gives a width w = g/H_L^2. Tension a0^2/(4 pi G) of push lines makes the shortest unstable wave a0/(G drho) for g = a0. Setting the two equal gives G drho = H_L^2: a0 has gone from the equation. With drho = rho_DE it would even read 8 pi/3 = 1. So the chain neither starts nor yields kappa.

- **Breaks at:** Step 1: the rim is not unstable. The pull at the rim points towards the heavy side, so heavy lies below light, which is the stable order. *(wrong sign, or bends the law the wrong way)*
- **Nearest repair:** None: granting the instability, both the width a0/H_L^2 and the shortest wave a0/(G drho) are proportional to a0, which cancels.
- **Rests on:** That gravity at the rim points from the charge towards empty space.
- **Sources:** Rayleigh-Taylor growth with line tension, g k drho against 2 k^2 B-tension: from memory
- **Second worker:** DEAD. The balance of mixing speed and H_L h gives a layer thickness h = 4 x A a0/H_L^2 for every a0. It fixes h, not a0. kappa `sqrt(8*pi/3)/(4*x)`: 36.2 to 0.724 canonical / 29.9 to 0.598 alt for x from 0.02 to 1.

### 517. Stopping bubble at the surface that light cannot leave (GEOM-076): DEAD

The equality case of the stopping-bubble rule with R = 6 H_L^2/c^2 obeys h' = (3/4) h^2 + 3 H_L^2/c^2, so h = 2 (H_L/c) tan(3 H_L r/(2c)); it reaches 2 H_L/c at r = pi c/(6 H_L). The flat band behind it has breadth cos^(2/3)(3 H_L r/(2c)), and Einstein's equation with Lambda gives the clock N = sin/cos^(1/3) of the same angle. Then c^2 N'/N = (3/2) c H_L (cot + tan/3), which at 45 degrees is exactly 2 c H_L. This is sound and gives kappa = 2 sqrt(8 pi/3), but for endless flat sheets of vacuum, not for shells round a body. For round shells h = 2 H_L/c means f = (H_L r/c)^2, and with u = H_L r/c the inward pull there is c H_L (1/(2u^2) - 2): minus one with no mass, zero at u = 1/2, plus one at the largest mass with such a shell. So the pull depends on the mass, and nothing of the push enters.

- **Breaks at:** Step 1: the tangent law belongs to flat sheets. For round shells round a body the pull at h = 2 H_L/c is c H_L (1/(2u^2) - 2), which runs with the mass of the body. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `2*sqrt(8*pi/3)` = 5.79 canonical / 4.78 alt
- **Other readings:** round shell in empty de Sitter space, size of the pull, which points outward: `sqrt(8*pi/3)` = 2.89 canonical / 2.39 alt
- **Nearest repair:** For round shells only the massless case is free of a mass; it gives c H_L pointing outward, an expansion effect without any calm charge.
- **Rests on:** That a flat-sheet solution may stand for shells round a body, and its pull be called a0.
- **Sources:** Warped-band equality case of the mu-bubble inequality: from memory, checked by algebra

### 519. Hamilton's constant joins slope and curvature (GEOM-078): DEAD

Hamilton's identity: if Ric + (second slopes of f) = Lambda g, then R + |grad f|^2 - 2 Lambda f is the same everywhere. Between the centre, slope zero, and the horizon this gives |grad f|^2 = 2 Lambda x when the curvature R is equal at both ends, x being the change of f. With the slope a0/c^2 and Lambda = 3 H_L^2/c^2, a0 = sqrt(6x) c H_L. The flat solution f = Lambda r^2/2 has x = 3/2 at the horizon, slope 3 H_L/c. So the slope hangs on x. Worse, space with calm charge does not solve this equation. For weak pull its time part says that the density beside the vacuum is of order (grad Phi . grad f)/(4 pi G), with f = Phi/c^2 about g^2/(4 pi G c^2). The law asks for about g/(4 pi G r) in the deep part, larger by c^2/(g r), roughly a million in a galaxy, and it holds a0, which the soliton equation does not.

- **Breaks at:** Step 2: calm charge does not solve the soliton equation. Its source would be about g^2/(4 pi G c^2), while the law needs about g/(4 pi G r), a million times more in a galaxy and of another form. *(gives another law of galaxies)*
- **kappa, granted:** `sqrt(16*pi*x)`: 5.01 to 8.68 canonical / 4.14 to 7.18 alt for x from 0.5 to 1.5; x is change of the push potential over c^2 between centre and horizon; about 0.5 to 1.5
- **Other readings:** flat (Gaussian) soliton taken to the horizon, change 3/2: `sqrt(24*pi)` = 8.68 canonical / 7.18 alt
- **Nearest repair:** None: the soliton equation has only Lambda in it, so a0 cannot appear in the halo it makes.
- **Rests on:** That form B's stress is the second slope of its own potential.
- **Sources:** Hamilton's identity for gradient Ricci solitons and the Gaussian soliton: from memory

### 523. Faint lumps vanish altogether (GEOM-085): DEAD

A term D0 a0 |grad y|/(4 pi G) in the energy does make the push silent below the load D0: this is the known property of smoothing by total slope. A border across which y steps by c^2 then costs D0 a0 c^2/(4 pi G) per area. Take one patch per horizon ball, area over volume 3 H_L/c: energy per volume 3 D0 a0 c H_L/(4 pi G). In one expansion time an amount of this order must be supplied. Setting it equal to rho_DE c^2 = 3 H_L^2 c^2/(8 pi G) gives a0 = c H_L/(2 D0), kappa = sqrt(8 pi/3)/(2x) with x = D0. Two things fail. Borders thin as space grows, one over the scale factor, so they act like walls, not like a constant; the supply they would need is a flow of energy that must come from somewhere, not an energy that stays. And no body makes a step of c^2: galaxies reach about a millionth of it. D0 itself is set by hand.

- **Breaks at:** 'Upkeep per volume is rho_DE' is false: border energy thins as 1/scale factor, and the upkeep is a rate of supply, not a stored energy that keeps its density. *(does not last while space grows)*
- **kappa, granted:** `sqrt(8*pi/3)/(2*x)`: 145 to 1.45 canonical / 120 to 1.2 alt for x from 0.01 to 1; x is D0, the load below which the push is off, set by hand; between 0.01 and 1
- **Other readings:** each border shared by two patches: `sqrt(8*pi/3)/x`: 289 to 2.89 canonical / 239 to 2.39 alt for x from 0.01 to 1
- **Large number:** chosen: 1/D0, about 14 for the hand-set load 0.07; it divides the result directly
- **Nearest repair:** None: a border network has pressure -2/3 of its energy, not -1, and D0 stays a hand-set number.
- **Rests on:** That a cost per time may be read as a lasting energy per volume.
- **Sources:** Rudin-Osher-Fatemi smoothing: from memory

### 524. Region over which every wave averages to nothing (GEOM-087): DEAD

A wave averages to zero over a ball of the right radius wherever the ball is put. On a closed three-sphere of radius c/H_L the wave of order n averages to zero when the integral of sin((n+1)t) sin t from 0 to t0 vanishes. The lowest wave, n = 1, gives (2/3) sin^3 t0 = 0, so only the entire sphere is deaf to it. The next, n = 2, gives a half sphere, t0 = pi/2. Setting the radius equal to c^2/a0 gives a0 = (2/pi) c H_L. In flat space with wave number H_L/c the radius is 4.4934 c/H_L. But the vacuum does not hold one wave length. Every wave is stretched as space grows, so a ball that is deaf now is shaken a moment later, and waves of all lengths come together; their deaf radii differ, so no radius suits them all. Balls therefore cannot settle at a deaf size. That the radius is c^2/a0 was put in as well.

- **Breaks at:** Step 2-3: the vacuum carries no single lasting wave length. Waves are stretched with space and all lengths are present, so no ball radius is, or stays, deaf. *(does not last while space grows)*
- **kappa, granted:** `(2/pi)*sqrt(8*pi/3)` = 1.84 canonical / 1.52 alt
- **Other readings:** lowest wave n = 1, deaf ball = whole three-sphere: `(1/pi)*sqrt(8*pi/3)` = 0.921 canonical / 0.761 alt; flat space, wave number H_L/c, first root of tan z = z: `sqrt(8*pi/3)/4.493409457909064` = 0.644 canonical / 0.532 alt
- **Nearest repair:** None: one would need a wave length that does not grow with space, and the vacuum offers none.
- **Rests on:** That the vacuum shakes calm charge with one fixed wave length.
- **Sources:** Ball average of a wave in flat space proportional to j1(kR), and its first zero: from memory; three-sphere case derived

### 526. Growing quantity on the levels of the deep law (GEOM-089): DEAD

The deep law div(|grad Phi| grad Phi) = 4 pi G a0 rho is the power-three member of the family, in three dimensions, with a logarithm for potential. Take w with |grad w| = 1/r on round levels and the quantity Q = integral of (bending times |grad w|) over a level. In space with f = 1 - 2m/r - H_L^2 r^2/c^2 one finds Q = 8 pi sqrt f, and along w it changes by 4 pi (2m/r - 2 H_L^2 r^2/c^2). Two things follow. Mass and vacuum terms do not scale alike: one falls as 1/r, the other grows as r^2, so growth fails far out for every mass unless Lambda is taken off. And a0 is not there. The equation outside matter keeps its form when Phi is multiplied by any constant, so the prefactor sqrt(G M a0)/c^2 can be divided out before the geometry is touched; what stays is the pure logarithm. So no ratio a0^2/(c^4 Lambda) can come out.

- **Breaks at:** Step 2-3: at power three the mass term goes as 1/r and the vacuum term as r^2, and the prefactor sqrt(G M a0) drops out because the equation is unchanged when the potential is multiplied by a constant. *(the scale drops out, or depends on a body)*
- **Nearest repair:** With Lambda's own term taken off the quantity grows for all masses and all a0, so it gives no relation.
- **Rests on:** That the logarithm's prefactor takes part in the geometric inequality.
- **Sources:** Monotone quantities on levels of p-harmonic potentials (Agostiniani and others): from memory; power-three round case worked by algebra

*Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled.*
