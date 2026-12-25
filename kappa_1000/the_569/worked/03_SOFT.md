# Soft matter: the short workings

14 routes. What each one claims in full: [list](../../list/03_SOFT.md). What the words mean, how far this can be trusted, and what came out of all 569: [front page](../README.md). kappa "granted" is the number that would follow if the broken step were let through; it predicts nothing.

### 114. Freedericksz threshold in a horizon-wide cell (SOFT-011): DEAD

In a nematic cell of width L the tilt starts when field x sqrt(anisotropy) = (pi/L) sqrt(stiffness). Take stiffness c^4/(8 pi G), and let the pull g act with energy g^2/(8 pi G), so anisotropy 1/(4 pi G). Then g_c = (pi/L) c^2/sqrt(2). With L = 2c/H_L, g_c = pi c H_L/(2 sqrt 2), and kappa = pi sqrt(pi/3). This is a threshold for a pull that fills the whole horizon. A galaxy's pull lives in a region of size R only, and there the tilt must fit into R: the threshold becomes about c^2/R, roughly a million times larger, and different for each galaxy. So no common a0 follows. The cell itself is ill-defined: every point of de Sitter space is the centre of its own horizon, so there is no wall at which the clock is held. The anisotropy that couples pull to tilt was also set by hand.

- **Breaks at:** The threshold scales as c^2/(size of the region where the pull acts); for a galaxy that is its own size, not the horizon, so the threshold differs from body to body. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `pi*sqrt(pi/3)` = 3.21 canonical / 2.66 alt
- **Other readings:** ball of radius c/H_L held at its surface, lowest round mode k = pi H_L/c: `2*pi*sqrt(pi/3)` = 6.43 canonical / 5.31 alt; anisotropy left open: x = 1/sqrt(anisotropy in units of 1/(4 pi G)): `x*pi*sqrt(pi/3)`
- **Large number:** cancels: about 1e6, ratio of horizon to galaxy size, which spoils the threshold; not in the granted number
- **Nearest repair:** None: for a local law the threshold must not know the size of the cell, whereas Freedericksz's always does.
- **Rests on:** That a local pull tilts the clock over the whole horizon at once.
- **Sources:** Freedericksz threshold: from memory

### 118. Broken threads: the edge of necking (SOFT-017): DEAD

A thread of radius R, density d and tension g necks at rate w, with w^2 = (g/(d R^3)) k (1 - k^2) I1(k)/I0(k). The fastest mode, at k = 0.697, has w^2 = 0.11788 g/(d R^3). Ask that it is just outrun: w = H_L. The thread's surface pull is a0 = 2 pi G d R. With tension from the push's edge energy, g = y R a0^2/(4 pi G), this becomes a0 = 2 R H_L^2/(0.11788 y) = 17.0 R H_L^2/y. So a0 grows with the radius of the thread, and no speed c appears anywhere. Only by putting R = x y c/H_L by hand does a0 = 17.0 x c H_L and kappa = 17.0 x sqrt(8 pi/3) follow. Using the density instead of the radius does not help: with d as a fixed multiple of rho_DE both sides are proportional to R, and a0 cancels. Calm charge, which pushes itself apart, has no surface tension.

- **Breaks at:** Marginal necking contains only G, H_L and the thread's radius, no speed c: the pull it gives is proportional to the radius, so it is no universal a0. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `(2/0.11788)*x*sqrt(8*pi/3)`: 0.0491 to 49.1 canonical / 0.0406 to 40.6 alt for x from 0.001 to 1; x is x is the thread radius in units of c/H_L, divided by the edge-thickness share y; below 1, for real threads far below
- **Large number:** comes in: 2/0.11788 = 17.0, from the fastest growth rate of the necking thread (Bessel functions); it multiplies the free radius
- **Nearest repair:** None: fixing the thread's density by rho_DE instead of its radius makes a0 cancel from the condition.
- **Rests on:** That marginal necking singles out one thread radius.
- **Sources:** necking rate of a frictionless thread: from memory; maximum computed in P04.py

### 121. Space drawn out of the charge like coating (SOFT-020): DEAD

The route draws a film of empty space out of calm charge as a plate draws liquid. Matching film to resting edge gives h = 1.3376 Ca^(2/3)/K, where K is the curvature of the resting edge and Ca = viscosity x speed / tension. (Integrating h^3 h''' = 3 Ca (h - h0) here gave the end curvature 0.6430, times 3^(2/3).) With K = a0/c^2 and film thickness c/H_L one gets a0 = 1.3376 x^(2/3) c H_L, so kappa = 1.3376 x^(2/3) sqrt(8 pi/3), x = Ca. This is a real universal number, but it holds only for Ca far below 1, when a wide region of the edge is at rest. Drag at speed c makes Ca of order one, where the formula is not valid and the film thickness depends on the vessel. Also calm charge has no viscosity in this theory, vacuum is not a liquid drawn out of the charge, and Ca would have to be chosen. The thickness c/H_L is a further choice.

- **Breaks at:** The film formula is the limit of vanishing capillary number; the row uses it with drag at speed c, where that number is of order one, and for a fluid that has no viscosity at all. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `1.3376*x**(2/3)*sqrt(8*pi/3)`: 0.0387 to 3.87 canonical / 0.032 to 3.2 alt for x from 0.001 to 1; x is x is the capillary number viscosity x speed / tension of the calm charge; the formula needs x below about 0.01, the row needs about 1
- **Nearest repair:** None: with a small capillary number the formula holds but the number is then the free viscosity of the calm charge.
- **Rests on:** That calm charge has a viscosity, and that the slow-film formula survives at the speed of light.
- **Sources:** film equation h = 0.643 (3 Ca)^(2/3)/K: from memory, constant computed in P04.py

### 123. Yielding that shakes its neighbours (SOFT-024): DEAD

In the Hebraud-Lequeux model cells with stress s yield at s_c, restart at zero and shake the others: diffusion = alpha x yield rate. Flow dies at alpha = s_c^2/2. The chain runs well up to here: a steady state with vanishing drive exists only at the critical coupling, and its frozen stresses form a triangle, p = (1 - |s|/s_c)/s_c, whose variance is s_c^2/6, independent of the start. With s_c = a0 and the push's small-load energy s^2/(8 pi G), rho_DE c^2 = a0^2/(48 pi G), so kappa = sqrt(48 pi). It breaks in two places. Nothing brings the medium to the critical coupling: alpha is a property of the cells, and slow drive at smaller alpha simply gives a finite yield stress with another spread. And empty space holds no stressed calm charge: mean density gives zero flux and W = 0, while what charge there is thins out. The frozen energy sits in the charge, not in the vacuum.

- **Breaks at:** The frozen stress energy belongs to cells of calm charge, which thin out; empty space has zero flux and W = 0, so this energy cannot be rho_DE. Tuning to the critical coupling is also put in by hand. *(empty space does not do what the row needs)*
- **kappa, granted:** `sqrt(48*pi)` = 12.3 canonical / 10.1 alt
- **Other readings:** same triangle in the strength E up to E = 1, with form B's full energy: `sqrt(4*pi/(8*log(2)-11/2))` = 16.7 canonical / 13.8 alt; three-component stress spreading in a ball with yielding at its surface: mean square 3/10 instead of 1/6: `sqrt(80*pi/3)` = 9.15 canonical / 7.56 alt
- **Large number:** comes in: 12 = 2 x 6: 1/6 is the variance of a triangle, 1/2 the elastic energy; gives 48 pi under the root
- **Nearest repair:** None without a medium that fills empty space at constant density; even then coupling, yield point and dimension of the stress must be chosen.
- **Rests on:** That the vacuum energy is the frozen elastic energy of a medium at its critical point.
- **Sources:** Critical coupling 1/2 and start-dependent freezing below it: looked up, arXiv 1611.06681; triangle derived here

### 126. Two temperatures of an ageing vacuum (SOFT-027): DEAD

An ageing system has response = X (fluctuation)/T with X below one, and at some critical points X is universal (1 - 2/d for the large-N model with free, not conserved, dynamics: 1/3 in space). The route reads rho_DE c^2 from fluctuations and the push energy a0^2/(8 pi G) from response: a0^2/(8 pi G) = X rho_DE c^2, so kappa = sqrt(8 pi X). I worked out the linear conserved field with 1/k^2 repulsion. Its settling rate at long waves is proportional to the charge density, thus to a^-3. While space grows exponentially, the summed rate converges and every mode freezes half way. For a frozen mode X = 1/(2 - C), C being its fluctuation in units of the equilibrium value, and C still remembers the start: starting with 0, 0.5, 1, 1.5 gave X = 0.55, 0.71, 1.00, 1.69. So there is no long-time limit that forgets the beginning. Without growth the repulsion makes modes settle at a finite rate, there is no ageing, and X = 1.

- **Breaks at:** In exponentially growing space the settling rate of the conserved charge dies as a^-3, modes freeze, and X keeps the memory of the start instead of reaching a universal long-time value. *(does not last while space grows)*
- **kappa, granted:** `sqrt(8*pi*x)`: 1.59 to 5.01 canonical / 1.31 to 4.14 alt for x from 0.1 to 1; x is x is the response-to-fluctuation ratio X; natural range 0 to 1, depending here on the starting state
- **Other readings:** settled field, X = 1, which is what the repulsion gives without growth: `sqrt(8*pi)` = 5.01 canonical / 4.14 alt; critical large-N value X = 1/3, not conserved, no repulsion: `sqrt(8*pi/3)` = 2.89 canonical / 2.39 alt
- **Nearest repair:** Tuning to a critical point without growth gives X = 1/3 in the large-N model, but that point and the unit between the two energies would be chosen.
- **Rests on:** That the ageing goes on for ever while space grows exponentially.
- **Sources:** X = 1 - 2/d for the critical spherical model: looked up, abstract of arXiv cond-mat/0001264; the frozen-mode ratio derived here

### 134. Stress picked by a front between two flows (SOFT-039): DEAD

The route wants one stress picked by a front that stands still between growing empty space and calm charge. Such a choice exists only if the medium can carry two different states at the same stress, that is, if the curve of stress against strain goes up, down and up again. The law's curve is D = E/(1 + E), which only rises: for each load there is one strength, so there are no two bands and no front. If empty space (tension rho_DE c^2, no push) is put on one side by hand, balance across the front means rho_DE c^2 = P a0 E - W = (a0^2/(4 pi G)) (E - ln(1 + E)). This gives kappa = sqrt(4 pi/(x - ln(1 + x))) with x the strength E at the front, which nothing fixes. Nor is the constant kept out: for the simplest gradient term the front rule is the same as the equal-area rule for energies, and there an added vacuum energy shifts the balance.

- **Breaks at:** A selected stress needs a medium with two states at one stress; the law's curve D = E/(1+E) rises everywhere and has only one, so the theorem about bands does not apply. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(4*pi/(x-log(1+x)))`: 68.5 to 2.79 canonical / 56.6 to 2.31 alt for x from 0.075 to 3; x is x is the strength E of the push at the front in units of a0; natural range from the switch-on load to a few
- **Other readings:** front placed where the push equals a0, E = 1: `sqrt(4*pi/(1-log(2)))` = 6.4 canonical / 5.29 alt
- **Nearest repair:** The cut at small load does make a second branch, but then the front stands wherever that hand-made cut puts it, so nothing is derived.
- **Rests on:** That the law's medium can split into two bands at one and the same stress.

### 135. Stress plateau of chains that break and rejoin (SOFT-040): DEAD

The route treats calm charge as threads that break and rejoin. Their stress has a ceiling that is a pure multiple of the modulus G_m. For stretching along one line the row fears there is no plateau. There is a ceiling: threads of fixed tension carry the stress (15/4) G_m (mean of u_z^2 - u_x^2), which climbs steadily to 15/4 G_m when all lie along the pull. Setting G_m = rho_DE c^2 and the ceiling to a0^2/(8 pi G) gives rho_DE c^2 = (2/15) a0^2/(4 pi G), so kappa = sqrt(30 pi). Two steps fail. The network consists of calm charge, whose rest energy thins as space grows, while rho_DE does not; so 'modulus = rho_DE c^2' can hold at one moment only and is false in the empty space between halos, where there is no thread. And the push has no greatest strength: D stops at 1, but E and the stress P a0 E do not stop.

- **Breaks at:** The rest energy of a network of conserved calm charge falls as space grows and is absent in empty space, so it cannot equal the constant rho_DE c^2. *(does not last while space grows)*
- **kappa, granted:** `sqrt(30*pi)` = 9.71 canonical / 8.02 alt
- **Other readings:** shear instead of stretching, plateau at 0.67 of the modulus: `sqrt(4*pi*2*0.67)` = 4.1 canonical / 3.39 alt
- **Nearest repair:** If new threads were made with new space the modulus could stay constant, but then the charge is not conserved, and the ceiling still has no partner in a push without upper end.
- **Rests on:** That the modulus of the thread network is exactly the vacuum energy density.
- **Sources:** stress of aligned threads (15/4) G: from memory, small-stretch limit checked in P04.py; shear plateau 0.67 G: from memory (searched, not confirmed)

### 140. Cooling by collisions against cooling by growth (SOFT-047): DEAD

Treat cold charge as grains that lose a share zeta of their random energy per collision time. With collision rate w proportional to density x speed, the energy obeys dT/dt = -2 H T - zeta w T. The two coolings are equal when w = 2H/zeta. With a0 = c w this gives a0 = (2/zeta) c H_L. Two things break. First, zeta does not drop out: for y = w/H the exact equation is d ln y/dN = -4 - zeta y/2 (N counts e-folds), which has no resting value, so there is no universal ratio. Second, nothing is frozen at the crossing: afterwards w falls as 1/(scale factor)^4. After one e-fold it is about 55 times smaller, so a0/c would fade while rho_DE stays. A program confirms that any start decays. What does freeze is the number of further collisions, which depends on the start. Granted, kappa = (2/x) sqrt(8 pi/3).

- **Breaks at:** The collision rate is not frozen at the crossing: density falls as 1/a^3 and speed as 1/a, so the rate falls as 1/a^4 and a0/c would vanish with the growth of space. *(does not last while space grows)*
- **kappa, granted:** `(2/x)*sqrt(8*pi/3)`: 116 to 8.27 canonical / 95.7 to 6.83 alt for x from 0.05 to 0.7; x is zeta, share of random energy lost per collision time, set by the restitution of the grains; 0.05 to 0.7
- **Large number:** cancels: e^4 = 54.6, fall of the collision rate per e-fold; it does not enter kappa
- **Nearest repair:** None on de Sitter space: a constant ratio of rate to H exists only for power-law growth slower than time^(1/4), and still contains zeta.
- **Rests on:** That a0/c is a collision rate that survives after the crossing.
- **Sources:** Haff cooling law: from memory
- **Second worker:** DEAD. The bounce number does not drop out (the crossing is at nu = 6H/(1-e^2)), and the crossing is a single moment: nu/H falls at least as the inverse fourth power of the scale factor, with no steady state. kappa `6/x*sqrt(8*pi/3)`: 174 to 17.4 canonical / 144 to 14.4 alt for x from 0.1 to 1.

### 142. Drop that carries all the charge it can (SOFT-050): DEAD

A charged drop splits when its field energy is twice its surface energy: Q^2 = 64 pi^2 e0 g r^3, or in terms of the field at its surface, e0 E^2 = 4 g/r, with g the surface tension. For the push, e0 E^2 becomes a^2/(4 pi G). Let the tension come from vacuum energy in an edge layer, g = rho_DE c^2 l. Then a^2/(4 pi G) = 4 rho_DE c^2 l/r. The radius cancels only if the layer is a fixed share of the drop, l = x r; then kappa = sqrt(16 pi x). But the row says that the push itself sets the thickness. The only length the push has is c^2/a0, the same for all drops, so the surface pull goes as r^(-1/2): lumps of different size would have different a0, against the law. Choosing l = x r is nothing but the wish that r should cancel. And vacuum energy present on both sides of an edge gives no edge tension at all.

- **Breaks at:** With the push's own fixed length as layer thickness the radius does not cancel: the surface pull at the limit falls as radius^(-1/2), so a0 would depend on the size of the lump. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `sqrt(16*pi*x)`: 0.709 to 7.09 canonical / 0.586 to 5.86 alt for x from 0.01 to 1; x is x is the thickness of the edge layer over the radius of the drop, between 0 and 1
- **Other readings:** layer as thick as the drop: `sqrt(16*pi)` = 7.09 canonical / 5.86 alt
- **Nearest repair:** Making the layer a fixed share of the radius removes the size but leaves that share free.
- **Rests on:** That a layer whose thickness is set by the push grows in step with the radius.
- **Sources:** splitting limit Q^2 = 64 pi^2 e0 g r^3: from memory

### 145. Last moments of a breaking thread (SOFT-063): DEAD

The route takes a0 from the way a liquid thread pinches off. The known solution gives the least radius r = X (tension/viscosity) t, with t the time left and X = 0.0304. Set tension/viscosity to c. Then r = X c t. The only pull that can be made of c and r is c^2/r, so the pull at the neck is c/(X t). If the time left is put equal to 1/H_L, a0 = c H_L/X = 32.9 c H_L, and kappa = sqrt(8 pi/3)/X, about 95. The chain breaks at 'the time left'. It runs down to nothing while the neck breaks, so the pull is different at every moment and grows without limit. Nothing in the solution singles out t = 1/H_L. Each halo would also have broken off at its own date and would keep its own a0. In addition a cold fluid without heat or friction has no viscosity, so the speed tension/viscosity has no meaning for it.

- **Breaks at:** The number is attached to the time left before breaking, which runs to zero; a steady a0 needs a fixed time, and putting 1/H_L for it is a choice the solution does not make. *(does not last while space grows)*
- **kappa, granted:** `sqrt(8*pi/3)/0.030426` = 95.1 canonical / 78.6 alt
- **Other readings:** thread so sticky that its inertia does not count (0.0709): `sqrt(8*pi/3)/0.0709` = 40.8 canonical / 33.7 alt
- **Large number:** comes in: 1/0.0304 = 33, the inverse of the critical neck number of the pinch-off equation; it reaches kappa undiluted
- **Nearest repair:** None: every self-similar break-up has the running time left as its only clock, so no steady pull comes out.
- **Rests on:** That the time left before the break may be replaced by the fixed time 1/H_L.
- **Sources:** least radius 0.0304 (tension/viscosity) x time left: looked up, review Theory of Drop Formation, arXiv physics/0111003; 0.0709 for the case without inertia: from memory

### 152. Every charge comes home in one quarter turn (SOFT-070): DEAD

The route joins two facts. In a polymer brush all chains reach the wall in the same time, which forces a parabolic potential. In a harmonic trap the centre of mass moves at the trap rate, whatever the inner forces. In imaginary time the vacuum's repulsion H_L^2 r is a trap with quarter turn pi/(2 H_L). If paths end where the pull H_L^2 r reaches a0, then a0 = x c H_L with x = r H_L/c, and kappa = x sqrt(8 pi/3). The false step is 'every charge'. The theorem protects only the centre of mass of the whole cloud, because inner forces cancel in the sum. A single charge feels the push of the others: outside the centre its pull is not H_L^2 r, so the times are not equal. In real time nothing comes home at all, since r grows as exp(H_L t). And even if equal times are granted, the height r of the brush follows from how many chains are grafted, so x stays free.

- **Breaks at:** The centre-of-mass theorem says nothing about single charges; each of them feels the push of the rest, so they do not share the exact trap time. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `x*sqrt(8*pi/3)`: 0.289 to 2.89 canonical / 0.239 to 2.39 alt for x from 0.1 to 1; x is x is the brush height over the horizon distance c/H_L, between 0 and 1
- **Other readings:** paths end at the horizon: `sqrt(8*pi/3)` = 2.89 canonical / 2.39 alt; height covered at speed c in one quarter turn: `(pi/2)*sqrt(8*pi/3)` = 4.55 canonical / 3.76 alt
- **Nearest repair:** Equal times can be imposed as the brush condition itself, but then the height of the brush (amount of charge) is free and a0 with it.
- **Rests on:** That a theorem about the centre of mass holds for every charge singly.
- **Sources:** brush parabola and the centre-of-mass theorem: from memory

### 155. New cells pumped into a skin without tension (SOFT-073): DEAD

The route repairs a tension-free skin by pumping in one new cell per turn, and takes the work of pumping against the push as rho_DE. Finish it: growth creates volume 3H V per time; at constant cell density n the work per new volume is n times the work per cell. If the field pumped against has strength a0, E = 1, then this work is W(1) = (a0^2/(4 pi G))(ln 2 - 1/2). Granted, kappa = sqrt(4 pi/(ln 2 - 1/2)). The false step is the pump. A Thouless cycle carries a whole charge from one end of the material to the other; it creates none, and it cannot create cells. New cells must be paid in full. Energy conservation says the same: zero tension means zero pressure, so d(rho V) = 0 as space grows, and a skin without tension thins out like matter. Constant density needs pressure -rho c^2, the opposite of no tension. Empty space also has no flux to pump against, W = 0.

- **Breaks at:** A Thouless pump moves conserved charge from one end to the other and creates nothing; new cells cost their full energy, and a medium with zero tension cannot keep constant density while space grows. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(4*pi/(log(2)-1/2))` = 8.07 canonical / 6.67 alt
- **Other readings:** work reckoned as the ordinary field energy a0^2/(8 pi G): `sqrt(8*pi)` = 5.01 canonical / 4.14 alt
- **Nearest repair:** None: constant density needs pressure -rho c^2, which contradicts the tension-free state the route starts from.
- **Rests on:** That a gapped cycle can create cells for nothing but the pumping work.
- **Sources:** Schulman condition, Thouless pump: from memory

### 157. Bending and splaying the lines of time (SOFT-077): DEAD

Take the clock's direction as a director: splay = 3H, bend = acceleration A/c^2. The energy is K1(3H/c)^2/2 + K3 bend^2/2 - g P bend + P^2/(2 chi). Eliminating P gives K3' = K3 - g^2 chi. If K3' is zero, the next order leads, which is indeed the shape of the deep law. But two steps fail. In empty space the clock's lines are straight: bend is zero by sameness of directions. If K3' is negative, a rolled state with bend appears, with energy about -K3'^2/(4 K4), but it picks an axis everywhere; the vacuum would no longer look alike in all directions. And rolling up does not bring the bare K3' back to zero: K3' depends only on fixed constants, while the roll's size adjusts. So the marginal point is not held. Finally a0 sits in the weight of the next-order term and rho_DE in K1; the ratio of the two was put in by hand. No number follows.

- **Breaks at:** Empty space has no bend: a rolled-up clock direction would single out an axis everywhere, and rolling changes the size of the roll, not the bare stiffness, so nothing holds the stiffness at zero. *(empty space does not do what the row needs)*
- **Nearest repair:** Setting the bend stiffness to zero by hand reproduces the deep law's form, but the next-order weight and the splay stiffness are then two free numbers.
- **Rests on:** That roll-up drives the bend stiffness to zero by itself.
- **Sources:** Flexoelectric softening of the bend constant (Meyer, Dozov): from memory

### 159. Slack of space hidden in ripples (SOFT-079): DEAD

Tension irons ripples out of a film; the area gained goes as b ln(1 + E), E being the scaled tension. The route finds the same logarithm in the push. In the film ln(1 + E) is the stretch, and the stored energy is its sum over E: E - ln(1 + E). In the law the load is E/(1 + E), and the energy is ln(1 + E) - E/(1 + E). With the film's relation taken for the load, D = ln(1 + E), galaxies would obey g_N = g - a0 ln(1 + g/a0): the extra pull has no upper end. The logarithm also belongs to two dimensions; the ripple sum in three gives a root of the tension. If slack b is won back at rate c q and used at 3 H_L, q = 3 H_L/(b c); with a0 = c^2 q, a0 = 3 c H_L/x and kappa = (3/x) sqrt(8 pi/3), where the ripple strength x = b is free.

- **Breaks at:** The film's logarithm is a stretch and the law's is part of an energy; a medium with the film's relation gives g_N = g - a0 ln(1 + g/a0), not the measured law. *(gives another law of galaxies)*
- **kappa, granted:** `(3/x)*sqrt(8*pi/3)`: 86.8 to 8.68 canonical / 71.8 to 7.18 alt for x from 0.1 to 1; x is x is the ripple strength b (slack per logarithmic step); natural range 0.1 to 1, far smaller for quantum ripples
- **Nearest repair:** None: a film whose slack followed E/(1+E) would give the law, but that slack would be put in by hand and the ripple strength would stay free.
- **Rests on:** That the logarithm in the film's area is the logarithm in the push's energy.
- **Sources:** area of a rippling film against tension: from memory

*Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled.*
