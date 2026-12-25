# Discrete and algebraic structures: the short workings

26 routes. What each one claims in full: [list](../../list/20_MATH.md). What the words mean, how far this can be trusted, and what came out of all 569: [front page](../README.md). kappa "granted" is the number that would follow if the broken step were let through; it predicts nothing.

### 958. Last unbroken torus of bit orbits (MATH-008): DEAD

The claim: a calm bit crossing the push threshold twice per orbit is kicked, and beyond a critical kick, 0.9716 in the standard map, its last regular orbit breaks. Finish the chain. In a round halo the bit feels gravity, the push a0 E(r), which jumps by about a0 D0 at a fixed radius, and the stretching H^2 r, which does not change with time when only the vacuum stretches. All of these depend on r alone. So the energy v^2/2 + L^2/(2 r^2) + U(r) is conserved, with a kink in U at the threshold. In-and-out motion with conserved energy is regular for every jump. The kick has no clock of its own: it always comes at the same radius and is undone on the way back. The stochasticity parameter is zero, and no last torus ever breaks. If one lets it through as a0 D0 = 0.9716 H^2 r, then a0 still depends on the size r of the halo, with kappa = 0.9716 (x/0.07) sqrt(8 pi/3).

- **Breaks at:** The jump is said to act as a periodic kick that can make orbits chaotic. It sits at a fixed radius in a field that does not change with time, so energy is conserved, the radial motion is regular for every a0, and no torus breaks. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `0.971635*x/0.07*sqrt(8*pi/3)`: 0.00402 to 0.0402 canonical / 0.00332 to 0.0332 alt for x from 0.0001 to 0.001; x is radius of the threshold divided by c/H; for real halos about 0.0001 to 0.001
- **Large number:** chosen: 1/0.07 = 14, the inverse of the hand-set threshold
- **Nearest repair:** Shaking the halo from outside would give a real kicked map, but the shaking strength and the halo size would then set the number.
- **Rests on:** The crossing of the threshold is a kick with its own timing, not a fixed feature of a static field.
- **Sources:** Critical value 0.971635 of the standard map (Greene), from memory

### 959. Universal shape of the first stream crossing (MATH-010): DEAD

The claim: just before a calm stream crosses itself it takes on a universal shape, whose first pole marks where spikes begin, and stretching must stop it before that. The theorem has two branches. If the medium attracts itself, the flow equations are elliptic, and the shape is the special solution of Painleve's first equation, with poles, the first at about 2.38 on the real line. If the medium pushes itself apart, they are hyperbolic, and the shape solves the next, fourth-order equation of that family, which has no pole on the real line. The net self-force of calm charge is a0(E - D) = a0 D^2/(1 - D), a repulsion. So the first pole does not exist here. Besides, the push contains no higher derivative that could serve as dispersion. Letting the pole through does not help: its place is 2.38 times a length made of the stream's slope, density and a dispersion coefficient. The slope can be anything, so the condition can be met by every a0.

- **Breaks at:** The pole belongs to self-attracting (elliptic) flow. Calm charge repels itself on balance, so the flow is hyperbolic, and its universal shape is the pole-free solution of the fourth-order equation, with no first spike. *(the theorem or formula is false or does not apply; only in the calm-charge picture)*
- **Nearest repair:** With a self-attracting medium the pole exists, but its place scales with the initial slope of the stream, so no a0 is picked.
- **Rests on:** The universal crossing shape of a calm stream has a first pole.
- **Sources:** Dubrovin's universality conjecture, elliptic and hyperbolic cases, and first pole near 2.384: from memory
- **Second worker:** DEAD. The push has no derivative terms and therefore does not act as weak dispersion, so the universal crossing shape does not apply to a calm stream.

### 961. Lopsided beginnings with self-dual curvature (MATH-013): DEAD

The claim: a self-dual lopsided Euclidean beginning has a slice of zero bending with a definite squash, and the push must balance that squash. On a slice without bending the magnetic part of the free curvature vanishes, being made from derivatives of the bending. Self-dual means that the electric part equals it up to sign, so it vanishes too. The Gauss equation then makes the slice's own curvature the same in all directions: it is a round sphere, with zero squash. It grows into the round four-sphere and nothing else. So every lopsided member lacks such a slice and has no real expanding continuation. The first reading therefore gives a0 = 0, kappa = 0. The nearest thing is the middle three-axis slice of the round member k = 3. Its bendings are sqrt 3, 0 and -sqrt 3 in units H/c: they add to zero but are not zero. Taking the largest as a pull gives a0 = sqrt 3 c H, but that only describes a slicing.

- **Breaks at:** A lopsided self-dual space with Lambda is said to have a slice of zero bending with a definite squash. Zero bending plus self-duality makes the slice perfectly round, so the squash is zero and only the round four-sphere remains. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `0` = 0 canonical / 0 alt
- **Other readings:** largest bending of the middle three-axis slice of the round member k = 3 read as the pull: `sqrt(3)*sqrt(8*pi/3)` = 5.01 canonical / 4.14 alt
- **Nearest repair:** Giving up self-duality allows squashed slices, but then the squash is a free number.
- **Rests on:** A squashed slice of zero bending exists in the self-dual family.
- **Sources:** Tod-Hitchin family and bendings of the three-axis slices of the four-sphere, from memory; the argument about the slice is worked out here

### 965. Streams that never lose their conserved numbers (MATH-029): DEAD

The claim: planar streams of calm charge obey Benney's chain, and demanding endless conserved numbers fixes a0^2/G against rho_DE. In Benney's chain the force on a bit is the slope of a function of the local density. Here, in planar flow, div P = density above the mean makes P the amount of charge on one side of the bit. The force, gravity -4 pi G P plus push a0 E(P) plus stretching H^2 x, is a function of that amount and not of a density slope. The classification of integrable push laws therefore does not apply. Worse, the planar problem is solvable without any condition. Until sheets cross, the charge on one side of each sheet stays the same. Each sheet then feels a constant force plus H^2 x, and moves as x = A e^(Ht) + B e^(-Ht) - F/H^2. This is exact for every push energy W, every a0 and every rho_DE. A demand of solvability is met by all of them, so it selects no ratio.

- **Breaks at:** The flow is said to be of Benney's form. The push depends on flux, that is on the charge to one side, not on the slope of the local density; the planar flow is then exactly solvable for every W, a0 and H, so nothing is forced. *(the theorem or formula is false or does not apply; only in the calm-charge picture)*
- **Nearest repair:** Demanding solvability of the true planar flow holds, but for every a0, so it gives no number.
- **Rests on:** The planar push is a function of the local density.
- **Sources:** Benney's chain and its reductions (Gibbons and Tsarev), from memory

### 967. A bit's own push on a lattice (MATH-033): DEAD

The claim: a bit's potential at its own place on a cubic lattice, W0 = 0.252731, shifts 1/stiffness by a constant, as the law does in 1/D = 1 + 1/E. The lattice formula is right for a coupling: repeated scattering off one place turns a coupling u into u/(1 + u W0). But there u is a constant of nature, and the answer stays proportional to the field. In the law the strength E is the field itself, and the load levels off as the field grows. In a linear theory fields add, so a self-energy never changes how load answers to strength. Granting it: a0 = 4 pi G m/(W0 l^2) for a bit of charge m and cell l, and the waves' lowest energy per cell is 1.1938 hbar c/l, so rho_DE c^2 = 1.1938 hbar c/l^4. The cell drops out: kappa = (4 pi/(W0 sqrt(1.1938))) sqrt(x), x = G m^2/(hbar c). That is 45.5 for a Planck-mass bit, and hangs on the bit's charge.

- **Breaks at:** The self-energy shifts the inverse of a coupling constant, not of the field strength. A linear field answers in proportion however large its self-energy, so no levelling-off E/(1+E) in the field appears. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `4*pi/(0.252731*sqrt(1.19380))*sqrt(x)`: 0.455 to 45.5 canonical / 0.376 to 37.6 alt for x from 0.0001 to 1; x is the square of the charge of a bit in Planck masses, G m^2/(hbar c); not fixed, any value up to about 1
- **Large number:** comes in: 4 pi/0.2527 = 49.7: the 4 pi of the flux law over the lattice potential at its own place
- **Nearest repair:** A nonlinear term on the lattice could make the load level off, but its strength is then the free number that sets a0.
- **Rests on:** Levelling off in the coupling is the same thing as levelling off in the field.
- **Sources:** Gamma-function form of Watson's integral, from memory

### 969. Four-dimensional lattice theory equal to its dual (MATH-035): DEAD

The claim: a sign theory on a four-dimensional lattice, sitting at its self-dual coupling (1/2) ln(1 + sqrt 2), gives vacuum energy and threshold energy together. Duality gives the average face of the two phases as 1/sqrt 2 = 0.7071. A run on 8^4 cells gives 0.913 (ordered) and 0.501 (disordered), half sum 0.7070, step 0.41. With W at load 0.07 equal to 0.00257 a0^2/(4 pi G), taken as the step, the mean face cost 1 - 0.7071 = 0.2929 gives s = 0.0018, and the cell drops out: kappa is about 83. But the claim that duality forbids a constant is false. Duality says Z(b) = (known factor)(b) x Z(b'). Adding a constant c to every face multiplies Z by exp(-c x faces) and changes neither coupling nor step. Counting a face as 1 - s or as -s is already such a change, and moves kappa from 83 to 53. The mean energy is therefore a convention.

- **Breaks at:** Duality is said to forbid an added constant. A constant per face only multiplies the sum over states by a factor; coupling, dual point and energy step stay as they are. *(nothing forbids an added constant)*
- **kappa, granted:** `sqrt(4*pi*0.4115/((-log(1-0.07)-0.07)*(1-1/sqrt(2))))` = 82.9 canonical / 68.5 alt
- **Other readings:** energy counted as the face itself instead of one minus the face: `sqrt(4*pi*0.4115/((-log(1-0.07)-0.07)/sqrt(2)))` = 53.3 canonical / 44.1 alt
- **Large number:** chosen: about 390 = 1/0.00257, from the push energy at the hand-set threshold load 0.07
- **Nearest repair:** Only the energy step between the phases is free of the constant, and a step alone gives no vacuum energy.
- **Rests on:** The mean energy at the dual point has an absolute meaning.
- **Sources:** Dual coupling (Wegner) and average 1/sqrt 2 at the dual point, from memory; both confirmed by the run
- **Second worker:** DEAD. An added energy per face only multiplies the sum over states by a factor, which duality carries along; it breaks nothing, so the mean energy has no absolute zero. kappa `sqrt(4*pi*0.414/(0.7071*(-log(1-x)-x)))`: 191 to 11.4 canonical / 157 to 9.42 alt for x from 0.02 to 0.3.

### 971. Flux and potential locked at the horizon (MATH-046): DEAD

The claim: at the horizon of empty space flux and potential are locked by the first edge value of a hemisphere. Work it out for the linear field. The hemisphere of a three-sphere of radius c/H has the solution u = (z - sin z cos z)/sin^2 z times a dipole. At the edge u = pi/2 and its slope is 2, so slope/value = (4/pi) H/c. With potential c^2 and the pull at its cap a0 this gives a0 = (4/pi) c H and kappa = 3.69. But regularity asks for something else. Near the horizon a smooth static field can depend on the distance only through its square, since the static time circle shrinks to a point there. Its slope at the edge is therefore zero, for every regular static field. The edge value is put in by hand. Moreover at the cap the strength E is infinite, so no finite potential belongs to it. Empty space, without calm charge, has no flux at all.

- **Breaks at:** Regularity is said to set flux against potential by an edge value of the hemisphere. A regular static field is a smooth function of the squared distance from the horizon, so its flux through the horizon is zero. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `(4/pi)*sqrt(8*pi/3)` = 3.69 canonical / 3.05 alt
- **Other readings:** potential c^2/2, the actual height of the stretching potential at the horizon: `(2/pi)*sqrt(8*pi/3)` = 1.84 canonical / 1.52 alt
- **Nearest repair:** With the true horizon condition, zero slope, a source-free static field is constant and carries no flux: no number.
- **Rests on:** The horizon imposes a ratio of slope to value.

### 972. Sticky dust from random starting motion (MATH-047): DEAD

The claim: dust that sticks on meeting, started with random motion, forms clumps with an exact mass law. Expansion freezes them, and the pull at a clump's edge has one typical value. Expansion does stop the sticking: in growing space the start speeds only carry dust over a finite distance, about v/H. But for the exactly solved start, a random walk of speeds, all matter sits in clumps at once, and the empty share is simply one. The clump law is a power law, many small ones and few large ones, cut off at a largest mass. So there is no one mass and no one edge pull. With surface mass m the pull 2 pi G m goes through all values up to the cut-off. The law of galaxies has the same a0 for all bodies. The cut-off itself follows the start speed v: by dimensions a0 = x c H with x made of v/c, so kappa = x sqrt(8 pi/3). The solved model has no gravity, moreover.

- **Breaks at:** The pull at a clump's edge is said to have one typical value. The exact clump law is a power law in mass, so the edge pull differs from clump to clump, and its upper end follows the starting speed. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `x*sqrt(8*pi/3)`: 2.89e-05 to 0.0289 canonical / 2.39e-05 to 0.0239 alt for x from 1e-05 to 0.01; x is strength of the starting motion over c, times a number of order one; a tiny start is natural
- **Nearest repair:** Taking the largest clump gives a definite pull, but it is proportional to the starting speed, which nothing fixes.
- **Rests on:** All frozen clumps have the same edge pull.
- **Sources:** Mass law of sticky dust with Brownian start speeds (Sinai; Bertoin), from memory

### 974. Averaging over every lattice of flux (MATH-050): DEAD

The claim: averaging over all lattices of flux gives an exact series, whose leading term one gives the vacuum energy, and whose second term gives the stiffness of the push. For n compact fluxes the average is E(y) = y^s + f(s) y^(1-s) + ..., with s = n/2 and f(s) = sqrt(pi) Gamma(s - 1/2) zeta(2s - 1)/(Gamma(s) zeta(2s)). The leading term counts one state, the one with zero flux. It is a count and not an energy: its logarithm is zero. A vacuum energy V multiplies every term, for every lattice, by the same factor exp(-V x volume). Average and ratios stay as they are, so they say nothing about V. Granting that s-number = f gives kappa = sqrt(4 pi/f), with f = 2.74, 1.74, 1.39, 1.20 for n = 3, 4, 5, 6, and 0.86 for n = 10: it would hang on the number of fluxes. The theorem lives on two-dimensional surfaces, moreover, not on four-dimensional space.

- **Breaks at:** The leading term one is said to give the vacuum energy. It counts the zero-flux state; an added vacuum energy multiplies all terms by one common factor and leaves the average and all ratios unchanged. *(nothing forbids an added constant)*
- **kappa, granted:** `sqrt(4*pi/x)`: 3.82 to 2.14 canonical / 3.16 to 1.77 alt for x from 0.86 to 2.74; x is ratio of the two leading terms, fixed by the number n of compact fluxes: 2.74 for n = 3 down to 0.86 for n = 10
- **Nearest repair:** None: only differences of energy between flux states survive the averaging, and these do not contain the vacuum energy.
- **Rests on:** The number one in the averaged series is an energy.
- **Sources:** Siegel-Weil average and constant term of the Eisenstein series, from memory

### 975. Volumes of surface shapes at the largest hole (MATH-051): DEAD

Near the largest hole in a vacuum-filled space the throat between the two horizons is two-dimensional, times a sphere of radius r. Include the push: the throat needs 1/r^2 = 8 pi G (W(D) + V)/c^4. For every load D from zero upwards this has a solution, so charge moves the throat, and with it the edge of the level density, continuously from zero. There is no smallest regular shift except the one made by a single unit of charge, and that is set by the bit's mass, not by a0. The other end, saturated flux D = 1, has W without limit and r = 0, no regular throat. The scale a0 against c H therefore stays open: each ratio goes with its own load. The exact volumes of surfaces enter only through corrections of relative size exp(-S), S being the horizon entropy, about 10^122, hence nothing. And empty space contains no such hole whose levels could matter. The chain ends in a family, without a condition that chooses.

- **Breaks at:** The shift of the level edge by push flux runs continuously from zero for every ratio a0/(c H); no smallest regular shift exists that would pick one, and saturated flux has no regular throat. *(the scale drops out, or depends on a body)*
- **Large number:** cancels: horizon entropy, about 10^122, which suppresses the surface-counting corrections; only the smooth classical part remains
- **Nearest repair:** None: a quantised smallest charge brings in the mass of a bit, a new scale.
- **Rests on:** That a throat with special charge says something about empty space.
- **Sources:** ['sinh level density of two-dimensional gravity: from memory']

### 976. Ground state of a self-pushing wave cloud (MATH-054): DEAD

The claim: calm charge as a wave has one bound ground state, which the vacuum tears apart at a pure ratio a0/(c H). The known theorem is about a wave that attracts itself. Here, what is left of the self-force after gravity and push cancel is a0(E - D) = a0 D^2/(1 - D). Since E is always larger than D, this points outward: the cubic rest does not hold the cloud, it drives it apart. Only the pull of ordinary matter M holds it. When M goes to zero, no bound state is left at all. For small M the cloud is like a hydrogen atom, of size hbar^2/(G M m^2) with m the wave's mass. Stretching tears it when H is about G^2 M^2 m^3/hbar^3. In this limit the condition does not contain a0. It contains the two free masses. Neither the pure number of the self-bound state nor c appears. So the row has the wrong sign at its centre, and no number follows.

- **Breaks at:** The cubic rest is said to hold the cloud together. Its force a0(E - D) = a0 D^2/(1 - D) is outward, because E > D for every load, so there is no self-bound state as ordinary matter goes to zero. *(wrong sign, or bends the law the wrong way; only in the calm-charge picture)*
- **Nearest repair:** Held by ordinary matter alone the cloud has a last bound state, but it depends on M and the wave mass and not on a0.
- **Rests on:** The left-over self-force is attractive.
- **Sources:** Ground state of Choquard's equation (Lieb) needs attraction, from memory

### 978. Leaving through the edge: Milne's constant (MATH-059): DEAD

The claim: calm bits wander through a halo and leave at its edge, whose virtual end lies 0.7104 mean paths outside. Write the half-space problem with mean path L, bit speed v, loss rate H and a constant pull g at the edge. The pure numbers that can be formed are g L/v^2 and H L/v. A solution can only tie these: g = H v f(H L/v). At the edge g is D0 a0, so a0 = c H (v/c) f/D0. This contains the speed of the bits, which differs from halo to halo, from tens to over a thousand km/s, while a0 is the same for all galaxies. So the relation cannot be what sets a0. The picture is wrong as well. The bits meet so rarely that the mean path is far longer than the halo, so there is no wandering layer. And space inside a bound halo does not stretch, so H is not a uniform loss there. The constant 0.7104 only enters f.

- **Breaks at:** The half-space problem is said to relate a0 and H alone. Dimensions force a0 to be proportional to H times the speed of the bits, which differs from halo to halo, whereas a0 is one number. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `x/0.07*sqrt(8*pi/3)`: 0.00413 to 0.165 canonical / 0.00342 to 0.137 alt for x from 0.0001 to 0.004; x is speed of the bits over c, times a function of order one that contains 0.7104
- **Large number:** chosen: 1/0.07 = 14, the inverse of the hand-set threshold
- **Nearest repair:** None: only bits moving at the speed of light would remove the dependence, and those are not a calm charge at rest.
- **Rests on:** An edge layer of wandering bits fixes the pull at the edge without knowing the halo.
- **Sources:** Milne constant 0.7104, from memory
- **Second worker:** DEAD. The half-space solution needs many scatterings in the layer; here the mean path is far longer than the halo and calm charge does not wander, so the constant 0.7104 does not apply.

### 979. Exact warm state of speed-blind meetings (MATH-060): DEAD

The claim: speed-blind meetings give a warm calm gas an exact tail, and loss of the fastest bits against expansion leaves a steady calm share. Take a touch in which each bit takes over the share q of the speed difference. The tail exponent s solves 1 - q^s - (1-q)^s = s q (1-q). Its solution above 2 is s = 3 for every q, since 1 - q^3 - (1-q)^3 = 3q(1-q). So the speed distribution falls as v^-6 in three dimensions, and the 0.15 drops out. Now the balance. Broken charge never becomes calm again, so nothing feeds the calm part. Expansion thins calm and free charge alike and leaves their share alone. The share obeys d(share)/dt = -(leak) x share: it can only fall, and it stops only when the leak dies, because the gas cools. The end value then depends on the starting heat and the meeting rate. No equality between leak and H holds, and a0 appears in none of these equations.

- **Breaks at:** A steady calm share needs a source of calm charge. Loose charge never turns calm, and expansion dilutes both kinds equally, so it cannot balance the leak; the share falls or freezes at a value set by the start. *(does not last while space grows; only in the calm-charge picture)*
- **Nearest repair:** If loose charge could settle again there would be a steady share, but it would hang on breaking speed over meeting rate, both hand-set, and still not contain a0.
- **Rests on:** Expansion balances the loss of calm charge.
- **Sources:** Equation for the tail exponent of speed-blind inelastic gases (Ernst and Brito; Bobylev), rederived for this touch rule from memory

### 980. An exponential operator that fixes its own coupling (MATH-061): DEAD

The claim: the size of the horizon sphere is a Liouville field, whose exponential term is the vacuum energy and whose dual exponential is the push; at b = 1 both strengths are equal. The rule 'dimension (1,1)' fixes the exponent through Q = b + 1/b, but not the strength in front. Shifting the field changes the strength at will, so every vacuum energy is allowed. The dual strength then follows as pi m' g(1/b^2) = (pi m g(b^2))^(1/b^2), with g(x) = Gamma(x)/Gamma(1 - x). At b = 1 g is zero, so the relation degenerates into m' = m. Granting m' = m in the unit a0^2/(4 pi G) gives s = 1 and kappa = sqrt(4 pi) = 3.54. But b is not free. The horizon's degrees of freedom need Q^2 of the order of the horizon's entropy, about 10^122. So b^2 is about 10^-122 and not 1. Finally W grows for large fields as a logarithm of the strength, ln(1 + E), not as an exponential.

- **Breaks at:** The self-dual point b = 1 is said to describe the horizon. The central charge of a horizon of area A is of the order of its entropy, 10^122, which makes b^2 about 10^-122. *(hopeless in size)*
- **kappa, granted:** `sqrt(4*pi)` = 3.54 canonical / 2.93 alt
- **Large number:** comes in: about 10^122, the entropy of the horizon, which sets Q^2 = (b + 1/b)^2; it is no pure number of the theory
- **Nearest repair:** At the true tiny b the dual strength is the vacuum strength to the power 10^122, which gives no usable ratio.
- **Rests on:** The horizon sits at b = 1.
- **Sources:** Liouville exponent and dual relation, and central charge of horizons proportional to area, from memory

### 981. Universal profile of a calm cloud round matter (MATH-062): DEAD

The claim: a calm cloud round ordinary matter has one universal profile, like the electrons of an atom, cut where the stretching H^2 r takes over. Finish it with the push energy. Total outward push minus the cloud's own gravity is a0(E - D), about a0 D^2 for small load. For a vanishing filling constant the pressure disappears and the balance is a0 D^2 + H^2 r = G M/r^2. Without H this is the law itself: D = sqrt(G M/a0)/r, with calm mass growing as r. It is not a neutral cloud, and no Thomas-Fermi tail 144/x^3 occurs. With H the load falls to zero where G M/r^2 = H^2 r, at r^3 = G M/H^2. That place contains the mass, but a0 has dropped out, because D is zero there whatever a0 is. The cut thus exists for every a0 and M. And c appears nowhere. With a finite filling constant, the mass of a bit is a further free quantity.

- **Breaks at:** The cut where the tail meets H^2 r is said to determine a0/(c H). The balance a0 D^2 + H^2 r = G M/r^2 ends at r^3 = G M/H^2 for every a0; a0 drops out and c never appears. *(true for every a0)*
- **Large number:** cancels: 144, the coefficient of the universal Thomas-Fermi tail; it does not occur once the pressure vanishes
- **Nearest repair:** The version that holds is the law cut at r^3 = G M/H^2, true for any a0.
- **Rests on:** The cut radius depends on a0.
- **Sources:** Thomas-Fermi tail 144/x^3 and slope -1.588, from memory

### 983. Sums that equal their simplest approximation (MATH-065): DEAD

The claim: the state sum of a calm bit in Euclidean empty space equals its simplest estimate, and keeping this exact with the push allows only one flux strength. The theorem asks that the motion run in closed circles, all with one period. In Euclidean time the stretching becomes a spring: x'' = -H^2 x, circles for all starts. Add a push that grows linearly with r, k r, as evenly spread charge gives at small load. Then x'' = -(H^2 + k) x: again circles, now with period 2 pi/sqrt(H^2 + k). The theorem asks for one common period and does not ask which. So exactness holds for every k, that is for every flux strength and every a0. Reading the pull as k c/H gives a0 = x c H with x = k/H^2 free. One may add that the periods must fit: k = (n^2 - 1) H^2, a list with n = 2 giving 3 c H. That is an extra demand.

- **Breaks at:** Exactness is said to allow only one flux strength. A push proportional to r keeps circles of one common period for every strength, so the theorem holds for every a0. *(true for every a0)*
- **kappa, granted:** `x*sqrt(8*pi/3)`: 0.289 to 28.9 canonical / 0.239 to 23.9 alt for x from 0.1 to 10; x is push gradient k in units H^2; free, of order one if the push rivals the stretching
- **Other readings:** the bit must close its circle exactly twice in one Euclidean turn of empty space, n = 2: `3*sqrt(8*pi/3)` = 8.68 canonical / 7.18 alt
- **Nearest repair:** Demanding that the periods fit gives a0 = (n^2 - 1) c H, a list with a free whole number n.
- **Rests on:** The theorem singles out one strength of the push.
- **Sources:** Duistermaat-Heckman theorem, from memory

### 985. Three-Laplacian tones under local rescaling (MATH-068): DEAD

The claim: local freedom of scale leaves only one vacuum term beside the deep law, and its strength is the first tone of the 3-Laplacian on a round three-sphere. The deep energy, |grad f|^3/(12 pi G a0), is indeed unchanged when lengths are rescaled from place to place, if f is not rescaled: volume grows as s^3, the gradient cubed falls as s^-3. But the partner term |f|^3 has no gradient, so with the volume it grows as s^3. It breaks exactly the symmetry that was to single it out. Giving f a weight to save this term spoils the gradient term. So the symmetry forbids the tone's equation. The tone itself exists: with a zero on the equator it is 3.708, checked with the 2-Laplacian, which gives 3. Homogeneity also removes the amplitude, so a tone fixes a length and no pull. Granting 'pull = c^2 / tone length' gives a0 = 3.708^(1/3) c H = 1.548 c H and kappa = 4.48.

- **Breaks at:** Local scale symmetry is said to leave |f|^3 as the only vacuum term. That term scales with the local volume and is forbidden by the symmetry, while the gradient term is allowed. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `3.7079**(1/3)*sqrt(8*pi/3)` = 4.48 canonical / 3.7 alt
- **Other readings:** the tone itself, not its cube root, taken as a0/(c H): `3.7079*sqrt(8*pi/3)` = 10.7 canonical / 8.87 alt; the tone taken as the coefficient dividing the deep law: `sqrt(8*pi/3)/3.7079` = 0.781 canonical / 0.645 alt
- **Nearest repair:** The term allowed by the symmetry is none at all; a vacuum term must break it, and then its strength is free.
- **Rests on:** The term |f|^3 is allowed by local scale symmetry and has the tone as its coefficient.

### 986. Which squashed beginning is admissible (MATH-069): DEAD

The claim: of the discrete self-dual lopsided beginnings, the bound on complex geometries leaves one, and the squash of its slice of zero bending gives the pull. On a slice without bending the magnetic part of the free curvature vanishes, being made from derivatives of the bending. Self-dual means that the electric part equals it up to sign, so it vanishes too. The Gauss equation then makes the slice's own curvature the same in all directions: it is a round sphere. Only the round four-sphere has such a slice, and its squash is zero. So the bound has nothing to choose from: the round member remains and gives a0 = 0. One can drop the zero bending and let the metric become complex. But then at late real time Lambda smooths the expansion: the lopsided part of the bending dies as 1/a^3, and the lopsided part of the slice's own curvature as 1/a^2. A pull read from it does not last. The first reading gives kappa = 0.

- **Breaks at:** The members k are said to have a squashed slice of zero bending. Zero bending together with self-dual curvature makes the slice round, so only the round four-sphere qualifies, with squash zero. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `0` = 0 canonical / 0 alt
- **Nearest repair:** Complex slices with bending are possible, but their squash leaves no lasting pull in an expanding universe with Lambda.
- **Rests on:** A self-dual beginning can have a squashed slice of zero bending.
- **Sources:** Phase bound (Kontsevich, Segal, Witten) and smoothing by Lambda, from memory; the argument about the slice is worked out here

### 987. Chain wobble sets the nonlocality length (MATH-070): DEAD

The claim: the wobble of the longest chain of events supplies the length L over which the wave operator is averaged, and L cancels between curvature term and pull. The averaged operator tends to (wave operator - R/2). The curvature term R/2 carries no power of L, and only repeats the curvature that space already has. The pull at which the operator departs is a0 = c^2/L, the potential changing by c^2 over L. So the powers are 0 and -1, and L does not cancel: a0 = x c H with x = c/(H L). Now put in the wobble. For chains over a time T with grain l, the scatter is at most about sqrt(T l), up to logarithms. For T = 1/H and l the Planck length, this is less than a tenth of a millimetre. Then x is at least about 10^30, and a0 is greater than c H by thirty powers of ten.

- **Breaks at:** The averaging length is said to cancel. The curvature term -R/2 does not contain it, while the pull c^2/L does; with the chain wobble as L the pull comes out at least 10^30 times c H. *(hopeless in size)*
- **kappa, granted:** `x*sqrt(8*pi/3)`: 2.89e+30 to 2.89e+61 canonical / 2.39e+30 to 2.39e+61 alt for x from 1e+30 to 1e+61; x is c/H divided by the averaging length; the chain wobble makes it between 10^30 and 10^61
- **Large number:** comes in: about 10^30 or more, the square root of the horizon size in Planck lengths, from the wobble of the longest chain
- **Nearest repair:** Only an averaging length of the size of the horizon would give a sensible pull, and that is a choice.
- **Rests on:** Curvature term and departure pull contain the same power of the averaging length.
- **Sources:** Curvature term -R/2 of the averaged operator, and scatter of the longest chain at most N^(1/(2d)) up to logarithms (Bollobas and Brightwell): from memory

### 988. Two marginal operators fix the anomaly number (MATH-071): DEAD

The claim: the volume term and the push must both be marginal when dressed by the metric's size field, which gives one condition for the anomaly number Q^2 and one for the ratio of strengths. The dressing rule for an operator of ordinary dimension d is p + d - p^2/(4 Q^2) = 4, with p the power of the size field that goes with it. For the volume d = 0; for |grad f|^3 with a dimensionless f, d = 3. Each rule fixes its own power p: p = 2Q^2 (1 - sqrt(1 - 4/Q^2)) for the volume and p = 2Q^2 (1 - sqrt(1 - 1/Q^2)) for the push. Both can be met together for every Q^2 of 4 or more. No equation is left for Q^2. The strengths are not fixed either. Shifting the size field multiplies each of them by its own factor, and marginality is blind to it. A three-point number also depends on how f is normalised. Every a0 passes.

- **Breaks at:** Two marginality conditions are said to fix Q^2 and the ratio. Each fixes only the power of its own operator; both are solvable for every Q^2 >= 4 and for every pair of strengths, so every a0 passes. *(true for every a0)*
- **Nearest repair:** Counting all fields of nature would give Q^2, but the two strengths would remain free.
- **Rests on:** Being marginal fixes the size of a term and not only its power.
- **Sources:** Dressed weights of the conformal factor (Antoniadis and Mottola), from memory

### 989. Vacuum and push averaged over all charge lattices (MATH-072): DEAD

The claim: vacuum energy and coupling shift are both integrals over the modular domain, and averaging over all charge lattices leaves only geometry and the rank. The averaged lattice sum is the Eisenstein series E_s with s = rank/2. It satisfies y^2 (second derivatives of E_s) = s(s - 1) E_s, so E_s is itself a total derivative. Its integral over the domain is then only an edge term, which diverges for s above 1. Once this is removed in the standard way, the integral is exactly zero. So the averaged lattice alone gives no vacuum energy, and the ratio is 0 over something, or infinity. To get an energy one has to multiply by the rest of the string's states, and these are not fixed by rank and geometry. Nor does modular symmetry forbid a constant. A constant added to the integrand is itself invariant and adds pi/3 times itself to the energy; the invariant function J + c, with any c, is the well-known example. Hence no number.

- **Breaks at:** What stays is said to be geometry and rank. The regulated integral of the averaged sum E_s over the domain is zero, since E_s is a total derivative; any energy comes from the other states, and an invariant constant can be added to the integrand. *(the theorem or formula is false or does not apply)*
- **Nearest repair:** With a fully specified string the ratio could be computed, but the choice of string is then the free input.
- **Rests on:** The averaged lattice sum alone yields a vacuum energy.
- **Sources:** Regulated integrals of Eisenstein series (Zagier) and constant in J (Rankin-Selberg practice), from memory

### 990. Series and vacuum energy from one holomorphic function (MATH-073): DEAD

The claim: E/(1+E) is the rescaled coupling of a supersymmetric gauge theory, and the same holomorphic function gives a vacuum energy after a small breaking. The exact running is g^3/(16 pi^2) times (3N - N(1 - c))/(1 - N g^2/(8 pi^2)), with c the anomalous dimension of the matter partner. Matone's identity belongs to the theory with two supersymmetries. There c = -N g^2/(4 pi^2), the numerator becomes 2N(1 - N g^2/(8 pi^2)), and the denominator cancels: the running is one-loop exact for the rescaled coupling as well. So where vacuum value and coupling are tied, the series is absent. The energy fails too. Breaking by a gaugino mass m through a background field S allows a term S^2 in the prepotential. It leaves coupling and vacuum value alone, but adds a constant proportional to m^2 to the energy. So the ratio of energy to coupling depends on that constant and on m. No number comes out.

- **Breaks at:** The denominator 1/(1 - N g^2/(8 pi^2)) is said to be present in the theory with Matone's identity. With two supersymmetries it cancels exactly against the partner's anomalous dimension, so there is no such series; and soft breaking lets in a free constant, S^2 in the prepotential. *(the theorem or formula is false or does not apply)*
- **Large number:** cancels: 8 pi^2 = 79 from the one-loop running; it cancels against the numerator with two supersymmetries, and would be absorbed in E otherwise
- **Nearest repair:** With one supersymmetry the series is there, but then Matone's identity is missing and the breaking mass is free: no number.
- **Rests on:** One holomorphic function supplies both the series E/(1+E) and the vacuum energy.
- **Sources:** Exact running (Novikov and coworkers), one-loop exactness with two supersymmetries, soft breaking by a background field: from memory

### 991. Level edge at the join of two curvatures (MATH-076): DEAD

The claim: near the largest black hole gravity is two-dimensional, with an exact level curve whose edge must stay real, and this ties V to a0^2. The level curve, sinh of a root, belongs to two-dimensional space with negative curvature, which has an outer edge where energy is measured. Near the largest hole in expanding space the two-dimensional part has positive curvature and no such edge, so no level curve of this kind exists. A nearby version uses the push alone. At the largest hole r = c/(sqrt 3 H) and G M = c^3/(3 sqrt 3 H). With charge equal to mass the load is D = G M/(a0 r^2) = c H/(sqrt 3 a0). W = -ln(1 - D) - D turns complex when D passes 1, so reality asks a0 >= c H/sqrt 3. Equality gives kappa = sqrt(8 pi/9) = 1.67. But every larger a0 satisfies this bound too, and nothing demands that nature sit on it.

- **Breaks at:** The exact level curve is said to exist for any potential. It needs a negatively curved two-dimensional space with an outer edge; near the largest hole in expanding space the curvature is positive and there is no edge. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(8*pi/3)/sqrt(3)` = 1.67 canonical / 1.38 alt
- **Other readings:** the repaired bound, with x >= 1 telling how far nature stays from it: `x*sqrt(8*pi/9)`
- **Nearest repair:** Reality of W at the largest hole gives a0 >= c H/sqrt 3 for charge equal to mass, a one-sided bound with nothing that saturates it.
- **Rests on:** The bound is reached.
- **Sources:** Level curve of two-dimensional gravity and the largest (Nariai) hole, from memory

### 997. Least constant that makes energy a square (MATH-083): DEAD

The claim: writing the energy left after gravity and push cancel as a sum of squares needs a least constant, which is the vacuum energy. After the cancelling of D^2/2, the rest is (a0^2/(4 pi G)) (D^3/3 + D^4/4 + ...). Treat D as a free variable and stop at fourth order: the polynomial has its least value -1/12 at D = -1. Adding 1/12 makes it a square times a positive factor, (1/12)(D + 1)^2 (3D^2 - 2D + 1). So s = 1/12 and kappa = sqrt(48 pi) = 12.3. But D is the size of a flux and never negative. For D >= 0 every term is positive, the least constant is zero, and nothing is needed. The value -1/12 comes from a region that does not exist, and from where the series was cut. The last step fails too: an energy with a larger constant is just as positive, and a constant cannot be handed over to fields.

- **Breaks at:** The rest of the energy is said to need a constant to be positive. The load is the size of a flux, so D >= 0 and D^3/3 + D^4/4 + ... is never negative; the least constant is zero. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(48*pi)` = 12.3 canonical / 10.1 alt
- **Large number:** comes in: 48 pi = 151: 4 pi from the unit a0^2/(4 pi G), times 12 from the least value -1/12 of the series cut at fourth order at a negative load
- **Nearest repair:** With D >= 0 the least constant is zero, so no vacuum energy follows.
- **Rests on:** The load may be negative.

### 998. Stacks of meetings and their floor (MATH-085): DEAD

The claim: heaps of dropped pieces give both the push and the energy of empty space. For one kind of piece with weight D, the heaps sum to 1/(1 - D). Its logarithm, -ln(1 - D), is the sum over heaps with one top piece, and this is indeed the leading part of W. The flat layouts give the inverse, 1 - D. Their logarithm is ln(1 - D): the same function with the sign turned, and no second energy. The weight of a piece is the load D itself. In empty space D = 0, so the sum over flat layouts is 1, only the empty layout, and its energy is zero. The same weight cannot be D in the halo and something else in the void. With light-cone shaped pieces in three dimensions the sum is not even ln(1 - D) any more. If one grants a flat-layout energy x a0^2/G per volume, kappa = 1/sqrt(x), where x is set by the shape and size of the piece.

- **Breaks at:** Flat layouts at the same weight are said to give empty space an energy. The weight is the load D, which is zero in empty space; the sum is then 1 and its logarithm 0. *(empty space does not do what the row needs)*
- **kappa, granted:** `1/sqrt(x)`: 3.16 to 0.316 canonical / 2.61 to 0.261 alt for x from 0.1 to 10; x is energy of flat layouts per volume in units a0^2/G; set by the size and shape of a piece, about 1 if one piece fills its own cell
- **Other readings:** weight per piece a0^2/(4 pi G), the unit in which W is written: `sqrt(4*pi/x)`: 11.2 to 1.12 canonical / 9.26 to 0.926 alt for x from 0.1 to 10
- **Nearest repair:** None: giving pieces a weight without load introduces a new free constant, which is the vacuum energy put in by hand.
- **Rests on:** The inverse count describes empty space at the same weight as in the halo.
- **Sources:** Viennot's heaps of pieces: logarithm and inverse, from memory

### 999. Length of thread against threads per area (MATH-086): DEAD

The claim: empty space is a tangle of push threads with a constant length per volume Lv. The counting rule is right: threads lying in all directions cross a unit area Lv/2 times, and Lv times once all are turned one way. With tension t and flux f per thread, rho_DE c^2 = t Lv and the cap is f Lv = a0/(4 pi G). So rho_DE c^2 = (t/(f a0)) a0^2/(4 pi G), and kappa = sqrt(4 pi/x) with x = t/(f a0). But a tangle of stretched threads pulls with one third of its energy: p = -(1/3) t Lv. While space grows its energy then falls as 1/a^2, and does not stay constant. Staying constant needs p = -t Lv, three times as much, so new energy must be supplied. The weight condition does not give x either: a straight thread whose tension equals its energy per length does not attract a parallel one at all, so there is no weight for the push to balance.

- **Breaks at:** A tangle keeps a constant length per volume while space grows. Its pressure is only -1/3 of its energy, so its energy thins out as 1/a^2; constancy would need pressure equal to minus the energy, that is, an outside supply. *(does not last while space grows)*
- **kappa, granted:** `sqrt(4*pi/x)`: 11.2 to 1.12 canonical / 9.26 to 0.926 alt for x from 0.1 to 10; x is tension of a thread divided by (a0 times its flux); about 1 if the push strength in a thread is a0
- **Other readings:** threads are not turned; the cap is read from the tangle itself, which crosses an area only half as often: `sqrt(2*pi/x)`: 7.93 to 0.793 canonical / 6.55 to 0.655 alt for x from 0.1 to 10
- **Nearest repair:** None: a medium of threads that does last has to have p = -rho, which threads in three directions cannot have; and the tension per flux would still be free.
- **Rests on:** New thread is laid down exactly as fast as space grows.
- **Sources:** Length per volume is twice the crossings per area (stereology), from memory; pressure of a string gas and lack of pull of a straight string, from memory

*Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled.*
