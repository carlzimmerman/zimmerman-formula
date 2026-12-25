# Fluids, waves, plasma: the short workings

27 routes. What each one claims in full: [list](../../list/05_FLUID.md). What the words mean, how far this can be trusted, and what came out of all 569: [front page](../README.md). kappa "granted" is the number that would follow if the broken step were let through; it predicts nothing.

### 214. Bennett pinch of calm filaments (FLUID-006): DEAD

For a self-gravitating column with heat s^2 per mass, line mass L and edge pressure p, balance reads 2 pi R^2 p = 2 L s^2 - G L^2. Without p this is the width-free relation L = 2 s^2/G. Put p = -rho_DE c^2 and the edge pull g = 2 G L/R = a0: rho_DE c^2 = (a0^2/(8 pi G)) (1 - x), x = 2 s^2/(G L). A cold column (x = 0) gives kappa = sqrt(8 pi) (granted). Two steps fail. The vacuum's pressure is the same inside the filament as outside, so it cancels in the balance at the edge; what remains of the vacuum is its repulsion H_L^2 r, which is no pressure difference. And streams of mass side by side do not attract as currents do: the part of gravity that comes from motion pushes parallel streams apart. The attraction is that of the mass itself, so no 'stream squared' enters. Also the edge pull 2 G L/R depends on the filament.

- **Breaks at:** That rho_DE enters as a pressure difference between inside and outside. Vacuum fills the filament too, so its pressure is equal on both sides and drops out. *(empty space does not do what the row needs)*
- **kappa, granted:** `sqrt(8*pi/(1-x))`: 5.01 to 15.9 canonical / 4.14 to 13.1 alt for x from 0 to 0.9; x is heat share 2 s^2/(G L) of the column; set by the filament
- **Other readings:** cold column, no heat: `sqrt(8*pi)` = 5.01 canonical / 4.14 alt
- **Nearest repair:** With only the vacuum's repulsion H_L^2 r kept, the edge pull depends on the filament's line mass and radius, so no pure number follows.
- **Rests on:** That the vacuum's tension acts on the edge from one side only.
- **Sources:** Virial relation of a gravitating cylinder and the Bennett relation, from memory

### 216. Only one flow passes the sound point (FLUID-008): DEAD

The route wants the one smooth outflow through the sound point to tie a0 to H_L. In form B the steady round flow obeys v dv/dr = -g_N + a0 E^2/(1+E) + H_L^2 r. The push depends on the charge enclosed, not on how the density slopes, so no sound speed and no sound point appear at all. Give the charge a sound speed c_s = x c by hand. Then (v^2 - c_s^2)/v dv/dr = 2 c_s^2/r + H_L^2 r - g(r). The smooth flow exists wherever g(r) equals 2 c_s^2/r + H_L^2 r, and joins v = H_L r far out for any positive vacuum density. What is fixed is the flow rate for a given mass, never a0. The right side has a least value, 2 sqrt(2) c_s H_L at r = sqrt(2) c_s/H_L. Calling that least pull a0 (granted) gives a0 = 2 sqrt(2) x c H_L. Nothing in the flow asks for this.

- **Breaks at:** That the join to the expansion fails for any other vacuum energy. A smooth flow through the sound point exists for every positive vacuum density and every a0; regularity fixes the flow rate only. *(true for every a0)*
- **kappa, granted:** `2*sqrt(2)*x*sqrt(8*pi/3)`: 0.0819 to 8.19 canonical / 0.0677 to 6.77 alt for x from 0.01 to 1; x is sound speed of the cold charge over c, put in by hand; the push itself gives none
- **Other readings:** sound speed of a light-like gas, c/sqrt(3): `2*sqrt(2)*sqrt(1/3)*sqrt(8*pi/3)` = 4.73 canonical / 3.91 alt
- **Nearest repair:** None: with a sound speed given, one still has a family of flows, one for each mass, a0 and vacuum density.
- **Rests on:** That regularity at the sound point fixes the law and not merely the rate of flow.
- **Sources:** Bondi-Parker critical point condition, from memory

### 217. Heavy charge resting on light vacuum (FLUID-009): DEAD

The route balances weight against the stiffness of push lines at a halo's rim. A surface wave of wave number k is marginal when g (density jump) = 2 T k, with T the line tension. Put g = a0, T = a0^2/(4 pi G), density jump = x rho_DE and one wave length = c/H_L, so k = 2 pi H_L/c. This gives a0 = 3 x c H_L/(8 pi). But the jump does not contain rho_DE. The vacuum has the same density inside the halo as outside; it is not a light fluid that the charge pushes aside. The jump is the calm charge alone, which has no fixed ratio to rho_DE, so x is free and the vacuum has left the balance. In form B the push lines moreover end on the charge and stand across the surface; they do not lie along it. Disturbances of calm charge have squared frequency 4 pi G rho ((1+E)^2 - 1), never negative and without any wave length.

- **Breaks at:** That the density jump at the rim is charge minus vacuum. The vacuum fills both sides equally, so rho_DE cancels in the jump. *(empty space does not do what the row needs)*
- **kappa, granted:** `3*x/(8*pi)*sqrt(8*pi/3)`: 0.0345 to 3.45 canonical / 0.0286 to 2.86 alt for x from 0.1 to 10; x is density jump of calm charge at the rim over rho_DE; set by the halo, not by the vacuum
- **Other readings:** wave number H_L/c instead of wave length c/H_L: `0.75*x*sqrt(8*pi/3)`: 0.217 to 21.7 canonical / 0.179 to 17.9 alt for x from 0.1 to 10
- **Nearest repair:** None: with the true jump the balance ties a0 to the charge density at the rim and a wave length, not to rho_DE.
- **Rests on:** That empty space acts as a light fluid displaced by the charge.
- **Sources:** Marginal surface wave with field-line tension, from memory
- **Second worker:** DEAD. Empty space is treated as a light fluid that can be displaced. A cosmological constant has no inertia and is the same everywhere, so it cannot trade places with charge and no buoyancy arises from it. kappa `sqrt(3/(2*pi))` = 0.691 canonical / 0.571 alt.

### 219. Layering against shear at one quarter (FLUID-012): DEAD

Miles and Howard: flow in level layers, with speed changing with height, is stable if N^2 is at least one quarter of S^2 everywhere. The row puts N = g/c for the layering and S = H_L for the shear, so the edge is g = c H_L/2 (granted, if that pull is a0). But the flow at a rim is v = H_L r, straight outward along the pull. Its rate of change is a stretching along the flow, not a shear across it; the sideways shear S is zero, and the ratio is infinite at every pull. The theorem has nothing to say about a radial flow. It also runs only one way: above one quarter means stable, but below one quarter does not mean unstable, so 'calm ends where the theorem fails' does not follow. At the zero-force surface, the place named in the row, g = 0 and N = 0 as well, so the ratio there is 0/0.

- **Breaks at:** That uniform expansion shears the rim. Flow along the pull with speed H_L r has no shear across it, so the theorem does not apply; and it gives a sufficient condition for stability, not the point where calm ends. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `0.5*sqrt(8*pi/3)` = 1.45 canonical / 1.2 alt
- **Other readings:** the pull c H_L/2 taken as the let-go pull, 0.074 a0: `0.5/0.074*sqrt(8*pi/3)` = 19.6 canonical / 16.2 alt
- **Large number:** chosen: 1/0.074 = 13.5, from the let-go load put in by hand; it enters only the second reading
- **Nearest repair:** A turning halo would have true shear, but its size belongs to the halo and not to H_L.
- **Rests on:** That Hubble flow counts as shear and that the quarter is a sharp ending.
- **Sources:** Miles-Howard theorem, from memory

### 220. Critical power of a self-focusing beam (FLUID-015): DEAD

In a plane, a wave that attracts itself by a contact force has spreading energy and focusing energy that change alike with size, so one universal strength is neutral: N = 11.70 for Q'' + Q'/r - Q + Q^3 = 0 (computed here). Gravity is not a contact force. In a plane its potential is a logarithm, or 1/r if the lines leave the plane; spreading then scales as 1/size^2 but focusing as log(size) or 1/size. A size is preferred and no strength is universal, so the premise does not apply. Were it granted, two things still break. The neutral state has total energy exactly zero (computed: gradient minus half quartic = 0), hence no rho_DE. And since its size is free, only the total strength is fixed, not a density. A constant energy added outside does not touch the scale symmetry of the wave. Taken at the row's word, field stress over energy density = N gives kappa = sqrt(4 pi N) = 12.1.

- **Breaks at:** That a field focused by gravity in a plane has scale symmetry. It holds for a contact attraction only; gravity picks out a size. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(4*pi*11.701)` = 12.1 canonical / 10 alt
- **Other readings:** the ratio read upside down: energy density over field stress = N: `sqrt(4*pi/11.701)` = 1.04 canonical / 0.856 alt
- **Large number:** comes in: 11.70, the norm of the round ground state of the plane cubic wave equation (Townes); it reaches the result only if the norm is taken for the ratio of field stress to energy density, which is granted, not derived
- **Nearest repair:** With a contact attraction the symmetry holds, but then the energy is zero and the density free, so there is still no kappa.
- **Rests on:** That gravity focuses like a contact force and that the norm is a ratio of energy densities.
- **Sources:** Townes soliton equation, from memory; its norm computed here
- **Second worker:** DEAD. Focusing by gravity is not a contact force: in a plane it scales as 1/size or a logarithm, not as 1/size^2, so the scale symmetry behind the universal strength is absent. kappa `sqrt(4*pi*11.701)` = 12.1 canonical / 10 alt.

### 222. Side-band growth no faster than expansion (FLUID-017): DEAD

A wave train breaks up by side bands only if its self-action focuses it. For i A' + p A_xx + q |A|^2 A = 0 the growth is real when p q > 0, and its top value is then q|A|^2, the train's own frequency shift. With shift a0/c set equal to H_L the route gives a0 = c H_L (granted). But calm charge pushes itself apart: q has the defocusing sign. In form B's own terms, disturbances have squared frequency 4 pi G rho ((1+E)^2 - 1), zero or positive: gravity's focusing is just cancelled at small load and overcome beyond. So no side band ever grows, the condition 'slower than expansion' holds for every a0, and there is no marginal point to sit at. A focusing field would only give a one-sided bound, a0 at most about c H_L. Finally the uniform background is conserved charge and thins as 1/a^3, so it cannot stand for the vacuum, whose density stays.

- **Breaks at:** That a uniform calm background has growing side bands. Calm charge repels itself, which is the defocusing sign, so no side band grows. *(wrong sign, or bends the law the wrong way)*
- **kappa, granted:** `sqrt(8*pi/3)` = 2.89 canonical / 2.39 alt
- **Other readings:** growth set equal to the rate 3 H_L/2 at which expansion shrinks the amplitude: `1.5*sqrt(8*pi/3)` = 4.34 canonical / 3.59 alt
- **Nearest repair:** None: turning the sign round to get side bands would also undo the push that makes the law.
- **Rests on:** That the calm field focuses itself.
- **Sources:** Side-band growth of a wave train (Benjamin-Feir), from memory

### 230. Least stretching that keeps a field alive (FLUID-030): DEAD

In a ball of radius L a magnetic field can hold out against spreading only if m L^2/D >= pi^2, where m is the greatest stretching rate; pi^2 D/L^2 is the decay rate of the slowest field in the ball. Put in m = H_L, L = c/H_L and D = c^3/(3 a0): 3 a0/(c H_L) = pi^2, so a0 = (pi^2/3) c H_L and kappa = (pi^2/3) sqrt(8 pi/3) = 9.52. Without the third, 28.6. The bound is for flows that keep volume, where stretching one way is paid by squeezing another. Growth of space stretches all three directions alike. Then a field frozen into the medium changes by dB/dt = (B.grad)u - B div u = H B - 3 H B = -2 H B: it thins as the inverse square of size. The push is also not a field with a life of its own: its flux follows from the charge at the same moment.

- **Breaks at:** That even expansion stretches the field and keeps it alive. For equal stretching in three directions dB/dt = -2 H B, a loss, and the Backus bound is proved for volume-keeping flows. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `pi**2/3*sqrt(8*pi/3)` = 9.52 canonical / 7.87 alt
- **Other readings:** spreading constant c^3/a0 without the third: `pi**2*sqrt(8*pi/3)` = 28.6 canonical / 23.6 alt
- **Large number:** comes in: pi^2 = 9.87 (just under ten), decay rate of the slowest field in a ball of radius one
- **Nearest repair:** None: with the right sign expansion and spreading both weaken the field, so no threshold exists.
- **Rests on:** That growth of space acts as the stretching flow of a dynamo.
- **Sources:** ['Backus bound and slowest decay rate pi^2 D/L^2 in a ball: from memory']

### 231. Layer held by stretching against spreading (FLUID-031): FREE

A stream that runs onto a wall and turns sideways keeps a layer of steady thickness sqrt(k/H), k the spreading rate, with a universal slope at the wall: 1.3119 for the round case (computed from f''' + 2 f f'' + 1 - f'^2 = 0). With H = H_L, stream speed c and k = x c^2/H_L the wall slope times c is a0 = 1.3119 c H_L/sqrt(x) (granted). The picture has the flow backwards. Expansion carries things away from a halo in every direction; nothing runs onto the rim. The steady layer exists only because the stream presses the spreading stuff back against the wall. Turn the stream round and the layer is carried off and thickens without end; no steady solution is left. Calm charge also has no spreading rate: the push is a force from an energy, not a random spreading, and at rest there is no flow outward. So k is a new quantity, and the number is whatever k is chosen to be.

- **kappa:** `1.3119/sqrt(x)*sqrt(8*pi/3)`: 12 to 3.8 canonical / 9.92 to 3.14 alt for x from 0.1 to 1; x is spreading rate of the calm charge in units of c^2/H_L; the charge has none, 1 is the most light speed would allow
- **Other readings:** flat instead of round layer: `1.2326/sqrt(x)*sqrt(8*pi/3)`: 11.3 to 3.57 canonical / 9.32 to 2.95 alt for x from 0.1 to 1; spreading at the light limit, x = 1: `1.3119*sqrt(8*pi/3)` = 3.8 canonical / 3.14 alt
- **Nearest repair:** None: with infall onto the rim a layer could stand, but its rate would be that of the infall, set by the halo.
- **Rests on:** That the expansion holds a spreading layer against the rim.
- **Sources:** Stagnation-layer equations of Hiemenz and Homann, from memory; slopes computed here
- **Second worker:** FREE. That calm charge spreads like a dye, with a definite constant. kappa `2*sqrt(2/pi)*sqrt(8*pi/3)/sqrt(x)`: 4.62e+03 to 4.62 canonical / 3.82e+03 to 3.82 alt for x from 1e-06 to 1.
- **Changed after the second look:** DEAD before. The first worker is right that the stream runs the wrong way in the row. The second worker found the nearby version that holds: charge fed at the rim, spreading and thinned by expansion, has a steady layer with the exact slope 2 sqrt(2/pi) (checked: sqrt 2 Gamma(2)/Gamma(3/2)). It hangs on a spreading constant that nothing fixes. By the brief a repair that holds counts, so FREE.

### 232. Four thirds: a ball that neither rings nor falls (FLUID-035): FREE

A calm shell with enclosed charge m around ordinary mass M feels A(r) = -GM/r^2 + a0 D^2/(1-D) + H_L^2 r, with D = G m/(a0 r^2). Balance needs A = 0; the edge of stability needs dA/dr = 0 at fixed m and M. This plays the part of the 4/3 rule, with the vacuum counted in. The two together give a clean result: 3 H_L^2 R = 2 a0 E^2, where a0 E is the pull at the edge. A program confirms it. If the edge pull is a0 (E = 1), then R = 2 a0/(3 H_L^2), and the vacuum's density is exactly 2/7 of the ball's mean density in ordinary matter. So the share of rho_DE is fixed, as claimed. But a0 is not: balls of other masses are marginal at other edge pulls, and the speed of light never enters. The number hangs on the ball's size: a0 = 1.5 x c H_L with R = x c/H_L.

- **kappa:** `1.5*x*sqrt(8*pi/3)`: 0.0434 to 4.34 canonical / 0.0359 to 3.59 alt for x from 0.01 to 1; x is radius of the marginal ball over the horizon length c/H_L; anything up to 1
- **Other readings:** ball as large as the horizon: `1.5*sqrt(8*pi/3)` = 4.34 canonical / 3.59 alt; ball at the greatest radius a black hole can have in such a space: `1.5/sqrt(3)*sqrt(8*pi/3)` = 2.51 canonical / 2.07 alt
- **Nearest repair:** The marginal-ball relation 3 H_L^2 R = 2 a0 E^2 holds as it stands; it gives a number only if something else fixes R in units of c/H_L.
- **Rests on:** That the largest ball has edge pull a0 and a size tied to the horizon; neither follows.
- **Sources:** Rule that stability is lost where the net force stops restoring, from memory

### 233. Attractor that forgets its beginning (FLUID-040): DEAD

Finish the loop. Fluid of density rho with lagging stress Pi: rho' = -3H(rho + Pi/c^2), tau Pi' + Pi = -3 zeta H, tau = c/a0, zeta = b rho c^2 tau (b = squared speed of the lagging signal over c^2), and H^2 = 8 pi G rho/3. A steady state other than empty space exists: Pi = -rho c^2 and H = 1/(3 b tau), so a0 = 3 b c H. But it fails twice. Calm charge is conserved: it thins as 1/a^3 and, spread evenly, has no flux and no stress (W = 0), so Pi is zero and rho cannot stay constant. The only end is empty space. And even for the invented fluid the steady state is no attractor: its two rates have opposite signs (computed: +0.345 and -4.345 per tau at b = 1/3), so any slip leads away from it. An added constant is not excluded either: with it the same condition only fixes the total H.

- **Breaks at:** That the calm charge can hold its density, and so H, on the attractor. Conserved charge thins as 1/a^3 and even calm charge has no stress; the steady state of the substitute fluid is unstable besides. *(does not last while space grows)*
- **kappa, granted:** `3*x*sqrt(8*pi/3)`: 0.434 to 8.68 canonical / 0.359 to 7.18 alt for x from 0.05 to 1; x is b, the squared speed of the lagging stress signal over c^2; a second-order coefficient of the fluid, chosen by hand, at most 1
- **Other readings:** b = 1/3: `sqrt(8*pi/3)` = 2.89 canonical / 2.39 alt
- **Nearest repair:** A fluid that lags and makes its own expansion has the steady state a0 = 3 b c H, but b is free and the state is a saddle, not an attractor.
- **Rests on:** That evenly spread calm charge carries a lagging stress in proportion to its density.
- **Sources:** Relaxing bulk stress equation (Israel-Stewart, short form), from memory

### 235. Arnold stability picks the vacuum's Casimir (FLUID-043): DEAD

Arnold's method adds to the energy H a conserved quantity C and asks whether the second variation of H + C has one sign. The row takes the vacuum constant as C. An energy per volume that is the same for every state is indeed conserved, but trivially: its first and second variations in the fluid's fields are zero. So it drops out of the test, and stability holds or fails alike for every value of it. The constant is exactly what the method cannot fix. Next, the bound from the vessel's lowest eigenvalue is needed only when the energy has the wrong sign; form B's W bends upward everywhere, so the flat state is a minimum already and no bound comes in. Granted all the same: the lowest eigenvalue in the static patch (half a three-sphere of radius c/H_L) is 3 H_L^2/c^2. Set the response's inverse length a0/c^2 equal to its root: a0 = sqrt(3) c H_L, kappa = sqrt(8 pi).

- **Breaks at:** That stability fixes the vacuum constant. As a Casimir it is the same for all states, so it vanishes from the second variation and any value passes. *(nothing forbids an added constant)*
- **kappa, granted:** `sqrt(8*pi)` = 5.01 canonical / 4.14 alt
- **Other readings:** a0/c^2 set equal to 3 H_L/c, the eigenvalue without its root: `3*sqrt(8*pi/3)` = 8.68 canonical / 7.18 alt
- **Nearest repair:** None: every Casimir that does enter the test depends on the charge, which is absent in empty space.
- **Rests on:** That a trivial constant can be fixed by a test on differences between states.
- **Sources:** Energy-Casimir method and eigenvalues of the three-sphere, from memory

### 237. Rarefaction that lets a halo go inside out (FLUID-047): DEAD

Shu's ball has density s^2/(2 pi G r^2); a let-go front runs outward at the sound speed s, and matter falls on the centre at 0.975 s^3/G. Take s = c as the row does. The front keeps pace with expansion where H_L r = c. At the front the ball is still at rest, with pull 2 s^2/r = 2 c H_L, so a0 = 2 c H_L (granted); with the mass already fallen, 0.975 s^3 t/G, one gets 0.975 c H_L. The first step is false for form B. A disturbance of calm charge has a frequency 4 pi G rho ((1+E)^2 - 1) under the root, with no wave length in it: its travelling speed is zero. There is no sound front. Letting go happens where the load falls to its floor, at one pull in every halo. Also the energy set free falls inward with the charge and thins with growth; it does not stay behind as an even, constant density.

- **Breaks at:** That a let-go wave runs out at the push's own speed. Disturbances of calm charge do not travel (their frequency does not depend on wave length), and what they set free would thin with growth rather than remain as a constant density. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `2*sqrt(8*pi/3)` = 5.79 canonical / 4.78 alt
- **Other readings:** pull of the mass already fallen in, at the same place: `0.975*sqrt(8*pi/3)` = 2.82 canonical / 2.33 alt
- **Nearest repair:** None: with any other hand-made wave speed s the result is 2 s c H_L/c, that is, the chosen speed.
- **Rests on:** That the push speed is c.
- **Sources:** Inside-out collapse with constant 0.975 (Shu), from memory
- **Second worker:** DEAD. The wave's speed is that of the halo, not c, so the pull where it stalls is sqrt(2) v H_L and depends on the galaxy's mass; the push itself has no wave speed. kappa `2*sqrt(8*pi/3)` = 5.79 canonical / 4.78 alt.

### 238. Two things spreading at two speeds (FLUID-048): DEAD

In salt fingers heat spreads faster than salt, and layers can overturn when the density ratio R = (heat contrast)/(salt contrast) lies between 1 and k_heat/k_salt. The route lets calm charge mix by fingers until R reaches its upper end and reads the leftover contrast as the push energy over the vacuum energy: a0^2/(4 pi G) = x rho_DE c^2, with x = k_slow/k_fast. That gives kappa = sqrt(4 pi x). The first step fails: calm charge is cold. It has no heat, so it has one content only, and fingers need two. Hot loose charge is another state of the charge and makes no push. Further, a spreading rate is a speed times a free path, so 'one at c' does not give a rate until a path is chosen; the ratio x stays free. Last, the contrast between conserved charge and empty space thins as space grows, so it cannot stay tied to rho_DE.

- **Breaks at:** Calm charge is a cold fluid with a single content; without a second content (heat) that spreads at another rate there are no fingers and no density ratio. *(something else)*
- **kappa, granted:** `sqrt(4*pi*x)`: 0.354 to 3.54 canonical / 0.293 to 2.93 alt for x from 0.01 to 1; x is x is the slow spreading rate over the fast one, anything between 0 and 1
- **Nearest repair:** A mixture of calm and hot loose charge has two contents, but its spreading ratio depends on free paths and temperature, so the number stays free.
- **Rests on:** That cold calm charge carries heat that spreads at its own rate.
- **Sources:** range of the density ratio for salt fingers: from memory

### 239. A front that fills half the depth (FLUID-051): DEAD

Benjamin's front, moving into a channel of depth d without loss, fills half the depth and moves at U = (1/2) sqrt(g d). With U = c and d = c/H_L the reduced pull is g = 4 c H_L (granted). The theorem rests on a channel with a floor and a rigid lid, an outside pull g that is given, and a light fluid pushing a heavy one aside. None is present. The vacuum has the same density in front of and behind the edge of a void, so it is no light fluid moving in and produces no density contrast; its p = -rho c^2 is equal on both sides and drops out of the momentum balance. The edge of a void is only the place where charge is thin and moves with the charge, far slower than c. A cosmos has no floor or lid to take half of. And g is an input of the theorem, not something it finds: any g works, with U following.

- **Breaks at:** That empty space moves in as a light fluid at speed c with a pressure difference across the front. Vacuum is the same on both sides, and the theorem needs a floor, a lid and an outside pull that is given. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `4*sqrt(8*pi/3)` = 11.6 canonical / 9.57 alt
- **Other readings:** speed c given to the stream behind the front, which runs at sqrt(g d): `sqrt(8*pi/3)` = 2.89 canonical / 2.39 alt; c/H_L taken as the filled half: `2*sqrt(8*pi/3)` = 5.79 canonical / 4.78 alt
- **Nearest repair:** None: without a contrast in vacuum density the front condition does not contain rho_DE.
- **Rests on:** That the edge of a void is a gravity current of vacuum at speed c in a channel of depth c/H_L.
- **Sources:** Benjamin 1968, half-depth front with speed one half of sqrt(g d), from memory

### 240. Vacuum loss at the variational ceiling (FLUID-052): DEAD

The bound of Doering and Constantin works for a fluid with friction: the loss is a positive quadratic form in the velocity slopes, and a trial background profile bounds it. Form B has no such term. Its push comes from an energy W, so work done against it is returned, and an evenly spread calm charge has P = 0 and W = 0 while space expands. Loss is zero and there is nothing to bound. The second step also fails: the vacuum has pressure -rho_DE c^2, so new volume dV is paid for by the work -p dV = rho_DE c^2 dV. No supply piles up, and a constant needs no outlet, so it is not ruled out. If a loss were granted equal to the supply, 3 H_L rho_DE c^2 = 3 H_L x a0^2/(4 pi G), one would have kappa = sqrt(4 pi/x), but x would have to come from a friction law that does not exist here.

- **Breaks at:** The bounding method needs a friction loss that is quadratic in the flow's slopes; the push is conservative and evenly spread calm charge loses nothing. Independently, the vacuum energy of new volume is paid by its own pressure, so nothing must be drained. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(4*pi/x)`: 11.2 to 1.12 canonical / 9.26 to 0.926 alt for x from 0.1 to 10; x is greatest loss over 3 H_L, in units of a0^2/(4 pi G); would come from a friction law nobody has given
- **Nearest repair:** None without adding a friction to the charge, whose size would then be the chosen quantity.
- **Rests on:** That expansion drives a real energy loss in the calm charge.
- **Sources:** Background method (Doering-Constantin), from memory

### 242. Logarithm from an overlap of two worlds (FLUID-056): DEAD

Overlap argument: if an inner law and an outer law both hold in a middle range, then r dPhi/dr there must be a constant, so Phi = A V^2 ln r. That is Millikan's logic, and it leaves A open: von Karman's number is measured, not derived. For form B the constant is known from the law: at weak pull r g = sqrt(G M a0), so A = 1 when V^4 = G M a0, for every a0 and every vacuum density, since that is how a0 is defined. If the outer law supplies c H_L instead, V^4 = G M c H_L, then a0 = x^2 c H_L with x the open slope, kappa = x^2 sqrt(8 pi/3). Nor do the named ends give a logarithm: matter alone gives G M/r^2, the vacuum alone gives H_L^2 r, and both are powers that simply add in known gravity. The two meet where the pull is of order (G M H_L^4)^(1/3), which depends on the mass, not at one a0.

- **Breaks at:** That the matching fixes the slope number. The overlap argument gives the shape of the logarithm only; its slope is an integration constant that has to be measured. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `x**2*sqrt(8*pi/3)`: 0.463 to 18.1 canonical / 0.383 to 15 alt for x from 0.4 to 2.5; x is slope of the logarithm in units of sqrt(G M c H_L); the overlap argument leaves it open
- **Other readings:** slope one: `sqrt(8*pi/3)` = 2.89 canonical / 2.39 alt
- **Nearest repair:** The shape argument holds and the slope can be read from form B itself, but then it is 1 by the definition of a0 and says nothing on rho_DE.
- **Rests on:** That the inner and outer laws overlap and fix a slope between them.
- **Sources:** Millikan's overlap argument, from memory

### 244. Smooth for ever or a shock at last (FLUID-059): DEAD

For flat layers the threshold can be found exactly. Leave out the slow thinning of the mean; then the load on a layer stays with it, and x'' = F + H_L^2 x, F fixed. With starting slope v0' and push slope F' = 4 pi G (rho - mean) ((1+E)^2 - 1), layers never cross if v0' > -sqrt(H_L^2 + 2F') (checked by program). In expanding space v0' = +H_L, so wherever charge is above its mean every a0 passes. In emptied places F' is negative and the rule becomes F' > -2 H_L^2. or (1+E)^2 < 1 + 4/(3x), with x the mean charge over rho_DE. But E there comes from the load D = 4 pi G x rho_DE L/a0, which grows with the size L of the place. So the threshold ties a0 to H_L^2 L, one value for each size, not one for all. Granted L = c/H_L: a0 = 1.5 x c H_L/D, with D = 1 - 1/sqrt(1 + 4/(3x)).

- **Breaks at:** That there is one threshold tying a0, H_L and rho_DE. The push depends on the load, so the threshold contains the size and density of the region; for expanding charge above the mean every a0 is safe. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `1.5*x/(1-1/sqrt(1+4/(3*x)))*sqrt(8*pi/3)`: 0.59 to 12.6 canonical / 0.488 to 10.4 alt for x from 0.1 to 1; x is mean density of calm charge over rho_DE; falls as space grows, so any value up to about 1 occurs
- **Other readings:** mean charge density equal to rho_DE: `1.5/(1-1/sqrt(7/3))*sqrt(8*pi/3)` = 12.6 canonical / 10.4 alt
- **Nearest repair:** The exact flat threshold v0' > -sqrt(H_L^2 + 2F') holds, but it is a condition on the state of the charge and gives no a0.
- **Rests on:** That the threshold contains no length and that nature sits on it.
- **Sources:** Critical thresholds (Engelberg-Liu-Tadmor), from memory; the version with vacuum derived here

### 245. Disturbances swept away or staying put (FLUID-061): DEAD

The Briggs-Bers test asks whether a growing disturbance is swept away. Take first a medium with gravity and waves at speed c: (w - U k)^2 = c^2 k^2 - J^2, J^2 = 4 pi G rho. The double root gives growth in place at the rate J sqrt(1 - U^2/c^2). The change of kind therefore comes at U = c, whatever J is: no ratio of growth to sweeping appears. For form B it is worse. Calm charge has w'^2 = 4 pi G rho ((1+E)^2 - 1), never negative: the push at least balances gravity and calm charge is not unstable. The wave number is also absent, so there is no double root. Last, Hubble flow looks the same from every point; 'carried away' has no meaning in it and it offers a rate, not a speed U. Writing growth = x a0/c and setting it equal to H_L would give a0 = c H_L/x, but x is not supplied by the saddle point.

- **Breaks at:** That the change from swept away to staying happens at a ratio of growth to sweeping. For a gravitating medium it happens at flow speed = wave speed, whatever the growth; and calm charge in form B does not grow at all. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(8*pi/3)/x`: 9.65 to 0.965 canonical / 7.97 to 0.797 alt for x from 0.3 to 3; x is growth rate in units of a0/c; the double root does not supply it
- **Other readings:** growth a0/c equal to H_L: `sqrt(8*pi/3)` = 2.89 canonical / 2.39 alt
- **Nearest repair:** None: with a wave speed put in, the change gives U = c only, which holds for every a0.
- **Rests on:** That calm charge is unstable and that uniform expansion counts as sweeping.
- **Sources:** Double-root criterion (Briggs-Bers), from memory; the root worked out here
- **Second worker:** DEAD. The double root lies at flow speed equal to signal speed and does not contain the growth rate, so no value of a0/(c H_L) is selected.

### 250. Smooth for ever from the last safe start (FLUID-071): DEAD

Start: with positive Lambda collapse is certain only if space contracts faster than 3 H_L, that is, each direction faster than H_L. A thin round shell obeys r'' = a0 D^2/(1-D) + H_L^2 r with D = G m/(a0 r^2), starting with r' = -H_L r. With no charge the solution is r = r0 exp(-H_L t): it never reaches the centre. Any push, however small, turns it round, since D grows as the shell shrinks and the push has no upper end. For flat layers the exact rule is: no crossing if the contraction is at most sqrt(H_L^2 + 2F), F being the slope of the push; at H_L exactly this holds for all F from zero up. So there is no least push in the thin limit; every a0 passes. Only the cap D < 1 at the start sets a bound: a0 > G m/r0^2, which runs with mass. For a horizon-sized ball of density x rho_DE that gives a0 = (x/2) c H_L (granted).

- **Breaks at:** That a least a0 is needed to turn the worst start round. At contraction 3 H_L the vacuum alone already prevents the crossing in the thin limit, so every a0 does it. *(true for every a0)*
- **kappa, granted:** `x/2*sqrt(8*pi/3)`: 0 to 1.45 canonical / 0 to 1.2 alt for x from 0 to 1; x is starting density of calm charge over rho_DE; the row leaves it open, and the thin limit is x = 0
- **Nearest repair:** With finite charge the least a0 is the load limit G m/r0^2, which depends on the mass and size of the shell.
- **Rests on:** That the start at the edge of the theorem is one from which the charge would still cross without a push.
- **Sources:** Collapse threshold with positive Lambda (Andersson-Galloway) and critical thresholds (Engelberg-Liu-Tadmor), both from memory

### 253. Ceiling and floor of energy loss meet (FLUID-074): DEAD

The route wants an upper bound on energy loss and a greatest-loss rule to meet. For form B both can be written down. The capped relation D = E/(1+E) rises throughout, and its energy W bends upward everywhere: d2W/dD2 = (a0^2/(4 pi G)) (1+E)^2 > 0. A curve that already bends upward is its own convex hull, so relaxing the law changes nothing: there is no mixing state and the greatest loss is zero. From above, the push is conservative and has no friction term, so the bound is zero as well. The two do meet, with no gap, but at zero loss, and rho_DE = 0 is all that follows. The vacuum moreover needs no replacing: its pressure -rho_DE c^2 pays for new volume, so a constant is not excluded. If a loss of x a0^2/(4 pi G) per third of an expansion time were granted, kappa = sqrt(4 pi/x); the settling time c/a0 behind x is put in by hand.

- **Breaks at:** That the hull of the capped relation gives a mixing state with real loss. Form B's energy is convex, so the hull is the law itself and the greatest loss is zero. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(4*pi/x)`: 11.2 to 1.12 canonical / 9.26 to 0.926 alt for x from 0.1 to 10; x is energy lost and replaced in a time 1/(3 H_L), in units of a0^2/(4 pi G); the true value for form B is 0
- **Nearest repair:** The two problems do meet, at zero; a law whose energy bends downward somewhere would mix, but that is not the measured law.
- **Rests on:** That calm charge driven by expansion is an unstable layer that loses energy.
- **Sources:** Convex-hull relaxation and background method, from memory; convexity worked out here

### 255. Wave that stops growing once it traps (FLUID-077): DEAD

Single-wave model: a stream feeds a wave until the caught stuff swings at w_B = 3.2 g, g being the growth rate, with w_B^2 = k a for pull a and wave number k. Expansion damps the wave at 3 H_L/2, so the marginal growth is g = 1.5 H_L. Longest wave = horizon length: k = 2 pi H_L/c. Then a0 = (3.2 x 1.5)^2 H_L^2/k = 23.04 c H_L/(2 pi) = 3.67 c H_L (granted). It does not last. Streams are made of conserved charge: their density falls as 1/a^3 and their speed as 1/a, so the feeding sinks under any fixed rate 1.5 H_L and the wave dies. The number is also taken at the wrong place: at marginal growth the net growth is zero and the wave settles at zero size, not at the size given by the full g. And the push has no waves running at c: calm charge has no wave speed, and empty space holds none of it.

- **Breaks at:** That feeding settles at a fixed multiple of H_L. Streams of conserved charge thin as 1/a^3 and slow down, so the feeding falls below any fixed rate and the wave dies out. *(does not last while space grows)*
- **kappa, granted:** `(3.2*1.5)**2/(2*pi)*sqrt(8*pi/3)` = 10.6 canonical / 8.77 alt
- **Other readings:** wave number H_L/c instead of wave length c/H_L: `(3.2*1.5)**2*sqrt(8*pi/3)` = 66.7 canonical / 55.1 alt
- **Large number:** comes in: 23.04 = (3.2 x 1.5)^2, the squared trapping number times the squared damping ratio; it reaches the granted number, divided by 2 pi
- **Nearest repair:** None: a steady wave needs a steady source of streams, which conserved charge in growing space cannot be.
- **Rests on:** An unfading supply of streams in empty space.
- **Sources:** Trapping frequency 3.2 times growth rate (O'Neil, Winfrey, Malmberg), from memory

### 256. Level set by the weir it spills over (FLUID-080): DEAD

Over a broad sill the level settles so that the speed there is v^2 = g y with y two thirds of the head. Taken over to the push: potential head Phi = v^2/2 + v^2 = 3 v^2/2. If the outflow at the horizon runs at c, then Phi = (3/2) c^2. The mean slope over the patch, of radius c/H_L, is a0 = (3/2) c H_L (granted). The chain fails before that. In empty space the push has no flux, E = 0, and its potential has no level to spill. Even near matter the resting push carries no flow. What could flow, the calm charge, is conserved: expansion thins it as 1/a^3 and never refills it. So neither half of the regulator, the draining or the refilling, exists. Besides, a level lake has no slope at all; reading a pull as height divided by patch size is an added choice.

- **Breaks at:** That expansion refills the push potential and the horizon drains it. Empty space holds no push, the push at rest carries no flow, and the calm charge is only thinned by expansion. *(empty space does not do what the row needs; only in the calm-charge picture)*
- **kappa, granted:** `1.5*sqrt(8*pi/3)` = 4.34 canonical / 3.59 alt
- **Other readings:** slope taken along the measured distance to the horizon, (pi/2) c/H_L: `3/pi*sqrt(8*pi/3)` = 2.76 canonical / 2.28 alt
- **Nearest repair:** None: a level kept by supply and outflow needs a source of calm charge, and the charge is conserved.
- **Rests on:** Refilling by expansion.
- **Sources:** Broad-crested weir, critical depth 2/3 of head, from memory

### 258. Two brakes that release each other (FLUID-084): DEAD

The known result: rotation and a magnetic field together make overturning easiest at strength ratio sqrt(3), because the field's drag breaks the grip that rotation has on the flow. The analogue here is a charge layer with drag from expansion and stiffness from the push. Its small disturbances obey q'' + 2 H_L q' + (P^2 - J^2) q = 0, with J^2 = 4 pi G rho for gravity and P^2 = J^2 (1+E)^2 for the push. Growth starts where P^2 = J^2, whatever H_L is. Drag slows growth but never moves the threshold, and stiffness only raises it. There is no minimum at any ratio, so the two brakes do not release each other. Rotation differs from drag: it turns the motion sideways and does no work. The third step fails too: a0 is a constant of the law and does not grow by overturning until it fits. Granting a0/c = sqrt(3) H_L would give kappa = sqrt(8 pi).

- **Breaks at:** That expansion and push cancel at one ratio. Expansion acts as a drag, not as rotation; a drag leaves the threshold of overturning where it is, so there is no best ratio. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(3)*sqrt(8*pi/3)` = 5.01 canonical / 4.14 alt
- **Other readings:** ratio taken to the full friction rate 3 H_L: `3*sqrt(3)*sqrt(8*pi/3)` = 15 canonical / 12.4 alt
- **Nearest repair:** None: replacing the drag by true rotation would need a rotating universe with a rate of its own.
- **Rests on:** That Hubble drag plays the part of rotation.
- **Sources:** Ratio sqrt(3) for rotating magnetic convection (Chandrasekhar; Eltayeb-Roberts), from memory

### 259. Slope at which sound starts by itself (FLUID-085): DEAD

A pipe sings when the heat slope along its wall is steeper than the one a gas parcel makes for itself as it moves back and forth; critical slope is about tone over wave speed. Carried over: a/c^2 = x w/c, with lowest tone w = H_L, so a0 = x c H_L. But the redshift slope is not a heat slope out of balance. In a held frame, matter in full balance has T sqrt(g_00) constant (Tolman): the temperature differs from place to place by just a/c^2 per length and no heat flows. A moving parcel changes its local energy by the same factor. The excess slope that feeds the sound is therefore zero for every a, and no pull is critical. The other half fails as well: in empty space the push has no waves and no charge to carry them, and the lowest 'tone' of the static patch is a pure decay at rate H_L, not a tone. So x cannot be computed.

- **Breaks at:** That a redshift slope can feed sound as a heat slope does. The slope a/c^2 is the state of full balance (Tolman), so no energy flows down it at any pull. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `x*sqrt(8*pi/3)`: 0.868 to 9.26 canonical / 0.718 to 7.65 alt for x from 0.3 to 3.2; x is critical slope in units of H_L/c, holding the tone number and the gas constant of the medium
- **Other readings:** decay rate H_L of the slowest mode used as tone: `sqrt(8*pi/3)` = 2.89 canonical / 2.39 alt; closed patch of radius c/H_L, half a wave across: `pi*sqrt(8*pi/3)` = 9.09 canonical / 7.51 alt
- **Nearest repair:** None: an energy source would need a true heat slope on top of the redshift, whose size is a new input.
- **Rests on:** That redshift equals an unbalanced temperature slope.
- **Sources:** Tolman relation and critical slope of heat-driven sound, from memory
- **Second worker:** DEAD. A redshift slope is a state of heat balance, not a departure from it (temperature follows the redshift at rest), so it has no free energy with which to amplify waves. kappa `x*sqrt(8*pi/3)`: 0.964 to 2.89 canonical / 0.797 to 2.39 alt for x from 0.333 to 1.

### 261. Crowd of solitary waves gone flat (FLUID-088): DEAD

The premise is sound for special wave equations: for the Korteweg-de Vries equation the densest crowd of solitary waves is a flat level, half as high as its tallest member. To use it one needs a wave equation of the push. There is none. The flux has no inertia, and calm charge swings with squared frequency 4 pi G rho ((1+E)^2 - 1), which does not depend on wave length. Without spreading of waves by length there are no solitary waves. In empty space the density is zero and there is no swing at all. A flat level would also be the wrong thing: the push's energy W depends on its flux, that is, on slopes, so a flat level carries W = 0, not rho_DE c^2. Finally, gaps opened by expansion would have to be refilled with energy from nowhere. If one simply grants an energy rho_DE c^2 = x a0^2/(4 pi G), then kappa = sqrt(4 pi/x), with x undetermined.

- **Breaks at:** That empty space can be a crowd of solitary waves of the push. The push has no waves of its own, and a level without slope has no push energy. *(empty space does not do what the row needs; only in the calm-charge picture)*
- **kappa, granted:** `sqrt(4*pi/x)`: 11.2 to 3.54 canonical / 9.26 to 2.93 alt for x from 0.1 to 1; x is energy of the crowd in units of a0^2/(4 pi G); needs a wave equation that does not exist
- **Nearest repair:** None in form B; giving the push inertia would be another theory, with a constant of its own.
- **Rests on:** That the push obeys a wave equation with solitary waves.
- **Sources:** Soliton condensate of the Korteweg-de Vries equation, from memory

### 262. Swing that follows a sliding beat (FLUID-089): DEAD

Take the push as a swing x'' + w0^2 (x + x|x|) = drive, the first terms of form B's force. It stiffens: its beat rises by 4 A w0/(3 pi) with swing size A. Near lock-in this becomes i psi' = (|psi| - tau) psi + mu, with drive = (3 pi/2) mu alpha for a beat sliding at rate alpha. A program gives the threshold mu = 1.018, but only when the beat slides up. Expansion slides beats down, alpha = -H_L w0. Then the swing never locks: at mu = 4 its size stays below 5, where lock would give 25. The sign is wrong. Also the flux has no inertia, so in empty space nothing swings, and lock-in needs a drive above the threshold, not equal to it. If one forces the sign and takes w0 = H_L, drive/H_L = a0/c, one gets a0 = 1.5 pi mu c H_L = 4.80 c H_L; it grows with w0, so the beat does not cancel.

- **Breaks at:** That expansion, which slides beats down, locks the push swing. Form B stiffens with strength, so its beat goes up; lock-in then needs a beat sliding up. *(wrong sign, or bends the law the wrong way; only in the calm-charge picture)*
- **kappa, granted:** `1.5*pi*1.0181*sqrt(8*pi/3)` = 13.9 canonical / 11.5 alt
- **Nearest repair:** A softening swing would lock to a falling beat, but form B has the opposite bend, and the threshold would still scale with the starting beat.
- **Rests on:** That a swing exists in empty space and that its beat falls as it grows.
- **Sources:** Lock-in of a driven nonlinear swing (Friedland; Fajans), from memory; reduced equation and threshold worked out here

### 263. Outflow that blows back its own feed (FLUID-091): DEAD

The likeness is real: with Y the vapour's share, B = Y/(1-Y) and the wind law ln(1+B) match the push's E = D/(1-D) and the logarithm in W. Finish it: a flow through a still partner obeys N(1-Y) = -rho k dY/dx, so N = rho k d ln(1+B)/dx. With total density rho_DE and spreading k = c times a length c/H_L, the pull is a0 = x c H_L, where x is the slope chosen at B = 1 (dY/dB = 1/4, or d ln(1+B)/dB = 1/2). The second link is false. Vapour and air share a place because their pressures add up to a fixed total. Calm charge and vacuum do not: the vacuum's density is the same everywhere, also inside a halo, and gives no room to the charge, whose density in halos is far above rho_DE. The capped share is a flux, D = 4 pi G P/a0, not a density share. And the resting push carries no wind. So rho_DE never enters the balance.

- **Breaks at:** That calm charge and empty space share each place at one fixed total density rho_DE. The vacuum density does not give way to the charge, and the charge is not capped at rho_DE. *(empty space does not do what the row needs)*
- **kappa, granted:** `x*sqrt(8*pi/3)`: 0.724 to 2.89 canonical / 0.598 to 2.39 alt for x from 0.25 to 1; x is slope number of the share at B = 1; 1/4 or 1/2 by the quantity chosen, times the unknown spreading law
- **Other readings:** slope of the share B/(1+B) at B = 1: `0.25*sqrt(8*pi/3)` = 0.724 canonical / 0.598 alt; slope of ln(1+B) at B = 1: `0.5*sqrt(8*pi/3)` = 1.45 canonical / 1.2 alt
- **Nearest repair:** None: the capped quantity is the load of the push, so the fixed total would be a flux a0/(4 pi G), which is a0 itself and not rho_DE.
- **Rests on:** That the load of the law is a share of density.
- **Sources:** Stefan flow and Spalding number, from memory

*Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled.*
