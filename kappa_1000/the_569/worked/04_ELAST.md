# Elasticity, defects, fracture: the short workings

15 routes. What each one claims in full: [list](../../list/04_ELAST.md). What the words mean, how far this can be trusted, and what came out of all 569: [front page](../README.md). kappa "granted" is the number that would follow if the broken step were let through; it predicts nothing.

### 161. Griffith balance for flaws opened by vacuum tension (ELAST-002): DEAD

A flaw grows when the energy it frees pays for its faces. Take a ball-shaped flaw of radius r under tension T = rho_DE c^2 in a medium of stiffness m = c^4/(8 pi G r^2). The energy freed is pi T^2 r^3/(2 m) = 4 pi^2 G T^2 r^5/c^4; faces cost 4 pi r^2 g. Setting the changes with r equal gives r^3 = 2 g/(5 pi G rho_DE^2). With g = x a0 c^2/(4 pi G) (mass per area of the push's layer) and surface pull a0 = H_L^2 r, one finds a0^2 = (32/45) x c^2 H_L^2, so kappa = sqrt(32 x/45) sqrt(8 pi/3). The first step is false: a galaxy does not make a hole in the vacuum energy. rho_DE is the same inside, no energy is freed. The balance is also an energy maximum, so flaws would not rest there. If one lets the flaw remove rho_DE wholly, like a bubble, r = 2 g/(rho_DE c^2) gives an identity in which a0 cancels.

- **Breaks at:** Vacuum energy is not absent or relaxed inside a galaxy, so a galaxy is no flaw and frees no vacuum tension. *(empty space does not do what the row needs)*
- **kappa, granted:** `sqrt(32*x/45)*sqrt(8*pi/3)`: 0.772 to 2.44 canonical / 0.638 to 2.02 alt for x from 0.1 to 1; x is x is the face energy per area in units of a0 c^2/(4 pi G); about 0.1 to 1
- **Other readings:** face energy exactly a0 c^2/(4 pi G): `sqrt(32/45)*sqrt(8*pi/3)` = 2.44 canonical / 2.02 alt; flaw size taken as c^2/a0 instead of a0/H_L^2, same face energy: `(45/32)**0.25*sqrt(8*pi/3)` = 3.15 canonical / 2.6 alt
- **Nearest repair:** None: with a true hole in rho_DE the bubble balance r = 2g/(rho_DE c^2) makes a0 cancel when the face energy is proportional to a0.
- **Rests on:** That a galaxy relieves the tension of the vacuum around it.
- **Sources:** energy freed by a spherical hole under all-round tension, pi T^2 r^3/(2 m): from memory, checked by hand from the wall displacement T r/(4 m)

### 162. Cracks may not outrun surface waves (ELAST-003): DEAD

The route takes the edges of calm regions for cracks. Cracks cannot pass the Rayleigh speed c_R, a root of z^3 - 8 z^2 + (24 - 16 e) z - 16 (1 - e) = 0 with z = (c_R/c)^2 and e set by the Poisson ratio. It goes from c_R = 0.689 c at ratio -1 to 0.955 c at ratio 1/2. The tip takes a share near 1 - v/c_R of the energy, so the power v(1 - v/c_R) is greatest at v = c_R/2. A layer a0/(4 pi G) moving at v is momentum per area; to be a stress it needs a rate, H_L: a0 v H_L/(4 pi G) = rho_DE c^2. Hence a0 = 3 c H_L/x with x = c_R/c and kappa = (3/x) sqrt(8 pi/3). But a crack runs on elastic energy freed when the material behind it goes slack. A constant vacuum tension frees none: there is as much vacuum energy behind the edge as in front.

- **Breaks at:** Empty space with constant energy density is not relaxed by a passing edge, so no energy flows to the tip and there is no crack drive to be capped. *(empty space does not do what the row needs)*
- **kappa, granted:** `(3/x)*sqrt(8*pi/3)`: 12.6 to 9.09 canonical / 10.4 to 7.51 alt for x from 0.689 to 0.955; x is x is the Rayleigh speed over c, set by the Poisson ratio of empty space, which nobody can give
- **Other readings:** edge moving at the full Rayleigh speed, where the drive is really zero: `(1.5/x)*sqrt(8*pi/3)`: 6.3 to 4.54 canonical / 5.21 to 3.76 alt for x from 0.689 to 0.955
- **Nearest repair:** None with nothing chosen: a real elastic vacuum would need its own Poisson ratio and a rate to make the units fit.
- **Rests on:** That the vacuum's tension is stored elastic energy which a crack can release.
- **Sources:** Rayleigh cubic and the tip share 1 - v/c_R: from memory; roots computed in P04.py

### 164. Fast edges turn: the branching condition (ELAST-005): DEAD

Above a definite speed the greatest hoop stress ahead of a crack swings sideways, and the crack splits. From the standard field round a moving tip I find that this starts at 0.52, 0.63 and 0.71 of the shear speed for Poisson ratios 0, 1/4 and 0.4. There hoop stress squared / (shear modulus x energy density) at the same place is x = 1.21, 2.10 and 3.85. Reading hoop stress squared over modulus as a0^2/(4 pi G) and the stored energy density as rho_DE c^2 gives kappa = sqrt(4 pi x). Two things go wrong. x hangs on the Poisson ratio of a vacuum that has no shear stiffness. More seriously, the vacuum energy is said to sit in a net of walls. A frozen net has energy density falling as 1/a (pressure -2/3 of the energy); a net that keeps splitting so as to hold its density must be fed by something, and a moving one thins faster still. rho_DE is constant.

- **Breaks at:** A network of walls thins as space grows (energy density as 1/a at best), so it cannot be the constant vacuum energy. *(does not last while space grows)*
- **kappa, granted:** `sqrt(4*pi*x)`: 3.9 to 6.95 canonical / 3.22 to 5.75 alt for x from 1.21 to 3.85; x is x is hoop stress squared over modulus times energy density at the turning speed, set by the unknown Poisson ratio of the medium
- **Other readings:** Poisson ratio 1/4, energy taken straight ahead of the tip: `sqrt(4*pi*2.105)` = 5.14 canonical / 4.25 alt; Poisson ratio 1/4, energy averaged round the tip: `sqrt(4*pi*2.740)` = 5.87 canonical / 4.85 alt
- **Nearest repair:** None: holding the wall density steady by endless splitting needs an energy feed that the row does not have.
- **Rests on:** That the energy of a net of walls is the vacuum energy.
- **Sources:** stress field of a moving tension crack: from memory, static limit cos^3(angle/2) checked in P04.py

### 172. Balloon past its pressure peak (ELAST-014): DEAD

A balloon's pressure peaks at one stretch, and near a peak the pressure hardly changes with volume, like that of vacuum. Take the law's medium: stress x/(1 + x) in units of a0^2/(4 pi G), x = L - 1, L the stretch, the same in all three directions of a closed space. Energy per unit of rest volume is 3 (x - ln(1 + x)), so the tension in grown space is (L - 1)/L^3. It peaks at L = 3/2 with the value 4/27. Setting this tension to rho_DE c^2 gives kappa = sqrt(4 pi 27/4) = sqrt(27 pi). But vacuum needs tension equal to energy density, not merely a stationary tension. At the peak the energy density is only 0.0840, so pressure over energy is -1.76, not -1. And L grows with space: the medium passes the peak in a fraction of one e-fold, after which the tension falls as 1/L^2. So the peak is an event and not a vacuum.

- **Breaks at:** The peak is passed in less than one e-fold of growth, and even at the peak pressure is -1.76 times the energy density, so it is not a lasting vacuum energy. *(does not last while space grows)*
- **kappa, granted:** `sqrt(27*pi)` = 9.21 canonical / 7.61 alt
- **Other readings:** energy density at the peak, instead of the tension, set equal to rho_DE c^2: `sqrt(4*pi/(3*(0.5-log(1.5))/(1.5**3)))` = 12.2 canonical / 10.1 alt
- **Nearest repair:** None: a medium with tension equal to energy density at every stretch has constant energy per volume, and then there is no peak to select a stress.
- **Rests on:** That a stationary pressure is the same as a vacuum energy.

### 175. Medium that resists only shape: conformal elasticity (ELAST-017): DEAD

A solid with no bulk stiffness and Poisson ratio -1 resists only a change of angles. The route asks for the finite-strain energy that keeps this symmetry and hopes that a vacuum pressure must come with it. Such energies are functions of the stretches divided by the cube root of the volume ratio J, for instance W = m (l1^2 + l2^2 + l3^2)/J^(2/3) - 3 m. It does not depend on volume, so its pressure is exactly zero for any growth of space. The least pressure asked for is therefore zero, and 'vacuum pressure appears as a breaking term' puts rho_DE in by hand: rho_DE c^2 = x a0^2/(4 pi G), kappa = sqrt(4 pi/x), x free. A term x m J breaks the symmetry, but gravity with a0 and G in it breaks it already. Moreover, zero bulk stiffness only makes changes of size free; it does not make the statics share the conformal symmetry of the deep law, whose energy is the third power of the pull.

- **Breaks at:** The symmetry does not tie a vacuum pressure to the shear stiffness: angle-only energies with exactly zero pressure exist, and a constant added beside them is only a further breaking term. *(nothing forbids an added constant)*
- **kappa, granted:** `sqrt(4*pi/x)`: 35.4 to 3.54 canonical / 29.3 to 2.93 alt for x from 0.01 to 1; x is x is the size of the symmetry-breaking pressure over the shear stiffness a0^2/(4 pi G); the symmetry prefers 0
- **Nearest repair:** The nearest true version (strict symmetry) gives zero vacuum pressure, hence no finite kappa.
- **Rests on:** That the breaking term must be present and must have the size of the shear stiffness.
- **Sources:** energies depending on stretches over J^(1/3) only: from memory, checked by hand

### 177. Perfect fit between two forms of space (ELAST-021): DEAD

Two crystal forms fit without stress if the middle stretch of the change equals one. The row fears that this forbids any change. For a stretch only along the radius, however, the stretches are (x, 1, 1): the middle one is 1 for every x, and layers across the radius fit perfectly. So a change is allowed, but the condition is empty: x is any number. Taking the work of the change as (greatest stress) times (stretch - 1), and the stress as a0^2/(4 pi G), gives rho_DE c^2 = (x - 1) a0^2/(4 pi G) and kappa = sqrt(4 pi/(x - 1)). A step before this is false. Empty space and calm charge do not turn into each other. Calm charge is conserved; where it is, vacuum energy is there too, so their energies do not differ by rho_DE c^2. And calm charge that has broken loose does not become calm again, so there are no repeated cycles that could wear badly fitting forms away.

- **Breaks at:** Empty space cannot change into calm charge or back: the charge is conserved and the vacuum energy is present on both sides, so the two are not forms of one crystal. *(empty space does not do what the row needs; only in the calm-charge picture)*
- **kappa, granted:** `sqrt(4*pi/(x-1))`: 11.2 to 2.51 canonical / 9.26 to 2.07 alt for x from 1.1 to 3; x is x is the stretch along the radius when empty space becomes calm; the fitting condition allows any value above 1
- **Nearest repair:** In a theory without conserved charge the fit can be granted, but it holds for every radial stretch and leaves the number free.
- **Rests on:** That empty space and calm charge are two forms of one material that change into each other.
- **Sources:** middle stretch equal to one as condition of fit: from memory

### 178. Flow defects switched on by stress (ELAST-022): DEAD

In glassy solids small zones flip under stress. Below a certain stress all are used up and the solid holds; above it they are renewed and it flows. The route makes this stress the cap of the push and lets the vacuum's work pay for the renewal. Work per e-fold and volume is 3 rho_DE c^2; stress s acting on the growth does work 3 s per e-fold. If this equals the renewal cost at the exchange point, s is rho_DE c^2 times a pure factor given by the energy and size of a zone: a0^2/(4 pi G) = x rho_DE c^2, kappa = sqrt(4 pi x). For constant rho_DE the first law reads d(rho_DE c^2 V) = -p dV = rho_DE c^2 dV: all the work goes into making the new vacuum, and nothing is left for zones. Even granted, the zone's own work and density rescale s at will and the strength of the push has no upper end that could be the exchange stress.

- **Breaks at:** The vacuum's work on growing space is used up completely in making new vacuum (energy conservation with p = -rho c^2), so none of it can pay for renewing zones. *(empty space does not do what the row needs)*
- **kappa, granted:** `sqrt(4*pi*x)`: 1.12 to 11.2 canonical / 0.926 to 9.26 alt for x from 0.1 to 10; x is x is the exchange stress over rho_DE c^2, set by the energy, strain and density of the zones; natural range about 0.1 to 10
- **Other readings:** renewal cost equal to the whole vacuum work, one unit of strain per e-fold: `sqrt(4*pi)` = 3.54 canonical / 2.93 alt
- **Nearest repair:** With another energy source the zone picture runs, but zone energy and density then set the stress and the number is free.
- **Rests on:** That the vacuum's work per volume is available to renew zones in calm charge.
- **Sources:** zone picture of flow in glassy solids: from memory

### 179. Friction that remembers contact time (ELAST-024): DEAD

Rock slides steadily only if its surroundings are stiffer than k = s (b - a)/L, with s the pressing stress, L the slip length, and a and b two measured coefficients. The route puts s = rho_DE c^2, L = c^2/a0, and gravity's stiffness c^4/(8 pi G) per curvature squared, that is k = c^4/(8 pi G L^3) = a0^3/(8 pi G c^2). Equality gives a0^2/(8 pi G) = x rho_DE c^2 with x = b - a, so kappa = sqrt(8 pi x). For rocks x is about 0.01; here nothing fixes it. Calm charge at rest cannot grip empty space: a constant vacuum energy looks the same to every moving body, so it exerts no drag and there is no contact to heal. And steady sliding needs a stiffness at least this large; the condition is an inequality, so nothing puts the medium exactly on the border. Healing after a slip is also excluded, because charge broken loose does not become calm again.

- **Breaks at:** Vacuum energy is the same for every state of motion and exerts no friction, so calm charge has nothing to grip or slip against. *(empty space does not do what the row needs)*
- **kappa, granted:** `sqrt(8*pi*x)`: 0.501 to 5.01 canonical / 0.414 to 4.14 alt for x from 0.01 to 1; x is x is the difference b - a of the two friction coefficients; about 0.01 in rock, up to 1 if natural
- **Other readings:** difference of the coefficients set to one: `sqrt(8*pi)` = 5.01 canonical / 4.14 alt
- **Nearest repair:** Friction against the slices of the clock field could be written, but its coefficients are free and steady growth only bounds them from one side.
- **Rests on:** That calm charge rubs against empty space, exactly at the border of steady sliding.
- **Sources:** critical stiffness of rate-and-state friction: from memory

### 188. Solid whose points can turn (ELAST-033): DEAD

In a solid whose points can turn, one coupling between 0 and 1 says how firmly the turning follows the displacement. At 1 the two are locked, and what remains is an energy for bending, m l^2 (change of rotation)^2, with a length l. The route puts l = c^2/a0 and calls the energy of the locked rotation the vacuum's. With gravity's stiffness m l^2 = c^4/(8 pi G) the scale is m = a0^2/(8 pi G), so rho_DE c^2 = x a0^2/(8 pi G) and kappa = sqrt(8 pi/x), sqrt(8 pi) for x = 1. The false step is the energy. Coupling 1 is the limit in which the resistance k to relative turning becomes endless. The relative turning is then (couple)/k and its energy (couple)^2/(2k), which goes to zero. Locked rotation stores nothing, so there is no vacuum energy in it. The stability asked for (energy bowl-shaped) holds for any positive l, so it does not pick c^2/a0 either.

- **Breaks at:** At full coupling the relative rotation vanishes and its energy goes to zero as the inverse of the resistance, so locked rotation cannot hold the vacuum energy. *(something else)*
- **kappa, granted:** `sqrt(8*pi/x)`: 7.09 to 3.54 canonical / 5.86 to 2.93 alt for x from 0.5 to 2; x is x is the claimed locked energy in units of a0^2/(8 pi G); the true limit is 0, a natural guess is of order one
- **Other readings:** one full unit of locked energy, x = 1: `sqrt(8*pi)` = 5.01 canonical / 4.14 alt; unit a0^2/(4 pi G) instead of a0^2/(8 pi G): `sqrt(4*pi)` = 3.54 canonical / 2.93 alt
- **Nearest repair:** Full coupling without the energy claim is a consistent solid, but its length is free, so it gives no number.
- **Rests on:** That a locked rotation stores energy.
- **Sources:** solids with turning points, coupling number and its limit: from memory

### 192. Screening by rearranging pairs (ELAST-039): DEAD

In amorphous solids small rearrangements act as dipoles and add a term -K u to the balance of forces, where u is the displacement itself. This brings in a length l. The route puts l = c^2/a0 and takes the screening energy as the vacuum's. In units of c^4/(8 pi G) over l^2 it is x a0^2/(8 pi G), so kappa = sqrt(8 pi/x). First, a fixed length changes the pull at one distance for all bodies, by a decay or by oscillations. In the law the change comes at one pull, at the distance sqrt(G M/a0), which grows with mass. So this is not the law. Second, the method named (pairs coming apart at a sharp universal value) belongs to two dimensions, where defects attract by a logarithm. For melting films the universal value is 16 pi, but measured against temperature, which a cold medium lacks. In three dimensions no such universal value is known, so x stays free.

- **Breaks at:** A linear screening term with a fixed length changes gravity at a fixed distance for every mass, not at a fixed pull, so it does not give the measured law. *(gives another law of galaxies)*
- **kappa, granted:** `sqrt(8*pi/x)`: 15.9 to 1.59 canonical / 13.1 to 1.31 alt for x from 0.1 to 10; x is x is the strength of the screening term in units of gravity's stiffness over l^2; order one if natural
- **Other readings:** the two-dimensional melting value 16 pi put in for x, though its unit (temperature) does not belong here: `sqrt(8*pi/(16*pi))` = 0.707 canonical / 0.584 alt
- **Large number:** chosen: 16 pi, the universal stiffness at which defect pairs separate in a two-dimensional crystal; it enters only if put in for the free x
- **Nearest repair:** None: a screening length that depends on the pull would only be the law written in again.
- **Rests on:** That a length c^2/a0 in a linear equation does the work of a pull a0.
- **Sources:** screening by dipoles in amorphous solids; universal value 16 pi in two-dimensional melting: from memory

### 193. One number for heat and squeeze (ELAST-043): DEAD

For vibrations pressure = G_r (energy density), with G_r = -d ln(frequency)/d ln(volume). Vacuum has pressure = -energy, so G_r = -1 and each frequency grows in step with the volume. That part is right: with a fixed number of modes and fixed quanta the energy density, frequency over volume, stays constant. The route then lets the pull of each mode grow until it meets the cap a0. With x modes, each of field energy a0^2/(8 pi G), the energy density is x a0^2/(8 pi G) and kappa = sqrt(8 pi/x). Here it contradicts itself. The frequency grows as a^3 without end. If the pull per mode grows with it, it is a0 at one moment only; if the cap stops the growth, G_r is no longer -1 and the vacuum energy starts to thin. Both conditions hold together at one instant. The push moreover has no greatest strength, only a greatest load. Why a cold constant should not gravitate is simply assumed, and x is not fixed.

- **Breaks at:** Frequencies that rise as the volume pass any cap at one moment; once capped they stop rising and the pressure is no longer minus the energy, so the state does not last. *(does not last while space grows)*
- **kappa, granted:** `sqrt(8*pi/x)`: 5.01 to 2.89 canonical / 4.14 to 2.39 alt for x from 1 to 3; x is x is the number of modes sharing one volume, 1 to 3 if only the directions of vibration count
- **Other readings:** one mode per volume: `sqrt(8*pi)` = 5.01 canonical / 4.14 alt; three directions of vibration: `sqrt(8*pi/3)` = 2.89 canonical / 2.39 alt
- **Nearest repair:** Vibrations with frequency proportional to volume and no cap do imitate a vacuum energy, but then nothing links them to a0.
- **Rests on:** That a frequency can go on rising with volume and at the same time stand at a cap.
- **Sources:** pressure and energy of vibrations: from memory, follows from frequency as a power of volume

### 201. Pieces of a ring that bursts outward (ELAST-055): DEAD

A fast stretching ring breaks into pieces whose size balances the motion energy inside a piece against the cost of new edges. For a ball of radius r and density d stretching at rate H_L the motion energy is (3/10) M H_L^2 r^2. Edges cost 4 pi r^2 times (layer x r) times W, with W = (a0^2/(4 pi G)) (ln 2 - 1/2) at the place where the push is a0. The piece's own surface pull is a0 = (4 pi/3) G d r. Together: a0 = (3/10) H_L^2 r/(x (ln 2 - 1/2)). If breaks shield one another at speed c over one expansion time, r = c/H_L and kappa = 0.3 sqrt(8 pi/3)/(x (ln 2 - 1/2)). The layer x stays free. The false step is the edge cost. Calm charge pushes itself apart; it does not hold together. Opening a gap lets the push relax and gives energy back, so there is no toughness against which motion could be balanced.

- **Breaks at:** Edges of a self-repelling medium cost nothing: opening a gap releases push energy, so the fracture energy has the wrong sign. *(wrong sign, or bends the law the wrong way; only in the calm-charge picture)*
- **kappa, granted:** `0.3/(x*(log(2)-0.5))*sqrt(8*pi/3)`: 45 to 4.5 canonical / 37.2 to 3.72 alt for x from 0.1 to 1; x is x is the edge thickness over the radius of a piece, between 0 and 1
- **Nearest repair:** Letting gravity hold the pieces together instead gives a size set by the density at the time of breaking, not a universal pull.
- **Rests on:** That calm charge holds together and has to be paid for tearing.
- **Sources:** balance of motion energy and edge energy for fragments: from memory

### 206. Ether with no speed for pressing waves (ELAST-061): DEAD

In the labile ether the bulk stiffness K is -4/3 of the shear stiffness m. Pressing waves then have speed zero, since K + 4m/3 = 0, and the medium stands only if its edge is held. The route gives the negative K to the vacuum and m = a0^2/(4 pi G) to the push. If |K| is read as rho_DE c^2, then rho_DE c^2 = (4/3) a0^2/(4 pi G) and kappa = sqrt(3 pi); a shear stiffness of half this size gives sqrt(6 pi). But K = -V dp/dV, and a constant vacuum energy has p = -rho_DE c^2 at every volume, so K = 0 exactly. Equality would then ask for m = 0 and no push. Keeping K = -4m/3 during growth gives U'' = -4m/(3V), hence U = -(4/3) m V ln V + A V + B. The term A V is just an added vacuum energy, left free by a rule that speaks of stiffness only.

- **Breaks at:** A constant vacuum energy has pressure independent of volume, so its bulk stiffness is zero and not negative. *(empty space does not do what the row needs)*
- **kappa, granted:** `sqrt(3*pi/x)`: 4.34 to 2.17 canonical / 3.59 to 1.79 alt for x from 0.5 to 2; x is x is the shear stiffness in units of a0^2/(4 pi G), 1 in the first reading, 1/2 for the other common normalisation
- **Other readings:** shear stiffness a0^2/(4 pi G): `sqrt(3*pi)` = 3.07 canonical / 2.54 alt; shear stiffness a0^2/(8 pi G): `sqrt(6*pi)` = 4.34 canonical / 3.59 alt
- **Nearest repair:** A vacuum with stiffness held at -4/3 of the shear stiffness has an energy density that runs with the logarithm of volume plus a free constant, so no number follows.
- **Rests on:** That negative pressure means negative bulk stiffness.
- **Sources:** labile ether condition K = -4m/3: from memory, follows from the pressing-wave speed

### 212. One-way waves use up the whole energy bound (ELAST-070): DEAD

In a medium whose momentum also answers to strain, energy per volume is (C e^2 + 2 S e v + d v^2)/2. It is never negative only if S^2 <= C d. With S = a0/(4 pi G), a mass per area, the units ask for S^2 = (c^4/(8 pi G)) rho_DE/c^2. The bound, used up fully, gives a0^2 = 2 pi G rho_DE c^2 and kappa = sqrt(2 pi). The stiffness 8 pi G is a convention: 4 pi G gives sqrt(4 pi), 16 pi G gives sqrt(pi). The claim that one-way waves use up the bound is false. From stress = C e + S v and momentum = S e + d v the wave equation is d u_tt + S u_xt = C u_xx + S u_xt. S drops out; waves run both ways at the speed sqrt(C/d), also at the bound. One-way passage at a horizon comes from space flowing at speed c, not from a cross term.

- **Breaks at:** One-way waves do not follow from, or lead to, a saturated bound: in a uniform medium the cross term cancels from the wave equation and waves go both ways even at S^2 = C d. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(2*pi)` = 2.51 canonical / 2.07 alt
- **Other readings:** stiffness of gravity c^4/(4 pi G): `sqrt(4*pi)` = 3.54 canonical / 2.93 alt; stiffness of gravity c^4/(16 pi G), as in the action: `sqrt(pi)` = 1.77 canonical / 1.46 alt
- **Nearest repair:** Only the inequality survives, kappa at most sqrt(2 pi) in the first normalisation, and that rests on taking a0/(4 pi G) as cross term.
- **Rests on:** That one-way passage is the same thing as a used-up energy bound.
- **Sources:** energy bound on the cross term: from memory, derived again here from the energy matrix

### over the count. Bundle with new fibres for new space (ELAST-074): DEAD (worked in full before; a row with a known outcome)

New fibres enter unstretched. A fibre of age t has length factor u = exp(H t); the numbers per volume are spread as 3 u^-4 du, and H drops out. With extension x = u - 1 the share still whole is 1/(1 + x) = 1/u and the pull per fibre x/(1 + x). Mean pull: 1/4. The tension of fibres in all directions is one third of the mean of pull times length: 1/6. So rho_DE c^2 = (1/6) a0^2/(4 pi G) and kappa = sqrt(24 pi). The row's own objection fails: stored energy is 1/8, but fibres that break lose energy, and if this waste stays as dust it adds 1/24. The sum is 1/6, equal to the tension, as energy conservation demands of every steady state. This is a true vacuum energy that lasts. What fails is the supply. Fibres are calm charge, which is conserved; empty space holds none and makes no push, so no fibres are born with new volume.

- **Breaks at:** New space brings no new calm charge: the charge is conserved, thins as a^-3, and in empty space the push and its energy are zero. A bundle already stretched to all ages would also no longer answer a galaxy by x/(1+x). *(empty space does not do what the row needs; only in the calm-charge picture)*
- **kappa, granted:** `sqrt(24*pi)` = 8.68 canonical / 7.18 alt
- **Other readings:** fibres along one direction only, mean pull 1/4: `sqrt(16*pi)` = 7.09 canonical / 5.86 alt; the length factor u itself used as x, fibres not born unstretched: `sqrt(4*pi/(3*(log(2)-0.5)))` = 4.66 canonical / 3.85 alt
- **Nearest repair:** In another theory, with a second medium renewed at a fixed number per volume and with the unit stress a0^2/(4 pi G), the steady state holds as a vacuum with sqrt(24 pi), but that unit and the untouched law in galaxies are then assumed.
- **Rests on:** That fresh fibres of the push's medium are born with new volume.

*Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled.*
