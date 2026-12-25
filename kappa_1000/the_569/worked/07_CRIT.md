# Critical phenomena: the short workings

25 routes. What each one claims in full: [list](../../list/07_CRIT.md). What the words mean, how far this can be trusted, and what came out of all 569: [front page](../README.md). kappa "granted" is the number that would follow if the broken step were let through; it predicts nothing.

### 320. The critical vacuum sits at a bootstrap kink (CRIT-005): DEAD

Claim: the vacuum is a scale-free theory at a corner of the bootstrap bounds; the response to its lightest operator is the deep law, and its energy shift is rho_DE. Finished: if a source h couples to an operator of dimension d1 in d dimensions, the answer goes as h^(d1/(d - d1)). The deep law asks for the power 1/2, so d1 = d/3. The known corner in three dimensions (Ising) has d1 = 0.518, giving the power 0.209 and thus another law of galaxies; its second operator, 1.413, gives 0.89. Besides, a scale-free theory has one power law for all sources: it has no field strength 'at which response stops being linear', so a0 can only come from outside. The energy shift, going as h^(d/(d - d1)), is an answer to the source and vanishes with it; empty space, without a source, keeps zero. No number for kappa can be formed.

- **Breaks at:** 'The deep law is the response to the lightest scalar operator.' At the known corner that response is h^0.209, not the square root; and a scale-free theory has no pull at which its answer changes form. *(gives another law of galaxies)*
- **Nearest repair:** A conserved flux (dimension 2) and its field (dimension 1) in three dimensions do give flux = constant times field squared, the deep law, but the constant is the free size of the theory and the vacuum energy is zero.
- **Rests on:** That a theory with no scale of its own can hold the scale a0.
- **Sources:** Ising dimensions 0.518 and 1.413 in three dimensions: from memory

### 322. Positive energy flux at infinity fixes the push (CRIT-007): DEAD

Claim: push and vacuum energy are two faces of one conformal theory at the edge of the allowed triangle of stress-tensor couplings, so their ratio is fixed. Finished: the static polarisation of such a medium by a weak pull is a two-point function. It is set by one number only, the central charge c, and not by the edge ratios, which belong to the three-point function. It is linear in the pull and holds no pull at which the answer changes form: a0 does not appear. The vacuum energy in steady expansion follows from the other anomaly number a: rho_DE c^2 = 3 a hbar H^4/(8 pi^2 c^3). Einstein's equation then gives a = pi c^5/(G hbar H^2), about 3e122. So the edge ratio a/c, a number of order one, is known, but there is only one equation and it is about H. Turning on a slowly growing coupling to break the scale symmetry brings in a new scale that can be set anywhere. No kappa comes out.

- **Breaks at:** 'The edge ratio fixes how the medium polarises, hence a0.' Static polarisation is a two-point function fixed by the central charge alone, and it is linear, so it contains no threshold pull whatever the edge ratio is. *(the theorem or formula is false or does not apply)*
- **Large number:** comes in: central charge pi c^5/(G hbar H^2), about 3e122, forced by asking that the anomaly carry all of rho_DE
- **Nearest repair:** None found: a scale put in by a running coupling gives a pull, but its size against rho_DE is then a free coupling.
- **Rests on:** That a scale-free theory can single out one pull.
- **Sources:** Two-point function fixed by one central charge, three-point function by three couplings; de Sitter energy of conformal fields (1/(960 pi^2) for a scalar, a = 1/360): from memory

### 323. Two fixed points that have just annihilated (CRIT-009): DEAD

The route takes a slow stretch between two vanished fixed points, which makes one small scale M = M_uv exp(-pi/sqrt(e)), with e the distance past the merger. Both the vacuum energy, -C1 M^4, and the condensate's breaking field, C2 M^2, come from it. With a0 = C3 sqrt(G) M^2 the exponential cancels in a0^2/(G rho_DE), so the row's own quickest kill does not strike under this reading. Two other things do. First, scale symmetry in the stretch is only approximate, and it ends at M_uv. A constant of order M_uv^4 is not forbidden, and gravity feels it; against M^4 it is larger by exp(4 pi/sqrt(e)). The mechanism explains a small difference of energies, not a small total. Second, C3, the way the field couples to matter through G, is outside the model, and gravity itself is not scale symmetric. So no pure number can be named, even with the constant set aside.

- **Breaks at:** A constant is said to be excluded by scale symmetry, but the small scale is made from a cutoff that breaks this symmetry, and a vacuum term of the size of the cutoff to the fourth power is allowed. *(nothing forbids an added constant)*
- **Large number:** cancels: exp(4 pi/sqrt(e)), e the distance past the merger; it cancels in a0^2/(G rho_DE) if a0 goes as sqrt(G) M^2, but not in the unwanted constant
- **Nearest repair:** None: with the cutoff term removed by hand the coupling between field and G is still free.
- **Rests on:** That the total vacuum energy, not only a difference, is set by the scale made at the merger.
- **Sources:** Scale exp(-pi/sqrt(e)) past a merger (Kaplan, Lee, Son, Stephanov): from memory

### 328. Latent heat of a self-dual jump (CRIT-021): DEAD

The route uses the exact energy jump of the five-state Potts model as rho_DE. With coupling J and cell size a, the smallest q above four gives latent heat 0.05292 J per cell, correlation length 2512.25 cells and tension J/(2 x 2512.25 x 1.1744) = 0.0001695 J per cell edge. Carry this to three dimensions by hand: rho_DE c^2 = 0.05292 J/a^3 and a0 = 2 pi G (tension)/c^2. Then kappa = 2 pi t sqrt(x/L) = 0.00463 sqrt(x), with x = G J/(a c^4), t the tension and L the latent heat. So the cell size does not drop out; x stays free, and q = 6 gives 0.0356 sqrt(x). The false step is the claim that duality forbids a constant. Add any constant to the energy of each cell: the self-dual point, the jump and the tension stay the same, while the mean energy moves. Gravity weighs the total, not the jump.

- **Breaks at:** Duality fixes the mean energy only for a Hamiltonian whose zero was already chosen; adding a constant per cell keeps the model self-dual with the same jump, so rho_DE is not fixed. *(nothing forbids an added constant)*
- **kappa, granted:** `2*pi*(1/(2*2512.24682*log(1+sqrt(5))))*sqrt(x/0.052919)`: 0.000463 to 0.00463 canonical / 0.000383 to 0.00383 alt for x from 0.01 to 1; x is x = G J/(a c^4), coupling energy times G over cell size; order 1 for cells of Planck size and energy, otherwise anything below
- **Large number:** comes in: 2512.25, the correlation length in cells of the five-state Potts model at its jump, an exact product formula near q = 4; it enters through the tension and makes kappa small
- **Nearest repair:** None: identifying the jump itself with the whole energy of one phase is a choice, and the ratio J/a would still be free.
- **Rests on:** That the energy jump, a difference, is the total energy of empty space.
- **Sources:** Latent heat (Baxter) and correlation length (Buffenoir and Wallon): from memory, the length agreeing with the tabulated 10.559519 for q = 10; tension = 1/(2 xi): looked up, Borgs and Janke 1992 and hep-lat/9410019
- **Second worker:** DEAD. Duality does not forbid an added constant: it only multiplies the sum over states by a factor and leaves the self-dual point, the jump and the tension as they are. kappa `sqrt(4*pi/x)`: 0.462 to 0.00283 canonical / 0.381 to 0.00234 alt for x from 59 to 1.57e+06.

### 329. Universal conductivity of a quantum critical horizon (CRIT-022): DEAD

The route makes the horizon a critical conductor of cold charge. With conductivity j e^2/h and a charge e^2 = hbar c (Planck mass squared times G), a pull a0 drives a mass current with j c/(2 pi G). Heat made on the horizon, area 4 pi L^2 with L = c/H_L, is set equal to the store rho_DE c^2 (4 pi/3) L^3 per time 1/H_L: j a0^2 c/(2 pi G) = rho_DE c^3/3, so kappa^2 = 2 pi/(3 j). The best-known value is j = 0.359, valid at high frequency; the slow value is less certain. For this charge the membrane value c/(4 pi G) is of the same size, so the row's quickest kill does not strike. The false step comes earlier. In empty space nothing pulls, so no current flows and no heat is made. Heat, if made, thins as space grows and has positive pressure; it cannot keep a constant rho_DE. The charge quantum and the balance time are also free.

- **Breaks at:** Joule heat is said to maintain rho_DE, but empty space has no pull and no current, and heat thins and has positive pressure, unlike the vacuum. *(empty space does not do what the row needs)*
- **kappa, granted:** `sqrt(2*pi/(3*0.359))` = 2.42 canonical / 2 alt
- **Other readings:** balance time 1/(3 H_L) instead of 1/H_L: `sqrt(2*pi/0.359)` = 4.18 canonical / 3.46 alt; membrane conductivity c/(4 pi G) instead of the critical one: `sqrt(4*pi/3)` = 2.05 canonical / 1.69 alt
- **Nearest repair:** None: letting the horizon's own pull c H_L drive the current puts a0 = c H_L in at the start.
- **Rests on:** That heat from a steady current can be the energy of empty space.
- **Sources:** High-frequency critical conductivity 0.359(4) in quantum units: looked up, arXiv 1309.5635; membrane conductivity: from memory

### 332. Brazovskii shell: instability at a finite wavelength (CRIT-026): DEAD

The route wants a stripe pattern born at one finite wavelength. Brazovskii's jump needs a stiffness with its least value on a shell k = q, such as r + (k^2 - q^2)^2. Look for the shell. Gravity and push both cost 1/k^2 in ripples of the charge, so the push shifts the strength of gravity and sets no wavelength. If ordinary pressure with speed v is added, the growth rate is 4 pi G rho - v^2 k^2: greatest at k = 0 and falling steadily. This gives an edge, the Jeans length, but no shell. Expansion slows all wavelengths alike. So the theorem's premise is absent. There is a second fault. At a first-order jump the even state and the striped state have by definition the same energy, so the gap there is zero. A gap appears only beyond the jump, and its size depends on how far one goes and on the bare quartic coupling. No kappa follows.

- **Breaks at:** The cold charge has no soft shell: its response to gravity, push and expansion is softest at k = 0, so Brazovskii's theorem does not apply. *(the theorem or formula is false or does not apply)*
- **Nearest repair:** None: a shell put in by hand brings q and the quartic coupling as free numbers, and the gap at the jump itself is zero.
- **Rests on:** That expansion against self-gravity prefers one finite wavelength.
- **Sources:** Brazovskii stiffness with a soft shell: from memory

### 335. Convexity squeezes the effective potential flat (CRIT-034): DEAD

Claim: averaging over long waves flattens the inner part of the push potential, leaving a curvature -k^2 at k = H/c; its width is a0, its height rho_DE. Finished: the inner part is U = -(1/(8 pi G)) k^2 phi^2 up to the width phi0, so height over squared width is k^2/(8 pi G), whatever the outer branch is. With a0 = k phi0 the horizon cancels: rho_DE c^2 = a0^2/(8 pi G). The left-over height need not be tiny: for phi0 = c^2 it is a third of rho_DE c^2. But the flow produces such an inner region only where the starting potential is not convex, that is, has a hump between two lowest points. The push energy W = -log(1 - D) - D has curvature 1/(1 - D)^2, positive at every load, with its lowest point at zero: no inner region, no width. And even with a hump, empty space would settle at the outer minimum, where the height counted from that minimum is zero, not rho_DE.

- **Breaks at:** 'The push potential's inner region.' W has positive curvature 1/(1 - D)^2 at every load and one minimum at zero, so it is already convex and the averaging leaves no flattened inner region. *(the theorem or formula is false or does not apply; only in the calm-charge picture)*
- **kappa, granted:** `sqrt(8*pi)` = 5.01 canonical / 4.14 alt
- **Other readings:** width phi0 = c^2 with a0 = k phi0 and k = H_L/c: `sqrt(8*pi/3)` = 2.89 canonical / 2.39 alt
- **Nearest repair:** A potential with two minima would have the region, but the vacuum then rests in a minimum with zero left-over height.
- **Rests on:** That the push energy has a hump at zero load.
- **Sources:** Inner curvature tending to -k^2 in the averaged potential (its exact factor depends on the cut-off scheme): from memory

### 339. Imry-Ma balance on the cosmic edge (CRIT-038): DEAD

The route breaks the clock's order on the horizon into domains, set by the random field of matter that crossed. In two dimensions the domain size is l = l0 exp(C (J/h)^2), with J the wall cost and h the random field; C and l0 depend on details. Take a0 = c^2/l for the smallest coherent pull and l = x c/H_L: then a0 = c H_L/x, and x hangs on J/h. The wall energy per swept volume, J/(depth), gives a second equation but brings in the depth. Two unknowns remain. There is also a false step. Matter thins, so crossings die out: h does not keep its strength while rho_DE does. As h fades, l grows exponentially and a0 would fall, so the relation holds at one time at most. Swept walls thin as well; their energy falls as one over the scale of space. And counting energy from the uniform state leaves out just the constant that gravity weighs.

- **Breaks at:** The random field from matter crossing the horizon, and the energy of the swept walls, both fade as space grows, while rho_DE and a0 are required to stay constant. *(does not last while space grows)*
- **kappa, granted:** `sqrt(8*pi/3)/x`: 28.9 to 0.965 canonical / 23.9 to 0.797 alt for x from 0.1 to 3; x is x = domain size over c/H_L, an exponential of (wall cost over random field) squared; natural range about 0.1 to 3
- **Nearest repair:** With a field frozen for ever the row becomes a relation with free field strength and free depth, not a number.
- **Rests on:** That matter crossing the horizon keeps up a random field of constant strength.
- **Sources:** Imry-Ma domain size in two dimensions: from memory

### 341. Mode-coupling amplitude of a critical fluid (CRIT-042): DEAD

The route uses Kawasaki's law for a critical fluid: diffusion D = R k T/(6 pi e z), with e the viscosity, z the correlation length and R close to 1. A cluster of size z and excess density d falls under a pull g at v = D (4 pi/3) z^3 d g/(k T) = (2R/9) d g z^2/e. Setting v = H_L z gives g = (9/(2R)) e H_L/(d z). The heat made in one expansion time is d g v/H_L = d g z per volume; put equal to rho_DE c^2, with d = m rho_DE and z = y c/H_L, this gives a0 = c H_L/(m y). The universal R has gone into the viscosity, and x = m y is free. The false step is the feeding: heat thins as space grows and has positive pressure, and the charge that makes it thins too. A steady rho_DE cannot be kept up in this way. In empty space there is no cluster to fall.

- **Breaks at:** Heat from drifting charge thins with the volume, as does the charge itself, so it cannot maintain a constant vacuum density. *(does not last while space grows)*
- **kappa, granted:** `sqrt(8*pi/3)/x`: 28.9 to 2.89 canonical / 23.9 to 2.39 alt for x from 0.1 to 1; x is x = m y: excess density of the cluster over rho_DE times its size over c/H_L; natural range about 0.1 to 1, not fixed
- **Large number:** cancels: 6 pi = 18.8, from the drag on a sphere; it is absorbed together with the free viscosity and does not reach the result
- **Nearest repair:** None: a source that keeps heat constant would have to be invented, and density and size of the cluster would stay free.
- **Rests on:** That dissipated heat behaves as vacuum energy.
- **Sources:** Kawasaki amplitude: from memory

### 344. Supersymmetry that appears only at the critical point (CRIT-045): DEAD

The route uses supersymmetry that appears by itself at a critical point to forbid a constant. There the effective energy is a square of charges, so its ground state has zero energy. Finish the chain: a small perturbation gives an auxiliary field F and rho_DE c^2 = F^2/2. If F is the push, F = a0/sqrt(4 pi G), then s = 1/2. This is only the ordinary field energy written anew. The false step is the zero. The symmetry is born at long distance; the true energy of the medium is E0 + (charges squared), and E0 comes from short distances, where the symmetry is absent. In the tricritical Ising chain E0 is an ordinary, non-universal number per site that one subtracts. Gravity does not subtract it. The perturbation strength is also free, so even the difference has no fixed size. How F couples to matter is chosen too.

- **Breaks at:** Emergent supersymmetry sets the energy to zero only after a non-universal constant E0 from short distances has been subtracted; that constant is allowed and gravitates. *(nothing forbids an added constant)*
- **kappa, granted:** `sqrt(8*pi)` = 5.01 canonical / 4.14 alt
- **Other readings:** complex auxiliary field, energy F^2 instead of F^2/2: `sqrt(4*pi)` = 3.54 canonical / 2.93 alt
- **Nearest repair:** None: only a symmetry exact at all distances would forbid E0, and the observed world has none.
- **Rests on:** That a long-distance symmetry fixes the absolute zero of energy.
- **Sources:** Emergent supersymmetry of the tricritical Ising point: from memory

### 345. Boundary entropy of a mass in the critical vacuum (CRIT-046): DEAD

The route takes a mass as an impurity whose boundary entropy falls by a fixed number between near and far. The theorem speaks of flows between two fixed ends. Here the far end is not one end: the deep field of a mass M has strength sqrt(G M a0), so there is one end for every M. Compute the work of the push round a point mass, with E = g/a0. The energy per volume near the mass goes as ln(1+E), far away as E^2/2, so the total grows without limit in proportion to the radius: 0.208, 4.33 and 48.9 at 1, 10 and 100 times r_M = sqrt(G M/a0). No finite drop exists. One nearby statement is free of the mass: the mean push energy inside r_M is 0.6226 a0^2/(4 pi G) for every M. Calling this rho_DE c^2 gives a number, but the radius is a choice; at 3 r_M the mean is 0.1144.

- **Breaks at:** The far end of the flow depends on the mass and the work of the push grows without limit with radius, so there is no fixed drop common to all masses. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `sqrt(4*pi/0.622572)` = 4.49 canonical / 3.71 alt
- **Other readings:** mean taken inside three times r_M: `sqrt(4*pi/0.114400)` = 10.5 canonical / 8.66 alt
- **Nearest repair:** The mean push energy inside a sphere of x r_M is the same for all masses, but x is free and nothing makes that mean equal to rho_DE c^2.
- **Rests on:** That all masses share the same two ends of one flow.
- **Sources:** Boundary entropy theorem (Affleck and Ludwig): from memory

### 346. Extraordinary boundary logarithm at the cosmic edge (CRIT-047): DEAD

The route puts a critical bulk behind a horizon that orders the clock, and wants rho_DE from the profile and a0 from the tilt. Two steps are false. First, the logarithmic boundary law holds for order with at least two components that can turn into each other by a compact rotation; the tilt is that rotation at the edge. A single scalar clock has one component and no tilt. If the clock is a time direction, its turns are boosts, which are not compact, and the result was not shown for them. Second, the profile carries no energy. In a scale-symmetric medium with a flat boundary the mean of the stress tensor is zero at every distance: the profile of the order goes as a power of the distance, but its energy contributions cancel. A horizon kept symmetric allows at most a constant fixed by an anomaly, not by the tilt. So there are no two quantities to compare, and no kappa follows.

- **Breaks at:** The logarithmic boundary law needs an order with at least two components and a compact rotation, which a clock lacks, and the profile near a conformal boundary has zero mean energy density. *(the theorem or formula is false or does not apply)*
- **Nearest repair:** None: two or more clock components would bring universal exponents, but still zero energy in the profile and a coupling to G by hand.
- **Rests on:** That the order profile stores an even energy equal to rho_DE.
- **Sources:** Extraordinary-log class for 2 <= N < Nc: looked up, Metlitski, arXiv 2009.05119; vanishing stress tensor at a flat conformal boundary: from memory

### 347. The infinite free energy of nothing: zero-charge log theory (CRIT-048): DEAD

The route uses theories with central charge zero, whose averaged partition function is one, and concludes that no constant can be present. Look at the step. For frozen disorder one averages quantities divided by Z, and arranges this with copies or partner fields so that the total Z is one. This is bookkeeping. The physical free energy is the average of -ln Z of a single copy, it is not zero, and adding a constant to it leaves the bookkeeping Z at one. So nothing is excluded. The number b belongs to the two-point function of the stress tensor's partner t. Its logarithm contains a scale: t can be changed to t + (number) T without changing the theory, so the mean of t has no fixed meaning; in a scale-symmetric state on a plane it is zero. And b is defined in two dimensions, with no known fixed value for a medium with gravity in three. No kappa follows.

- **Breaks at:** Partition function one is a property of the averaging device, not of the physical vacuum: the averaged free energy of one copy is not zero and an added constant is free. *(nothing forbids an added constant)*
- **Nearest repair:** None: in three dimensions there is no established number b, and its logarithm brings an arbitrary scale.
- **Rests on:** That Z = 1 in the averaged theory means zero vacuum energy.
- **Sources:** Logarithmic partner and number b (Gurarie, Cardy): from memory

### 352. Quasi-fixed ratio of two running couplings (CRIT-057): DEAD

The route claims that running couplings forget their start, the vacuum constant too. Take the simplest flow, one scalar with quartic coupling lambda, mass m and vacuum term V, with t the logarithm of the scale: dlambda/dt = 3 lambda^2/(16 pi^2), dm^2/dt = lambda m^2/(16 pi^2), dV/dt = m^4/(32 pi^2). One special ray is V = -m^4/(2 lambda), a pure number indeed. But the general solution is V = -m^4/(2 lambda) + V0, with V0 a constant that never changes. The starting value of the vacuum energy is carried down untouched; a program confirms it. It is negligible beside the ray only if it was chosen small. So the vacuum term is not drawn to a fixed ratio, and an added constant is allowed. Besides, couplings of gravity's strength run by about (energy/Planck energy)^2, which is nothing at cosmic scales. No kappa follows, because the scalar's mass is still free against G.

- **Breaks at:** The vacuum term has no fixed ratio to m^4 that forgets its start: the solution always contains an added constant V0 that does not run. *(nothing forbids an added constant)*
- **Large number:** cancels: 16 pi^2 = 157.9, the one-loop factor; it is common to all flow equations and drops out of the ratio V lambda/m^4 = -1/2
- **Nearest repair:** None: setting V0 = 0 is exactly the choice the row wanted to avoid.
- **Rests on:** That a cosmological constant is attracted to a fixed ratio like a coupling.
- **Sources:** One-loop flow of lambda, m^2 and vacuum term for one real scalar: from memory
- **Second worker:** DEAD. Couplings of gravity's strength do not run noticeably at cosmic scales (about 10^-120 per unit of the logarithm), so the fixed ratio is never approached and the starting values stay. kappa `sqrt(4*pi/x)`: 11.2 to 1.12 canonical / 9.26 to 0.926 alt for x from 0.1 to 10.

### 353. The Fisher-Widom line: from smooth to wavy decay (CRIT-060): DEAD

The route wants space to sit where the correlations of calm charge change from smooth to wavy. Finish it: a ripple n of charge with wavenumber k has flux P = n/k. At load D the push costs (4 pi G/(1-D)^2) n^2/(2 k^2) for ripples along the flux and (4 pi G/(1-D)) n^2/(2 k^2) for ripples across it. Its own gravity gives -4 pi G n^2/(2 k^2). Every term goes as 1/k^2. The stretching of space adds only a rate in time, with no length. So the sum is one pure power of k, its only special point is k = 0, and there are no two decay lengths that could become equal. The dividing line does not exist here, just as the row feared. If one simply declares the two lengths to be c^2/a0 for the push and c/H_L for gravity with stretching, equality gives a0 = c H_L, but that is a choice of lengths and not the theorem.

- **Breaks at:** Push and gravity both give 1/k^2 in the structure factor of the calm charge, so it has no pair of poles at finite depth and no line where two of them are equal. *(the scale drops out, or depends on a body; only in the calm-charge picture)*
- **kappa, granted:** `sqrt(8*pi/3)` = 2.89 canonical / 2.39 alt
- **Other readings:** second length taken as c/sqrt(4 pi G rho_DE) instead of c/H_L: `sqrt(4*pi)` = 3.54 canonical / 2.93 alt
- **Nearest repair:** None without a new length put in by hand, for example a finite range of the push; and nothing would then place nature on the line.
- **Rests on:** That the calm charge has two finite correlation lengths.
- **Sources:** Fisher-Widom condition: from memory

### 354. Growth of the series knows the vacuum energy (CRIT-062): DEAD

Claim: the quantum series of the push diverges, its nearest singularity carries an ambiguity, and the condensate that cancels it is rho_DE. This can be done exactly. In one cell the sum over loads is the integral of exp(-N w) with w = -log(1 - D) - D and N the energy scale a0^2/(4 pi G) times the cell's four-volume over hbar. It equals e^N N!/N^(N+1), so the series is Stirling's. It does diverge factorially, and its Borel singularities lie at 2 pi i times whole numbers; the late terms computed here give 6.2832 for their distance. They sit on the imaginary axis. For real positive N the sum runs along the real axis and meets none of them: the series adds up to the exact answer, with no ambiguity and so nothing for a condensate to cancel. Even if one is granted, its size is exp(-2 pi N), with N about 1e121 for a cell of cosmic size: negligible.

- **Breaks at:** 'Cancelling its ambiguity needs a condensate of definite size.' For the energy of form B the singularities lie at 2 pi i n, off the path of summation, so there is no ambiguity. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(4*pi)*exp(pi*x)`: 3.54 to 82 canonical / 2.93 to 67.8 alt for x from 0 to 1; x is N, action of one cell over hbar: about 1e121 for a0 of order c H_L and a cosmic cell; the range shown is what an effect of order one would need
- **Large number:** comes in: N = c^7/(4 pi G hbar a0^2), about 1e121, standing in an exponent
- **Nearest repair:** None: with the opposite sign of the coupling there would be an ambiguity, but then the push energy has no lowest value.
- **Rests on:** That the series of the push cannot be summed without outside help.
- **Sources:** Stirling series and its Borel singularities at 2 pi i n: from memory, checked by program

### 355. Surface tension measured in correlation volumes (CRIT-063): FREE

Claim: near a critical point the tension s of a wall times the squared correlation length xi over the noise energy is universal, and so is the energy in one correlation volume; the first gives a0, the second rho_DE. Finished: a sheet of mass s/c^2 per area pulls with 2 pi G s/c^2, so s = a0 c^2/(2 pi G). The two universal numbers divide to u = (energy density) xi/s, about 0.27 for the ordinary three-dimensional class, and the noise energy drops out: rho_DE c^2 = u s/xi. So a0 = 2 pi G rho_DE xi/u. One length is left over. Taking xi = c/(x H_L) gives a0 = (3/4) c H_L/(u x). The class of the transition is a second open choice, through u. There are doubts besides: a wall under true tension repels instead of attracting, only the critical part of the bulk energy is universal while an even constant could be added to it, and why every galaxy should feel one wall's pull is not said.

- **kappa:** `0.75*sqrt(8*pi/3)/(0.27*x)`: 8.04 to 0.0804 canonical / 6.64 to 0.0664 alt for x from 1 to 100; x is c/(H_L xi), how many correlation lengths fit in the reach of the vacuum; at least 1, no upper end
- **Other readings:** universal ratio u set to 1 (another class), same free length: `0.75*sqrt(8*pi/3)/x`: 2.17 to 0.0217 canonical / 1.79 to 0.0179 alt for x from 1 to 100
- **Nearest repair:** Setting xi = c/H_L by decree gives about 8 for the ordinary class, but that is a choice of both length and class.
- **Rests on:** That the correlation length of the vacuum is known.
- **Sources:** Universal amplitudes of the three-dimensional Ising class (tension about 0.10 and critical free energy about 0.027 in units of the low-side correlation length): from memory, good to perhaps ten percent
- **Second worker:** FREE. That the correlation length has a definite size compared with the horizon. kappa `0.75*(0.377/0.106)*x*sqrt(8*pi/3)`: 0.0772 to 7.72 canonical / 0.0638 to 6.38 alt for x from 0.01 to 1.

### 360. Universal wall whose thickness is its own horizon length (CRIT-071): DEAD

The route joins a universal critical wall with the rule that its thickness is c^2/a0. Call tension s, thickness b, and R the universal number: bulk energy = R s/b. With a0 = 2 pi G s/c^2 and b = c^2/a0 one gets rho_DE c^2 = R a0^2/(2 pi G), so the s of the brief is 2 R and kappa = sqrt(2 pi/R). In the three-dimensional Ising class, ordered side, the singular free energy times b^3 is 0.0263, and tension times b^2 is 0.103, so R = 0.256. The algebra holds. But the singular part is what remains after a smooth background is subtracted. The background is real energy, and gravity weighs it, so an added constant is not excluded. The singular part is also negative. Thickness equal to one screening length is chosen; m lengths turn R into R/m. A relativistic wall moreover repels instead of attracting.

- **Breaks at:** Dropping the smooth part of the free energy is a definition of the singular part, not a law that forbids a constant; empty space would weigh both. *(nothing forbids an added constant)*
- **kappa, granted:** `sqrt(2*pi/((0.00487/(0.10994*0.89006*1.89006))/(0.387/1.939**2)))` = 4.96 canonical / 4.1 alt
- **Other readings:** thickness x screening lengths, x not fixed: `sqrt(2*pi*x/0.256)`
- **Nearest repair:** None: with the constant set to zero by hand the thickness in units of c^2/a0 is still a free number.
- **Rests on:** That only the singular part of the energy gravitates.
- **Sources:** Ising ratios Q_- = 0.00487, f_+/f_- = 1.939, alpha = 0.10994: looked up, Hasenbusch, arXiv 1004.4983; tension times f_+^2 = 0.387: from memory

### 362. Ripening fed by space that refills itself (CRIT-074): DEAD

The route lets drops ripen while new volume feeds them. Take transfer at speed c: a drop of radius r changes as c (1 - r_c/r), minus H_L r because space stretches away from it. Asking for the double root, as in the classic ripening theory, gives c^2 = 4 c H_L r_c, so r_c = c/(4 H_L). Pressure balance 2 s/r_c = rho_DE c^2 and wall pull a0 = 2 pi G s/c^2 give a0 = pi G rho_DE r_c = (3/32) c H_L. This is a definite number, but it rests on the chosen speed c and on a false claim: that an added constant is grown away. Growth of volume cannot relax a vacuum energy. Its density stays the same however much space is made; that is what pressure -rho c^2 means. An added constant only makes space grow faster. Walls of horizon size would besides leave strong unevenness in the background light.

- **Breaks at:** Growth does not restore a set pressure: a constant vacuum density is unchanged by making volume, so an added constant is never grown away. *(nothing forbids an added constant)*
- **kappa, granted:** `(3/32)*sqrt(8*pi/3)` = 0.271 canonical / 0.224 alt
- **Other readings:** balance taken at the largest steady drop c/(2 H_L) instead of the critical one: `(3/16)*sqrt(8*pi/3)` = 0.543 canonical / 0.449 alt
- **Nearest repair:** If the constant is set aside by hand, the ripening number still hangs on the transfer speed and transfer law, both chosen.
- **Rests on:** That space makes volume in reply to a pressure and so relaxes to -rho_DE c^2.
- **Sources:** Solvability by double root (Lifshitz, Slyozov, Wagner): from memory

### 363. Three-phase coexistence predicts where the push lets go (CRIT-075): DEAD

The route wants common tangents among calm charge, moving charge and empty space to fix both the release pull and rho_DE. Calm charge costs W(P), which is convex; moving charge has no push, so its energy does not depend on P. A line touching both exists only at P = 0. At equal strength E instead of equal flux, the condition is (a0^2/(4 pi G)) (E - ln(1+E)) = energy gap between the phases. That is one equation for two unknowns, E and gap. The second condition, moving charge against empty space, contains the rest energy per charge, which is free. It also fails outright for cold moving charge, whose pressure is zero while the vacuum's is -rho_DE c^2. Finally, the row says itself that a shared constant lifts all phases together. Then the tangents know only gaps and never the height rho_DE. Granting gap = rho_DE c^2 leaves s = E - ln(1+E).

- **Breaks at:** Common tangents fix only differences between the phases; a constant shared by all three, which is what rho_DE is, moves no tangent and is therefore not determined. *(nothing forbids an added constant)*
- **kappa, granted:** `sqrt(4*pi/(x-log(1+x)))`: 102 to 51.8 canonical / 84.2 to 42.8 alt for x from 0.05 to 0.1; x is x = E, the strength of the push at release in units of a0; not fixed by the row, measured value quoted in the row 0.074
- **Nearest repair:** With gap = rho_DE c^2 put in, one relation remains and kappa hangs on the release strength: a trade of one unknown for another.
- **Rests on:** That phase coexistence can see the common energy of all phases.

### 365. Gravity always leaves one layer critical (CRIT-077): DEAD

The route says that round every mass one layer of the vacuum is critical, and that a0 is the pull at which the layer is as thick as its fluctuation length. In real fluids the layer is defined by this very equality. Pressure changes by (density) g z over a height z, the correlation length goes as xi = xi0 (density g z/p_c)^(-n), and the layer is the z with z = xi(z). There is one solution for every pull g: weaker pulls make thicker layers. So the condition picks no pull. Moreover, neither ingredient is there: W is convex, so form B's medium has no critical point, and the vacuum's pressure is the same everywhere. If one gives the medium a fixed fluctuation length instead, c/sqrt(4 pi G rho_DE), and takes thickness = p_c/(density g) = c^2/g, equality gives a0^2 = 4 pi G rho_DE c^2. That length is a choice.

- **Breaks at:** Thickness equal to the layer's own fluctuation length is met by a suitable layer at every pull, so it singles out no a0. *(true for every a0)*
- **kappa, granted:** `sqrt(4*pi)` = 3.54 canonical / 2.93 alt
- **Other readings:** fixed fluctuation length taken as c/H_L: `sqrt(8*pi/3)` = 2.89 canonical / 2.39 alt
- **Nearest repair:** A fixed length in place of the layer's own one gives a number, but only by choosing that length.
- **Rests on:** That a self-consistent layer exists for one pull only.
- **Sources:** Rounding of a critical fluid by gravity: from memory

### 366. First drop takes a fixed share of the excess (CRIT-078): DEAD

The route says that a first drop of calm charge must hold a fixed share of the excess, and that this ties a0 to rho_DE. The theorem is right: the least of l^(2/3) + Delta (1-l)^2 leaves zero at Delta_c = 2^(4/3)/3 = 0.840, and there the drop holds l = 1/2 of the excess. Put it into a patch of radius L = c/H_L, with an excess energy rho_DE c^2 per volume. If all of it would fill the part f of the patch, and the drop's skin costs (a0^2/(4 pi G)) w b for a skin of thickness b, then the balance reads rho_DE c^2 L/3 = Delta_c f^(2/3) w b a0^2/(4 pi G). So s = 2^(4/3) x with x = f^(2/3) w b/L. Nothing fixes x. Worse, the excess is conserved charge and thins as space grows, while rho_DE stays. So the balance is passed at one moment only. Empty space also has no softness against charge: its pressure is always -rho_DE c^2.

- **Breaks at:** The sharp point is taken as a lasting state of space, but the excess calm charge thins with the volume while rho_DE does not, so the balance holds at one moment only. *(does not last while space grows)*
- **kappa, granted:** `sqrt(4*pi/(2**(4/3)*x))`: 22.3 to 2.23 canonical / 18.5 to 1.85 alt for x from 0.01 to 1; x is x = f^(2/3) w b H_L/c: part of the patch the excess could fill, times skin cost, times skin thickness over the size of the patch; anything up to about 1
- **Nearest repair:** None: a drop kept for ever at its birth point needs charge that does not thin, and even then the thickness and the excess stay free.
- **Rests on:** That the universe sits for ever exactly where the first drop appears.
- **Sources:** Drop share 2/(d+1) and Delta_c = (1/d)((d+1)/2)^((d+1)/d): looked up, Biskup, Chayes and Kotecky, arXiv math/0212300 and math-ph/0207012

### 369. Critical point that volume will not allow (CRIT-081): DEAD

The route turns the letting go of the push into a jump by coupling it to the volume of space. The Larkin-Pikin argument: the energy K e^2/2 + b e S, with e the volume change, K the bulk stiffness and S the critical energy, is least at e = -b S/K. What remains is -(b^2/(2K)) S^2, an attraction of S with itself over the whole volume. If the specific heat diverges, this attraction makes the change a jump. In Einstein's equations the volume mode has negative energy, so K < 0. Removing it by its own equation gives +b^2 S^2/(2|K|), a repulsion. This smooths the change: it stays continuous, only with altered exponents. Then there is no energy step, and rho_DE would be zero. The word 'always' is also too strong, since the theorem needs a diverging specific heat, and the letting go is a threshold put in by hand with no known exponent.

- **Breaks at:** Gravity's volume mode has the opposite sign of a bulk stiffness; eliminating it gives a repulsive term, which removes the jump instead of making it. *(wrong sign, or bends the law the wrong way)*
- **Nearest repair:** None with Einstein gravity; with an ordinary positive stiffness the jump exists but its size depends on that stiffness and on b.
- **Rests on:** That the volume of space responds like an elastic bulk.
- **Sources:** Larkin-Pikin elimination: from memory

### 370. Back-field that keeps a wall on the brink (CRIT-082): DEAD

The route compares the border of calm space with a magnetic wall held at the brink by its own stray field. A wall is pinned because its energy changes from place to place; the pinning force is the slope of that energy. Finish it: threshold pressure = v rho_DE c^2, with v the relative unevenness of the vacuum energy over the pinning length. The push at its cap delivers a0^2/(4 pi G). So rho_DE c^2 = a0^2/(4 pi G v), s = 1/v and kappa = sqrt(4 pi v). A cosmological constant is perfectly even, so v = 0: it pins nothing, and the threshold vanishes. The back-field does keep a wall near its threshold, but only near whatever threshold there is. Expansion also lowers the flux at the border instead of raising it, since calm charge thins. With pinning put in by hand, v and the kind of disorder stay free.

- **Breaks at:** A constant, even vacuum energy cannot pin a border: pinning needs energy that varies from place to place. *(empty space does not do what the row needs)*
- **kappa, granted:** `sqrt(4*pi*x)`: 0.354 to 3.54 canonical / 0.293 to 2.93 alt for x from 0.01 to 1; x is x = v, relative unevenness of the vacuum energy that pins the border; zero for a true constant, at most about 1
- **Nearest repair:** None: an uneven vacuum would no longer be the constant rho_DE, and its unevenness would be a new free number.
- **Rests on:** That rho_DE acts as a pinning energy.
- **Sources:** Stray-field picture of soft magnets: from memory

### 371. One shared sum fills the lowest wave (CRIT-083): DEAD

The route lets the clock have unit length only on average over a slice; a shared multiplier then sticks at the edge of the spectrum and is rho_DE. Finish it. The multiplier equals the stiffness of the softest wave: rho_DE c^2 = b c^4 k^2/(8 pi G), with b the clock's stiffness and k = n H_L/c on a patch of size c/H_L. Since H_L^2 = 8 pi G rho_DE/3, this says b n^2 = 3: a condition on the clock's stiffness, with a0 absent. Small push waves cannot bring a0 in, for W = 2 pi G P^2 when the load is small. In a boundless space k goes to zero and the multiplier vanishes. The step to a0 is thus missing. If one grants that the filled wave stands at the cap D = 1 with the small-load energy a0^2 D^2/(8 pi G), and calls that rho_DE c^2, then s = 1/2. This is a decree. The full W at D = 1 is infinite.

- **Breaks at:** The multiplier stuck at the edge depends only on the clock stiffness and the size of the patch; a0 drops out, because push waves of small load contain G but not a0. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `sqrt(8*pi)` = 5.01 canonical / 4.14 alt
- **Nearest repair:** None: taking the cap to end the filling gives infinite energy with the true W, so another cut would have to be chosen.
- **Rests on:** That the edge of the spectrum knows about a0.
- **Sources:** Sticking of the multiplier in the spherical model (Berlin and Kac): from memory

*Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled.*
