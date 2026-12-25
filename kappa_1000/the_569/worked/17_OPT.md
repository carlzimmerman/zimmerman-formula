# Optimisation, control, inference: the short workings

29 routes. What each one claims in full: [list](../../list/17_OPT.md). What the words mean, how far this can be trusted, and what came out of all 569: [front page](../README.md). kappa "granted" is the number that would follow if the broken step were let through; it predicts nothing.

### 819. Optimal regulator margins of the push (OPT-004): DEAD

The route takes the push as the cheapest feedback on r'' = H^2 r + u. With cost Q r^2 + R u^2 and x = Q/(R H^4), the Riccati equation gives u = -(1 + sqrt(1 + x)) H^2 r - sqrt(2 (1 + sqrt(1 + x))) H dr/dt. The closed loop has rate (1 + x)^(1/4) H; for cheap effort, x = 0, it is H itself. If that rate were a0/c, kappa = sqrt(8 pi/3) (1 + x)^(1/4), with the weight x free. But the best feedback always contains a term in the speed, a friction. The push comes from an energy W(|P|) that depends on position alone and has none. The row's own test shows it: with u = -k r one has 1 + L(i w) = 1 - k/(w^2 + H^2), smaller than one in size at every high frequency for every k above zero. Kalman's inequality fails, so the push is not the optimal regulator of any such cost.

- **Breaks at:** The push is a force from an energy, without friction, and violates |1 + L| >= 1 at high frequency for every stiffness, so it is not the cost-minimising feedback of any quadratic cost. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(8*pi/3)*(1+x)**(1/4)`: 2.89 to 5.27 canonical / 2.39 to 4.36 alt for x from 0 to 10; x is weight of displacement against effort, Q/(R H^4); any positive number, 0 to 10 shown
- **Other readings:** least effort alone, x = 0: `sqrt(8*pi/3)` = 2.89 canonical / 2.39 alt
- **Nearest repair:** None: adding the friction the regulator needs changes the theory, and the relative weight of the two costs still has to be chosen.
- **Rests on:** That the push is an optimal regulator.
- **Sources:** ['Linear quadratic regulator and return difference inequality (Kalman): from memory; the Riccati equation was solved here']

### 820. Small gain round the vacuum-push loop (OPT-005): DEAD

The route sets the product of two gains to one. Work it out at load D = E/(1 + E). From H^2 = 8 pi G rho/3, a change of push energy a0 E dP changes H by 4 pi G a0 E dP/(3 H c^2). In turn the tide H^2 r, with r = y c/H held fixed, gives E = y c H/a0 and dP/dH = (a0/(4 pi G)) (2 E/H)/(1 + E)^2. The product is (2/3) y^2/(1 + E)^2. For every patch inside the horizon, y up to 1, it stays below 2/3 for every a0: the edge is never reached and no number follows. For uniform fields P = 0 and both gains vanish, as the row feared. The theorem is misread as well. It says that a product below one is enough for stability; it does not say that a product above one is unstable. So one is not an edge at which anything must happen, and nothing drives the state there.

- **Breaks at:** The small gain theorem gives a sufficient condition and not a necessary one, so a product of one is not the edge of stability; here the product also stays below 2/3 for every a0. *(the theorem or formula is false or does not apply)*
- **Nearest repair:** None: the product reaches one only for patches beyond the horizon.
- **Rests on:** That a loop gain of one marks a real edge.
- **Sources:** ['Small gain theorem: from memory; the gains were worked out here']

### 821. Most probable flux history at fixed mean flux (OPT-008): DEAD

The route gives each unit of charge two states, passing flux or waiting. With E the ratio of the two rates, the share of passing time is E/(1 + E), which is the law. The path entropy per step is S = ln(1 + E) - E ln(E)/(1 + E), at most ln 2 at E = 1. To make an energy density of it one needs an action per step, a cell and a step time. With Planck's constant, cell c^2/a0 and time c/a0 the energy is of order hbar a0^4/c^7, which is smaller than a0^2/G by more than 120 powers of ten. With the action of one cell of push instead, rho_DE c^2 = S a0^2/(4 pi G), and kappa = sqrt(4 pi/S); at E = 1 that is 4.26. But in empty space there is no charge and no flux: E = 0 and S = 0, so the caliber vanishes just where rho_DE is needed. In continuous time S depends on the length of the step.

- **Breaks at:** In empty space nothing passes flux, so E = 0 and the path entropy per step is exactly zero; it cannot be the vacuum's energy. *(empty space does not do what the row needs)*
- **kappa, granted:** `sqrt(4*pi/(log(1+x)-x*log(x)/(1+x)))`: 6.42 to 6.42 canonical / 5.31 to 5.31 alt for x from 0.1 to 10; x is ratio E of the two rates in the vacuum; nothing fixes it, natural range about 0.1 to 10
- **Other readings:** largest path entropy, E = 1: `sqrt(4*pi/log(2))` = 4.26 canonical / 3.52 alt
- **Large number:** chosen: about 10^120, the ratio of push energy to hbar a0^4/c^7, if Planck's constant is used
- **Nearest repair:** None: only a nonzero load in empty space and a chosen action per step would leave a number, and both are put in by hand.
- **Rests on:** That path entropy is an energy, with a unit of action nobody supplies.
- **Sources:** ['Maximum caliber for a two-state process: from memory']

### 827. Steady error of the best running estimate (OPT-021): DEAD

The route takes rho_DE as the least error of a follower that tracks a changing pull through noise. For a signal drifting as dy/dt = H y + drive, with drive strength q and measuring noise n, the steady Riccati equation 2 H p + q - p^2/n = 0 gives p = n (H + sqrt(H^2 + q/n)). With drift from expansion alone, q = 0, p = 2 H n. Write n = x a0 c, the only natural unit, and count the error as field energy, p/(8 pi G) = rho_DE c^2 = 3 H^2 c^2/(8 pi G). Then a0/(c H) = 3/(2 x), with x free. But where should noise come from? The charge is a field and not a collection of grains, and its flux follows the balance equation exactly, so n = 0 and p = 0. In empty space there is moreover neither charge nor a changing pull: nothing follows and nothing is followed.

- **Breaks at:** Empty space holds no charge that follows a pull and no noise in its flux; the error of the estimate is therefore zero and not rho_DE c^2. *(empty space does not do what the row needs)*
- **kappa, granted:** `sqrt(8*pi/3)*3/(2*x)`: 43.4 to 0.434 canonical / 35.9 to 0.359 alt for x from 0.1 to 10; x is noise strength of the flux in units of a0 c; unknown, about 0.1 to 10
- **Nearest repair:** Quantum noise of the field could replace the graininess, but then Planck's constant enters and the energy falls short by many powers of ten.
- **Rests on:** That the flux in empty space carries noise of a definite strength.
- **Sources:** ['Stationary Kalman-Bucy equation: from memory']

### 828. Data rate needed to hold a stretching space (OPT-022): DEAD

The route holds a lump against stretching as a controller holds an unstable machine, which needs information faster than the sum of the unstable rates. In vacuum space a displacement obeys x'' = H^2 x, one growing mode of rate H in each direction, so 3 H nats per second. Give the signal a bandwidth a0/c and a signal-to-noise ratio x: the rate is (a0/c) ln(1 + x). Setting them equal gives a0 = 3 c H_L/ln(1 + x) and kappa = 3 sqrt(8 pi/3)/ln(1 + x). But the premises fail. The theorem speaks about a controller that learns the state through a noisy or narrow channel. A bound lump is held by a still force that depends directly on position; no message is sent and none is needed, as for a marble in a bowl. Nor is a0 a limit of sharpness: g = sqrt(a0 g_N) turns arbitrarily small pulls into definite, even enlarged, answers. Finally the theorem gives a lower limit, so all larger a0 pass.

- **Breaks at:** The data-rate theorem concerns control through a limited channel; a lump bound by a static force needs no channel, and the static law has no bandwidth a0/c since it answers to arbitrarily small pulls. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `3*sqrt(8*pi/3)/log(1+x)`: 12.5 to 1.88 canonical / 10.4 to 1.55 alt for x from 1 to 100; x is signal-to-noise ratio of the pull, natural range 1 to 100
- **Other readings:** one direction only: `sqrt(8*pi/3)/log(1+x)`: 4.18 to 0.627 canonical / 3.45 to 0.518 alt for x from 1 to 100
- **Nearest repair:** None: ordinary binding in expanding space gives a density condition for each lump, not a condition on a0.
- **Rests on:** That the pull is a message with bandwidth a0/c.
- **Sources:** Data-rate theorem and channel capacity: from memory

### 829. Information and error bound together in a drift (OPT-023): FREE (worked in full before; a row with a known outcome)

In white noise the information gained obeys dI/dsnr = (estimation error)/2. The route reads information as push energy and the error at zero load as the energy of the vacuum. In units of a0^2/(4 pi G) the push energy is w = ln(1+E) - E/(1+E), with E = g/a0. The error must start at the variance of the signal and only fall. Taking snr = E, as the row writes, gives error 2E/(1+E)^2, which rises from zero: impossible. The load D or D^2 fails too. The honest repair is snr = E^2, a ratio of powers; then error = 1/(1+E)^2, which starts at 1, only falls and stays under the Gauss limit 1/(1+E^2). So a signal with this W is not excluded; I did not construct it. But the identity holds between pure numbers. How many joules one unit of information or error stands for, and how much a0^2 one unit of snr means, are the noise density, which nothing fixes. With zero-load error energy x a0^2/(4 pi G), kappa = sqrt(4 pi/x). Taking both units as one gives sqrt(4 pi), but that is a choice.

- **kappa:** `sqrt(4*pi/x)`: 5.01 to 3.54 canonical / 4.14 to 2.93 alt for x from 0.5 to 1; x is x is the zero-load error energy in units of a0^2/(4 pi G), set by the noise density; 0.5 to 1 if both units are taken as one
- **Other readings:** snr = E^2, error itself as energy: `sqrt(4*pi)` = 3.54 canonical / 2.93 alt; snr = E^2, half the error, as it stands in the identity: `sqrt(8*pi)` = 5.01 canonical / 4.14 alt
- **Nearest repair:** With snr = E^2 instead of E the shape of W passes the known conditions, but the noise density stays free.
- **Rests on:** That the vacuum's energy is the estimation error of a charge reading the pull, in the same energy units as W.
- **Sources:** Identity of Guo, Shamai and Verdu, and that the error falls with snr and lies under the Gauss value: from memory

### 830. Fastest crossing with a capped thrust (OPT-024): DEAD

The route returns displaced charge in least time: full thrust a0, then full brake, against the stretch H^2 r. In units of 1/H, with u = a0/H^2 and start r0 at rest, matching at the switch gives sinh(t1 + t2) = 2 sinh(t1). For a total time 1/H, sinh(t1) = sinh(1)/2, and r0/u = 1 + cosh(1) - sqrt(4 + sinh(1)^2) = 0.2234. So a0 = 4.477 H^2 r0. With r0 = x c/H, kappa = 12.96 x, and x is not given by anything. The chain itself is false: charge follows an action, not least time. For a small displacement the push is a spring of stiffness 4 pi G rho_c, so the true motion passes the centre after a time that does not depend on r0, and does not stop there; the least-time path takes a time growing as sqrt(r0) and stops dead. The push also has no cap on its strength: E = D/(1 - D) has no upper end, only the flux is capped.

- **Breaks at:** Charge obeys an action and not least time: near rest its return time is independent of the displacement, while a full-thrust orbit takes a time growing as its square root and ends at rest. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(8*pi/3)*x/(1+cosh(1)-sqrt(4+sinh(1)**2))`: 1.3 to 13 canonical / 1.07 to 10.7 alt for x from 0.1 to 1; x is largest calm displacement in units of c/H; anything from 0 to 1
- **Nearest repair:** None: with the true motion the condition fixes the charge density against H^2 and not a0.
- **Rests on:** That the push steers charge home in the shortest time.
- **Sources:** ['Bang-bang control with one switch (Pontryagin): from memory; the orbit was integrated here']
- **Second worker:** DEAD. The flux is capped but the force is not: E = D/(1-D) grows without limit as the load nears 1, so the control is unbounded and there is no shortest return time. kappa `x*sqrt(8*pi/3)/(1-2*exp(-asinh(sinh(1)/2))+exp(-1))`: 0.13 to 13 canonical / 0.107 to 10.7 alt for x from 0.01 to 1.

### 831. Empty space as the turnpike of a long history (OPT-025): DEAD

The route reads cosmic history as a long optimal path that lingers at de Sitter space with a uniform push energy, fixed by making the running cost stationary. Write the energy density as rho + W(D), with a uniform flux thinning as D ~ 1/a^2. Its pressure is p_W = -W + (2/3)(a0^2/(4 pi G)) D E. A steady state needs dH/dt = -4 pi G (rho + p)/c^2 = 0 (densities here in energy units), so D E = 0, hence D = 0 and W = 0. The hoped-for equation says the load is nought. This agrees with symmetry: a uniform calm state has div P = 0 and no preferred direction, so P = 0. What remains is H^2 = 8 pi G rho/3, a steady state that exists for every rho whatever, and a0 is not in it. It is true that an added constant moves the steady state, but it only leads to another steady state as good. No number follows.

- **Breaks at:** There is no uniform push energy in the steady state: isotropy and the condition rho + p = 0 both force the load to zero, so a0 is absent from the equation. *(empty space does not do what the row needs)*
- **Nearest repair:** None: any nonzero uniform flux has rho + p above zero and thins away.
- **Rests on:** That a homogeneous steady state can carry push energy.
- **Sources:** ['Turnpike theorem: from memory']

### 836. Largest uncertainty a push loop can survive (OPT-039): DEAD

The route treats stretching space as an unstable plant 1/(s^2 - H^2) and the push as the controller with the largest stability margin. Solving both Riccati equations (time in 1/H, output scaled by y against input) gives the regulator stiffness 1 + sqrt(1 + y^2) and margins 0.025, 0.195 and 0.360 at y = 0.1, 1 and 10. The best controller's own static stiffness is 1.335, 1.497 and 5.05 H^2. If that stiffness were (a0/c)^2, then a0/(c H) = 1.16, 1.22 and 2.25, and kappa = 3.34, 3.54 and 6.50. So the scaling y already leaves the number open. The chain breaks earlier, however. Near rest the energy of the push is W = (a0^2/(4 pi G)) D^2/2 with D = 4 pi G |P|/a0, which is 2 pi G P^2: a0 has cancelled. The restoring stiffness on charge of density rho_c is 4 pi G rho_c. A linear loop sees only this, so its optimum fixes rho_c against H^2 and says nothing about a0.

- **Breaks at:** The controller is not a linear push with rate a0/c: for small loads the stiffness of the push is 4 pi G times the charge density, with no a0 in it. *(the scale drops out, or depends on a body; only in the calm-charge picture)*
- **kappa, granted:** `sqrt(8*pi/3)*sqrt(x)`: 3.34 to 6.5 canonical / 2.76 to 5.37 alt for x from 1.34 to 5.05; x is static stiffness of the best controller in units of H^2, which hangs on the scaling of output against input; 1.34 to 5.05 for scalings 0.1 to 10
- **Other readings:** scaling of output against input taken as 1: `sqrt(8*pi/3)*1.22336` = 3.54 canonical / 2.93 alt
- **Nearest repair:** None: a0 lives only in the bend of the law, which linear margin theory does not see; with a0/c put in by hand the input-output scaling stays free.
- **Rests on:** That the linear gain of the push is set by a0.
- **Sources:** ['Normalised coprime factor margin and its controller (Glover and McFarlane): from memory']

### 841. Fair division of a shared field energy (OPT-046): DEAD

The route shares the cross energy of galaxy and horizon by Shapley's rule. For two members the rule gives each one half of the cross term, always. So the vacuum's part equals the charge's part by construction, and says nothing about a ratio. To have a cross term at all the horizon must bring its own flux, but flux comes only from calm charge; empty space has none, so the cross term is zero. The rule on idle members then gives empty space exactly nothing, against the wish that it get rho_DE c^2. If a horizon flux is put in by hand, the cross energy grows with the galaxy's mass, so rho_DE would differ from galaxy to galaxy. Granting that both bring the same load x, aligned, the half cross energy is W(2x)/2 - W(x), so s = ln(1 - x) - ln(1 - 2x)/2 and kappa = sqrt(4 pi/s), with x free below 1/2.

- **Breaks at:** The horizon has no flux of its own, because empty space makes no push; the cross energy is zero, and the rule for idle members then gives the vacuum nothing. *(empty space does not do what the row needs)*
- **kappa, granted:** `sqrt(4*pi/(log(1-x)-log(1-2*x)/2))`: 45 to 4.77 canonical / 37.2 to 3.94 alt for x from 0.1 to 0.45; x is equal load brought by charge and by horizon, natural range 0.1 to 0.45 (below 1/2)
- **Nearest repair:** None: with a flux put in by hand the share depends on the galaxy's mass.
- **Rests on:** That the horizon is a member with its own flux.
- **Sources:** Shapley value of a two-member game: from memory

### 842. Vacuum energy as the constant of a crowd game (OPT-047): DEAD

The route takes cold charge as a crowd whose members avoid congestion. The steady equations are -nu Lap u + |grad u|^2/2 + lambda = F(m), together with conservation of the crowd and total m = 1. Lambda is the energy per parcel and should give rho_DE. On a closed three-sphere the uniform state m = 1/volume, u = constant solves them, and lambda = F(mean density). When F rises with density the solution is unique (Lasry and Lions), so there is no other state to find. Two things go wrong. Replace F by F + C: m and u stay the same and lambda becomes lambda + C, so fixing the total of m does not forbid an added constant. And for the push itself F must come from the flux, with div P = charge above its mean; in the uniform state P = 0, so W = 0 and the push part of lambda is zero. No relation between a0 and rho_DE results.

- **Breaks at:** Normalising m does not fix the zero of lambda: adding a constant C to F leaves m and u unchanged and shifts lambda by exactly C. *(nothing forbids an added constant)*
- **Nearest repair:** None: with F set to zero for the uniform crowd, lambda is zero too, and uniqueness rules out a second state.
- **Rests on:** That the eigenvalue lambda has a zero of its own.
- **Sources:** ['Ergodic mean-field game system and uniqueness for increasing F: from memory']

### 843. Cost of staying calm forever (OPT-048): DEAD

The route balances the rate lambda at which a wandering load reaches the cap against the rate 3 H at which space grows. For a load wandering in the ball |D| < 1 with diffusion rate x a0/c, no drift and an absorbing wall, the slowest decay is lambda = pi^2 x a0/c. Then a0/(c H) = 3/(pi^2 x), and kappa = 0.88/x with x free. With the drift from W and noise strength theta, the factor pi^2 falls to 8.44, 6.05 and 4.59 at theta = 5, 2 and 1.5, and to zero at theta = 1 or less: the wall is then never reached. The balance itself is wrong. Calm charge is conserved, thins as space grows, and does not become calm again once loose. Growth therefore makes no new calm charge. Its density falls as exp(-(3 H + lambda) t): the two rates add and cannot cancel, so no steady calm vacuum exists for any lambda above zero.

- **Breaks at:** Expansion does not make new calm charge: it thins the old at 3H, so loss and growth add up in the density and can never balance. *(does not last while space grows; only in the calm-charge picture)*
- **kappa, granted:** `3*sqrt(8*pi/3)/(pi**2*x)`: 8.8 to 0.088 canonical / 7.27 to 0.0727 alt for x from 0.1 to 10; x is diffusion rate of the load in units of a0/c; unknown, about 0.1 to 10
- **Nearest repair:** Only if new space were born already calm would the balance hold, and then the noise strength of the load would still have to be chosen.
- **Rests on:** That growing space supplies fresh calm volume.
- **Sources:** ['Staying probability and lowest eigenvalue (Donsker and Varadhan): from memory']
- **Second worker:** DEAD. The balance needs a vacuum filled with calm charge that growing space renews at 3H. Empty space has none, and calm charge is conserved and thins out, so loss and growth do not balance. kappa `3*sqrt(8*pi/3)/(pi**2*x-6.9-1.6/x)`: 1.27 to 0.0948 canonical / 1.05 to 0.0783 alt for x from 1.5 to 10.

### 844. Sign rules for a field and its spectrum (OPT-049): DEAD

The route bounds from below the product of two radii: beyond the first the correlation of the push field keeps its sign, beyond the second its spectrum does. The theorem exists, but its conditions matter. In the version with opposite signs, one function must end up positive although the total of its transform does not favour it: the transform must be zero or negative at the origin. A power spectrum S(k) is positive everywhere, and the correlation at zero distance is its integral, above zero. The condition fails, and so does the bound. Example in three dimensions: S = k^2 exp(-k^2) is never negative, so its radius is zero; its correlation goes as (3/2 - r^2/4) exp(-r^2/4), positive within sqrt 6 and negative beyond. The product is zero. If the bound were granted, the best known value in three dimensions follows from the sphere packing bound 0.7797: r k = 8.19. With r = c^2/a0 and k = H/c this gives a0/(c H) = 0.122 and kappa = 0.35.

- **Breaks at:** The sign theorem does not apply to a correlation and its power spectrum: the spectrum is positive everywhere and the correlation is positive at zero, which breaks the theorem's condition, and k^2 exp(-k^2) shows that the product can be zero. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(8*pi/3)/(2*pi*(6*0.77974/pi)**(2/3))` = 0.353 canonical / 0.292 alt
- **Other readings:** product turned round: r = c/H and k = a0/c^2: `sqrt(8*pi/3)*2*pi*(6*0.77974/pi)**(2/3)` = 23.7 canonical / 19.6 alt; k counted in cycles and not in radians: `sqrt(8*pi/3)/(6*0.77974/pi)**(2/3)` = 2.22 canonical / 1.83 alt
- **Nearest repair:** None: for true correlations there is no lower bound, and nothing would make the vacuum meet one.
- **Rests on:** That correlation and spectrum of the push fall under the sign theorem.
- **Sources:** ['Sign uncertainty, the opposite-sign version and its link to the linear programming bound for sphere packing: from memory', 'Linear programming bound 0.77974 on packing density in three dimensions: from memory']
- **Second worker:** DEAD. The theorem needs a sign at zero separation that a positive spectrum violates. The spectrum k^2 exp(-k^2) meets both of the row's conditions and has radius product zero, so there is no lower bound to saturate. kappa `sqrt(8*pi/3)/(2*pi*x)`: 0.461 to 0.341 canonical / 0.381 to 0.282 alt for x from 1 to 1.35.
- **Second worker:** DEAD. The theorem needs both functions to be non-positive at the origin (or the matching twin condition). A power spectrum positive everywhere is outside it, and k^2 exp(-k^2) shows that the product of radii can then be zero. kappa `sqrt(8*pi/3)/(2*pi*x)`: 0.921 to 0.329 canonical / 0.761 to 0.272 alt for x from 0.5 to 1.4.

### 846. States that fit in a patch and a band (OPT-052): DEAD

The route counts wave patterns that fit both in a ball of radius R = c/H and in the band of wavelengths above c^2/a0, and asks that the best one lie half inside. For longitudinal fields (gradients) of angular order l the overlap matrix mixes the spherical Bessel functions of order l - 1 and l + 1. The largest eigenvalue reaches one half at R K = 3.686 for l = 0, 4.462 for l = 1 and 5.358 for l = 2. With K = 2 pi a0/c^2 this gives a0/(c H) = 0.587 and kappa = 1.70; with K = a0/c^2 it gives 10.7. The first step fails, however. The law switches at a pull, not at a length: the push is at work in a galaxy at ten kiloparsecs, a few million times less than c^2/a0. A push confined to wavelengths above c^2/a0 would leave galaxies plain Newton. One half is only a mark on a smooth curve from 0 to 1; nothing happens there.

- **Breaks at:** The push does not act only on wavelengths above c^2/a0; the measured law sets in at a pull a0, on galaxy scales a few million times shorter. *(gives another law of galaxies)*
- **kappa, granted:** `sqrt(8*pi/3)*3.68638/(2*pi)` = 1.7 canonical / 1.4 alt
- **Other readings:** band edge taken as wavenumber a0/c^2: `sqrt(8*pi/3)*3.68638` = 10.7 canonical / 8.82 alt; lowest pattern of order l = 1: `sqrt(8*pi/3)*4.46166/(2*pi)` = 2.06 canonical / 1.7 alt
- **Large number:** chosen: a few 10^6, the ratio of c^2/a0 to the size of a galaxy; it refutes the row and is not in the number
- **Nearest repair:** None: without the length cut there is no band, and the value one half would remain a convention.
- **Rests on:** That the push is confined to wavelengths longer than c^2/a0.
- **Sources:** ['Concentration operator of Slepian and Landau: from memory; the longitudinal version was built here', 'c^2/a0 against galaxy sizes, order of magnitude: from memory']

### 848. Integral action wipes out a constant vacuum (OPT-054): DEAD

The route lets calm charge integrate the misfit of the expansion, so that any vacuum constant is erased and only a lag remains. Write the stored answer as z, with dz/dt = k (d - z) - 3 H z, where d is the bare constant, k = a0/c the gain, and 3 H the thinning that the row itself puts in. At rest z = k d/(k + 3 H), so what is left is d - z = d/(1 + k/(3 H)). This is a fixed share of the constant. A store that leaks is no integrator; the theorem needs a memory that keeps exactly. If a share x of the bare constant is left, a0/(c H) = 3 (1/x - 1) and kappa = 3 sqrt(8 pi/3) (1/x - 1), with x unknown. If the leak is removed, a constant is wiped out wholly, and the lag behind matter thinning at 3 H is a multiple of the matter density: it thins too.

- **Breaks at:** A store that thins at 3H is a leaky integrator with finite gain, so it does not erase a constant: a fixed share of the bare constant remains, and that constant is arbitrary. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `3*sqrt(8*pi/3)*(1/x-1)`: 78.1 to 0.965 canonical / 64.6 to 0.797 alt for x from 0.1 to 0.9; x is share of the bare vacuum constant that is left; 0 to 1, unknown
- **Nearest repair:** Without the leak the constant vanishes completely and the lag follows the matter density, so no lasting rho_DE is left.
- **Rests on:** That a store of thinning charge acts as an exact integrator.
- **Sources:** ['Internal model principle (Francis and Wonham): from memory']

### 849. A capped push that overshoots and cycles (OPT-055): DEAD

The route takes a mass at r with r'' = H^2 r - a0 sgn(r(t - tau)) and expects a small steady cycle. Put r = A sin(w t) and replace the switch by its first harmonic, 4 a0/(pi A). Balance of the part in step with the speed needs sin(w tau) = 0, which the slow cycle around the balance cannot meet: the delayed force always pushes along with the motion for part of each swing and adds energy. A run with a0 = tau = 1 and H = 0.05 shows turning points 2.0, 7.1, 15.8, 28.6, 46.1: growth, no cycle; at last H^2 r beats a0 and the mass escapes. If a steady field of size a0 with the relay factor 4/pi were granted, rho_DE c^2 = (1/2)(4 a0/pi)^2/(8 pi G) = (4/pi^2) a0^2/(4 pi G), and kappa = pi^1.5 = 5.57. Even then, swinging charge has kinetic pressure and thins as space grows, so it is not a vacuum.

- **Breaks at:** A capped push with delay acting on an undamped mass has no steady cycle: the delay feeds energy in at every swing and the amplitude grows without limit. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `pi*sqrt(pi)` = 5.57 canonical / 4.6 alt
- **Other readings:** mean square of the full square wave and not of its first harmonic: `sqrt(8*pi)` = 5.01 canonical / 4.14 alt
- **Nearest repair:** Adding friction gives a cycle, but its size hangs on the friction chosen, and its energy is proportional to the charge density, which thins.
- **Rests on:** That a delayed capped push on free charge settles into a steady cycle.
- **Sources:** ['Describing function 4 a0/(pi A) of a relay: from memory']

### 851. Stability for every lag inside a sector (OPT-057): DEAD

The route bounds the gain of a loop made of the law D = E/(1 + E), whose slope lies between 0 and 1, and of propagation in de Sitter space. The Popov test needs Re[(1 + i w y) G(i w)] > -1/k for some y, with k the steepest slope. But E is the pull divided by a0. In real units the flux is P = (1/(4 pi G)) g/(1 + g/a0), and its slope lies between 0 and 1/(4 pi G) whatever a0 is. The test looks at slopes alone, so a0 has gone before the plot is drawn. A loop with friction 3 H, no delay and G = 1/(s (s + 3 H)) is stable for every gain, which is the row's own kill. With a delay 1/H by hand the linear edge is k = 3.85 H^2; if k were (a0/c)^2, kappa would be 5.68. That identification is not in the law, and the delay is chosen.

- **Breaks at:** The sector of the law does not contain a0: the slope of flux against pull lies between 0 and 1/(4 pi G) for every a0, and the Popov test uses only that slope. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `sqrt(8*pi/3)*x`: 2.89 to 11.6 canonical / 2.39 to 9.57 alt for x from 1 to 4; x is largest permitted a0/(c H), had a0 been the gain; it depends on delay and friction, about 1 to 4
- **Other readings:** delay 1/H, friction 3H, gain read as (a0/c)^2: `sqrt(8*pi/3)*sqrt(3.84962)` = 5.68 canonical / 4.69 alt
- **Nearest repair:** None: any test built on slopes is blind to a0, which only says at which pull the slope bends.
- **Rests on:** That the loop gain is set by a0.
- **Sources:** ['Popov criterion: from memory']

### 852. Stored energy equals what can be taken out (OPT-058): DEAD

The route takes the difference between the least energy needed to load a cell of calm charge and the most that can be got back, and calls it rho_DE c^2. Work out both. With load D and strength E, energy is fed in at the rate a0 E dP/dt. If expansion thins the flux, dP/dt = u - 2 H P, the loss is 2 H P a0 E per unit time. A loading or unloading done in a time t loses a share of order H t, which can be made as small as one likes. So the greatest extractable energy is W(D), and the least supply is W(D) as well. For a store worked through its own port the two functions coincide and the gap is zero at every load, near the let-go load as well as near the cap. A gap appears only if the speed of loading is limited by hand. A zero gap gives rho_DE = 0, hence no kappa.

- **Breaks at:** The two storage functions do not differ here: both are bounds over all ways of loading, the losses can be made arbitrarily small, and both equal W(D). *(the theorem or formula is false or does not apply)*
- **Other readings:** a gap as large as the whole store at load x, the most a one-way loss could give: `sqrt(4*pi/(-log(1-x)-x))`
- **Nearest repair:** With a prescribed loading time the gap is of order H t times W and hangs on that time and on the load, so nothing is fixed.
- **Rests on:** That available and required energy of a loaded cell differ.
- **Sources:** ['Available storage and required supply (Willems): from memory']

### 854. Square root law of batch renewal (OPT-060): DEAD

The route renews the calm field in batches: each renewal costs K, waiting costs energy that dilution takes away. For a time T between renewals the cost rate is K/T + h T/2, least at T = sqrt(2 K/h), where the two parts are equal. Put K = W(x) with load x, and h = 3 H^2 rho_DE c^2 for dilution at 3 H. Then T^2 = 2 W(x)/(3 H^2 rho_DE c^2). This holds for every a0 and every rho_DE: the formula returns a time, not a relation between the two. That the costs are equal at the optimum is an identity and not a second condition. To get a number one must set T from elsewhere. With T = 1/H, rho_DE c^2 = (2/3) W(x) and kappa = sqrt(6 pi/(-ln(1 - x) - x)), the load x being free. There is also no renewal in the setting: calm charge that has broken loose does not become calm again.

- **Breaks at:** Equal costs at the best batch size hold for every a0: the square root law only gives the time between renewals and puts no condition on a0 against rho_DE. *(true for every a0)*
- **kappa, granted:** `sqrt(6*pi/(-log(1-x)-x))`: 85.6 to 3.04 canonical / 70.8 to 2.51 alt for x from 0.07 to 0.95; x is load given up at each renewal; 0.07 to near 1
- **Nearest repair:** Setting the time to 1/H by hand gives sqrt(6 pi/W(x)), W in units of a0^2/(4 pi G), with time and load both chosen.
- **Rests on:** That equality of the two costs is an extra condition.
- **Sources:** ['Square root lot formula (Harris): from memory']

### 856. Only links falling as 1/r^3 can be navigated (OPT-062): DEAD

The route wants flux to find its way to the horizon by local choices on a network whose links fall as 1/r^3. Finish it: with n = (c/H)/(c^2/a0) = a0/(c H) and one link per cell, the link density is 1/(4 pi r^3 ln n). The mean fall of ln(distance) per greedy hop is (1/ln n) times the integral from 0 to 1 of -ln(y) y^2/(1 - y^2), which is pi^2/8 - 1 = 0.2337. Delivery takes ln(n)^2/0.2337 hops. With hop time c/a0 and total time 1/H one needs n = ln(n)^2/0.2337, so n = 1.97 or n = 84.0. Only the second is a large network, where the formula means something: kappa = 243. But the premise does not fit. The field of a mass falls as 1/r^2, or as 1/r under the law, not as 1/r^3. Flux obeys div P = charge at once and searches for nothing. And a link of length r takes at least r/c, not c/a0, so the hop count is not the time.

- **Breaks at:** The search theorem does not apply: fields of neighbours fall as 1/r^2 or 1/r and not as 1/r^3, flux follows a divergence equation without searching, and long hops cannot take the same short time as near ones. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(8*pi/3)*84.0101` = 243 canonical / 201 alt
- **Other readings:** the small root, where the network has hardly any cells: `sqrt(8*pi/3)*1.9715` = 5.71 canonical / 4.72 alt; several links per cell or another hop time: x = n moves freely: `sqrt(8*pi/3)*x`
- **Large number:** comes in: 84.0, the large root of n = ln(n)^2/(pi^2/8 - 1), the size of network at which search time in hops equals the size
- **Nearest repair:** With hops at light speed every delivery takes at least the light time c/H over c whatever n is, so no version picks out a0.
- **Rests on:** That flux travels by hops of equal duration along random 1/r^3 links.
- **Sources:** ['Greedy search needs of order ln(n)^2 steps when links fall as distance to the minus dimension (Kleinberg): from memory; the factor was worked out here']

### 857. Stepwise settling at the edge of stability (OPT-064): DEAD

The route lets calm charge settle in finite steps until curvature times step equals 2. In units of a0^2/(4 pi G), W = -ln(1 - D) - D has curvature 1/(1 - D)^2. With step eta in the same units the edge lies at 1/(1 - D)^2 = 2/eta, so D = 1 - sqrt(eta/2). For eta = 1, D = 0.293, W = ln(sqrt 2) - 1 + 1/sqrt 2 = 0.0537, and kappa = 15.3. In gradient descent on a curvature k a step eta multiplies the error by 1 - eta k, which grows once eta k passes 2. But that is a defect of a stepwise calculation. The charge follows continuous field equations, in which the same error shrinks as exp(-k t) or swings steadily, for every curvature. No step exists, so there is no edge. The push has moreover no inertia in the action from which a step could be made, and in empty space there is no load at which to hover.

- **Breaks at:** The bound curvature times step = 2 belongs to updating in finite steps; the charge obeys a continuous field equation, for which every positive curvature is stable. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(4*pi/(log(sqrt(2))-1+1/sqrt(2)))` = 15.3 canonical / 12.6 alt
- **Other readings:** step x left free, 0 to 2: `sqrt(4*pi/(-log(sqrt(x/2))-1+sqrt(x/2)))`
- **Nearest repair:** None: letting the step go to zero sends the edge to the cap and W to infinity.
- **Rests on:** That matter moves in discrete steps of a definite size.
- **Sources:** ['Edge of stability in gradient descent: from memory']

### 859. Letting go without noise: the free end (OPT-071): DEAD

The route holds calm charge until value and slope per unit charge both match those of the vacuum it leaves behind. Charge thins at 3 H, so the load D goes with the density n. Energy per charge is W(D)/n while held and rho_DE c^2/n when let go. Matching slopes in n gives D W'(D) - W(D) = -rho_DE c^2. With W = -ln(1 - D) - D in units of a0^2/(4 pi G), the left side is E - ln(1 + E), above zero for every load. This is just equality of pressures: the push presses outward, the vacuum's pressure is negative, and they cannot be equal. So rho_DE would have to be negative. A rest energy proportional to charge changes nothing. Matching the value too, W = rho_DE c^2, then demands D W' = 0, a load of zero. If the sign is let through, s = E - ln(1 + E) and kappa = sqrt(4 pi/(x - ln(1 + x))), the let-go strength x being free.

- **Breaks at:** The slope condition is equality of pressures, and it comes out with the wrong sign: the push has positive pressure E - ln(1 + E) and the vacuum negative, so no let-go load satisfies it with rho_DE above zero. *(wrong sign, or bends the law the wrong way)*
- **kappa, granted:** `sqrt(4*pi/(x-log(1+x)))`: 68.5 to 6.4 canonical / 56.6 to 5.29 alt for x from 0.075 to 1; x is strength E at which the charge lets go; 0.075 for the load 0.07 put in by hand, up to about 1
- **Nearest repair:** Giving the holder an extra running reward restores a solution, but that reward is a new function that would have to be chosen.
- **Rests on:** That a smooth passage from calm charge to vacuum exists.
- **Sources:** ['Smooth fit and transversality at a free boundary: from memory']
- **Second worker:** DEAD. The two conditions contradict each other: together they demand D^2/(1-D) = 0, so the only solution is zero load and zero vacuum energy.

### 860. Steady history with three locked pushes (OPT-072): DEAD

The route keeps a mean push in an isotropic universe by three equal fluxes along three axes, and asks for a steady state. In units of a0^2/(4 pi G) the energy is 3 W(D). Stretching thins each flux as 1/a^2, so energy plus pressure is 3 (2/3) D E = 2 D E, above zero for every load. A steady state requires dH/dt = -4 pi G (rho + p)/c^2 = 0 (in energy units), hence D E = 0: the triad must be empty. A term that turns the three into one another adds an energy of its own, growing as the fourth power of the potential, again with rho + p above zero, so it does not help. A rolling partner can feed the triad for a while, as in inflation models, but the partner rolls and the state is not steady. If a loaded state were granted with rho_DE c^2 = 3 W(x), kappa = sqrt(4 pi/(3 (-ln(1 - x) - x))) with the load x free.

- **Breaks at:** No loaded steady state exists: the triad's energy plus pressure is 2 D E times a0^2/(4 pi G), positive for every load, so expansion always drains it. *(does not last while space grows)*
- **kappa, granted:** `sqrt(4*pi/(3*(-log(1-x)-x)))`: 40.4 to 1.43 canonical / 33.4 to 1.18 alt for x from 0.07 to 0.95; x is load of each flux; from the let-go load 0.07 to near 1
- **Other readings:** the stability edge of the older idea, a0/c = sqrt(2) H: `sqrt(2)*sqrt(8*pi/3)` = 4.09 canonical / 3.38 alt
- **Nearest repair:** A partner that keeps feeding the triad only postpones the end, and brings in a coupling that has to be chosen.
- **Rests on:** That a locked triad can stay loaded while space grows at a constant rate.
- **Sources:** ['Triad of vector fields fed by a rolling partner, stability edge sqrt(2) H: from the sheet']

### 861. A capped cycle that holds itself upside down (OPT-075): DEAD

The route lets a self-feeding cycle, capped at a0 with delay c/a0, hold a field on top of its hill. Shaking stabilises the upside-down state if the pivot obeys <v^2> above g l; the hill has height 2 m g l, so the mean kinetic energy K must be at least a quarter of the height. At the margin height = 4 K. Now take K from the cycle: thrust a0 for a time of order c/a0 gives speed a0 (c/a0) = c. So K is a pure number times rho_c c^2, with rho_c the density of what shakes, and a0 has cancelled. The hill would be a multiple of the charge density, which thins. Two more faults: a delayed capped force without friction has no steady cycle but grows, and speeds near c leave the slow formula behind. If one grants instead the field energy (4/pi^2) a0^2/(4 pi G) of the relay's first harmonic for K, then s = 16/pi^2 and kappa = pi^1.5/2 = 2.78.

- **Breaks at:** With the delay c/a0 the cycle's speed is a0 times c/a0 = c, so its kinetic energy is a multiple of rho_c c^2 and a0 drops out; it ties the hill to a charge density that thins. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `pi*sqrt(pi)/2` = 2.78 canonical / 2.3 alt
- **Other readings:** mean square of the full square wave, K = a0^2/(8 pi G): `sqrt(2*pi)` = 2.51 canonical / 2.07 alt
- **Nearest repair:** None: a delay other than c/a0 brings a0 back but has to be chosen, and the energy still thins with the charge.
- **Rests on:** That the cycle's kinetic energy is a fixed multiple of a0^2/G.
- **Sources:** ['Upside-down pendulum held by shaking (Kapitza): from memory']
- **Second worker:** DEAD. A capped thrust with a delay, acting on something with inertia, has no steady cycle: the speed at each crossing grows without end. So there is no natural size that could hold up the hill. kappa `sqrt(6*pi)` = 4.34 canonical / 3.59 alt.

### 863. When to stop renting and buy (OPT-077): DEAD

The route pays rent, rho_DE c^2 per volume, for keeping a cell ready, and a price, the stored push W, for letting go. The rule for an unknown length of need is to stop when the rent paid equals the price. Over one doubling each new volume costs rho_DE c^2, so rho_DE c^2 = W(x), with x the load given up, and kappa = sqrt(4 pi/(-ln(1 - x) - x)). If rent runs as rho_DE c^2 per time 1/H over a doubling time ln(2)/(3 H), a factor ln(2)/3 enters. Nothing fixes x. The rule needs a selection, and the row finds it in expansion copying the cheaper cells faster. It is the other way round: the local rate follows H^2 = 8 pi G rho/3, so the cell that holds more energy grows faster. The dearer rule would win. In the uniform vacuum all cells hold the same and grow alike, and there is no selection at all.

- **Breaks at:** Expansion does not favour the cheaper cells: H^2 is proportional to the energy density, so cells holding more energy grow faster, and equal cells grow alike. *(wrong sign, or bends the law the wrong way)*
- **kappa, granted:** `sqrt(4*pi/(-log(1-x)-x))`: 69.9 to 2.48 canonical / 57.8 to 2.05 alt for x from 0.07 to 0.95; x is load at which the push is given up; 0.07 to near 1
- **Other readings:** rent as a rate rho_DE c^2 H over the doubling time ln(2)/(3H): `sqrt(4*pi*log(2)/(3*(-log(1-x)-x)))`: 33.6 to 1.19 canonical / 27.8 to 0.985 alt for x from 0.07 to 0.95
- **Nearest repair:** None: turning the selection round drives cells to the dearest rule, towards the cap, with no balance on the way.
- **Rests on:** That growth of space selects the cell with the lowest cost.
- **Sources:** ['Ski-rental rule: from memory']

### 864. Stock that must be set before demand (OPT-078): DEAD

The route sets flux capacity like a stock: the chance that demand exceeds it equals holding cost over the loss per missed unit. Finish it with demand spread as exp(-D/x), x being the mean load in units of the cap, and with the loss per missed unit such that a full stock is worth a0^2/(4 pi G). Then exp(-1/x) = rho_DE c^2/(a0^2/(4 pi G)), so kappa = sqrt(4 pi exp(1/x)). With the mean shortage in place of the chance, one more factor x enters. All hangs on the spread x. That spread is the spread of flux from clumps of calm charge: div P is the charge above its mean, which thins as 1/a^3 and gathers into halos as time goes by. The balance therefore sits at a different a0 in each age, while rho_DE stays. In truly empty space demand is zero and the best stock is none. In the adopted law, finally, the load never passes the cap, so no cell ever runs out.

- **Breaks at:** The balance does not last: the spread of loads comes from clumped charge, which thins and gathers as space grows, so the best capacity would drift while rho_DE stays constant. *(does not last while space grows)*
- **kappa, granted:** `sqrt(4*pi*exp(1/x))`: 4.48e+03 to 5.84 canonical / 3.71e+03 to 4.83 alt for x from 0.07 to 1; x is mean load in units of the cap; about 0.07 to 1
- **Other readings:** balance with the mean shortage and not with the chance of running out: `sqrt(4*pi*exp(1/x)/x)`: 1.69e+04 to 5.84 canonical / 1.4e+04 to 4.83 alt for x from 0.07 to 1
- **Nearest repair:** None: a spread that does not change would have to belong to empty space, where there is no charge and no demand.
- **Rests on:** That the spread of demand for flux is the same at all times.
- **Sources:** ['Critical ratio of the stock problem with unknown demand: from memory']

### 865. Riding the switching surface (OPT-080): DEAD

The route holds charge at a fixed distance by a push that switches between full strength one way and the other. If it is on one way for a share f of the time, the mean push is a0 (2 f - 1), equal to the tide H^2 r; that works for every r below a0/H^2, an inequality, with f adjusting itself. The mean square of the switched field is a0^2 whatever f is. Counted as a plain field energy, rho_DE c^2 = a0^2/(8 pi G), so kappa = sqrt(8 pi) = 5.01, and the tide at the horizon, 0.58 a0, is within reach. Tide and delay then drop out. The number still fails. A flux has energy plus pressure (2/3)(a0^2/(4 pi G)) D E, above zero: it thins as space stretches. The charge that would do the pushing thins too, and new volume arrives without any. In the adopted W a flux at its cap costs infinite energy, so even the granted number needs a different law.

- **Breaks at:** The switching energy is not stored alike in every new volume: flux energy plus its pressure is positive, and the charge behind it is conserved, so both thin as space grows and cannot act as rho_DE. *(does not last while space grows)*
- **kappa, granted:** `sqrt(8*pi)` = 5.01 canonical / 4.14 alt
- **Other readings:** cap just equal to the tide at distance x c/H: `sqrt(8*pi/3)*x`
- **Nearest repair:** None: only a pusher renewed with every new volume would keep the energy constant, and nothing in the setting does that.
- **Rests on:** That a switched flux keeps a constant energy density while space grows.
- **Sources:** ['Sliding control and its mean (equivalent) push: from memory']

### 867. What learning from losses leads to (OPT-084): DEAD

The route lets flux and space play a game with stake energy per volume, and reads rho_DE from the value. Take the stake f = w(D) - e D in units a0^2/(4 pi G), with stretch strength e from 0 to 1 and w = -ln(1 - D) - D. If the flux lowers the stake and space raises it, the best stretch is e = 0 and the best load is D = 0: the saddle is the empty state and its value is exactly zero. If the roles are exchanged, the flux drives the stake up without limit, because w is infinite at the cap. Only if space is forced to full stretch e = 1, which is no best play, is there a number: the lowest f is ln 2 - 1 at D = 1/2, so s = 1 - ln 2 in size and kappa = 6.40. Besides, a constant added to the stake shifts the value without changing any move.

- **Breaks at:** The saddle of the stake W minus stretching work lies at zero load and zero stretch with value zero (or the value is infinite with roles exchanged), so no finite energy a0^2/G is left; an added constant would shift it anyway. *(something else)*
- **kappa, granted:** `sqrt(4*pi/(1-log(2)))` = 6.4 canonical / 5.29 alt
- **Nearest repair:** None: every stake with this convex W and a straight-line stretching term has its saddle at the empty state.
- **Rests on:** That the game between flux and space has a finite value other than zero.
- **Sources:** Zero-sum games: no-regret play reaches the saddle value on average: from memory

### 869. A mean no single outlier can spoil (OPT-086): DEAD

The route reads the response E/(1 + E) as the influence curve of the Fair loss, E - ln(1 + E), and a0 as its turning point in units of the ordinary scatter of readings. The identity is right. For Gaussian readings of width sigma with a share eps of arbitrary outliers, the turning point with the least worst-case variance comes out by program as 3.02, 1.16, 0.46 and 0.27 sigma for eps = 0.1, 1, 5 and 10 per cent. The number therefore hangs on eps. Huber's true optimum over all curves is moreover a sharp clip, not E/(1 + E). For the width, set sigma^2/(8 pi G) = rho_DE c^2; then a0 = x sigma gives kappa = sqrt(8 pi) x. The chain breaks at the width itself: a cosmological constant is the same everywhere and at all times, so it gives no scatter of readings, and there is no charge in empty space to take a mean.

- **Breaks at:** Empty space with a cosmological constant has no scatter of pulls: its strain is uniform and exact, so the width in which a0 is to be measured is zero. *(empty space does not do what the row needs)*
- **kappa, granted:** `sqrt(8*pi)*x`: 1.34 to 5.83 canonical / 1.11 to 4.82 alt for x from 0.268 to 1.16; x is turning point in units of the scatter; 0.27 to 1.16 for 10 to 1 per cent outliers
- **Nearest repair:** None: a width from matter would change with time, and even then the share of outliers remains free.
- **Rests on:** That empty space supplies a definite width of ordinary readings.
- **Sources:** ['Worst-case variance of a location estimate under contamination (Huber): from memory', 'Fair loss: from memory']

*Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled.*
