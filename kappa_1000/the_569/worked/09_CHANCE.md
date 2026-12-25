# Probability and random structures: the short workings

23 routes. What each one claims in full: [list](../../list/09_CHANCE.md). What the words mean, how far this can be trusted, and what came out of all 569: [front page](../README.md). kappa "granted" is the number that would follow if the broken step were let through; it predicts nothing.

### 432. Letting go once per Hubble time by thermal kicks (CHANCE-009): DEAD

The route treats the calm state as a well from which small kicks lift the charge once per Hubble time. The energy at a fixed pull is DE - W, which in units a0^2/(4 pi G) is U = E - ln(1 + E). Its slope is E/(1+E), positive everywhere, so U has one bottom at E = 0 and rises for ever. There is no rim to climb over, and a tilt only moves the bottom. The escape formula needs a barrier. One may put a rim in by hand. With length c^2/a0 the attempt rate is a0/c, and (a0/c) exp(-x) = 3 H_L gives a0 = 3 exp(x) c H_L, where x is rim height over kick size. The second condition, held energy equals rho_DE c^2, gives s = B/(2x) for a round well of height B, and so B = x exp(-2x)/3. That ties the rim to the kick but fixes neither. The large logarithm feared in the row does not occur, because the attempt rate is itself of the order of the expansion rate. Empty space holds no calm charge either, so its well is empty.

- **Breaks at:** The premise: E - ln(1+E) has slope E/(1+E) > 0 and a single minimum at E = 0, so there is no barrier and no metastable well; the escape-time formula does not apply. *(the theorem or formula is false or does not apply; only in the calm-charge picture)*
- **kappa, granted:** `3*sqrt(8*pi/3)*exp(x)`: 23.6 to 1.29e+03 canonical / 19.5 to 1.07e+03 alt for x from 1 to 5; x is height of the rim over the size of the kicks; a slow escape needs at least about 1
- **Nearest repair:** A rim put at the let-go load by hand makes the formula usable, but the kick size then stays free.
- **Rests on:** That the calm state is a well with a rim.
- **Sources:** Kramers escape rate, from memory

### 433. Last smallest level of a chiral random spectrum (CHANCE-011): DEAD

For a chiral field, condensate n (per volume) equals pi times the density of levels at zero. In a cell of four-volume V the mean smallest level is z/(n V), with z = sqrt(pi) for the commonest class. Turn both into the wanted quantities: a level of energy hbar c z/(n V) moves a charge with pull a0 = z c^2/(n V), while the condensate gives energy only times the bare mass m of the field: rho_DE c^2 = m n c^2. Then kappa = z/x with x = n V sqrt(G m n)/c. The level density cancels only in the product level times n times V. The needed quantity is a0^2/(G rho_DE), and there the cell, the density and the mass all stay. If the cell is the length gravity gives, l = c/sqrt(G m n), then x = n l^3, the number of quanta in a Hubble-sized cell, which is enormous for any ordinary mass. For a massless field the energy is zero. The symmetry class also changes z (1.772 against 1.311). A constant leaves the condensate alone but still adds to rho_DE.

- **Breaks at:** Step 3: the level density cancels in (smallest level) x condensate x volume, but not in a0^2/(G rho_DE c^2); the pull falls as one over the size of the cell. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `sqrt(pi)/x`: 1.77 to 1.77e-80 canonical / 1.46 to 1.46e-80 alt for x from 1 to 1e+80; x is n V sqrt(G m n)/c: number of quanta in the cell when gravity sets its size; at least 1, for a meV mass of order 10^80 or more
- **Other readings:** orthogonal class instead of unitary: `1.311359/x`: 1.31 to 1.31e-80 canonical / 1.08 to 1.08e-80 alt for x from 1 to 1e+80
- **Large number:** comes in: number of quanta in a gravity-sized cell, from the free cell and mass; it divides kappa
- **Nearest repair:** None: whatever cell is chosen becomes the answer.
- **Rests on:** That the cell size cancels.
- **Sources:** Banks-Casher relation and smallest-level laws exp(-z^2/4), exp(-z^2/8 - z/2): from memory

### 437. The push is the drift of the survivors (CHANCE-020): DEAD

Charge that diffuses with constant D among absorbing masses, counted only while it survives, drifts with speed 2 D grad ln h, where D Lap h = -lam h. Let h vary over a length 1/k, so lam is about D k^2 and the drift about 2 D k. Then drift squared over lam is 4D: the diffusion constant does not cancel, which is the row's own kill. With the relaxation time 1/lam the pull would be 2 D^2 k^3, holding also the spacing of the masses. The energy step is false besides. lam times energy lost per volume is a power, not an energy, so a time has to be put in. And the dark energy here is a cosmological constant: it has the same density at every time and cannot be filled by a loss. The calm charge that feeds it thins as space grows, so whatever it handed over would first rise and then stop or thin. No number is reached.

- **Breaks at:** Step 2: the decay rate gives a power, not an energy, and a cosmological constant cannot gain energy from a pool of charge that thins as space grows. *(does not last while space grows)*
- **Nearest repair:** With drift and rate alone one relation holds, drift squared = 4 D lam, which needs D and the mean spacing of the masses from outside.
- **Rests on:** That loss of charge fills the vacuum.
- **Sources:** Doob transform of a killed diffusion, drift 2 D grad ln h: from memory

### 438. A new table with weight a0 (CHANCE-021): DEAD

In the seating rule a newcomer joins an old group with chance n/(n+w) and starts a new one with chance w/(n+w). With n/w = g/a0 this gives g/(a0+g) = g_N/g, the share in the law, and new groups with chance a0/(a0+g). But this is only the law rewritten: how many counts make one a0 is free. As the pull is raised from zero, the number of new groups grows as ln(1+g/a0), like the first term of W. For the vacuum, let r newcomers arrive per volume and time, each new group with energy e. Thinning by expansion gives N = r/(3 H_L), so rho_DE c^2 = e r/(3 H_L). Expansion thus does stop the logarithmic heap, contrary to the quick kill. But empty space has no calm charge, hence no newcomers, and N dies away as 1/volume. The seating rule speaks of chances and says nothing about an added constant energy. Granting a steady stream, kappa = sqrt(4 pi/x) with x the unknown energy of the groups in units a0^2/(4 pi G).

- **Breaks at:** Step 2-3: new groups form only when quanta arrive; empty space has no calm charge to arrive, so the number of groups there thins to zero and cannot be a steady vacuum energy. *(empty space does not do what the row needs)*
- **kappa, granted:** `sqrt(4*pi/x)`: 11.2 to 1.12 canonical / 9.26 to 0.926 alt for x from 0.1 to 10; x is e r/(3 H_L) in units a0^2/(4 pi G): energy of a new group times arrival rate; nothing sets it, order 1 would be natural
- **Nearest repair:** A steady arrival of quanta in the vacuum could be assumed; then energy per group and rate of arrival are both free.
- **Rests on:** That quanta keep arriving in empty space.
- **Sources:** Chinese restaurant seating rule and logarithmic growth: from memory

### 440. Vacuum loops at the density where clusters join (CHANCE-026): DEAD

A loop soup is a random heap of closed random paths on a surface; above intensity 1 it forms one single cluster, which is an exact theorem in the plane. The route wants the total weight of the loops per area to be the vacuum energy. That weight is a sum over loop durations t of the form constant times dt/t^2, because a loop returns to its start with probability density 1/(2 pi t). The sum over short loops is infinite: cut at duration t0 it is 1/(2 pi t0) times the intensity, up to a convention of one half. So the energy per area is whatever the cutoff says. The part left after removing the infinite piece depends on the logarithm of the sphere's size over the cutoff, so it is not a pure number either. Nothing in the loop law supplies the energy of a loop, or the flux through a cluster edge: 'strength a0' is a name given to it. The exact value 1 belongs to flat surfaces and does not carry over to volumes. Without cutoff and energy per loop there is no kappa to quote.

- **Breaks at:** Step 3: the total weight of the loops per area is infinite (the integral of dt/t^2 diverges at short loops), so it cannot be a finite vacuum energy. *(the theorem or formula is false or does not apply)*
- **Nearest repair:** A cutoff length and an energy per loop make it finite, but both are free and together they decide the answer.
- **Rests on:** That the loop weight per area is a finite energy.
- **Sources:** Critical intensity 1 in the plane: looked up, arXiv 1006.2373; loop weight dt/t^2: from memory

### 441. Longest chain of events blurs weak accelerations (CHANCE-028): DEAD

In a random sprinkling proper time is the number of links in the longest chain. A path with steady pull a over time T is shorter by the share a^2 T^2/(24 c^2). If this is hidden by the spread x = (spread of the chain)/(its length), then with T = 1/H_L a0 = sqrt(24 x) c H_L and kappa = sqrt(8 pi/3) sqrt(24 x). Everything hangs on x. A chain among N events has length about N^(1/4) in four dimensions, and its spread is at most of the order of the root of the length, up to logarithms, so x is at most about N^(-1/8). The density of events therefore does not cancel. The vacuum energy density with Planck's constant gives N near 10^120 in a Hubble four-volume, and Planck density near 10^240. So x is below about 10^-15 to 10^-30, and a0 lies ten million times or more below c H_L. A pull hidden from a clock over one Hubble time is, besides, not a law for galaxies. Taking the event count as partner of the vacuum energy fixes neither number.

- **Breaks at:** The assumption that event density cancels: relative spread falls as a power of the number of events, so a0/(c H_L) is at most about 1e-7 and set by that number. *(hopeless in size)*
- **kappa, granted:** `sqrt(8*pi/3)*sqrt(24*x)`: 1.42e-14 to 4.48e-07 canonical / 1.17e-14 to 3.71e-07 alt for x from 1e-30 to 1e-15; x is relative spread of the longest chain, at most about N^(-1/8) for N events in a Hubble four-volume
- **Large number:** comes in: number of events in a Hubble four-volume, 1e120 to 1e240, from the free event density; also 24 from the shortening of an accelerated path
- **Nearest repair:** Only about one event per Hubble four-volume would give a pull of order c H_L, and that is a choice that destroys the idea of a sprinkling.
- **Rests on:** That the density of events drops out.
- **Sources:** Chain length N^(1/4) and root-of-length bound on its spread: from memory

### 443. Every mass attracts its own equal share (CHANCE-032): DEAD

Around random points in a repelling background of density 2 rho_DE each point of mass M rules a basin of volume M/(2 rho_DE); if the points are too few, part of space belongs to nobody. The pull at a random place follows the Holtsmark law: median 2.148 x 2.603 G M n^(2/3), n being the number of points per volume. Take n = 2 rho_DE/M and a grain so heavy that light crosses its basin in one Hubble time, 4 pi r^3/3 = M/(2 rho_DE) with r = c/H_L. The mass then drops out and kappa = 6.23 (with the mean pull 9.89). But the equal shares fill space only if the cold density is exactly twice rho_DE. That is the balance of a static universe. Cold charge thins as 1/volume while the vacuum stays, so it holds at one moment only, and a0 would fall as n^(2/3). The grain must be as heavy as a whole horizon, although there is one a0 inside every galaxy; with any other grain a0 goes as M^(1/3). Cold charge here is a field, without grains.

- **Breaks at:** Step 2-3: basins fill space with n = 2 rho_DE/M only when the cold density is twice rho_DE; the cold charge thins while rho_DE does not, so this holds at one moment and a0 would drift. *(does not last while space grows)*
- **kappa, granted:** `2.147793*2*pi*(4/15)**(2/3)*3/(8*pi)*(32*pi/3)**(1/3)*sqrt(8*pi/3)` = 6.23 canonical / 5.15 alt
- **Other readings:** mean pull instead of median: `4*2.678938534707747/pi*2*pi*(4/15)**(2/3)*3/(8*pi)*(32*pi/3)**(1/3)*sqrt(8*pi/3)` = 9.89 canonical / 8.17 alt
- **Nearest repair:** Tying the grain density to the vacuum for all time would need grains to be made steadily, and the grain mass would remain chosen.
- **Rests on:** That cold density equals 2 rho_DE and grains weigh a whole horizon.
- **Sources:** Equal-volume basins and the Holtsmark law with scale 2 pi (4/15)^(2/3): from memory

### 444. Waiting time seen by a random visitor (CHANCE-034): DEAD

Calm periods end when the push wanders to its let-go threshold and then begin anew. Expansion counts them without bias: mean period <t> = 1/(3 H_L), one per e-fold of volume. A body arriving at random waits <t^2>/(2<t>) on average, and a0/c is one over that. So a0 = c x 3 H_L x 2<t>^2/<t^2>. For a wandering strength that starts at zero and cannot go below it, <t^2> = (5/3)<t>^2; the answer is a0 = 3.6 c H_L, whatever the size of the threshold and the noise. That is better than the quick kill suggests, since the period law is computed. But if the push is taken as a three-dimensional arrow the ratio is 7/5, and if the whole period is meant the result halves: four numbers for one sentence. The step that breaks is the renewal. Calm charge that has broken loose never becomes calm again, so there is one end and no new beginning, and empty space has no calm charge to begin with. That a0/c is a rate felt by a body, and one renewal per e-fold, are both put in.

- **Breaks at:** The premise of renewals: calm charge that has broken loose does not become calm again, so calm periods do not follow each other and no stationary renewal process exists. *(something else; only in the calm-charge picture)*
- **kappa, granted:** `18/5*sqrt(8*pi/3)` = 10.4 canonical / 8.61 alt
- **Other readings:** whole period met by the body instead of the waiting time: `9/5*sqrt(8*pi/3)` = 5.21 canonical / 4.31 alt; push as a three-dimensional arrow, waiting time: `30/7*sqrt(8*pi/3)` = 12.4 canonical / 10.3 alt; three-dimensional arrow, whole period: `15/7*sqrt(8*pi/3)` = 6.2 canonical / 5.13 alt
- **Nearest repair:** In a medium that does heal, the ratio is computable, but one renewal per e-fold and which waiting time counts are still choices.
- **Rests on:** That calm periods restart, on average once per e-fold of volume.
- **Sources:** Inspection paradox and exit-time moments: from memory; moments checked by hand

### 445. Push as the average length of a queue (CHANCE-035): DEAD

For the simplest queue the mean number present is x/(1-x) at load x. With x = D this is exactly E = D/(1-D), so the likeness is real. The chance of an idle server is 1-D, and minus its logarithm is -ln(1-D). In units a0^2/(4 pi G) the push has W = -ln(1-D) - D, so the queue gives the first term but not the second: its slope is 1+E, a push that would not vanish at zero load. In empty space the load is zero, the server is idle with certainty, and minus the logarithm of 1 is zero. The route's own energy for empty space is therefore zero, not rho_DE c^2. The departure theorem only says that customers leave at the rate they arrive; with no arrivals it gives nothing. Probabilities summing to one fix the chances, not the zero of energy. Other queues with the same mean, such as shared service, have the same idle chance, so the row's own quick kill does not bite. If empty space is granted a load x, kappa = sqrt(4 pi/(-ln(1-x))).

- **Breaks at:** Step 4: at zero load the idle probability is 1 and its minus logarithm is 0, so idle servers in empty space carry no energy. *(empty space does not do what the row needs)*
- **kappa, granted:** `sqrt(4*pi/(-log(1-x)))`: 13.2 to 4.26 canonical / 10.9 to 3.52 alt for x from 0.07 to 0.5; x is load granted to empty space; the setting gives 0, shown here from the let-go load to one half
- **Other readings:** same load, with the true energy W of the push: `sqrt(4*pi/(-log(1-x)-x))`: 69.9 to 8.07 canonical / 57.8 to 6.67 alt for x from 0.07 to 0.5
- **Nearest repair:** None: any normalised count of waiting quanta gives zero free energy when nothing waits; an idle energy per server would be put in by hand.
- **Rests on:** That an idle server costs energy.
- **Sources:** M/M/1 mean and idle probability, Burke's theorem: from memory

### 448. A vacuum with fluctuations only on its surface (CHANCE-038): DEAD

In a screened plasma the charge in a ball varies only with its surface. For weak coupling the variance of the mass in a ball of radius R is 2 pi R^2 b m rho, where b is the screening length and m the grain mass. The pull at the surface is then G sqrt(2 pi b m rho)/R. With b = c^2/a0, m = x rho b^3 and R = b, this gives a0^2 = G rho c^2 sqrt(2 pi x), so kappa = (2 pi x)^(1/4). The scale works out, but R was chosen: the pull goes as 1/R, so there is no typical pull, only one for each size of ball, and x, the graininess, is free. It is also a pull of random direction, not one that follows ordinary matter. The basic fault is that rho_DE is a cosmological constant. It has the same density at every place; if it varied from place to place it could not keep pressure -rho c^2 and stay at rest or constant in time. So empty space has no surface noise. The infinite-energy argument belongs to electric charges with a neutral background.

- **Breaks at:** The premise: a cosmological constant has the same density everywhere, so the energy in a ball does not fluctuate, neither with volume nor with surface. *(empty space does not do what the row needs)*
- **kappa, granted:** `(2*pi*x)**(1/4)`: 0.282 to 1.58 canonical / 0.233 to 1.31 alt for x from 0.001 to 1; x is grain mass in units rho_DE times screening length cubed; at most about 1 for a plasma
- **Nearest repair:** Noise in another medium gives a pull falling as 1/R, which is no single a0.
- **Rests on:** That the vacuum density is grainy.
- **Sources:** Surface variance of a weakly coupled plasma: worked out from the screened pair correlation, itself from memory

### 455. Growth rate of a random chain of screens (CHANCE-048): DEAD

With nu = g/g_N the law reads nu = 1 + b/nu, b = a0/g_N, so the static law is indeed the fixed point of a repeated map, with layer matrices (1, b; 1, 0). Divided by sqrt(b) their determinant has size one, and the growth rate per layer without chance is asinh(sqrt(g_N/a0)/2): 0.481 where g_N = a0, and falling to zero as g_N does. Without the division it is ln(nu), which grows without end in empty space. Put chance into b, with spread one in ln b: at b = 10^2, 10^4, 10^8, 10^16 and 10^32 the rate is 0.135, 0.062, 0.029, 0.014 and 0.007, falling like one over ln b. So in empty space the rate goes to zero with chance as well: neighbouring layers undo one another. A free energy per layer of x a0^2/(4 pi G) gives kappa = sqrt(4 pi/x), which has no finite value there. Granted at a finite pull it hangs on that pull and on the chance put in.

- **Breaks at:** Step 3: in empty space, g_N to 0, the growth rate of the unit-determinant chain tends to zero (like 1/ln(a0/g_N) with chance, faster without), so it supplies no energy to the vacuum. *(empty space does not do what the row needs)*
- **kappa, granted:** `sqrt(4*pi/x)`: 50.1 to 5.12 canonical / 41.4 to 4.23 alt for x from 0.005 to 0.48; x is growth rate per layer at a finite g_N; 0.48 at g_N = a0, tending to 0 in empty space
- **Nearest repair:** At g_N = a0 without chance the rate is the log of the golden ratio, but nothing places empty space at that pull.
- **Rests on:** That the random chain keeps a finite rate where there is no matter.
- **Sources:** Growth rate of random matrix products (Furstenberg): from memory, computed here

### 456. Let go at the best moment (CHANCE-050): DEAD

A holder of calm charge earns W(D) while holding, pays by thinning at 3 H_L, and gets zero on leaving. Write it out: noise x V''/2 - 3 H_L D V' + r W(D) = 0, with V = V' = 0 at the border. Since W is never negative and leaving pays nothing, holding is never worse than leaving, so V has no border at any positive load. A border needs a running cost k with W(border) = k when noise is small; then k decides the border, and that is the measured 0.074 put in again. The row's test also fails: W is strictly convex with W = 0 and slope 0 at zero load, so no common tangent with the loose state gives 0.074 unless an energy offset is added. Worst, empty space has zero load, below the border. There the charge has already left and by definition the value is zero, so rho_DE = 0. If the energy at the border is granted to the vacuum, kappa = sqrt(4 pi/(ln(1+x) - x/(1+x))), about 71 at x = 0.074.

- **Breaks at:** Step 4: empty space has zero load, which lies on the side of the border where one has already stopped, and there the value is zero by the rule itself; with W >= 0 and exit value 0 there is not even a border. *(empty space does not do what the row needs)*
- **kappa, granted:** `sqrt(4*pi/(log(1+x)-x/(1+x)))`: 104 to 53.4 canonical / 85.6 to 44.2 alt for x from 0.05 to 0.1; x is strength of the push at the border in units of a0; a measured input, 0.074 in the row
- **Other readings:** the same number read as the load instead of the strength: `sqrt(4*pi/(-log(1-x)-x))`: 98.6 to 48.4 canonical / 81.5 to 40 alt for x from 0.05 to 0.1
- **Large number:** comes in: one over the energy at the small measured border, about 400 in s; put in by hand
- **Nearest repair:** A running cost gives a border, but it is one free number for one border.
- **Rests on:** That waiting in empty space has value.
- **Sources:** Smooth-fit condition of optimal stopping: from memory

### 457. Fastest long-run growth picks the share (CHANCE-051): DEAD

With a share f staked on a chance return R, long-run growth is the mean of ln(1 + fR), greatest at one share. E/(1+E) is the slope of ln(1+E), though taken against ln E, not against E; that much is a true likeness. Now add steady expansion: ln volume grows by 3 H_L t plus the chance part. The steady part is the same for every share, so it falls out when the best share is sought. A larger vacuum energy speeds up all patches and shifts no optimum, against step 4. And weighting by volume means taking the mean of the volume itself, not of its logarithm; the mean is greatest at the largest stake, without any best share in between. Step 3 then sets growth lost equal to growth gained, which is a further condition, not the optimum. The best share depends on the odds alone, a pure number, and does not know H_L; so a0 is not tied to rho_DE and no number for kappa results.

- **Breaks at:** Step 4: the vacuum adds the same steady growth to every share and so drops out of the optimum; volume weighting besides maximises the mean and not the mean logarithm, and has no best share. *(the theorem or formula is false or does not apply)*
- **Nearest repair:** Without volume weighting there is a best share, but it depends only on the odds of the kicks and not on H_L.
- **Rests on:** That the vacuum's growth takes part in choosing the share.
- **Sources:** Kelly growth-optimal share: from memory

### 458. Dark threads in a random calm wave (CHANCE-054): DEAD

A random complex wave has zero lines with length per volume k^2/(3 pi), k^2 being its mean square wavenumber. This is a correct formula. Put k = a0/c^2 and a line energy per length of x c^4/G: rho_DE c^2 = x a0^2/(3 pi G), so kappa = sqrt(3 pi/x). Two inputs are missing. The linearised push obeys a Poisson equation without a length of its own, so it yields no wavenumber; the cap on load limits the flux, not k. And the line energy depends on the stiffness of the wave and on a logarithm of line spacing over core size. The step that fails outright is keeping this energy constant. A wave spread through growing space has wavelengths that stretch with it, so k falls as one over the scale of space and the energy of the lines per volume falls as its square. New lines would only keep the count if the wave were made anew all the time. Empty space, moreover, has no calm charge and so no such wave. Counting zeros is blind to a constant energy, but rho_DE is not.

- **Breaks at:** Step 3: the mean square wavenumber of a wave in growing space falls as one over the scale squared, so line energy per volume thins and cannot be rho_DE. *(does not last while space grows)*
- **kappa, granted:** `sqrt(3*pi/x)`: 9.71 to 0.971 canonical / 8.02 to 0.802 alt for x from 0.1 to 10; x is energy per length of a zero line in units c^4/G, times the square of k c^2/a0; nothing sets it
- **Nearest repair:** A wave constantly renewed at fixed k would hold, but both k and the line energy would be put in.
- **Rests on:** That k stays at a0/c^2 for ever.
- **Sources:** Zero-line density k^2/(3 pi): from memory

### 459. Threads that just stick to the horizon (CHANCE-055): DEAD

Flux threads stick to a wall above a critical attraction y_c = 1 + sqrt(2) per contact (honeycomb). A free thread has mu = sqrt(2 + sqrt(2)) choices per step. Finish it: threads carry flux f each, so at the cap there are a0/(4 pi G f) per area; let the binding force T ln(y_c)/b equal f a0, and let the free entropy be T ln(mu)/b per length. Then temperature T, step b and flux f all cancel, and rho_DE c^2 = (ln mu/ln y_c) a0^2/(4 pi G). That is a neat number, but step 2 is false: ln(1+sqrt 2) = 0.881 while ln(mu) = 0.614. At the critical point the binding pays for the entropy lost at the wall, not for the whole entropy of the thread. The free energy of the threads is also -T ln(mu), so the bulk density would come out negative, and empty space has no flux to make threads. The value also changes with the lattice, even with the direction in which the same honeycomb is cut (about 2.455 instead of 2.414), and space is not a honeycomb.

- **Breaks at:** Step 2: at the critical attraction binding per contact (ln 2.414 = 0.881) does not equal the free entropy per step (ln 1.848 = 0.614); criticality balances only the entropy lost at the wall. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(4*pi*log(1+sqrt(2))/log(sqrt(2+sqrt(2))))` = 4.25 canonical / 3.51 alt
- **Other readings:** honeycomb cut the other way, critical value 2.455: `sqrt(4*pi*0.898/log(sqrt(2+sqrt(2))))` = 4.29 canonical / 3.54 alt; binding set equal to free entropy, as step 2 claims: `sqrt(4*pi)` = 3.54 canonical / 2.93 alt
- **Nearest repair:** With the true values the scales still cancel, but the number depends on the lattice and the energy has the wrong sign.
- **Rests on:** That flux threads fill empty space at the cap and their entropy is energy.
- **Sources:** Critical value 1+sqrt(2) on the honeycomb: looked up, arXiv 1109.0358; connective constant sqrt(2+sqrt 2) looked up there; rotated value 2.455 (arXiv 1210.0274) from memory

### 460. Ruin of a charge living on steady income (CHANCE-056): DEAD

A reserve with income p per time, hit by claims at rate r with mean size m, survives with a chance set by the root R of r (<exp(R X)> - 1) = p R. For small spare income p - r m the root is R = 2 (p - r m)/(r <X^2>). At zero spare income, where the route puts nature, R = 0: the reserve needed for safety, 1/R, is infinite, and ruin is certain. So the edge has no reserve and no length that could be called a0. The income is not there either. When a volume grows by dV the vacuum's pressure -rho_DE c^2 gives rho_DE c^2 dV, and exactly this amount is the energy of the new vacuum in dV. Nothing is left to feed the calm charge, which is conserved and simply thins. The claim that a constant would be noticed is true for expansion, but it does not repair the balance. Away from the edge the answer would follow the amount of spare income and the sizes of the claims, both chosen. No number can be had at the stated edge.

- **Breaks at:** Steps 1-2: vacuum work rho_DE c^2 dV is used up entirely by the new vacuum in dV, so there is no income; and at zero spare income the root is zero, so the reserve scale is infinite rather than a0. *(empty space does not do what the row needs)*
- **Nearest repair:** None: a positive spare income gives a scale but is itself the free number.
- **Rests on:** That the vacuum pays the calm charge an income.
- **Sources:** Lundberg equation and its small-loading limit: from memory

### 463. How often a rough field peaks too high (CHANCE-060): DEAD

Let the push in empty space be a random field with spread sigma, correlation length c^2/a0 and level a0. The number of peaks above u = a0/sigma per four-volume of that length is u^3 exp(-u^2/2)/(2 pi)^(5/2) for a smooth field. Its mean energy a0^2/(8 pi G u^2) is set equal to rho_DE c^2, so kappa = sqrt(8 pi) u and a0/(c H_L) = sqrt(3) u. One peak in the four-volume (8 pi^2/3)(c/H_L)^4 then reads (8 pi^2/3) 9 u^7 exp(-u^2/2) = (2 pi)^(5/2). No scale is left over, which is better than the row feared. But there are two roots, u = 0.940 and u = 4.898. Only the second is a rare peak, as the formula demands; it gives kappa 24.6. Another four-volume, 4 pi/3, gives 21.6. The chain is false at its start: in empty space there is no calm charge, the load is zero, W = 0, and so the spread is zero. Fluctuations of a thinning charge would thin too. The rate at which peaks come knows nothing of an added constant, but rho_DE does.

- **Breaks at:** Step 4: the variance of the push is taken from W at the load of empty space, but that load is zero, so there is no fluctuating push there and no energy. *(empty space does not do what the row needs)*
- **kappa, granted:** `24.554074` = 24.6 canonical / 20.3 alt
- **Other readings:** low root, where the rare-peak formula is not valid: `4.714085` = 4.71 canonical / 3.9 alt; four-volume 4 pi/3, high root: `21.557470` = 21.6 canonical / 17.8 alt
- **Large number:** comes in: 8 pi^2/3 = 26.3, the four-volume of the round four-sphere, and (2 pi)^(5/2) = 99 from the peak formula
- **Nearest repair:** If a fluctuating push in the vacuum is simply granted the equation closes, but with two roots and a chosen four-volume.
- **Rests on:** That the push fluctuates in empty space with energy rho_DE c^2.
- **Sources:** Rate of high peaks of a smooth random field in four dimensions: from memory

### 464. Snapping noise ends at one amount of disorder (CHANCE-061): DEAD

In the model a field is swept up and down and regions snap over; at one amount of disorder the giant snap vanishes. Suppose a0 is the field at which regions flip and the full jump is the load at the cap, a0/(4 pi G). A square loop has area 4 x (a0) x (a0/(4 pi G)); a rounded one a share x of that. Setting the area equal to rho_DE c^2 gives s = 4x and kappa = sqrt(pi/x). The critical disorder in three dimensions (about 2.16 couplings) and critical field (about 1.4) belong to one lattice and one law of disorder, so x is not universal, and nothing says the medium sits at the critical disorder. The false step is the third. The area is work turned into heat in one full round, not energy stored in space, and heat thins with expansion. Empty space is not swept round a loop, and a constant vacuum density needs no refilling. In this picture there is not even a return branch: charge that has come loose does not turn calm again.

- **Breaks at:** Step 3: loop area is energy lost as heat per sweep; the vacuum is not swept through a loop, stores no such energy, and does not need expansion to restore its density. *(empty space does not do what the row needs)*
- **kappa, granted:** `sqrt(pi/x)`: 3.24 to 1.77 canonical / 2.67 to 1.46 alt for x from 0.3 to 1; x is area of the loop as a share of the square loop; between 0 and 1, and dependent on the lattice
- **Other readings:** square loop, one giant snap: `sqrt(pi)` = 1.77 canonical / 1.46 alt
- **Nearest repair:** None that gives a vacuum energy; the loop area can only describe heating of cold charge.
- **Rests on:** That heat lost round a loop equals vacuum energy.
- **Sources:** Critical disorder 2.16 and field 1.4 of the cubic lattice: from memory

### 465. Least border for a given calm share (CHANCE-063): DEAD

Under Gaussian weights a set of probability p has border at least I(p) = exp(-z^2/2)/sqrt(2 pi), where z is the point below which the bell curve holds p. The theorem is right. With relaxation rate a0/c, calm leaks at least at the rate (a0/c) I(p)/p. Setting that equal to 3 H_L gives a0 = 3 c H_L p/I(p), and kappa = 3 sqrt(8 pi/3)/x with x = I(p)/p. For half calm x = 0.798. But the theorem is a lower bound on leaking; equality needs the calm set to be a half-space, and nothing says so. The share p is not fixed by the law, which holds for any amount of calm charge. The balance itself is false: expansion does not refill the calm share. It thins the calm charge as 1/volume, and charge once loose does not return, so leak and expansion both drain. The normal weights also fail, since the energy W is not a square. Finally, that chances sum to one says nothing about a constant energy, and rho_DE enters only through H_L.

- **Breaks at:** Step 3: expansion does not refill calm charge, it dilutes it; leak and expansion both lower the calm density, so they cannot balance. *(does not last while space grows)*
- **kappa, granted:** `3*sqrt(8*pi/3)/x`: 43.4 to 5.79 canonical / 35.9 to 4.78 alt for x from 0.2 to 1.5; x is border over share, I(p)/p; 0.8 for half calm, 0.2 for nine tenths calm
- **Other readings:** half of the states calm: `3*sqrt(8*pi/3)*sqrt(2*pi)/2` = 10.9 canonical / 8.99 alt
- **Nearest repair:** None with a steady state; a source of calm charge would have to be added.
- **Rests on:** That expansion restores what leaks out of calm.
- **Sources:** Gaussian border inequality: from memory

### 470. Full background that no supply can alter (CHANCE-071): DEAD

In the hopping process with rate 1 + b/n the background holds 1/(b - 2) grains per place at most, the rest gathers in clumps. The second mechanism fixes the background as the ratio of two rates. Equating them gives one number b, granted. Does b hold a0? In the law's deep part the attraction is the potential sqrt(G M a0) ln r, and b is its strength over the mean random energy sigma^2. For a body held by that pull sigma^2 is itself a fixed fraction of sqrt(G M a0). So b is a pure number, the same for every a0 and mass; if sigma^2 is not bound to the pull, b runs with the mass instead. Either way fixing b does not fix a0. The change of content into a density needs the number of places per volume, which the row itself lists as chosen. The second mechanism also needs loose charge to become calm again, which does not happen. No number follows.

- **Breaks at:** Step 4: b = sqrt(G M a0)/sigma^2 is a pure number for a self-held body, since sigma^2 is proportional to sqrt(G M a0), or else runs with M; fixing b therefore does not fix a0. *(the scale drops out, or depends on a body)*
- **Nearest repair:** None: a scale would have to come from the size of a hopping place, which is chosen by hand.
- **Rests on:** That the hopping exponent holds a0 against rho_DE.
- **Sources:** Zero-range process with rate 1 + b/n, critical density 1/(b-2), and concentration robustness: from memory
- **Second worker:** DEAD. Fixing b is said to fix a0. The exponent b and the ratio of two rates that both go as a0/c are pure numbers without a0, so no relation between a0 and rho_DE follows. kappa `sqrt(4*pi/x)`: 11.2 to 1.12 canonical / 9.26 to 0.926 alt for x from 0.1 to 10.

### 474. Escape at the flicker rate that loses the logarithm (CHANCE-075): DEAD

A barrier that switches on and off is crossed fastest at one flicker rate. Take the off state flat and the on state endlessly steep, reach L, diffusion constant D. While off, the walker wanders; when the barrier returns it is thrown back to the start. In units L^2/D the mean escape time is 2 (cosh sqrt(k) - 1)/k + 1/(2k), k being the flip rate (half the starts in each state). Its least value is 1.4243 at k = 2.273, so the high barrier does drop out. Calling L^2/D the crossing time c/a0 and setting the least time equal to 1/(3 H_L) gives a0 = 4.273 c H_L. But the balance is false: expansion does not make good a loss of calm charge. Charge is conserved and thins at 3 H_L, so expansion adds to the loss, and broken charge does not return. The unit c/a0 is chosen, diffusion having no speed c in it, and nothing sets the flicker at its best rate.

- **Breaks at:** Step 2: expansion cannot replace calm charge that escapes. The charge is conserved and thins at the rate 3 H_L, so escape and expansion work in the same direction and never balance. *(does not last while space grows)*
- **kappa, granted:** `3*1.42434*sqrt(8*pi/3)` = 12.4 canonical / 10.2 alt
- **Other readings:** every start in the off state: least time is L^2/D, reached for very slow flicker: `3*sqrt(8*pi/3)` = 8.68 canonical / 7.18 alt
- **Nearest repair:** One may demand only that escape be slower than expansion; that is a limit, and it still needs the crossing time and the flicker rate from outside.
- **Rests on:** That expansion restores what escapes.
- **Sources:** Resonant activation (Doering-Gadoua): the idea from memory, the escape time derived here

### 477. Kicks that can be divided without end (CHANCE-078): DEAD

The claim is that W is the log-average of a kick law. In one dimension it is true. For the gamma process with mean one, less its mean, ln of the average of exp(D X) is -ln(1-D) - D, exactly the push energy in units a0^2/(4 pi G). The counter-push is the term -D. Read as a stored push of size a0 with stiffness 1/(4 pi G), its energy is a0^2/(8 pi G), so kappa = sqrt(8 pi); the bare term at D = 1 gives sqrt(4 pi). But the push has a direction in space and W depends on its size |P| only. The log-average of any kick law in three dimensions that favours no direction is smooth about zero wherever it is finite, with no term |D|^3; W holds |D|^3/3. Hence no such kick law gives W. And with no favoured direction the mean kick is zero, so there is no counter-push, and empty space, where W = 0, stores nothing.

- **Breaks at:** Step 1 and 3: W(|D|) contains |D|^3, which the log-average of a direction-free kick law in space cannot contain; and such a law has mean zero, so no counter-push remains for empty space. *(the theorem or formula is false or does not apply)*
- **kappa, granted:** `sqrt(8*pi)` = 5.01 canonical / 4.14 alt
- **Other readings:** bare drift term at load 1, energy a0^2/(4 pi G): `sqrt(4*pi)` = 3.54 canonical / 2.93 alt
- **Nearest repair:** One dimension holds exactly but needs a favoured direction in empty space; symmetrising it gives -ln(1-D^2)/2, another law, with no drift.
- **Rests on:** That a one-sided, one-dimensional kick law may stand for a push in space.
- **Sources:** Log-average of the gamma process, -ln(1-D): from memory, checked by series

### 478. Every path as likely as any other (CHANCE-079): DEAD

If all long paths are equally likely, a walker sits with chance psi^2, where psi is the lowest wave of its space, and drifts along 2 grad(ln psi). Take a ball of radius R = c/H_L: psi = sin(pi r/R)/r. Near the middle the path pull is c^2 x 2 pi^2 r/(3 R^2), growing with distance and pointing to the centre of the ball. Beside a mass M the wave is dented; the pull goes over from G M/r^2 to the patch pull where the two are equal, at r^3 = 3 G M R^2/(2 pi^2 c^2). The pull there is (2 pi^2/3)^(2/3) (M G H_L/c^3)^(1/3) c H_L. So the pull at the change-over grows as the cube root of the mass: it is not one a0 for all galaxies. For galaxies it is thousands of times smaller than c H_L. The two pulls also simply add; the square-root law never appears. And the patch has a centre, which galaxies do not see. Turning a drift speed into a pull with c^2 also hides the free step length.

- **Breaks at:** Step 4: the pull at which the dent leaves the patch wave goes as M^(1/3), so it is not a constant of nature. *(the scale drops out, or depends on a body)*
- **kappa, granted:** `sqrt(8*pi/3)*(2*pi**2/3)**(2/3)*x**(1/3)`: 0.000472 to 0.00219 canonical / 0.00039 to 0.00181 alt for x from 1e-13 to 1e-11; x is mass of the body in units c^3/(G H_L); about 1e-13 to 1e-11 for galaxies
- **Other readings:** the patch pull itself half way to the edge, no mass: `4*sqrt(8*pi/3)` = 11.6 canonical / 9.57 alt
- **Nearest repair:** The patch pull alone has a scale c H_L but depends on the place in the patch, so it gives no single a0.
- **Rests on:** That the change-over happens at the same pull for all masses.
- **Sources:** Maximal-entropy walk, density psi^2: from memory

*Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled.*
