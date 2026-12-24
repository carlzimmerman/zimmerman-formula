# 9. Probability and random structures

Rows 426 to 479 of the 1,000 ([all titles](../KAPPA_1000.md), [what came of it](../README.md), [notation](../BRIEF_FOR_WRITERS.md)). These are ideas, not results; none derives kappa.

**426. The law as an average over random square matrices** (CHANCE-001; F, worth 2; SAME)  
*Premise.* The calm charge screens gravity through random channels with square-Wishart eigenvalues as strengths; the adopted law is exactly g_N/g = average of g_N/(g_N + a0 x) over the free Poisson law on 0 < x < 4.  
*Chain.* 1. The Catalan recursion of free probability gives the law, a0 the jump size. 2. The same matrices have a log-determinant, their free energy per volume. 3. That free energy is the vacuum energy; a normalised eigenvalue law leaves no constant to add.  
*To work out.* Integral of ln(1 + a0 x/g_N) at the cosmic state times channels per volume from the cap a0/(4 pi G).  
*Chosen by hand.* channels per volume  
*Quickest kill.* Show that any other mixing law with the same algebra carries a different log-determinant.  
*Judge's note.* channels per volume free; energy at the cosmic state diverges as g_N to 0 unless cut  
*Earlier attempts.* near K864

**427. Pull that leaves one valley in a rough landscape** (CHANCE-002; F, worth 1; EDGE)  
*Premise.* Empty space sits in a Gaussian random landscape and a0 is the uniform tilt at which all valleys but one disappear (topology trivialisation, counted by the Kac-Rice formula).  
*Chain.* 1. Below it the push has exponentially many resting states and holds; above it only one. 2. The energy at the last surviving valley, measured from the landscape mean, is rho_DE c^2. 3. The mean is fixed by the zero average of the disorder, which forbids an added constant.  
*To work out.* Mean number of minima versus tilt for an isotropic Gaussian field in three field directions; ratio (critical tilt)^2 over valley depth with stiffness 1/(4 pi G).  
*Chosen by hand.* correlation function of the landscape  
*Quickest kill.* The ratio depends on the correlation function at order one.  
*Judge's note.* depends on the landscape correlation function  
*Earlier attempts.* nothing like it on record

**428. Calm regions just barely span space** (CHANCE-003; F, worth 1; EDGE)  
*Premise.* Calm charge fills the part of space where a smooth Gaussian potential lies below a level, and nature sits where that part first connects across all space (excursion-set percolation).  
*Chain.* 1. An unconnected calm phase cannot hand its push on, a denser one relaxes until only the spanning path remains. 2. The level sets the typical slope of the potential on the boundary, a0. 3. The energy of the filled part averaged over space is rho_DE c^2, counted from the empty level.  
*To work out.* Critical level of excursion-set percolation in three dimensions and the mean gradient on that level set, by lattice simulation.  
*Chosen by hand.* spectrum of the potential; why the edge is reached  
*Quickest kill.* Vary the spectrum: if the critical slope ratio moves, no universal number exists.  
*Judge's note.* spectrum of the potential free  
*Earlier attempts.* near T2

**429. Pushes that breed exactly one push** (CHANCE-004; F, worth 1; EDGE)  
*Premise.* Each calm push event triggers others, and the calm state is a branching process held at mean offspring one, the only value at which activity neither dies nor explodes.  
*Chain.* 1. Offspring number rises with E/a0 through the capped response. 2. Critical activity conditioned on survival has the exponential size law of Yaglom. 3. The energy of surviving activity per volume is rho_DE c^2, so the vacuum has energy only as living cascades and an added constant is not a cascade.  
*To work out.* Offspring variance from the capped response at criticality, then survivor size times event energy a0^2/(4 pi G) per cell.  
*Chosen by hand.* cell size and generation time  
*Quickest kill.* Critical survivors grow linearly with time, so rho_DE would drift upward with age.  
*Judge's note.* cell size and generation time free  
*Earlier attempts.* nothing like it on record

**430. A thread in random surroundings stretched by a0** (CHANCE-007; F; EDGE)  
*Premise.* Flux threads of the push behave as directed polymers in a random medium, and a0 is the pulling force at which a thread leaves its glassy bundle.  
*Chain.* 1. The quenched free energy per length lies below the annealed one by a definite gap. 2. That gap per volume, with threads packed at the cap a0/(4 pi G), is rho_DE c^2. 3. The difference of two free energies of one medium ignores any constant added to both.  
*To work out.* Quenched minus annealed free energy per length at the strong-disorder transition of the directed polymer in 3+1 dimensions, in units of the critical force.  
*Chosen by hand.* disorder sits at its transition  
*Quickest kill.* The transition point on different lattices differs; test if force squared over gap is universal there.  
*Judge's note.* packing and lattice free  
*Earlier attempts.* nothing like it on record

**431. The weakest site always gives way first** (CHANCE-008; F; EDGE)  
*Premise.* The calm charge evolves by extremal dynamics: at every step the weakest spot lets go and resets itself and its neighbours at random (Bak-Sneppen), which drives all strengths above one sharp threshold.  
*Chain.* 1. The threshold f_c appears with no tuning. 2. Strength is the pull a spot can bear, so a0 is f_c times the largest one, set by the cap. 3. Energy stored by all spots above the gap is rho_DE c^2. 4. The stored energy is reset at each event, so no constant survives.  
*To work out.* Three-dimensional Bak-Sneppen threshold and mean stored energy, with the strength-to-energy map taken from W(P).  
*Chosen by hand.* uniform law for resets  
*Quickest kill.* Change the reset law: the threshold moves unless expressed as a probability.  
*Judge's note.* reset law and energy map free  
*Earlier attempts.* nothing like it on record

**432. Letting go once per Hubble time by thermal kicks** (CHANCE-009; F, worth 1; RATE)  
*Premise.* The calm state is a metastable well whose slope is a0, and expansion selects the well whose Kramers escape time equals the expansion time.  
*Chain.* 1. Wells that are shallower have emptied, deeper ones never formed since formation is the reverse passage. 2. Kicks have the strength of the push's own fluctuations, not horizon heat. 3. The mean energy still held in the well per volume is rho_DE c^2, counted from the empty state outside.  
*To work out.* Full mean first-passage integral for the tilted potential E - ln(1 + E), solved for depth over kick size at escape rate 3 H_L.  
*Chosen by hand.* attempt rate c/length of the well  
*Quickest kill.* The answer depends on a logarithm of attempt rate over H_L, so check its size.  
*Judge's note.* attempt rate and kick strength free  
*Earlier attempts.* near T5

**433. Last smallest level of a chiral random spectrum** (CHANCE-011; F, worth 1; SAME)  
*Premise.* The cold charge is carried by a chiral fermion field whose near-zero levels follow random-matrix statistics, so the condensate is pi times the level density at zero (Banks-Casher).  
*Chain.* 1. The condensate gives the vacuum its energy. 2. The mean smallest level in a cell sets the least force that can move the charge, a0. 3. Both contain the same level density, which cancels up to the hard-edge Bessel law. 4. The condensate is an order parameter, untouched by a constant.  
*To work out.* Mean smallest eigenvalue times condensate times cell volume in the chiral class of the field, with the cell fixed by gravity's strength G.  
*Chosen by hand.* cell volume; symmetry class  
*Quickest kill.* Different symmetry classes give different means; ask what fixes the class.  
*Judge's note.* cell volume and symmetry class free  
*Earlier attempts.* nothing like it on record

**434. Survival by finding the largest empty room** (CHANCE-013; F, worth 1; BEST)  
*Premise.* The calm charge survives among random traps only by sitting in rare trap-free rooms, whose best size balances the cost of an empty room against the lowest mode in it (Donsker-Varadhan).  
*Chain.* 1. The optimum room has one definite radius. 2. The pressure of the trapped mode on the room's wall is the push, whose field is a0. 3. The survival cost per volume, a logarithm of a probability, is rho_DE c^2 and has no free constant because certainty costs zero.  
*To work out.* Minimise n (4 pi/3) R^3 + t (pi/R)^2 D with t = 1/H_L, then form wall pressure over cost density.  
*Chosen by hand.* density of traps n  
*Quickest kill.* The answer keeps n unless the traps are the charges themselves; check that closure.  
*Judge's note.* density of traps free  
*Earlier attempts.* nothing like it on record

**435. Parking charges until no gap is left** (CHANCE-014; F; UNIV)  
*Premise.* Calm charges arrive one after another at random and stay where they fall unless they overlap, so space jams at the coverage of random sequential adsorption, below close packing.  
*Chain.* 1. Each charge excludes the region where its own pull exceeds a0. 2. At jamming the covered share is a fixed number of three-dimensional geometry. 3. Uncovered space can take no more charge; its remaining energy is rho_DE, so its amount is set by the gaps.  
*To work out.* Jammed coverage of spheres in three dimensions with field energy of each excluded sphere integrated outside r = sqrt(G M/a0).  
*Chosen by hand.* rest energy of the gaps from the field at their rim  
*Quickest kill.* Continuum gaps hold no energy beyond the field already counted.  
*Judge's note.* energy of the gaps free  
*Earlier attempts.* nothing like it on record

**436. How far curvature lets a slope wander** (CHANCE-016; F, worth 1; BOUND)  
*Premise.* Positive curvature forces concentration of measure (Bakry-Emery, Gromov-Levy): in a space with Ricci curvature Lambda no potential of slope at most a0/c^2 can vary much from its mean.  
*Chain.* 1. The variance of a function is at most slope^2/Lambda type. 2. The calm potential must vary by order one clock unit to act as a push. 3. Saturation by the extremal function ties a0^2/c^4 to Lambda. 4. Lambda here is curvature, so an added constant changes the bound itself.  
*To work out.* Best variance and exponential-moment constants on the half three-sphere for slope-capped functions, with the calm potential's spread computed from the law.  
*Chosen by hand.* spread required of the potential  
*Quickest kill.* The required spread is far smaller than one in galaxies, about 10^-6.  
*Judge's note.* spread required of the potential put in by hand  
*Earlier attempts.* nothing like it on record

**437. The push is the drift of the survivors** (CHANCE-020; F, worth 1; SAME)  
*Premise.* A diffusing charge conditioned never to be captured acquires a real drift 2 D grad ln h away from danger (Doob's transform), and this drift is the push.  
*Chain.* 1. The survival function h solves an eigenvalue problem whose lowest value is the decay rate. 2. That rate, times mass-energy lost per volume, is the energy the vacuum gains, rho_DE c^2. 3. The largest drift is a0 times the relaxation time. 4. Both come from one h, and multiplying h by a constant changes nothing.  
*To work out.* Ground state h of diffusion around absorbing masses at mean spacing; ratio of the squared far-field drift to the decay rate.  
*Chosen by hand.* diffusion constant D  
*Quickest kill.* If D does not cancel between drift squared and rate, the route fails.  
*Judge's note.* diffusion constant does not cancel by itself  
*Earlier attempts.* nothing like it on record

**438. A new table with weight a0** (CHANCE-021; F, worth 1; RATE)  
*Premise.* The share E/(1+E) is exactly the seating rule of the Chinese restaurant process, the only exchangeable rule linear in past counts (Johnson, Kingman): join an old group with weight E, start a new one with weight 1.  
*Chain.* 1. a0 is the weight of starting afresh. 2. New groups are quanta of vacuum, appearing at rate a0/(a0+g). 3. Expected number of groups grows with a logarithm and their energy per volume is rho_DE c^2. 4. Exchangeability leaves no room for a constant weight outside the count.  
*To work out.* Stationary density of new groups when expansion dilutes counts at 3 H_L, in units a0^2/G.  
*Chosen by hand.* energy of one new group  
*Quickest kill.* Groups would accumulate logarithmically, giving rho_DE a slow drift.  
*Judge's note.* energy of a new group free  
*Earlier attempts.* nothing like it on record

**439. Below a0 a random maze stops all progress** (CHANCE-022; F, worth 1; EDGE)  
*Premise.* A walker in a random environment can have a steady bias and still zero speed (Solomon, Kesten-Kozlov-Spitzer); a0 is the bias at which speed first becomes positive.  
*Chain.* 1. The calm charge moves through its own random potential. 2. For bias below a0 it is stuck and balances gravity statically. 3. Solomon's condition ties the critical bias to the spread of the potential. 4. The mean energy of that potential above its deepest reachable traps is rho_DE c^2, so only differences enter.  
*To work out.* Critical bias for ballistic motion in a Gaussian or exponential random potential whose gradient energy is g^2/(8 pi G).  
*Chosen by hand.* law of the disorder; three-dimensional extension  
*Quickest kill.* In three dimensions walkers go around traps and the zero-speed window can close.  
*Judge's note.* law of the disorder free  
*Earlier attempts.* nothing like it on record

**440. Vacuum loops at the density where clusters join** (CHANCE-026; F; EDGE)  
*Premise.* Closed loops of the calm field's paths are strewn over a surface as a Brownian loop soup, whose clusters join everywhere above one exact critical intensity (Sheffield-Werner).  
*Chain.* 1. More intense soups have one connected cluster and cannot sustain separate pushes. 2. At the critical intensity cluster boundaries carry flux at strength a0. 3. The loops' total weight per area gives the vacuum energy. 4. The weight counts loops, so no loops means zero energy.  
*To work out.* Loop free energy per area at critical intensity and the crossing flux per boundary, on a sphere of area 12 pi/Lambda.  
*Chosen by hand.* surfaces instead of volume  
*Quickest kill.* Small loops make the total weight diverge, so the answer leans on a cutoff.  
*Judge's note.* total loop weight needs a cutoff  
*Earlier attempts.* nothing like it on record

**441. Longest chain of events blurs weak accelerations** (CHANCE-028; F, worth 1; BOUND)  
*Premise.* In events sprinkled at random with density set by the vacuum, proper time is the longest chain, whose fluctuations hide the shortening caused by a small acceleration (Bollobas-Brightwell).  
*Chain.* 1. An accelerated path misses chain links in proportion to a^2. 2. The loss equals the natural spread of chain length at one a, which is a0. 3. Vacuum energy is conjugate to the number of events. 4. A constant added to it would change the event count itself.  
*To work out.* Fluctuation exponent and amplitude of longest chains in four-dimensional Minkowski intervals; equate to the deficit over one horizon time.  
*Chosen by hand.* event density must cancel  
*Quickest kill.* Relative fluctuations fall as a power of N, which leaves the event density in the answer.  
*Judge's note.* event density stays in the answer  
*Earlier attempts.* near K651

**442. Geometric mean pull of an evenly mixed medium** (CHANCE-029; F, worth 2; SYMM)  
*Premise.* Keller and Dykhne proved that an even random mixture of two phases in two dimensions conducts exactly as the geometric mean of both, the form g = sqrt(g_N a0) of the deep law.  
*Chain.* 1. Flux spreads on sheets of two phases, one linear, one held at a0. 2. Exact duality gives the deep law at equal shares. 3. Duality also fixes the stored energy per phase, whose held part is rho_DE c^2. 4. An added constant breaks duality between field and flux energy.  
*To work out.* Stored energy of the held phase in the dual mixture, integrated from zero to the let-go point.  
*Chosen by hand.* sheets rather than full space; equal shares  
*Quickest kill.* The theorem mixes conductivities, not pulls, so rebuild it with g as output.  
*Judge's note.* energy per phase and sheet spacing free; duality must be redone for a held phase  
*Earlier attempts.* nothing like it on record

**443. Every mass attracts its own equal share** (CHANCE-032; F, worth 1; BALANCE)  
*Premise.* Around random points in a uniform repelling background, gravity itself divides space into basins of exactly equal volume (gravitational allocation, Chatterjee-Peled-Peres-Romik).  
*Chain.* 1. The background is the vacuum's active density -2 rho_DE. 2. Each grain of cold charge owns volume M/(2 rho_DE). 3. The typical pull along basin paths is a stable law of index 3/2 with exact scale; its median is a0. 4. An added constant changes the background and all basins, so it is seen.  
*To work out.* Median Holtsmark pull for grain mass fixed by basin crossing time at speed c; density then follows.  
*Chosen by hand.* one crossing per basin at c  
*Quickest kill.* Observed cold density today is not twice rho_DE.  
*Judge's note.* grain mass and crossing rule free  
*Earlier attempts.* nothing like it on record

**444. Waiting time seen by a random visitor** (CHANCE-034; F; RATE)  
*Premise.* Calm periods end at random renewals, and a body meeting the medium at a random moment sees a period biased towards long ones (the inspection paradox).  
*Chain.* 1. a0/c is the renewal rate felt by a body. 2. Expansion counts periods without bias, at 3 H_L. 3. The ratio of biased to unbiased mean is a moment ratio of the period law. 4. Vacuum energy enters as the rate that keeps renewals stationary, so changing it changes the rate.  
*To work out.* Period law from diffusion of the push to its let-go threshold, then <t^2>/(2 <t>^2).  
*Chosen by hand.* one renewal per volume e-fold  
*Quickest kill.* Exponential periods give a trivial ratio; the physics lies wholly in the assumed period law.  
*Judge's note.* period law free  
*Earlier attempts.* nothing like it on record

**445. Push as the average length of a queue** (CHANCE-035; F, worth 1; SAME)  
*Premise.* Flux quanta wait for a server and the push E equals the mean queue x/(1 - x) at load x = 4 pi G P/a0, the exact M/M/1 result of queueing theory.  
*Chain.* 1. The service rate per area is a0/(4 pi G). 2. The normalised probability of an idle server is 1 - x. 3. Free energy is minus the log of that probability. 4. Idle servers in empty space carry rho_DE c^2; probabilities summing to one forbid an extra constant.  
*To work out.* Idle energy per server from Burke's departure theorem, with service rate equal to the outflow through the expanding surface.  
*Chosen by hand.* identity of the servers  
*Quickest kill.* Find whether other queues give the same mean with different idle energy.  
*Judge's note.* cost of an idle server free  
*Earlier attempts.* nothing like it on record

**446. One strong spike escapes the random crowd** (CHANCE-036; F, worth 1; EDGE)  
*Premise.* Ordinary matter is a rank-one spike added to a large random matrix of pushes, and only a spike above a sharp threshold sticks out of the crowd (Baik-Ben Arous-Peche).  
*Chain.* 1. Below threshold the pull is lost in the bulk, matching the let-go at small pull. 2. The bulk edge sets a0. 3. The bulk's mean square eigenvalue is the vacuum energy density. 4. A constant shift moves spike and bulk alike and drops from the gap.  
*To work out.* Threshold spike and outlier position for the matrix class that yields the adopted law; compare threshold with 0.074 a0.  
*Chosen by hand.* matrix class  
*Quickest kill.* If the threshold in that class is not 0.074 a0, the picture is wrong at once.  
*Judge's note.* matrix class free  
*Earlier attempts.* nothing like it on record

**447. A large web of pushes that stays stable** (CHANCE-037; F, worth 1; EDGE)  
*Premise.* Many mutually coupled pushes stay stable only while random coupling strength stays below damping (May's bound from the circular law), and evolution stops at the bound.  
*Chain.* 1. Damping is the expansion rate 3 H_L of space. 2. Coupling strength per charge is its response slope 1/a0. 3. Growth of cold structure adds couplings until the bound. 4. Raising the vacuum energy raises damping and so shifts a0, so a constant is noticed.  
*To work out.* Spectral radius of the coupling matrix of charges interacting by the linearised law with density and spacing taken from the de Sitter attractor.  
*Chosen by hand.* number of partners per charge  
*Quickest kill.* Couplings by gravity are symmetric, so use the semicircle edge instead and see if the bound survives.  
*Judge's note.* number of partners free  
*Earlier attempts.* nothing like it on record

**448. A vacuum with fluctuations only on its surface** (CHANCE-038; F, worth 1; UNIV)  
*Premise.* Vacuum energy is hyperuniform: energy in a ball fluctuates with its area, not volume, as in a perturbed lattice or a one-component plasma.  
*Chain.* 1. Volume noise costs infinite long-range field energy and is forbidden. 2. The surviving surface noise pulls on a test body with typical strength a0. 3. The coefficient of area noise per mean energy is a structure constant. 4. The mean background is exactly neutralised, so only variance matters.  
*To work out.* Area-variance coefficient of the plasma nearest to the push medium, with screening length c^2/a0.  
*Chosen by hand.* coupling strength of the plasma  
*Quickest kill.* Surface noise in a big ball pulls weakly; compute its size at galactic scale.  
*Judge's note.* plasma coupling free  
*Earlier attempts.* nothing like it on record

**449. Lowest level under steady pull plus noise** (CHANCE-041; F, worth 1; UNIV)  
*Premise.* Near any turning point a random spectrum becomes the stochastic Airy operator, a steady slope plus white noise with one free number beta fixed by symmetry.  
*Chain.* 1. The slope is the pull a0. 2. The white noise is the vacuum's own, with power tied to rho_DE. 3. Scaling to the universal form uses up both units, leaving beta = 1, 2 or 4. 4. Noise power is a variance, so a constant drops out.  
*To work out.* Translate beta: relate noise power to rho_DE through G and c, then read a0^2/(G rho_DE) for the time-reversal invariant class.  
*Chosen by hand.* wave stiffness of the charge  
*Quickest kill.* The kinetic term brings in a mass or hbar that may not cancel.  
*Judge's note.* wave stiffness brings in hbar or a mass  
*Earlier attempts.* nothing like it on record

**450. Space swept clean by a wandering charge** (CHANCE-042; F; RATE)  
*Premise.* The volume swept by a diffusing ball grows at a rate fixed by its Newtonian capacity (Kac-Spitzer), so a charge clears vacuum at a rate its own reach decides.  
*Chain.* 1. The reach is sqrt(G M/a0), where its pull falls to a0. 2. Swept volume per Hubble time equals volume per charge at steady state. 3. Clearing turns vacuum energy into push energy and expansion restores it. 4. The clearing rate acts on the total vacuum density, so a constant would be cleared too.  
*To work out.* Swept volume in de Sitter space with rate 4 pi D R, closed with energy a0^2/G per swept volume.  
*Chosen by hand.* D from speed c over the reach  
*Quickest kill.* Cold charges do not diffuse at speed c.  
*Judge's note.* diffusion constant free  
*Earlier attempts.* nothing like it on record

**451. Typical place against typical charge** (CHANCE-044; F, worth 1; UNIV)  
*Premise.* Galaxies sit on charges but the vacuum fills places, and Palm calculus gives an exact ratio between averages taken at a typical charge and at a typical place.  
*Chain.* 1. a0 is the root mean pull felt at a charge from all others. 2. rho_DE c^2 is the mean field energy at a typical place. 3. The Palm inversion formula connects them through the pair correlation alone. 4. Field energy is a square, so it carries no free constant.  
*To work out.* Ratio of Palm to stationary mean square pull for charges whose pair correlation solves the capped push equation.  
*Chosen by hand.* closure of the pair correlation  
*Quickest kill.* Field energy between masses does not have pressure minus its density.  
*Judge's note.* pair correlation closure free  
*Earlier attempts.* nothing like it on record

**452. What each point sends, each point receives** (CHANCE-045; F, worth 1; BALANCE)  
*Premise.* The mass-transport principle: in any random structure alike everywhere, the mean amount sent from a typical point equals the mean received.  
*Chain.* 1. Each volume of vacuum sends push flux to its nearest calm charge up to the cap a0/(4 pi G). 2. Each charge receives exactly its cell's supply. 3. Equal books give a0 times mean wall area equal to 8 pi G rho_DE times mean cell volume. 4. A constant changes what is sent.  
*To work out.* Mean volume over wall area of the cells when charges take the arrangement that lets every wall just reach the cap.  
*Chosen by hand.* cell size, needing a second relation in c  
*Quickest kill.* Without a law fixing cell size the identity gives one equation for two unknowns.  
*Judge's note.* cell size free; the identity is Gauss's law for one cell  
*Earlier attempts.* near K058

**453. Return time is one over the share** (CHANCE-046; F, worth 1; RATE)  
*Premise.* Kac's lemma: in any ergodic motion the mean time to return to a state is exactly one over the share of time spent there.  
*Chain.* 1. A place alternates between calm and loose, with step time c/a0. 2. The return time cannot exceed the only outer clock, the vacuum e-folding time. 3. The share spent loose is then fixed by a0/(c H_L). 4. The same share weighted with push energy must reproduce rho_DE c^2 in total, leaving no added part.  
*To work out.* Solve the two conditions, return time and mean energy, for a0^2/(G rho_DE) with W taken from the adopted law.  
*Chosen by hand.* step time c/a0; equality with e-folding time  
*Quickest kill.* Galaxies older than one return would have lost their push already.  
*Judge's note.* step time and period put in by hand  
*Earlier attempts.* nothing like it on record

**454. Frozen border of a random tiling** (CHANCE-047; F, worth 1; SAME)  
*Premise.* A random height surface with a largest allowed slope has a frozen region and a sharp border fixed by its exact surface energy (dimer models, arctic curve).  
*Chain.* 1. The largest slope is the cap of the push, so flux lines act as steps. 2. Flux crowding round matter freezes the inside. 3. For free-fermion tilings the stiffness determinant is exactly pi^2, a universal number. 4. The entropy of the liquid outside is the vacuum energy, zero where frozen.  
*To work out.* Entropy per area at zero slope against the slope scale a0/(4 pi G) for tilings with free-fermion stiffness, stacked at one spacing.  
*Chosen by hand.* two-dimensional sheets; step spacing  
*Quickest kill.* The rounded shape near freezing is square-root type, unlike E/(1+E).  
*Judge's note.* step spacing free  
*Earlier attempts.* nothing like it on record

**455. Growth rate of a random chain of screens** (CHANCE-048; F, worth 1; SAME)  
*Premise.* The law is a repeated map nu = 1 + (a0/g_N)/nu, and when each layer varies at random the product of layer matrices grows at a definite Lyapunov rate (Furstenberg).  
*Chain.* 1. The fixed point of the map is the static law. 2. The rate is the log of screening per layer, a free energy. 3. Free energy per layer thickness is rho_DE c^2. 4. Lyapunov rates of unit-determinant matrices are zero without layers, so no constant enters.  
*To work out.* Invariant measure and Lyapunov exponent of the random continued fraction in the empty-space limit g_N to 0.  
*Chosen by hand.* layer thickness c^2/a0; law of the variation  
*Quickest kill.* With no randomness the rate depends on g_N and diverges in empty space.  
*Judge's note.* law of the variation free  
*Earlier attempts.* nothing like it on record

**456. Let go at the best moment** (CHANCE-050; F, worth 1; BEST)  
*Premise.* The calm charge behaves as an optimal stopper: it holds while waiting is worth more than leaving, and smooth fit fixes the border where it stops.  
*Chain.* 1. Holding is worth push energy and costs dilution at 3 H_L. 2. Noise in the pull makes a free boundary at 0.074 a0. 3. Smooth fit ties border, noise and cost. 4. Waiting value in empty space is rho_DE c^2, measured against leaving, which pays zero.  
*To work out.* Solve the free boundary problem with reward W(P) and pull noise from neighbours, inserting the measured border as input.  
*Chosen by hand.* why minimum free energy equals optimal stopping; the border is measured  
*Quickest kill.* Derive the same border from W by common tangent; if it already follows, no stopping rule is needed.  
*Judge's note.* noise and measured border put in  
*Earlier attempts.* nothing like it on record

**457. Fastest long-run growth picks the share** (CHANCE-051; F, worth 1; BEST)  
*Premise.* Growth by random factors is fastest in the long run at one invested share, the Kelly optimum, and E/(1+E) is exactly the slope of the log growth ln(1+E).  
*Chain.* 1. Expanding patches multiply by random factors, and most volume lies in the patches with best log growth. 2. The invested share is load x of the push. 3. Growth lost to the push equals growth gained from the vacuum at optimum. 4. Log growth includes the whole vacuum energy, so a constant shifts the optimum.  
*To work out.* Maximise mean ln growth of a patch with vacuum rate H_L and random push pressure; read a0^2/(G rho_DE).  
*Chosen by hand.* volume weighting  
*Quickest kill.* Volume weighting alone favours the largest vacuum energy without limit.  
*Judge's note.* volume weighting and noise free  
*Earlier attempts.* nothing like it on record

**458. Dark threads in a random calm wave** (CHANCE-054; F, worth 1; SAME)  
*Premise.* A random complex wave always contains lines where it vanishes, with length per volume fixed exactly by its mean square wavenumber (Rice, Berry-Dennis).  
*Chain.* 1. The calm field is such a wave; on its zero lines the push is absent. 2. The mean square wavenumber follows from the cap a0. 3. Unscreened energy on the lines, averaged over space, is rho_DE c^2. 4. Counting zeros is blind to scaling the field and to a constant energy.  
*To work out.* Zero-line density k^2/(3 pi) times line energy with k = a0/c^2 times a factor from the linearised field equation.  
*Chosen by hand.* core energy of a line  
*Quickest kill.* Line energy stretches with expansion as 1/a^2 unless lines keep forming.  
*Judge's note.* core energy of a line free  
*Earlier attempts.* nothing like it on record

**459. Threads that just stick to the horizon** (CHANCE-055; F; EDGE)  
*Premise.* A long random thread sticks to a surface only above an exact critical attraction, 1 + sqrt(2) on the honeycomb lattice (Beaton, Duminil-Copin and others).  
*Chain.* 1. Flux threads of the push are such threads, horizon and masses their surfaces. 2. At the critical attraction the thread's free entropy per length equals its binding. 3. Binding force per thread sets a0, free entropy filling the bulk is rho_DE c^2. 4. Entropy is counted from one configuration, which has zero.  
*To work out.* Force against distance at the adsorption point in three dimensions and the bulk connective constant, for threads packed at the cap.  
*Chosen by hand.* lattice; packing  
*Quickest kill.* The critical value is lattice dependent, only exponents are universal.  
*Judge's note.* lattice and packing free  
*Earlier attempts.* nothing like it on record

**460. Ruin of a charge living on steady income** (CHANCE-056; F; EDGE)  
*Premise.* A reserve fed at steady rate and hit by random claims survives with a probability set by one exponent, the Lundberg root.  
*Chain.* 1. The reserve is push energy, the income is work done by vacuum pressure, the claims are encounters with matter. 2. Zero spare income is the edge of survival. 3. a0 is reserve per grain and length at that edge. 4. Income is proportional to total rho_DE, so a constant would enter as real income.  
*To work out.* Lundberg root for claims of size drawn from the pull distribution round random masses, with income 3 H_L rho_DE c^2 per volume.  
*Chosen by hand.* why nature sits at zero spare income  
*Quickest kill.* Vacuum work goes into making new vacuum, leaving no income for the charge.  
*Judge's note.* claim law free  
*Earlier attempts.* nothing like it on record

**461. Cascades that do not die out** (CHANCE-058; F; EDGE)  
*Premise.* Energy handed down a random multiplicative cascade survives only if mean W log W stays below the log of the branching number (Kahane-Peyriere).  
*Chain.* 1. Structure formation passes push energy from large to small scales with random factors. 2. Growth of clustering drives the factors to the survival edge. 3. There a0 is the typical pull and the lost share of energy, spread evenly, is rho_DE c^2. 4. Lost share follows from conservation in the cascade, so total energy admits no extra part.  
*To work out.* Edge condition with factors E/(1+E) for halving steps in three dimensions, then lost over kept energy.  
*Chosen by hand.* energy that drops out of the cascade becomes vacuum  
*Quickest kill.* Vacuum energy would then grow with structure, contrary to a constant one.  
*Judge's note.* factor law free  
*Earlier attempts.* nothing like it on record

**462. A better vacuum takes over patch by patch** (CHANCE-059; F; BALANCE)  
*Premise.* Patches copy themselves at rates set by their vacuum energy and chance wipes out small advantages, so drift stops selection where advantage times patch number is about one (Kimura).  
*Chain.* 1. Copy rate is 3 H_L, advantage is its relative change from push energy. 2. Selection raises push energy until its effect falls below chance. 3. The balance gives a0^2/G over rho_DE in terms of competing patches. 4. Copy rate feels all vacuum energy, constants included.  
*To work out.* Stationary mean load under mutation and drift in Kimura's diffusion equation with the number of patches in causal contact.  
*Chosen by hand.* number of competing patches  
*Quickest kill.* In de Sitter space patches are causally separate, so nothing competes.  
*Judge's note.* number of competing patches free  
*Earlier attempts.* nothing like it on record

**463. How often a rough field peaks too high** (CHANCE-060; F, worth 1; RATE)  
*Premise.* Rare peaks of a smooth or rough Gaussian field above a level occur at a rate with universal Pickands constants, and calm charge breaks at such peaks.  
*Chain.* 1. The field is the push's own, the level is its bearing strength a0. 2. The calm state lasts if fewer than one peak occurs per four-volume of the vacuum. 3. That four-volume is set by Lambda. 4. Field variance over rho_DE closes the chain, and a variance ignores constants.  
*To work out.* Pickands peak rate with variance from W(P) at empty-space load and correlation length c^2/a0, set to one per 4-volume of the static patch.  
*Chosen by hand.* load of empty space  
*Quickest kill.* Large logarithms may appear and turn the pure number into a scale-dependent one.  
*Judge's note.* load of empty space free  
*Earlier attempts.* nothing like it on record

**464. Snapping noise ends at one amount of disorder** (CHANCE-061; F, worth 1; EDGE)  
*Premise.* In the random-field Ising model a slowly raised field flips regions in bursts, and one critical disorder separates one giant snap from many small ones (Sethna, crackling noise).  
*Chain.* 1. Regions of cold charge flip from calm to loose in the pull of matter. 2. a0 is the critical coercive field. 3. Energy lost round the loop per volume is what expansion must restore, tied to rho_DE c^2. 4. A hysteresis loop's area is independent of any constant.  
*To work out.* Critical field, loop area and coupling at critical disorder in three dimensions, as the dimensionless ratio field times jump over loop area.  
*Chosen by hand.* why disorder is critical  
*Quickest kill.* The critical field itself is not universal between lattices.  
*Judge's note.* critical field not universal; why critical  
*Earlier attempts.* nothing like it on record

**465. Least border for a given calm share** (CHANCE-063; F; BOUND)  
*Premise.* Among all sets of given probability under Gaussian weights, half-spaces have least border (Borell, Sudakov-Tsirelson), giving a universal border function of the share.  
*Chain.* 1. The state of the calm field over all its modes is Gaussian, calm meaning a set of states. 2. Leakage out of calm runs through the border, at least by the bound. 3. The leak is the push's loss of energy, and expansion refills it at 3 H_L. 4. Probabilities are normalised, so energy constants cancel.  
*To work out.* Border function at the share of cold charge that stays calm, computed from the law and not from 5.41, then leak balance.  
*Chosen by hand.* share; Gaussian state  
*Quickest kill.* Nothing makes the calm set a half-space in field space.  
*Judge's note.* calm share and Gaussian state free  
*Earlier attempts.* nothing like it on record

**466. Random-matrix screens at the load of greatest flow** (CHANCE-066; F, worth 1; BEST)  
*Premise.* The law is an average over square random matrices, and an open one-way lane settles by itself at half filling, so the free energy of the matrices is read at that one load.  
*Chain.* 1. (Joins CHANCE-001 with NONEQ-019.) Free energy per channel is 2 ln(n) - 1 + 1/n with n = g/g_N = 1 + 1/E. 2. Half filling means E = 1, n = 2. 3. One channel carries the law's own unit a0^2/(4 pi G). 4. A normalised eigenvalue law admits no constant.  
*Number.* kappa = `En((2*log(2)-1/2)/(4*pi))` = 3.77  
*Chosen by hand.* no free quantity; two readings: one energy unit per channel, and half filling in empty space  
*Quickest kill.* Empty space at E = 1 would hold a pull a0 everywhere.  
*Judge's note.* energy unit per channel and half filling are two choices  
*Earlier attempts.* near K864

**467. A queue fed by contact with the vacuum** (CHANCE-067; F, worth 1; RATE)  
*Premise.* The push is the length of a queue; its arrivals are growth by contact with the vacuum and its departures are loss to expansion, so both rates are known.  
*Chain.* 1. (Joins CHANCE-035 with NONEQ-046.) Load x = (4 pi G c rho_DE/a0)/(3 H_L) = c H_L/(2 a0). 2. Energy at that load is a0^2/(4 pi G) times -ln(1-x) - x, and it is all of rho_DE c^2. 3. So -ln(1-x) = x + 6 x^2, one root besides zero. 4. Idle probability sums to one, no constant.  
*Number.* kappa = `cH(1/(2*0.999077))` = 1.45  
*Chosen by hand.* no free quantity; readings: contact area 4 pi G/a0 per mass at speed c  
*Quickest kill.* A load so near the cap leaves empty space no room to answer a galaxy.  
*Judge's note.* second reading: other contact area or loss rate  
*Earlier attempts.* near K874

**468. Equal books with cells as wide as spreading allows** (CHANCE-068; F; BALANCE)  
*Premise.* What each cell of vacuum sends its charge receives, and the cell is as wide as light-limited spreading can keep even within one expansion time.  
*Chain.* 1. (Joins CHANCE-045 with NONEQ-047.) Equal books in a round cell: a0 = 8 pi G rho_DE R/3 = H_L^2 R. 2. Spreading constant c^2 t/3 with settling time t = c/a0, and R^2 = 6 D/H_L. 3. Eliminating R gives a0^3 = 2 (c H_L)^3. 4. A constant changes what is sent, so it counts.  
*Number.* kappa = `cH(2**(1/3))` = 3.65  
*Chosen by hand.* no free quantity; readings: settling time c/a0, round cells, spread just enough  
*Quickest kill.* Cells come out near horizon size, so galaxies would share one cell.  
*Judge's note.* settling time and cell shape chosen; cells come out wider than the horizon  
*Earlier attempts.* near K058

**469. Best restart with spreading at the light limit** (CHANCE-069; F, worth 1; BEST)  
*Premise.* Expansion restarts the push at 3 H_L and spreading is the largest causality allows, so the best-restart number fixes the one ratio left.  
*Chain.* 1. (Joins CHANCE-065 with NONEQ-047.) Restart optimum: r L^2/D = z^2 with z/2 = 1 - exp(-z). 2. D = c^3/(3 a0), the light-limited value for settling time c/a0. 3. The distance to cover is the reach L = c^2/a0. 4. So 9 c H_L/a0 = z^2; r holds the whole vacuum energy.  
*Number.* kappa = `cH(9/1.593624**2)` = 10.3  
*Chosen by hand.* no free quantity; readings: smooth dilution counted as restarts, reach c^2/a0, optimum reached  
*Quickest kill.* Replace restarts by smooth dilution: if no optimum survives, the number is empty.  
*Judge's note.* reach, settling time and restarts chosen  
*Earlier attempts.* nothing like it on record

**470. Full background that no supply can alter** (CHANCE-071; F, worth 1; BALANCE)  
*Premise.* The vacuum is the critical background of a condensing hopping process, kept from thinning by a reaction pair whose steady vacuum content ignores total supply.  
*Chain.* 1. (Joins CHANCE-030 with NONEQ-026.) Clumps, the cold charge, feed the background by contact, and the background feeds clumps. 2. Robustness fixes content as the ratio of two rates. 3. Condensation fixes the same content as 1/(b - 2). 4. The two together fix b, hence a0; added constants go into clumps.  
*To work out.* Hop exponent b from the law's logarithmic potential and both rates from settling at a0/c; solve the two contents for a0^2/(G rho_DE).  
*Chosen by hand.* map from content to places  
*Quickest kill.* Constant background needs steady feeding from halos, which measured cold density limits.  
*Judge's note.* map from content to places free  
*Earlier attempts.* nothing like it on record

**471. New groups born as old ones thin out** (CHANCE-072; F, worth 1; RATE)  
*Premise.* The law is the seating rule of random groups; new groups are born at the push's rate a0/c and lost at 3 H_L, which stops their endless growth.  
*Chain.* 1. (Joins CHANCE-021 with NONEQ-046.) Steady number per cell is a0/(3 c H_L). 2. A group of one has E = 1 and energy a0^2/(4 pi G) times (1 - ln 2). 3. Their product is rho_DE c^2, so (a0/(c H_L))^3 = 9/(2(1 - ln 2)). 4. No group, no energy.  
*Number.* kappa = `cH((9/(2*(1-log(2))))**(1/3))` = 7.08  
*Chosen by hand.* no free quantity; readings: each group fills its cell, birth rate a0/c with factor one  
*Quickest kill.* Birth at a steady rate per cell needs energy that expansion does not visibly supply.  
*Judge's note.* birth factor and cell filling chosen  
*Earlier attempts.* near K874

**472. Return time with the law as occupied share** (CHANCE-073; F, worth 1; RATE)  
*Premise.* By Kac's lemma return time is step time over the share of time loose, and the law itself says which share that is: load x occupied, 1 - x loose.  
*Chain.* 1. (Joins CHANCE-046 with NONEQ-052.) Return within one expansion time gives 1 - x = c H_L/a0. 2. Energy at load x is a0^2/(4 pi G) times -ln(1-x) - x, equal to rho_DE c^2. 3. With u = a0/(c H_L): u^2 (ln u - 1) + u = 3/2. 4. Energy at x = 0 is zero, no constant.  
*Number.* kappa = `cH(2.332587)` = 6.75  
*Chosen by hand.* no free quantity; readings: step time c/a0, return time equal to 1/H_L  
*Quickest kill.* The equality with 1/H_L is a limit, not a law; look for its cause.  
*Judge's note.* step time and return period chosen; 3 H_L gives another number  
*Earlier attempts.* nothing like it on record

**473. Stable web with exactly six partners each** (CHANCE-074; F; EDGE)  
*Premise.* A web of coupled pushes is stable up to a sharp coupling, and a packing that just holds has six partners per charge, which removes the unknown partner number.  
*Chain.* 1. (Joins CHANCE-037 with NONEQ-033.) The spectrum of a random web with six partners ends at 2 sqrt(5) couplings (Kesten-McKay). 2. Each partner carries a sixth of the response rate a0/c. 3. Damping is 3 H_L. 4. The edge gives (a0/c) sqrt(5)/3 = 3 H_L; damping counts all vacuum energy.  
*Number.* kappa = `cH(9/sqrt(5))` = 11.6  
*Chosen by hand.* no free quantity; readings: equal shares, tree-like web, sitting at the edge  
*Quickest kill.* A real packing has short loops, which move the spectral edge.  
*Judge's note.* equal shares, tree web and rate chosen  
*Earlier attempts.* nothing like it on record

**474. Escape at the flicker rate that loses the logarithm** (CHANCE-075; F, worth 1; RATE)  
*Premise.* Escape from calm over a flickering barrier is fastest at one flicker rate, where escape time is a pure number of crossing times, so no attempt rate remains.  
*Chain.* 1. (Joins CHANCE-009 with NONEQ-061.) At the optimum the high barrier drops out and only the crossing time c/a0 is left. 2. That least escape time equals 1/(3 H_L), the loss that expansion can make good. 3. The number is the minimum of an exactly solvable two-state problem. 4. Expansion contains all of rho_DE.  
*To work out.* Least mean escape time over the barrier of E - ln(1 + E) flickering on and off, in crossing times.  
*Chosen by hand.* crossing time c/a0; flicker at the optimum  
*Quickest kill.* Nothing tunes the clock's flicker to the optimum.  
*Judge's note.* crossing time chosen; nothing tunes the flicker  
*Earlier attempts.* near T5

**475. Dark threads renewed by their own activity** (CHANCE-076; F, worth 1; BALANCE)  
*Premise.* Zero lines of the calm field have a length per volume fixed by the wave number, and expansion as an active stress keeps making new ones, so they do not thin out.  
*Chain.* 1. (Joins CHANCE-054 with NONEQ-024.) Rice's count gives length k^2/(3 pi) per volume. 2. Active stress rho_DE c^2 against stiffness of the push sets the same spacing. 3. Equating both fixes k and so the slope a0. 4. An idle constant does no work and makes no threads.  
*To work out.* Active length of a form B medium with stress rho_DE c^2; equate to Rice spacing, with thread energy integrated from W.  
*Chosen by hand.* threads hold all vacuum energy  
*Quickest kill.* A steady thread network must have w = -1 through renewal alone; test its energy balance.  
*Judge's note.* threads holding all vacuum energy assumed  
*Earlier attempts.* nothing like it on record

**476. Cap that jostling only just never touches** (CHANCE-077; F, worth 2; EDGE)  
*Premise.* Feller's test tells whether a jostled quantity can ever reach its limit; near the push cap one number k decides.  
*Chain.* 1. Jostled load has spread [(1 - D) exp(D)]^k, k = cell energy unit over heat. 2. For k below 1 loads hit the cap, there calm breaks for good and its heat leaves; the rest is cooler and k rises. At k = 1 no load arrives and cooling ends. 3. The free energy per cell, minus the log of the mean weight over the ball of loads, is positive. 4. New space brings new cells, so it is rho_DE.  
*Number.* kappa = `En(-log(9*exp(1)-24)/(4*pi))` = 4.05  
*Chosen by hand.* all loads in the ball equally likely beforehand; that breaking removes heat  
*Quickest kill.* If a break leaves its heat in the medium, k falls and runs away  
*Judge's note.* even prior over the ball; free energy or mean energy as the vacuum's; closes the one-grain choice of NONEQ-069  
*Earlier attempts.* near K871

**477. Kicks that can be divided without end** (CHANCE-078; F, worth 1; SAME)  
*Premise.* If space has no smallest cell, random pushes must be sums of ever smaller independent parts.  
*Chain.* 1. The push energy -D - ln(1 - D) is exactly the log-average of one of them, the gamma process less its mean: endless small one-sided kicks. 2. Cell size drops out. 3. One-sided kicks have a mean drift, which must be taken off for empty space to stay at rest; that even counter-push is a term of the vacuum, rho_DE. 4. Kick size a0 and drift belong to one kick law, which is all there is.  
*To work out.* Work the drift per volume and time into energy per volume with stiffness 1/(4 pi G) and signals at c; ratio to a0^2/G.  
*Chosen by hand.* that the counter-push stores energy  
*Quickest kill.* The mean of a kick has a direction, so by symmetry it averages out  
*Judge's note.* that the counter-push stores energy; its direction averages out  
*Earlier attempts.* near K871

**478. Every path as likely as any other** (CHANCE-079; F; RATE)  
*Premise.* If all long paths are equally likely a walker gathers where paths are many, and a pull appears that no force has made (Burda and others).  
*Chain.* 1. Let calm charge take light-speed steps inside the cosmic patch. 2. The number of paths grows at a rate set by the lowest wave of the patch; add space's own growth 3 H_L. 3. The pull is c^2 times twice the slope of the log of that wave. 4. Beside a mass the wave is dented; the pull at which the dent leaves the patch wave is a0.  
*To work out.* Lowest wave of a light-speed walk with short memory on the static patch with a central mass; find where the count pull departs from Newton.  
*Chosen by hand.* step length of the walk  
*Quickest kill.* If step length does not drop out, a0 is free  
*Judge's note.* step length of the walk  
*Earlier attempts.* near I224

**479. Surrounded from all sides at even odds** (CHANCE-080; F; BALANCE)  
*Premise.* The chance that n random directions leave some half of space empty depends on n alone, if each direction is as likely as its opposite; in three dimensions it is one half at six (Wendel).  
*Chain.* 1. A cell of space is held if the pushes on it surround it; otherwise it slips and gains another neighbour. Slipping is the drive. 2. It ends when gain and loss of neighbours balance, at the even-odds count. 3. Each contact carries at most a0/(4 pi G) times its area and stores W. 4. Energy per held cell is constant and new space comes as new cells: rho_DE.  
*To work out.* Mean load per contact for a cell held by the even-odds number, with border pressure rho_DE c^2; energy per volume in a0^2/G.  
*Chosen by hand.* loss rule of neighbours  
*Quickest kill.* Contact area may not drop out against cell volume  
*Judge's note.* loss rule of neighbours; contact area against volume  
*Earlier attempts.* nothing like it on record
