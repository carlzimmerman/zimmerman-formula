# 17. Optimisation, control, inference

Rows 816 to 869 of the 1,000 ([all titles](../KAPPA_1000.md), [what came of it](../README.md), [notation](../BRIEF_FOR_WRITERS.md)). These are ideas, not results; none derives kappa.

**816. Vacuum energy as the duality gap of a barrier** (OPT-001; F, worth 1; SAME)  
*Premise.* The push energy is exactly a logarithmic barrier that keeps the flux P inside its cap, which always leaves a duality gap.  
*Chain.* With load x = 4 pi G P/a0 the law integrates to W = (a0^2/(4 pi G)) (-x - ln(1-x)), the barrier of interior-point theory (Nesterov, Nemirovskii). A barrier problem misses the true optimum by weight times barrier parameter nu, where nu = sup W'^2/(W W'') = sup x^2 = 1. The weight is a0^2/(4 pi G), so the gap is rho_DE c^2. An added constant shifts primal and dual values alike and drops out.  
*Number.* kappa = `En(1/(4*pi))` = 3.54  
*Chosen by hand.* That the gap gravitates, and that it is the whole vacuum energy.  
*Quickest kill.* Show the gap of a galaxy plus empty space is not uniform.  
*Earlier attempts.* near K891

**817. Water level of a shared noise budget** (OPT-002; F, worth 1; BEST)  
*Premise.* Modes of the calm charge share a fixed power over channels of unequal noise, and the optimal sharing (Shannon water-filling) has one common level everywhere.  
*Chain.* Each wavelength of P is a channel whose noise is its own stiffness 4 pi G. Filling up to one level gives all used modes equal marginal energy; the level is the uniform energy density rho_DE c^2. Only the difference between level and noise carries power, so a constant added to both is empty.  
*To work out.* Solve water-filling for isotropic longitudinal modes with the law's own second derivative as noise and the total flux cap as budget; read level over a0^2/G.  
*Chosen by hand.* The budget and the shortest mode kept.  
*Quickest kill.* Show the level depends on the shortest wavelength kept; then the number is not pure.  
*Earlier attempts.* nothing like it on record

**818. Bode's waterbed for the vacuum's response** (OPT-003; F, worth 2; RATE)  
*Premise.* A causal linear response cannot be quiet at all frequencies: Bode's sensitivity integral fixes the total, and an unstable mode adds pi times its growth rate.  
*Chain.* The calm charge is the feedback that screens pull below a0; its response lag is of order a0/c. Expansion is an unstable mode of rate H set by rho_DE. The integral of ln|S| over frequency equals pi times the sum of unstable rates, tying suppression over a band a0/c to H.  
*To work out.* Linearise the push plus charge around empty expanding space, take S(omega), and solve integral ln|S| d omega = 3 pi H for a0/(c H).  
*Chosen by hand.* Which degree of freedom is the output that is kept quiet.  
*Quickest kill.* If the charge's linear response has relative degree one, the integral gets an extra free term.  
*Earlier attempts.* near I139

**819. Optimal regulator margins of the push** (OPT-004; F, worth 1; BEST)  
*Premise.* If the push is the cost-minimising feedback on the charge, Kalman's return difference inequality |1 + L| >= 1 must hold at every frequency.  
*Chain.* Take the energy W plus kinetic energy as the quadratic cost near rest. The minimising feedback is unique and solves a Riccati equation. Its gain is the push stiffness, set by a0; the plant it stabilises is the vacuum's stretching, set by rho_DE. Constants in the cost make the long-time cost diverge and are not allowed.  
*To work out.* Solve the scalar Riccati equation for the plant r'' = H^2 r + u with cost from W and the charge's inertia; get the closed-loop rate in units of H.  
*Chosen by hand.* The relative weight of push energy and motion energy.  
*Quickest kill.* Show that the action's sign (kinetic minus potential) never gives a regulator cost.  
*Earlier attempts.* near I139

**820. Small gain round the vacuum-push loop** (OPT-005; F, worth 1; EDGE)  
*Premise.* A closed loop of two responses stays stable only while the product of their gains is below one (small gain theorem), and growth drives it to that edge.  
*Chain.* The push polarises the vacuum; the vacuum's stretching stresses the push. First gain: change of P per change of expansion, set by a0. Second gain: change of expansion per change of push energy, set by G and rho_DE. Any added constant alters the second gain.  
*To work out.* Compute both L2 gains in de Sitter space with the adopted W and set the product to one.  
*Chosen by hand.* That the state drifts up to the edge and not away from it.  
*Quickest kill.* If either gain vanishes for uniform fields the loop is open and nothing is fixed.  
*Earlier attempts.* nothing like it on record

**821. Most probable flux history at fixed mean flux** (OPT-008; F, worth 1; BEST)  
*Premise.* Among all histories with the observed mean flux and mean dwell time, nature shows the one of greatest path entropy (maximum caliber).  
*Chain.* A unit of charge either passes flux or waits. Fixing two averages gives a two-parameter path ensemble, whose load follows E/(1+E) exactly with E the ratio of the two rates. The caliber itself, path entropy per volume and time, is rho_DE. Probabilities are normalised, so an additive constant in the action per path cancels.  
*To work out.* Compute caliber per unit four-volume for the two-state path ensemble and convert to energy.  
*Chosen by hand.* The action per path step; it brings in Planck's constant unless it cancels.  
*Quickest kill.* Dimensional check: if the unit of action does not cancel between push and vacuum the idea is dead.  
*Earlier attempts.* near K615

**822. Extreme physical information for the cold charge** (OPT-010; F; BEST)  
*Premise.* Frieden's principle takes the loss between bound information J and acquired information I as extremal, with an efficiency I/J that each theory must fix.  
*Chain.* Estimating where the charge sits gives Fisher information as a gradient energy, the push. The zero of I - q J gives the static law, and the same q ties gradient energy to rho_DE. The demand that the loss vanishes point by point, not only on average, removes any additive constant.  
*To work out.* Do the variational problem for the longitudinal field P with a capped amplitude and find q from self-consistency of the point-by-point zero condition.  
*Chosen by hand.* The form of J.  
*Quickest kill.* If q stays free for a real vector field in three dimensions, nothing is gained.  
*Earlier attempts.* near I147

**823. Selfish flux lines cost more: price of anarchy** (OPT-012; F, worth 1; BEST)  
*Premise.* Flux lines that each take their own cheapest path reach a Wardrop equilibrium whose total cost exceeds the best one by a bounded ratio (Roughgarden and Tardos).  
*Chain.* The delay per line is the push E(x) = x/(1-x), x the load. The wasted energy, equilibrium minus optimum, cannot be recovered by any local move and is uniform in a uniform network: rho_DE c^2 in units a0^2/G. A constant added to every path changes nothing in the difference.  
*To work out.* Compute the worst-case excess cost density of the delay x/(1-x) over loads up to the let-go load on a network of parallel paths.  
*Chosen by hand.* Which load empty space carries.  
*Quickest kill.* The field equation already minimises total energy; if so, equilibrium equals optimum and the excess is zero.  
*Earlier attempts.* nothing like it on record

**824. Proportional fairness between push and stretching** (OPT-015; F, worth 1; BEST)  
*Premise.* Two users of one resource who bargain without outside force reach Nash's solution, the greatest product of their gains.  
*Chain.* The resource is the energy of a horizon cell. One user stretches space, gain measured by rho_DE; the other holds charge apart, gain measured by a0^2/G. Nash's axioms give the greatest product, equal logarithmic marginal gains. The solution ignores the zero of either scale, so an added constant does nothing.  
*To work out.* Write both gains as functions of the share using Friedmann's equation and the adopted W, then maximise the product.  
*Chosen by hand.* That the two sectors draw on one fixed total.  
*Quickest kill.* If one gain is linear and the other too, the answer is an equal split by symmetry and carries no physics.  
*Earlier attempts.* nothing like it on record

**825. Second price: charge pays for what it displaces** (OPT-016; F; UNIV)  
*Premise.* In an auction where each bidder pays the loss it causes to others, truthful bids are best and the revenue does not depend on the auction's rules (revenue equivalence).  
*Chain.* The patch goes to the stronger pull and the winner's field is reduced by the loser's: the meeting surface. The revenue, energy left in the patch, depends only on the spread of pulls, not on dynamics. Its average is rho_DE c^2, the spread's unit is a0. A constant added to all bids leaves the winner and payment differences unchanged.  
*To work out.* Take the pull distribution of random lumps cut at a0, compute the mean second-highest field energy per volume.  
*Chosen by hand.* The number of competing lumps per patch.  
*Quickest kill.* The mean second-highest energy depends on lump mass.  
*Earlier attempts.* nothing like it on record

**826. Rounding error of a charge stored in cells** (OPT-018; F, worth 1; BEST)  
*Premise.* Replacing a smooth field by finite cells leaves a mean squared error with a universal shape factor, least for one lattice (Zador, Gersho).  
*Chain.* Suppose the charge can hold only definite displacements, since its flux is capped. A smooth pull is then rounded to the nearest allowed cell. The leftover error energy is the same everywhere: rho_DE c^2. The cell size is the cap a0/(4 pi G). Error energy is measured from the rounded field, so it has no free zero.  
*To work out.* Compute the normalised second moment of the optimal lattice in P-space, and multiply by 2 pi G.  
*Chosen by hand.* The relation between cap and cell spacing.  
*Quickest kill.* A lattice in P-space breaks rotation symmetry; test for preferred directions of the pull.  
*Earlier attempts.* nothing like it on record

**827. Steady error of the best running estimate** (OPT-021; F, worth 1; BEST)  
*Premise.* A filter tracking a drifting signal through noise settles to a fixed error set by a Riccati equation (Kalman, Bucy).  
*Chain.* The calm charge must follow a changing pull using local signals only. Drift comes from expansion, rate H; noise from the graininess of its own flux. The stationary error energy is the least any local follower can have, and it is uniform: rho_DE c^2. Because error is a variance, it has a true zero and no constant can be added.  
*To work out.* Solve the stationary Riccati equation with drift strength H and noise from W's curvature; get error energy over a0^2/G.  
*Chosen by hand.* Noise strength of the flux.  
*Quickest kill.* If the charge follows the pull exactly in the static limit, the error is zero.  
*Earlier attempts.* nothing like it on record

**828. Data rate needed to hold a stretching space** (OPT-022; F, worth 1; RATE)  
*Premise.* An unstable system can be held only if its controller receives information faster than its summed unstable rates (data-rate theorem, Nair and Evans).  
*Chain.* A calm lump in expanding space must hold its shape against stretching at rate H in three directions: 3H nats per second. Signals come as pulls with finite sharpness: the law cannot tell pulls apart below its own unit a0, so the rate carried grows with a0/c. More vacuum energy would raise H beyond what the push can carry, so an added constant is refused.  
*To work out.* Compute the information rate of a signal through the static law with bandwidth a0/c and flux cap, and equate to 3 H.  
*Chosen by hand.* Signal-to-noise ratio of the pull.  
*Quickest kill.* Lumps far above the threshold hold themselves by energy.  
*Earlier attempts.* near I139

**829. Information and error bound together in a drift** (OPT-023; F, worth 3; SYMM)  
*Premise.* For any signal in white noise the information gained equals half the running sum of its squared estimation error (Duncan; Guo, Shamai, Verdu).  
*Chain.* Let the pull of all matter be the signal and the vacuum the noise in which the charge reads it. Information gained is stored as push energy; estimation error is energy that stays in the vacuum. Duncan's identity ties both without any reference to the shape of the signal. The two energies share the signal-to-noise ratio (g/a0).  
*To work out.* Find the signal prior for which stored information equals -x - ln(1-x), then compute its error at zero load in the same units.  
*Chosen by hand.* The noise density, which must be a0^2 times a time.  
*Quickest kill.* No prior may give this W; test by the required convexity in signal-to-noise ratio.  
*Worked on:* [FREE](../worked/OPT-023.md)  
*Earlier attempts.* nothing like it on record

**830. Fastest crossing with a capped thrust** (OPT-024; F, worth 1; RATE)  
*Premise.* The time-optimal path under a bounded force uses full thrust and then full brake, with one switch (Pontryagin's maximum principle).  
*Chain.* The push is a bounded control: its flux cannot pass a0/(4 pi G). Charge displaced from calm returns in least time when the push is at its cap throughout. The return time from the largest calm displacement must not exceed the stretching time 1/H, or the calm state is lost. Equality ties a0, c and rho_DE. Along an optimal free-time path Pontryagin's Hamiltonian is exactly zero, which forbids a loose constant.  
*To work out.* Integrate the bang-bang orbit with cosmic stretching and find the critical a0/(c H).  
*Chosen by hand.* The largest calm displacement.  
*Quickest kill.* Real charge follows an action, not least time; show one case where the two orbits differ.  
*Earlier attempts.* nothing like it on record

**831. Empty space as the turnpike of a long history** (OPT-025; F, worth 1; BEST)  
*Premise.* Long optimal paths spend nearly all their time near one steady state (turnpike theorem).  
*Chain.* Read cosmic history as an extremal of the gravitational action with the push included. The steady state that attracts is de Sitter space with a definite uniform push energy. The turnpike condition is that the steady state itself extremises running cost under the steady constraint, one equation between a0^2/G and rho_DE. A constant in the running cost moves the steady state, so it is not free.  
*To work out.* Write the reduced action for scale factor and calm fraction, find the hyperbolic steady point and its running cost.  
*Chosen by hand.* The uniform push energy in a homogeneous state.  
*Quickest kill.* If the homogeneous push vanishes by symmetry the steady state has no a0 in it.  
*Earlier attempts.* nothing like it on record

**832. The law as the best sensor for random pulls** (OPT-028; F, worth 1; BEST)  
*Premise.* A sensor with limited output passes on most information when its response curve is the cumulative distribution of its inputs (Laughlin's rule).  
*Chain.* The response x = E/(1+E) rises like a cumulative distribution whose median input is E = 1. So a0 is the median pull. In space with uniform random sources plus the vacuum's repulsion, pull statistics at late times are governed by rho_DE.  
*To work out.* Compute the distribution of pulls on calm charge in the frozen late universe and test whether it is log-logistic; take its median over c sqrt(G rho_DE).  
*Chosen by hand.* How the charge adapts, and that it has frozen by now.  
*Quickest kill.* The median pull in present space from surveys is far below a0; if that holds the idea dies.  
*Earlier attempts.* nothing like it on record

**833. Best pairing of opposite charges at random** (OPT-035; F, worth 1; UNIV)  
*Premise.* The least cost of pairing many points at random tends to a fixed number, zeta(2) for exponential costs (Aldous, Parisi).  
*Chain.* The vacuum holds equal amounts of push charge of both signs, paired so as to waste least energy. The leftover cost per pair does not vanish and does not depend on details. That leftover is rho_DE c^2, while the cost of the marginal longest pair is where the push breaks, a0. Pairing cost has a natural zero at contact.  
*To work out.* Solve the cavity equations for pairing with 1/r pulls in three dimensions and get mean energy density over squared marginal pull.  
*Chosen by hand.* That marginal pairs define a0, and the pair density must cancel.  
*Quickest kill.* The ratio scales with pair charge unless both are taken at one scale; check by dimensions.  
*Earlier attempts.* nothing like it on record

**834. Twice as many constraints as freedoms** (OPT-036; F, worth 1; EDGE)  
*Premise.* A linear element can satisfy random demands only up to two per degree of freedom (Cover's counting theorem).  
*Chain.* Each cell of vacuum must arrange its P, three components, to agree with pulls from many past states. Up to twice three demands can be met with zero energy; above it the misfit energy is finite. The universe accumulates demands until the edge. Just past the edge the misfit energy per demand is a pure number times a0^2/G, and is rho_DE.  
*To work out.* Do Gardner's calculation for P bounded by its cap with the law's W as cost; find the energy at the edge where solutions vanish.  
*Chosen by hand.* That demands are random and independent.  
*Quickest kill.* At the edge itself the misfit energy starts from zero, so an extra condition is needed.  
*Earlier attempts.* nothing like it on record

**835. Calm and loose charge as rival strategies** (OPT-038; F, worth 1; BALANCE)  
*Premise.* A mixture of two behaviours is steady only where both earn the same (evolutionarily stable state).  
*Chain.* Calm parcels pay energy a0^2/G to meet each other; loose ones pay by losing binding. Payoffs depend on the calm share, giving replicator dynamics with one interior rest point. At rest no parcel gains by switching: the common payoff is the uniform energy per volume, rho_DE. The common payoff is a computed value, so its level cannot be shifted.  
*To work out.* Compute the payoff matrix from pair energies calm-calm, calm-loose and loose-loose with the adopted W; solve for share and payoff.  
*Chosen by hand.* The interaction volume of a pair.  
*Quickest kill.* Adding the same constant to all payoffs leaves the share unchanged; show gravity sees the payoff itself or the idea fails.  
*Earlier attempts.* nothing like it on record

**836. Largest uncertainty a push loop can survive** (OPT-039; F; BEST)  
*Premise.* Every plant has a best possible stability margin against unknown coprime-factor errors, computed from two Riccati equations (Glover and McFarlane).  
*Chain.* The calm state that survives is the one with the best margin. The plant is stretching space with growth rate H; the controller is the push with rate a0/c. The optimum controller gain is a definite multiple of the plant's rate and the margin is a pure number. A constant acting on the plant's input changes the rate, so it changes a0 too.  
*To work out.* Solve both Riccati equations for the plant 1/(s^2 - H^2), get the optimal controller, read its static stiffness and bandwidth.  
*Chosen by hand.* Scaling of input against output, which changes the gain.  
*Quickest kill.* The answer depends on that scaling; without a reason for it the number is arbitrary.  
*Earlier attempts.* near I139

**837. Push scale set by the evidence for it** (OPT-040; F, worth 1; BEST)  
*Premise.* The best width for a prior is where the count of well-determined directions balances prior misfit (MacKay's evidence rule).  
*Chain.* The calm charge carries a distribution of P with width set by a0. Its surroundings determine some directions and leave others free. Maximising the total weight of all configurations over the width gives: number of determined modes = 2 times energy over width. The undetermined modes keep their prior energy, which is uniform and is rho_DE.  
*To work out.* Make a0 a slow field in the partition function of W, integrate P over a patch with stiffness from gravity and take the saddle.  
*Chosen by hand.* The mode density, a shortest length.  
*Quickest kill.* Mode counting brings in a cut-off; if a0 then depends on it the number is not pure.  
*Earlier attempts.* nothing like it on record

**838. The push as the scale-free divergence** (OPT-042; F, worth 1; SAME)  
*Premise.* The only Bregman divergence unchanged when both arguments are scaled together is Itakura and Saito's, u - ln u - 1.  
*Chain.* With u = 1 - x, x the load, the push energy -x - ln(1-x) is exactly this divergence from the unloaded state. The unit a0^2/G must then come from the reference state itself, whose own energy is the only density present: rho_DE. Uniqueness forbids an added constant, because a divergence is zero at u = 1. The link is the divergence of the loose state from the calm one.  
*To work out.* Evaluate the divergence between the state that has let go and the calm state in units of the prefactor.  
*Chosen by hand.* Which two states define the vacuum's misfit.  
*Quickest kill.* If the loose state has u = 1 too, the misfit is zero and there is no vacuum energy.  
*Earlier attempts.* near K891

**839. Best guarded against losses it has met** (OPT-043; F; BEST)  
*Premise.* A system that spreads limited protection to minimise expected loss reaches power-law losses with fixed exponents (highly optimised tolerance, Carlson and Doyle).  
*Chain.* The resource is flux capacity, the loss is charge that lets go. Shares surviving repeated infall are those with best use of capacity. The optimum relates local capacity to local risk by an exponent fixed by dimension. The unspent capacity, equal everywhere at the optimum by the Lagrange condition, is the vacuum energy. The multiplier is a computed price and not a free constant.  
*To work out.* Solve the loss-resource problem in three dimensions with the law's W as cost and structure's infall spectrum as risk; get the multiplier over a0^2/G.  
*Chosen by hand.* The infall spectrum.  
*Quickest kill.* The multiplier depends on the infall spectrum, which is not a pure number.  
*Earlier attempts.* nothing like it on record

**840. No free energy from cycling push and vacuum** (OPT-044; F, worth 1; SYMM)  
*Premise.* If no closed cycle yields work without risk, all prices follow from one common discounting measure (fundamental theorem of asset pricing).  
*Chain.* If the push scale and vacuum energy were independent, some loop would give net work. Forbidding this makes one integrability condition between dW and the pressure work -rho_DE c^2 dV. With discount rate H the condition is a linear equation for the value of an unloaded cell, whose only bounded solution fixes rho_DE; an added constant is not bounded.  
*To work out.* Write work round the load-stretch loop with a0 a function of vacuum density, set the loop integral to zero, solve the first-order equation.  
*Chosen by hand.* How a0 moves when the vacuum is stretched.  
*Quickest kill.* Any conservative system passes the loop test already, so the condition may be an identity.  
*Earlier attempts.* nothing like it on record

**841. Fair division of a shared field energy** (OPT-046; F; UNIV)  
*Premise.* The only division of a joint gain that is symmetric, additive and neutral is Shapley's average over orders of arrival.  
*Chain.* Field energy of two overlapping sources has a cross term owned by neither. Applied to calm charge and horizon, the vacuum's part of the cross term is rho_DE c^2, the charge's part is in units a0^2/G. The rule on idle members forbids a constant: a cell with no field gets nothing.  
*To work out.* Compute the cross energy of the capped flux with the horizon's flux over a static patch and average over orders of assembly.  
*Chosen by hand.* Treating the horizon as a member with its own flux.  
*Quickest kill.* Known results show gravitational field energy has no unique local density.  
*Earlier attempts.* nothing like it on record

**842. Vacuum energy as the constant of a crowd game** (OPT-047; F; MATCH)  
*Premise.* A large crowd in which each member avoids congestion settles to a steady state whose equation contains one unknown constant, fixed as an eigenvalue (mean-field games, Lasry and Lions).  
*Chain.* Let each parcel of cold charge minimise its long-time mean action given the density of all others. The push F has scale a0, and lambda is the uniform energy per parcel, giving rho_DE. Normalisation of m fixes lambda, so no constant can be added.  
*To work out.* Solve the ergodic system on a closed three-sphere of radius c/H, and close lambda = rho_DE c^2 per parcel self-consistently.  
*Chosen by hand.* The parcel mass must drop out.  
*Quickest kill.* On a uniform sphere the solution is trivial, lambda = F(mean density), which returns a density and not a number.  
*Earlier attempts.* nothing like it on record

**843. Cost of staying calm forever** (OPT-048; F, worth 1; RATE)  
*Premise.* The chance that a wandering system stays inside a set for time T falls as exp(-lambda T), lambda being a principal eigenvalue (Donsker and Varadhan).  
*Chain.* Calm charge must keep its load below the cap. The decay rate lambda of the staying probability is the exact rate at which calm volume is lost. Expansion makes new volume at 3H. A steady calm vacuum needs both rates equal, giving H in units a0/c. Eigenvalues of a generator have a fixed zero, so no constant enters.  
*To work out.* Find the lowest eigenvalue of the diffusion generator on the ball |x| < 1 with drift from W and absorbing wall at the cap.  
*Chosen by hand.* The diffusion strength of the load.  
*Quickest kill.* The barrier diverges logarithmically at the cap; for weak noise lambda is zero.  
*Earlier attempts.* near I107

**844. Sign rules for a field and its spectrum** (OPT-049; F, worth 1; BOUND)  
*Premise.* A function and its Fourier transform cannot both stay positive beyond small radii (sign uncertainty, Bourgain, Clozel, Kahane; Cohn and Goncalves).  
*Chain.* The correlation of the push field and its power spectrum must each keep a sign: positive power, and repulsion at large distance. The theorem then bounds the product of the two radii from below. One radius is c^2/a0, where the push takes over; the other is the wavenumber of the horizon. Equality is reached by an extremal function, taken as the least-energy state.  
*To work out.* Bound numerically the best radius product for vector fields in three dimensions under the push's sign conditions; convert to a0/(c H).  
*Chosen by hand.* That the vacuum saturates the bound.  
*Quickest kill.* If the ordinary Bunch-Davies state is far from the bound there is no reason for saturation.  
*Earlier attempts.* nothing like it on record

**845. Best placed sources for reading a field** (OPT-051; F; UNIV)  
*Premise.* An experiment design is optimal exactly when the largest prediction variance equals the number of unknowns (Kiefer and Wolfowitz).  
*Chain.* A local law needs every point of space to know the field equally well from its surroundings. Take the sources that define a uniform state as the design, and the field's local unknowns as parameters. The theorem fixes the largest variance to a whole number, the count of unknowns. That count links field variance a0^2 to source variance rho_DE.  
*To work out.* Count independent components of pull plus tide in vacuum, and compute noise per source mass element from W'' to get rho_DE over a0^2/G.  
*Chosen by hand.* Reading physical fluctuation as prediction variance.  
*Quickest kill.* Nothing in the action drives sources toward an optimal design; test with the charge's equation of motion.  
*Earlier attempts.* nothing like it on record

**846. States that fit in a patch and a band** (OPT-052; F, worth 1; EDGE)  
*Premise.* The number of independent signals in a region and a wavelength band is a volume in phase space, with a sharp plunge of eigenvalues at the edge (Slepian, Landau).  
*Chain.* The push acts only on wavelengths above c^2/a0; the horizon admits only regions below c/H. The number of well concentrated longitudinal modes is the product of both volumes. The calm vacuum needs at least one such mode or it has no push at all. Marginal existence, eigenvalue one half, fixes c^2/a0 against c/H.  
*To work out.* Find the radius times wavenumber product at which the lowest longitudinal Slepian eigenvalue on a horizon ball equals one half.  
*Chosen by hand.* Why the vacuum sits at the marginal value.  
*Quickest kill.* The marginal value one half is a convention of concentration, not a physical event.  
*Earlier attempts.* nothing like it on record

**847. Agreement among cells that may fail** (OPT-053; F; EDGE)  
*Premise.* Cells that exchange signals can agree on one value only if fewer than one third of them are faulty (Lamport, Shostak, Pease; Fischer, Lynch, Merritt).  
*Chain.* Loose charge gives arbitrary signals and acts as faulty cells. Agreement survives until the loose share reaches one third; growth of structure drives it there. The loose share holds energy that cannot be returned, rho_DE; the calm share holds a0^2/G. Agreement is on a value, so a cell with an added constant would be voted out.  
*To work out.* Build a local majority rule for a0 with loose cells, find the critical loose share in three dimensions and both energies.  
*Chosen by hand.* How cells vote, and energy per loose cell.  
*Quickest kill.* Local dynamics with noise in three dimensions may agree without any one-third limit.  
*Earlier attempts.* nothing like it on record

**848. Integral action wipes out a constant vacuum** (OPT-054; F, worth 2; RATE)  
*Premise.* A loop rejects a constant disturbance completely only if it contains an integrator (internal model principle, Francis and Wonham), and then follows a ramp with fixed lag.  
*Chain.* A bare vacuum constant is a constant disturbance on expansion. Let the calm charge integrate the misfit: it stores what it has felt. Then any constant, old or new, is erased. What stays is the ramp error: the charge thins at rate 3H and the loop lags. The lag energy is rho_DE c^2.  
*To work out.* Write a local covariant integrator, linearise the loop with gain a0/c and thinning 3H, and solve for the steady lag.  
*Chosen by hand.* The integrator's gain in units a0/c.  
*Quickest kill.* A causal integrator also erases slow matter density; check that Friedmann's equation in the matter age survives.  
*Earlier attempts.* nothing like it on record

**849. A capped push that overshoots and cycles** (OPT-055; F, worth 1; SAME)  
*Premise.* A feedback with a capped output around a lagging plant does not settle but runs a steady cycle.  
*Chain.* The push saturates at a0; its reaction lags by the crossing time. Around the balance this gives a small unending cycle in each cell. The cycle's mean energy looks like a uniform fluid, and its amplitude is a fixed multiple of the cap. So rho_DE c^2 is a multiple of a0^2/G with the relay factor 4/pi inside.  
*To work out.* Find the limit cycle of a mass in H^2 r with force -a0 sgn(r) delayed by r/c, average its energy density and pressure.  
*Chosen by hand.* The delay, and w = -1 of the averaged cycle.  
*Quickest kill.* The virial theorem gives the averaged oscillation a pressure; if it is not minus the energy density it is not vacuum.  
*Earlier attempts.* nothing like it on record

**850. Vacuum that finds its optimum by trembling** (OPT-056; F; SAME)  
*Premise.* A system that finds the top of an unknown curve always keeps a loss proportional to the square of the tremble (extremum seeking).  
*Chain.* The vacuum value drifts toward the point of least total energy with no knowledge of it, using its own fluctuations. The curve is the push energy, curvature 4 pi G at rest. The tremble amplitude cannot fall below the smallest load that the push can sense, the let-go load. The unavoidable loss, half curvature times tremble squared, is rho_DE.  
*To work out.* Compute the averaged loss for a tremble at the let-go load using the full W.  
*Chosen by hand.* The let-go load itself, 0.074, which is an input here.  
*Quickest kill.* The loss is far smaller than a0^2/G because the load is small; compare with rho_DE.  
*Earlier attempts.* nothing like it on record

**851. Stability for every lag inside a sector** (OPT-057; F, worth 1; EDGE)  
*Premise.* A loop with a nonlinear element stays stable for all shapes in a sector if the linear part's Popov plot stays right of a line.  
*Chain.* Turned round, the law x = E/(1+E) lies between slopes 0 and 1. The linear part is propagation in de Sitter space with rate H and delay. The Popov limit fixes the largest permitted loop gain, that is a0 against c H. An added constant shifts H and thus the plot.  
*To work out.* Take the retarded longitudinal response at the centre of the static patch, draw its Popov plot and find the critical line.  
*Chosen by hand.* That nature sits at the limit and not inside it.  
*Quickest kill.* If the plot stays in the right half plane every gain is stable and no limit exists.  
*Earlier attempts.* near I139

**852. Stored energy equals what can be taken out** (OPT-058; F, worth 1; SAME)  
*Premise.* A passive system has a least storage function, the energy that can be extracted, and a greatest one, the energy needed to build it (Willems).  
*Chain.* For the calm charge in stretching space these two differ. All admissible energies lie between them. The energy that gravitates is the available one; the gap to the required one is paid by and stays in the vacuum, rho_DE. Both are zero at rest by definition, so no constant fits between them.  
*To work out.* Compute available storage and required supply for a unit cell with W and Hubble damping; evaluate the gap at the let-go load and at the cap.  
*Chosen by hand.* At which load the gap is read.  
*Quickest kill.* For a slow cycle the gap vanishes; then the number depends on the speed of loading.  
*Earlier attempts.* nothing like it on record

**853. A finite store used up at the growth rate** (OPT-059; F; RATE)  
*Premise.* The price of an exhaustible stock grows at exactly the discount rate along the best path of use (Hotelling's rule).  
*Chain.* The cold charge is a finite store whose push energy feeds the vacuum's volume growth. Spending it best over all future time makes its marginal energy rise at the discount rate H. The rising price ends at the choke price where the push reaches its cap a0. Initial price, stock and cap then fix one relation. The vacuum energy is the constant flow this supports.  
*To work out.* Solve the optimal use path; get steady energy over a0^2/G.  
*Chosen by hand.* The reason for optimal use; the share 5.41 enters.  
*Quickest kill.* Dark energy fed by a falling stock would drift.  
*Earlier attempts.* near K874

**854. Square root law of batch renewal** (OPT-060; F, worth 1; BEST)  
*Premise.* When renewal has a fixed cost per event, the best batch size is a square root and both costs become equal (Harris's lot formula).  
*Chain.* Calm charge renews its field in lumps, not steadily, because letting go has a threshold. Each renewal costs a surface energy in a0; waiting costs dilution at rate H. The best renewal interval is a square root of their ratio, so a0 goes as c sqrt(G rho_DE). A constant cost paid at all times does not shift the optimum.  
*To work out.* Identify surface cost and holding cost from the letting-go of a cell with W and compute the equal-cost energy density.  
*Chosen by hand.* What a renewal event is in the action.  
*Quickest kill.* Find whether letting go is reversible; if it costs nothing no batch size exists.  
*Earlier attempts.* nothing like it on record

**855. Widest gap in a network of cells** (OPT-061; F, worth 1; RATE)  
*Premise.* A network with z neighbours per cell cannot have a spectral gap wider than the one set by 2 sqrt(z-1) (Alon and Boppana), and the best networks reach it.  
*Chain.* Vacuum cells pass flux to z neighbours. The least slow mode relaxes at rate (z - 2 sqrt(z-1)) times the hop rate a0/c. It must keep pace with stretching at rate H. Equality gives a0/(c H) as a function of z only. A uniform constant is the trivial mode of the network, outside the gap.  
*To work out.* Find z for a space-filling set of cells separated by meeting surfaces, or for a tiling of hyperbolic light-ray space, and evaluate the gap.  
*Chosen by hand.* The number z.  
*Quickest kill.* Flat three-dimensional networks have no gap at all, whatever z; the network must be tree-like.  
*Earlier attempts.* nothing like it on record

**856. Only links falling as 1/r^3 can be navigated** (OPT-062; F, worth 1; RATE)  
*Premise.* Local steps find a distant target quickly only if long links have probability falling as distance to the power of the dimension (Kleinberg).  
*Chain.* Flux from a mass must find its way to the horizon by local choices. Links between cells made by neighbours' fields fall as 1/r^3 in three dimensions, the one searchable case. The number of shells from c^2/a0 to c/H is then fixed by one complete delivery per hop time. This sets a0/(c H).  
*To work out.* Compute expected delivery time on a 1/r^3 network with cut c^2/a0 and size c/H and demand it equals the expansion time.  
*Chosen by hand.* The links' normalisation per shell.  
*Quickest kill.* If delivery time is a squared logarithm, check a solution of order one exists.  
*Earlier attempts.* nothing like it on record

**857. Stepwise settling at the edge of stability** (OPT-064; F, worth 1; EDGE)  
*Premise.* A descent in finite steps sharpens its landscape until curvature times step equals two, then hovers there (edge of stability in learning).  
*Chain.* The calm charge reacts in steps, not smoothly: one per crossing time c/a0 of its own scale. Curvature of W grows with load as 1/(1-x)^2, x the load. Settling drives the load up until curvature times step size reaches two, beyond which it oscillates and sheds. The hovering load is a pure number, and the energy of the hover is uniform: rho_DE.  
*To work out.* Give the reaction step from the charge's inertia, solve curvature times step = 2 for x, and evaluate W there.  
*Chosen by hand.* The step size, and why settling sharpens and does not flatten.  
*Quickest kill.* A continuous field equation has no finite step; the effect vanishes.  
*Earlier attempts.* nothing like it on record

**858. Move only what pays: partial transport** (OPT-065; F, worth 1; SAME)  
*Premise.* When moving mass costs more than leaving it, the best plan moves a definite part and leaves a sharp free boundary (Caffarelli and McCann).  
*Chain.* Moving a unit costs push energy; the gain is binding. One uniform multiplier lambda separates moved from unmoved charge. That multiplier is an energy per charge, equal in all of space: rho_DE c^2. The free boundary lies where the push lets go. Lambda is fixed by total charge, so it cannot be shifted by an added constant.  
*To work out.* Solve partial transport for a point mass in uniform charge with the capped flux; relate lambda to the pull at the free boundary in units a0.  
*Chosen by hand.* The mean charge density, which must drop out.  
*Quickest kill.* Lambda depends on charge density today, so it would fall with expansion.  
*Earlier attempts.* nothing like it on record

**859. Letting go without noise: the free end** (OPT-071; F, worth 1; MATCH)  
*Premise.* When the end of a path may slide along a surface, its momentum stands square to the surface; this is smooth pasting for a history without chance.  
*Chain.* (joins OPT-026 with GLOBAL-029) OPT-026 needed a noise strength; transversality gives smooth fit with none. GLOBAL-029 was left with the mean charge density; the value of holding, taken per unit charge, removes it. Value and slope at the let-go surface give two equations for let-go load and rho_DE over a0^2/G. A vacuum constant changes the expansion momentum and so is felt.  
*To work out.* Write value per charge for calm charge thinning at 3H, impose value and slope at the surface, solve for load and energy ratio.  
*Chosen by hand.* Nothing; the let-go load is a check.  
*Quickest kill.* If value per charge is linear in charge, slope repeats value and one unknown stays free.  
*Earlier attempts.* nothing like it on record

**860. Steady history with three locked pushes** (OPT-072; F, worth 1; BEST)  
*Premise.* Long optimal histories linger at a steady state, and three equal pushes locked to three axes let that state be isotropic and still loaded.  
*Chain.* (joins OPT-025 with COSMO-024) OPT-025 failed if symmetry removes the mean push. A triad keeps it. The turnpike condition replaces COSMO-024's unexplained rest at its stability edge: the load must make the running cost stationary under the steady-state constraint. A constant in the running cost moves the steady state.  
*To work out.* Write the reduced action for scale factor and common triad load with W, find its stationary steady state, and check its linear stability.  
*Chosen by hand.* The turning term that locks the triad.  
*Quickest kill.* Stretching thins the push as an inverse square; without a turning term no loaded steady state exists.  
*Earlier attempts.* nothing like it on record

**861. A capped cycle that holds itself upside down** (OPT-075; F, worth 1; EDGE)  
*Premise.* A capped, delayed feedback shakes without end, and fast shaking can hold a field at the top of its potential.  
*Chain.* (joins OPT-055 with COSMO-040) COSMO-040's shaking dies out; OPT-055's cycle feeds itself and has size and rate fixed by cap a0 and delay. It props up the hilltop, whose height is rho_DE. Upside-down stability needs shaking energy above a fixed multiple of the height. The cycle at its natural size meets this with equality. Height is measured from the bottom, so no constant is free.  
*To work out.* Compute the limit cycle's mean kinetic energy with delay c/a0 and average it over the hill to get the greatest height it can hold.  
*Chosen by hand.* The delay c/a0 and equality at the margin.  
*Quickest kill.* A delayed loop draws energy from somewhere; if that source thins, the hill falls.  
*Earlier attempts.* nothing like it on record

**862. One price of charge from galaxy to horizon** (OPT-076; F, worth 1; BALANCE)  
*Premise.* The multiplier of partial transport is the global price of charge in Klein's law, and the vanishing clock rate at the horizon forces it to zero.  
*Chain.* (joins OPT-065 with GLOBAL-059) OPT-065's multiplier hung on the mean charge density. Klein's law sets it to zero, so density drops out. Costs of rest, push and clock rate cancel at the free boundary. That fixes the pull where charge is left behind, a share of a0, against the clock rate made by rho_DE. The clock rate sees every constant.  
*To work out.* Solve partial transport with zero global price for form B around a point mass in the static patch, and find the boundary pull.  
*Chosen by hand.* Balance across the whole patch.  
*Quickest kill.* The rest cost m c^2 dwarfs the push cost, so zero price may leave no charge anywhere.  
*Earlier attempts.* nothing like it on record

**863. When to stop renting and buy** (OPT-077; F; BALANCE)  
*Premise.* Whoever rents without knowing how long the need lasts loses least by buying when the rent paid equals the price (ski-rental rule).  
*Chain.* Staying ready to push costs rent, the rest energy of a cell of space; letting go costs one price, the stored push. Cells that quit early lose their push, cells that wait too long pay more, and expansion copies the cheaper kind faster. Rent over one doubling time equals the price. Rent per volume is rho_DE c^2 in every new cell.  
*To work out.* Find the best threshold for loads that end at random while cells multiply at 3 H_L; read rent over a0^2/G.  
*Chosen by hand.* law by which loads end  
*Quickest kill.* If expansion copies all cells alike there is no choice between rules.  
*Judge's note.* law of random ends; rent per time against energy per volume  
*Earlier attempts.* nothing like it on record

**864. Stock that must be set before demand** (OPT-078; F; BEST)  
*Premise.* Who must stock up before demand is known does best when the chance of running out equals holding cost over the loss per missed sale.  
*Chain.* The stock is flux capacity a0/(4 pi G), kept ready in each cell of space. Holding cost is rest energy rho_DE c^2, loss is push that cannot be carried. Cells that run out break and rebuild wider, idle channels fade, so capacity drifts to the balance. New space is made with its stock, so nothing thins.  
*To work out.* For loads left by random calm charge with energy W, find the capacity at which holding cost equals mean loss.  
*Chosen by hand.* spread of loads  
*Quickest kill.* The spread depends on how lumpy matter is, which changes with time.  
*Judge's note.* spread of loads  
*Earlier attempts.* nothing like it on record

**865. Riding the switching surface** (OPT-080; F, worth 1; BALANCE)  
*Premise.* A pusher of limited strength that always pushes toward a surface holds it exactly while its limit beats the largest disturbance (sliding control).  
*Chain.* The surface is rest at a fixed distance, the pusher is flux with cap a0/(4 pi G), the disturbance the vacuum's tide on charge held there, which light crossing limits to the patch. Mean push equals the tide, and the rapid switching stores a steady energy in every new volume alike. That energy is rho_DE c^2, which makes the tide. The loop closes at one ratio.  
*To work out.* Average a two-valued flux that switches with light-crossing delay; insert its stored energy as the source of the tide.  
*Chosen by hand.* patch whose crossing sets the delay  
*Quickest kill.* Holding charge close to the horizon takes a push without limit.  
*Judge's note.* delay and patch size  
*Earlier attempts.* nothing like it on record

**866. Memory filled to its limit** (OPT-082; F; EDGE)  
*Premise.* A net that stores patterns in its links recalls them only below a sharp share of patterns per unit; beyond it recall fails at once (Hopfield).  
*Chain.* Units are cells of space, links their mutual push, patterns the past fluxes left in them as space grew. New patterns are written until recall fails, failure erases, and the net stays at the limit. Its energy per unit is then a pure number of link strength a0^2/G per volume, equal in every new cell: rho_DE c^2.  
*To work out.* Take the net's known energy per unit at the storage limit and redo it with W as one unit's field energy.  
*Chosen by hand.* that links reach many cells at equal strength  
*Quickest kill.* Links under Gauss's law fall with distance; then no sharp limit exists.  
*Judge's note.* links of equal strength over long reach  
*Earlier attempts.* nothing like it on record

**867. What learning from losses leads to** (OPT-084; F; BEST)  
*Premise.* Two players who lean toward moves that did well end at the value of their game without knowing its rules (no-regret learning, von Neumann).  
*Chain.* One player is flux capped at a0/(4 pi G), the other is space, free to stretch at up to light-limited rate. The stake is energy per volume. Slow relaxation of both is the learning. At the end neither gains by a change, and the stake left is one number per volume, the same everywhere: rho_DE c^2 in units a0^2/G.  
*To work out.* Write the stake as W minus the work of stretching and compute its saddle value.  
*Chosen by hand.* stake for stretching  
*Quickest kill.* A constant added to the whole stake shifts the value equally.  
*Judge's note.* the stake for stretching  
*Earlier attempts.* nothing like it on record

**868. Leave when it pays no more than average** (OPT-085; F, worth 1; BEST)  
*Premise.* A forager does best to leave a patch when its yield has fallen to the average of the whole journey, travel included (Charnov).  
*Chain.* A flux line gains push energy in a loaded region with falling return, and pays rho_DE c^2 per volume for the empty stretch to the next one, however long space has grown. Lines that stay too long or leave early hold more energy and relax. So the let-go pull equals the whole-space average, equal for all galaxies.  
*To work out.* Use energy per radius of a settled halo from W; solve the tangent rule for the let-go load.  
*Chosen by hand.* cross-section of a line  
*Quickest kill.* It ties the let-go load to rho_DE; a0 follows only if that load is taken as given.  
*Judge's note.* let-go load taken as given; cross-section of a line  
*Earlier attempts.* nothing like it on record

**869. A mean no single outlier can spoil** (OPT-086; F; BEST)  
*Premise.* The push's dual energy E - ln(1 + E) is exactly the loss called Fair in robust statistics, built so that a few wild readings cannot spoil a mean.  
*Chain.* Let calm charge answer the mean of many pulls, some of them huge. A capped answer is the safe one, and its turning point a0 follows the width of ordinary readings. Bits that follow single outliers break, so the turning point is selected. In empty space that width comes from the vacuum's strain, whose rest energy is rho_DE c^2.  
*To work out.* Find the turning point with least worst-case error over all outlier laws (Huber), in units of the width.  
*Chosen by hand.* what the ordinary readings in empty space are  
*Quickest kill.* At w = -1 there is no classical strain noise; then there is no width.  
*Judge's note.* width of the readings in empty space  
*Earlier attempts.* nothing like it on record
