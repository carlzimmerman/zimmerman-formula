# 10. Geometry, analysis, topology

Rows 480 to 527 of the 1,000 ([all titles](../KAPPA_1000.md), [what came of it](../README.md), [notation](../BRIEF_FOR_WRITERS.md)). These are ideas, not results; none derives kappa.

**480. The patch is rigid only up to one radius** (GEOM-001; F, worth 1; BOUND)  
*Premise.* Brendle and Marques proved that a cap of the round sphere cannot hide extra curvature as long as cos(r/L) is at least 2/sqrt(n+3), while the full hemisphere can (Min-Oo's conjecture fails).  
*Chain.* 1. Inside that radius vacuum energy fixes geometry completely; outside, energy can be shifted unseen. 2. The pull needed to stay at the border radius is c^2 tan(r/L)/L. 3. Declare it a0: the strongest pull that rigid vacuum backs.  
*Number.* kappa = `cH(1/sqrt(2))` = 2.05  
*Chosen by hand.* naming the border pull a0; the bound 2/sqrt(n+3) may not be optimal  
*Quickest kill.* Later work widened the rigid caps, so the border is not the true one.  
*Judge's note.* the bound is known not to be sharp, so the border radius is not settled  
*Earlier attempts.* nothing like it on record

**481. Largest body that hides no trapped surface** (GEOM-003; F, worth 1; BOUND)  
*Premise.* Schoen and Yau proved that where matter density stays above a floor, no region can be wider than a fixed length without containing a trapped surface.  
*Chain.* 1. The vacuum is the floor density everywhere, so its whole value counts, constants included. 2. The largest untrapped tube radius is of order sqrt(3/(2 Lambda)) pi. 3. Calm charge must stay untrapped, so its field length c^2/a0 cannot exceed this. 4. The push lowers the floor by its own energy, which closes the equation.  
*To work out.* Sharp tube radius for initial data with vacuum plus push energy W, then the largest c^2/a0.  
*Chosen by hand.* saturation of the bound  
*Quickest kill.* De Sitter space in flat slicing has trapped regions outside the horizon already; recheck the hypothesis.  
*Judge's note.* bound met by choice  
*Earlier attempts.* near K500

**482. Push as the field that stops a soap bubble** (GEOM-004; F, worth 1; BOUND)  
*Premise.* Gromov's mu-bubbles are surfaces whose mean curvature equals a chosen function h, and positive curvature limits the width of the band over which h can run between its extremes.  
*Chain.* 1. Identify h with the pull over c^2, held by calm shells. 2. R is 2 Lambda from the vacuum. 3. A shell between body and horizon needs h finite. 4. The Riccati solution then ties the largest slope of h to Lambda, whatever part of Lambda is a constant.  
*To work out.* Solve the equality case with h obeying the adopted law at large distance; read the limiting pull.  
*Chosen by hand.* factor between h and pull  
*Quickest kill.* Solutions of the Riccati equation are tangents without a preferred value of h.  
*Judge's note.* equality case has no preferred h  
*Earlier attempts.* nothing like it on record

**483. Deep-law energy meets its exponential limit** (GEOM-006; F, worth 2; SYMM)  
*Premise.* In three dimensions the deep law's cubic gradient energy is the borderline n-energy, whose sharp Moser-Trudinger-Onofri inequality limits the log average of exp(u) with constant 3 sqrt(4 pi).  
*Chain.* 1. The clock rate exp(Phi/c^2) enters the vacuum's weight in the action. 2. At exactly critical coupling the total energy is bounded and still scale free. 3. That ties 1/(12 pi G a0) to rho_DE through the volume of the static patch. 4. The functional is unchanged by adding a constant to u.  
*To work out.* Sharp constant on the half three-sphere with Neumann or horizon condition, equated to cubic coefficient over vacuum energy times volume.  
*Chosen by hand.* criticality of the coupling  
*Quickest kill.* The clock couples as 1 + Phi/c^2 with tiny Phi, far from the exponential regime.  
*Judge's note.* critical coupling is assumed  
*Earlier attempts.* near K904

**484. Lower limit for the energy of spread charge** (GEOM-008; F, worth 1; SAME)  
*Premise.* Lieb and Oxford proved that the interaction energy of any number of like charges cannot fall below the mean-field value by more than a universal constant times density^(4/3).  
*Chain.* 1. The push makes calm charges alike in sign. 2. Correlations lower the energy by the greatest allowed amount in a neutral uniform background. 3. That correlation energy, always present, is identified with rho_DE c^2 after sign reversal by gravity. 4. Mean-field parts, where a constant would sit, cancel exactly.  
*To work out.* Uniform-gas constant of the bound, with charge density where the mean pull between neighbours is a0.  
*Chosen by hand.* sign reversal; density at the vacuum state  
*Quickest kill.* Correlation energy goes as density^(4/3) and dilutes as 1/a^4.  
*Judge's note.* sign reversal and grain density by hand  
*Earlier attempts.* near I242

**485. A well that holds exactly no bound state** (GEOM-009; F, worth 1; EDGE)  
*Premise.* The number of bound states of a potential is limited by its volume integral (Cwikel, Lieb, Rozenblum), and the push must make a well too weak to bind even one wave of the calm field.  
*Chain.* 1. A bound wave would grow and wreck the calm. 2. The well's depth is the slope of the push at the let-go point, its width the region with pull under a0. 3. The bound becomes a limit on a0 with expansion providing the wave threshold. 4. The threshold moves with total Lambda.  
*To work out.* Zero-energy bound-state condition for the linearised push round a mass, with mass gap from de Sitter curvature.  
*Chosen by hand.* saturation  
*Quickest kill.* The linearised operator may be positive for every a0, so nothing ever binds.  
*Judge's note.* well depth and width go with the mass  
*Earlier attempts.* nothing like it on record

**486. Only the round sphere carries this static clock** (GEOM-011; F, worth 1; SYMM)  
*Premise.* Obata's theorem: a function with second derivatives -K f g exists only on the round sphere, and the static clock of de Sitter space is such a function.  
*Chain.* 1. The push perturbs the clock; demand that the perturbed clock still has a pure-trace second derivative at first order. 2. The trace-free part of the push stress must then cancel that of the clock. 3. This links slope of the push to curvature Lambda/3. 4. Curvature is total, so constants count.  
*To work out.* Solve the trace-free static equation with push stress P grad W for a uniform test field; read a0.  
*Chosen by hand.* uniform test field at the centre  
*Quickest kill.* The trace-free condition may force zero push, making the link empty.  
*Judge's note.* test field chosen; condition may be empty  
*Earlier attempts.* nothing like it on record

**487. Zero modes sitting where the push changes sign** (GEOM-012; F; TOPO)  
*Premise.* The Callias index counts fermion zero modes trapped where a mass field changes sign, a number that no smooth change can alter.  
*Chain.* 1. The mass field of the calm charge is push minus gravity, zero on the balance surface. 2. Each unit of index binds one state per flux cell. 3. A filled band of these states has an energy per volume tied to pull a0 on the surface. 4. Filled against empty states set the energy zero, not a bare constant.  
*To work out.* Level density on the balance surface of an isolated mass, times energy c^2 per unit reach, and its average over de Sitter space.  
*Chosen by hand.* fermionic charge; averaging over masses  
*Quickest kill.* The energy would depend on how many galaxies exist.  
*Judge's note.* energy depends on the number of galaxies; carrier free  
*Earlier attempts.* near K598

**488. Curved vacuum admits monopoles only above a flux** (GEOM-013; F, worth 1; TOPO)  
*Premise.* On a positively curved four-space the Seiberg-Witten equations have no solutions until the background flux passes a threshold set by scalar curvature (Witten, LeBrun).  
*Chain.* 1. Euclidean de Sitter space has scalar curvature 4 Lambda. 2. The background flux is the push field, of size a0/c^2. 3. The calm state is the monopole solution that appears at the threshold. 4. Scalar curvature sees all of Lambda, so no part can be hidden.  
*To work out.* Threshold self-dual flux for S^2 x S^2 and S^4 with an isolated body removed, in units of 4 Lambda.  
*Chosen by hand.* unit conversion of flux to pull  
*Quickest kill.* The four-sphere has no harmonic self-dual flux, so the threshold may be infinite there.  
*Judge's note.* flux to pull conversion free  
*Earlier attempts.* nothing like it on record

**489. Gravity with the background built in** (GEOM-015; F, worth 1; MATCH)  
*Premise.* In Monge-Ampere gravity, det(1 + second derivatives of Phi) equals density over mean density, so optimal transport replaces Poisson's equation (Brenier).  
*Chain.* 1. A uniform repelling background is part of the equation and cannot be added or removed. 2. Set its rate to the vacuum's 2 rho_DE. 3. Round a point mass the determinant saturates inside a sphere, giving a core with bounded pull. 4. That bounded pull for a charge with its own cell is a0.  
*To work out.* Radial Monge-Ampere solution for a mass in its cell, pull at the cell core, and the critical mass where core and horizon coincide.  
*Chosen by hand.* selection of the mass  
*Quickest kill.* The core pull scales with the cube root of mass, so a0 is not one number.  
*Judge's note.* mass by hand  
*Earlier attempts.* nothing like it on record

**490. A free edge where the pull jumps to zero** (GEOM-016; F, worth 1; EDGE)  
*Premise.* A field that costs energy rho_DE c^2 wherever it is nonzero has a free edge with a definite slope (Alt-Caffarelli, Bernoulli edge), and only that slope is stable.  
*Chain.* 1. Calm charge fills one side, bare vacuum the other. 2. Varying the edge gives E W'(...) minus energy = rho_DE c^2 at the edge. 3. The adopted energy evaluated at the let-go slope gives rho_DE over a0^2/G. 4. The jump across the edge is physical, so no common constant enters.  
*To work out.* Legendre combination of the adopted static energy at the edge slope, with that slope from smoothness of a second free edge.  
*Chosen by hand.* the slope at the edge  
*Quickest kill.* Uses the let-go slope 0.074 a0, itself fitted from galaxies.  
*Judge's note.* edge slope is the fitted let-go pull  
*Earlier attempts.* near K900

**491. Reach of a curved space with a bounded push** (GEOM-017; F, worth 1; BOUND)  
*Premise.* If curvature plus the bending of a potential with slope at most k is at least Lambda, space has diameter at most about pi/sqrt(Lambda) + 2k/Lambda (Wei-Wylie).  
*Chain.* 1. The potential is the push's, its slope capped at a0/c^2. 2. The two terms are the reach without and with the push. 3. The push can hold a body against the vacuum only while its term does not exceed the curvature term. 4. Lambda enters twice and in full.  
*To work out.* Sharp version of the diameter bound with capped slope in the static patch, and the slope where the extremal space changes type.  
*Chosen by hand.* equality of the two terms  
*Quickest kill.* The sharp extremal may change smoothly with no special slope.  
*Judge's note.* no reason for the two terms to be equal  
*Earlier attempts.* nothing like it on record

**492. Collapse needs contraction faster than the vacuum's** (GEOM-018; F, worth 1; EDGE)  
*Premise.* With positive Lambda, Hawking's singularity theorem works only if space contracts everywhere faster than three over the horizon length (Andersson-Galloway).  
*Chain.* 1. A calm region slows its own contraction by the push. 2. A region is safe if the push turns contraction back below the threshold before a crossing. 3. The slowest safe push is a0. 4. The threshold is the full vacuum rate, so constants are included.  
*To work out.* Raychaudhuri equation with push divergence for a ball falling from rest at infinity; least a0 that keeps it below the threshold.  
*Chosen by hand.* initial state  
*Quickest kill.* Ordinary halos also avoid collapse by orbits, and the least a0 depends on mass.  
*Judge's note.* starting state and mass open  
*Earlier attempts.* nothing like it on record

**493. Least complexity of a shrinking surface** (GEOM-019; F; RATE)  
*Premise.* Colding and Minicozzi's entropy ranks shapes that shrink without changing form; the round sphere has the least nontrivial value, 4/e, the cylinder the next.  
*Chain.* 1. Calm sheets move by mean curvature against expansion, the same equation with a Gaussian weight. 2. Sheets below the cylinder's entropy close off as spheres. 3. Sphere radius sqrt(4 t) with t from H_L gives pull at its surface, a0. 4. Entropy is a ratio normalised to a plane, blind to constants.  
*To work out.* Sheet tension from the cap a0/(4 pi G), static radius under expansion, and energy per volume at entropy 4/e per cell.  
*Chosen by hand.* one closed sheet per cell  
*Quickest kill.* Static spheres in expansion are unstable, so they do not persist.  
*Judge's note.* sheet mobility hidden; static spheres unstable  
*Earlier attempts.* nothing like it on record

**494. Mountain pass between calm and loose** (GEOM-022; F, worth 1; SAME)  
*Premise.* Two resting states are always joined through a saddle (Ambrosetti-Rabinowitz), and in a horizon-sized region the pass energy has one definite value.  
*Chain.* 1. The calm state and empty space are the two valleys of the static energy. 2. The pass is a finite calm ball at unstable balance. 3. Its energy spread over the static patch is taken as rho_DE c^2, so vacuum is held at the pass height. 4. Valley differences leave out constants.  
*To work out.* Radial saddle solution of the adopted energy with capped push on the half three-sphere and its action per volume.  
*Chosen by hand.* why the vacuum sits on the pass  
*Quickest kill.* A state at a saddle is unstable and rolls away within a Hubble time.  
*Judge's note.* no reason to stay on the pass; one ball per patch  
*Earlier attempts.* nothing like it on record

**495. Skyrme lump that melts over a small sphere** (GEOM-028; F, worth 1; EDGE)  
*Premise.* A Skyrme lump on a three-sphere stays local when the sphere is large, but spreads evenly once its radius falls below sqrt(2) Skyrme lengths (Manton).  
*Chain.* 1. Calm charge is a map from space to an internal three-sphere. 2. The evenly spread state is the vacuum, the lump is cold dark energy. 3. Both exist side by side only at the switch. 4. The Skyrme length is the reach of the push, c^2/a0, tying it to L.  
*To work out.* Derive the Skyrme length and lump energy from an action whose static limit is the adopted law; then use the switch condition.  
*Chosen by hand.* identifying the length with c^2/a0; staying at the switch  
*Quickest kill.* The universe is far flatter than a sphere of radius L.  
*Judge's note.* length set to c^2/a0 by hand  
*Earlier attempts.* nothing like it on record

**496. Flux that curvature brings along by itself** (GEOM-036; F, worth 1; SYMM)  
*Premise.* LeBrun showed that every Kahler metric of constant scalar curvature solves the Einstein-Maxwell equations, with flux made of the Kahler form plus the trace-free curvature.  
*Chain.* 1. Euclidean empty space with a body is such a space, S^2 x S^2. 2. Flux is not added by hand but comes with curvature Lambda. 3. The flux part from the Kahler form has a definite size, read as the push field a0. 4. Scalar curvature 4 Lambda is total.  
*To work out.* Flux size for S^2 x S^2 with unequal radii, the scale set by the least-action radii, converted to a pull with G.  
*Chosen by hand.* why this flux is the push; free scale of the Kahler form  
*Quickest kill.* The Kahler form can be rescaled freely against the curvature part.  
*Judge's note.* scale of the Kahler form is free  
*Earlier attempts.* nothing like it on record

**497. Stable walls of constant bending in curved space** (GEOM-038; F, worth 1; BOUND)  
*Premise.* A closed surface of constant mean curvature that is stable obeys the Christodoulou-Yau bound: its bending energy plus ambient curvature stays below 16 pi.  
*Chain.* 1. The edge of a calm region is such a surface, its bending set by push over tension. 2. Ambient curvature is 2 Lambda plus push energy. 3. The largest stable edge saturates the bound. 4. A constant in the vacuum energy enters ambient curvature and moves the edge.  
*To work out.* Pull on a sphere saturating the bound in Schwarzschild-de Sitter slices with the adopted push energy, extremised over mass.  
*Chosen by hand.* saturation  
*Quickest kill.* In round space the bound is met identically by all spheres, giving no choice.  
*Judge's note.* identity in round space; only the mass case could choose  
*Earlier attempts.* nothing like it on record

**498. Two sides of an edge share one budget** (GEOM-039; F, worth 1; MATCH)  
*Premise.* At a point where two regions meet, the growth rates of the fields on both sides add to at least two (Friedland-Hayman), which makes the product of their squared slopes monotone (Alt-Caffarelli-Friedman).  
*Chain.* 1. The two fields are push in calm charge and pull in loose vacuum. 2. A flat edge is the equality case. 3. The product of slopes at the edge equals its large-scale value on the horizon. 4. This links let-go pull times a0 to Lambda.  
*To work out.* Monotone product with cubic instead of quadratic energy, between edge and horizon.  
*Chosen by hand.* equality case; extension to cubic energy  
*Quickest kill.* The formula holds for linear equations, and no cubic version is known.  
*Judge's note.* cubic version not known  
*Earlier attempts.* nothing like it on record

**499. Slope never exceeds what the potential pays** (GEOM-040; F, worth 1; BOUND)  
*Premise.* Modica's inequality: for a bounded field filling all space the gradient energy nowhere exceeds the potential energy, with equality only for flat layers.  
*Chain.* 1. The calm potential is bounded because the clock cannot stop. 2. The vacuum energy is the potential term, normalised to zero at its lowest state as the theorem demands. 3. The greatest pull of the calm field in empty space is a0. 4. Flat layers are the only states where the bound is met.  
*To work out.* Modica bound for the adopted energy: E W'(E) - W(E) at the greatest slope against the potential, giving rho_DE c^2 over a0^2/G.  
*Chosen by hand.* saturation; which slope counts as greatest  
*Quickest kill.* Radial fields round galaxies never saturate the bound.  
*Judge's note.* which slope is greatest is chosen  
*Earlier attempts.* near K738

**500. Time slices that stop being unique** (GEOM-041; F, worth 1; EDGE)  
*Premise.* In de Sitter space complete slices of constant expansion are perfectly round while H^2 L^2 stays below 4(n-1)/n^2 (Akutagawa), 8/9 for three dimensions; above it other slices exist.  
*Chain.* 1. The preferred clock wants uniform expansion slices. 2. Beyond the limit it can slip to another slice at no cost. 3. The push holds the clock in place, so its size matches the leftover between limit and flat slicing. 4. The slice expansion counts total Lambda.  
*To work out.* Family of non-round slices at the flat-slicing expansion and the largest pull felt by observers normal to them.  
*Chosen by hand.* matching of push to that pull  
*Quickest kill.* Non-round slices may have unbounded pull along them.  
*Judge's note.* match of push to pull by hand  
*Earlier attempts.* nothing like it on record

**501. Bending is either zero or at least so much** (GEOM-042; F; BOUND)  
*Premise.* Simons found a gap: a closed minimal surface in a round three-sphere has squared bending zero, or not everywhere below 2/L^2.  
*Chain.* 1. Calm sheets are minimal surfaces of the closed static space. 2. A sheet that is disturbed by matter must jump to the gap value. 3. The jump costs a pull along the sheet, a0, at bending sqrt(2)/L. 4. The gap is set by full curvature Lambda/3, with constants included.  
*To work out.* Pull on a test body carried by the Clifford torus sheet with tension fixed by the vacuum energy per cell.  
*Chosen by hand.* tension; sheets as carriers of the push  
*Quickest kill.* The static space is a half sphere with boundary, where the gap need not hold.  
*Judge's note.* sheet tension free; half sphere has no gap theorem  
*Earlier attempts.* nothing like it on record

**502. Volume that remains after subtracting the edge** (GEOM-043; F, worth 1; BEST)  
*Premise.* The volume of an endless curved space has a finite part that does not depend on how it is cut, the renormalised volume (Graham-Witten; Krasnov-Schlenker).  
*Chain.* 1. Late-time de Sitter space with a calm region has vacuum action rho_DE c^2 times this finite volume. 2. Stationary finite action under shape changes requires boundary bending constant. 3. The push on the calm boundary supplies that bending. 4. A constant changes volume weight and edge terms together.  
*To work out.* First variation of finite volume with a boundary of a calm ball and edge force from the cap, solved for a0^2 against Lambda.  
*Chosen by hand.* finite counterterms  
*Quickest kill.* In four bulk dimensions with even boundary the finite part may be topological.  
*Judge's note.* counterterms; topological up to the Weyl part  
*Earlier attempts.* near K073

**503. Critical growth helped by just enough linear term** (GEOM-046; F, worth 1; EDGE)  
*Premise.* Brezis and Nirenberg: in a three-dimensional ball the critical equation has a solution only if the linear term exceeds one quarter of the lowest level.  
*Chain.* 1. The conformal factor of space obeys such a critical equation. 2. The vacuum provides the linear term through curvature, matter's push the critical one. 3. At the threshold a calm lump can first exist. 4. The threshold compares curvature Lambda with ball radius c^2/a0.  
*To work out.* Threshold on a geodesic ball in the three-sphere (Bandle-Benguria) with radius equal to the reach c^2/a0.  
*Chosen by hand.* ball radius; sign of the critical term  
*Quickest kill.* The energy sign in the conformal equation makes the vacuum critical and not linear.  
*Judge's note.* ball radius put equal to c^2/a0  
*Earlier attempts.* nothing like it on record

**504. Steady wind that changes curvature by a sixteenth** (GEOM-047; F; RATE)  
*Premise.* Shortest paths in a steady wind form a Randers geometry, and a wind that uniformly stretches space at rate s lowers flag curvature by exactly s^2/16 (Bao-Robles-Shen).  
*Chain.* 1. Calm charge drifts in the expanding flow, so its paths see such a geometry. 2. Constant flag curvature demands that sectional curvature and stretch be tied. 3. Bending of drifting paths appears as pull a0. 4. The stretch rate holds total vacuum energy.  
*To work out.* Path acceleration in the Randers metric for flat space with stretch H_L in units of c, at the place where wind reaches the calm signal speed.  
*Chosen by hand.* signal speed of the calm charge  
*Quickest kill.* A wind with uniform stretch has a preferred centre, and the bending vanishes there.  
*Judge's note.* signal speed free; bending is H^2 r  
*Earlier attempts.* nothing like it on record

**505. Lengths that drift when carried around** (GEOM-048; F, worth 1; SYMM)  
*Premise.* In an Einstein-Weyl space lengths change when carried along, and on a closed space the drift field is a symmetry with fixed size relation to curvature (Gauduchon, Tod).  
*Chain.* 1. The drift one-form is pull over c^2, held by calm charge. 2. The Einstein-Weyl equation makes curvature plus squared drift constant. 3. Where local curvature vanishes the drift is largest, a0/c^2. 4. The constant is the whole vacuum curvature, with no separate addition.  
*To work out.* Einstein-Weyl structures on squashed three-spheres: largest drift against the curvature constant.  
*Chosen by hand.* which member of the squashed family  
*Quickest kill.* Drifting lengths make atomic clocks depend on history, which is excluded unless only the calm charge feels it.  
*Judge's note.* member of the family free  
*Earlier attempts.* near K664

**506. Border response of a ball without inner push** (GEOM-049; F; MATCH)  
*Premise.* The Steklov problem asks which fields have border slope proportional to border value; for the free-boundary minimal surfaces of a ball the factor is exactly one (Fraser-Schoen).  
*Chain.* 1. The calm sheet meets the horizon at a right angle. 2. Its border response is then the lowest Steklov level. 3. The critical catenoid, solving t tanh t = 1, is the first sheet with a neck. 4. Neck pull is a0, horizon radius gives Lambda.  
*To work out.* Free-boundary neck surface in the static patch metric and pull at the neck of a sheet with tension a0 c^2/(2 pi G).  
*Chosen by hand.* sheet picture; one neck per patch  
*Quickest kill.* Free-boundary catenoids are unstable with index four.  
*Judge's note.* sheet picture and one neck by hand  
*Earlier attempts.* nothing like it on record

**507. Stiffness limits how much the push can shake** (GEOM-052; F, worth 1; BOUND)  
*Premise.* Brascamp and Lieb: for a convex energy, fluctuations of any quantity are at most its slope squared over the energy's stiffness.  
*Chain.* 1. The push energy W has stiffness 4 pi G at zero load, growing with load. 2. Zero-load shaking per cell is the vacuum's energy. 3. The bound is met only by a pure quadratic energy, which the capped W is not. 4. The gap between shaking and bound is a pure number, and normalised weights ignore constants.  
*To work out.* Variance of P under weight exp(-W/w) in three dimensions, relative to 1/(4 pi G), times the stiffness.  
*Chosen by hand.* unit w of the weight  
*Quickest kill.* If w is unrelated to a0^2/(4 pi G), any gap can result.  
*Judge's note.* unit w is free  
*Earlier attempts.* nothing like it on record

**508. Expansion forgets everything unless the push is strong** (GEOM-056; F, worth 1; EDGE)  
*Premise.* Wald's no-hair theorem says vacuum energy smooths every expanding space, provided other matter obeys energy conditions, and anisotropic examples show it fails for strong enough fields.  
*Chain.* 1. The push has tension that can break the condition. 2. Push fields above a limit leave lasting lopsided expansion. 3. Growth of cold structure raises the push to that limit and no farther. 4. Total vacuum energy provides the smoothing.  
*To work out.* Fixed points of a slightly lopsided expansion with uniform P under W(P); the load where the round one loses stability, as a0^2/(G rho_DE).  
*Chosen by hand.* reason to sit at the limit  
*Quickest kill.* A uniform P dilutes with expansion and any hair decays.  
*Judge's note.* no reason to sit at the limit  
*Earlier attempts.* nothing like it on record

**509. Fewer calm patches than waves** (GEOM-058; F; UNIV)  
*Premise.* Pleijel: a wave of high order n cuts a region into fewer than n patches, at most a fixed share set by the smallest patch that can hold one half-wave.  
*Chain.* 1. Calm patches are the nodal pieces of the calm field. 2. The smallest patch has reach c^2/a0 and lowest level below the expansion threshold. 3. Patch number over the wave count of the horizon is the share. 4. Unfilled share is vacuum, tying counts to rho_DE.  
*To work out.* Three-dimensional Pleijel share from Faber-Krahn and Weyl constants, set equal to the vacuum's share of the energy.  
*Chosen by hand.* order n; equality with an energy share  
*Quickest kill.* Wave order is free, and energy shares change with cosmic time.  
*Judge's note.* wave order free; share set equal to energy share by hand  
*Earlier attempts.* nothing like it on record

**510. Cheapest bend of a closed sheet** (GEOM-059; F; BEST)  
*Premise.* Bending energy of a closed sheet does not depend on its size and is least, 8 pi in one convention, for a sphere; a sheet crossing itself costs at least twice that (Li-Yau).  
*Chain.* 1. Calm sheets with bending stiffness from c^4/G need no size to carry energy. 2. Bodies in a sheet add bending; at twice the round value the sheet can pinch off. 3. Pinching frees calm charge at pull a0. 4. Lost and kept energies differ by the exact factor, ignoring constants.  
*To work out.* Sheet tension from the cap plus bending stiffness: pinch radius, pull there and energy per swept volume.  
*Chosen by hand.* bending stiffness; swept volume  
*Quickest kill.* Einstein's theory gives thin sheets no bending energy at lowest order.  
*Judge's note.* bending stiffness free; c^4/G is a force, not a stiffness  
*Earlier attempts.* nothing like it on record

**511. Outward flow of surfaces whose mass never falls** (GEOM-061; F, worth 1; SYMM)  
*Premise.* Under inverse-mean-curvature flow the Hawking mass grows steadily when energy is positive (Geroch, Huisken-Ilmanen), provided Lambda is subtracted with exactly its own coefficient.  
*Chain.* 1. The push adds a flux term to the mass, as charge does. 2. Growth survives for only one coefficient of the flux term. 3. That coefficient compares a0^2/G with Lambda once the push is capped. 4. Lambda left out or altered by a constant breaks steady growth.  
*To work out.* Derivative of a generalised Hawking mass with push energy W along the flow, demanding a sum of squares.  
*Chosen by hand.* form of the flux term  
*Quickest kill.* Steady growth may allow any a0, as it does for any electric charge.  
*Judge's note.* form of flux term  
*Earlier attempts.* near K500

**512. Capped flux and clamped growth meet at one radius** (GEOM-066; F, worth 1; MATCH)  
*Premise.* The capped push must carry the vacuum's weight outwards, and growth by contact must match loss on the local clock; both hold together at only one place.  
*Chain.* 1. (Joins GEOM-002 with NONEQ-046.) With the clock weight N = cos(q) the needed cap at angle q is c H_L tan(q). 2. Growth against loss on the local clock gives c H_L cos(q)/2. 3. Equality: sin(q)^2 + 2 sin(q) = 1, sin(q) = sqrt(2) - 1. 4. Both sides use all of rho_DE.  
*Number.* kappa = `cH(sqrt((sqrt(2)-1)/2))` = 1.32  
*Chosen by hand.* no free quantity; readings: loss 3 H_L/N for a body at rest, contact at speed c  
*Quickest kill.* Outside that angle the cap fails to carry the weight, so explain the outer region.  
*Judge's note.* no reason for both rules to hold at one place; cap fails outside it  
*Earlier attempts.* near K874

**513. Flat edge with a doubled field pays the vacuum** (GEOM-068; F, worth 1; BOUND)  
*Premise.* Modica's bound is exact only for flat layers, and a thin flat edge doubles the field by its image, so the greatest slope is no longer a choice.  
*Chain.* 1. (Joins GEOM-040 with FLUID-001.) The bound for the adopted energy reads ln(1+E) - E/(1+E) in units a0^2/(4 pi G). 2. The field before the edge is a0, doubled at it: E = 2. 3. Equality gives rho_DE c^2, a potential and not a pressure, so its sign is no obstacle. 4. The potential's lowest state is zero.  
*Number.* kappa = `En((log(3)-2/3)/(4*pi))` = 5.39  
*Chosen by hand.* no free quantity; readings: field a0 before the edge, simple doubling  
*Quickest kill.* Images add only in linear laws; redo the doubling with the adopted law.  
*Judge's note.* field before the edge and linear doubling chosen  
*Earlier attempts.* near K738

**514. Hopf flux at the edge of its own stiffness** (GEOM-072; F, worth 1; EDGE)  
*Premise.* The Hopf field cannot unwind and has even strength everywhere; its strength is set where its lines lose their stiffness, not at the cap where energy diverges.  
*Chain.* 1. (Joins GEOM-027 with FLUID-028.) Lowest curl field on a three-sphere has curl 2/L. 2. Expansion makes its stress lopsided up to the firehose limit. 3. The limit gives load x from the adopted energy, below the cap. 4. Helicity holds the energy up, and only a stress difference enters.  
*To work out.* Firehose condition for the adopted stress on the Hopf field with curvature 1/L; solve with Einstein's equation for x and a0 L/c^2.  
*Chosen by hand.* closed space of radius L  
*Quickest kill.* The averaged stress must give w = -1, which a stretched field does not.  
*Judge's note.* stress is not that of dark energy  
*Earlier attempts.* nothing like it on record

**515. Breaking and healing meet at the pass** (GEOM-074; F, worth 1; BALANCE)  
*Premise.* The vacuum stays at the pass between calm and loose because breaking and healing balls cross there equally often, so the pass needs no other holder.  
*Chain.* 1. (Joins GEOM-022 with NONEQ-002.) Forward and backward work distributions cross exactly at the free energy difference. 2. The critical ball is that crossing for the adopted energy. 3. Steady numbers under expansion require equal traffic. 4. The energy per volume at crossing is rho_DE c^2, a difference between two states.  
*To work out.* Radial critical ball of the adopted energy in the static patch and its energy over patch volume, set equal to rho_DE c^2.  
*Chosen by hand.* one critical ball per patch  
*Quickest kill.* Healing of broken charge must occur as often as breaking.  
*Judge's note.* one ball per patch  
*Earlier attempts.* nothing like it on record

**516. Unstable rim mixed at the fastest-loss speed** (GEOM-075; F, worth 1; RATE)  
*Premise.* Calm charge resting on light vacuum overturns at the rim, which supplies the unstable layer that the fastest-loss rule needs; expansion stops the mixing.  
*Chain.* 1. (Joins GEOM-050 with FLUID-009.) The rim has a density step, charge minus vacuum. 2. The convex hull of the capped relation gives one mixing speed. 3. The bending stiffness of push lines sets the shortest unstable wave. 4. Mixing width grows no more when its speed equals H_L times width. Steps ignore a common constant.  
*To work out.* Hull and fastest-loss speed for the capped law with a density step, then the steady width and pull at the rim.  
*Chosen by hand.* fastest loss as selection  
*Quickest kill.* Rims turn over within a dynamical time and would look mixed today.  
*Judge's note.* selection rule by hand  
*Earlier attempts.* nothing like it on record

**517. Stopping bubble at the surface that light cannot leave** (GEOM-076; F, worth 1; MATCH)  
*Premise.* The push field that stops a bubble follows a tangent law with no preferred value, until the bubble meets the surface where expansion just sweeps everything out.  
*Chain.* 1. (Joins GEOM-004 with FLUID-061.) The equality case is h = 2 (H_L/c) tan(3 H_L r/(2c)), rising from zero at the body. 2. Disturbances change from staying to being swept away where h = 2 H_L/c. 3. That fixes r = pi c/(6 H_L). 4. The equation holds all of Lambda.  
*To work out.* Clock function belonging to this h, then the pull c^2 N'/N at r = pi c/(6 H_L), called a0.  
*Chosen by hand.* calling the pull at that surface a0  
*Quickest kill.* The bubble equation uses a flat band, so redo it for round shells.  
*Judge's note.* naming the pull there a0; flat band  
*Earlier attempts.* nothing like it on record

**518. Push energy as a distance inside a ball** (GEOM-077; F, worth 2; SYMM)  
*Premise.* In Funk's geometry on a ball (1929) the distance from centre to a point at x is exactly -ln(1 - x), and its curvature is everywhere -1/4.  
*Chain.* 1. The push energy is this distance less the straight one, the load being the point. So flux space is a curved space with a horizon at the cap. 2. A load D counts as a length through c^2/a0. 3. Empty space has curvature +(H_L/c)^2. Signals in place and load together stay sharp only if the two curvatures cancel, as for a product of a sphere and its mirror space. 4. Then (a0/c^2)^2/4 = (H_L/c)^2; every constant is inside H_L.  
*Number.* kappa = `cH(2)` = 5.79  
*Chosen by hand.* that the cancelling applies to a one-way distance; length unit c^2/a0  
*Quickest kill.* Work out the wave equation on the product: one-way distances may spoil the cancelling  
*Judge's note.* one-way distance (the two-way one has another curvature); length unit c^2/a0  
*Earlier attempts.* near K092

**519. Hamilton's constant joins slope and curvature** (GEOM-078; F; SYMM)  
*Premise.* For a space that keeps its shape under curvature flow, curvature plus squared slope of its potential less twice the vacuum term times the potential is one constant everywhere (Hamilton's identity).  
*Chain.* 1. Take the push potential over c^2 as that potential. 2. Space with calm charge then solves one equation with Lambda in it: curvature plus second slopes equals Lambda. 3. The constant is not free; at the centre the slope vanishes and at the horizon it is largest. 4. So the largest slope, a0/c^2, and Lambda are bound by one identity.  
*To work out.* Static shape-keeping solution with regular centre and horizon and slope capped as in W; evaluate the constant at both ends.  
*Chosen by hand.* that calm charge obeys the shape-keeping equation  
*Quickest kill.* Check whether form B's stress has the form of second slopes of its potential  
*Judge's note.* that calm charge obeys the shape-keeping equation; the constant shifts with the zero of the potential  
*Earlier attempts.* near I031

**520. Largest bubble a fixed rim can hold** (GEOM-079; F, worth 1; EDGE)  
*Premise.* A soap film of constant bending with a given rim exists only up to bending one over the rim's radius, where small and large bubble merge (Heinz, Rellich).  
*Chain.* 1. A calm sheet repels with the same pull at every distance, 2 pi G times its mass per area; call this a0. 2. Vacuum on one side bends it with pressure rho_DE c^2, against sheet tension equal to its mass per area times c^2. 3. Its rim is the cosmic horizon, radius c/H_L. 4. Bending grows as calm spreads until the last bubble, the half sphere; past it no resting sheet exists. That border gives a0.  
*Number.* kappa = `cH(3/8)` = 1.09  
*Chosen by hand.* flat-space bubble formula up to the horizon; that calm grows to the border  
*Quickest kill.* Redo the merging with the sheet's own gravity and curved space: the border shifts  
*Judge's note.* flat formula; sheet gravity and curved space are of the same order  
*Earlier attempts.* near I117

**521. Volume that no free motion can change** (GEOM-081; F; BALANCE)  
*Premise.* A closed flexible frame keeps its volume exactly in every free motion (bellows theorem, Sabitov), so pressure can do no work on it.  
*Chain.* 1. Calm space is a frame whose joints move freely at zero load. 2. Free motions keep volume; so the vacuum, whose energy is pressure times volume, never drives them. 3. Volume can change only by loading members. Expansion must therefore load the frame, up to where member load, scale a0^2/G, carries the tension rho_DE c^2. 4. That balance gives the ratio.  
*To work out.* Virial sum over members for a frame that carries even tension rho_DE c^2 with member energy W; mean load and ratio, for directions evenly spread.  
*Chosen by hand.* members alike and evenly directed  
*Quickest kill.* The member sum may allow any load, if member count per volume is free  
*Judge's note.* members per volume and their directions  
*Earlier attempts.* nothing like it on record

**522. Side pull that can and cannot close a path** (GEOM-084; F; EDGE)  
*Premise.* In a space of constant negative curvature a steady side push bends paths into closed rings only above one strength; below it they run off to the edge.  
*Chain.* 1. Light-travel space of the vacuum has just this curvature. 2. A flux thread led by a steady side push closes in a ring above the border strength and reaches the horizon below it. 3. Rings hold their flux for good, open threads drain; so after long times only threads at or above the border remain. 4. The weakest lasting push is the threshold D0 a0, with flux energy W left in rings as rho_DE.  
*To work out.* Path equation for a thread of energy W in the light-travel space of a still patch: border strength and energy per volume of rings just above it.  
*Chosen by hand.* how many rings per volume  
*Quickest kill.* Ring density thins with expansion unless new rings form  
*Judge's note.* rings per volume; rings thin out  
*Earlier attempts.* near I065

**523. Faint lumps vanish altogether** (GEOM-085; F, worth 1; RATE)  
*Premise.* When a picture is smoothed at a price per total slope, details below a sharp strength are wiped out completely (Rudin, Osher, Fatemi; Meyer's norm).  
*Chain.* 1. Form B's silent stretch below D0 is exactly such a price: a term D0 a0 |grad y|/(4 pi G) in the energy. 2. So push potential is level except round lumps stronger than the threshold. 3. The price is border area times step in potential, and the largest step is c^2. 4. In growing space a patch pays its border at the rate it grows; that upkeep per volume is rho_DE, with H_L in it.  
*To work out.* Meyer norm of the leftover charge spread round a galaxy, step at the border of level patches, upkeep per volume; close with H_L.  
*Chosen by hand.* that upkeep is stored as vacuum energy  
*Quickest kill.* Borders thin as space grows; only their upkeep stays constant  
*Judge's note.* let-go load fitted; that upkeep is stored  
*Earlier attempts.* nothing like it on record

**524. Region over which every wave averages to nothing** (GEOM-087; F; MATCH)  
*Premise.* For a ball there are radii at which every wave of one length averages to zero over it, wherever it is placed (Pompeiu's problem).  
*Chain.* 1. Calm charge feels the push averaged over the ball that light reaches in one swing. 2. Vacuum waves of one length cannot disturb a ball of the right radius. 3. Balls of other radii are shaken and shed or gain charge until they are deaf. 4. The radius is c^2/a0 for a bit held by the push a0, and the wave length is c/H_L times a number.  
*To work out.* Curved-space average of the patch's lowest wave over a ball; first zero; then the push that belongs to that radius from W with potential c^2.  
*Chosen by hand.* that the ball radius is c^2/a0  
*Quickest kill.* Waves of many lengths are present, so no ball is deaf to all  
*Judge's note.* ball radius c^2/a0; waves of many lengths  
*Earlier attempts.* nothing like it on record

**525. An energy that vanishes for every round map** (GEOM-088; F, worth 1; EDGE)  
*Premise.* Burkholder found an energy of stretch that is not zero yet averages to exactly zero over every one of a large class of round maps.  
*Chain.* 1. An energy for space may contain such a part without any halo noticing. 2. Its size is set by demanding that the whole energy just hold against fine ripples. 3. In even stretching, which is no halo, the same part does not average out: rho_DE. 4. So W and rho_DE are fixed together, scale a0^2/G.  
*To work out.* Largest multiple of the three-dimensional round-blind energy that W tolerates before ripples lower the energy; its value for even stretch.  
*Chosen by hand.* which round-blind energy in three dimensions  
*Quickest kill.* Even stretch is itself a round map, so the average may vanish there too  
*Judge's note.* which round-blind energy in three dimensions  
*Earlier attempts.* nothing like it on record

**526. Growing quantity on the levels of the deep law** (GEOM-089; C, worth 2; SYMM)  
*Premise.* On the level surfaces of powers-of-slope potentials a mass-like quantity only grows outward; this proves positive mass for all powers below three (Agostiniani, Mantegazza, Mazzieri, Oronzio).  
*Chain.* 1. The deep law is power three, the very end of this family, where the potential turns from a power into a logarithm. 2. There the mass term and the vacuum term scale alike. 3. The logarithm's prefactor is sqrt(G M a0)/c^2; asking for growth for every mass leaves one ratio of a0^2/c^4 to Lambda.  
*To work out.* Take the growing quantity to power three with scalar curvature 2 Lambda; find for which a0^2/(c^4 Lambda) it stays growing for all masses.  
*Chosen by hand.* nothing, if the limit exists  
*Quickest kill.* The condition may hold for all ratios above a border, giving only a bound  
*Judge's note.* may give only a bound on the ratio  
*Worked on:* [DEAD](../worked/GEOM-089.md)  
*Earlier attempts.* nothing like it on record

**527. Wrinkles are free but stretch is not** (GEOM-091; F; BALANCE)  
*Premise.* A sheet can take any shorter shape at no cost by fine wrinkles, but can be stretched only at a price (Nash, Kuiper; tension-field theory).  
*Chain.* 1. Space as a sheet of capped threads: closer distances cost nothing, so round it all is wrinkled and without load, which is the silent stretch below D0. 2. Expansion lays the wrinkles flat. 3. From then on each further stretch loads threads at cost W. 4. That tightness holds energy per volume rho_DE and lets go at a0 times a number.  
*To work out.* Relaxed energy of threads with cost W in all directions of space; tightness at which adding sheet is cheaper than loading; energy over a0^2/G.  
*Chosen by hand.* cost of new sheet  
*Quickest kill.* Cost of new sheet is a second constant unless W supplies it  
*Judge's note.* cost of new sheet  
*Earlier attempts.* nothing like it on record
