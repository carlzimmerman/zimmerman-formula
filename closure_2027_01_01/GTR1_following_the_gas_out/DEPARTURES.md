# GTR1 departures from the page, written before the graded grid was run

1 January 2027. These are choices the page did not fix, or changed, made while the program was built and tested. **Information only; adopts nothing; moves no gate word.**

**What had been seen before this list was written.** Smoke runs with stand-in inputs: an accretion history exp(-0.8 z), Madau and Dickinson's shape, and Tozzi and Norman's fit typed from memory with n_e n_H in place of their 0.704 (rho/m_p)^2. In those runs eps = 0 kept 0.87 to 0.91 of the patch's ordinary matter inside, with a galaxy of 117e9 to 131e9 Msun, and eps = 0.3 and 1 blew nearly all of it out. Then, with the inputs as read and the program as below, two runs of the main grid on pull P1: eps = 0 kept 136.9e9 inside with no hot gas; eps = 0.1 kept 110.2e9 inside with a galaxy of 102.1e9 (just above the window of 99e9) and 35.0e9 outside. **Nothing in the program is changed after those two runs.**

1. **Cooled gas rains onto the galaxy (drop-out).** In one dimension the zone heated by the winds sits against the galaxy's wall, and cold shells above it can never pass, so the galaxy starved (a stand-in run stalled with 113e9 Msun of cold gas hanging inside the virial radius). Gas inside the virial radius that has cooled below 3e4 K now goes to the galaxy's reservoir at once; its room goes to the zone above. This is the usual treatment of cooling in one-dimensional and semi-analytic models.
2. **The wind is shared out.** In place of new gas shells at r_gal, each step's wind mass and energy go into the gas within twice r_gal (at least the four innermost zones), in proportion to mass. One tiny zone heated alone stalled the time step.
3. **Cooling below 0.03 keV** keeps the value at 0.03 keV (the lower end of the fit's stated range, where it matches Sutherland and Dopita to a few per cent). There is no cooling below 1e4 K. The fit multiplies n_e n_i = 0.704 (rho/m_p)^2, as its paper says.
4. **When a cold shell counts as collapsed.** A shell counts once it falls back to a quarter of its turnaround radius (1.94 of the turnaround time; 2 is the collapse), and is then placed at half its turnaround radius. The median miss of the accretion history is 0.2 in redshift.
5. **The seed.** The mass that the history has collapsed by z = 10 starts as a point mass at the centre (5e8 Msun of the 9.3e11); its gas joins the galaxy at z = 10.
6. **eta = 1, as the page's default.** Published loadings for galaxies of the Milky Way's mass read for this lane run from 0.06 (FIRE-2 at z < 0.5) and 0.31 (FIRE-2 by stellar mass) to 2.0 (FIRE-1 by stellar mass), 3 to 5 (TNG50 at z = 2) and 3.6 (FIRE-1 at z = 2). 1 lies between them; rows 1 and 2 (0.3, 3) stand for the rest.
7. **Second-order steps.** K1 failed first (10.24 Gyr against 15.71): the first-order kick-then-drift step put 35 per cent of error into the nearly unbound shell's energy by turnaround. Cold shells and the gas's gravity now use kick-drift-kick; K1 then gives 16.01 Gyr against the top hat's 15.71 (1.9 per cent) and the exact radial orbit's 16.07 (0.3 per cent). The same flaw was in the stand-in runs above.
8. **The cold charge feels gravity alone** (CPT1's D2) on both pulls; under P2 only the gas feels the law's pull.
9. **240 gas zones** in the main runs (the page fixes only "twice the shells" for row 5).
10. **The galaxy takes a zone against its wall** when that zone is colder than 3e4 K, or has fallen inside the wall.

GTR1 departures; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
