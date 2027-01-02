# GTR1: following the Milky Way's gas out. Do its winds leave the missing part of the patch outside the virial radius today, and keep it there? (frozen page)

1 January 2027. Committed alone, before the program and before any source is read for it. **Information only; adopts nothing; moves no gate word.** kappa = 1/2, 5.41 and L\* are FITTED. Footings never pooled. Cold dark energy, never a particle. One program, not blind: I know MGO1's, SMZ1's and EJB1's numbers.

## Why

EJB1 showed the Milky Way had the energy to put the 25.9e9 Msun of its patch that is missing inside the virial radius (at X = 11.9, alt) outside it: 9 per cent of its supernovae's energy. An energy budget is not a history. Here the gas is followed. Timing does not bind the capture rule: by CPT1 (D1, D5) a body's cold charge stays with its bits and gas blown out cannot take it away, and by D3 gas kept out by pressure still belonged to the patch. So what must be shown is only that a galaxy like ours, fed by its patch and driven by its own star formation, ends today with no more ordinary matter inside its virial radius than is seen there, with a disc of about the right size.

## The program (one-dimensional, spherical, Lagrangian)

- **The patch.** Cold charge and ordinary matter in the cosmic ratio 5.41, total mass M_p = (1 + 5.41) P with P = X D / 5.41 (D = 66e9 Msun): 0.930e12 Msun at X = 11.9. The record's cosmology (Omega_m 0.315, h 0.674, flat).
- **Cold charge.** By CPT1's D2 it falls by gravity alone below the threshold (the Milky Way's patch is at 0.03 to 0.04 of it). Shells start in the Hubble flow at z = 50 on the growing mode, with overdensities set so that each shell collapses when a published mean mass-accretion history of 1e12 Msun halos says that mass has collapsed (Correa and others 2015, or Wechsler and others 2002 if that cannot be read; the other is row 4). A collapsed cold shell stays at half its turnaround radius. The virial radius is the outermost collapsed shell's radius.
- **Ordinary matter.** Gas shells with 1/5.41 of the cold mass of the same Lagrangian shell, same start. Hydrodynamics with gamma = 5/3 and artificial viscosity; radiative cooling from a published fit for gas at 0.3 of the Sun's metals (Tozzi and Norman 2001, if it can be read); no cooling below 1e4 K.
- **The galaxy.** Gas that falls inside r_gal = 0.1 of the current virial radius (at least 2 kpc) joins the galaxy's reservoir. Stars form out of the reservoir at the rate of a published star-formation history shape (Madau and Dickinson 2014's eq. 15 shape, main) normalised to 90e9 Msun formed by today, capped by what the reservoir holds; R = 0.4 returns to the reservoir at once.
- **Winds.** From the galaxy, each step, a mass eta x SFR leaves the reservoir as new gas shells at r_gal, carrying the thermal energy eps x 1e51 erg x 0.010 per Msun formed (EJB1's supernova count). Main eta = 1 (from a published mass loading of Milky Way-size galaxies in simulations if one is read; else 1, as here).
- **The pull, two footings, never pooled.** P1: Newton from all the matter inside (cold charge counted as mass: ordinary gravity plus cold field). P2: the stronger of P1 and the law on the ordinary matter inside, g = g_N,b (1/2 + sqrt(1/4 + a0/g_N,b)), a0 = 1.1312e-10 (alt) or 9.3603e-11 (canonical) m s^-2. Both with the cosmological constant.

## The word (alt, X = 11.9), given for each pull

With eps on the grid 0, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0:
- **THE GAS GOES OUT AND STAYS OUT** if some eps at most 0.3 gives, today, ordinary matter inside the virial radius (gas inside plus the galaxy) at most C = 119.3e9 Msun (SMZ1's census), with the galaxy (stars kept plus reservoir) between 33e9 and 99e9 Msun (D = 66e9 within a factor 1.5 each way);
- **ONLY WITH STRONG WINDS** if that needs eps above 0.3 and at most 1.0;
- **IT DOES NOT GO OUT** otherwise.

Also reported for the eps that passes, if any: the gas outside the virial radius today, its mass-weighted radius and radial speed (is it falling back?), the hot gas inside against MB15's 43e9 Msun, and when the gas that is outside today last crossed the (then) virial radius.

**FRAGILE rows** (each that turns a word adds FRAGILE):
1. eta = 0.3; 2. eta = 3; 3. a constant star-formation rate; 4. the other accretion history; 5. twice the shells (numerics); 6. cooling twice as strong; 7. r_gal = 0.05 of the virial radius.

**Shown, no vote**: canonical with P2's canonical a0 and X = 16; X = 17.6 and 23.2 at the eps that passes; every eps of the grid.

## Checks (all must pass, or the word is NOT EVALUABLE)

- **K1**: a lone cold shell in a matter-only universe turns round and collapses at the analytic time (top hat: collapse at 1.686 linear) within 2 per cent.
- **K2**: an isothermal gas sphere in balance in a fixed flat pull of 200 km/s, no cooling, no winds, keeps its mass profile within 2 per cent over 5 Gyr.
- **K3**: ordinary matter is conserved to 1e-9 over the run (gas + reservoir + stars kept + stellar returns).
- **K4**: with no winds and no cooling, today's hot gas inside the virial radius lies within a factor 2 of the virial temperature.
- **S1 (sabotage)**: eps = 0 must keep at least 0.9 of the patch's ordinary matter inside the virial radius.
- **S2 (sabotage)**: eps = 3 must put more outside than eps = 0.3.
- Leak grep before commit.

## Expectations, written before any source is read or line of code written

- P1: THE GAS GOES OUT AND STAYS OUT 0.5, ONLY WITH STRONG WINDS 0.3, DOES NOT 0.2. P2 (a stronger pull at large radius): 0.35, 0.35, 0.3.
- FRAGILE 0.6 (one dimension and hand-set winds make the numbers soft).

## Limits, known now

- One dimension: no cold streams, no mixing, no discs; a spherical galaxy with a hand-set wind. Departures from this page will be listed in DEPARTURES.md before the result is read.
- The star-formation history is put in, not made by the gas; the reservoir caps it.
- The collapse of the cold charge is ordinary spherical collapse with a virialisation rule, as CPT1's D2 allows below the threshold; the push of the cold field above the threshold inside the galaxy is not modelled (P2's law stands in for it).
- No win over ordinary halos: P1 is the same physics as an ordinary halo.
- Adopting anything is Carl's.

GTR1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
