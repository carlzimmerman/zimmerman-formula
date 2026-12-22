# HGR1 FROZEN CRITERIA: do red galaxies hold the hot gas the law needs, and blue ones not?

2026-12-22, committed alone before any source was opened or any number computed. TEST lane, literature plus arithmetic: adopts nothing, moves no scorecard or gate word. kappa = 1/2, 5.41 and L* FITTED. Footings canonical / alt, never pooled.
Cold dark energy, never a particle.

## Question
GAP1: at the same star mass, red central galaxies need several times their stars in baryons for the law alone to match their lensing at 60 to 250 kpc; blue ones need none. Is that much gas measured there?

## The need (GAP1, full sample, post hoc there; N - 1 in units of the galaxy's star mass, 2-sigma range)
| log star mass | red, canonical | red, alt | blue, canonical | blue, alt |
|---|---|---|---|---|
| 10.6 to 10.9 | 1.51 [0.47, 2.99] | 1.14 [0.23, 2.40] | 0.86 [0.09, 1.89] | 0.58 [-0.09, 1.46] |
| 10.9 to 11.1 | 2.98 [1.94, 4.26] | 2.47 [1.56, 3.48] | -0.07 [-0.71, 1.00] | -0.21 [-0.76, 0.70] |
| 11.1 to 11.3 | 3.68 [2.30, 5.33] | 3.07 [1.87, 4.51] | -0.22 [-0.83, 0.83] | -0.34 [-0.86, 0.59] |

The deciding bins are the last two. The need treats the extra baryons as a point at the centre, so spread-out gas must weigh at least this much. Stars in companions may supply up to **0.5** of the star mass; that is taken off the red lower ends.
Red lines (lower end less 0.5): 1.44 / 1.06 at 10.9 to 11.1, 1.80 / 1.37 at 11.1 to 11.3.

## Already seen (not blind)
CFG580 (eROSITA stack, log 10.5 to 11, (1.1 +- 0.4)e40 erg/s: gas may hide if cool and metal-poor), CFG581 (such gas cools in 0.4 to 4 Gyr), CFG582 (cool gas around LRGs far too little), CFG836 (eight sources, none decides at log 10.5 to 11),
GOC1 (groups and clusters). From general knowledge I expect the X-ray light of red galaxies near log 11.2 to be about 1e41 erg/s and red ones to be brighter than blue ones, and I expect the gas to fall short (60 %).

## What counts as a source
Any measurement of hot, ionised or total gas around galaxies split by colour or star formation, or of a purely red or blue kind, with log star mass inside 10.7 to 11.5, reaching at least 50 kpc. Classes:
- **M** gas mass from an X-ray density profile. **L** X-ray light only. **Y** thermal SZ. **T** electron count (kinetic SZ, fast radio bursts).
- **No standard-model mass may enter.** Halo masses from a stellar-to-halo relation, abundance matching or a simulated profile are not used. If a source uses one only to set an aperture, the aperture is turned into kpc and the source is flagged.
  A gas share quoted relative to such a halo mass is not used.
- Every number is read from the paper's own text or table, never from a search summary. Each source gets one row and none is dropped after reading.

## Conversions, fixed here
- Star masses on a Chabrier-like scale are taken as they stand, with +- 0.15 dex carried as a systematic.
- **L to mass:** AtomDB emissivity already on disk (`exr1r_erass1/apec_fine_table.npz`), 0.5 to 2 keV rest frame. Temperature kT = 0.6 m_p v^2 / s with v the law speed of stars plus needed gas and s = 1.5 to 3, so 0.15 to 0.35 keV; metals 0.1, 0.3 and 1 solar.
  Primary: 0.25 keV and 0.3 solar. **Least light:** the needed gas spread evenly inside the aperture. No arrangement of that mass inside that radius at that temperature shines less.
- **Y to mass:** same temperatures. **T to mass:** direct, no temperature.
- Aperture: 250 kpc, or the source's own if smaller; 160 kpc printed beside it.

## Words, per footing
Red, in the deciding bins:
- **RED IS SHORT**: in two sources of different class or different instrument, the gas mass at its 2-sigma upper end lies below the red line; for class L that means the least light of a red-line mass exceeds the 2-sigma upper end of the measured light
  at every temperature and metal value above.
- **RED HAS THE GAS**: in two such sources, the 2-sigma lower end of the gas mass lies at or above the red line, at the primary temperature and metals or without needing them.
- **ROOM, NOT PROOF**: the primary conversion allows the need, but no source measures it.
- **NOT SETTLED**: anything else, with the direction said.

Red against blue at matched star mass: **RED HOLDS MORE** if light, Y or electron count differs by more than 3 sigma in the right sense in at least one source with matched masses and no second source contradicts it at 3 sigma; otherwise NOT SEEN.
The size of the contrast is then compared with the need: a red to blue gas ratio.

Blue: **BLUE HOLDS TOO MUCH** if two sources put more gas inside 250 kpc than the upper end of the blue range (1.00 / 0.70 and 0.83 / 0.59): then the law on its own already gives blue galaxies too much pull. Otherwise BLUE IS FINE or NOT MEASURED.

[FRAGILE] on any word that changes with star masses moved by 0.15 dex.

**Staying power (reported, sets no word):** cooling time and the heating needed to hold the needed gas, against the age of the galaxy.

## Known answers
KA1: CFG580's band emissivities return from the table within 15 % (metal scale differences allowed). KA2: the least-light formula and a direct sum over a uniform sphere agree to 1e-6. KA3: a published source that gives both light and gas mass returns its
own mass from its own profile within 20 %. A failed KA1 or KA2: NO VERDICT for class L.

## What it cannot say
Stacks are means, and a few bright groups can carry the light. X-ray light sees dense gas first, so an upper limit on light is a limit on mass only through temperature and metals. Standard cosmology also expects red galaxies to sit in heavier
surroundings, so RED HOLDS MORE would not prefer the law over it.
