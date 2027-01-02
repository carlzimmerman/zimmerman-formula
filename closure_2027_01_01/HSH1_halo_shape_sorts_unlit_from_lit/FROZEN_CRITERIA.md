# HSH1: does the halo's spin sort the unlit ultra-diffuse galaxies from the lit SPARC dwarfs?

2 January 2027. Committed alone before any run of the lane. Information only; adopts nothing; moves no gate word; only Carl adopts. kappa = 1/2, 5.41 and L\* FITTED. Footings never pooled. Cold dark energy, never a particle.

## Question

PUL1 found that the 143 gas-rich ultra-diffuse galaxies sit where the unlit rest state puts them once they hold PAM1's patch amount. BSS1 found that UNL1's speed of birth does not say which bodies are unlit: their halos are faster than V\*. PUL1's fit holds only if each body's concentration lies below its own c_top, the largest concentration whose middle pull stays below D0 a0. c_top is near 3 (3.2 alt, 2.7 canonical, in the middle), below the 4 of a newborn halo. SPARC's dwarfs of the same depth sit on the law, so they are lit: their concentration must lie above their c_top.

Can the halo's shape do the sorting, read from what is measured and not set per body? This lane tries spin. A disc's size grows with the halo's spin times its radius (Mo, Mao & White 1998; Amorisco & Loeb 2016 for ultra-diffuse galaxies). In simulations, concentration falls weakly as spin rises. Late birth is a separate lane, LBH1, with its own page, word, sabotage and rows.

## What is run

- **Halo:** for each galaxy, as BSS1 and PUL1. Cold mass 0.844 x patch, with the patch from PAM1's main relation on its stars (pam1.py's own code). Total mass M200 = cold + ordinary. r200 at 200 times today's critical density. c_top from UNL1's own `c_top` on that halo, per footing.
- **Samples:** the 143 from HBM4's loader, as UNL1, PUL1 and BSS1 use it. The 35 SPARC dwarfs are BSS1's: HKR1's list, with ordinary pull speed in the 143's 10 to 90 per cent band. Stars and ordinary mass come from the rotation files.
- **Size, measured:** the star half-light radius. For the 143 it is the loader's R / 3 (the loader sets R = 3 x the measured half-light radius: ALFALFA-SDSS optical for sample A, Re_kpc for sample C). For the SPARC dwarfs it is Reff at 3.6 micron from SPARC Table 1.
- **Spin per galaxy:** lambda = sqrt(2) Re / (1.678 r200). This is Mo, Mao & White with f_c = f_R = 1, for an exponential disc (Re = 1.678 scale lengths).
- **Concentration from spin:** log c200 = log c_DM(M200) + s (log lambda - log 0.035), with s = rho sigma_c / sigma_lambda. Here c_DM is Dutton & Macciò 2014 through colossus, sigma_c = 0.11 dex, median spin 0.035, sigma_lambda = 0.5 / ln 10 dex (Bullock 2001). **rho = -0.32** (see "Numbers set"). The scatter left at fixed spin is sigma_c sqrt(1 - rho^2).
- **Chance a body is unlit:** p = P(c200 < c_top) under that normal in log c. **Vote, per footing:** f_U = mean p over the 143, f_S = mean (1 - p) over the 35 SPARC dwarfs.
  - **SORTS:** f_U >= 0.9 and f_S >= 0.9.
  - **HALF SORTS:** both >= 0.5, but not SORTS.
  - **DOES NOT SORT:** otherwise.
- **Rows for FRAGILE:** each row that changes the word makes it FRAGILE.
  - PAM1 rows: Despali 2016, Baldry 2008, 0.2 dex scatter (middle).
  - Spin slope: rho = 0, rho doubled, and rho = -1 (as strong as a link can be, shown as a row).
  - Scatter of log c: 0.16 dex.
  - Star masses: halved and doubled.
  - c-M relation: Diemer & Joyce 2019.
- **Rarity (the brief's line, shown with its own words):** for each of the 143, the chance that an ordinary halo of the same mass (spin not known) has c200 <= c_top, with 0.11 dex scatter. Row: 0.16 dex. If the middle chance is below 1 in 300: **RARER THAN 1 IN 300**. It is set beside the share of dwarfs that are slow gas-rich ultra-diffuse galaxies (from the literature, see "Numbers set").
- **Known answers:**
  - PAM1's checks pass.
  - colossus's Dutton & Macciò at 1e12/h gives 10^0.905 to 0.01 dex.
  - The spin round trip holds.
  - The middle pull at c_top equals D0 a0 for all 143.
  - c_top equals PUL1's body's.
- **Sabotage, which must bite:** swap sizes. Each of the 143 takes the size of the SPARC dwarf nearest in ordinary mass, and each SPARC dwarf the size of the nearest ultra-diffuse galaxy. It bites if the gap in middle log c (the 143 minus SPARC) changes sign. The sizes are what carry spin, so the swap must turn that gap.
- **Reach (shown):** the rho that would make half the 143 unlit.
- **Shown, no vote:**
  - SPARC spin from the disc scale length.
  - Spin from HI radii. SPARC's RHI is measured; the 143's HI size comes from the HI size-mass relation only, not measured, so it cannot sort anything.
- **Step 5, only if SORTS on a footing:** PUL1's pull with each body's own c200 (the smaller of spin's c and c_top). It must land inside the measured range (alt -0.510 to -0.187 around -0.352, that is 0.44 of the law's pull; canonical -0.472 to -0.149 around -0.314, 0.49).

## Numbers set (before any run)

- rho = -0.32. It is the Spearman correlation of spin and concentration in Jeeson-Daniel et al. 2011 (arXiv 1103.5467, section 3, Fig. 1), the one number in print. It is taken over all masses with no cut on relaxed haloes. For relaxed haloes, Macciò et al. 2007 and 2008 and Neto et al. 2007 find the link very weak or absent, so -0.32 is the generous end. Rows: 0, -0.64, and -1 + 1e-6.
- Spin: median 0.035, sigma of ln lambda 0.50 (Bullock et al. 2001, section 2).
- Share of dwarfs that are gas-rich ultra-diffuse galaxies: at most about 6 per cent of HI-bearing dwarfs of the same HI mass (Jones et al. 2018, arXiv 1712.01855, abstract and section 5). No paper gives the share of those that are slow; the 6 of 6 with resolved rotation are all slow (Mancera Piña et al. 2019). So 6 per cent is the upper end of the share the 143 stand for, and the page compares the rarity with 0.06.
- c-M relation: Dutton & Macciò 2014 (arXiv 1402.7073), eq. 8, a = 0.905, b = -0.101, c200, relaxed haloes, with 0.11 dex scatter (section 4.1).
- Floor of a halo born today: c200 = CFLOOR = 2.9 (Ludlow et al. 2014, arXiv 1312.0945, eq. 6, the least concentration of a halo just formed). Wechsler et al. 2002 give c_vir = 4.1 for a halo forming today, which is near 3.2 in c200; 2.9 is the lower and kinder value.

## Known before this page; expected

Not blind. I know PUL1's c_top (3.2 alt, 2.7 canonical, in the middle) and BSS1's halos (V200 near 52 km/s). By head, ordinary halos near 5e10 Msun have c200 near 11, so c_top near 3 is about 0.55 dex, or 5 sigma, below the middle. A weak spin link cannot move it that far. The 143 are larger than SPARC dwarfs of the same mass, so their spin comes out higher, and the gap in log c should point the right way but be small. Expected: DOES NOT SORT 0.85, HALF SORTS 0.1, SORTS 0.05. Rarity: RARER THAN 1 IN 300, 0.95.

## What this cannot say

- Whether the cold field in this theory makes halos with the concentrations of ordinary simulations. Everything here borrows ordinary simulations' c-M, c-spin and spin numbers.
- Formation time per body: there is no age for any of the 143.
- No win over ordinary halos.
- Adopting anything is Carl's.

Termination line: HSH1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
