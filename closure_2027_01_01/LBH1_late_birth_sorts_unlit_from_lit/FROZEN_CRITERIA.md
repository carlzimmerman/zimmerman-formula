# LBH1: does late birth sort the unlit ultra-diffuse galaxies from the lit SPARC dwarfs?

2 January 2027. Committed alone before any run of the lane. Information only; adopts nothing; moves no gate word; only Carl adopts. kappa = 1/2, 5.41 and L\* FITTED. Footings never pooled. Cold dark energy, never a particle.

## Question

PUL1's fit holds only if each of the 143 gas-rich ultra-diffuse galaxies has a concentration below its own c_top, the largest concentration whose middle pull stays below D0 a0. BSS1 found c_top near 3 (3.2 alt, 2.7 canonical, in the middle). SPARC's dwarfs of the same depth are lit, so theirs must lie above c_top. BSS1 showed that the speed of birth does not sort them. The spin lane is HSH1.

This lane tries late birth. A halo that gathered its mass late is less concentrated (Wechsler 2002; Ludlow 2014, 2016). At fixed mass, the order of concentrations is the order of birth times. Nothing gives a birth time for these galaxies directly. What is measured for all 178 is how much gas they still hold for their stars. A galaxy born late has had less time to turn gas into stars. So the handle is this: the more gas for its stars, against galaxies of the same stellar mass, the later the birth, and the lower the concentration.

## What is run

- **Halo, samples, c_top:** as HSH1 and BSS1.
  - Cold mass 0.844 x PAM1's patch (main relation, pam1.py's own code), plus the ordinary mass.
  - r200 at 200 times today's critical density. c_top from UNL1's own `c_top`, per footing.
  - The 143 from HBM4's loader. BSS1's 35 SPARC dwarfs, with stars and ordinary mass from the rotation files; HI mass from SPARC Table 1.
- **Handle, measured:** gas over stars, MHI / M\*, for every galaxy.
  - Its rank q is taken among ALFALFA-SDSS galaxies (Durbala et al. 2020, table 2: logMsT, logMHI, about 31,000 galaxies) whose stellar mass lies within 0.25 dex of the galaxy's own.
  - q is the share of those with less gas for their stars, held inside 1/(2N) to 1 - 1/(2N). Its normal score is z = Phi^-1(q).
  - The reference is HI-selected, so it is richer in gas than all dwarfs. That makes the 143 look less extreme, which favours sorting.
- **Concentration from birth:** log c200 = log c_DM(M200) + rho sigma_c z, where c_DM is Dutton & Macciò 2014 through colossus and sigma_c = 0.11 dex.
  - **rho = -0.99 in the main run:** the rank of gas is the rank of birth time, inverted, almost perfectly. This is the most that this handle can give. No published number ties a dwarf's gas fraction to its halo's birth time per body, so the main run takes the generous end and the rows take weaker links.
  - The scatter left is sigma_c sqrt(1 - rho^2).
- **Chance a body is unlit:** p = P(c200 < c_top). **Vote, per footing:** f_U = mean p over the 143, f_S = mean (1 - p) over the 35 SPARC dwarfs.
  - **SORTS:** f_U >= 0.9 and f_S >= 0.9.
  - **HALF SORTS:** both >= 0.5, but not SORTS.
  - **DOES NOT SORT:** otherwise.
- **Rows for FRAGILE:** each row that changes the word makes it FRAGILE.
  - PAM1 rows: Despali 2016, Baldry 2008, 0.2 dex scatter (middle).
  - Link strength: rho = -0.5 and rho = 0.
  - Scatter of log c: 0.16 dex.
  - Star masses: halved and doubled (on the galaxy and in its rank).
  - c-M relation: Diemer & Joyce 2019.
  - Floor: no halo less concentrated than one born today. c200 is held at or above 2.9 (see "Numbers set").
  - **Colour in place of gas**, on the galaxies that have one. Durbala's g-i is matched by AGC number: 36 of the 143, and the SPARC dwarfs that are UGC galaxies with a colour (count printed). Redder means earlier, so log c = log c_DM + 0.99 sigma_c z(g-i), and the vote is taken on that subset. 107 of the 143 have no colour and no star age. This is said plainly, not filled in.
- **Rarity (shown, with its own words):** for each of the 143, the chance that an ordinary halo of the same mass has c200 <= c_top, with 0.11 dex scatter (row 0.16). If the middle chance is below 1 in 300: **RARER THAN 1 IN 300**. It is set beside the share of dwarfs that are slow gas-rich ultra-diffuse galaxies (see "Numbers set"). Also shown: the count of the 143 whose c_top lies below the floor of a halo born today. On the mean, no birth time makes those unlit.
- **Known answers:**
  - PAM1's checks pass.
  - colossus's Dutton & Macciò at 1e12/h gives 10^0.905 to 0.01 dex.
  - A made-up galaxy at the reference's median gas fraction for its mass gets q within 0.01 of 0.5.
  - c_top equals PUL1's body's for all 143.
- **Sabotage, which must bite:** swap the handle. Each of the 143 takes the gas over stars of the SPARC dwarf nearest in ordinary mass, and back. It bites if the gap in middle log c (the 143 minus SPARC) changes sign.
- **Reach (shown):** the extra lowering of log c, in units of sigma_c, beyond what the handle gives, that would make half the 143 unlit.
- **Step 5, only if SORTS on a footing:** PUL1's pull with each body's own c200 (the smaller of this lane's c and c_top). It must land inside the measured range (alt -0.510 to -0.187 around -0.352, 0.44 of the law's pull; canonical -0.472 to -0.149 around -0.314, 0.49).

## Numbers set (before any run)

- Share of dwarfs that are gas-rich ultra-diffuse galaxies: at most about 6 per cent of HI-bearing dwarfs of the same HI mass (Jones et al. 2018, arXiv 1712.01855, abstract and section 5). No paper gives the share of those that are slow; the 6 of 6 with resolved rotation are all slow (Mancera Piña et al. 2019). So 6 per cent is the upper end of the share the 143 stand for, and the page compares the rarity with 0.06.
- c-M relation: Dutton & Macciò 2014 (arXiv 1402.7073), eq. 8, a = 0.905, b = -0.101, c200, relaxed haloes, with 0.11 dex scatter (section 4.1).
- Floor of a halo born today: c200 = CFLOOR = 2.9 (Ludlow et al. 2014, arXiv 1312.0945, eq. 6, the least concentration of a halo just formed). Wechsler et al. 2002 give c_vir = 4.1 for a halo forming today, which is near 3.2 in c200; 2.9 is the lower and kinder value.

## Known before this page; expected

Not blind. I know PUL1's c_top and BSS1's halos. By head, c_top near 3 is about 0.55 dex, or 5 sigma, below ordinary halos of 5e10 Msun. Even a perfect rank link reaches 5 sigma only for about one body in three million. The 143 are among the most gas-rich for their stars, so they get low z, about 2 to 3 sigma at most against an HI-selected reference. Expected: DOES NOT SORT 0.85, HALF SORTS 0.1, SORTS 0.05. Rarity: RARER THAN 1 IN 300, 0.95.

## What this cannot say

- Whether the cold field in this theory makes halos with the concentrations and birth-time order of ordinary simulations. Everything here borrows them.
- A birth time per body: none of the 143 has a star age, and 107 have no colour.
- No win over ordinary halos.
- Adopting anything is Carl's.

Termination line: LBH1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
