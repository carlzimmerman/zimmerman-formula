# WFI8 result: which of our four points about blue and red galaxies are already published?

2026-12-22. A reading lane, no measurement. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. "Cold" means cold dark energy, never a particle. Footings are never pooled.

## Verdict

| our point (WFI2, A8) | word | in short |
|---|---|---|
| 1. At equal star mass companions move as UniverseMachine's halos predict (pull 1.02 and 1.06, error 0.06) | **PARTLY KNOWN, CONFLICT** | Nobody found who set speeds against speeds this way, nor anybody with companions' speeds in DESI. But light bending says UniverseMachine's galaxies pull 10 to 30 per cent too hard, and one paper on speeds disagrees with it in shape |
| 2. Blue galaxies pull less than red ones at equal star mass (0.70; -0.46 dex in halo mass) | **KNOWN, CONFLICT at the light end** | Published since 2011 to 2013. Sohn et al. 2020 have nearly our numbers. Below log star mass 10.8 the papers split: three find the full gap, four a small one or none |
| 3. Red galaxies look too strong at equal number of companions, because the simulation gives them too many | **PARTLY KNOWN** | Surplus companions in models are known, in this model too, but in star clusters. That it fakes extra pull in a comparison at equal number: not found, **NEW** as far as we can see. One paper points the other way |
| 4. A law fed by plain stars needs about 7 times the stars | **KNOWN, CONFLICT with older work** | Ma et al. 2025 did this with companions' speeds and with light: 3 to 4 times below log 11.1, 12 to 17 times at 11.5. Older papers ask for 1 to 2.5 times |

**What this means for us.** Points 2 and 4 are confirmations, not discoveries, and must cite Sohn et al. 2020, Zhang et al. 2022 and Ma et al. 2025. Points 1 and 3 can be presented as ours, with the lensing conflict stated beside point 1.

**The blue over red gap, like for like.** Squared speed, blue over red, at log star mass 10.75 / 11.05 / 11.4: ours 0.66 +- 0.04 / 0.57 +- 0.04 / 0.38 +- 0.05, Sohn et al. 0.63 / 0.56 / 0.50. (Our 0.70 is what is left after UniverseMachine's lighter blue halos are divided out, so it is not the number to set beside theirs.)

**How independent is our check of point 1?** UniverseMachine was fitted to numbers of galaxies by star mass, star formation, quenched shares and **clustering**, the last in SDSS at log star mass 10.3 to 10.5, 10.5 to 11 and above 11, for all, quenched and star-forming galaxies apart. That is our mass range. Its authors compared it with light bending and did not fit it; we found no mention of companions' speeds in the parts read. So the check on speeds is independent. The check on **numbers** of companions (point 3) is not: close pairs are part of the clustering it was fitted to.

**Can star masses rescue a law on stars alone?** Not on the published record. Red against blue it needs 0.3 to 0.45 dex (Brouwer et al. 2021: at least 0.4; Taylor et al. 2020: 0.35, which they call extreme). Studies of the mix of stars give about 0.05 to 0.10 dex between a red and a blue galaxy of equal star mass, and at most 0.17 dex with all other faults Brouwer et al. list. The largest value in use is 0.26 dex, chosen because it makes the law fit. And point 4 asks for a factor 7, which is 0.85 dex, for red and blue together.

## Table

Ratios are log10 of halo mass, blue over red, at log star mass 10.75 / 11.05 / 11.4 (Chabrier stars, H0 70), worked out in `wfi8_convert.py` (`wfi8_convert.out`) from the numbers of each paper. Marks: A read in the paper's text or table; B abstract or search excerpt; C read in another paper; D worked out here from a paper's fit. "1x" was read only once. M200m, M200c: mean density 200 times the mean or the critical one.

| source | sample, star masses, halo mass | number | mark | against ours |
|---|---|---|---|---|
| **a. Red and blue, companions' speeds** | | | | |
| ours (WFI2 A8, second program) | DESI DR1, 10.6 to 11.7 | -0.28 +- 0.05 / -0.37 +- 0.05 / -0.64 +- 0.08 with mass as speed^3.08; single number -0.46 [-0.49, -0.42] | post hoc | |
| [Sohn et al. 2020](https://arxiv.org/abs/2010.00693) | SDSS, 2,807 lone galaxies, 3,417 companions; mix of stars not stated; M200 by relations made for clusters | about 0.4 dex at all masses in their words; their fits -0.41 / -0.48 / -0.57 or -0.29 / -0.36 / -0.44 | A, D | agrees |
| [Zhang et al. 2022](https://arxiv.org/abs/2112.04777) | SDSS, MPA-JHU star masses; M200m; speeds put on the scale of light | **star-forming over ALL**: -0.37 +- 0.03 / -0.55 +- 0.05 / -0.76 +- 0.28; over red alone lower still, about -0.45 / -0.7 / -0.9 | A, D | same sign, somewhat larger |
| [Wojtak and Mamon 2013](https://arxiv.org/abs/1207.1647) | SDSS, Chabrier, M200c, 9.5 to 11.8 (blue to 11.0) | -0.12 +- 0.09 at 10.75; beyond their blue galaxies -0.20 / -0.36 | A, D | 1.6 errors from our light class, **3.5 from -0.46** |
| [More et al. 2011](https://arxiv.org/abs/1003.3203) | SDSS, Kroupa, M200m | no difference below 10.8 on our scale, red heavier above; middle values of their fit -0.16 / -0.27 / -0.58, no error possible | A, D | conflict in words at 10.75, agrees above |
| [Lange et al. 2019](https://arxiv.org/abs/1811.03596) | SDSS, by brightness, not by star mass | red heavier at equal brightness | A | not comparable |
| **a. Red and blue, light bending** | | | | |
| [Mandelbaum et al. 2016](https://arxiv.org/abs/1509.06762) | SDSS, Chabrier, M200m, 10.3 to 11.7 | -0.35 +- 0.09 / -0.28 +- 0.11 / -0.77 +- 0.59; joined -0.35 +- 0.07 (WFI3) | A | agrees |
| Zhang et al. 2022, as above | DECaLS shapes | star-forming over ALL: -0.34 +- 0.06 / -0.50 +- 0.09 / -0.81 +- 0.26 | A | same sign, somewhat larger |
| [Mandelbaum et al. 2006](https://arxiv.org/abs/astro-ph/0511164) | SDSS, by shape, Kroupa, 180 times mean | -0.04 +- 0.14 / -0.45 +- 0.18 / -0.64 +- 0.28 | A 1x | same sky as 2016 |
| [Velander et al. 2014](https://arxiv.org/abs/1304.4265) | CFHTLenS, Chabrier, M200c | +0.17 +- 0.18 at 10.63; their two laws -0.02 / -0.14 | A, D | **2.4 errors** from our light class |
| [Hudson et al. 2015](https://arxiv.org/abs/1310.6784) | CFHTLenS, M200c, redshift 0.2 to 0.8; mix of stars not found | +0.10 +- 0.12 and +0.06 +- 0.09 at 10.62; blue 1.22 +- 0.13 times HEAVIER over all masses, not significant by their words | A, D | **2.9 and 3.3 errors** from our light class |
| [Bilicki et al. 2021](https://arxiv.org/abs/2101.06010) | KiDS, Chabrier; halo definition not found | red about 2 times heavier below 11.0, much heavier above 11.3 | A 1x | agrees |
| [Taylor et al. 2020](https://arxiv.org/abs/2006.10040) | GAMA and KiDS, Chabrier, 10.3 to 10.7, M200m | blue 2 to 4, red about 8 times 10^11 suns | A | agrees |
| [Brouwer et al. 2021](https://arxiv.org/abs/2106.11677) | KiDS, Chabrier, below 11.0, lone galaxies | pull of early over late types +0.17 dex (shape), +0.27 (colour), at least 5.7 errors | A | agrees |
| **b. All galaxies and UniverseMachine** | | | | |
| [Behroozi et al. 2019](https://arxiv.org/abs/1806.07893) | Chabrier, virial mass | its light bending is 10 to 30 per cent above the sky's, for quenched and star-forming alike | A | **conflict**: 0.77 to 0.91 where we read 1.02 to 1.06 |
| the same, its published catalogue at redshift 0.19 | log of mean, all centrals | 12.49 / 12.90 / 13.52; star-forming over quenched only -0.21 / -0.26 / -0.18 | D | |
| Zhang et al. 2022 | all centrals, M200m, light | 12.30 / 12.56 / 13.23, errors 0.03 | A | 0.2 to 0.35 dex below UniverseMachine; 0.05 to 0.2 if its mean of logs is used |
| [DESI DR1 dwarfs paper, 2026](https://arxiv.org/abs/2609.04351) | DESI, star masses matched to MPA-JHU, clustering, light and numbers | 12.34 / 12.68 / 13.36, errors 0.07 to 0.08 | A | 0.15 to 0.25 dex below |
| Sohn et al. 2020 | all lone galaxies | 12.85 / 13.17 / 13.56 or higher; no break at 10.5 as in UniverseMachine, whose red-blue gap is much smaller than theirs | A, D | the only comparison of speeds with UniverseMachine found |
| [BASILISK IV, 2025](https://arxiv.org/abs/2512.14889) | SDSS companions' speeds, by brightness | S8 0.81 +- 0.05: halo numbers as Planck expects | B | supports ordinary halos from speeds |
| **c. DESI, modified laws, missing companions** | | | | |
| [the DESI group catalogue itself, 2026](https://arxiv.org/abs/2610.20919) | about 2,680 square degrees | no speeds measured; star masses at equal halo mass similar above 10.4 | A | no conflict (equal halo mass is not equal star mass) |
| [Ma et al. 2025](https://arxiv.org/abs/2409.13329) | SDSS and DECaLS, same law as ours with a0 1.2e-10; masses 10.6 / 11.1 / 11.5 | all matter over stars, all galaxies: speeds 3.4 / 4.0 / 12.5, light 2.9 / 3.3 / 16.7; star-forming: 1.9 / 1.3 / 5.3 and 1.7 / 1.3 / 2.3. At our a0 multiply by 1.28 (canonical) or 1.06 (alt) | A, D | agrees with 7 for all and 1.6 to 2 for blue. They read the rest as hot gas |
| [Klypin and Prada 2009](https://arxiv.org/abs/0706.3554) | SDSS, red hosts only | the law needs about 2 to 2.5 times the stars at 2e11, and fails (6 to 7 errors); no blue hosts tested | A | **conflict**: we need 7 to 9 there; no error given |
| [Angus et al. 2008](https://arxiv.org/abs/0709.1966), [Combes and Tiret 2009](https://arxiv.org/abs/0912.0332) | the same hosts | the law fits with stars of about ordinary weight (up to 1.4 times) if orbits turn radial outside | A 1x | **conflict** |
| [Moffat and Toth 2009](https://arxiv.org/abs/0901.1927) | SDSS, red hosts | these data cannot choose | A 1x | |
| [Mistele et al. 2024](https://arxiv.org/abs/2310.15248) | KiDS light, below 11.1, very lone galaxies | one law for both kinds if red stars weigh 1.4 times more and have hot gas | A | **conflict** |
| [Li et al., December 2026](https://arxiv.org/abs/2612.18036) | DESI DR1 lone galaxies, light | flat curves of the law out by 6 to 7 errors; earlier flat ones blamed on poor distances | A | answers Mistele et al. |
| [KiDS paper, A&A December 2026](https://www.aanda.org/articles/aa/full_html/2026/12/aa62683-26/aa62683-26.html) | lone galaxies, light | red pull 50 to 60 per cent stronger at equal star mass, at least 6 errors | B, page refused us | agrees |
| [Wang and White 2012](https://arxiv.org/abs/1203.0009), [Kakos et al. 2024](https://arxiv.org/abs/2403.01393) | SDSS | red galaxies have 2 to 3 times the companions of blue ones at 11 to 11.2 | A | agrees |
| [Wang et al. 2014](https://arxiv.org/abs/1403.2409) | SDSS and an older model | the model's red-blue gap in number is larger than the sky's below 11.1, and its companions sit too close to the centre round heavy galaxies | A 1x | same direction as point 3 |
| [Kumar et al. 2024](https://arxiv.org/abs/2312.04847) | UniverseMachine, star clusters | too many companions without a halo of their own beyond 0.3 Mpc/h: about 20 per cent, at most 10 allowed | A | same direction, but we see the surplus inside 0.1 Mpc |
| [Tinker 2021](https://arxiv.org/abs/2010.02946) | SDSS groups | UniverseMachine's share of satellites among quenched galaxies is somewhat LOW | A 1x | **other direction** |
| **d. Star masses** | | | | |
| [Cappellari et al. 2013](https://arxiv.org/abs/1208.3523) | ATLAS3D, early types | weight per light rises as speed^0.35: +0.05 dex from 140 to 200 km/s | A, D | |
| [Li et al. 2017](https://arxiv.org/abs/1703.04894) | 816 galaxies, both kinds | the same trend in both; red at 200 over blue at 140 km/s +0.05 or +0.10 dex | A, D | |
| [Conroy and van Dokkum 2012](https://arxiv.org/abs/1205.6473) | 38 early types, centres only | up to a factor 2 (0.3 dex) at the highest speeds | A 1x | an upper limit, inner eighth of the size |
| Brouwer et al. 2021 | | all faults together at most 0.17 dex; at least 0.4 needed | A | |
| Taylor et al. 2020 | | 0.35 dex needed for colour | A | |
| Mistele et al. 2024 | | 0.15 dex used, 0.26 "works well" | A | chosen by the fit |
| Zhang et al. 2022 | three star-mass catalogues, star-forming, 11.0 | differ by 0.05 dex | A | |

## Conflicts with our numbers

1. **The light end of point 2.** A single -0.46 dex is too large for log star mass 10.6 to 10.9. Our own speeds there give about -0.28, Wojtak and Mamon -0.12 +- 0.09, More et al. nothing, the two CFHTLenS papers a gap of the other sign. Mandelbaum et al. 2016 (-0.35 +- 0.09), Sohn et al. and Zhang et al. do find it there. The gap grows with star mass in ours and in most papers. Quote it by class.
2. **Point 1 against light bending.** The mean halo masses measured in SDSS and DESI lie below UniverseMachine's by 0.15 to 0.35 dex, and its authors found its light bending 10 to 30 per cent too strong. Taken at face value the companions should then feel 0.55 to 0.9 of its pull; we read 1.02 to 1.06 +- 0.06. A shift of 0.1 dex in star mass between the catalogues would remove most of it, and nobody has shown that there is one. It could also be the known mismatch between light and clustering, which speeds do not show in BASILISK IV. Not settled; it must stand beside point 1.
3. **Point 4 against the older work on the law** (1 to 2.5 times the stars). Ma et al. side with us.
4. **Point 3 against Tinker 2021**, on the sign of UniverseMachine's error in quenched satellites.

## Gaps

- No paper found with companions' speeds in DESI, up to 22 December 2026. The searches would miss a paper that does not say so in its summary.
- Few errors on ratios: Sohn et al. and Klypin and Prada give none we could use, More et al.'s cannot be rebuilt. So no joined value was formed; at each mass there is one clean paper with blue and red apart for speeds or light, or none.
- Zhang et al. and Ma et al. compare star-forming with ALL galaxies, share their galaxies, and set the speeds by the light. They count as one witness.
- Definitions of "lone", "blue" and star mass were not matched. The mix of stars was not found in Sohn, Hudson, Zhang and the two DESI papers.
- Papers were read through a page reader that can misread a table. Key numbers were asked for twice; "1x" marks those that were not. UniverseMachine's own table of halo masses could not be reached; its catalogue was used.
- Not read: Norberg et al. 2008, Conroy et al. 2007, van Uitert et al. 2011 and 2016, Tiret et al. 2007, Lacerna, Pawlowski.

Files: `FROZEN_CRITERIA.md`, `DEPARTURES.md`, `wfi8_convert.py`, `wfi8_convert.out`.

Termination line: WFI8; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
