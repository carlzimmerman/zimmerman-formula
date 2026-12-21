# ARX1 RESULT: new arXiv papers against form B's own numbers

2026-12-21. Information only; no gate word moves; adopts nothing. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Criteria 4a83193ff1, committed alone first; not
blind. 136 papers from 24 arXiv queries (83 not in the record) and one feed of 1,982 titles. **No paper here decides for or against form B.**

| paper | what it gives | form B canonical | form B alt |
|---|---|---|---|
| 2612.31334 Monari, DR4 Cepheids | V(20) 217.9 +- 2.8 km/s | **DISAGREES** (4.7 sigma; the fitted halo also fails) | CAN'T TELL (2.1) |
| 2611.02653 Bai, NGC 5466 stream | V(50 kpc) 198.7 +- 9.2 km/s | AGREES (1.6); so does the halo (0.7) | AGREES (0.7); so does the halo |
| 2612.00076 Lee, 345 MaNGA spirals | shape of g_N/g | misses the table, p 6e-11: CAN'T TELL, see below | misses, p 7e-8: CAN'T TELL |
| 2608.08945 Sosna, SPARC | leftover trend with compactness | CAN'T TELL (r 0.46; at fixed mass p 0.014) | CAN'T TELL (p 0.013) |
| 2608.19326 Le, almost-dark Virgo galaxy | no velocity yet | PREDICTION: sigma <= 6.1 km/s (stars only) | PREDICTION: <= 6.4 km/s |

**MaNGA.** The row rule reads DISAGREES in both variants; the general rule reads CAN'T TELL because the errors are statistical only, which the paper itself says. Both were
frozen; the general one is reported as the word and the conflict is recorded here. The table changes from deep to Newtonian faster than form B allows. It also rejects the empirical relation
SPARC galaxies follow (p 3e-5) and the paper's own sharp rule (p 4e-8), and two of its twelve bins lie below Newton. An independent error of 9.0 % (canonical) / 7.5 % (alt) per
bin removes the conflict; the paper adds a flat 10 % for gas everywhere. Its a0 of 1.63e-10 is taken from a lensing paper, not measured from these galaxies.

**Sosna.** Reproduced exactly (126 galaxies, r 0.464). Changing the law to form B leaves the trend as it is, 0.461 / 0.462. If the trend were real it would count against any law that
depends on g_N alone, form B included. At fixed mass, quality and inclination it is p 0.013 to 0.014 in 63 galaxies: not enough. This is the one to watch.

**The prediction.** TTT J1237327+143535 has 2.2e6 solar masses of stars. Form B alone gives at most 6.1 / 6.4 km/s; with the gas upper limit included, 9.3 / 9.7. Virgo's pull lowers both.
Its distance is not measured.

**Words only.**
- 2610.34437 (Melchiorri): a claimed 3.3 sigma exclusion of a 1/r force on cosmological scales does not follow from its own calculation. Removes a mark against; not evidence for.
- 2610.33157 (Smith): MOND keeps rotation curves flat to 1 Mpc with ordinary stellar masses, where halo fits struggle without outside mass. Their law at a0 = 1.2e-10, not form B's.
- 2612.30738 (Shamari): isolated MOND over-predicts five dark-matter-poor galaxies (excess 3.9 to 7.4, observed -0.4 to 0.8 with large errors) and falls short in Abell 2029 (2.2 to 2.6 against 7.0). The
  first needs the host galaxy's field, which the paper leaves out; the second is the cluster shortfall already on record. Neither helps form B.
- 2609.00114 (Chang): the Palomar 5 and ATLAS-Aliqa Uma streams fit a light and a heavy Milky Way equally well.
- 2608.07112 (van Putten): a rival prediction of a0, 1.63e-10, compared with one lensing value; above both our footings.
- 2610.18969 (Meng): simulations chosen to match the relation return it. 2608.01632 (Huang): superthin discs survive 5 Gyr in MOND, at MOND's a0.

Checks A, B, C pass; M1 (Newton) and M2 (shuffled residuals) bite, exit 1. Lean: the closed form solves the law; the false twin fails. The post hoc lines (empirical relation, extra
error) were added after the first run and are marked in `arx1.out`.
