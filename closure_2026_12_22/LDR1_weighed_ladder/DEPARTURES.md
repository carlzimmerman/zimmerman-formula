# LDR1 departures

Before any real companion speed of this lane was read:
- **D1, the law's average.** LVM1's and KND1's code averages the law's predicted speed over all pairs, background included. The background sits farther out, where the predicted speed is lower, so the need reads about 5 per cent too high (planted 5.0 came back 5.35 with many mocks, 5.07 with the right weights). Here each pair counts with its chance to be a true companion (one less the floor's share in its ring).
- **D2, errors.** 90 to 135 mocks per bin: back within 5 per cent in every bin (1.01 to 1.04). The errors cover 0.64, 0.67, 0.55, 0.67, 0.69, 0.53 of the tries; two bins miss the frozen 0.55 by a hair. The mocks scatter more than the quoted error by up to 18 per cent, so every error of N is multiplied by that ratio (never below 1) and the words use these larger errors.
- **D3, grid.** N is searched up to 40, not 16: ordinary halos need 18 in the top bin.
- **D4, KA1** compares the weighing with KND1's own weighing step on KND1's masses. This lane's own weighing (quadratic, one scale) gives 2.14 on the lone red hosts of 10.9 to 11.3; KND1 has 2.05 on its mix of hosts.
- **D5, KA3** is a linear estimate of the share of a companion-like Gaussian (width of one law speed), since a share fitted between 0 and 1 cannot show a negative one.

After the real speeds were read:
- **D6, addendum A3** (51f2efdb8f, committed before its own numbers): a simulated sample chosen and weighted like the real one, because the frozen halo ladder was not selected the same way. Post hoc; sets no frozen word.
- **D7, the map by central speed** (`ldr1_flip.py`) was made after the words were read, because the frozen side check (thirds of central speed) showed a large split. Post hoc; it sets no word here. LDR2 tests it on other sky.
- **D8, frozen "reported" items not run:** the need of blue galaxies (no top bin to compare with), and the X-ray groups and clusters on the same axis (only their stored FLP1 numbers exist, on another radius).
- **D9, a misplaced file.** `ldr1_prep.py` wrote its text output into the neighbouring folder KND1_what_kind. It was moved here and the path mended; no number changed.
- **D10, the sky area** (addendum A4, f15fae4069, committed before its own numbers). WFI2's 3833 square degrees, used to put DESI's star masses on the simulated galaxies, is too large; about 2,650 is right. Found by lanes ENV1 and "Complete theory in new ways", measured again here. The frozen programs were run unchanged with the right area; at 3833 all 20 frozen rows and the halo ladder come back exactly.
- **D11, the simulation's floor.** The first run of A4 kept WFI2's lower limits in the simulation's own scale. At the right area they cut away companions between log 9.2 and 9.5 on DESI's scale and hosts near 10.35. This was seen after that run had been read (`ldr1_a4_first_run.out`), through a note in WFI2's addendum A6. The limits were then set to the same DESI star mass as before (9.2). The main words and A3's word at 2,650 are the same in both runs; of the rows, lone by star mass goes from CANNOT TELL to LAW'S LADDER and one other from NEITHER FITS to CANNOT TELL (canonical).
