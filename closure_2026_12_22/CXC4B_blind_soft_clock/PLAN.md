# CXC4 blind second program: plan, frozen before the first graded run

2026-12-23 04:07 EST, from the command date. Written from the frozen page, CXC2's page and amendment, HSF1 section 3, CLF3 section 2 and the particle program of CXC1's blind part. No other file of CXC4 was opened.

**Cold dark energy (the soft clock).** About 40,000 smoothed particles for both halos, 45 neighbours, reach at least 30 kpc. No heat pressure at all. A viscosity (alpha 1, beta 2, with a shear switch) makes streams that meet share their momentum; the energy is thrown away. Its signal speed is the root of |Xi|. Push grad Xi on a mesh of 32 kpc.
**Hold equation.** Charge laid on the mesh with a three-point cloud, solved by multigrid with nu and w renewed 6 times (each cell with its own relaxation), every second step, starting from the last solution; Xi = 0 at the walls (about 1 Mpc from the matter). Residue printed.
**Gravity.** The same multigrid with the walls set from blocks of matter. Galaxies are points, softened by the mesh. Force from the same three-point cloud, so momentum is kept.
**Gas.** 20,000 particles, gamma 5/3, shock heat kept, from balance in the common well. It meets the cold matter only through gravity.
**Rest.** Round solution from the centre outward with gas and galaxy in it; the edge is where the clock outside dies away. Lens mass (cylinder of 300 kpc) is clock plus gas; the galaxy comes on top. Then 80 steps with friction.
**Start.** Centres 2 Mpc apart along x, offset along y. Start speed in units of free fall from infinity to that distance.
**Reading.** First time that the galaxies are 721 kpc apart after the closest passage and moving apart. Maps along z, pixels 10 kpc, smoothed by 50 kpc, galaxies as points in the mass map; gas peak from density squared times root of temperature; every local maximum above a tenth of the highest is a peak, nearest one counts. Kinder of two units, one for both halves. Words as on the page.
**Speeds.** Two starts first, then hunting to 2,700 and 4,740 km/s (5 per cent). Every run between 2,565 and 4,977 km/s at 721 kpc is read and counts.
**Order.** Canonical 3.5, 5, 6.3, 8 at 300 and 0 kpc; alt 3.5 and 5 at 300 and 0; then, time permitting, offset 150, theta 0.8 at 5, mu 10, and the FRAGILE rows at the kindest case (cells 1.5 times finer, gas 0.12 and 0.22, galaxies 3e12, lens masses 0.8; maps of 0 and 100 kpc and gas at 209 and 194 kpc are read in every run).

**Known answers, made before this plan:** see checks.txt and tryout.jsonl. Plain clock (R 0.5, own program path with nu = 0) 259 at 300 kpc (257 asked) and 344 head on (452 asked): both within 30 per cent. Bodies that pass: WINDOW in all six tries. Push of a resting halo within 1 per cent from 100 kpc to near the edge, at most 4 per cent at the edge.
**Seen before this plan (not blind to my own tries):** soft clock theta 0.5, mu 5, offset 300 at three starts and mu 3.5, offset 300 at one start: SHUT, chi2 247 to 344. During these the solver for the push was mended twice (its residue was 6 to 10 per cent, now below 2). They are not graded; the same cases are made anew.
**Expected:** SHUT everywhere.

sha256:
b88b346e34715452f4781795e89eb22648e47a7e57fa9c9c3babf9130537b57e  soft_sph.c
f59d28077683254e5937f4bd40a8dad99008096defc3e56eb3112af78e22e3d0  rest.c
27fc459294a06a373420f75c89e6facd5aaa3debc697034bb6fecf9da44fa4cf  halo.py
3c3826b5ecad9973e14dfb955f62def4f75ff413599995b487e927c45709bed4  scene.py
49a33182d34691d9298e207d6ad437d6df924f06405741457660b9bfa18fcc9c  checks.py
a88fa9d382b25271ea90660e508f50c9b571d7edc90974851f2bafafc7f19fe0  lists/A0
366b6cc32b32117cbab11dab355d787ce97ebd37cf766bf0346a20a30ac58f19  lists/A1
d23ad13db579770bc891914c9bf9346335627be064ba81aca4efaa922a5b5ea5  lists/A2
422a5f24acc416a3b69746d38a2143b819de447f60b1b1c55035d6d0696bcf94  lists/A3

CXC4 blind; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled

**After the freeze, 05:23:** the size of one buffer in soft_sph.c was raised from 20,000 to 200,000 after a run broke off with a full list (no change of any equation). The lists B to E were written after the first results. sha256 now:
a55d5ba7a5756b35cf2c70d3dece963fff35fcbb413f840d2327d5cabb1910a0  soft_sph.c
3c3826b5ecad9973e14dfb955f62def4f75ff413599995b487e927c45709bed4  scene.py
44c83dbdf00df16128eb915189dce190d42770fc47ecbfe59512bf6efec441df  grade.py
600dfd78fc959e5ddbab990aee096d06da6c04e687b018c641cdca061214e971  lists/B0
71d3f29cb43477162370a1c1298f21f5bce9e4846694d20aaefd777009630042  lists/B1
da4ba63df7eeff5c1238623c96ead349335914b037700e0455e27e1ba1230dd7  lists/B2
4dfb1372614c2c75a2bda59b1c8573f7e19a1322d7ed78272756a2144c52528a  lists/B3
ce39e964dee95250786cdf7f05ba32bd63c1982bbebb1cb1ac5f914e2a78417a  lists/C0
d455ada85cc5909ea3097aab68a167fb83efb4227edf7e55cf64b769967dbeac  lists/C2
69545e982c09b0ccbfceb7683e647cdb93900317bb59ddbb258a09ca8a2a843f  lists/D2
63dc21e60cb3614076cc2b947abdac3ac359b6af2b76642f58e0ed6a72774e63  lists/E1
e34241bcd49006f4a6dfe12ca800c691c8fa306b5afc4149772ed788e36b0848  lists/E2
c1a56ca4b6ba34223c76d2d44813cc87558be9d383311736245dfd3cbe0a4774  lists/E3

CXC4 blind; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled
