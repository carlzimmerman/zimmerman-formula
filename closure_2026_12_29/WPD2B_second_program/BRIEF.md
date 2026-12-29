# WPD2B brief: a second program, written blind

2026-12-29. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled.

You write your own program from this page alone. **Eight lists of motions are given, A to H. One is real, seven are made up, with different pulls. You are not told which is which, and you must treat all eight alike.** The key is locked; its sha256 is in `KEY_HASH.txt`.

**Do not open** anything else in this repository or in its `_external_data`, no git log, no memory files, no web. If you have seen a result about wide pairs of stars anywhere in what you were given at the start, say so in your report and go on. Only this folder and the data file below.

## The question

For each list: what is the strongest pull between the two stars, over Newton's, that the motions allow, **if hidden stars may do whatever they like?** And do they allow each of two given laws?

A hidden star does two things only: it adds mass (pull times m, m at least 1), and it gives the pair a kick of any size in any direction, not knowing the orbit. So for a pull g every mixture is allowed of made-up pairs with pull g or more, any kick (from 0 to about 3 times circular speed at least), any mix of orbit shapes (from round or even to longer than thermal) and strangers (unrelated stars, spread evenly over the finder's circle). All weights are at least 0 and free; nothing is told about them. The best fit gets worse as g grows; that gives a ceiling and no floor.

## Data: `_external_data/wpd2b/lists.npz` (path from the root of the repository)

772 pairs, all with Newton's pull near 0.06 a0. One row a pair, the same order in every list.

| column | meaning |
|---|---|
| s | separation on the sky, thousand au |
| d | distance, pc |
| M | mass of the two stars, suns |
| u | unit vector (east, north) from star to star; the direction across is (-u_north, u_east) |
| ca, cd, cx | stated variance of the difference of proper motion east, north, and their covariance, (mas/yr)^2 |
| eps | relative error of s (and of the distance) |
| pers | known motion from perspective, km/s (east, north), already taken off the lists; add it back before you apply the finder's limit |
| fin | the finder's limit on the difference of proper motion, mas/yr |
| A ... H | difference of motion of the two stars, km/s (east, north), each 772 x 2 |

km/s = 4.74047e-3 x d x (mas/yr). **Errors:** the true variance is 1.17 times the stated one. **The finder** keeps a pair if the size of its seen difference of proper motion, perspective added back, is under fin + 2 sigma, sigma being the stated error along that motion. All pairs in a list were kept, and are slower than 3.5 times circular, sqrt(G M / s) with the seen s.

## Physics to put in

- **Orbits:** bound pairs in steady state, seen at a random moment from a random side. Number of orbits of size a goes as a^-1.48 up to 5 thousand au, a^-1.83 from 5 to 15, a^-1.99 beyond, ending at 300, joined without a step. Shapes: number with eccentricity e goes as e^x; x = 0 even, x = 1 thermal; x from 0 to 3 and any mix. You need the orbits that are seen at the separation s of each pair.
- **Masses** scatter by 5 per cent from pair to pair.
- **Newton with pull times g:** all speeds times sqrt(g).
- **The two laws:** acceleration G M / r^2 times (1 + b x / (1 + x))^2 with x = y_e r^2 / r_M^2 and r_M = sqrt(G M / a0). Canonical: a0 = 9.36e-11 m/s^2, b = 0.1614, y_e = 1.4647. Alt: a0 = 1.13e-10, b = 0.1917, y_e = 1.1513. Work out orbits in this force yourself. Hidden stars, shapes and strangers are as free for the laws as for Newton.

## What to do

1. Write the program. Use both the size and the direction (radial or across) of the motion; how you cut or fit is yours.
2. **Before you run any list:** test it on your own made-up skies: Newton and both laws, with no, some (1 in 7) and many (1 in 3) hidden stars, 40 or more a kind. Set your lines from them: (a) the misfit of a law that is passed in fewer than 1 in 40 skies made with that same law; (b) the line of the ceiling, so that it lies under the true pull in at most 1 law sky in 20. Check both on fresh skies. Write the lines into `LINES.md` before you run a list.
3. Run all eight lists, once, with the same program. For each: the ceiling; the misfit of each law; a word for each law: REJECTED (misfit over line (a)) or ALLOWED. Rows for each list: true masses 3 and 6 per cent lower and higher; the outer slope 1.99 made 2.29 and 1.69.
4. If something in your own program is wrong afterwards, say what, mend it, and run all eight again. Keep both outputs.
5. Write `SECOND.md`: one table with the eight lists, what you did, how you tested it, what you doubt, and what you had seen beforehand. Do not guess which list is real.

Keep each command to about a minute: split and run side by side, at most 8 processes. Do not commit, push, or make a copy or worktree of the repository. Write only in this folder and in `_external_data/wpd2b/`. No home paths in files. Plain words, short.
