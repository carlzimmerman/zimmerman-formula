# LBL2B: blind second program for "do two halos that fall on each other end as one halo on the law?"

Frozen before any line of the program is written. Changes after the stamp go to DEPARTURES.md.

## 0. What I have and have not seen

Written from the law as handed to me in one message. I have opened nothing in the repository except this folder.
By accident (the header of my session printed the five latest commit subjects without my asking) I have seen, of the first program:
- that by its own later page "the smaller kind in the two falls at 1e10 was down to 0.1 and 0.2 per cent of the calm bits at 0.7 billion years", and that whether any fall is on the law was not known then;
- that it has eight later falls without a vote (the sixth of the rule put to a third and to a twelfth, another draw, falls that pass each other at a distance);
- that its P, H and depth off the fields agree with sums over shells to 1.5, 4 and 7 per cent;
- its lines (0.10 dex at ten radii, 0.05 or less of the smaller kind, 5 per cent in energy), which are the lines of my own brief.
So for the question "one label at 1e10?" I am NOT fully blind. For "on the law?", for 1e11, and for the sabotage I am. None of the readings below was chosen because of what I saw; the reason for each is given beside it.

## 1. The question

Two galaxies, each with a halo of a cold field that carries a label, fall on each other head on. Do they end as ONE halo (one label) whose whole pull follows the known law, when a bit's halo is read off the fields at its place?

## 2. The law of forces, as I read it

Units kpc, km/s, Msun. G = 4.30197e-6, a0 = 3490.54, 1 billion years = 1.022712 kpc/(km/s). D0 = 0.0740741, eps = 0.003, b = 0.0752, E1 = D0/(1 - D0) = 0.08.

- E(D): 0 up to D0; (D - D0)/eps up to D1 = D0 + eps E1, where it meets the root of D = E/(1+E) + eps E; that root above D1. U = integral of E. S = t^2(3 - 2t), t = 2D/D0 - 1 cut to 0..1.
- F_k = a0^2/(4 pi G) times the integral of U(D_k) - b S(D_k). Its exact slope per mass of a bit is the force: + grad y_k, Laplace y_k = div{a0 [E - b S'] n_k}.
- SIGN OF H (the brief contradicts itself here). It calls H_k a potential energy per mass, and "-y up to sign", but writes for a round halo "H = - integral from r outward of a0 [E - b S'] dr". A force a0 [E - b S'] outward belongs to the potential energy H(r) = + integral from r outward of a0 [E - b S'] dr = -y(r), the opposite sign. I TAKE H_k = -y_k, the true potential energy: only then is the force minus the slope of H, only then does a bit at rest in its own halo count as held, and only then is "what is set free" in rule 5, and the cost in rules 6 and 7, the true change of F_1 + F_2, so that the energy line can hold. In a halo on the law this H is negative everywhere inside (the wall's share, near 0.8 R a0, outweighs the push's, near 0.3 R a0), which fits the words "negative where the push has depth".
- Y_k = + integral from r outward of a0 E dr (push alone), positive.
- Stars and broken bits feel gravity only. Calm bits of k feel gravity of everything, and H_k.

## 3. Read off the fields at the place of a bit

- P_k = -phi_k from the calm bits of k alone, zero far away.
- Frame u_k at a place = sum over the calm bits of k of m Y_k v / d over the sum of m Y_k / d, with d = sqrt(distance^2 + 0.3^2), the bit itself left out. Silent case: if Y_k is zero for every bit of k (no push field left), weights m/d.
- Middle of halo k (silent): the place on the axis where P_k is deepest. v_k^2 = r_k a0 E(D_k).
- "Place of a bit": each bit of a touching pair is read at its own place.

## 4. The law of touches, as I read it

- Touch step h = 2 million years (finer if the known answers ask for it). Neighbours in three dimensions: the 16 nearest cold bits. rho = 16 m / (4/3 pi r16^3), r16 never under 0.3 kpc.
- Pairs (silent): the cold bits are called in a random order; a bit not yet taken takes at random one of its 16 nearest that is not yet taken; the pair touches with the odds 1 - exp(-k rho h), rho the mean of the two. So each bit touches at the rate k rho, and at most once in a step.
- Fields are read at the start of the touch step and held through it; labels change at once.
- "At rest" and "open" are read with the speeds before the touch. "Holds" in rules 5 and 6 is read with the speeds after the slowing (the brief: "and then").
- Rule 5: "the place is open" for the touch only if it is open at the places of both bits; for a bit's own right to go over, its own place counts. |u_1 - u_2| <= min(v_1, v_2)/6, so a place where either halo has no push is never open unless both frames agree exactly.
- Of the bits that may go over, the one with the larger fall H_own - H_other goes, if the fall is 1 (km/s)^2 or more. If none has such a fall, a bit that may, whose two heights agree within 1 (km/s)^2 and whose P_other is deeper than its P_own, goes (of two such, the one with the larger difference).
- The heat of a bit that goes over = m (H_own - H_other) at its place, by the letter. Beside it I book the exact change of F_1 + F_2 as a check.
- Rule 6 comes after rule 5 in the same touch, only in touches between different labels that were not blocked. The bit's leaving changes the energy by -m H_own; that is paid from, or added to, the heat; if the heat is short it is booked all the same and the debt is printed.
- Rule 7 holds for two calm bits whatever their labels; the "at rest" shield of rule 5 is not read into it.
- Rule 8 holds for a broken bit with a calm one or with a broken one. Stars do not touch.

## 5. The bodies

- Stars (silent: a Hernquist sphere has no end): cut at the edge of the cold charge, all of M inside, the scale chosen so that half of M lies within the given half-mass radius. Then the edge is R = sqrt(G M/(a0 (E1 - D1))), exactly: 32.9 kpc for 5e9, 46.6 for 1e10, 147 for 1e11.
- Speeds: isotropic, from Eddington's formula in the whole pull of stars and cold bits, each star at its own radius.
- Cold bits: one mass for all, at rest, one bit per equal step of M_cold(<r) = D a0 r^2/G, angles from an even (golden ratio) sequence turned at random.
- Cold mass = 13.07 M. In the pair 4,000 cold and 2,000 star bits, shared in proportion to mass (2,000/2,000 or 600/3,400; stars 1,000/1,000 or 300/1,700).
- Start: middles R_1 + R_2 apart on the axis, closing at sqrt(2 G (all mass)/(R_1 + R_2)), centre of mass at rest.

## 6. Method: a grid in (R, z), not cubes

A head-on fall is the same all round its axis, so all fields are solved on a grid in (R, z), averaged round the axis. Bits keep their full places and speeds in three dimensions.
- Fields are quadratic splines on an uneven grid (even and fine where the bodies move, growing outward to a few thousand kpc, where the field is set to zero and the small offset corrected). Gravity is the exact solution of the weak (Galerkin) form of Poisson's equation, by splitting into the two directions.
- F_k is the sum of U - b S over four points in each cell. H_k is the exact slope of that sum. So the force on every bit is the exact slope of one discrete energy.
- Softening: a bit is spread over a spline cloud of about one cell (near 0.3 kpc for cells of 0.5 kpc).
- Leapfrog steps of 0.5 to 1 million years.
- Cell size, steps, and, only if the lone galaxy is too noisy, a wider cloud for the cold bits, are set on the lone galaxy alone, before any fall, and written down.
Program in C, graders in Python.

## 7. Known answers, before any fall that counts

K1. A lone galaxy of 1e10 (4,000 cold and 2,000 star bits, touches on) for 2 billion years: at each of the ten radii |miss| <= 0.05 dex in the mean of every window of 0.2 billion years; energy strays under 1 per cent of the binding.
K2. Force = slope: displaced bits of every kind in a two-halo state, central differences; median relative difference under 1e-4, worst under 1e-2.
K3. In a round halo on the law P, H, Y, D, the frame against one-dimensional sums at 48 places from 1 kpc to 1.2 R: within 3 per cent (H and Y: of their largest value; frame: of the speed put in).
K4. Momentum kept in touches to 1e-12 of the summed size; energy of each touch equal to what is booked.
K5. Gravity of a round body against the closed formula, within 1 per cent from 1 kpc outward.
K6. The count of touches against the sum of the odds, within four standard deviations.

## 8. The falls, the reading, the lines

Runs in this order: 1e10 equal halves; 1e10 with 0.15; sabotage (1e10 equal halves, a bit never goes over); 1e11 equal halves; 1e11 with 0.15. 4 billion years each. Draw number 1 counts. More draws, a finer grid, a shorter step and other readings of the silent places are information only.

Reading. R = edge for the whole mass M (46.6 kpc; 147 kpc). Ten radii from 2 kpc to R/2, even in the logarithm. Middle = middle of the stars by a shrinking ball on all star bits. Round mean of the whole pull = G (all mass inside r)/r^2 (Gauss). Law = E(g_N), g_N = G (star mass inside r)/(r^2 a0), since D_total = g_N + D = E. Miss = log10(whole pull / law), mean over all snapshots (every 20 million years) from 3 to 4 billion years.

Lines:
- ON THE LAW: |miss| <= 0.10 dex at each of the ten radii.
- ONE LABEL: the smaller kind has 0.05 or less of all calm bits at 4 billion years.
- READING VALID: motion + gravity + F_1 + F_2 + booked heat strays by less than 5 per cent of the binding at every snapshot. Binding (silent) = size of motion + gravity + F_1 + F_2 at the start. The stray over the size of the gravity alone is printed beside it.
- SABOTAGE: must keep two labels (smaller kind above 0.05, in fact near one half less what is broken).
- "Fell below 0.05": the first snapshot after which it stays below.
A fall PASSES if it is on the law AND has one label AND its reading is valid. No fall is re-run to change its word.

## 9. My odds, before the program exists

| fall | one label | on the law |
|---|---|---|
| 1e10 equal halves | 0.90 (not blind) | 0.75 |
| 1e10 with 0.15 | 0.90 (not blind) | 0.80 |
| sabotage keeps two labels | 0.98 | on the law 0.10 |
| 1e11 equal halves | 0.60 | 0.50 |
| 1e11 with 0.15 | 0.60 | 0.60 |

Why: a bigger halo has a deeper wall, so the bigger of two halos that lie in one place wins bits and the gain feeds itself. At 1e11 touches are about three times rarer and the fall about 1.8 times slower. What could stop the last bits of the smaller kind: once the smaller halo has no push field, no place is open, and every touch with a bit at rest in the larger halo is blocked by rule 5.

information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED
