# LTF1: the law, the bodies and the runs, for an independent program

2026-12-29. This page alone is the law. Whoever writes the program opens nothing else about it: no other page, program, run or note of this repository, no memory notes, no git log. Units kpc, km/s, Msun. G = 4.30197e-6, a0 = 3490.54 (km/s)^2/kpc, 1 billion years = 1.022712 kpc/(km/s). kappa = 1/2 and 5.41 are FITTED, other numbers are set by hand. Cold dark energy, never a particle.

## 1. The bits

A galaxy of 8,000 star bits and N cold bits (all cold bits weigh the same) moves through a cluster that is held still. A cold bit is in one of three states: **G**, calm and settled in the galaxy; **C**, calm and settled in the cluster; **X**, broken. All start as G. Stars and X feel gravity only. Everything of the galaxy pulls on everything of the galaxy (softening 0.3), and the cluster pulls on all.

"The middle" is the mean place and velocity of the stars within 10 kpc of the last middle, repeated until it stands still. r, u: distance and speed against it. R: distance from the cluster's middle.

## 2. Push and wall

D0 = 0.0740741, eps = 0.003, b = 0.0752.
- E(D) = 0 for D up to D0; above, the smaller of (D - D0)/eps and the positive root of D = E/(1+E) + eps E. U(D) is the integral of E from 0.
- S = t^2 (3 - 2t), t = 2D/D0 - 1 cut to 0..1. So b S'(D) = 12 b t (1 - t)/D0.
- A field D_x = grad(phi_x)/a0, Laplace phi_x = 4 pi G rho_x. D_0: the cluster's loose charge. D_g: the bits in G. D_c: the cluster's own settled charge and the bits in C.
- Energy: F = a0^2/(4 pi G) times the integral of U(|D_0 + D_k|) - U(|D_0|) - b S(|D_k|), summed over k = g, c.
- **A bit settled in k is accelerated by grad(y_k),** Laplace y_k = a0 div{ E(|T|) T/|T| - b S'(|D_k|) D_k/|D_k| }, T = D_0 + D_k. That is the exact slope of F. In round bodies: a0 [E - b S'] outward. The part that is there without the galaxy is round about the cluster's middle and can be put in by itself (a0 E(D_0) on G; a0 [E(D_0 + D_c,cluster) - b S'(D_c,cluster)] on C, outward from the cluster's middle, E taken as nil beyond R = 3200); then only what the galaxy adds has to be solved for.

**Heights, on spheres.** D1(r) = G M_G(<r)/(r^2 a0), M_G the bits in G. Hg(r) = integral from r outward of a0 [E(D1) - b S'(D1)]. Depth of push yg(r): the same without the wall. For the cluster: Hc = [the same integral from R outward with E(D_0 + D_c,cluster) and the wall of D_c,cluster] + y2(r), and yc = [that integral without the wall, called yl(R)] + y2(r), y2 the depth of push of the bits in C on spheres round the galaxy's middle.

## 3. At rest, held, let go

- **At rest** in the galaxy: u at or below a sixth of (G M(<r)/r)^(1/2), M all bits of the galaxy of every kind. In the cluster: speed at or below a sixth of the cluster's round speed at R. Otherwise it "moves".
- **Held by the galaxy:** bound to its middle by the pull of all that it holds itself. Start with all bits, stars too. Work out the potential on spheres from those counted as held; take away each with u^2/2 + phi + h >= 0, h = Hg for bits in G and 0 for all else; repeat until nothing changes.
- **Who may join what.** Only a bit that the galaxy holds may join the galaxy. Only a bit that it does not hold may join the cluster.
- **Let go.** A bit in G that the galaxy does not hold becomes X as soon as it is where D1 < D0/2 and |Hg| < 1. Looked at each time the meetings are done.

## 4. Meetings

Every 4 million years or oftener. In a time h a cold bit meets with the odds 1 - exp(-k rho h), k = 2.0889e-5 (kpc^2/Msun km/s), whatever the speed: once with rho the density of the galaxy's own cold bits there, all states (from about 16 neighbours, never finer than 0.3 kpc; the partner is one of them at random), and once with rho the cluster's cold charge there. w is the speed against the partner. A pair has w^2/4 for each unit of one bit's mass to pay with. The pair's mean velocity stays, w keeps its direction and becomes w'. "Nothing" means no change at all.

**Two bits of the galaxy:**
1. X and X: nothing.
2. X and calm in halo k: nothing if w >= 375 or if the X may not join k. Else w'^2 = (0.85 w)^2 - 4 max(H_k, 0), H_k at the X's place, and the X settles in k. If that is below zero: nothing.
3. Both calm, w < 750. (a) In different halos and one or both at rest in their own: nothing. (b) **Set P only:** nothing if w^2 < 0.2 x the mean of the two depths of push, each in its own halo. (c) Else w' = 0.85 w; if they are in different halos, the one whose height falls more by going over to the other's halo goes over, if it falls and it may join.
4. Both calm, w >= 750. Those at rest stay as they are; if both rest, nothing. Cost: the sum of max(-H, 0) over those that move, H in their own halo. If w^2/4 < cost: nothing. Else those that move become X and w'^2 = w^2 - 4 cost.

**A bit and the cluster's charge.** The partner is drawn: its kind by the shares of section 5, its velocity from a Gaussian with the cluster's random speed at R (1.25 times that if loose). It is not changed; the bit takes its half of the change of w.

5. Bit X. Partner loose or C, w < 375: with a C it can only join the cluster, with a loose one the halo it may join; pays as in 2; else nothing. Any other partner: nothing.
6. Bit calm, partner X: w' = 0.85 w if w < 375, else nothing.
7. Both calm, w < 750. A touch, w' = 0.85 w, happens if the partner is loose, or if both are C, or if both move; else nothing. **Set P only:** nothing if w^2 < 0.2 x the mean of the bit's depth of push and the partner's (yl(R) if loose or C; the bit's own if in another galaxy). After a touch of a G with a C the G goes over to the cluster if Hc < Hg and it may join.
8. Both calm, w >= 750, the bit moves: cost max(-H, 0) for the bit, and for the partner nil if it is loose or at rest, the same as the bit's if it is in another galaxy and moves, and more than can be paid if it is a C that moves. If w^2/4 < cost: nothing. Else the bit becomes X, w'^2 = w^2 - 4 cost. A bit at rest: nothing.

A loose partner always moves; a C moves if its drawn speed is above a sixth of the round speed at R; one in another galaxy moves with odds equal to the share of this galaxy's G bits that move at that time.

## 5. The bodies

**Cluster.** 5e14 Msun inside 1600 kpc, NFW, concentration 5, everything with that profile, 6/7 of it cold. Random speed one way: isotropic, from the pull (Jeans). Of its cold charge, straight between the radii and constant outside them:
- loose, at R = 50, 150, 250, 400, 600, 720, 960, 1360, 2000: 0, 0.0015, 0.0126, 0.0534, 0.2683, then for set P 0.297, 0.371, 0.440, 0.611, for set J 0.275, 0.347, 0.463, 0.605;
- settled (C), at R = 50, 150, 250, 400, 600, 720: 0.388, 0.2962, 0.0861, 0.0657, 0.0566, 0;
- in other galaxies: 0.18 x the share of this galaxy's cold bits that is calm at that moment (counts in meetings only);
- the rest broken.

**Galaxies.** Stars: Hernquist sphere cut at 60 a, a = Re/1.8153. "3e10": 3e10 Msun, Re = 3. "1e11": 1e11 Msun, Re = 5. Star speeds from Eddington's formula in the pull of stars and cold charge. Cold charge at rest, no speed, on the law: with g the pull of the stars over a0, D from E - D = g and D = max(D0, E/(1+E)) + eps E, so M_cold(<r) = D a0 r^2/G, out to where g falls to E1 - D(E1), E1 = D0/(1 - D0).

**Orbits.** alone (no cluster); round500; o1500_300 and o1000_150: start at the outer radius, sideways, with the speed that leads to the inner one. 5 billion years.

## 6. Set J: a cold part that remembers its shape

Set J has no 3(b) and no limit in 7. Instead: every bit in G with u at or below 30 km/s carries the metric h of its shape. h = 1 when set. The flow carries it: dh/dt = -(L^T h + h L), L_ij = dv_i/dx_j, from the neighbours that carry a shape. A bit has a shape energy (volume of the bit) x W x S^2, W = a0^2/(4 pi G) U(D1) at its place and, with n the direction from the middle, H the part of h across n, k the part between n and across, q = k H^-1 k:

    S^2 = [(tr H)^2 - 4 det H]/(8 det H) + q/[2 (h_nn - q)]

The force is the exact partner of the flow: what the energy loses is what the bits gain, pair by pair, so momentum is kept. (Slopes of the volume and of W are left out.) At the start all shapes are fresh. A bit above 30 km/s has none and gets a fresh one when it is slow again. A meeting that changes something with w > 30 km/s sets the shape of the bits in it afresh; slower ones leave it. The law has no upper limit to S^2. If the program needs a guard (say a fresh shape beyond S^2 = 100), it counts how often it acts and **adds up the shape energy it throws away.**

## 7. Reading and output

    python3 -B second.py SET GAL ORB N DRAW OUT.json [nomeet]        SET P or J; ORB alone, round500, o1500_300, o1000_150

DRAW is the seed of everything random. "nomeet": no meetings, nothing let go, no shapes; every bit stays G. Every 0.1 billion years from 0 to 5, around the middle, inside 4/3 Re, 10, 30, 100 and 300 kpc: masses. OUT.json, written only at the end: {"set","gal","orb","N","draw","nomeet","sec","U0": push part of F at the start, "out": [{"t", "all": [5 masses], "stars": [5], "G": [5], "C": [5], "X": [5], "share": [G, C, X], "rest": share of G at rest, "held": share of G held, "guard_n", "guard_E": both added up since the start}, ...]}.

## 8. The program's own checks, before it is handed over

- C1. Acceleration of bits in G and in C against the numerical slope of F and of gravity, the galaxy at R = 500, some bits in C: 1 per cent or better, and said how it was reached.
- C2. Held: 100,000 bits with a known potential, set 3 per cent under and over the speed of escape: 99 per cent told right. A clump that flies past at 1,000 km/s is not held.
- C3. Rates and outcomes of meetings, own and with the cluster, against directly drawn numbers: 3 per cent. Motion, height and lost warmth together kept in healing and breaking; momentum kept in own meetings.
- C4. Set J: force against the slope of the shape energy, 1e-3; momentum; a body that turns as a whole gains no shape energy.
- C5. The orbits reach their inner radii within 1 per cent.
- C6. Half the step and twice the bits, a short run each: the inner mass moves by less than 0.01.

**What the program does that this page does not say goes into PLAN.md.** Speed: 88,000 bits for 5 billion years in 40 minutes or less on one core, ten runs side by side on this Mac.

Termination line: LTF1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
