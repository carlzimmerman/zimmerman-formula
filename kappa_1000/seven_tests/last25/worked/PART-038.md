# PART-038, Cutoff that an anomaly forces on a gauge field: DEAD
Reaching the cutoff does not make the push saturate as the law asks: the only bend a healthy theory allows below its cutoff goes the other way, and the three-loop number drops out.

**The chain.**
- Bound: m >= g^3 L/(64 pi^3), so L <= 64 pi^3 m/g^3 (Preskill 1991; form seen in a web search summary of a later paper, not checked in the original). 64 pi^3 = (4 pi)^3 = 1984.4, one factor (16 pi^2)^(3/2) for the square root of three loops.
- Equality: m = g^3 L/(64 pi^3). An assumption: loops give at least about this mass, a bare mass may add to it.
- Vacuum energy: rho_DE c^2 = c_1 L^4. The premise does not give c_1.
- Push: for weak fields it is as strong as gravity, so g = m_c/(sqrt2 M), m_c the mass per charge. With E = a0 m_c/g one has E^2 = 2 M^2 a0^2 = a0^2/(4 pi G). That is the law's own unit of energy, so s = rho_DE c^2/E^2.
- Saturation: E^2/2 = L^4. Hence s = c_1/2.

**Quick kills.**
1. *Counting.* Unknowns g, m, L, but also c_1. In s the first three all vanish. What remains is c_1 alone, which nobody has worked out and no theory below L can.
2. *A constant.* The vacuum energy "arises at the cutoff" only as a guess of size. A constant is not forbidden by the anomaly.
3. *The bend (step 4).* Below the cutoff the field's own energy is L = E^2/2 + b E^4 + ..., with b > 0 whenever the theory above the cutoff is causal and unitary (Adams and others, hep-th/0602178, looked up). So flux d = E + 4 b E^3: the push grows **slower** than the flux. The law needs E = d/(1 - d), **faster**. At d = 0.20 the law asks for E/d = 1.2500; b > 0 (0.25 here, as an example) gives 0.9641. Also the law's first correction is of second power in d, and a smooth theory starts at the third.

At L itself the theory ends, so nothing there can be computed as "saturation". Step 4 is false where it can be tested and empty where it cannot.

**Repair tried.** Give up the shape and keep only the matching of scales. Then the chain runs, with c_1 free: kappa = 5.013/sqrt(c_1) canonical, 4.143/sqrt(c_1) alt. For one ordinary loop, c_1 = 1/(16 pi^2), it is 62.998 / 52.065. The window needs c_1 from 36.5 to 298.8, and 1/2 needs 100.5. This version is FREE, not a derivation.

**Second readings.** E^2 = L^4 instead of E^2/2: 3.545 / 2.930 at c_1 = 1. Saturation when the force g E reaches L^2: kappa = 3.545/(g sqrt(c_1)), where g is tiny (2.9e-19 for a charge of 1e9 eV), so kappa is about 1e19. Saturation at (m/g)^2: 64 pi^3 stays in, but kappa = 1/2 needs g = 27.300, far beyond any trust in loops. Four readings, four numbers.

**The range.** A charge no heavier than the cutoff has g = 6.5e-31 or less, and the carrier is then practically massless. The range is no obstacle.

**The large number.** 64 pi^3 fixes the carrier's mass. It cancels from kappa in the natural reading (three checks in the program: s = 0.5 each time at c_1 = 1).

**What carries the row.** That an effective theory's cutoff also caps its static flux in the law's way; positivity says the bend has the other sign.
