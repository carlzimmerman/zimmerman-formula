# GEOM-047, Steady wind that changes curvature by a sixteenth: DEAD

The curvature is real, but paths in this wind do not bend at all, so there is no pull to read off; and the wind's strength is left free.

**The idea.** A swimmer in a steady current has quickest paths that are the "straight lines" of another geometry. Expanding space acts as a current that blows outward from any point. Such a current lowers one kind of curvature (flag curvature) by s^2/16, where s is the rate of stretch. The row hoped that this would show up as a pull a0.

**The chain** (own speed of the swimmer u, wind W = H x, flat space).
1. The quickest-path length F is given by |y/F - W| = u. This is a Randers geometry.
2. The s of the theorem measures how fast squared lengths stretch, so s = 2H, not H. The flag curvature is then -(2H)^2/16 = **-H^2/4** (for u = 1). Two ways of calculating it agree at four places ([program](GEOM-047.py), [output](GEOM-047.out)).
3. The paths can be written down: dx/dt = H x + u, with u fixed in size *and direction*.

**Where it fails**
- **No bending.** From step 3, the change of velocity is H times the velocity itself. It points along the path. So every path is a straight line, everywhere, not only at the centre as the row's own kill feared. Following the quickest paths by the general steering rule gives straight lines to 1 part in 10^14. The curvature shows only in how paths spread and in the time they take.
- **Nothing is tied.** By the published theorem (quoted from memory, only its flat case was checked here) a wind with uniform stretch and constant flag curvature needs flat space, and in flat space *any* H will do. Step 2 of the row gives no condition.
- **The theory is not asked.** Evenly spread calm charge has no flux and feels no push. Its drift is free fall. H fixes the vacuum energy, but a0 is nowhere in the chain; it is put in by the word "appears as".

**Numbers, if something is read as a0 anyway** (u = c; canonical / alt)

| reading | a0/(c H) | kappa |
|---|---|---|
| bending | 0 | 0 |
| speeding up along the path where wind = own speed: in, across, out | 0, 1.41, 2 | 0, 4.1, 5.8 / 0, 3.4, 4.8 |
| c^2 times root of curvature, s = 2H | 1/2 | 1.45 / 1.20 |
| the same with s = H | 1/4 | 0.72 / 0.60 |
| s^2 r/16, s = 2H, at the horizon r = c/H | 1/4 | 0.72 / 0.60 |
| c H/16 | 1/16 | 0.18 / 0.15 |

Two readings fall inside the window. One takes the wrong s, the other a distance put in by hand, and neither is an acceleration of any path. The row's own reading (the pull where wind and own speed are equal, second line) also grows with u, and the signal speed of calm charge is not fixed by anything here.

**The sixteen is not a large number from nature.** It comes from how s is defined. In terms of H it is a 4, and after the root a 2.

**What carries the row:** that curvature of this geometry means a sideways pull on a path. Here it does not.
