# LTF1, second program: choices, and what RULES.md does not name

Written from RULES.md alone. Seen by accident: the names (not the insides) of other files in this folder in a listing; short notes on earlier lanes stood in the writer's context at the start; none was opened, followed or used.

**Forces.** Expansion round the middle in real solid harmonics to l = 6 on 256 shells even in log r (0.27 to about 8,000 kpc, step 0.041), three point spline in log r, 16 x 32 angles. Bits enter at (r^2 + 0.3^2)^(1/2); this is the softening, used for gravity, push, wall and heights alike. The push is the exact derivative of the energy sum F on that grid, so energy is kept; F is taken less its part linear in the galaxy's field, which is the push that is there without the galaxy and is put in bit by bit. Beyond R = 3200 E is nil, the wall is not cut. Middle found again at every step (stars within 10 kpc; if none are left it coasts). Leapfrog, 0.5 million years. In a galaxy alone every cluster term is nil.

**Bodies.** NFW goes on beyond 1600 kpc. Mass shares of the loose and settled charge are those at the radius of the shell. Star speeds: Eddington with the softened pull and the density of the uncut sphere. Radii are drawn evenly in mass with a random place inside each equal step, directions at random; mean star velocity set to nil. Start at (R, 0, 0), moving along y.

**Meetings**, every 4 million years: heights, depths, held and D1 worked out once at the start; own meetings first, then the cluster's, then letting go. States and "at rest" are followed as they change; held, heights and the share of moving G bits are not. "Odds" are read as the odds that a bit takes part in a meeting, as either partner: bits are gone through in random order, each opens a meeting with 1 - exp(-k rho h/2), its partner is a random one of its 16 neighbours that has not met yet, and nobody meets twice in one interval. Together this gives 1 - exp(-k rho h) (C3a). rho = 15 masses in the sphere to the 16th neighbour (no bias for random places), 16 masses if that is nearer than 0.3 kpc.
- 3(c): the bit whose height falls more is picked first; if it may not join, the other is not tried.
- 4: "stay as they are" is read as the state; the velocities of both change by the pair rule.
- Hc of a bit has y2 without the wall, as the page writes it.
- Share of calm bits (for other galaxies) = (G + C)/N, over all the galaxy's bits wherever they are.
- "Nothing let go" in nomeet: the state is never changed; "held" is still reported.

**Held** starts from all bits; Hg uses all bits in G, held or not. Cap of 500 rounds.

**Set J.** Which bits carry a shape, their 32 neighbours (themselves shaped), volume (mass / rho of the meetings) and W are renewed every 4 million years and held between; so a bit gets or loses its shape up to 4 million years late. Weight (1 - d^2/s^2)^2, s = 1.2 x the distance of the 32nd at renewal; 1e-9 of the trace is added to the moment matrix. No shapes if 60 bits or fewer carry one. h is carried by h -> F^T h F, F = 1 - L dt + (L dt)^2/2, which keeps it positive. Guard: fresh shape beyond S^2 = 100, counted, its energy added. Energy lost when a bit passes 30 km/s or has a meeting is not in guard_E.
- **Unclear on the page:** S^2 also changes because the direction n from the middle turns as a bit moves. That slope is left out, because the page asks for the partner of the flow, pair by pair, with momentum kept. So the shape force can put a small twist and some work into a body that turns with worn shapes; C4a is made with n held.

**Output.** U0 = a0^2/(4 pi G) x integral of U(|T|) - U(|D_0|), without the wall; an extra key F0 has the wall in it. LTF1_TMAX (environment) shortens a run for tests; not set, it is 5. "sec" is wall time.

**Checks.** C1c compares with a grid of l = 10, 256 shells, 28 x 56 angles; its norm is rms push x rms move. C1e is the same as a plain ratio for moves whose work nearly cancels, and is kept as it falls. C3e cuts the cluster's random speed to a quarter in one of its two places so that every outcome is common, and judges the 3 per cent only on outcomes drawn at least 10,000 times. C5 uses stars without weight, so it tests the cluster's pull and the step, not a whole galaxy.
