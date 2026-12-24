# GLOBAL-068, Quantised cloud held by the vacuum as its wall: DEAD

The chain uses the weak-pull law at the horizon, where the pull is always stronger than a0; with the whole law and the row's own edge condition only a0 = 0 is left.

**The idea.** A cloud of moving charge with one speed spread s, in the weak-pull law, has a fixed total mass. The vacuum's repulsion ends it at some radius R. Let the largest such cloud reach the horizon, and let it stand just where it loses its balance. Then a0 should follow.

**The chain** ([program](GLOBAL-068.py), [output](GLOBAL-068.out); H is H_L).
1. Balance: s^2 dln(rho)/dr = -sqrt(G M a0)/r + H^2 r. Without the vacuum this has an exact answer, rho = rho0/(1 + x^1.5)^3 with x = r/core, and the total mass is G M a0 = 81 s^4/4. The row is right there.
2. The edge is where pull and repulsion cancel. At R = c/H that gives G M a0 = c^4.
3. Edge density = the vacuum's repelling density, 2 rho_DE. Put together: **a0/(c H) = edge density / mean density**. So the number is only as good as the contrast between centre and edge.

**The row's own quickest kill does not work.** Without the vacuum the cloud keeps its balance at every contrast. With it, balance is lost at centre/edge = 60 if the speed spread is held fixed (found in two ways). That gives a0 = 0.51 c H, kappa = 1.48.

**What kills it**
1. **The pull is not weak.** At the edge the pull is c H. By step 3 a0 is always smaller than c H, for any contrast. So the weak-pull law is used where it does not hold, and the fixed mass goes with it.
2. **With the whole law nothing is left.** Now mean density/(2 rho_DE) = cH/(a0 + cH), which is below 1. But a cloud that thins outward has a mean density above its edge density. Both hold only for a0 = 0. This needs no program.
3. **The cloud is no slow gas.** Its speed spread is about 0.43 c in each direction. Pressure then has weight and the equations used are wrong by a large factor.
4. **Nothing holds it.** The vacuum is not a wall: at the edge the density is not zero, and charge that crosses it is carried off. Nothing says why the largest cloud should reach the horizon.

**Second readings give other numbers**

| reading | kappa at the loss of balance |
|---|---|
| weak pull, edge density 2 rho_DE, speed spread held | 1.48 |
| weak pull, edge density rho_DE | 0.74 |
| weak pull, energy held instead of speed spread (one program only) | no loss of balance found |
| whole law, edge density rho_DE, repulsion added to the pull | 1.42 |
| whole law, edge density rho_DE, repulsion inside the law | about 7 (read between steps) |

The 0.74 lies inside the window, but it comes from picking rho_DE over 2 rho_DE in a law that does not hold there; the whole law turns it into 1.42. In that last family the balance changes again at kappa 0.45 and 0.70. Those clouds (contrast 1,500 and 150,000) come after the first loss of balance, so they are not where a growing cloud would stop. Picking 0.45 from this list would be choosing.

**What carries the row:** that the largest cloud ends exactly at the horizon, with the weak-pull law still valid there. The second half is false for every contrast.

**How sure:** very sure of the DEAD (points 1 and 2 are two lines of algebra). The numbers in the table do not matter for it.

Adopts nothing. kappa = 1/2 FITTED; not theory closed.
