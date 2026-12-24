# FLUID-010, Calm layer at the onset of convection: DEAD
With the thickness the row names, heat needs at least 25 expansion times to cross the layer, whatever the spreading rate, so the layer cannot be held at onset.

**Chain.** Ra = g L^3/(nu chi), with the density contrast taken as 1, its largest value. Spreading rates nu = chi = c l, where l is the free path. The thickness is where expansion balances the pull: H^2 L = a0, so L = a0/H^2. At onset Ra = Ra_c. Writing a0 = q c H:
Ra = a0 L/c^2 x (L/l)^2 = (q L/l)^2.

**Where it breaks.** The time for heat to cross the layer is L^2/(c l). In units of 1/H it is q L/l, and that is exactly **sqrt(Ra_c)**. The free path has dropped out. Onset is a balance between spreading and turning over, so the layer must last at least one spreading time. It would need 26 to 58 expansion times, while its top edge is itself set by expansion. The row's quickest kill holds, for every choice. Unequal rates do not help: the product of the two times is then Ra_c/H^2. A smaller contrast makes it worse.
**Two further breaks.**
- On calm charge at rest the push cancels gravity, so calm charge has no weight with which to sink and turn over.
- "Limited by c" gives nu chi of at most c^2 L^2. That is a bound, q of at most sqrt(Ra_c), and not an equality.
**Repair.** A thinner layer would meet the time limit, but then its thickness is not set by expansion and rho_DE leaves the chain.

**Critical numbers**, from the full equations (two grids; free/free also by a sine series)

| pull | free/free | rigid/free | rigid/rigid |
|---|---|---|---|
| even | 657.5 | 1100.6 | 1707.8 |
| falling to zero at the top | 1308.5 | 2380.5 | 3389.9 |

The second row is the one the title asks for, with the top at the zero-force radius. The push's own stress is left out: at rest it only cancels the weight.

**kappa if onset is granted, canonical / alt.** With l = L, falling pull, rigid/free: q = 48.8 and kappa = 141 / 117. The other edges give 74 to 169 / 61 to 139. With rates c L/3 all fall by three. Also g L/c^2 = q^2 is then 650 or more, where the slow equations no longer hold.
**Second reading.** l is free: kappa = 1/2 (alt 0.41) asks l/L = 0.0035. Nothing in the row gives it.

**The large number.** Ra_c does come in, as its square root, but on the wrong side: it makes a0 far too large. Undoing it takes a chosen free path. So it comes in and is no help.

**What is left.** The row rests on the assumption that a layer as thick as a0/H^2 has had time to settle at onset.
Sources, from memory: Rayleigh-Benard equations and the values 657.5, 1100.6, 1707.8 (Chandrasekhar), which my program returns.
Adopts nothing. kappa = 1/2 FITTED; not theory closed.
