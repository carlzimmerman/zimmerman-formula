# GEOM-006, Deep-law energy meets its exponential limit: DEAD

The critical strength this route needs exists only for the weak-pull half of the law. With the whole law there is none, and granting it anyway gives kappa near 25, not 1/2.

**The idea.** Where pulls are weak, the law's energy goes with the cube of the pull. In three dimensions such an energy has a known sharp limit: it can just hold back something that grows like the logarithm of an average exponential. The clock rate is an exponential, exp(Phi/c^2), and it weighs the vacuum. If nature sits exactly at the limit, a0 is tied to rho_DE.

**The chain** (u = Phi/c^2, L = c/H_L; [program](GEOM-006.py), [output](GEOM-006.out)).
1. Energy of the pull: c^6/(12 pi G a0) x Int |grad u|^3.
2. Energy won from the vacuum: rho_DE c^2 V x ln< e^(u - mean u) >, V the volume.
3. The sharp constant is C = 1/(243 pi), and twice that if the region has a free border. Found from the row's 3 sqrt(4 pi), and again from the steepness of a sharp peak.
4. Critical: c^6/(12 pi G a0) = C rho_DE c^2 V.
5. With V = pi^2 L^3 (half a three-sphere) and a free border: a0 = (27/pi) c H_L, so **kappa = 24.9** canonical / 20.6 alt. This is the formula already written down in FLUID-069.

**Second readings of the same words.** The row leaves the border and the volume open ("Neumann or horizon condition").

| region | kappa, canonical / alt |
|---|---|
| half three-sphere, free border | 24.9 / 20.6 |
| the same, held fixed at the horizon | 49.8 / 41.2 |
| volume weighted by the clock (4 pi/3), free | 58.6 / 48.5 |
| the same, held fixed | 117 / 97 |

All put a0 far *above* c H_L. The number is large, but on the wrong side.

**A trap.** If the vacuum's weight went as exp(4 Phi/c^2) instead of exp(Phi/c^2), the first two lines would give 0.39 / 0.32 and 0.78 / 0.64, near the fitted value. That power belongs to a gravity that stretches space and time alike. That is not Einstein's gravity, and not this row, which says exp(Phi/c^2). Powers 2 and 3 give 3.1 and 0.92. This is choosing.

**Where the chain breaks.**
- **Step 2 is not in any action we have.** The vacuum enters as rho_DE x volume x average clock rate, not as the logarithm of it. The logarithm was put in so that a constant added to u drops out. In the calm-charge form the vacuum does not source the push at all.
- **The limit is about very sharp peaks, and there the law is another one.** At strong pull the energy goes with the square, not the cube. In the program, with a0 at its fitted value, the cubic energy alone stays safe, while the whole law falls without end as the peak sharpens. So for the whole law no strength is critical.
- **At the limit empty space is not at rest.** A smooth wave of the clock rate across the horizon lowers the energy at once, because the cubic cost is smaller than the quadratic gain. The best one tried has size 1.35: clocks would differ by factors, not by a millionth. So step 2 of the row ("still scale free") fails too.

**What carries the row:** that the vacuum enters through the logarithm of the average clock rate, exactly at the critical strength.

**How sure:** very sure of the numbers and of the missing limit in the whole law. Done by one worker, without an independent check.
