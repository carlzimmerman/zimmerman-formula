# FLUID-042, Negative bulk friction of a horizon: DEAD

The negative friction is not what makes a horizon unstable, and the calm charge's own answer to a small stretch has neither friction nor a0 in it, so there is no crossing to sit at.

**The idea.** The surface of a horizon can be described as a fluid. Its bulk friction (resistance to being stretched) comes out negative, -c^3/(16 pi G). The row sets the calm charge's positive friction against it and lets nature sit where the two cancel.

**The chain** (c = G = 1; q is the horizon's rate of stretch, k its surface gravity, z its bulk friction).
1. The fluid has energy -q/(8 pi) and pressure k/(8 pi) per area. Its energy equation gives

       dq/dt = k q - q^2 - 8 pi z q^2

   With z = -1/(16 pi) this is Raychaudhuri's equation, as it must be.
2. Now add the calm charge's friction to z and look for the edge of stability.

**Where it fails**
- **Step 2 has no edge.** For a small stretch only k q counts. Friction comes in with q^2. The stretch grows at the rate k whether the sum of frictions is negative, zero or positive (by algebra and by following a small start; [program](FLUID-042.py), [output](FLUID-042.out)). The instability comes from the *pressure*. That a condition in the future tames it is true, but that also has nothing to do with z.
- **A horizon at rest does not stretch**, q = 0. Friction of either sign then does nothing.
- **The calm charge has no such friction.** The row asks for form B's answer to a small push. The energy of the push is W = 2 pi G P^2 + (16 pi^2 G^2/(3 a0)) P^3 + ... At first order a0 is absent. The answer is also that of a spring: it comes from an energy, so nothing is lost. An even stretch makes no flux at all, so even this answer is zero. In the newer calm-charge form there is a second source of loss, meetings between streams. In an even stretch, bits at one place have no speed against each other, so they do not meet; and the meeting rate has its own constant, not a0.
- **The units do not match.** The horizon's friction is per area, the charge's per volume. A depth L has to be chosen to compare them.

**Numbers, if the friction is put in by hand** (b a0 c/(4 pi G) per volume, over a depth L): b a0 L = c^2/4.

| friction | depth c/H | depth c/(3H) |
|---|---|---|
| a0 c/G (the row's words) | kappa 0.06 / 0.05 | 0.17 / 0.14 |
| a0 c/(4 pi G) | 0.72 / 0.60 | 2.2 / 1.8 |
| a0 c/(8 pi G) | 1.45 / 1.20 | 4.3 / 3.6 |
| a0 c/(16 pi G) | 2.9 / 2.4 | 8.7 / 7.2 |

(canonical / alt.) With the push's own length, L = c^2/a0, a0 drops out. The value 0.72 comes from picking both the 4 pi and the depth. It also carries no new large number: the 16 pi of the horizon is met by a 4 pi put in by hand.

**What carries the row:** that calm charge has a bulk friction of order a0 c/G. The theory gives zero.
