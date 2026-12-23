**All three objections stand against my first system. For (1) I have a replacement for L that needs no length and no label. It does not repair P4; that needs one extra ingredient.**

Corrections to my first report:
- r_c = 5.88 sqrt(M/a) is right. My 5.4 was the weak-field limit, so my mass cap "aL^2/2900" should be aL^2/3456.
- "V/sigma above 2 to 3" was asserted, not calculated.
- I said only div u can separate early h from settled h. That was too strong; see "Switching" below.

**(1) One L: conceded. Replacement.**

Drop X^2/(2L^2). Put a constant energy density wherever X is non-zero:

  L_X = (1/K)[a^2 Psi(|grad X|/a) + beta a^2 1(X≠0)] + hX,

with X the minimiser of the integral of L_X (convex apart from the step). beta is a pure number, and nothing refers to a lump.

- Where X≠0, the equation is the original one with no mass term. P1 is therefore exact out to r_c, not merely good to (r/L)^2.
- X ends at a free surface where |grad X| has a fixed value E0, given by y^2/(1+y) - y + ln(1+y) = beta, with y = E0/a.
- For one round lump the surface is at R_f = eta r_c. Since D = M_h/r^2 = 0.156a at every rim, whatever M is, **eta is the same for all lumps**. For eta = 2, beta = 7.8e-4.
- The radial solution is a true minimum: dJ/dR = (4 pi R^2/K) a^2 [beta - p(R)], where p, the left side of the E0 equation, falls with R. It also beats X = 0.
- Beyond touching surfaces, the sum of the two single solutions solves the equations and the X force between lumps is exactly zero. P2 then holds from d = 2(r_c1 + r_c2): 4 r_c for equal lumps, 2.2 r_c of the larger for a mass ratio of 100.

I have not proved that the separated solution remains the global minimum close to touching.

**(2) Collision speed**

Depth scales as V^-4. Taking your two collisions at 1.5, and counting every collision as a loss, keeping 80% needs depth < 0.223:

  V > 1.5 (2/0.223)^(1/4) = **2.6 internal speeds.**

I also integrated the P1 profile at 0.2 r_c. The answer depends on what "internal time" means:

| Internal time | Depth at 1.5 | V needed |
|---|---|---|
| 2 pi r/v | 1.2 | 2.3 |
| r/v | 7.8 | 3.6 |

So P3 survives for "much faster" crossings, and fails below about 2.3 to 3.6.

There is a second weakness, which I missed. D can never exceed a. At 0.2 r_c one halo already has D = 0.56a, so two overlapping centres can demand more than a. X then has no finite solution there, and the centres repel without bound. Any single-X system with this law has this problem. My "small kick" estimate for P3 is therefore unproven for near-central passes.

**(3) Turning motion**

Collisions conserve angular momentum and remove shear, so the end state is slow, nearly rigid rotation. It is not a thin disc, because X supports h in every direction.

If the turning speed is a fraction s of the circular speed, balance is g - E = s^2 g. The restoring slope is (2/r) g^2/a, so

  dr/r = s^2 a/(2g).

At the rim g = 0.185a for every lump, giving dr/r = 0.7% for s = 0.05 and 2.7% for s = 0.1. If "a few per cent" means force rather than speed, 5% gives about 13%. This is a radial estimate; I did not test non-round modes.

**Switching of X**

*Between lumps:* no carried quantity is needed. The beta term does it, from an action.

*In the early medium:* beta does not help. Uniform h over a large enough region needs D > a, so X has no solution. P4 fails, and worse than with L.

A quantity carried by h can fix this. Let each parcel carry a charge s, replace hX by s h X, and set s = 0 early.
- With s fixed along each parcel, this follows from an action. The force is s grad X.
- Early h is then exactly pressureless, so P4 holds on all scales.
- The action alone cannot turn s on. A reversible law using density or spread fails for the reasons in my first report.

**The weakest extra ingredient I can find is one irreversible reaction:** when two uncharged parcels collide with non-zero relative speed, they become charged (s = 1). Smooth early flow has no crossing streams, so nothing converts. Collapse makes streams cross, and it converts. The rule is local and label-free. Charging a parcel costs energy -X, taken from relative motion, with the remainder going to R.

*Not shown:* that enough energy is available to charge all the h. -X at the centre is a few times v^2, comparable to the infall energy, so conversion could stall and leave P1 incomplete.

**Status of the revised system** (constants beta, kappa, c_R)

| Property | Status |
|---|---|
| P1 | Exact once h is fully charged and cold; full charging not shown |
| P2 | Holds from 2(r_c1 + r_c2) |
| P3 | Needs about 2.3 to 3.6 internal speeds; central passes open |
| P4 | Holds until streams first cross |
| P5 | Holds |
| P6 | Holds, with the reaction's energy booked to X and R |
| P7 | Not met |

**Weakest point:** the charging step, then central crossings.

**To refute me:** follow a cold round collapse with the reaction. If less than about 90% of h is charged by the time it settles, P1 fails.

RECOGNISED: yes, as before (galaxy dynamics: modified gravity versus dark matter).
