# HALO: **FAILS AT A1 on canonical, FAILS AT A1 on alt**, for both written actions: each stops the growth of structure at redshift 3. No written action that carries the halos was found

2026-12-22. Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* stay FITTED; footings never pooled. Cold dark energy, never a particle. Not blind (`../board/HALO.md`): signs and sizes were seen on paper before the program. Not reviewed. **All sizes are estimates, no simulation and no data fit.** Families tried: `FAMILIES.md`. Numbers: `halo_numbers.py`, `.out`; wrong twin `halo_mutate_numbers.out`, exit 1.

## In plain words

In every family on record a field with a long reach holds the halo up, and that same field slows a neighbour's fall. So I tried two cold media that hold themselves up on the spot. Both can be written, and both have the law's halo as a solution. Both fail for the same reason: **the outskirts of a galaxy today are as thin as the cosmic web was at redshift 3.** A medium that knows only what is around it now, and is stiff enough to hold those outskirts, was also stiff in the web, and nothing small could grow. A switch in time put in by hand would lift this. Then each has a second failure that no switch touches.

## Attempt 1, CONTACT: a cold flow held up by the unevenness of its own density

    L = -|grad phi|^2/(8 pi G) - (rho_b + rho) phi - rho (d_t chi + |grad chi|^2/2) - E(rho, w),   w = |grad rho|
    E = (16 pi G rho^4/w^2) (ln y + c) + B (w/rho)^2,   y = 8 pi G rho^2/(a0 w)

Equations: del^2 phi = 4 pi G (rho_b + rho); rho is conserved and flows with v = grad chi; dv/dt = -grad[phi + E_rho - div(E_w grad rho/w)]. Gravity and light are Einstein's. Weak field, and only where the pull is well below a0. The part at strong pull was not written.
- **The law's halo rests.** On rho = v^2/(4 pi G r^2) one has y = v^2/(a0 r), and phi + E_rho - div(...) is constant. By hand, and by finite differences to 5e-8.
- **Without B it runs away** on short waves (second derivative of E in w negative below y about 0.7). B cures that and leaves the rest state alone. For halos of 50 to 300 km/s followed to 300 kpc, B must be at least 0.115 / 0.127 (300 km/s)^4/G. c = -1/2 throughout.
- Free: c, B. By hand: the shape of E and a0.

**A1, early times: FAILS.** At 300 kpc a halo of 170 km/s has 2.8 times the mean cold density of redshift 3. There, in gas three times the mean, at 5 per Mpc comoving, stiffness beats gravity **3.1e4 / 3.4e4** times. Growth stops above 0.38 / 0.37 per Mpc. The forest shows structure far beyond that (OPR7 asks for 200).
- E may be switched off where the density is smoother than any halo. It cannot be switched off at steeper slopes and the same density: a healthy E keeps rising there.
- Halos that end near 50 kpc escape. Then the outer mass that lensing asks for is missing, as in CLF5.

**A1, pairs: also bad, order of size only.** With overlapping halos at rest, the contact force from B alone is 12 pi B, about 56 / 62 times their gravity at 150 km/s. By hand, not a solution for a pair.
**A2, A3: not graded** (stopped at the first failure).

**Second failure, free of any switch.** The resting halo exists for **every** speed v, with no ordinary matter at all. Nothing ties v to M_b, so v^4 = G M a0 is allowed, not enforced. Contact does not tell the outskirts what sits in the centre; only a field with a flux does.

## Attempt 2, READS THE BARYONS: pressure that depends on the pull D of ordinary matter

The same flow with E(rho, D), and + lambda (div D - 4 pi G rho_b)/(4 pi G) in L. Now dE/drho = C(v^2) + v^2 ln y, with v^2 = a0 D/(4 pi G rho) and y = sqrt(D/a0) (weak pull). This ties v to M_b. Free: one function C. Health asks c_s^2 = -v^2 (C' + ln y) >= 0; the softest choice healthy up to y = 1 is C' = 0, used below.

**A1, early times: FAILS.** Stiffness over gravity, where above 1 growth stops:

| redshift, k (per Mpc comoving), contrast | canonical | alt |
|---|---|---|
| 3, 5, 1.0 | 363 | 449 |
| 3, 5, 0.1 | 47 | 58 |
| 3, 1, 0.3 | 21 | 26 |
| 2, 0.2, 0.2 | 4.5 | 5.6 |

The first row is the state of a halo of 163 / 180 km/s at 479 / 527 kpc. If the law's halo is asked for only to 300 kpc, gas three times the mean still has about 75 / 90 (scaled by hand from the first row).
**A1 pairs, A2, A3: not graded.**

**Second failure, free of any switch.** What reads D pushes on what makes D. The force on stars and gas obeys

    d(force)/d ln rho at fixed D = a0 (1/2 - c_s^2/v^2)

an identity of mixed derivatives (checked to 1e-11). Two galaxies of 1e8 and 1e11 Msun at the same pull of ordinary matter would then differ by 6.2 a0 at y = 0.1: **62 times the pull itself**; 8 times at y = 0.3. In units of a0 this holds on both footings. No C removes it: over y 0.1 to 0.6 the slope reaches at least 0.9 a0 somewhere. Rotation curves agree to about 0.06 dex.

## Values tried

Attempt 1: coefficient 16 pi (forced by the rest state), c = -1/2, one form of B, reach 300 and 50 kpc (the second by argument only). Attempt 2: C' = 0, and the bound over all C. No third attempt. No value of kappa was tried or comes out.

## kappa, 5.41, L*

All free. a0 enters both actions by hand as the scale of y; any a0 works as well. 5.41 is the amount of cold charge, a starting value. L* does not occur; the action's own stiffness length was not joined.

## What this leaves

- **A wall for media of this kind:** if the stiffness is a fixed function of density, its slope or a pull, and carries the law's halo to 300 kpc, the web at redshift 3 feels it. Shown for these two actions, not for all. HSX3 met a relative of it for stiffness rising with density.
- **HELD THERE IS HELD** (NOGO took it up): a push per unit charge that depends on place only, and holds A's halo at distance d, also holds B's charge there.
- What escapes both: cold matter in many crossing streams. That is an ordinary halo. It passes pairs and early times as such, but nothing in it enforces the law. Not worked here.
- **CLR1 section 5(a) is not met.** No reopening. The softening clock (strained) and KWH1's halo with a gap (not in) are untouched by this page.

## What is not shown

- That every stabiliser in place of B stops the forest. I used one; a milder one may exist.
- Stability of the halos at long waves; the strong-pull part; a covariant form; formation.
- The growth numbers compare two rates at one moment. No growth equation was run, no forest data read. The margins are large enough that this should not turn the words.
- The walls of section 4 are for a kappa route. Met in part: 2, no kappa claimed. Not tested: planets, own motion, strong pull.

## Nearest rows

WV1 (wave's own quantum pressure, STRUCTURE FAILS), HSX3, OFC1 T4 (function of rate and pull), NWT9 and SYN11 (law reads ordinary matter only), JSS1. I found no lane with attempt 1's energy in the closure folders of October to December, by a word search only. No claim that it is new elsewhere.

KTN1 HALO; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
