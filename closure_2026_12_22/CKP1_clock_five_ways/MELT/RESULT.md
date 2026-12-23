**Canonical: FAILS AT F1. Alt: FAILS AT F1.** One wave field cannot make stirred charge stop pushing and stay healthy: the push costs energy, stirring brings far too little to pay for switching it off, and a rule that switches it off anyway makes the calm core itself break up.

2026-12-22. CKP1, route MELT. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Not blind: worked by hand first (`../board/MELT.md`). One author, one set of programs, not yet attacked.

## In plain words
- **The hope:** a calm core on the law, and round it stirred outskirts that push nothing.
- **What the equation says:** stirred charge pushes as much as calm charge, or twice as much. Never less.
- **Can the action be told to look at calmness?** Yes, and one healthy way exists. But it lets go of the push only where stirring carries more energy than the push costs. In a halo held by its own pull that hardly ever happens: at least 98 per cent goes on pushing while the push reaches far.
- **Put in by hand, the picture suits light and pairs** (a core of 100 kpc: 2.1 errors together). It then fails at the law: the outskirts dive through the core and spoil it from about 27 kpc on, and nothing calms a core of that size.

## 1. The equations (premises as frozen)
    S = -|psi|^2 [phi + chi_t + v^2/2 - Y] - (wave term) + L_B(Y, grad Y) + gravity + ordinary matter;  phase of psi = chi
    vary |psi|^2: Y = Xi.   vary Y: div[grad Y/(1 + |grad Y|/a0)] - mu^2 Y = 4 pi G |psi|^2, form B's hold equation
    vary psi: HEQ1's wave equation with phi - Y in place of phi
So form B is the one-stream limit of one local action. Y is sourced by |psi|^2 and by nothing else (paper; not in Lean).

**R1, this plain action.** Crossing waves (`melt_waves.py`): mean of |psi|^4 is 1.98 times the square of the mean (one wave: 1). So the weight of stirred charge is 1 for a push of long reach, 2 for a short one. The premise "pushes nothing" is not in it.

**R3, push fades with stirring as f(u^2/w^2).** Averages such as |<psi>|^2 are not local, and a moving halo would look stirred to them: at 2e-20 eV and 200 km/s the phase turns once in 3 pc. The one local first-derivative sign of crossing that a moving observer agrees on is the ripple speed u = (hbar/2m)|grad ln rho|: 0.005 km/s in a calm halo, about 100 in a stirred one. With y = |Y| the depth of the push, energy per charge E = u^2/2 + y f, and short waves have omega^2 = (hbar k^2/2m)^2 E''(u). Health needs w^2 at least 2.0 y (two shapes) or 7.2 y (flat start). To switch off in a halo w^2 must be far below y. Then the short waves grow without bound; at w = 1 km/s and sqrt(y) = 280 km/s in about 0.5 Myr at the ripple length. A flat start spares the core at rest and moves the growth to the stirred zone.

**R2, the best healthy form.** E convex gives, for every f, push energy left >= y - u^2/2. A family that uses this up: E = [y^n + (u^2/2)^n]^(1/n), chosen by hand. Half the push is gone only at y = 0.19 to 0.34 sigma^2. But 3 sigma^2 is about V^2, and the push of the same charge is about as deep as its pull, y at least V^2 X/(1 + X). Share of the charge inside d that still pushes, started from a pushing core (`melt_core.py` C, n = 4, 5e11 to 5e12 Msun; no footing enters):

| d, kpc | 100 | 200 | 350 | 500 |
|---|---|---|---|---|
| mu = 0 | 0.99 | 0.99 | 0.99 | 0.98 |
| mu = 5 per Mpc | 0.97 | 0.95 | 0.91 to 0.93 | 0.86 to 0.89 |

ROOM allows a share of about 0.5 at most. So the miss is a factor of two in the share, and w^2 or the stirring energy short by ten or more. Only far outskirts of clusters are set free (0.3 to 0.6 beyond 1 Mpc at 3.5 to 5 per Mpc).

**The common reason:** at rest a calm bit of charge has y more energy than a cold free bit at the same place. Calm is the dearer state. LABEL found the same for directions.

## 2. Where the calm core ends
The push's own speed in a held halo is c = omega r, omega^2 = 4 pi G rho [(1 + g/a0)^2 - 1]; far out c = V sqrt(2 r_M/r) (SYN25's swing time). Calm needs flow slower than c. In kpc:

| rule | 1e9 | 1e10 | 1e11 | cluster 1e14 | SPARC measured beyond |
|---|---|---|---|---|---|
| kindest (V/sqrt 2), canonical / alt, 4.9 r_M | 6.0 / 5.4 | 19 / 17 | 60 / 54 | 1890 / 1720 | 37 / 46 per cent |
| whole random speed, 2.1 r_M | 2.6 / 2.4 | 8.2 / 7.5 | 26 / 24 | 820 / 750 | 90 / 94 |
| fall from 20 r_M, 0.9 r_M | 1.1 / 1.0 | 3.5 / 3.2 | 11 / 10 | 355 / 323 | 100 / 100 |

Asked: 60 to 150 kpc, best 100 (ROOM); SPARC line 5 per cent. **Short by 1.7 to 17 times.** By energy there is no core at all: the push is no deeper than the halo's own pull, and infall brings that much.

**Diving outskirts.** Orbits of every direction pass through the core and pull there. With outskirts as dense at the edge as the law's own halo: +5, +16, +30, +45 per cent at a quarter, half, three quarters and all of a 100 kpc core. The law holds to 5 per cent out to 26 to 28 kpc (40 at half that density), and to 77 to 79 for a 300 kpc core. KWH1's split avoids this only because its shell rests.

## 3. Light and pairs (KWH1's and CLF5's programs unchanged; errors, canonical / alt)

| What pushes | reach | light | pairs | together |
|---|---|---|---|---|
| R3 core 1.33 r_M | any | 2.8 / 2.9 | 0.5 / 0.5 | 2.8 / 2.9 |
| R3 core 4 r_M | any | 0.8 / 1.3 | 1.2 / 1.3 | 1.5 / 1.8 |
| **R3 core 100 kpc** | any | 0.0 / 0.0 | 2.1 / 2.1 | **2.1 / 2.1** |
| R3 core 100 kpc | 5 per Mpc | 0.0 / 0.0 | 1.5 / 1.6 | 1.5 / 1.6 |
| R3 core 300 kpc | any | 3.1 / 3.0 | 3.8 / 4.1 | 4.9 / 5.1 |
| R2 healthy fade | 5 per Mpc | as ordinary | 2.6 / 2.7 | (4.0 / 4.1) |
| R1 all charge | 5 per Mpc | as ordinary | 2.6 / 2.8 | (4.1 / 4.2) |
| ordinary halos | none | 3.1 / 3.1 | 0 by construction | 3.1 / 3.1 |

- The healthy fade gains 0.0 to 0.1 errors over no fade. With no stiffness all charge gives 6.0 / 6.4 (ROOM).
- Light alone at 50 and 170 kpc: 1.5 / 1.7 and 2.0 / 2.1.
- Light is counted from the best fit, the 100 kpc core, which beats ordinary halos by 20 in chi-square on the main row (28.2 / 28.1 against 48.7). **No evidence for the law yet:** the edge was picked from six, the outskirts are hollow by hand and have one fixed shape, bins 1 and 4 want 40 to 60 times the ordinary matter. ROOM is testing it.
- R1 and R2 use the milder push (1 + mu d) exp(-mu d). KWH1's own clock push gives 3.4 / 3.6 at 5 per Mpc.

## 4. F1 to F7
- **F1. FAILS** for charge that pushes nothing when stirred (R3). R1 and R2 are healthy in slow motion; not done in full relativity, nor R2's push equation at sharp ripples.
- **F2.** A core at rest obeys the law exactly. With ordinary outskirts it does not (section 2). R1 and R2 with infalling charge: 0.37 to 0.69 of the law's pull (CLF6; same equation with streams summed).
- **F3.** Met by R3 up to 100 kpc by hand; R1 and R2 only with a clock of 5 per Mpc and the milder push.
- **F4.** By estimate passes for R3: the push's speed at the core's edge is 670 to 1070 km/s, the Bullet's halves part at 2,700, so cores would be stirred and cross. In R1 and R2 the charge still pushes. But between collisions the same rule gives clusters calm cores of 0.7 to 1.9 Mpc, where the law is 0.43 to 0.47 dex too weak.
- **F5.** The early field is calm, so it pushes. At 5 per Mpc growth at redshift 1000 for k = 1 per Mpc is cut to 0.005 of the usual rate. Melting needs crossing, crossing needs growth: nothing melts it. The stiff early clock (8.9e6) is still needed.
- **F6.** Not helped: web charge pushes too unless the clock is stiff there.
- **F7.** By hand. Stirred charge does not calm down: crossing waves need 1e17 years or more by gravity (2e-20 eV, Levkov et al. 2018, order of magnitude; the push is of like strength). At 10 r_M the law needs the random energy cut a hundredfold.

## 5. Known work
Superfluid dark matter (arXiv 1507.01019, 1711.05748) has the same picture: calm core, ordinary outskirts. **Different:** there a separate phonon force acts on ordinary matter and light does not feel it; here the push acts on the charge and all matter feels one pull. There the core is made by a contact force between eV particles, with cores of about 40 to 80 kpc in their examples; here no such force is in the action. **Troubles that return:** what calms the core, where its edge lies, and clusters. Not returning: light missing the extra pull.

## 6. Smallest change that would lift it
Two things by hand: a second state of the charge that neither pushes nor feels the push, with its own rule for changing over; and outskirts kept out of the core. That is two media (KTN1's HALO) and at best RULE ONLY. The calm state would still be the dearer one, so any free changeover drains the core.

## 7. Not shown, weakest step, checks
- **Weakest step:** the class. F1 is shown for one field whose push weight depends on Y and first derivatives of |psi|. Higher derivatives, memory or a second field are outside.
- R2 is counted from a pushing core outward. A halo with no core at all could also sit with no push; then it is an ordinary halo without the law.
- Round, static estimates; one spread for outskirts; a0's own strengthening of the push left out (kind to MELT).
- Controls exit 1: one wave for many; stirring energy times 30 (share falls to 0.07); a planted halo three times too heavy (chi-square over 10,000). The pairs have no control of their own; "all charge" at 5 per Mpc gives 2.64, KWH1's softer row 2.65.
- Repaired: `melt_light.py` stopped on a table end (300 kpc cores of the lightest galaxies) before any number. `melt_pairs.py` first ran before the table for R2 existed and stopped there. Pair cells were cut from 24 to 7 before any pair number, because the computer was full.
- Nearest rows: OPR10, HEQ1, KWH1 test 2, CLF5 (term plus rest), CLF6, SYN25, CXC2, RVL1.

Files: `melt_waves.py`, `melt_core.py`, `melt_light.py`, `melt_pairs.py`, their `.out` and `_MUTATE` / `_mutate` files.

## After review (added by the lead)

`../BREAKER/MELT.md`: UPHELD WITH CORRECTIONS. The route fails on both footings. What changes:
- The frozen action itself is healthy (it passes F1), but it contradicts its own premise that stirred charge pushes nothing: **VOID as frozen**. FAILS AT F1 belongs to the row in which the fading is put in by hand.
- Extra energy in the ripples does not help either.
- The calm edge alone does not refute the route: on the kindest rule it falls short by 1.7 at every mass. The other two points do (the push does not fade; ordinary outskirts dive through the core).
- The 2.1 / 2.1 of the hand-made row is ROOM's row (b) again, not a second witness. An ordinary core fits the light as well.
- The pair runs lie in `_external_data/ckp1_melt`; a copy is in `pairs/`.

Termination line: CKP1 MELT; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
