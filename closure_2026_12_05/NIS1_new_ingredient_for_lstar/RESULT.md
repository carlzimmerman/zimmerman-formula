# NIS1 result: no measured ingredient fixes L*; two ultralight quanta could relabel it

Criteria `FROZEN_CRITERIA.md` (committed alone, local 1437bfb205). Script and departures D1-D7 were committed after an
independent Opus review and before the first run (local aa5581eaaa); the review found no formula bug. Run on the
owner's "Search new ingredient". kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED.
Adopts nothing. No line here says the data confirm, support or rule out a theory.

## Word: NONE IN THE CATALOGUE (canonical and alt). Gates K1, K2, K3 pass; MUTATE (kappa = 1) is caught by K1.

None of the 16 lengths built from measured constants lands in the window [21.68 / 22.85, 90] pc, tied or untied. B1
has no coincidence. **L* stays a fitted constant of the action, like kappa.**

## Class A: the 16 lengths from measured constants

The lengths spread over 62 decades. A chance hit in a window this narrow was expected 0.16 times (P(>= 1) = 0.15).

| length | canonical | alt | note |
|---|---|---|---|
| c^2 / a0, c / H0 | 31 / 4.4 Gpc | 26 / 3.7 Gpc | the action's own scale |
| dark-energy, Planck, holographic, MOND radius of the Planck mass and the proton | 1e-52 to 1e-21 pc | same | sub-millimetre |
| neutrino Compton | 1.3e-22 pc (4 microns) | same | tied |
| quantum-Jeans lengths at rho_DE (m_DE, m_nu, m_e) | 1e-9 to 2e-5 pc | same | tied |
| quantum-Jeans length of the a0 quantum | 52 Gpc | 43 Gpc | tied |
| neutrino free-streaming, IGM Jeans length | 227 Mpc, 3.7 Mpc | 188 Mpc, 3.0 Mpc | tied |
| MOND radius of the Chandrasekhar mass | 0.053 pc | 0.048 pc | untied |
| **MOND radius of the Jeans mass after recombination (2.8e5 / 2.3e5 Msun)** | **20.4 pc** | **16.9 pc** | **untied; below the floor by 6 % / 26 %** |

**The one near miss is not a candidate.**
- It is untied: a MOND radius generates no gradient term.
- It lands just below the floor on both footings, so it is outside the window.
- Its order-one factors (mu, T, the pi/6 Jeans-mass convention) move it by tens of per cent. That is the same size as
  its miss, so even inside the window it could not count as fixed.

## Class B: ingredients with one new constant (relabels, never derivations)

**B1, a quantum of the clock field with quantum pressure at the blend's switch (Sigma = rho_DE).**
- Putting L* in the window needs m c^2 = 7e-17 to 1.2e-15 eV (canonical) and 6e-17 to 9e-16 eV (alt).
- No named mass is near it: the nearest are m_DE (2 meV, 1e13 times heavier) and the a0 quantum (2e-34 eV, 1e18 times
  lighter). No coincidence.

**B2, a de Broglie length keyed on each system's internal velocity, L* = hbar / (m v).**
- **CONSISTENT** on both footings: one m satisfies all three constraints for m c^2 in [1.1e-21, 8.0e-21] eV.
  - Mars (L* >= 9.98 pc at 24.1 km/s) sets the upper end.
  - The outer globulars (L* >= floor at 0.88 / 0.71 km/s) are not binding.
  - The dwarfs (L* <= 90 pc at 20 km/s) set the lower end.
- Its predictions are written into the run:
  - L* grows as the system's velocity falls: 241-6000 pc for the wide binaries and 339-2535 pc for Pal 14.
  - Gaia DR4's wide binaries are therefore fully screened. **B2 gives no wide-binary boost**: it cannot produce the
    gamma of about 1.14 that ARA6 read from DR4.
- **Information (from memory, PROVISIONAL, no source read):** 1e-21 to 8e-21 eV is the mass range usually called
  ultralight or "fuzzy" dark matter.
  - This is not a derivation. It trades L* for a quantum mass m, and m is not measured.
  - A quantum of the clock field is a particle-like ingredient. Taking B2 further needs the owner's word on the
    no-particle rule (it is lifted only for Path A, quarantined).

## What this means

There is no measured ingredient that fixes L* with a fixed formula and a stiffness-making mechanism. Every route that
lands in the window adds a new constant of its own. The least arbitrary of them, B2, points to a quantum of about
1e-21 eV whose de Broglie length screens small slow systems, and it makes one testable statement: a system's screening
length grows as its velocity falls. That is a candidate direction for the owner, not a result. In this catalogue
L* remains fitted. Rule 6 is not addressed here (it is closed by the joint no-go, JCL1).

## Files

`FROZEN_CRITERIA.md`, `DEPARTURES.md`, `nis1.py`, `nis1.out` / `.json`, `nis1_MUTATE.out` / `.json`.
