# MWS1: does the Milky Way verdict survive a stellar mass that no dark halo helped set?

**The question.** Every Milky Way row in the record uses McMillan 2017's stellar mass, 5.43e10 Msun. That number came out
of a fit that included a dark-matter halo and an LCDM prior linking star mass to halo mass. So the rows were not resting
on raw data. MWS1 swaps in stellar masses from star counts alone and re-runs each row's own code.

**The three halo-free masses** (each graded separately):
- **N1:** 2.6e10, from Lian et al. 2025, who measured the inner Galaxy's star density directly with Gaia and APOGEE.
- **N2:** 5.3e10, from counted stars near the Sun, a photometric disc scale length and a counted bulge.
- **N3:** 3.8e10, which matches the counted star density at the Sun's radius.

They disagree with each other by a factor of two, mainly over how much mass sits inside the Sun's orbit.

**What happens:**
- **With N2,** almost nothing changes. The one exception: the Milky Way's acceleration scale, read with the galaxy kernel,
  now separates the two footings (canonical more than 3 sigma off).
- **With N1,** the Milky Way rotation-curve gate G12 fails on both footings. A standard dark-matter halo, predicted in
  advance and given the same lighter stars, fits the Gaia DR4 curve clearly better. The fitted kappa moves to about 1
  instead of 1/2.
- **With N3,** G12 still passes, by a hair (0.19 in chi2).

**Caveat.** N1 keeps McMillan's disc shape and only scales it down. Lian's real profile is flatter inside the Sun, which
puts more mass near the Sun than this scaling does. Grading Lian's actual shape is the next step, and it decides whether
the N1 failure is real.

Nothing is adopted. Every control reproduced the committed numbers at McMillan's mass before any new number was read.
Details are in `RESULT.md`.
