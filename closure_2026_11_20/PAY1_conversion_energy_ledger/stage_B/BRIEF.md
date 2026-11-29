# PAY1 stage B: the brief the blind twin was given (verbatim, paths scrubbed)

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

You are an independent ("blind") checker for a physics calculation. Your value is that you derive everything yourself from the statement below. RULES: do NOT open, list or search anything under (a path in the working copy) or under .../closure_2026_11_20/FBC1_form_b_whole_theory_certificate/ , and do not search the repository for the answer; work only from this message. Write your scripts and outputs ONLY into the folder (the session's scratch folder)/pay1_blind/ (create it). No git commands. Run python as `python3 -I` (numpy, scipy, mpmath available; use mpmath with at least 30 digits for the integrals). Keep it light (seconds to a few minutes).

THE SYSTEM (spherical, Newtonian). Units: lengths in r_M, masses in M_b, accelerations in a0, with G M_b = a0 r_M^2, so energies are in eps0 = G M_b^2 / r_M.
- A point mass M_b (the "baryons") sits at the centre: inward acceleration 1/x^2 at radius x.
- A second component, the "held charge", of total mass X_s (in M_b), is made of concentric shells. A held shell at radius x feels: the inward pull of the baryons, 1/x^2; the inward Newtonian pull of the held mass inside it, g_h = M_h(<x)/x^2; and an OUTWARD support acceleration A = g_h / (1 - g_h), defined for g_h < 1. (So in these units the net effect of the held mass inside it is outward: -g_h + g_h/(1 - g_h).) Held shells do not cross.
- "Ordinary matter" means matter that feels only Newtonian gravity (no support).

TASKS
1. Equilibrium. Show that the static equilibrium of the held charge has enclosed mass M_h(<x) = X(x) = (sqrt(1 + 4 x^2) - 1)/2 out to an edge x_t with X(x_t) = X_s, and nothing beyond. Give x_t in terms of X_s. Verify force balance numerically at five radii for X_s = 5.
2. Energy. From the force law alone, derive the conserved total energy of a set of non-crossing held shells (kinetic plus a potential-energy functional), with zero defined as all shells at rest at infinity. State it as formulas. Then CHECK it numerically: integrate the radial motion of at least 100 shells (X_s = 5) released from rest with each equilibrium radius multiplied by 1.2, for several oscillation periods, with a high-order integrator, and report the maximum relative drift of your energy. Also report the drift you get if you (wrongly) use the ordinary Newtonian self-energy of the shells instead.
3. Numbers. For X_s in {0.5, 1, 2, 3, 5.41, 20.96, 59.5, 100}, to at least 10 significant digits:
   (a) E_H: the energy of the held charge in its static equilibrium (your functional, kinetic = 0);
   (b) E_F: the total energy (kinetic + potential) of ORDINARY collisionless matter that has the same density profile around the same central point mass and is in virial equilibrium;
   (c) D_vir = (a) - (b);
   (d) D_fix: the energy of the held state minus the energy of ordinary matter at rest at the same positions (same profile, no kinetic energy).
4. The value of X_s at which D_vir = 0 (all roots between 0 and 100), to 8 digits.
5. mu_H = dE_H / dX_s as a function of X_s (closed form if you can find one; check it against a finite difference), and the X_s at which mu_H equals the energy per unit mass of an ordinary particle on a circular orbit at the outer edge x_t of the same profile (potential zero at infinity).
6. The ratio D_vir / ((16 pi / 3) x_t^3) at X_s = 59.5 and at 20.96.
7. In one or two sentences each: for large X_s, how does D_vir grow with X_s (give the leading coefficient)? Is converting ordinary virialised matter into the held state energy-releasing or energy-absorbing for small X_s, and for large X_s?

REPORT: your formulas for the energy functional and for each of (a)-(d); the table of numbers; the root(s); mu_H and the second root; the two ratios; the answers to 7; the two drift numbers from task 2; and anything in the problem statement you found ambiguous and how you resolved it. Be terse and exact. If a result surprises you, say so rather than adjusting it.
