# CAN1 departures

## D1 (PRE-RESULT, code defect in two control comparisons; committed alone before the corrected run)

**What happened.** The first run of `can1_symbolic.py` printed "DOES NOT REPRODUCE THE LAW" for 1a and
"NOT C2 (s = -1)" for 1b, and failed K1 and K6. The output is kept verbatim as `can1_symbolic_run1_defect.out`. The
defect is in my comparison targets, not in the derived equations. The derived Euler-Lagrange equations printed in that
run are the correct ones.

**1a.** The printed Phi equation is (1/4 pi G) d_r[r^2 Phi'^2/(a0 + Phi')] - rho r^2. I checked this by hand from the
printed numerator: 2 a0 Phi'^2 + 2 Phi'^3 + 2 a0 r Phi' Phi'' + r Phi'^2 Phi'' over (a0 + Phi')^2.
- That is (1/4 pi G) div[mu grad Phi] = rho, with mu = x/(1+x). It is the law, and the criteria's own reading is
  div[mu grad Phi_N] = 4 pi G rho.
- My target was written as -(1/4 pi G) d_r[...] - rho r^2. Its relative sign between the flux and the source was
  wrong, so neither E - target nor E + target vanished.

**1b.** The printed alpha term is -(alpha/4 pi G) r^2 (Phi'''' + 4 Phi'''/r) = -(alpha/4 pi G) r^2 lap^2 Phi.
- With the GR part +(1/4 pi G) r^2 lap Phi, the equation is lap Phi - alpha lap^2 Phi = 4 pi G rho.
- In Fourier that is -k^2 (1 + alpha k^2) Phi = 4 pi G rho, which is C2 with s = +1.
- My sign mapping took the ratio to +(alpha/4 pi G) r^2 lap^2 Phi (-1) as s = -1, without accounting for the GR part's
  sign.
- K6 used -lap(Phi)/(4 pi G) for the GR part, the same sign slip.

**Correction:**
- 1a target: (1/4 pi G) d_r[r^2 mu Phi'] - rho r^2.
- 1b: c is read from E = (1/4 pi G) r^2 [lap Phi + c lap^2 Phi], with s l^2 = -c.
- K6 uses +lap(Phi)/(4 pi G).
- 1c's fixed-S target gets the same sign fix.

No criterion, threshold or word definition changes. No numerical item had been run when this was found. The MUTATE
twin (m1) is unchanged and must still fail K1.

## D2 (PRE-RESULT for items 1c and 3, method only)

**What happened.** Run 2 (D1 corrected) printed 1a, 1b, K1 and K6. It then spent more than 30 CPU minutes in
`sp.simplify` of the generic-S Euler-Lagrange expressions for 1c without finishing. The same happened in the MUTATE run.
Both were stopped. No 1c, 3, 4 or 7 word had printed.

**The change:**
- 1c now forms the Phi equation of the non-GR part (S J and alpha) unsimplified. It reports whether S' terms appear and
  the highest derivative of Phi.
- 3 is read from the O(eps^2) non-GR Lagrangian. That Lagrangian is the eps -> 0 limit of the exact expressions, built
  with the exact spatial metric, so Psi enters it only if the limit keeps it. 3 PASSES iff the non-GR Lagrangian carries
  no Psi (so the Psi equation is 1a's GR one), 1a's Psi equation is lap(Psi - Phi) = 0, and the alpha term leaves it
  unchanged.
- This is the criteria's reading ("the O(eps) Psi equation is lap(Psi - Phi_N) = 0 with no S, S', J or alpha term"),
  tested on the Lagrangian rather than on a simplified equation.
- No threshold or word definition changes.
