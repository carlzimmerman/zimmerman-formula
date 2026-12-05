# KFR1 departures (append-only)

Criteria `FROZEN_CRITERIA.md` (2ed41bbd0e).

- None as of the graded run (`kfr1_derive.py` -> `kfr1_derive.out` / `.json`, 16/16 checks, 3 s, 72 MB). Notes, not
  departures: (i) the Lagrangian's sign convention makes the gravitating charge density -J for the current J =
  -D.P + (mu_K^2/K) X that the clock equation conserves (Poisson reads lap Phi = 4 pi G (rho - J)); the frozen items
  are sign-free. (ii) Twin T3 was implemented as frozen, a_i = d_i ln N without the projection term u_i (u.d ln N).
  (iii) The planet geometry in part N uses MVS2 REVIEW:60 (wind at ecliptic latitude 59.6 deg, inclinations <= 7 deg)
  for the galactic speed only. (iv) The optional Lean step (criteria section 8) was not done.
