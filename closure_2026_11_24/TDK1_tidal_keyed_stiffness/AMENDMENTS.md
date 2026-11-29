# TDK1 AMENDMENTS

## A0 (implementation, written before any number of this lane; no criterion changed)
- Radiation-era epochs: the criteria fix the RD closed form for Phi and the k tau <= pi lower bound. For the physical
  wavenumber k/a = (k tau)/(a tau) the script uses a tau = 1/H at BBN (pure RD) and a tau = 2/H at z 3400 and z 1100
  (the matter-era value, the larger one). A larger a tau lowers q by (a tau H)^4 = 16, so the z 3400 / 1100 values are
  lower bounds. The Phi closed form is RD's; at z 3400-1100 the true Phi is within ~10 % of it on super-horizon
  scales (9/10 transfer), which is far inside the margins graded.
- T1d uses the law-S field of 6e10 M_sun at 8.2 kpc for the Galactic tide at the Sun, as frozen.
- M2 (density key) uses the local total density of the law-S field (g' + 2g/r)/(4 pi G) in galaxies and the mean
  total density rho_tot (radiation era) or rho_m (matter era) on FRW, both over rho_DE.

## A1 (POST HOC: written after the first numbers; two known answers failed)
- KA4 FAILS AS FROZEN on alt: the frozen definition rho_DE = 4 a0^2/(G c^2) gives Omega_DE = 1.0000 on the alt footing
  (alt a0 = canonical a0 / sqrt(Omega_DE); the kappa = 1/2 relation holds only on canonical). The record treats rho_DE
  as a measured input (EQUATIONS_IN_ORDER section 0). Fix: rho_DE = (h^2 - omega_b - omega_d - 4.18e-5) rho_crit/h^2
  of QX15's fit per footing (`tdk1_numbers.py ... A1`). Canonical moves by 2e-5 relative. Graded numbers are the A1
  runs; the as-frozen run is kept (`tdk1_numbers.json/.out`). The window gaps are threshold-free and come out the same
  in both readings (+3.92 / +3.88 dex at z 3400; +24.62 / +24.58 at BBN). On alt, r_W and the charge to r_W are larger
  under A1 (x_W 249-834 against 206-723 as frozen). No word changes.
- KA5 FAILS AS FROZEN on both footings: sigma8 = 0.8449 / 0.8448 against the frozen 0.78-0.84. The Eisenstein-Hu
  no-wiggle fit without massive neutrinos runs ~3-4 % above a full Boltzmann code; I had set the line too narrow. It
  enters only the matter-era rows (z 47, z 2.5 forest, z 0), which are reported and grade nothing. No fix applied; the
  bias is stated.
