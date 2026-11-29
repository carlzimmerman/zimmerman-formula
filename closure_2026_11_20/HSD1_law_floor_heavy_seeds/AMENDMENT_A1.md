# HSD1 AMENDMENT A1 (POST HOC; written after the frozen run, before the numbers below exist)

kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.

Written 2026-11-20 after `hsd1_main.py` produced the frozen labels (hsd1_main.out). Nothing here replaces a frozen
label; each item is a reading reported beside it. Disclosed in RESULT.md.

Why: in the frozen run, bracket a fails K4 only because its DC outcomes differ from N's in some graded halos, and its
vs-LCDM MORE rests on counting every halo above the law's lowered atomic threshold. Two of the frozen operational
choices may drive this: (1) chemistry is isochoric at the onset density, while the law's onset in bracket a sits at
n_H ~ 0.0-0.6 cm^-3 in threshold halos, where H2 forms slowly, and the density rises during collapse; (2) the abundance
counts halos whose own unit analysis fails the frozen DC condition (onset Mdot < 0.1 Msun/yr). A fail is to be checked
as hard as a win; so is a MORE.

## A1-1 DC-consistent abundance (reported)
For each bracket and z node (6 to 60, step 2), M_DC,br(z) = the smallest halo mass >= M_atom,br(z) whose frozen unit
analysis (T_f 8000 K, c 4, a0kit kernel) gives DC met in the H2-suppressed bracket (scan up 2.5 dex in 0.1 dex, then
bisection). n'(z) = n(> M_DC,br(z)). The frozen vs-LCDM rule (0.5 dex at z 15; 0.05 in ln(1 + z_first) at 5e-5 and
7.5e-5) is re-read on n' for N on LCDM, N, a and b on the cold reference.

## A1-2 chemistry along the collapse (reported)
From the onset state (n_on, 8000 K, x_e,0 2e-4 and 1e-2), the gas density follows the free fall of a uniform sphere
whose total time is the frozen t_coll: R = R_on cos^2(beta), t = t_coll (beta + sin beta cos beta)/(pi/2), n = n_on
/cos^6(beta), with adiabatic compression heating dT/dt = (2/3) T dln n/dt added. "H2 acts" if T < 3000 K before
0.99 t_coll for both x_e,0 (bracketed / no as frozen). The DC outcomes and K4 for brackets a and b are re-read with it.

## A1-3 the frozen REPORTED sensitivities
c = 3 and c = 6, and the nu_e kernel, were frozen as reported and were not in the first run; they are run in the same
script (K3 / K4 / vs-LCDM per variant). This is not a change of criteria.
