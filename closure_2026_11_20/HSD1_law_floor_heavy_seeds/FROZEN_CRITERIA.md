# HSD1 FROZEN CRITERIA: the law's floor mass and heavy black-hole seeds (H-LAWSEED), both footings

kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.

Written 2026-11-20 before any script or graded number. Sealed by sha256 in SEAL.md. Changes only in AMENDMENT_A#.md,
written and disclosed before the numbers they affect. Untracked lane; nothing is committed.

**Not blind.** Before the seal the lead knew: (1) the dimensional identity that the textbook virial Jeans mass of a
uniform sphere at the density where its own field equals a0 is (25/20.25) x 81 sigma^4/(4 G a0), i.e. the law's
density-free mass is the Newtonian Jeans mass at the a0 density, within order unity; (2) hand estimates that the total
field at the virial radius of 1e7-1e9 Msun halos at z 10-25 is ~0.1-0.6 a0 and the NFW central field ~10x that;
(3) hand estimates that H2 cooling at n ~ 10-100 cm^-3 is far faster than free fall. QSG2 (TIED timing), QSG3/QSG4
(the fold is not a seed), GCR1 (dust stays dust) and CFG878 (M = f 81 sigma^4/(4 G a0)) were read.

## Hypothesis (NOT ADOPTED, new)
H-LAWSEED: where the clock stands, primordial gas at the cooling floor cannot fragment below the law's density-free
mass while in the low-acceleration regime, so the first clouds collapse as ~1e6-1e7 Msun units and can make heavy seeds
(1e4-1e6 Msun) more often or earlier than LCDM's direct-collapse (DC) route.

## Inputs (frozen)
- a0: `a0kit.footings()` canonical / alt; a0 constant in z (w = -1 background; a0kit.a0_of_z gives 1). Footings never pooled.
- Kernel: a0kit.nu(y) = sqrt(1 + 1/y) PRIMARY (graded). CFG878's nu_e = 1/(1 - exp(-sqrt y)) REPORTED only.
- Cosmology: F1A cold reference per footing (`fit_B2_<foot>_cold.json`) for the law brackets; Planck 2018 LCDM for
  LCDM; both via QSG2's library and its cached CAMB spectra, read only (python -B, no bytecode written there).
  f_b = ob / (ob + oc). The cold component is real, Newtonian dust mass (GCR1).
- Halos: dust NFW with M_d = (1 - f_b) M_h, c = 4 GRADED (c = 3, 6 reported); r_vir from BL01 Delta_c (qsg2_lib).
  Gas before cooling: fair share, NFW shape, M_g = f_b M_h. Dust profile fixed during gas contraction (no adiabatic
  contraction; disclosed limit).
- Gas: mu = 1.22, sigma^2 = k T/(mu m_H). Atomic floor T_f = 8000 K and 1e4 K (both graded). H2 floor T_H2 = 200,
  700, 1300 K. Loitering density n_loiter = 1e4 cm^-3 (Bromm, Coppi & Larson 2002, FROM MEMORY).
- Halo grids. GRADED: at z = 10, 15, 20, 25, the halo at LCDM-rule atomic threshold M_atom,N(z) (Newtonian T_vir =
  1e4 K, identical cosmology) times 1, 3, 10 (12 halos). REPORTED: 1e7, 3e7, 1e8, 3e8, 1e9 at z 10, 15, 20, 25;
  minihalos 1e5, 3e5, 1e6 at z 20, 25, 30.

## Gravity brackets (identical code; only the field changes)
- N: g = g_N,gas + g_N,dust (LCDM's case; run on the identical halo, and on LCDM's cosmology for abundance).
- a: g = nu(g_N,gas/a0) g_N,gas + g_N,dust (law on the baryons' own field; dust Newtonian).
- b: g = nu(g_N,tot/a0) g_N,tot (law on the total field).
- REPORTED, not graded: "counted once" reading = N on the cold reference (the cold component's pull is the extra pull,
  so (a) and (b) count the law's extra pull on top of real dust; they are upper brackets).

## Step 1 (regime map)
Per halo and bracket: the law argument y = g_arg/a0 (a: g_N,gas; b: g_N,tot) at r_vir, r_s, 0.1 r_s and at the
unit's onset radius (step 2); the gas-mass fraction with y < 1; the NFW central dust field 2 pi G rho_s r_s / a0.

## Step 2 (collapse sequence; virial instability, same functional both sides)
- Self-gravity of a central uniform gas sphere (mass M, radius R): |W_self| = int_0^R (3 M r^2/R^3) r g_self(r) dr,
  g_self: N g_N,gas; a nu(g_N,gas/a0) g_N,gas; b nu((g_N,gas + g_N,dust)/a0) g_N,gas (dust gives the external field).
- Fragment scale M_min(rho, T): the M with 3 M sigma^2 = |W_self|. N gives the textbook virial Jeans mass
  (5 k T/(G mu m_H))^(3/2) (3/(4 pi rho))^(1/2); the deep-law limit gives 81 sigma^4/(4 G a0).
- Onset: gas of mass M contracts from its fair-share radius; onset radius R_on(M) = the largest R at or below that
  radius where the gas's own bracket field at R is >= the dust's bracket field at R (N, b: M >= M_d(<R);
  a: nu(G M/(R^2 a0)) M >= M_d(<R)). rho_on = 3M/(4 pi R_on^3).
- Largest monolithic unit M_U = min(M_g,halo, M*), M* = the largest M with M / M_min(rho_on(M)) <= 1 (grid in M).
- Reported: (i) M_L = 81 sigma^4/(4 G a0) and f M_L; (ii) the virial Jeans mass at rho_cross(M_L) (own field = a0);
  (iii) chemistry at rho_on(M_U).
- Collapse time t_coll = sqrt(3 pi/(32 G rho_eff)), rho_eff = 3 g_br(R_on)/(4 pi G R_on), g_br = the bracket's total
  inward field on the sphere's edge. Inflow Mdot = M_U / t_coll (sigma^3/G reported).
- Chemistry (rates FROM MEMORY: Galli & Palla 1998 / Abel+97 forms; H- in steady state, mutual neutralisation,
  case-B recombination, GP98 low-density H2 cooling with 1/(1 + n_H/1e4) LTE roll-off, Cen 1992 Lya cooling, CMB
  floor; isochoric at rho_on from T = 8000 K, x_H2,0 = 2e-6, x_e,0 = 2e-4 and 1e-2). "H2 acts" if T < 3000 K before
  t_coll for BOTH x_e,0; "bracketed" if one; "no" if neither. H2-suppressed bracket: no H2, T stays at T_f.

## Step 3 (seed outcome)
- DC condition met iff: T stays at the atomic floor (H2-suppressed bracket, or H2 does not act), Mdot >= 0.1 Msun/yr,
  and M_U >= 1e5 Msun. With H2 acting: units at the H2 floor are M_min(T_H2, n_loiter) (and M_L(T_H2) reported);
  DC needs their Mdot >= 0.1 at T_H2.
- Seed M_seed = clip(0.1 M_U, 1e4, 1e6) (1e4 and 1e6 also run). Epoch z_first = the first z (Sheth-Tormen top-hat,
  QSG2 machinery) where n(> M_atom,br(z)) >= n_LRD, with n_LRD = 5e-5 and 7.5e-5 cMpc^-3 (QSG1; 1e-5 / 1e-4
  reported). M_atom,br(z): halo mass with T_vir,br = 1e4 K, T_vir,br = T_vir,N x W_gas,br/W_gas,N (gas at fair share).
- Growth: QSG2's log_M_reached (eps 0.1, t_E QSG2), duty 1 and 0.5, targets 6.9 / 7.3 / 7.7 at z 7.0451; graded on
  7.3 (MET / NOT MET). Latest seed z for 7.3 reported.

## Kill tests (literature PROVISIONAL)
- K1 overproduction ("every settled floor cloud makes a seed"): K1a seed mass density n(> M_atom,br, z = 10) x M_seed
  vs the local BH mass density 4.6e5 (h/0.7)^2 Msun/Mpc^3 (Marconi+04, arXiv astro-ph/0311619, abstract via search).
  f_max = rho_BH / (that product). K1b dwarf nuclei: M33 < 1500 Msun (Gebhardt+01, arXiv astro-ph/0107135, abstract
  read); NGC 205 6.8 (+95.6 -6.7) e3 Msun 3 sigma (Nguyen+19 ApJ 872, 104, search summary; Valluri+05 < 2.2e4 1 sigma,
  arXiv astro-ph/0502493, search summary). K1 bites "every" if f_max < 1 or M_seed,min (1e4) > 1500.
  Window: f_min = n_LRD(7.5e-5) / n(> M_atom,br, z_latest(M_seed, 7.3, duty 1)); allowed iff f_min <= f_max.
- K2 GCs / UCDs: if M_U lies in 1e5-1e8 Msun (GC/UCD-like) and every unit makes >= 1e4 seeds, GCs would host >= 1e4
  holes: Tremou+18 (arXiv 1806.00259, abstract read: no compelling IMBH, ~>1e3 Msun rare or absent); omega Cen >= 8200
  (Haeberle+24, arXiv 2405.06015, abstract read; a stripped nucleus); M60-UCD1 2.1e7 = 15 % of its mass (Seth+14,
  arXiv 1409.4769, abstract read; UCDs as stripped nuclei may host holes). Bites "every" -> condition: the seed-making
  units are a minority, not the GC-forming units.
- K3 regime: for bracket a / b, the law regime is absent at the cloud scale if y >= 1 at R_on(M_U) in >= 6 of the 12
  graded halos at T_f = 8000 K. Bites the bracket.
- K4 same path: for a bracket surviving K3, K4 bites if median |log10(M_U,br / M_U,N)| <= log10 3 over the 12 graded
  halos (both T_f), on the identical halo, AND the DC outcome (met / not) equals N's in every graded halo in both
  chemistry brackets.
- Kill tests are computed and reported in full whatever bites first.

## Labels (per footing)
Order: K3 -> K4 -> step 3 (DC met in some chemistry bracket; growth MET for 7.3 at duty 1 from z_first) -> K1 -> K2.
- FAILS AT K3 if both brackets fail K3. FAILS AT K4 if every bracket surviving K3 fails K4. FAILS AT STEP 3 if no
  surviving bracket meets DC or growth. K1 / K2 biting "every": ALLOWED ONLY IF <f_seed window and minority condition>
  when f_min <= f_max; FAILS AT K1 if f_min > f_max. Otherwise H-LAWSEED SURVIVES. NO VERDICT (<input>) if a needed
  input is missing or a KA fails. Always NOT ADOPTED.
- vs LCDM, per bracket (law bracket on the cold reference vs N on LCDM), H2-suppressed, f_seed = 1: tolerances
  0.5 dex on n(> M_atom) at z = 15 and 0.05 on d ln(1 + z_first) at both n_LRD. MORE if either exceeds +tolerance and
  none is below -tolerance; FEWER mirror; SAME if all within. H2 acting in every halo on both sides -> SAME (no DC).

## Known answers (must pass before labels are read)
- KA1: CFG878's isothermal sphere (nu_e, rho0 0.01 / 0.1 Msun/pc^3) at sigma 7.53 reproduces cfg878_results.json f
  to 2e-3 relative, deep mass 5.240e6 (canonical).
- KA2: bracket a with a0 -> 1e-30 gives the textbook virial Jeans mass to 1e-4; at rho -> 1e-8 of rho_cross the deep
  limit 81 sigma^4/(4 G a0) to 2 %.
- KA3: QSG2's t_E = 50.05 Myr (5e-4).
- KA4: NFW M_d(< r_vir) = M_d to 1e-6; W_gas,N/W_gas,N = 1; T_vir,N(M_atom,N) = 1e4 K to 1e-6.
- KA5: chemistry with x_e frozen and no cooling gives x_H2(t) linear at the analytic rate to 1 %.

## MUTATE (separate output files)
MUTATE-1: a0 -> 1e-30 in brackets a and b: must give FAILS AT K3 on both footings. If the primary label is already
FAILS AT K3, MUTATE-2 (a0 -> 100 a0) must move the label off K3.

## Limits (frozen, disclosed)
Uniform spheres, spherical symmetry, virial (not linear-mode) instability, no turbulence or rotation, no LW transfer,
no feedback, no metal cooling, no H2 collisional dissociation (favours H2), no adiabatic contraction of dust.
Compute: nice 15, one thread, < 2 GB, minutes. Relative paths only.
