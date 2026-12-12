# Open questions, ranked (2026-12-11)

Each entry gives the problem, where the record stands, the files to read, and what counts as DONE.

## A. Physics: what the data actually want (highest value)

### A1. Where does the extra mass in the centres of massive systems come from?
- **Fact (MMR1, f97f4708a3 and bb7e69caf9):** form B's law on baryons alone fits SPARC galaxies, the KiDS isolated lenses and the KiDS group amplitudes (R ~ 1). It falls short in the CENTRES of the most massive systems:

  | system | R (canonical / alt) |
  |---|---|
  | SLACS inside the Einstein radius, Chabrier IMF | 1.86 / 1.79 |
  | SLACS inside the Einstein radius, Salpeter IMF | 1.17 / 1.13 |
  | X-COP inside R500 | 1.64 / 1.52 |
  | G13a inner band | 2.47 |
  | top-mass cluster tercile at 2 Mpc | 1.56 |

  There is NO single curve in any one variable (mass, surface density, g_N/a0, depth, r/r_ta).
- **Ruled out already:**
  - a gated core cold component (CCC1, f7b6ecd78e): a new assumption that fails, since SLACS stays short and the full cluster stack overshoots;
  - every keyed stiffness: density (OSP2), potential (PJ1), velocity (STV1, Lean `no_velocity_key`), time;
  - transfer of charge inward relative to free fall: forbidden (FDP1 A1);
  - a U-shaped profile: not a held state (FDP1 A2), with transient routes short (FXG13 A4/A5);
  - the static held carrier for Astra's G11a profile (see A2).
- **Partly stellar:** heavier (Salpeter-like) stellar populations in massive ellipticals cover SLACS. An outside lensing group has independently found that MOND needs M/L rising with stellar mass. Stars cannot cover clusters, where gas dominates.
- **Question:** is there ANY mechanism derivable from (A), or a clearly labelled new assumption, that concentrates extra mass in massive centres without touching galaxies? Or is the honest answer that (A) cannot? Test against SLACS (both IMFs), X-COP, G13a (all 15 keys, four cells) and the KiDS rows. SPARC/G10a and the HUDs must not get worse.
- **DONE:** a frozen, graded verdict, or a Lean no-go for a named class.

### A2. G11a: build a POSITIVE carrier for Astra's target profile
- **Astra's work (`astra_63_push/ONE_SHOT.md`):**
  - a compensated shell table passes all six KiDS W1 CENTRAL tests (c/m/p by footing). Claude reproduced this independently, and the Lean certificate matches byte for byte;
  - Lean (`Astra63.all_inner_amplitudes`) proves the held static carrier would need DECREASING enclosed mass between 0.8 and 1 r_ta. That is impossible.
- **Task:** solve for a nonnegative carrier with nondecreasing enclosed mass FIRST. Then derive its lens signal with the forward law. Reject it with the two-radius inequality before stacking. Test the held relation and FDP1 A1's free-fall rule. If it survives, build a donor allocation without double counting and regrade all six scores plus G10a, G11c, G13, G14 and the forest.
- **DONE:** PASSES (graded) / FAILS (which test) / NO-GO (Lean).

### A3. G13a cluster outer shear
- The data sit ABOVE the model by +3.94 / +3.63 at best, against a |Z| <= 2 line (FXG13 A6, 5759525c14). No data assumption changes this: two-halo, miscentring, Sigma_crit, boost, m.
- The A3 U-profile passes the line but breaks G-MID-b, G-OUT-all and X-COP. It is a target, not a fix.
- **DONE:** a mechanism from (A) that passes G13a without breaking those rows, or a Lean no-go.

### A4. G10c (HUDs)
- The tidal and formation-epoch keys fail (FXG10 A1).
- Astra found ZERO exact AGC ID overlap between the 8 sealed FRIDA objects (FRD1) and HCR1's 105 HUDs.
- **Task:** reconcile them by sky coordinates, hash the matches, and freeze an estimator for any disjoint sample BEFORE reading new velocities.
- **DONE:** a reconciled join table plus a frozen estimator.

## B. Mathematics: close the spine
The checklist is DRV1 SPINE.md section A22. Types: (a) a missing proof; (b) a missing Mathlib piece; (c) a classical theorem we have not read; (d) a postulate.

### B1. S12d (moving source): the biggest open row
- No zero-stress holder works (HCK1 A1, class-Z no-go).
- The mirror-clock completion P18M is ILL-POSED wherever Q < 1 (HCK1 A4/A5), and states with Q < 1 really exist around galaxies and in voids.
- A repair term (class J) exists, but only as a new assumption, and its junction is fragile.
- **Task:** find a holder that is well posed with Q < 1 allowed, or prove a no-go in Lean for a broader class.

### B2. S2b (galaxy equation on R^3)
- Proved so far:
  - uniqueness in the deep-MOND decay class (SOB1 A6);
  - weak local existence MODULO PoincareWirtinger (SOB1 A9).
- Open:
  - prove Poincare–Wirtinger on a cube in Lean;
  - DeepMONDDecay, the pointwise decay that uniqueness needs;
  - C^1 regularity of the weak solution.
- **DONE:** S2b EXISTENCE + UNIQUENESS ON R^3 with no named Prop, or a named list of what Mathlib lacks.

### B3. S14b (perturbation health on R^3)
- Proved (ELV1 A3–A6):
  - energy conservation and positivity;
  - flat Hardy;
  - Morawetz for Minkowski and the uniform host, on a witnessed window class;
  - no growing mode;
  - exterior log-Hardy for the galaxy.
- Weighted Hardy for the galaxy FAILS on R^3 (Lean no-go).
- Open:
  - energy conservation at the galaxy centre: galG is continuous but not C^1, so it needs a weak form;
  - local energy decay for the galaxy;
  - finite propagation speed.

### B4. The law's own potential is not covered by the stationarity theorems
- FEQ1.frw_field_equations, HIL1.total_action_stationary, FEQ1.hole_total_stationary and BHW1.wide_total_stationary all assume `Continuous W` on the whole real line.
- The law's own SRA1.Wlaw is NOT continuous there.
- **Task:** prove local versions that cover Wlaw on its domain. This gap is now stated in the published v2 notes.

### B5. DRV1.scalar_healthy
- Its parameter range does not contain the action's own constants (KM1's map, PNX1's reading).
- **Task:** prove health at the action's actual constants, or prove it fails there.

### B6. Slip: finish what SLP1 left open
- SLP1 (f977096166) and Astra's Radial.lean prove that the radial equation forces c = 0 at first order.
- Still open:
  - derive the unfixed-chart density from HIL1/BHS1 in Lean (today only sympy covers it);
  - lift the static A variation to a compactly supported one;
  - add the baryon radial pressure and the gamma term;
  - check the lensing half-sum Phi' + Lambda r/4 before using it for lensing.

### B7. S18 (black hole) remaining items
- The Novikov/Kruskal extension through the bifurcation sphere. The PG clock cannot reach it (BHS1 A10).
- An atlas for r = 0 and the axis.
- Lambda > 0 bifurcation spheres.
- Non-static clocks.

## C. Postulates only data can decide
- P14 (Newton inside L*): (A) cannot derive it, because P = 0 is not a state of its P-sector (HCK1 A3, Lean L3).
- P16.
- kappa = 1/2: data cannot decide it yet; a gate would need about 4% on a0 (KGD1).
- G2 (wide binaries): KMS1 predicts exactly Newton. Under PRX1 a Newton-side result RETIRES G2 and passes G15. Wait for eligible post-DR4 data, and NEVER edit the frozen Gaia DR4 pre-registration.
