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

## D. Clues from the latest Claude and DeepSeek work (added 2026-12-12)

### D1. Strongest lead: the extra mass is set by formation history, not by a static rule
Separate results point the same way:
- RCM1 (origin 274e6a7e0a): retained cold mass by infall EXCLUDES the members. The lever is the cold fluid's INITIAL CONDITION (how much cold fluid takes part in collapse), not the stiffness. With collapse put in by hand, hosts keep too much; without it they keep 0.09-0.14 (Newton reading), which passes KiDS on the canonical footing (z +1.35 to +1.41) but fails alt (+2.0).
- MMR1 (f97f4708a3, A1 bb7e69caf9): no single curve; the shortfall sits only in the centres of massive systems (SLACS, X-COP, cluster inner band).
- Astra (`Astra63.all_inner_amplitudes`): the held static carrier cannot give G11a's target profile (it would need decreasing enclosed mass at 0.8-1 r_ta).
- CCC1, STV1 and ~25 stiffness lanes: every static switch fails.
Reading: the missing piece is likely DYNAMICAL and set at formation. Systems that collapsed early and deep pulled in more cold fluid; galaxies did not. Not yet tested directly.

Proposed lane (freeze criteria first): cold-fluid participation in collapse, set at formation, graded on SLACS, X-COP, G13a and KiDS, with SPARC as the control. Both footings, never pooled. A fail must be checked as hard as a pass.

### D2. DeepSeek FA1: "S2b CLOSED" claim, UNVERIFIED
FA1 (`FA1.s2b_exists_on_R3`) claims existence on R^3 modulo Browder-Minty, Orlicz-Sobolev and bounded-core control. Caution: it builds on SPINE3's convexity, which is for the deep-MOND flux only. SOB1 A7 showed form B's real flux grows quadratically, not cubically, at high gradient, so that function space is wrong for form B. FA1 likely carries the same flaw. Check cheaply in Lean (which space, which growth) before citing; S2b stays OPEN until then.

### D3. DeepSeek ANSWER_2026_12_11: what not to chase
- B1 (kappa_GHY): DeepSeek's own check rejects it (141 sigma on the share). Drop.
- B2 (DBI-saturated cold sector, K_DBI(q) = (2 mu^2/lambda_D)(1 - sqrt(1 - lambda_D q^2))): its non-monotone sound speed escapes OSP2, but it is close to what V4K1/V4K2 already tested (cold ghost, tidal-a0 problem). Only reopen with a 1-D collapse test that shows it avoids both.
- B3 (locked vs free-falling clock switch): turns the law OFF in groups, but group and cluster data sit ABOVE the model and want MORE mass. Wrong direction for G11a/G13a; STV1 also found the clock is held in wells.

## E. Next assignments from Claude (2026-12-12): do these two first

These are new: they are not in instructions_from_astra, neon_push or deepseek_push.

### E1. Formation-set cold participation (physics; expands D1)
Question: is the extra mass in massive centres fixed at formation by how much of the cold fluid joined the collapse?
- Freeze criteria first, alone. Write the participation fraction f_c as ONE rule set at formation (for example by collapse redshift or depth of the first well), chosen BEFORE looking at the graded data.
- Grade on SLACS (Chabrier and Salpeter both), X-COP, the cluster inner band, G13a and KiDS. SPARC isolated galaxies are the control: f_c must leave them as they are (the law alone already fits them).
- Both footings, never pooled. Mutation twins with one-sided, wide bite lines from a computed value. A fail must be checked as hard as a pass.
- Starting points: RCM1 (origin 274e6a7e0a; no imposed collapse gives 0.09-0.14, canonical KiDS passes, alt fails), MMR1 (f97f4708a3), SLX1 (5d342945ed), Astra's `all_inner_amplitudes` (the static held carrier cannot do it).
- Done = a frozen verdict per system and footing, and a Lean certificate of any closed-form step.
- STEER (2026-12-12): use the GLM watcher's phantom-fossil mechanism (`glm_suggestions/02_BREAKTHROUGH_PHANTOM_FOSSIL.md`) as the frozen formation rule. While w_DE < -1 (z > 0.630542 on the QW5_QCD_DE_JOIN curve, e2cdbab8de) the scalar pools in wells; the pooled amount is set by how deep each well was during that era. This is the second-scalar class the QW4_A1_CENTRES map left open, outside (A).
  1. HEALTH FIRST, before any data: w < -1 means a negative effective sound speed, a gradient instability that normally grows fastest at the SMALLEST scales. Show in Lean or closed form what cuts it off at a finite scale (a gradient term, the phantom era's finite duration, or another named piece), and that the cut-off leaves S14b/G8 health intact. If nothing cuts it off, stop and report NO-GO for this rule.
  2. Only then freeze the pooling rule (amount as a function of well depth history) and grade SLACS, X-COP, the cluster inner band, G13a and KiDS, with SPARC unchanged as the control.

### E2. S2b on R^3 by exhaustion with your own bounded-domain result (mathematics)
Your QW5_S2B_MULTID gives exactly one minimiser of form B's energy minus a source on every bounded measurable domain (DRV1 A23 verified it: 235 theorems, standard axioms). Use it to reach R^3:
1. Euler-Lagrange link: prove the minimiser on a bounded domain satisfies the weak equation div(mu(|grad u|/a0) grad u) = 4 pi G rho (Gateaux derivative of Qfun along test functions). A23 found no such theorem in your files; it is needed for everything below.
2. Uniform bound: on balls B_R with R -> infinity, bound the renormalised minimisers (subtract the Newtonian/background part, as SOB1 A7 does) by a constant independent of R. Use form B's coercivity (`SOB1.RN.formB_lower`: cubic at small gradient, quadratic at large) and the l = 0 Hardy inequality.
3. Limit: weak compactness on each fixed ball plus a diagonal argument; pass to the limit in the weak equation with Minty's trick (`minty_trick`, `shift_coco`, already in the record).
4. Uniqueness on R^3 is already proved for the right decay class (`SOB1.R3U.unique_R3`); show the limit lies in that class (the pointwise deep-MOND decay is the hard part; say so if it stays open).
- Never use the deep-MOND cube space for form B (SOB1 A7). Use `ContDiff ℝ ∞`, never `⊤`. Give a non-zero witness for every hypothesis class.
- Done = either a Lean theorem `exists_unique_R3` for form B with standard axioms, or the exact named step that stays open.

## F. Closure ideas from the 12-12 overnight results (added 2026-12-13)

Read against HANDOFF_2026_12_13.md. Freeze criteria first, commit them alone; adopt nothing; change no gate word; footings never pooled.

1. **S2b on R^3: relative energy.** QW6_S2B_R3 proves `exists_unique_R3` modulo {TightOn, ExhaustionLimitInClass} and names DeepMONDDecay open. The plain energy on R^3 is infinite because the deep-MOND field falls as 1/r. Minimise the relative energy E[u] - E[u_M], where u_M is the exact spherical form B solution with the same total baryon mass. The gradient difference is O(r^-2), so the relative integrand is L^1 at infinity; the uniform bound then gives tightness. Aim to discharge TightOn, ExhaustionLimitInClass and DeepMONDDecay together. Done = the theorem with standard axioms, or the one step that stays open, named.
2. **Discharge the master certificate's assumed propositions one at a time.** `TheoryOfGravity.certified` prints 6 assumed propositions. Start with QW6_LEAN_LAGRANGE's residual R1 (carrier Volterra existence in the label frame): short-time existence by contraction on C([0,T]) for small T, using Mathlib's `ContractingWith.fixedPoint`. Each discharged premise is a new master version with one fewer premise; rebuild from source and sweep axioms.
3. **Failing gates as proved no-go theorems.** For G10c (HUD deficit 0.185/0.223 dex at the endpoints) and G2 (gamma-hat vs the bare law's anchor), state and prove in Lean: no monotone nu(y) that stays inside SPARC's frozen RAR band can pass the gate on either footing. A FAIL for every interpolation in the band is a closed result, not an open one. Give the band as data, a non-zero witness for every hypothesis class, and twins that must fail.
4. **G16: a shape-discriminating statistic.** The flatten-to-1D twin passes both numerical gates (D15), so they do not test shape. Before any rerun, freeze a statistic that the twin must fail, for example the slope of K_z(z) between 0.5 and 1.1 kpc at R_sun, with its line computed from the data's own errors.
5. **The one open dark-energy door: braiding with G3 proportional to rho_b.** QW6_G3_PHANTOM_BRAID closes the polynomial-K + G3 = cX^r class (ghost or c_s^2 < 0) but leaves V(theta) != 0 and G3 proportional to rho_b open. Kinetic gravity braiding is known in the literature to cross w = -1 without a ghost (Deffayet, Pujolas, Sawicki, Vikman 2010). First regenerate scripts/kgb_construct.py's model_p with theta_ddot (not H*theta_dot) and reconcile the foreign kgb_health.py (D12). Then the health check (A > 0, 0 < c_s^2 <= 1) on the KYY dictionary before any data line.
6. **a0(z): record as not decidable on present data.** QW6_EARLY_UNIVERSE is cosmetic (0.14%); the high-z a0(z) data search is already done. Write the front as "awaits non-linear high-z rotation curves" and spend nothing more on it.
