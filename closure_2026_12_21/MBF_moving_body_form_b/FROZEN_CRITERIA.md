# MBF: does form B keep its law for a body moving through its clock field? Frozen criteria (2026-12-21)

Opened on Carl's decision of 2026-12-21 (`CARLS_DECISION_2026-12-21_MOVING_BODY_SOLUTION.md`, committed alone first).
Information only. **This lane moves no gate word by itself and adopts nothing.** It does not edit README, STANDING, the
flagship, the website or other sessions' folders. kappa = 1/2, 5.41 and L* FITTED. Footings (canonical a0 = 9.3603e-11,
alt 1.1312e-10 m/s^2) never pooled. No dark-matter particle. This file is committed alone, before any MBF script or number.

## 1. The theory, exactly as adopted

From `covariant_push_2026_10_22/V3_FULL_PICTURE.md`:
- line 3: v3s is v3 with the switched stiffness -(gamma_L/2)[max(D.P, 0)]^2 (adopted 2026-10-23, lane X3);
- line 25, the action: S = (c^3/16 pi G) Int sqrt(-g)[R - 2 J(Y) + 2 K(Q)] - (gamma_L/2) Int sqrt(-g)(D_i P^i)^2 + S_m[g, matter],
  with the switch of line 3;
- lines 27-37: beta = 0, eta = 0 (lines 27-29); J = Lambda - 2 a_geo^2[u - ln(1 + u)], u = sqrt(Y)/a_geo; K(Q) = mu_K^2 (Q - 1)^2;
  gamma_L = K L*^2/2; a0 = kappa c sqrt(G rho_Lambda);
- line 47, static limit: div[mu(|grad psi|/a0) grad psi] + mu_K^2 psi = 4 pi G rho_b, mu(x) = x/(1 + x), phi = psi;
- lines 53-56, weak-field dynamics: Xi = phi - sigma-dot + |grad sigma|^2/2; 4 pi G rho_tau = -[div(J_Y grad Xi) + mu_K^2 Xi];
  lap phi = 4 pi G (rho_b + rho_tau); D v_tau/Dt = -grad phi + grad Xi; D v_b/Dt = -grad phi.

Form B's six rules: `closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md` lines 14-31 (rule 4: the law
where the clock stands; rule 3: cold dust where it falls; rules 5 and 6 are rules, not solutions of the action).

mu_K: the record uses more than one value (V3_FULL_PICTURE line 40 lists it as free, bounded above by 10 per Mpc and by isolated-galaxy lensing at 0.1 per Mpc; X15 uses 0.1 per Mpc;
SFR1 and SHO30 use P9, 1e9 per Mpc). The lane grades mu_K = 0, 0.1 per Mpc and 1e9 per Mpc and gives the word per value.
If the six rules or the action fix something the weak-field system above does not, the lane says so and uses the action.

## 2. What is known before any MBF number (not blind)

- **X15** (`rebuild_2026_10_22/X15_c1_preferred_frame/`), quoted in V3_FULL_PICTURE lines 277-278: at beta = 0 a moving source does
  not carry its hedgehog; for any k.w != 0 the linear solution is GR with the bare G; the limits beta -> 0+ and w -> 0 do not
  commute; a beta term restores the carried hedgehog for motion slower than c_A.
- **H5 A2-A5 and O1** (`rebuild_2026_10_22/O1_ownership_action/`), V3_FULL_PICTURE lines 269-276: in the literal single-stream reading a system
  moving at V through a held clock is in the static branch only inside r_cap = 2 G M_b / V^2; outside, psi -> phi_N.
  Velocity screening alone passes Cassini, the outer globulars, TDGs / DF2 and the isolated RAR, and fails satellites and UDGs.
- **X10, X14** (lines 269-300): a moving mass focuses the clock's flow into a wake caustic behind it within a few Gyr.
- **SFR1 A5** (`closure_2026_12_08/SFR1_filter_relativistic_lift/`): every static solution on record takes the clock at rest in the body's frame; no co-moving solution is on record.
- **HSX2:** in the reduced quadratic model, any lambda = 0 theory gives G_eff -> 0 for a moving source.

The lane must re-derive these, confirm or correct each, and say which reading form B's frozen equations actually give.

## 3. Set-up

- **S1, point mass** M moving at constant velocity w through a uniform clock background at rest (clock flow unperturbed far
  away). Masses: 1 Msun (radii 1 to 100 kAU; Galactic external field 1.778e-10 m/s^2 included as on record) and 1e10, 1e11
  Msun (radii 1 to 100 kpc, isolated and with a 0.01 a0 external field).
- **S2, extended body:** an exponential disc or Plummer sphere of 1e10 and 1e11 Msun (scale 3 kpc), (a) entering a clock at
  rest, and (b) carrying its own held clock (the static held solution, Galilean-boosted with the body) through a clock at rest.
- **Speeds:** 0, 10, 46, 100, 150, 230, 300, 370, 450, 600 and 1000 km/s, refined to 10 per cent wherever a word changes.
- **Order of work:** linear order first, analytically (Fourier in the body's frame, k.w = omega); then the non-linear deep
  regime numerically, time-dependent, from both starting states, until a steady state is reached or 10 Gyr (galaxies) /
  10 orbital times (Solar mass) have passed. The stationary equation alone does not decide.

## 4. Observable and words

Observable: the radial force on test particles in the body's frame, averaged over directions and also given along and
across w, compared with the static law at the same radius on the same footing. f(r, w) = (g - g_N)/(g_static - g_N), the
share of the law's extra pull that survives the motion.

Words, per footing and per mu_K value (lines fixed now):
- **LAW-SURVIVES-MOTION:** f >= 0.9 at every radius where the static extra pull exceeds 10 per cent of Newton, at every
  speed up to 600 km/s, for S1 and S2, in a steady state that the time-dependent run reaches.
- **LAW-LOST-ABOVE-v:** a speed v_t(r, M) exists with f < 0.5 for w > v_t. The word carries v_t as a function of r and M
  (and whether it is sqrt(2GM/r) or another scale), and the speeds at which f >= 0.9.
- **LAW-WEAKENED:** neither of the above (0.5 <= f < 0.9 over a range that matters, with no clean threshold).
- **NO STEADY STATE:** the time-dependent run does not settle within the times of section 3 (for example a caustic forms);
  the word carries the time and the f reached before it.
- **NOT EVALUABLE:** with exactly what is missing.

## 5. Rows each word would touch (the lane states it; no word moves here)

Form B passes G1, G3-G9, G12, G13a (FRAGILE) and G14 on both footings. For each, the lane says whether the pass used a
static solution of a body that moves relative to the clock frame and, if the word is LAW-LOST-ABOVE-v, LAW-WEAKENED or
NO STEADY STATE, by how much the moving solution changes the row's deciding number. Rows built on galaxies, clusters or
globular clusters moving through a host or the cosmic frame (G6, G10a's SPARC part, G11a, G12, G13a) are checked first;
structural rows (G4, G5, G7, G8, G9) and the linear cosmological row G14 are checked for whether motion enters at all.

## 6. Then

- **If LAW-SURVIVES-MOTION (each footing):** grade HSX's open door (form B's clock-borne cold dark energy plus a stabiliser
  acting only below about 200 AU) with this solution on all seventeen rows, count its fitted numbers against form B's
  three, and only if it survives state a sealed Gaia DR5 wide-binary prediction with the margin that would kill it.
- **Otherwise:** verify the loss as hard as a win (two independent derivations, controls, convergence); report the rows of
  section 5 and their changes; find the smallest change to the action that restores the law (for example a beta or lambda
  K^2 term, with its health against C5 and HSX1), information only.

## 7. Controls and the independent check

- **C1:** at w = 0 the static law of line 47 is recovered to 1 per cent on each footing.
- **C2:** with HSX2's simplifications switched on (its reduced quadratic action, no K(Q) dynamics as there), HSX2's
  G_eff -> 0 is recovered; the difference between that model and form B's equations is located term by term.
- **C3:** X15's linear statement and H5's r_cap are reproduced or corrected, with the reason.
- **C4:** a Galilean check: the static solution with its held clock boosted with the body must be a steady solution of
  the equations in the body's frame if the equations are Galilean invariant; if not, the lane says which term breaks it.
- **Independent check (MBF2):** a separate Opus agent derives and solves S1 from the action and the equations of section 1
  without reading MBF1's folder, code or numbers. The two are compared by the lead before any word is written. Agreement
  lines: f within 0.05 (absolute) at the graded points and v_t within 10 per cent. A disagreement is resolved by finding
  the term responsible, never by averaging.
- Lean: a certificate for the analytic linear step and a MUTATE twin in which every altered statement fails. Every script
  has a MUTATE mode written to separate output files.

## 8. Lanes and rules

| lane | folder | writer |
|---|---|---|
| MBF1 | `MBF1_solution/` | agent: the main solution, sections 3-6 |
| MBF2 | `MBF2_blind_check/` | agent: independent S1 derivation, blind to MBF1 |
| result | `RESULT.md` | lead: comparison, word, rows |

Each agent writes `CANDIDATES.md` before any number and commits it alone with an explicit path. Single processes under
`nice -n 10`, at most 4 GB, at most about 60 minutes each; `df -h` before writing over 100 MB; no downloads or data
fetches. Explicit-path commits only; no history rewriting; the lead pushes the finished lane with the replay tool.
No quotation of Carl's chat words; "Carl's", never "owner"; no home paths in files.
