# FPP1 Phase 0: the axiom / failure matrix (2026-12-07)

Phase 0 ONLY of a proposed first-principles programme. It maps the record's theory kills to the assumption that caused
them and lists the cells of theory space no record theorem closes. It proposes no Lagrangian, sets no kill criteria,
runs no script and reads no data. Phase 1 is not started.

kappa = 1/2 FITTED. Footings never pooled: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2. Form B, rule 6 and P9
stay ADOPTED. Cold dark energy is a gravitating field component, never a particle. Not theory closed. Nothing here says
the data favour the framework or LCDM. **Adopts nothing.** Any word on the record changes only by a dated owner decision.

**Id.** The programme was proposed as "FP1". That id is taken: `real_research/derivation_chain_2026/FP1_static_sector`
(the FP0-FP19 derivation chain). This file uses the free id **FPP1** (no file or commit on the record carried it).

**Source of the programme.** An outside model (Neon) wrote it; the owner pasted it as his request. Every claim it makes
about the record is checked below against the record's own files. Quotes come from the files named. Hashes are the
commit on **origin/main** that last touched the quoted file (local main is diverged from origin by design, so local
hashes differ). An index or memory line is never used as a source.

---

## 1. Neon's standing inputs, checked

| Neon's input | record | mark |
|---|---|---|
| the law g^2/(a0 + g) = g_N | `STANDING.md` item 1 (9b51113456): "the law g²/(a₀ + g) = g_Newton with a₀ = ½ c √(G ρ_DE)"; RSM1 K0 (310f9a2b1a): "nu(y) = 1/2 + sqrt(1/4 + 1/y), i.e. g^2 / (a0 + g) = g_N" | CONFIRMED |
| EQN1: Lambda = 32 pi a0^2 / c^4, published, DOI 10.5281/zenodo.24900125 | `EQN1_record.json` (d7f156c503): "doi": "10.5281/zenodo.24900125"; the .tex: "Λ = 32π a₀²/c⁴ (the postulate)", "A postulate and its consequences. Not a derivation: the one half was first found by fitting." | CONFIRMED, with a scope note: EQN1 uses rho_Lambda, i.e. the **canonical** footing. On the alt footing (rho_total, `STANDING.md`:553) Lambda = 32 pi a0^2/c^4 does not hold as written. EQN1 is a labelled postulate, not a derivation. |
| kappa = 1/2 FITTED | `STANDING.md`:156 "kappa = 1/2 and the share 5.41 FITTED"; EQN1 "The coefficient one half is FITTED and stays FITTED" | CONFIRMED. Neon omits the second fitted constant, the share 5.41. |
| footings never pooled, 9.3603e-11 / 1.1312e-10 | RSM1 K0: 9.360324825027975e-11 / 1.1312035414413022e-10; JCL1 (468167dba3), BCS1 (ff652c3e84) the same | CONFIRMED |

Not in Neon's inputs, and needed: **form B is the record's adopted form** (`STANDING.md` item 1, owner decision
2026-11-09), bounded by BCS1 (adopted 2026-11-15), with its health gate G8 graded by the owner's G8 package
(`OWNER_DECISION_2026-12-04_G8_PACKAGE.md`, 21f11e37cc) and its relativistic statement RTS1
(`FORM_B_RELATIVISTIC_THEORY.md`, 2b331f486b): "Gravity is general relativity plus a preferred slicing of spacetime: a
clock field, the khronon tau." RTS1 says it is "complete as a specification. It is not a derived theory." The
STANDING.md text itself does not mention G8 or RTS1; they live in their own files.

---

## 2. The axes, and where form B sits

| axis | values |
|---|---|
| 1 time | T-loc (time-local action) / T-nl (time-nonlocal: orbit or history functionals) |
| 2 space | S-loc (local, possibly with instantaneous elliptic constraints) / S-nl (spatially or covariantly nonlocal operators, e.g. box^-1) |
| 3 geometry | Riem (Riemannian metric, Levi-Civita) / Fins (Finsler) / MAff (metric-affine: independent connection, torsion, non-metricity) |
| 4 dynamics | MG (metric equation modified) / MI (inertia modified, metric = GR of baryons) / MGMI (both) / GRT (exact GR + an extra conserved vacuum-response stress tensor) |
| 5 budget | 1C (single component: baryons + law) / DE2 (a0 tied to dark energy and/or a second, dark-energy-sourced component) |

**Form B's cell: T-loc / S-loc (with instantaneous constraints on each slice) / Riem / MG (GR + khronon + polarization
field) / DE2** (a0 = (1/2) c sqrt(G rho_DE); cold dark energy 5.41 x baryons). Note: any Lagrangian field theory with
extra fields can be rewritten as GR plus the conserved stress tensor of those fields, so form B is also a member of GRT
in that loose sense. GRT is a distinct cell only when the extra tensor is not the stress tensor of an action's fields
(section 5, cell O4).

---

## 3. The kill table

"Theorem" = the record's result holds for every member of the cell (a proof or a structural argument whose
hypotheses define the cell). "Instance" = one construction, one menu, or one parameter choice was graded. "Fragile" =
the record itself flags the word as fragile or post hoc.

| # | lane, origin commit | the record's words (quoted) | cell ruled out | kind |
|---|---|---|---|---|
| K1 | Milgrom 1994 theorem, as cited in ARA4 RESULT (d1c044f7d6) | "no covariant LOCAL action: Milgrom's 1994 theorem forces time nonlocality" | T-loc / MI (any Galilean-invariant local MI action that gives MOND) | **Theorem** (published, law-independent) |
| K2 | `STANDING.md`:1165 (9b51113456), dated 2026-07-30 | "(2) Local, F of the scalar first moment: ... the acceleration Hessian is **indefinite**, i.e. Ostrogradsky-unstable. (3) Local + degenerate (F linear in ‖a‖, the unique escape): deep-MOND branch only" | T-loc / MI via acceleration-dependent actions | **Theorem** for that class. Scope: graded on the July relation g_obs^2 = g_bar^2 + a0 g_bar (`STANDING.md`:1173), not the standing law; the Ostrogradsky argument is structural, the numbers are not reusable |
| K3 | `STANDING.md`:1165 | "**General obstruction:** a fixed potential-independent kernel is diagonal in frequency by time-translation invariance; the law is diagonal in acceleration; A = Ω²R ties the labels, so no such action reproduces the law for all potentials" | T-nl / MI with a FIXED, potential-independent, time-translation-invariant kernel (Milgrom-1994 velocity-bilinear class) | **Theorem** for that subclass (same law-scope note as K2). Leaves open: potential-dependent / nonlinear / state-dependent nonlocal kernels |
| K4 | ARA4 RESULT (d1c044f7d6); `prep_2026/mi_lensing_final/SYNTHESIS.md` (f8f6800206); MIN1 README (0de5d93026) | ARA4: "In every modified-inertia formulation in print the metric stays sourced by baryons and light has no inertia to modify, so lensing mass = baryonic mass while dynamical mass = nu x baryonic mass ... M_dyn/M_lens = 6.44 against an observed 1.0-1.3 (about 21 sigma)". mi_lensing_final: "contains no O(ν) structure anywhere: every term is an O(K) ≤ 1 dressing" | pure MI (any time axis) with the metric sourced by baryons only | **Theorem** in structure for pure MI with a baryon-only metric (light has no inertia). The total-stress calculation (frame-constraint legs) is one action: **Instance** for "MI plus the stress of its own frame field" |
| K5 | `prep_2026/mi_lensing_completion/SYNTHESIS.md`:20 (15fce6a2da) | "SHARPENED-NO-GO (as modified inertia) + COMPLETED-AS-MG (a₀ free) as the constructive partial" | covariant MI completions that recover lensing | **Instance** (the record's v1-v11 MI actions; RETRACTIONS.md:91 "the prefactor is the Frenet torsion") |
| K6 | HOLD1 LEDGER (12977206bd), H2 (a) | "in general an L_eff analytic in g^2 has an even deep power n >= 4, and flat curves need n = 3. The deep law requires a term non-analytic in g^2 (\|g\|^3)" | S-loc / T-loc / Riem / MG static sectors whose Lagrangian is analytic (smooth polynomial / power series) in g^2 | **Theorem** for static, one-scale, analytic L_eff (structural, sympy-checked). Form B escapes it by choice (W in \|P\| is non-analytic) |
| K7 | RTS1 (2b331f486b) and the G8 package (21f11e37cc) | RTS1: "Read against the light cone it FAILS, for form B and its whole family, and that line is printed beside the word." G8 is graded PASSES "by one global time" by owner decision, "criterion chosen after grading" | S-loc with instantaneous constraints on each slice (form B's family), IF causality is graded by the light cone | **Theorem-level for the family, under the light-cone criterion only.** Under the adopted G8 package it is a PASS. Not a record kill |
| K8 | QX11 README (1883bb4d2e), SPD1 (f1313a37c3), QMD1 (7661d88e9b), THK1 (67846afcff) | QX11: "FG1's tilt row FAILS on the canonical footing (+0.170 vs \|t\| <= 0.15); passes alt". QMD1: "G10b canonical: tilt +0.180 (AQUAL +0.170). FAILS ... Alt +0.090 ... PASSES"; "No tilt reading is resolved (bootstrap sd 0.09-0.12); the line has no error on it". THK1: "+0.220 ... G10b FAILS canonical, PASSES alt" | S-loc / Riem / MG field completions of the law (AQUAL and QUMOND) in thin and thick discs, **canonical footing** | **Instance** (two field equations, one gate, one footing; no reading resolved). Form B's static limit is this AQUAL field (QX11: "the action's exact AQUAL solution"), so the fail is charged to form B itself (ARA3: form B FAILS G10) |
| K9 | MIN1 README (0de5d93026) | "modified inertia = the algebraic law on circular orbits"; tilt "+0.020 / -0.020, G10b passes both"; row Z "share 0.847 canonical / 0.843 alt"; "g_BM DOES NOT REPRODUCE the canonical exact tilt (+0.270 vs +0.170)". Frozen words: "part A GRADER FAILED" (D1 post result) | none; it locates the K8 deficit (the vertical field at the plane) and shows MI passes G10b where MG fails | information; MI's pass is paid for by K4 |
| K10 | D0PN1 (3e9764d455), D0PN2 (254aae4de3), D0PN3 (3415ceafb1) | D0PN1: "**H2 DIVERGES AS 1/c2**"; "**NO SLOW-MOTION LIMIT AT c2 = 0; the PPN expansion does not exist there**". D0PN2: "TUNED". D0PN3: "**CHERENKOV FAILS**"; "No corner of Form D0 graded here passes alpha_1, alpha_2, GW170817 and Cherenkov together." "Form D0 is NOT a record form." | Form D0 = zero-condensate AeST with c2 = 0, as pasted | **Instance** (one construction, its graded corners) |
| K11 | ARA3 family F RESULT (7ac8095eb5) | "G1 FAILS (every healthy member: 6.13x / 6.89x Park at the one-field end f_G -> 0, rising monotonically to 22.0x / 27.3x at f_G = 0.96)" | AeST m_x -> 0 / TeVeS two-field limit carrying the RAR kernel | **Theorem within the family as parametrised** (every healthy f_G). Scope: graded with nu_RAR, not the standing law |
| K12 | BMX1 README (d12cbc1c27) | "Milgrom's own main choice alpha + beta = 0 ... has a ghost graviton at every background, whatever M is: det = -beta^2"; alpha = beta = 1 "is healthy in the tensor sector, but ... strongly coupled"; "AX1's G2a Cassini failure of the law's nu inside BIMOND is unchanged, so BIMOND stays FAIL"; "The paste's 'wrong-sign zero-speed d_0z ghost' is not supported." | BIMOND (bimetric MG) | alpha + beta = 0: **Theorem** (every background). alpha = beta = 1: strong coupling, not a ghost. BIMOND as a class: FAIL via AX1 Cassini (with the law's nu) |
| K13 | TCN1 RESULT (ce70a560d6) | "CLASS CLOSED (theta-coupled, beta > 0) [FRAGILE at k = 0.1, as Q3]"; "V3S UNTOUCHED" | khronon actions coupled to the expansion theta with beta > 0 | **Theorem in its reduced model, flagged FRAGILE** by the record (a post hoc full-FRW run puts k = 0.1 h/Mpc at N = 8.35 < 10) |
| K14 | ARA2 README (1aefba4dbf); ARA3 family N | ARA2: "**The construction fails.** ... it fails the Solar System"; family N: "the khronon's non-stationary response does not break the lock" | the bare law on a dynamical clock without screening | **Instance** (ARA2's couplings beta = lambda = 0) |
| K15 | `STANDING.md`:1172 (liability 0, 2026-07-30); AZ12 RESULT (6755759ea2) | STANDING: "the exact law is excluded by the inner-planet ephemerides"; AZ12: "Saturn ... Z=6.983944 / 11.329246, with margins 2-Z=-4.983944 / -9.329246 (canonical / alt)" | any cell in which the law holds unscreened at Solar-System accelerations | **Theorem in structure** (the law's 1 - mu ~ 1/x tail does not decay). Form B escapes by its screening length L* (RTS1) |
| K16 | JCL1 (468167dba3); NO-GO note v1.2 DOI 10.5281/zenodo.24651726 via `STANDING.md` item 2 | STANDING: "within Newtonian order and spherical symmetry, the law cannot be the counted-once halo of a conserved cold field". JCL1: "**The joint is CLOSED in the member sense: it is NOT CONSTRUCTIBLE in form B's action family.**" "It is not a theorem about every term anyone could ever write." | DE2 cells where the law's halo is a conserved cold field counted once (rule 6 built dynamically) | NO-GO: **Theorem** under its hypotheses (Newtonian order, spherical). JCL1: **member sense only**, explicitly not a theorem |
| K17 | AOC1 RESULT (c38b0d957f); AOC2 RESULT (16e5592bb4) | AOC1: "**AOC1: NONE.**" and "It does not show that no ingredient exists. It covers eight one-ingredient changes, and T1 only on a frozen menu". AOC2: "**AOC2: NONE.**" | deriving kappa from one added ingredient in form B's family | **Instance** (a menu). The record says so itself |
| K18 | VR1 RESULT (f0e68c6045); CQ4 README (6b1a45c500) | VR1: "**NO IDENTITY**"; Lean `half_not_derivable` "rules out deriving kappa from einstein + friedmann + tie + fourform". CQ4: "TIE BY HAND (no gain over AX1)" | GRT-type vacuum-response or unimodular routes to kappa = 1/2 | VR1: **Theorem** for its premise set (kappa not derivable from those four); the four candidates are a menu. CQ4: **Instance** |
| K19 | PA6 WEYL_NONLOCAL_AUDIT (a5935fba2a), quarantined Path A, "POST HOC, information only" | "A version with no ghost can only **weaken** gravity at large distance, never strengthen it ... A version that strengthens gravity carries a negative-residue (ghost) spin-2 mode" | S-nl / Riem / MG with a Weyl-squared nonlocal operator C f(box) C | **Theorem at static weak-field order for C f(box) C**, post hoc. Says nothing about Ricci-type nonlocal operators (R box^-1 R, Deser-Woodard) |
| K20 | PA14 RESULT (0824937ab9), quarantined Path A | "**Frozen word: NOT EVALUABLE**"; "**Via D1 (POST-RESULT): NO REGISTERED MEDIUM-FORMED ROW PASSES G* ON HALF A**, on both footings" | dark-medium halos (Path A, a particle-lifted quarantine) formed by self-similar infall at 6.41 x baryons | **Instance**, post result |
| K21 | PA12 RESULT (572c404731), quarantined Path A | "## Word (both footings; halo rows use no a0): NOT EVALUABLE (grader not trusted)"; "No DS word is read" | none (no word) | no kill |

---

## 4. Neon's ban list, verified

| Neon's item | mark | what the record shows |
|---|---|---|
| AeST / Form D0 / Einstein-aether dead: D0PN1 1/v singularity, alpha_2 ~ 1/c_2, Cherenkov | **OVERSTATED** | Form D0 itself: CONFIRMED (K10: "DIVERGES AS 1/c2", "NO SLOW-MOTION LIMIT AT c2 = 0", "CHERENKOV FAILS"; D0PN2 "TUNED"). But D0PN1-3 grade one construction, "Form D0 (zero-condensate AeST, as pasted)", which "is NOT a record form", and D0PN3 says "No corner of Form D0 graded here". AeST in general is not killed by these lanes; its m_x -> 0 two-field limit fails G1 by ARA3 family F (K11, with nu_RAR). "Einstein-aether" as a class is **not** dead on the record, and saying so would hit form B: form B is GR plus a hypersurface-orthogonal clock (khronon), the Einstein-aether family's khronometric member, adopted. |
| BIMOND: BMX1 ghost on MOND backgrounds | **OVERSTATED** | The ghost is for Milgrom's main choice alpha + beta = 0 only (every background). alpha = beta = 1 is TT-healthy but strongly coupled. BMX1 says the paste's d_0z ghost "is not supported". BIMOND stays FAIL on the record, but by AX1's Cassini row, not by a universal ghost (K12). |
| "Real khronon Form B with A^mu only, R_Phi^2 L_kh multipliers, or smooth Cartesian U(1) polynomials": G0 fold, parity \|g\|^3, Ostrogradsky | **NOT FOUND** as worded | No record file uses these phrases ("A^mu only", "R_Phi^2", "L_kh", "smooth Cartesian U(1) polynomials") as a kill. Nearest record results: HOLD1 (K6) shows an L_eff analytic in g^2 cannot give the deep law, which needs \|g\|^3 (this is the "parity \|g\|^3" content, and it covers smooth polynomials); KYN1 (28a08d16d5) reads "FOLD FATAL" for acceleration-keyed stiffness; Ostrogradsky appears for local acceleration-dependent MI actions (K2), not for form B; TCN1 closes theta-coupled khronon actions, FRAGILE (K13). Form B itself has 6 gate FAILS in ARA3 (G0, G2, G8, G10, G11, G13), with G8 then graded PASSES by the owner's package. **No record file calls any branch of form B dead, and this matrix does not.** |
| Pure AQUAL/QUMOND dead: SPD1/QX11/QMD1/THK1 G10b | **OVERSTATED** | G10b FAILS on the **canonical** footing only (+0.170 AQUAL, +0.180 QUMOND, +0.220 thick discs) and PASSES on alt (+0.090, +0.090, +0.110). No reading is resolved (bootstrap sd 0.09-0.20); the line has no error on it (K8). QX8: "EXACT FIELD PASSES on both footings" for G10a. Form B's static limit is the AQUAL field, so this is a form-B fail, not a separate dead family. |
| "bare simple mu fails Cassini Q2 at +10 sigma and Saturn at -6322 mas/cy" | **NOT FOUND** (numbers) | Neither number appears on the record. The substance, that the unscreened law fails the Solar System, is on the record with other numbers: `STANDING.md`:1172 (inner-planet ephemerides; "Bare a0/2 is 1278x over" on the July relation), AZ12 Saturn Z = 6.98 / 11.33 (K15), ARA2 "it fails the Solar System" (K14). |
| Local 4D bulk kappa derivations dead: AOC1/AOC2 | **OVERSTATED** | Both read NONE, on a menu of eight one-ingredient changes (AOC1) and four horizon/boundary candidates (AOC2). AOC1: "It does not show that no ingredient exists." AOC2's criteria record that a pasted "8 pi bulk obstruction" is "not a theorem". |
| Elastic SIDM (PA12) dead | **OVERSTATED** | PA12's word is "NOT EVALUABLE (grader not trusted)"; "No DS word is read". No fail is on the record for PA12. |
| PA14 halos dead | **CONFIRMED, with its qualifiers** | Frozen word NOT EVALUABLE; "Via D1 (POST-RESULT): NO REGISTERED MEDIUM-FORMED ROW PASSES G* ON HALF A, on both footings". One construction (self-similar infall, 6.41 x baryons), quarantined Path A. |

Count over the eight rows: **CONFIRMED 1** (PA14, with qualifiers), **OVERSTATED 5**, **NOT FOUND 2**. Inside the
OVERSTATED rows, the narrow kills are confirmed as quoted (Form D0's 1/c2 and Cherenkov; BIMOND alpha + beta = 0;
canonical G10b).

**Milgrom arXiv:2610.21699.** Not in the record before this file. Checked on 2026-12-07 at arxiv.org/abs/2610.21699
(abstract page only, full text not read): "Mixed modified-gravity--modified-inertia MOND theories", M. Milgrom, v1 15 Oct
2026, astro-ph.GA. Per the abstract: a one-parameter family 0 <= eta <= 1 (eta = 0 pure modified gravity, eta = 1 pure
modified inertia); neither modified term alone gives MOND phenomenology; the kinetic and field equations carry different
interpolating functions, "neither of which have the standard deep-MOND limit"; the author calls the theories
"artificial". Cite it as existing, abstract-level only, PROVISIONAL.

---

## 5. The cells

Axis 3 (geometry) and axis 4 (dynamics) carry almost every kill; axes 1, 2 and 5 refine them. Cells are listed by
dynamics class. CLOSED = a record theorem (section 3) covers every member. HIT = only instances or fragile results.
OPEN = no record result. OCCUPIED = form B.

| cell | status | by |
|---|---|---|
| T-loc / S-loc / Riem / MI | **CLOSED** | K1 (Milgrom 1994), K2; and K4 for lensing |
| T-nl / any / Riem / pure MI, metric sourced by baryons only | **CLOSED** | K4 (lensing, structural); K3 also closes the fixed-kernel subclass for dynamics |
| T-loc / S-loc / Riem / MG, analytic in g^2 | **CLOSED** | K6 |
| T-loc / S-loc / Riem / MG, non-analytic, unscreened at high g | **CLOSED** | K15 |
| T-loc / S-loc (instantaneous constraints) / Riem / MG / DE2, screened (form B) | **OCCUPIED** | adopted form; fails G10b canonical (K8), G0, G2, G11, G13 (ARA3); light-cone FAILS printed beside G8 PASSES (K7); joint closed in member sense (K16) |
| T-loc / S-loc / Riem / MG, two-field AeST/TeVeS limit, Form D0, BIMOND, theta-coupled khronon | **HIT** | K10, K11 (family-wide as parametrised, nu_RAR), K12, K13 (fragile) |
| T-nl / S-loc / Riem / **MGMI** (mixed) | **OPEN** | nothing on the record; Milgrom 2610.21699 exists (abstract) |
| T-nl / any / Riem / MI with a potential- or state-dependent nonlocal kernel | **OPEN** for dynamics, but inherits K4 for lensing if the metric stays baryon-sourced | K3 covers fixed kernels only |
| T-loc / S-nl / Riem / MG, Weyl-type C f(box) C | **CLOSED at static weak-field order** (post hoc, quarantined lane) | K19 |
| T-loc / S-nl / Riem / MG, Ricci-type nonlocal (R box^-1 R, f(box^-1 R)) | **OPEN** | nothing on the record |
| any / any / **Fins** | **OPEN** | only a classification: `prep_2026/sigma_spread/MG_ZERO.md` (43b93e20c7) puts Finsler/SME as "a kinematic/**inertia** modification ... collapses to MI" in the sigma-spread context, not a kill |
| any / any / **MAff** (independent connection, torsion, non-metricity) | **OPEN** | nothing on the record ("Frenet torsion" in RETRACTIONS.md:91 is worldline torsion in MI actions, not connection torsion) |
| any / any / Riem / **GRT** with a non-Lagrangian conserved vacuum-response tensor | **OPEN** (kappa routes hit: K18) | VR1, CQ4 address kappa, not the galaxy law |
| DE2, law's halo = conserved cold field counted once | **CLOSED under Newtonian order + spherical symmetry** (NO-GO); member sense in form B's family | K16 |
| 1C vs DE2 otherwise | not a killing axis on the record; a0's tie to rho_DE is a postulate (EQN1), kappa FITTED | EQN1, KFP1 |

### Open cells and the cheapest symbolic test that would close each

| cell | cheapest symbolic test (one calculation, no data) | closes it if |
|---|---|---|
| O1 mixed MG-MI (T-nl / Riem / MGMI) | In the deep regime of an eta-family, write g_dyn = g_N nu_I nu_G-type split and the lensing field = the gravitational sector alone. Compute the lensing/dynamics ratio A(eta) symbolically, and the thin-disc tilt shift as eta goes 0 -> 1 (MG end +0.170, MI end +0.020 canonical, from K8/K9). | no eta gives A inside G11c's band (1.129 +- 0.206 canonical / 1.035 +- 0.187 alt) while the tilt stays <= 0.15 canonical; plus Milgrom 1994's nonlocality must be carried for any eta > 0 |
| O2 MI with a potential-dependent nonlocal kernel | Its lensing is fixed by the metric. Show symbolically whether any such theory with a baryon-only metric can lens: by K4's structure it cannot. | trivially closed for lensing unless the metric gains a source, which moves it to O1 or O4 |
| O3 Ricci-type covariant nonlocal (S-nl / MG) | Static weak-field reduction of f(X) R with X = box^-1 R (or Y = box^-1 g^{mu nu} d_mu X d_nu X): does it give (i) an acceleration scale a0 with flat curves and (ii) PPN gamma = 1 and lensing = dynamics, with FLRW unchanged? | no f gives deep power n = 3 with gamma = 1, or every f that does is unscreened at Solar-System accelerations (K15) |
| O4 Finsler (Fins) | Take a static spherically symmetric Randers- or Bogoslovsky-type Finsler metric that reproduces the law on circular orbits; compute null-geodesic deflection and compare with the dynamical mass (G5 / G11c), and PPN gamma in the Solar System. | light bending is set by the Riemannian part only (then it is MI in disguise and K4 closes it), or gamma != 1 at Cassini |
| O5 metric-affine (MAff) | Palatini-type static reduction with matter coupled to the metric: does the independent connection produce an extra force keyed to \|grad Phi_N\| (acceleration) or only to local density? | the extra force is algebraic in local density (Palatini's known structure), so no a0 acceleration law outside matter |
| O6 GRT (non-Lagrangian conserved vacuum tensor) | Build T^{mu nu}_vac from the law's phantom density (pressureless, comoving with baryons) and compute nabla_mu T^{mu nu}_vac for a non-spherical static source and for a moving point source. | conservation fails off spherical symmetry or for moving sources unless T gets its own dynamics (then it is a field: back to MG, i.e. form B's cell) |

---

## 6. Neon's four families in the matrix

| family | cell | record result against it |
|---|---|---|
| A: time-nonlocal / mixed MG-MI | O1 and O2 | Pure-MI end (eta = 1) **CLOSED** by K4 (lensing, structural) and the fixed-kernel subclass by K3. Pure-MG end (eta = 0) is AQUAL/QUMOND: HIT by K8 (canonical G10b, unresolved), not closed. **Mixed interior: no record result.** |
| B: covariant Finsler | O4 | **No record result.** Only MG_ZERO's classification (Finsler/SME collapses to MI kinematically), which, if it holds for light too, would bring K4 to bear. |
| C: covariantly nonlocal curvature | O3 (Ricci-type) and the K19 cell (Weyl-type) | Weyl-type C f(box) C: **CLOSED at static weak-field order** by K19 (post hoc, quarantined lane, information only). **Ricci-type: no record result.** |
| D: exact-GR metric + conserved vacuum-response tensor, or metric-affine connection | O6 and O5 | GRT: kappa routes hit (VR1 theorem for its premise set, CQ4 tie by hand); the galaxy-law version **not tested**. Any Lagrangian version is form B's own cell in disguise (section 2). Metric-affine: **no record result.** |

**No family is closed whole by a record theorem.** Two sub-pieces are: pure MI (A's eta = 1 end, K1 + K4) and Weyl-type
nonlocal curvature (part of C, K19, post hoc).

---

## 7. Record items Neon's reading list lacks

- **MIN1** (`closure_2026_12_07/MIN1_vertical_norm_and_modified_inertia/`, 0de5d93026): the vertical field at the plane
  carries ~85 % of the thin-disc deficit (row Z share 0.847 / 0.843, via D1, frozen word GRADER FAILED) but does not
  give the exact canonical tilt (+0.270 vs +0.170); MI on circular orbits = the algebraic law (+0.020 / -0.020) and
  fails lensing at the record's 21 sigma; "No covariant completion consistent with form B is known."
- **The record's MI lensing solve**, `prep_2026/mi_lensing_final/` (f8f6800206): the full stress tensor of the MI
  action has "no O(ν) structure anywhere"; Delta chi^2 +722 / +754 against the KiDS-1000 lensing RAR (MIN1's citation).
- **ARA4** (d1c044f7d6): "Family DEAD" for MI, by lensing and by Milgrom's 1994 locality theorem. **ARA3**
  (84c73d32b3): seven families graded against G0-G15, none passes all; form B 9 PASSES / 6 FAILS / G15 NOT DECIDED.
  **ARA2** (1aefba4dbf): the bare law on a clock fails the Solar System.
- **`STANDING.md`:1165** (2026-07-30): four action families for the law, with the frequency-vs-acceleration obstruction
  (K3), on an earlier relation.
- **MDS1** (1fffe0ce0a): "NOT DECIDABLE. No dispersion route makes the MUSE-DARK cubes decide a0(z) under the law while
  gas is unmeasured". **A0ZB4** (d92a69fe3b): "UNDECIDED for all nine branch rows"; the a0(z) level gap is
  data-limited. Neither bears on a cell; both mean no a0(z) row can kill or favour a cell yet.
- **JCL1** (468167dba3) and the counted-once NO-GO (DOI 10.5281/zenodo.24651726): K16. **BCS1** (ff652c3e84): the
  adopted closure statement. **RSM1** (310f9a2b1a): the law as a constant rigid span 2L, "an exact restatement plus a
  uniqueness characterisation, not a mechanism".
- **G8 package** (21f11e37cc) and **RTS1** (2b331f486b): form B's light-cone FAIL is family-wide and printed beside
  the adopted G8 PASS (K7). Any new cell with instantaneous constraints inherits it.
- **D0PN2 / D0PN3** (254aae4de3, 3415ceafb1): Form D0's only alpha-allowed corner is TUNED and fails Cherenkov.
- **TCN1** (ce70a560d6), **HOLD1** (12977206bd), **KYN1** (28a08d16d5), **VR1** (f0e68c6045), **CQ4** (6b1a45c500),
  **PA6 Weyl audit** (a5935fba2a): K13, K6, the fold word, K18, K19.
- No "FJ*" relativistic lane was found under that prefix. D0PN1's control is "Foster & Jacobson's printed" Einstein-aether
  PPN values (README line 13), which is the likely source of an "FJ" shorthand. FJD1 (`closure_2026_11_19/FJD1_low_mass_faber_jackson_desi`) is a Faber-Jackson data lane, not a
  relativistic no-go.

---

## 8. What this file does not do

- It derives nothing and computes nothing. The "cheapest tests" in section 5 are proposals, not frozen criteria.
- The theorem/instance split is my reading of each lane's own scope words; where a lane states its scope, that is
  quoted. K2, K3 and K11 were graded on kernels other than the standing law (the July relation; nu_RAR); their
  structural arguments carry over, their numbers do not.
- The ban-list "NOT FOUND" marks mean no record file uses the claim as worded; a search can miss a phrasing.
- Milgrom 2610.21699 was read at abstract level only.
- Adopts nothing. Form B, rule 6 and P9 stay ADOPTED; kappa = 1/2 and 5.41 FITTED.
