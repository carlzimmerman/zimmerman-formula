# NOGO1: a no-go for the counted-once halo of a conserved cold field (assembly, 2026-11-24)

kappa = 1/2 FITTED; not theory closed. Adopts nothing. Scratch lane, untracked (commit freeze until Gaia DR4); nothing
committed or pushed; nothing downloaded; no existing file edited. Cold dark energy is a gravitating field component,
never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. The data are not said to
favour the framework over LCDM. Criteria: `CRITERIA.md`, sha256 in `CRITERIA_SHA256.txt`, frozen before this file.

This lane computes nothing new. It assembles lane results that are already on the record into one statement with its
hypotheses explicit. Every number below carries an item id [Nxx]; `nogo1_check.py` re-reads it from the cited file.
Lane details are in the published elimination note v1.3 (DOI 10.5281/zenodo.24465082) and in each lane's RESULT.md;
TDK1 (2026-11-24) is newer than that note and is cited from its folder.

Paths below are relative to the repo root. `c22` = closure_2026_11_22, `c23` = closure_2026_11_23, `c24` =
closure_2026_11_24, `c21` = closure_2026_11_21, `c20` = closure_2026_11_20, `c19` = closure_2026_11_19.

## 1. Setting

The record's framework: the v3s action (written as ACT2's L_ACT2 with the adopted gamma_L term) with a shift-symmetric
clock whose current N is conserved, d_t N + div(N v) = 0. N has a dust part and a polarisation (held) part,
N = mu_K^2 h / K + div P. The a0 law is the held, static state of that field: where the clock stands (v = 0), P carries
the law's phantom, and "the halo is the charge itself" (rule 4). Form B counts that charge once.

Scope (H12 below): Newtonian order, spherical symmetry, single-stream static held state for the edge and slaving
steps, point-mass baryons, the record's cells (log M_b 9.4 / 10.45 / 11.5, z 0 / 0.3, k 2 / 3), both footings.

## 2. Hypotheses

| id | hypothesis | where it is established or assumed | status |
|---|---|---|---|
| H1 | **Counted once.** The Poisson source is rho_b + N_tot, N_tot = N_dust + div P, the total conserved charge. It is not div P alone and not the quadratic field energy. "Negative charge" means Q < 1, which is negative K-sector energy density | c22/NDT1_negative_dust_tail/RESULT.md:17-18, :42 (N1); NDT1.lean K1-K4 | sympy-derived (all 16 components, residuals 0) + Lean (K1-K4) |
| H2 | **Conservation.** N is conserved (shift symmetry); no term creates or destroys it | c21/MBS1_what_the_mechanism_must_be/RESULT.md section 4, premise P1; CPF1 FROZEN_CRITERIA.md:20 | structural property of the action as written (assumed by every lane) |
| H3 | **Static slaving.** In a static region (v = 0), wherever gamma_L = 0 or div P < 0, K P = a0 g/(a0 + \|g\|) with g the local total field. mu_K does not appear, so static P vanishes only where g = 0 | c22/HRE1_held_region_edge/RESULT.md:33-34 (E1(c)); HRE1.lean S1; TDK1 sympy d/d mu_K = 0 | sympy-derived + Lean (S1) |
| H4 | **Reach.** The law must be carried to large radius: KiDS needs the profile to 1-3 Mpc, and the static law carried past an edge reaches turnaround, x_ta >= 84.1 (canonical) / 92.4 (alt) r_M [N04]. In the Lean skeleton this is x >= 60 | NDT1 RESULT.md section 5 (truncated T0 fails KiDS P2 at z 0.3 by 1.40-1.49 / 1.44-1.53 dex [N28]); DEC1 RESULT.md:58; c22/HRE1 hre1_numbers.json (x_ta) | numerical (data reading PD1 P2; framework identity) |
| H5 | **No negative charge.** N_dust >= 0 everywhere (equivalently Q >= 1, no negative K-sector energy) | assumed; the negative-layer escape is closed on the record: c21/MBS1 RESULT.md:89 (D2: exterior 5-28 % of the law at 100 kpc, H9) | assumed (closed alternative on the record) |
| H6 | **Supply.** The charge a galaxy's patch supplies per kept baryon is at most X_s = 59.49 (canonical) / 59.50 (alt) M_b [N12] | X_s is the fair share of the turnaround patch: the cosmic 5.41 per baryon brought, written per retained baryon (c19/GLC2_charge_of_expelled_gas_rule/RESULT.md:44-45 [N22]); census B R14 (59.49 / 59.50 M_b to ~60 r_M) and R16 (59.5 needs F_b = 0.0909, which GAS1 excludes as a fix) (c20/SLR1_second_law_requirements/census_B.md:32, :34 [N21]); X_s read from c21/RRG1 rrg1_budget.json by TDK1 | numerical + assumed. It rests on the retention F_b = 0.0909 of the patch's baryons. If more were retained, the supply per kept baryon is smaller and the wall is stronger. A larger supply needs F_b < 0.0909, for which the record has no support |
| H7 | **The law's demand.** The law's enclosed charge is X(x) = (sqrt(1 + 4 x^2) - 1)/2 M_b at x r_M. It is strictly increasing, and X(x) > 59.5 for x >= 60 | TDK1.lean S2_supply_wall; DEC1.lean T8; RRG1 KA2 X(60.00) = 59.5021 [N23] | Lean (re-proved here as L2) |
| H8 | **Conservative, outlet-free dynamics.** x' = V(x), V autonomous and Lipschitz; a conserved energy continuous at the static held law; the arriving state's energy differs from it (KE_iso / E_W = 1.71-1.86 / 1.69-1.83 without the tail, 0.83-0.89 / 0.83-0.88 with it, never 1 [N24]). No outlet in the action: STP1's sink is 2e-15 to 4e-13 of the oscillation energy per Hubble time [N25]; a slow radiating field removes at most 0.5-3.1 % of it in 2 Gyr [N26] | c22/RAD1_slow_sink_window/RESULT.md:59-66 (Part 0(a), RAD1.lean L1-L3), :24, :47; c22/STP1_stopping_term/RESULT.md:18; c22/HRE2 RESULT.md:81 | Lean (RAD1 L1-L3, given A1-A3) + numerical (outlets); the outlet list is the record's, not exhaustive |
| H9 | **Photon and graviton cones.** Photons see only the conformal class of their metric. A field part that lenses must split the photon cone from the graviton cone, and the delay is its lensing potential along the path | c23/DEC1_decouple_phantom_from_charge/RESULT.md:25-29 (Wall 1); DEC1.lean T4-T6 | sympy-derived + Lean |
| H10 | **Keys.** The stiffness mu_K is a nonincreasing function of one key q. Keys closed on the record may not be used: offset, theta, acceleration, own density, flat Pi, time, depth, host property (MBS1 D6), plus the SLR1 section 4 list. W1 needs mu_K >= 198 per Mpc by z 3400 and >= 8.89e6 per Mpc at BBN, but <= 1.00 / 0.77 per Mpc in KiDS host-free wells [N20] | c20/SLR1/REQUIREMENTS.md:17 (W1), section 4 (:52-61); c21/MBS1 RESULT.md:93 (D6); c24/TDK1 RESULT.md:77-82 (window lemma, Lean W1/W2) | Lean (window lemma) + assumed (closed-key list is the record's) |
| H11 | **One carrier, no particle.** The halo is the clock's own charge; there is no second cold carrier | owner rule; c21/MBS1 RESULT.md:92 (D5: X6 / C38 double counts) | assumed (owner rule) + closed alternative |
| H12 | **Scope.** Newtonian order; spherical; single-stream static held state (v = 0) in H3 and in the edge step; point-mass baryons; the reading (O) skin of ACT2 | HRE1 RESULT.md section 6; NDT1 section 7; DEC1 section 6; TDK1 section 6 | assumed (scope) |

## 3. The theorem

**Theorem (NOGO1).** Assume H1-H12. Then no galaxy halo in the record's cells is at once (i) the a0 law out to the
reach H4, (ii) made of the clock's conserved charge counted once, (iii) within the supply H6, and (iv) reached from
infall, with a stiffness key that meets W1. In words: within its scope, the a0 law cannot be the counted-once halo of a
conserved cold field. Every route fails:

- **C1 (no bounded static halo).** A static held region whose field falls to 0 at an edge, with g != 0 there, needs
  div P <= 0 in the edge shell. With M > 0 the spherical identity
  K N_dust r^2 (r^2+M)^2 = M'[(r^2+M)^2 - r^4] - 2 M^2 r forces N_dust < 0. That contradicts H5. To zero the field
  the edge needs a total of -M_b. Uses H1, H3, H5, H12. Source: HRE1 E1, Lean T1 (re-proved as L1); NDT1 shows the
  negative-dust tail is not static either: it holds -0.990 to -0.996 (canonical) / -0.992 to -0.996 (alt) M_b [N01],
  and its outer end is an edge again. The edge's own forces do not balance: gravity on the skin is
  -2.03 to -2.11 / -2.03 to -2.10 of the edge tension [N05], and everything coupled supplies at most 0.12 [N06].
- **C2 (the unbounded halo is unaffordable).** Without an edge the static law continues as charge (H3: P != 0
  wherever g != 0; Lean HRE1 T2: the law-on exterior has div P > 0). Its charge to turnaround is
  84-232 (canonical) / 92-255 (alt) M_b [N03]; the law's charge inside R_k alone is 5.8-21.4 / 6.4-23.6 [N02]. The
  supply is 59.49 / 59.50 [N12]. TDK1 finds the law-on region short of supply in 12 / 12 cells on each footing, with
  83.6-231.8 / 91.9-254.9 M_b needed even if it stopped at turnaround [N12]. A law-on clock gathers at most
  1.727 M_b before the fold [N11]. Uses H1, H4, H6, H7. Lean: L2.
- **C3 (no route from infall).** A non-static state cannot reach the static held law under H8: a state static at
  one time is static at every time, and with a conserved energy that differs from the target's it does not even tend
  to it (RAD1 L1-L3; re-proved as L6). The outlets tried do not supply the difference: STP1 (sink [N25]), RAD1 (no
  window [N26]), DSW1 (no-go for a switch carried by an order parameter alone), SHK1 (shock heat pays for about half;
  pressure carries about 70 % of the held weight), SHK2 (cooling starves the payment), SHK3 and SHK4 (crushed, or
  falls to the solvability edge; frozen NOT EVALUABLE). With the edge force kept, the truncated halo is not a
  long-lived state: HRE2's frozen word is **NOT EVALUABLE** in every cell (energy drift before the first clip up to
  9.9e-3 canonical / 8.0e-3 alt against a 1e-3 line [N09]); its POST HOC reading collapses onto the solvability edge
  at 0.41-0.79 Gyr (canonical) / 0.39-0.75 Gyr (alt) [N10]. Paying the switch from rest energy pays the energy but
  not the momentum: the front's four-vector is spacelike (V/c = 7.0e-6 to 4.9e-5 [N08]) and the edge tension is
  0.44-0.48 (both footings) of a column's weight [N07]; a timelike rest-mass decrement never equals it (MDF1 P1-P3;
  L7).
- **C4 (a decoupled phantom double counts or meets KiDS vs GW170817).** Suppose part of the phantom beyond the
  supply is carried by a field, not charge. A field part that does not depend on the local charge cannot be counted
  once (DEC1 T3; L3): it double counts where charge fills the law. A law in the gravitational sector with the
  gathered dust beside it (D-a) misses SPARC's shape by 0.263 / 0.310 dex against 0.10 [N16]. To be counted once
  the field part must be (L - N)_+, keyed on the element's own charge, a closed key (H10). Graded as a rule anyway:
  a lensing (disformal) field part delays photons behind gravitons by at least 3.5e8 s (canonical) / 3.9e8 s (alt)
  against 10 s [N17]; a non-lensing (conformal) one leaves KiDS to the charge, 1.320-1.485 / 1.361-1.526 dex off
  against 0.05 [N18] (NO VERDICT as frozen, FAIL under DEC1's A1). And the slaved P still demands charge beyond the
  supply, so C1's edge stays. Uses H1, H3, H9, H10. Lean: L3, L4.
- **C5 (no tested key reconciles the constant, W1).** For any nonincreasing stiffness, "stiff early" and "soft in
  galaxies" can both hold only if the early key value is below the galaxy one (TDK1 W1; L5). The closed keys fail on
  the record (MBS1 D6). The one new key tested, the tidal (Weyl) key, has the early value above every galaxy value:
  the gap is +3.92 (canonical) / +3.88 (alt) dex at z 3400 and +24.62 / +24.58 dex at BBN [N14] (early q >= 1.80e5,
  galaxy q <= 2844 / 3114 [N15]). It also meets C2: 216-723 / 249-833 M_b to its own radius r_W [N13]. Uses H10.

**Lean skeleton.** `NOGO1.lean` (Mathlib only, no lane imported) certifies the logic: `no_go` (every route of
C1-C3 and the keyless half of C4 fails under the hypothesis bundle `Hyp`), `no_tested_key` (C5, with TDK1's numbers),
`kids_or_gw` (the rule half of C4, with DEC1's numbers), `rest_mass_cannot_pay` (C3, MDF1) and their conjunction
`nogo1`. The physics of each lemma is the source lane's; the skeleton shows the hypotheses close the argument.

**What the theorem does not say.** It does not grade any data row and changes no scorecard word. It does not speak to
a phase-mixed multi-stream held halo, a non-spherical edge, or a relativistic completion (H12). C3's outlet list and
C5's key list are the record's, not every conceivable one. HRE2's collapse is a post hoc reading.

## 4. What a working theory must drop

Each line: what dropping the hypothesis means physically; who drops it; what the record says.

- **H1 (gravity sees the conserved charge, counted once).** The phantom gravitates without being the charge.
  - Known theories: AeST-like field laws (the MOND-like regime from a field's static gradient sector, the dust-like
    cosmology from another sector); AQUAL-type modified Poisson equations with a separate cold component.
  - Record: CLOSED at the record's delivery. D-a (law from J(Y) or an AQUAL field, dust separate) is ALREADY CLOSED
    (X6 C1b, MBS1 D4, HY1). DEC1 misses SPARC's shape by 0.263 / 0.310 dex [N16]. It would pass only if the gathered
    dust in galaxies stayed below 0.345 / 0.215 of the law's phantom (beside) [N19], while CLA2's assembly delivers
    0.77-1.02 of the demand (NDT1 RESULT.md section 5). An AeST-like theory in which the cold part does not gather
    into galaxies is not computed on the record. That is the one place this door is not shut by a lane.
- **H2 (conservation).** Charge is created or destroyed.
  - Known theories: dark energy decaying into matter; interacting dark sectors.
  - Record: CLOSED. Creating charge past the fold (D1) fails (SS1-SS4); dark energy to new mass is EXCLUDED BY DESI
    (CBK1). Destroying it to pay the switch is harmless in amount but leaves the momentum unpaid (MDF1, [N07], [N08]).
- **H3 (static slaving; the law as the static state of this field).** The static held state is not the law, or the
  law is not slaved to the local total field.
  - Known theories: a law set by a different field equation (AQUAL, QUMOND, AeST's static sector); this is the same
    door as H1.
  - Record: v3s is ADOPTED with this property (scoped, owner 11-04). Changing it is changing the action. DEC1's D-a is
    the closed instance.
- **H4 (the law must reach KiDS radii / turnaround).** Accept a truncated halo.
  - Known theories: none needed; this is a data reading (KiDS host-free stacks, PD1 P2).
  - Record: the truncated profile fails KiDS (PD1 P2, z 0.3) by 1.40-1.49 (canonical) / 1.44-1.53 (alt) dex [N28]. The elimination
    note v1.3 lists "the reading of the large-radius lensing" as one premise that could change; no lane on the record
    re-reads it. OPEN as a data-reading premise, FAIL as graded.
- **H5 (no negative charge).** Allow Q < 1 (negative K-sector energy) in an edge layer or tail.
  - Known theories: ghost-like or negative-energy layers; not a standard construction.
  - Record: CLOSED. D2 (Gauss-neutral negative layer) fails H9: the exterior is 5-28 % of the law at 100 kpc (CPF1 A2,
    SWT1 T1). NDT1: the negative-dust tail is not static, and its outer end is an edge again [N01].
- **H6 (supply).** More charge per kept baryon than 59.49 / 59.50.
  - Known theories: in LCDM the halo is the patch's whole fair share; the same 5.41 per baryon brought.
  - Record: needs F_b < 0.0909 of the patch's baryons kept; baryon loss as the fix is excluded (GAS1, census B R16
    [N21]). Non-spherical accretion and mergers (MBS1 D3) are OPEN but bounded by the fair share, so they cannot
    exceed it. Even at the full share the law-on demand to turnaround exceeds it in 12 / 12 cells [N12].
- **H7 (the law's own demand).** Not droppable without changing the law (X(x) is the a0 law's enclosed phantom).
- **H8 (conservative, outlet-free).** Add an outlet: friction, radiation, a vacuum channel.
  - Known theories: dissipative dark sectors.
  - Record: every outlet tried fails (STP1 NOT CONSTRUCTIBLE (payment) [N25]; RAD1 NO WINDOW [N26]; SHK1, SHK2 off
    the layout; SHK3, SHK4 NOT EVALUABLE; DSW1 NO-GO). A vacuum payer is background-safe but has no coupling in the
    action (MBS1 section 1). OPEN only for an outlet not yet written; a dissipative stop is closed as a delivery route
    (VSH1, SLR2a K1(c) FAILS AT H11).
- **H9 (photons see the conformal class; one graviton cone).** A tensor speed made to follow the photon cone point by
  point.
  - Known theories: bimetric or disformally matched constructions.
  - Record: NOT GRADED (DEC1 section 6): it is a new function set equal to the field part, on top of the closed own
    density key. OPEN but costs a closed key.
- **H10 (keys).** A key not on the closed list.
  - Record: the count key (stream crossings) is the only open key (MBS1 R1, CSK1 / CPF1). Carried by an order
    parameter alone it is a NO-GO (DSW1). The tidal key fails W1 by +3.92 / +3.88 dex [N14]. OPEN for a count key
    carried otherwise; nothing on the record constructs one.
- **H11 (one carrier).** A second cold carrier: particle dark matter.
  - Known theory: LCDM. Its halo is a separate conserved carrier with no a0 law in the action.
  - Record: CLOSED by the owner's no-particle rule, and a second carrier beside the law double counts (X6 / C38,
    MBS1 D5). This is a rule of the programme, not a data result.
- **H12 (scope).**
  - Multi-stream (phase-mixed) held halo: OPEN. PMX1 shows phase mixing settles held charge on the law, but only for
    f_osc <= 0.011, against the 0.09-0.31 STP1's switch left [N27], with no edge force, and the lane word is NOT
    EVALUABLE. C2 still applies to any halo that carries the law as counted-once charge to turnaround, static or not.
  - Non-spherical edges: not computed. Relativistic completion: not computed (gamma_L terms <= 1e-10, QX17).

**Summary of the doors.** Closed by a lane: H2, H5, H11 (rule), H1/H3 at the record's delivery, H6 by retention.
Open on the record: a cold part that does not gather into galaxies under a field law (H1), a large-radius lensing
re-reading (H4), an outlet not yet written (H8), a matched tensor cone at the cost of a closed key (H9), a count key
carried otherwise (H10), a multi-stream held halo with an edge (H12). None is constructed.

## 5. Assembly word

**ASSEMBLED** (CRITERIA.md items 1-4): nogo1_check.py 62 / 62 PASS (every quoted number, 18 lane criteria hashes,
SLR1's 3 sealed sheets, this lane's criteria hash, the Lean logs); NOGO1.lean exit 0, 12 theorems, axioms propext,
Classical.choice, Quot.sound only; NOGO1_MUTATE.lean (H6 and H5 dropped) fails with 2 errors; the check's MUTATE mode
(supply 59.49 -> 59.59) FAILS on N12. NOTE_DRAFT.tex builds with `tectonic -C`, exit 0, 5 pages; not published.

One rounding note: HRE1 and MDF1 RESULT.md print Pi_W's canonical low end as 0.439; the json holds 0.43850, which is
0.438 at three decimals. This file quotes 0.44-0.48 (two decimals), which both readings round to.

## 6. Files

CRITERIA.md, CRITERIA_SHA256.txt, THEOREM.md, NOGO1.lean, NOGO1_MUTATE.lean, compile.txt, compile_MUTATE.txt,
nogo1_check.py, nogo1_check.out/.json, nogo1_check_MUTATE.out/.json, NOTE_DRAFT.tex (+ .pdf, tectonic.log),
run_commands.txt.

Adopts nothing. Nothing committed. kappa = 1/2 FITTED; not theory closed.
