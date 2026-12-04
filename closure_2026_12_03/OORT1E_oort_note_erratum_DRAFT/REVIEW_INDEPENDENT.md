# OORT1E independent review (DRAFT kit, NOT FILED)

Reviewer: an independent session that did not write the kit. Read-only except for this file; no network; no token read;
no kit file edited; the build, audit and publish scripts were not re-run (their committed outputs were read). Small
recomputations were made in a scratch directory outside the repository, importing the lane's `oort1_common.py` read-only.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## Overall judgement

The erratum's central correction is right in kind and in order of magnitude. In the external-field-dominated zone the
anisotropic part of the Sun's own potential is a 1/r term about 20 % of the Kepler potential. Its torque exceeds the
Galactic vertical tide's by a factor of tens, and in one orbit it changes a comet's angular momentum by about the
circular value. So under the unscreened law the loss cone is overfilled and the |sin 2b| tide pattern goes. Version 1's
7 % / 17 % "modulation" cannot stand. Every number I recomputed agrees with the lanes' files. Frozen words come first,
both footings are given for the comet words, and the two readings of the control are set out with what speaks for and
against each.

Three things must change before filing:
- "What stands" asserts two parts of version 1 that are not sound: section 3's 6.7-order margin is priced against the
  withdrawn 0.17 signal, and section 1's alt figures are contradicted by the lane's own tensor code.
- The public reproduction pointer (pin 90e9f2b914 and every "local" or cited commit) is not on the public branch.
- (Several SHOULD FIX items below concern footing labels, selection wording, definitions a comet-dynamics reader needs,
  the energy channel, prior art, and the publish gate.)

Counts: MUST FIX 3, SHOULD FIX 15, OPTIONAL 9.

## Findings

### MUST FIX

**M1. "What stands", second bullet (section 3, KIC 8462852): the margin is priced against the withdrawn signal.**
- Where: erratum section 6 ("What stands"), second bullet: "It was not re-examined and nothing here touches it."
- What is wrong: version 1 states the verdict *relative to* the 17 % anisotropy that item 1 withdraws. Abstract result
  (2) says "leaks a factor ~9×10⁵ of model slack against the ~0.17 signal". The section 3 table's last row reads "total
  slack vs the ~0.17 anisotropy signal | ~9×10⁵ — 6.7 orders". Check: log10(9e5 / 0.17) = 6.72. So the "6.7 orders" and
  the "~0.17 signal" fall with item 1. Under form B the solar-cloud signal is null (Newton). Under the unscreened law it
  is an order-unity erasure, so the margin would be about log10(9e5) ≈ 6 orders, not 6.7. The qualitative verdict ("dead
  as a gravity instrument") may well survive, but the number is touched.
- The version-2 metadata repeats the problem. It keeps version 1's result (2), "dead by 6.7 orders ... against a ~0.17
  signal", under a header that says only statements (1)-(3) are withdrawn.
- Fix: move section 3's figure out of "What stands". For example: "Section 3: the slack product (about 9×10⁵) is
  unchanged arithmetic; the margin '6.7 orders' and 'the ~0.17 signal' were computed against the figure withdrawn in
  item 1 and are withdrawn with it; the qualitative verdict was not re-examined."

**M2. "What stands", first bullet (section 1): the alt footing's external-field zone is contradicted by the lane's own
code.**
- Where: erratum section 6, first bullet ("... the zone where the external field dominates ...").
- What is wrong: version 1 section 1 gives "EFE-dominated beyond ~6,400 AU" for the alt footing, and its abstract gives
  "beyond ~0.88 r_M" and x_ext = 1.9. These are canonical-footing values; 6,400 is 0.88 × 7,250, the canonical ratio
  applied to the alt r_M. OORT1's `oort1_common.tensor('alt')`, the routine the erratum cites for the tensor, gives:
  - x_ext = 1.574 (1.778e-10 / 1.13e-10);
  - y_extN = 0.993;
  - r_eq = 7,271 AU, about 1.00 r_M rather than 0.88 r_M.
  Canonical gives x_ext 1.90, y_extN 1.290 and r_eq 7,009 AU, which matches version 1's "~7,000".
- So the erratum certifies as standing an alt figure that its own lane's code puts at 7,271 AU, not 6,400.
- Fix: restrict the bullet to the canonical footing, and either state that version 1's alt zone figures (6,400 AU; the
  0.88 r_M and x_ext 1.9 of the abstract) are canonical-only and were not carried to alt, or have a lane print the alt
  r_eq and quote it.

**M3. The public reproduction pointer names commits that are not on the public repository.**
- Where: erratum "Basis and reproduction" ("read from the lanes' committed files at commit 90e9f2b914"; the "local"
  hashes in the table). `OORT1E_archive_manifest.json` `cited_not_archived` and `CITED_NOT_ARCHIVED.txt` cite the
  amendments, FETCH_LOG and OORT4 files at 68b5729387, 589a90f4fa, da1e07eb1c, 5038315389, 729f42e6cf, 534c218794 and
  4e4d31ba3d.
- Evidence:
  - `git branch -r --contains` shows none of these on origin/main. Local main and origin/main have diverged (1,575 and
    1,589 commits on either side of their merge base).
  - The "main" hashes in the table (4b98fba425, f0d5da3ae6, 89b8c9b4e1, 50f3ebf3b6, 38f396134e) are on origin/main.
  - Spot checks show the same blobs at origin/main for RESULT.md, oort1_data_code_result.json, oort4_result.json,
    AMENDMENT_A2_CODE_CATALOGUE.md, STANDING.md and zenodo_records.json.
- Why it matters: amendment A2 sets the CODE word in force (UNDECIDED) and OORT4's criteria fix its word. Neither is in
  the archive (they are "cited, not archived"), and both are cited at commits an outside reader cannot fetch. As it
  stands, a reader of the deposit cannot see the rule that decides the headline word.
- Fix: re-pin `OORT1E_sources.py` and the audit to an origin/main commit whose 18 source blobs equal the pin's. Cite every
  "cited, not archived" file at an origin/main commit. Drop the "local" column, or label it "not public". This is the
  same lesson as the record's own note on audits that read local files: pin to an origin commit.

### SHOULD FIX

**S1. Footing-dependent figures printed without a footing label (canonical values in an unlabelled slot).**
None of these is in the lanes' files for alt; the lane's code gives the alt values below.
- Tangential force "0.20-0.21 of the Sun's Newtonian pull" (item 1, second bullet) is canonical. I re-ran the lane's
  `accel_pert` at θ = 45° (far field, K = GM·B_⊥ as `tensor()` sets it):
  - canonical: 0.200 at 20,000 AU and 0.210 at 60,000 AU;
  - alt: 0.234 and 0.246.
  - The closed form (K/GM) δ sinθ cosθ / (1 − δ cos²θ)^{3/2} gives 0.210 (canonical) and 0.246 (alt).
- "About 30 times" the vertical tide is also unsplit, and its averaging convention is not stated (see "Physics checks").
- A2's "+0.0057 to +0.0385" (item 4) comes from the U_can template only: `oort1_a2_forecast.py` section D loops over
  ("newton", "U_can").
- Form B's "6e-9 of the unscreened value" is the canonical ratio (1.9e-34 / 3.189e-26 = 5.96e-9). The alt ratio is
  5.3e-9 (1.9e-34 / 3.585e-26).
- The -9.6e-5 AU⁻¹ shift is correctly labelled canonical. The lane's formula gives about -1.2e-4 AU⁻¹ for alt (see S4).
- Fix: label each figure "canonical", and say that the lanes give no alt figure. Or have a lane print the alt figures
  (0.23-0.25; about -1.2e-4) so they can be quoted. The kit's D11 says only that the lane "gives no split by footing".
  That is accurate but hides that the printed figure is the canonical one. Rule: both footings wherever a number depends
  on the footing.

**S2. "One orbit changes a comet's angular momentum by an amount of the order of the angular momentum itself" is
ambiguous and understates the effect.**
- Where: item 1, third bullet.
- The lane's statement is ΔJ / J_circ, relative to the circular angular momentum at that semi-major axis. A comet near
  the loss cone has J ≈ J_lc ≈ (2q/a)^{1/2} J_circ ≈ 0.03 J_circ (q = 15 AU, a = 30,000 AU). So ΔJ is tens of times the
  comet's own J.
- My recomputation: ΔJ/J_circ = 2π (K/GM) δ sinθ cosθ / (1 − δ cos²θ)^{3/2} ≈ 1.3 (canonical) / 1.5 (alt) at θ = 45°.
  The lane's shorthand π δ gives 0.84 / 0.92, the same order.
- Fix: "by an amount of the order of the circular-orbit angular momentum at that semi-major axis, about thirty times the
  loss-cone angular momentum".

**S3. "Discovery selection, which can only raise V" says more than amendment A2 says.**
- Where: item 4, first bullet; also "the selection-free value lies in [V − B, V]".
- A2 section 3 says: "A Galactic-plane deficit can only raise V, so the selection-free value lies in [V - B, V]." The
  erratum generalises this to any discovery selection. A selection favouring low Galactic latitude, or one acting at
  intermediate latitudes, would lower V. The one-sidedness is an assumption about the kind of selection, not a property
  of V.
- Fix: "before any allowance for a Galactic-plane discovery deficit (the selection A2 considered), which raises V". And:
  "A2's rule places the selection-free value in [V − B, V]".
- The v2 / standalone metadata already say "discovery selection near the Galactic plane can only raise the statistic".
  That wording is acceptable but should also cite A2's assumption.

**S4. Item 2 (the uniform boost): the reason for the withdrawal, its model dependence, and the untested energy channel.**
- (a) Reason. Version 1's G_eff^{1/7} argument concerns where the tide balance puts the spike in true semi-major axis.
  The lane's correction is about the observable: the original 1/a reduced in a Newtonian potential shifts by the depth
  of the extra potential. State that this is the reason the near-cancellation fails for the catalogue quantity.
- (b) Model dependence. I re-derived the lane's -9.6e-5 from its model in `oort1_common.model_params`:
  Δ(1/a) = −2 (k̄ − 1) W(0), with W(0) = π / (2√2 r_c) and k̄ = B_⊥ · arcsin(√δ)/√δ.
  - canonical: k̄ = 1.3244, r_c = 7,494 AU, giving −9.62e-5;
  - alt: k̄ = 1.4095, r_c = 7,549 AU, giving −1.21e-4.
  The number scales as 1/r_c and on the transition-zone shape, which the Limits section calls a model. Say so beside the
  number.
- (c) The untested channel. Version 1 section 4 itself puts the observed spike at 1/a ≈ (3-5)×10⁻⁵ AU⁻¹. OORT1 RESULT
  prints the kept CODE original 1/a, −48.8 to +93.0 ×10⁻⁶ (median +36.6). The erratum says that under the unscreened law
  46 % / 59 % of new comets would arrive Newtonian-hyperbolic. Any comet-dynamics reader will set these side by side.
  OORT1 criteria section 1 registered the energy signature as "information only" and no lane read it.
- Fix: add one sentence. "No lane tested this energy prediction against the catalogues' original 1/a; that comparison
  would need its own frozen criteria (non-gravitational forces bias original 1/a; the shift depends on r_c)." Without
  that sentence the erratum invites an unregistered reading in either direction. The kit cannot make the reading itself
  (no new measurement), so the owner may want a frozen lane for it.

**S5. The fourth run: OORT4's frozen framing of reading (b) is not given before the post hoc version.**
- Where: item 4, "(a) ... For: the fourth run below measures such a deficit"; the OORT4 paragraph.
- OORT4 FROZEN_CRITERIA section 1 says: "This is the physical content of OORT1 reading (a). Reading (b) predicts no
  deficit."
- The measured T2 lies 5.33σ below E_b, the (b)_ref no-deficit prediction. Under the frozen framing that is the outcome
  (a) predicted and (b)_ref did not.
- OORT4 RESULT then re-reads (b) as "the selection is real but, through the transfer, too weak ...; the old comets keep a
  tidal pattern of their own". That reformulation is post hoc.
- The erratum gives (a) "For: the fourth run measures such a deficit", but never says that (b) as frozen predicted no
  deficit, or that the (b) it now presents is the post-result version.
- Fix: state the frozen framing first ("OORT4's criteria, frozen before the run, said (b) predicts no deficit; the deficit
  was measured"). Then give the surviving form of (b) labelled as OORT4's post-result reading, at equal strength with (a)
  and its OORT3D shortfall.

**S6. Definitions and sample facts a comet-dynamics reader needs are missing.**
- "Dynamically new" is never defined in the erratum. It differs by run:
  - JPL: barycentric osculating 1/a in [−2e-4, +1e-4) AU⁻¹ with q ≥ 3 AU;
  - J/MNRAS/472/4634: original 1/a in [−200, +100)×10⁻⁶ AU⁻¹, quality classes 1a+, 1a, 1b, 2a;
  - CODE: the same window with σ(1/a) ≤ 20×10⁻⁶ (Q-D), q 0.01-14.1 AU;
  - templates: previous perihelion > 15 AU.
- The control is "original 1/a ≥ +100×10⁻⁶ AU⁻¹" (a ≤ 10,000 AU). A comet-dynamics reader would not call these
  "dynamically old" without a past-orbit check: many such comets are dynamically new by the previous-perihelion
  criterion, for example through the inner-cloud pathway of Kaib & Quinn (2009) (from memory). That point bears on
  reading (b), and stating it keeps the two readings at equal strength.
- Catalogue selection: CODE is close to complete by discovery from 1900 to 2021; J/MNRAS/472/4634 holds large-perihelion
  comets discovered to 2015 (both in OORT1 RESULT).
- Unmodelled effects: OORT1 criteria section 1 lists passing stars, planetary perturbations beyond the 15 AU barrier
  ("creepers"), the Coriolis term and the Sun's vertical oscillation. Section 6 adds non-gravitational forces. The
  erratum's Limits list only "no passing stars".
- Fix: add a short "Samples and definitions" paragraph and complete the Limits list.

**S7. Prior art is incomplete; the open flag names only Paučo & Klačka.**
- The erratum's physics (strong EFE-driven torques on the Oort cloud) overlaps work a referee would expect cited. From
  memory, unverified because there was no network in this review: Vokrouhlický, Nesvorný & Tremaine (2024), "Testing
  MOND on small bodies in the remote solar system" (arXiv 2403.09555), which studied the external-field effect on the
  Oort cloud and distant small bodies.
- The Newtonian |sin 2b| signature should carry its classical references (Heisler & Tremaine 1986; Delsemme 1987).
- The CODE catalogue has a paper (Królikowska & Dybczyński; ApJS 2020, from memory) beyond the web page.
- Fix: add these to the open prior-art item as "to be verified and credited". Do not assert their content until checked.

**S8. The status of the qualitative "correlated pair" and of version 1's attribution sentence is left open.**
- Item 3 withdraws the 16.7 % / 12.1 % table "as numbers" and says one reading of the pair erases the pattern. It does
  not say what remains of version 1's qualitative claim: "The framework therefore predicts a correlated pair ... the
  signature unique to this framework" (section 5), the title's "Conditional Joint Signature", and the closing
  attribution ("the framework's contribution is ... the ν₀-correlated-pair prediction of §5").
- Under form B, the adopted form, the comet side is Newton, so there is no comet partner to correlate.
- The v2 metadata `notes` also keep version 1's sentence "The tide-scaling exponents are leading-order and stated, not
  derived", which item 1 supersedes.
- Fix: one sentence in item 3 ("for the adopted form B the comet side is Newtonian, so the pair has no comet partner; the
  claim in section 5 and the attribution sentence are withdrawn with the numbers, or: are left as a statement about the
  unscreened law only"). Also update the notes field.

**S9. The v2 description's numbering points readers at the wrong version-1 result.**
- `OORT1E.zenodo_v2.json`: "Version 1 description, kept as deposited; its statements (1)-(3) above are withdrawn by the
  erratum:" is followed by version 1's own "(1) ... (2) ... (3)".
- The erratum's (1)-(3) are the 7/17 % modulation, the near-cancellation and the table. Version 1's (2) is the Tabby
  result. A reader will map the numbers wrongly (and, per M1, part of version 1's (2) is affected anyway).
- Fix: rename the erratum's items (W1-W3), or mark inside the quoted text which sentences are withdrawn.

**S10. Dropping the ORCID in version 2 would be a silent change to the record.**
- Version 1's metadata (`OORT_CLOUD_EFE_INSTRUMENT.zenodo.json`) carries the creator's ORCID, and version 1's byline
  prints it. `OORT1E.zenodo_v2.json` replaces the creators without it. The concept DOI resolves to the latest version, so
  after filing the record's default landing page and ORCID linkage would lose the identifier, with nothing in the erratum
  or description saying so.
- Fix (the owner's decision): keep the ORCID in the v2 creators (it is already public on version 1), or say in the
  description that the creator identifier was removed and why. The standalone mode is a new record, so the choice there
  is not a change to version 1.

**S11. Settle the unselected-sky values before filing (README item 2, DEPARTURES D10).**
- The erratum prints Newton +0.103 and form B +0.100 (OORT1 RESULT). `oort1_forecast.json` holds 0.1043 and 0.1005, and
  A2 section D prints "none: Newton V +0.1040". A reader sees form B 0.003 below Newton in a table whose text says
  "identical to Newton".
- Fix: settle which estimator the table used. Either quote the json (+0.104 / +0.101) with a note that the difference is
  template sampling noise, or explain the RESULT figures. I agree with the README that a person must settle this.

**S12. Publish gate: three gaps in the decision and resume logic (code reading; the script was not run).**
- (i) "Committed by itself" is checked only on the adding commit (`git log --diff-filter=A ... add[-1]`).
  - A decision file first committed alone and later edited in a mixed commit (say, to add the DECISION line) passes,
    because only HEAD bytes and the adding commit are checked.
  - Fix: require that every commit touching the file (`git log --format=%H -- <file>`) touched only that file, or that
    the HEAD blob equals the blob at the adding commit.
- (ii) The date is read only from the file name.
  - FROZEN_CRITERIA section 6 requires the decision to be "committed by itself after the kit". The script compares the
    name's date with the PDF's last commit date but never checks commit order.
  - Fix: `git merge-base --is-ancestor <kit PDF commit> <decision adding commit>`.
- (iii) `--resume <id>` accepts any deposition id.
  - In v2 mode the resume path skips every version-1 check and calls `_upload` (PUT of the PDF and ZIP into that
    deposition's bucket) before it checks the inherited files. A mistyped id of another open draft would receive the
    erratum's files before the refusal.
  - Fix: on resume, first check that the draft is unpublished and belongs to concept 21966645 (v2), or carries no files
    other than the two (standalone), before any PUT.
  - Also, `--resume` without an id raises IndexError after the token read; check it in `gates()`.
- The refusal test covers none of (i)-(iii). It also never runs the post-decision gates (build FINAL, md5, audit PASS,
  committed at HEAD) with a passing decision, to show they refuse before the token.
- What holds (from the code): the token and the HTTP helpers are reached only inside `publish_v2` / `publish_standalone`,
  after `gates()` returns. `--check` exits before them. There is no delete call. A new file whose name collides with a
  version-1 file is refused. The two decision lines are distinct and unambiguous.

**S13. Errors the audit would miss.**
- A7 reads `compile.txt`, which is the 7 bytes "exit 0" and is not bound to the hash of the Lean file it compiled. An edit
  to `OORT1E.lean` that keeps every literal (for example, weakening a bound or changing a tactic) would pass A7 without
  recompilation. Fix: write the sha256 of the compiled `.lean` into `compile.txt` and check it in A7.
- A11's footing rules apply to value keys only. Text facts (`o1.torque_frac`, `o1.torque_x`) and A2's section-D values
  carry no footing tag, which is how the canonical-only figures of S1 passed. Fix: tag every fact with a footing
  (canonical / alt / both / none) at extraction, and require "both" or an explicit label in the prose.
- A9's home-path check looks only for the macOS home-directory prefix. Add the Linux home prefix and the username.

**S14. The description of the archive overstates its content.**
- README ("their criteria, amendments, results and departures") and the v2 metadata ("an archive of the analysis files it
  reads") describe more than the zip holds.
- The zip omits AMENDMENT_A1-A3, OORT1 FETCH_LOG and OORT4's FROZEN_CRITERIA and RESULT (owner-quoting, so cited, not
  archived). It does hold `oort4_result.json/.out`. Together with M3, the rule that decides CODE's word is neither in the
  deposit nor reachable.
- Fix: archive copies with the owner's quoted words redacted and say so, or state precisely which governing files are
  absent and where they are public (after M3's re-pin).

**S15. Terms an outside reader cannot follow.**
- Page one: "rule 6 and P9 stay ADOPTED" and "5.41 are FITTED" are undefined anywhere in the erratum.
- "Form B" is defined only as "the record's adopted form ... screened (screening length 24 pc)", with no word on what is
  screened or by what.
- "The law" (unscreened) is never stated.
- "The Newtonian band's floor" and "the floor allowed for contamination" are never given as 0.6 V_N (C_MAX = 0.40). The
  0.6 is recoverable only by dividing +0.0622 by +0.1036.
- "The largest modelled deficit" and "maximal cell" (OORT3D's w = 30°, p = 1 cell) need one clause each.
- "Lane CFG493", `STANDING.md` and `RETRACTIONS.md` need the repository.
- Fix: one sentence each in "Terms", or move the record-internal formulae to the end matter.

### OPTIONAL

**O1.** Item 1: "refilled ... from every direction except near the great circle perpendicular to the Galactic-centre axis"
follows the lane criteria's wording. The lane's table quantifies it as a deficit of 0.78 of isotropic within about 10° of
that circle. Say "with a 22 % deficit within about 10° of ..." so it is not read as no injection there.

**O2.** Typography: "-9.6e-5 AU⁻¹" and "6e-9" are programmer notation in a typeset note (use −9.6 × 10⁻⁵, 6 × 10⁻⁹).
"Version v1 (2026-08-16)" reads "version version 1".

**O3.** Overlap: the erratum quantifies the A1/CODE overlap only (81 of 87). OORT1 RESULT's sensitivity row ("in neither
earlier look: N = 154", against 180 not among the 87) implies at least 26 of the JPL proxy comets are among CODE's 261.
One clause would complete the statement that the samples are not independent.

**O4.** Item 3, first bullet: the claim that version 1's relativistic completion "is not the record's adopted form" rests
on `STANDING.md` (section 1: form B adopted 2026-11-09; section 3: form B is not a complete relativistic theory), not on
the OORT lanes. Cite it there.

**O5.** The decision gate's NEGATE pattern refuses any decision file containing "withdraw". A natural decision note
("file the erratum, which withdraws three statements") would be refused. That is the safe direction, but tell the owner
to keep the file to the decision line. A DECISION line quoted inside a code fence also counts.

**O6.** Lean theorem `a2_selection_caveat_rounding` certifies roundings (+0.006, about +0.04) that the erratum no longer
prints (it prints +0.0057 and +0.0385; K2 records this). It is harmless, but drop it or restate it to match the sentence.

**O7.** Item 1 could note that version 1's script `tabby_exo_oort_a0_2026.py` (a version-1 file that version 2 inherits)
computes the withdrawn scalings in its anisotropy checks: correct arithmetic of the withdrawn model.

**O8.** In reading (a)'s "Against", OORT3D is first named without its status. Give "(a design lane whose frozen word is NO
WORD; information only)" at first mention, not only in the OORT4 paragraph.

**O9.** The public metadata says "files that quote the owner's chat words". An outside reader will not know what that
means. Consider "files that quote the author's private instructions".

## Physics checks (independent, SI)

Constants: GM_sun = 1.327e20 m³ s⁻²; 1 AU = 1.496e11 m; ρ = 0.10 M_sun pc⁻³ = 6.77e-21 kg m⁻³, so 4πGρ = 5.68e-30 s⁻².

- **Tangential force.** For φ = −K/(r √(1 − δ cos²θ)), the tangential component relative to GM/r² is
  (K/GM) δ sinθ cosθ / (1 − δ cos²θ)^{3/2}. With K = GM B_⊥ (lane code): 0.210 (canonical) and 0.246 (alt) at θ = 45°.
  The lane's `accel_pert` gives 0.200-0.210 (canonical) and 0.234-0.246 (alt) over 20,000-60,000 AU. The erratum's
  "0.20-0.21" is the canonical value (S1).
- **Torque against the vertical tide at a = 30,000 AU** (4.49e15 m).
  - Anisotropic torque per unit mass, orbit-averaged with ⟨1/r⟩ = 1/a, at θ = 45°: 0.210 GM/a = 6.2e3 m² s⁻² (canonical);
    7.3e3 (alt).
  - Vertical-tide torque for a near-radial orbit, with ⟨r²⟩ = (5/2)a² and maximum at b = 45°: (1/2)(4πGρ)(5/2)a² = 143
    m² s⁻².
  - Ratio: about 43 (canonical) and 51 (alt) at these peak angles. The lane's "about 30" is the same order; a typical-angle
    average would lower my figure. I could not reproduce "30" exactly because the lane does not state its convention.
  - The Oort-constant terms change the vertical frequency by less than 4 %.
- **Change of angular momentum per orbit.** ΔJ/J_circ = τP/√(GMa) = 2π × 0.210 = 1.3 (canonical) and 1.5 (alt), against a
  loss-cone J_lc/J_circ = √(2q/a) = 0.032 at q = 15 AU. So the loss cone is overfilled by tens: verified (S2 on wording).
- **Erasure of the latitude pattern.** Qualitatively right. When ΔJ ≫ J_lc the loss cone is filled from every direction
  except where the torque vanishes (θ = 90°, and θ = 0 with small solid angle). So the selection of |sin 2b| ≈ 1 that the
  barely-sufficient Newtonian tide imposes disappears.
- One point the erratum might add: the anisotropic term alone is axisymmetric about the external-field axis, so it
  conserves J along that axis. Injection then needs |J_∥| < J_lc. The tide (whose axis is the Galactic pole) and the
  rotation of the field direction break that symmetry. This constrains orbital planes, not aphelion directions, and does
  not change the conclusion; the quantitative erasure (V +0.006 / +0.005) is the lane's integration, which I did not
  re-run.
- **Shift of original 1/a.** Re-derived from the lane's potential: −9.62e-5 (canonical; the erratum's −9.6e-5 agrees);
  −1.21e-4 (alt; not in the lanes). The figure scales as 1/r_c (S4).
- **Form B.** The lane's Q2 ratio 1.9e-34 / 3.189e-26 = 5.96e-9 ("6e-9", canonical; alt 5.3e-9). That form B predicts the
  Newtonian pattern agrees with OORT1's criteria table ("identical to Newton") and RESULT.

## Checked and found correct

- Version-1 quotations, verbatim apart from § → "section" and italics: "stated not derived", "Constant-a0 MOND predicts a
  fixed 17%", "free cross-check", "hundreds of quality orbits", "The kernel-level prediction ... is the framework's
  prediction", "measured 0.551 ± 0.043"; v1's 1.4732 / 1.2598, 7 %, 17 %, 6 %, 16.7 % / 12.1 %, 7,960 / 7,250 AU.
- Derived arithmetic:
  - ratio 1.16939, with 1.169^{3/7} → 1.0694 → 1.069;
  - 1.4732^{1/7} = 1.0569;
  - reproduced ratio 1.16937;
  - δ = 0.26870 (canonical) and 0.29160 (alt), each equal to L0/(1+L0) in the lane code.
- CODE run:
  - V +0.06145 ± 0.01604; V_N +0.10362; floor +0.06217 (= 0.6 V_N); U +0.00483 / +0.00388;
  - distances −2.63, −0.04, +3.53 / +3.59;
  - B = 0.07260 + 2 × 0.03401 = 0.14061; V − B = −0.07916;
  - dU at V − B = −5.24 / −5.18;
  - A2 word logic: not AP since |dU| > 2; not NN since dU(V−B) < 3; not SD since dU(V−B) < 3 and dU(V) > −3; therefore
    UNDECIDED. The Lean conditions encode exactly this.
- Powers 0.091 / 0.102, 0.121 / 0.120, 0.620 / 0.618, 0.380 / 0.361; N 81, 87, 261, 180, control 51; 81 of 87; forecast
  0.10-0.18, 0.58-0.77, 1.00, N ≈ 230, false alarm 0.00.
- OORT4:
  - O 65, E 106.128, T2 −0.38753, σ = √Σp(1−p)/E = 0.07185, as frozen;
  - deficit 38.8 % ± 7.2 %; −5.33σ from E_b; +1.17 / +1.22σ from E_a;
  - word 3 conditions hold;
  - V − B_T = +0.03545, with +1.91 / +1.97σ from U and −1.67σ from the floor.
- OORT3D maxima +0.024 / +0.054; forward route 46.3 % / 59.1 %, Newton 0 %, 60,000-comet cloud.
- κ: `STANDING.md` lines 403-406 give "mixed H₀ conventions and held the bulge M/L fixed", 0.58 ± 0.18, and 0.417 ± 0.095
  (CFG493).
- Frozen words first on page one, per footing. No forbidden word in the PDF text, TeX or metadata (my own grep of the PDF
  text: none of confirm, support, rule out, closes, prove, favour, cold dark, particle). Nothing adopted; no registered
  label changed.
- Lean: the rational-bound statements bound what they claim.
  - (1.069 ∓ 0.0005)^7 bracketing r³ gives r^{3/7} ∈ (1.0685, 1.0695).
  - (1.057 ∓ 0.0005)^7 bracketing 1.4732, and (1.055, 1.065)^7, give 1.4732^{1/7} ∈ (1.0565, 1.0575) ⊂ "about 6 %".
  - Literals match the facts.
- Version-2 plan: four inherited files with md5 and size from `zenodo_records.json` (Zenodo's own anonymous listing). The
  script re-checks them against the live deposition listing before `newversion` and again on the draft. No delete call;
  new names distinct; `deleted: []`.
- Hygiene: no home path, e-mail address or username in the kit folder or the unzipped archive (the GitHub URL in version
  1's text aside). The archived lane files quote no owner words. The ORCID appears only inside version 1's own archived
  files.

## Not checked

- No re-run of the build, audit, Lean compilation or refusal test. Their committed outputs were read, and the publish
  script was read as code only.
- Zenodo's live listing, and whether Zenodo's new-version action carries the version-1 files into the draft. The script
  refuses if it does not.
- The lane's template and forward integrations (the V values of the erasure); the origin of RESULT's +0.103 / +0.100
  (S11).
- The prior-art items of S7 and the catalogue references, which are from memory with no network.
- The exact convention behind "about 30" (see Physics checks).
