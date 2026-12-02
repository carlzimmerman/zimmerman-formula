#!/usr/bin/env python3
"""cca_build.py: build TABLE.md and evidence.json for cluster_cmb_additions (ARA3, 2026-12-03). Every citation is checked against
`git show HEAD:path` at the given line: the excerpt must be a verbatim substring of that line and at most 20 words."""
import json, subprocess, sys, os

REPO = sys.argv[1]
OUT = sys.argv[2]
_cache = {}

HEAD_TEXT = """# Cluster and CMB-era additions to the bare a0 law: what the record has tried, and what killed each

Read-only inventory for ARA3 (2026-12-03). It computes nothing, grades nothing new, relabels nothing and adopts nothing.
The bare law ("form A") is a0 = (1/2) c sqrt(G rho), kappa = 1/2 FITTED; the share 5.41 is FITTED. Footings canonical /
alt are never pooled: where a cited line gives two numbers they are canonical / alt. Cold dark energy is a gravitating
field component, never a particle. Not theory closed. Nothing here says the data favour the framework or LCDM.

**How to read it.**
- Every cell is cited as path:line read at commit %%HEAD%% (`git show HEAD:path | nl -ba`), git-tracked files only. The
  bracketed numbers in a row point to that row's last column. `evidence.json` holds every citation with a verbatim
  excerpt of at most 20 words; `cca_build.py` re-reads each line from git and refuses to write if any excerpt is not on
  its line (run: `python3 cca_build.py <repo root> <this folder>`).
- Words: **PASSES / FAILS / NOT DECIDED / NOT EVALUATED**, placed by this inventory from the lanes' own words (the
  lanes' verbatim labels are in the excerpts). NO VERDICT, NOT EVALUABLE, UNDECIDED, "a window, not a pass" and
  DEPENDS ON AN UNTESTED ASSUMPTION are placed as NOT DECIDED; UNGRADED, not graded and not computed as NOT EVALUATED;
  PASSES TRIVIALLY and HOLDS as PASSES with the qualifier kept in the gloss. A word marked "inherited" means the
  addition is silent at that epoch, so the bare law's own row stands (cited to the 2026-11-09 form table).
- Column "what it is" carries a type, not a grade. Column "what killed it" carries the gate and number; form B is not
  killed (adopted as a form, not as a pass) and reads NOT DECIDED there with its open items.
- Rows **A** add nothing cold before recombination (late law terms, baryons, compact objects, a0(z), an aether mass
  term). Rows **B** add the one thing the peaks need, a cold gravitating component of about 5.41 times the baryons, as a
  field or fluid, plus a rule or term that places it. Rows **P** are outside the no-particle rule (rule lifted only for
  named test lanes); they are listed so they are not taken for candidates. P4 is quarantined and was not opened.
- Secondary sources: `neon_push/02_RULED_OUT.md` (sections 2.15 and 2.17), `neon_push/02b_RULED_OUT_BEFORE_11_19.md`
  and the EW1 matrix are the record's own compiled tables; their rows are cited where no single lane file gives the
  number in one line. Primary lane files are cited wherever they do.

"""

TAIL_TEXT = """

## Closing: what comes closest, what it fails, and what the record says about the gap

**Closest to passing clusters and the CMB together without a particle: form B (row B2), cold dark energy counted once
with rule 5 (hot branch) and rule 6 (the law unscaled inside the third caustic).** Several B rows pass CMB-era rows
because the 5.41 component is in them (B2, B3, B5, B6, B10, B17). Form B is the one whose CMB-era words are PASSES on
all four of the peaks, CMB lensing, growth (carried from the cold reference: the share is fitted to the CMB;
closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md:181) and the forest at flux level (third caustic, blind,
fragile; closure_2026_11_29/OWNER_DECISION_2026-11-29_RULE_6_THIRD_CAUSTIC.md:31), while its X-COP and Bullet words
are not FAILS: X-COP's retained fraction reads 1.095 [0.885, 1.259], at the ceiling, and DEPENDS ON AN
UNTESTED ASSUMPTION (the hydrostatic mass; closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md:171); the Bullet
passes only if the subcluster's stripped gas is counted, its mass inside 300 kpc 2.6 sigma low
(closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md:175; closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md:30).

What it fails, exactly:
1. **Outer cluster shear:** G-OUT-M3 +4.41 statistical, about +3.0 to +3.5 with systematics
   (closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md:34), and still +3.64 / +3.31 with the share counted
   once out to turnaround (OTA1; closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md:176).
2. **Groups:** every share rule tried fails (closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md:31).
3. **Weak-lensing amplitude (row 25):** FAILS with the exact junction on both footings
   (closure_2026_11_29/OWNER_DECISION_2026-11-29_RULE_6_THIRD_CAUSTIC.md:45), most of it the tension any cold component
   fitted to the CMB carries (closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md:183).
4. **Galaxy side:** KiDS pooled outer points, worst -0.635 dex
   (closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md:32); DF2, DF4, NGC 147, IC 1613
   (closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md:196).
5. **Structure:** its halo is placed by rules, not solved. Rule 6 is NOT CONSTRUCTIBLE in form B's action family, in
   the member sense (closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md:14, :111); the clock's
   own flow delivers 1 to 12 % of the charge the layout needs
   (closure_2026_11_29/OWNER_DECISION_2026-11-29_RULE_6_THIRD_CAUSTIC.md:34); the counted-once halo has the NOGO1 no-go
   (closure_2026_11_24/NOGO1_counted_once_halo_no_go/THEOREM.md:1).

Runners-up, each failing elsewhere: route E (B1) passes X-COP (+0.013, rms 0.075) and the peaks but fails the outer
shear (G-OUT-M3 +4.41, the same native-profile number form B carries), the dwarfs and KiDS, and is retired (rebuild_2026_10_22/CLOSURE_TABLE_2026-11-01_DRAFT.md:28,
:26; rebuild_2026_10_22/FG1_final_grade/README.md:1). The acceleration-triggered carrier (B18) passes X-COP, Harvey's
colliding clusters, S8 and the forest's flux, and fails cosmic shear (best case 1.259 against 1.2), with its trigger
and kick put in by hand and its peaks and outer shear never graded (real_research/acceleration_trigger_2026/README.md:13,
:22; real_research/acceleration_trigger_2026/AT4_halo_model_cosmic_shear.out:83). QX27 (B13) passes X-COP and the
groups with a once-heated cold-dark-energy sector, and fails growth + forest by Delta chi^2 231-1059 against 4
(closure_2026_11_07/EW1_everywhere_matrix/matrix.tsv:16).

The pattern behind every B row is one length. A term cold enough for the CMB needs mu_K >= 198 per Mpc (cold by
z 3400), >= 2.51e4 for the CMB-lensing shape and >= 8.9e6 for BBN (fable52_push/MK1_one_dust_constant/RESULT.md:27,
:28; closure_2026_11_06/KD1_unpinned_kq_dust/RESULT.md:36); galaxies need it nearly inert, mu_K <= 1
(fable52_push/MK1_one_dust_constant/RESULT.md:43); and no mu_K from 0.1 to 1e4 forms X-COP's core
(closure_2026_11_07/KQ1_kq_dust_cluster_core/RESULT.md:4). JCL1 states it as a result that holds whatever the term:
the dust's Jeans wavenumber is mu_K at any density, so cold on the web and absent from galaxies cannot both hold for
one stiffness (closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md:75, :76).

**Does the record state that no term in reach reconciles the CMB, clusters and galaxies? Yes, in two places, both
scoped.** `closure_2026_11_07/FINAL_THEORY_2026_11_07.md` section 4: "No ingredient in reach of the action connects the
three facts of section 3" (line 61), and section 5: "no term the action can supply reconciles those three
measurements" (line 75). The three facts are the CMB's cold component of 5.41 times the baryons, galaxies holding none
of it, and clusters holding it (lines 53, 54, 55). That page predates form B, which reopened the cold sector by rule on
2026-11-09 (closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md:15). For form B, JCL1 (2026-11-28) says the
joint "is NOT CONSTRUCTIBLE in form B's action family" (closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md:14),
in the member sense only: "A term nobody has written is outside it" (line 95), and it names what would reopen it
(line 119). Beside these: EW1's 23-row matrix has "NO ROW PASSES EVERY COLUMN"
(closure_2026_11_07/EW1_everywhere_matrix/README.md:1), and the 2026-11-01 retirement says "The law alone still has no
account of the CMB or of cluster cores" (rebuild_2026_10_22/OWNER_DECISION_2026-11-01_RETIRE_COLD_SECTOR.md:7). None of
these is a theorem over every term anyone could write.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
"""


def head_lines(path):
    if path not in _cache:
        txt = subprocess.run(["git", "-C", REPO, "show", "HEAD:" + path], capture_output=True, check=True).stdout.decode("utf-8")
        _cache[path] = txt.split("\n")
    return _cache[path]

# --- short path aliases (expanded in output) ---
P = {
 "RET": "RETRACTIONS.md",
 "S35": "nbody_2026/stage35_constructed_mechanism_2026.py",
 "S36": "nbody_2026/stage36_bump_slot_derivation_2026.py",
 "COMP": "opus_48_extended_research/papers/THE_COMPLETION.md",
 "STD": "STANDING.md",
 "FB": "closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md",
 "R02": "neon_push/02_RULED_OUT.md",
 "R02B": "neon_push/02b_RULED_OUT_BEFORE_11_19.md",
 "R04": "neon_push/04_OTHER_OPEN_PROBLEMS.md",
 "EW1": "closure_2026_11_07/EW1_everywhere_matrix/matrix.tsv",
 "EW1R": "closure_2026_11_07/EW1_everywhere_matrix/README.md",
 "CT": "rebuild_2026_10_22/CLOSURE_TABLE_2026-11-01_DRAFT.md",
 "FG1": "rebuild_2026_10_22/FG1_final_grade/README.md",
 "RET1101": "rebuild_2026_10_22/OWNER_DECISION_2026-11-01_RETIRE_COLD_SECTOR.md",
 "EM1": "rebuild_2026_10_22/EM1_emergent_dust_law/README.md",
 "SC": "closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md",
 "R6": "closure_2026_11_29/OWNER_DECISION_2026-11-29_RULE_6_THIRD_CAUSTIC.md",
 "JCL1": "closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md",
 "NOGO1": "closure_2026_11_24/NOGO1_counted_once_halo_no_go/THEOREM.md",
 "HY1": "closure_2026_11_08/HY1_hybrid_law_plus_component/RESULT.md",
 "V3S": "covariant_push_2026_10_22/V3S_FINAL_VERDICT_2026-10-24.md",
 "KD1": "closure_2026_11_06/KD1_unpinned_kq_dust/RESULT.md",
 "KQ1": "closure_2026_11_07/KQ1_kq_dust_cluster_core/RESULT.md",
 "MK1": "fable52_push/MK1_one_dust_constant/RESULT.md",
 "MK2": "fable52_push/MK2_exponential_dust_term/RESULT.md",
 "PIK2": "closure_2026_11_12/PIK2_gated_dust_graded/RESULT.md",
 "CLS1": "closure_2026_11_10/CLS1_cluster_state_in_action/RESULT.md",
 "TK1": "closure_2026_11_10/TK1_expansion_keyed_dust/RESULT.md",
 "AKD1": "closure_2026_11_10/AKD1_acceleration_keyed_dust/RESULT.md",
 "KR1": "closure_2026_11_08/KR1_running_k_mass/RESULT.md",
 "KR2": "closure_2026_11_08/KR2_today_window/RESULT.md",
 "SQ1": "closure_2026_11_09/SQ1_component_screened_law/RESULT.md",
 "TS1": "closure_2026_11_09/TS1_tidal_signature_switch/RESULT.md",
 "QX10": "closure_2026_11_06/QX10_window_hardening/README.md",
 "LD1": "closure_2026_11_06/LD1_late_decaying_cold/RESULT.md",
 "CK1": "closure_2026_11_07/CK1_kicked_carrier_regrade/RESULT.md",
 "NC2": "closure_2026_11_07/NC2_born_clumped_cosmology/RESULT.md",
 "FT": "closure_2026_11_07/FINAL_THEORY_2026_11_07.md",
 "SS1": "closure_2026_11_09/SS1_self_shielded_conversion/RESULT.md",
 "QX27": "closure_2026_11_06/QX27_tail_retention_sector/README.md",
 "SE1": "closure_2026_11_06/SE1_shock_entropy_sector/RESULT.md",
 "QX12": "closure_2026_11_06/QX12_triangle/README.md",
 "QX13": "closure_2026_11_06/QX13_virial_floor/README.md",
 "PB4": "pbh_2026_11_06/PB4_synthesis/README.md",
 "AT": "real_research/acceleration_trigger_2026/README.md",
 "AT4": "real_research/acceleration_trigger_2026/AT4_halo_model_cosmic_shear.out",
 "AT3": "real_research/acceleration_trigger_2026/AT3_acceleration_trigger_full_gates.out",
 "NED2": "closure_2026_11_20/NED2_second_law_mutation_search/RESULT.md",
 "NED5": "closure_2026_11_20/NED5_formation_test/RESULT.md",
 "CAG3": "closure_2026_11_19/CAG3_form_b_cluster_amplitude_diagnosis/RESULT.md",
 "K2B1": "closure_2026_11_19/K2B1_blind_k2_reimplementation/RESULT.md",
 "GLC2": "closure_2026_11_19/GLC2_charge_of_expelled_gas_rule/RESULT.md",
 "TR1": "closure_2026_11_09/TR1_cluster_tracer/RESULT.md",
 "CAG6": "closure_2026_11_19/CAG6_cross_scale_lensing_deficit/RESULT.md",
 "EFR1": "closure_2026_11_19/EFR1_external_field_rule_search/RESULT.md",
 "CDT1": "closure_2026_11_19/CDT1_charge_delivery_diffuse_systems/RESULT.md",
 "DRQ1": "closure_2026_11_21/DRQ1_dwarf_requirement/RESULT.md",
 "EFD1": "closure_2026_11_21/EFD1_earlier_dwarf_formation/RESULT.md",
 "FRZ2": "closure_2026_11_10/FRZ2_forest_a0_of_z/RESULT.md",
 "QX28": "closure_2026_11_06/QX28_superfluid_two_phase/README.md",
 "PATHA": "closure_2026_11_30/OWNER_DECISION_2026-11-30_PATH_A_PARTICLE_LIFT.md",
}

# Each cell: list of (word, gloss, alias, line, excerpt)
ROWS = []
def row(rid, name, **cells):
    ROWS.append(dict(id=rid, addition=name, **cells))

# ----------------------------------------------------------------------------------------------
# A. Additions with NO early cold component (late-time law terms, baryons, a0(z))
# ----------------------------------------------------------------------------------------------
row("A1", "September cluster terms on the bare law (missing baryons, one-argument f(g), Helmholtz mass, q-route, charge amplitude, gated Proca)",
 what=[("rule / field term", "law-side terms graded on the 12 X-COP clusters", "RET", 103, "Eight, on the twelve committed X-COP clusters. Target η = 1.6–2.3.")],
 clusters=[("FAILS", "missing baryons close 7 %", "RET", 107, "| Missing baryons | Closes 7%. |"),
           ("FAILS", "one-argument law needs a second variable at 37-73 sigma", "RET", 108, "A second variable is required at **37–73σ**."),
           ("FAILS", "Helmholtz mass grows outward, data fall in 12/12", "RET", 109, "the data have it falling in 12/12"),
           ("FAILS", "charge amplitude 10^2-10^3 too small", "RET", 114, "It is **10²–10³ too small even if the dark sector's conserved charge were the entire dark matter content**")],
 cmb=[("FAILS", "peaks: no early cold component added, so the bare law's row stands (inherited)", "FB", 27, "fail: needs a cold component of 5.41 times the baryons"),
      ("FAILS", "gated Proca: the gate opens toward recombination", "RET", 115, "the gate **opens** toward recombination (3.25×10⁶× the CLASS cap)")],
 gal=[("FAILS", "q-route breaks the galaxy RAR (0.340 vs 0.108 dex)", "RET", 110, "q(0) = 1 shifts the galaxy RAR by 0.340 dex against a 0.108 scatter"),
      ("FAILS", "gated Proca core rejected by KiDS", "RET", 115, "the KiDS lensing fit rejects the core at Δχ² ≳ +1.2×10³")],
 killed=[("FAILS", "X-COP shape and amount; RAR; KiDS", "RET", 101, "## Retracted — dead cluster mechanisms")],
)

row("A2", "a0-bump environment response B(y) times abs(Phi) (the v9-era cluster term)",
 what=[("field term (response)", "a bump term in the khronon action, read as a gradient-slot modification", "S35", 35, "*** mu_eff(x, Phi) = mu_M(x) - w_b B(x^2) (|Phi|/Phi_ref)")],
 clusters=[("PASSES", "only as a fitted gradient-slot ansatz, calibrated on clusters", "S36", 13, "theorem) and, as a GRADIENT modification, clears every gate and removes 59% of the cluster chi^2:"),
           ("FAILS", "as derived from the action: wrong slot, wrong sign", "S36", 38, "*** So stage 35's mechanism is NOT what the action produces.")],
 cmb=[("FAILS", "peaks/growth/forest: vanishes on FRW, adds no cold component (inherited bare-law rows)", "COMP", 270, "Vanishes on FRW (Y=0) and is second-order in perturbations ⇒ linear CMB/P(k) untouched by construction")],
 gal=[("PASSES", "galaxy interior and 1 Mpc inside its own five-environment matrix", "COMP", 270, "galaxy interior 0.034% of M_b (RAR cost 4×10⁻⁴ dex), galaxy 1 Mpc 1.2% vs the 5.9% strict bound")],
 killed=[("FAILS", "not derivable; the action's own bump fails three ways (B'(0)=1, wrong radial direction, wrong sign)", "RET", 112, "Generates only the excluded mass slot and a B′ gradient slot that fails three ways."),
         ("FAILS", "", "RET", 111, "Fits best of any candidate but is **not derivable** from the action.")],
)

row("A3", "Gas-coupled law term on clusters, g = law (1 + theta k g_gas/a0), and its merger / memory versions (UX3, CU1, UX6, MG1, TM2)",
 what=[("rule", "a cluster term fed by the gas field", "R02B", 166, "Gas term g = law (1 + theta k g_gas/a0) on clusters.")],
 clusters=[("FAILS", "shear keys 14/15 canonical, 10 alt; no k gives 15/15", "R02B", 166, "keys 14 of 15 canonical, 10 alt; no k gives 15 of 15"),
           ("FAILS", "Bullet: DEAD at every reading and lag", "R02B", 167, "DEAD (all seven readings, both footings); TM2 DEAD at every lag (fixed frame)")],
 cmb=[("FAILS", "inherited: adds no early cold component", "FB", 27, "fail: needs a cold component of 5.41 times the baryons")],
 gal=[("NOT EVALUATED", "k fitted on 4 X-COP clusters only", "R02B", 166, "k 13.29 / 14.25 fitted on 4 X-COP")],
 killed=[("FAILS", "KEYS FAIL; Bullet Delta kappa at the subcluster", "R02B", 167, "Bullet Delta kappa at subcluster -0.111 -> -1.158")],
)

row("A4", "Baryonic dark mass: Milgrom's cluster dark baryons, late compact objects, early-collapse black holes, missing baryons (DB1, NA2, GAS1)",
 what=[("baryons (no new species)", "unseen baryons as the cluster deficit", "R02B", 194, "| DB1 | 11-02 to 11-04 | Milgrom's cluster dark baryons. | NO CBDM READING PASSES |")],
 clusters=[("FAILS", "no cluster-dark-baryon reading passes", "R02B", 194, "NO CBDM READING PASSES"),
           ("FAILS", "late compact baryonic objects fail the rows", "R02B", 195, "Late-formed compact baryonic objects. | FAILS (rows), both footings")],
 cmb=[("FAILS", "peaks: baryons-only control off by +1.7e5 in chi^2", "R02B", 89, "baryons only +172,848 / +166,612"),
      ("FAILS", "amount and amplitude exclude missing baryons", "R02B", 197, "MISSING BARYONS EXCLUDED [AMOUNT AND AMPLITUDE] on both footings")],
 gal=[("NOT EVALUATED", "cluster budgets only; no galaxy-row grade in these lanes", "R02B", 194, "Milgrom's cluster dark baryons.")],
 killed=[("FAILS", "early-BH yield must differ by >= 15x", "R02B", 196, "per-star yield must differ by >= 15x")],
)

row("A5", "Primordial black holes as extra mass (PB1-PB4)",
 what=[("compact objects (no particle)", "a mass component that must be paid for", "PB4", 4, "PBHs are a mass component that has to be paid for.")],
 clusters=[("FAILS", "X-COP needs f 1.3-1.7, closed at f >= 0.2 by 0.8-4 dex; Bullet and Coma also fail", "EW1", 22, "FAIL: f ~1.3-1.7 needed, closed at f >= 0.2 by 0.8-4 dex [PB4]")],
 cmb=[("FAILS", "growth: early growth window shut by 2-4 dex", "EW1", 22, "FAIL: early growth window shut 2-4 dex [PB1; PB4]"),
      ("NOT EVALUATED", "peaks and CMB lensing ungraded", "EW1", 22, "R21 PBH extra mass (PB1-PB4)")],
 gal=[("FAILS", "no shared fraction for SPARC and X-COP (alt)", "EW1", 22, "FAIL: alt has no shared F for SPARC and X-COP [PB3 1e6606a77c; PB4]")],
 killed=[("FAILS", "PB4: no one (M, f) does every job", "PB4", 3, "Answer: NO.")],
)

row("A6", "a0 that changes with redshift, no dark field (A0Z1 chi sector; FRZ2 power laws; a0 tracking H(z))",
 what=[("rule / field", "a0(z) instead of a cold component", "R02B", 105, "a0 changing with redshift (chi sector; power laws).")],
 clusters=[("NOT EVALUATED", "no cluster gate in these lanes", "R02B", 105, "A0Z1 a0(chi) FAILS; NO FRAMEWORK a0(z) PASSES")],
 cmb=[("FAILS", "forest: every case fails on both footings", "FRZ2", 3, "**NO FRAMEWORK a0(z) PASSES.** Every case fails the forest gate on both footings, including every power law."),
      ("FAILS", "peaks/growth for a0 ~ H(z): recombination deep-MOND, growth tilted x300", "STD", 411, "a rising $a_0\\propto H(z)$ with no dark field (recombination is deep-MOND, growth on an attractor tilted ×300)")],
 gal=[("NOT EVALUATED", "the lanes grade the forest row only", "FRZ2", 1, "FRZ2 RESULT: the forest row with a0 allowed to change with z")],
 killed=[("FAILS", "forest gate; nearest power law reads 252 / 167 against 4", "R02B", 105, "nearest (1+z)^0.5 reads 252 / 167")],
)

row("A7", "AeST-type mass term / khronon plus a term (the published relativistic MOND that carries a dust-like mode; v3, v4, EW2)",
 what=[("field (aether-scalar mass term)", "one length 1/mu for the dust-like mode", "R02B", 31, "AeST with that term; then AeST on the web, hot wells and discs.")],
 clusters=[("NOT EVALUATED", "no X-COP-level test found for AeST", "EW1", 5, "UNGRADED: no X-COP-level test found [lit, PROVISIONAL]")],
 cmb=[("PASSES", "peaks: literature fit only, PROVISIONAL", "EW1", 5, "PASS: Planck TT/TE/EE fit (Skordis-Zlosnik 2021 PRL) [lit, PROVISIONAL]"),
      ("FAILS", "growth for the record's khronon + term: mu_K cap 24-172x below sigma8's need", "R02B", 30, "published cap mu_K <= 14.8 h/Mpc sits 24-172 times below what sigma8 needs")],
 gal=[("FAILS", "published AeST fails rows 3 and 6; Cassini Q2 fails", "R02B", 37, "fails rows 3 and 6 at every published configuration")],
 killed=[("FAILS", "EW2 NO-GO FOR THE CLASS: one length cannot hold CMB-lensing amplitude and galaxy rows", "R02B", 31, "one length 1/mu cannot hold both the CMB-lensing amplitude (mu >= 10 Mpc^-1) and the galaxy rows")],
)

# ----------------------------------------------------------------------------------------------
# B. A cold component (the CMB's 5.41) as a field / fluid, with a rule placing it
# ----------------------------------------------------------------------------------------------
row("B1", "Route E cold sector: cold dark energy as dust everywhere, law emergent (native rule N, N + response, basin split; FG1; retired 2026-11-01)",
 what=[("fluid (gravitating field component, w = 0) + collapse rule", "", "EM1", 8, "the cold sector is dust everywhere, there is no law force, and the RAR is emergent."),
       ("", "", "CT", 3, "Cold dark energy is a gravitating field component, never a particle.")],
 clusters=[("PASSES", "X-COP: native +0.013, rms 0.075", "CT", 28, "Native +0.013, 0.075 PASS"),
           ("PASSES", "Bullet: pre-FG1 harness only", "EW1", 13, "PASS: main 4.6x, sub 4.9x in candidate B's harness (09-28, pre-FG1)"),
           ("FAILS", "outer cluster shear: G-OUT-M3 +4.41 on measured gas", "CT", 26, "Native **12 of 15, G-OUT-M3 +4.41, +4.13**.")],
 cmb=[("PASSES", "peaks: footing background + cold component", "EW1", 13, "PASS: footing background + cold component [QX15]"),
      ("NOT DECIDED", "growth/CMB: a window, not a pass; lower cells undetermined", "CT", 40, "**Window, not a pass.** Lower cells UNDETERMINED"),
      ("NOT EVALUATED", "forest: no forest gate in the closing table (G15 is plik-lite and DES Y3)", "CT", 40, "| **G15 Growth, CMB** | raw plik-lite, DES Y3 |")],
 gal=[("FAILS", "KiDS isolated lenses fail for all four candidates", "FG1", 28, "| Ln KiDS isolated | **FAIL** class LAW, dchi2(H2H-L2H) +434.4, alt +463.5 [READ FC1]"),
      ("FAILS", "dwarfs: ultra-faint +1.186 (Z +9.71)", "CT", 33, "Native P1 FAILS 5 of 5, ultra-faint +1.186 (Z +9.71)"),
      ("FAILS", "spirals hold the dust (wall 1): f_Q 0.872 against 0-0.2", "R02B", 78, "f_Q 0.872 [0.54, 1.07] (LC1) against a need of about 0-0.2")],
 killed=[("FAILS", "FG1 closing grade: all four candidates fail", "FG1", 1, "ROUTE E DOES NOT SURVIVE ON MEASURED DATA [GAS-CONDITIONAL]"),
         ("retired", "owner decision 2026-11-01", "RET1101", 6, "**The cold sector is no longer a candidate:** route E, native rule N, N + response, the basin split")],
)

row("B2", "Form B: cold dark energy counted once (rules 1-5, owner 2026-11-09) with rule 6 = the law unscaled inside the third caustic (owner 2026-11-29)",
 what=[("field component + two rules (rule 5 hot branch, rule 6 junction)", "", "FB", 11, "cosmic amount, never a particle) clumps everywhere. Around condensed baryons the a0 law describes how that component"),
       ("", "", "R6", 15, "the cold component is the law's own halo, unscaled, inside the third caustic of the")],
 clusters=[("NOT DECIDED", "X-COP: retained fraction 1.095 [0.885, 1.259], at the ceiling; depends on the hydrostatic mass", "SC", 171, "| fragile | DEPENDS ON AN UNTESTED ASSUMPTION | yes (RB1R: the same numbers to three decimals) |"),
           ("NOT DECIDED", "Bullet: consistent only if stripped gas is counted; subcluster 2.6 sigma low", "SC", 175, "| \"CONSISTENT [STRIPPING-DEPENDENT]\" | fragile | DEPENDS ON AN UNTESTED ASSUMPTION |"),
           ("FAILS", "outer cluster shear: G-OUT-M3 +4.41 (stat), about +3.0 to +3.5 with systematics", "FB", 34, "fail: ZN4 +4.41 with statistics only, about +3.0 to +3.5 with systematics"),
           ("FAILS", "groups fail every share rule tried", "FB", 31, "fail in every share rule tried")],
 cmb=[("PASSES", "peaks: the 5.41 component is in B (share fitted to the CMB)", "FB", 27, "pass: that component is in B"),
      ("PASSES", "growth, CMB lensing: carried from the cold reference (trivially)", "SC", 181, "PASSES TRIVIALLY | no | Linear content is the cold reference; the share is fitted to the CMB."),
      ("PASSES", "forest at flux level at the third caustic: blind hold, fragile to gas smoothing", "R6", 31, "(\"CAUSTIC 3 HOLDS, BLIND, FRAGILE (lam_x0.5)\", XJ1R)"),
      ("FAILS", "weak-lensing amplitude (row 25), mostly the CMB-fitted reference's own tension", "R6", 45, "\"ROW FAILS WITH THE EXACT JUNCTION\" on both footings")],
 gal=[("PASSES", "SPARC rms 0.0563 / 0.0558 (equals the law)", "FB", 25, "pass, rms 0.0563 / 0.0558 against a line of 0.0660"),
      ("FAILS", "KiDS pooled outer points, worst -0.635 dex (host-free: NO POWER)", "FB", 32, "fail on B21's pooled points, worst -0.635 dex"),
      ("FAILS", "DF2, DF4, NGC 147, IC 1613 (row 36)", "SC", 196, "Rule 6 does not touch them: form B's fail stays.")],
 killed=[("NOT DECIDED", "not killed (adopted as a form, not as a pass); rule 6 not constructible in its action family", "JCL1", 14, "**The joint is CLOSED in the member sense: it is NOT CONSTRUCTIBLE in form B's action family.**"),
         ("FAILS", "open item 1: no equation of motion gives the disc layout", "FB", 39, "No equation of motion makes the cold component take the law's shape around a disc.")],
)

row("B3", "HY1 hybrid: the law with kappa free plus the CMB's cold component (v3s K(Q) dust) beside it",
 what=[("law + field component (K(Q) dust), counted twice", "", "HY1", 4, "The component is the record's cold dark energy (v3s's K(Q) dust); it is never called dark matter")],
 clusters=[("FAILS", "X-COP at every kappa: inner bin -1.09 to -1.15 dex", "HY1", 31, "FAIL at every kappa: mean -0.62 to -0.81, rms 0.76-0.88, inner bin (0-0.25 R500) -1.09 to -1.15 dex"),
           ("NOT EVALUATED", "Bullet", "HY1", 33, "| C3b Bullet | NOT EVALUABLE (see disclosure 3) | NOT EVALUABLE | n/a |")],
 cmb=[("PASSES", "peaks: carried, the amount is pinned by F1A's CMB fit, R = 5.41", "HY1", 13, "f is pinned by F1A: R = 5.409583 (canonical) and 5.412268 (alt)."),
      ("PASSES", "CMB lensing, growth (no independent power), forest Jeans length", "HY1", 36, "PASS: CMB lensing chi^2 8.560 <= 18.48; fsigma8 Rf 1 (CE2 convention, no independent power)"),
      ("NOT EVALUATED", "the law on the linear web at kappa > 0", "HY1", 37, "| C6b law on the linear web, kappa > 0 | NOT EVALUABLE (cmb3.py running) |")],
 gal=[("FAILS", "SPARC at every kappa: rms 0.465-0.658, M/L at the floor", "HY1", 30, "FAIL at every kappa: rms 0.465-0.658, U pinned at the 0.30 floor; **window empty**"),
      ("PASSES", "KiDS at kappa 0.05-0.35 only", "HY1", 34, "PASS on [0.05, 0.35] (edges 0.044 / 0.399)")],
 killed=[("FAILS", "frozen label NO VERDICT; under the kill clause FAIL: discs must shed >= 96 %", "HY1", 76, "Discs would have to shed at least 96 % of it (98.8 % at kappa 1/2, canonical)."),
         ("", "", "HY1", 1, "NO VERDICT on both footings by the frozen M3 rule; under it, SPARC and X-COP fail at every kappa")],
)

row("B4", "v3s's own K(Q) dust at galaxy-allowed mu_K (the frozen v3s, 2026-10-24)",
 what=[("field term K(Q) = mu_K^2 (Q - 1)^2 in the action", "", "V3S", 16, "K(Q) = μ_K²(Q − 1)²,  μ_K < 0.1 Mpc⁻¹")],
 clusters=[("FAILS", "cores 1.5-1.7 x the law in 0.3-1 Mpc", "V3S", 45, "1.5–1.7 × the law in 0.3–1 Mpc; Z 4.5–5.5 all-source")],
 cmb=[("FAILS", "linear growth / CMB: sigma8 ratio 0.003-0.005", "V3S", 46, "σ₈/σ₈,dust 0.003–0.005 at galaxy-allowed μ_K"),
      ("FAILS", "no radiation era: BBN needs mu_K >= 1.84e8 h/Mpc", "V3S", 47, "stiff a⁻⁶ partner; BBN needs μ_K ≥ 1.84e8 h/Mpc"),
      ("NOT DECIDED", "forest with the beta K^2 completion: UNDECIDED as frozen (fails 80/80 cells if the cap is ignored)", "V3S", 65, "**UNDECIDED** under the frozen rule")],
 gal=[("PASSES", "SPARC rms 0.054 / 0.054", "V3S", 28, "rms 0.054 / 0.054 dex, one Υ per galaxy")],
 killed=[("FAILS", "one cold field cannot be weightless in galaxies and weigh in clusters; a separate dust double-counts", "V3S", 41, "A separate dust that does those things double-counts in galaxies: it is CDM under another name.")],
)

row("B5", "KD1 + KQ1: the same K(Q) dust with its amplitude unpinned, set at the CMB/BBN line mu_K = 8.89e6 per Mpc",
 what=[("field term (n = 1 polytrope, Jeans wavenumber mu_K)", "", "KD1", 30, "**How it clusters.** The sector is an n = 1 polytrope with a fixed physical Jeans wavenumber mu_K (QX3, Lean)."),],
 clusters=[("FAILS", "X-COP mean -0.703, rms 0.803; groups 1/20", "KD1", 59, "**FAIL**: mean -0.703, rms 0.803 (plain law was +0.468)"),
           ("FAILS", "KQ1: cannot form the cored cluster profile at any mu_K", "KQ1", 1, "K(Q) dust in the law's field at X-COP CANNOT FORM the cored cluster profile, on either footing")],
 cmb=[("PASSES", "peaks: amplitude fixed from QX15's primary fit", "KD1", 43, "fixed once from QX15's primary TT/TE/EE fit"),
      ("PASSES", "CMB lensing chi^2 8.56", "KD1", 56, "PASS: chi^2 8.56, Delta chi^2 0.00"),
      ("PASSES", "growth: label from G9a's window, no separate dataset", "KD1", 57, "| G9b growth (label from G9a's window, as QX3 ruled; no separate dataset) | PASS | PASS |"),
      ("NOT EVALUATED", "forest: no forest gate in KD1", "KD1", 21, "**Label: FAIL. The one fixed setting passes the background and CMB lensing but fails G1 to G7.")],
 gal=[("FAILS", "SPARC Z -0.719, rms 0.817 (line 0.146)", "KD1", 58, "**FAIL**: Z -0.719, rms 0.817 (line 0.146)")],
 killed=[("FAILS", "the pincer: CMB/BBN need mu_K >= 8.9e6, galaxies allow at most 79", "R02B", 87, "CMB and BBN need mu_K >= 8.9e6 Mpc^-1, galaxies allow at most 79")],
)

row("B6", "One dust stiffness for CMB, clusters and galaxies: MK1 (quadratic), MK2 (exponential), PIK1 / PIK2 (gated on the law's halo density), CLS1 (a cluster state in the action)",
 what=[("field term (one K(Q) for all scales)", "", "MK1", 24, "With the quadratic K(Q) of action (A), read as form B, no single mu_K is allowed by the CMB,")],
 clusters=[("FAILS", "X-COP has no value at any mu_K (best rms 0.263 / 0.255)", "MK1", 32, "**X-COP has no value at all.**"),
           ("FAILS", "PIK2: X-COP passes for no gate, best rms 0.39", "PIK2", 6, "X-COP passes for no gate, at no threshold, at no mu_K. The best rms is 0.39 against the 0.10 line."),
           ("FAILS", "CLS1: no static cluster state at form B's mu_K, 0 of 7", "CLS1", 4, "**At form B's own mu_K (>= 198.25 per Mpc): NO STATE / NO STATE, proven on all seven clusters.**")],
 cmb=[("PASSES", "only at mu_K >= 198 (cold by z 3400) and >= 2.51e4 (lensing shape)", "MK1", 27, "The CMB needs mu_K >= 2.51e4 per Mpc for its lensing shape"),
      ("PASSES", "PIK2: CMB-ONLY", "PIK2", 1, "CMB-ONLY / CMB-ONLY (canonical / alt), blind label unchanged")],
 gal=[("FAILS", "galaxy rows end far below the CMB line: KiDS 1.00 / 0.77, SPARC 7.1 / 5.6 per Mpc", "MK1", 29, "KiDS ends at 1.00 / 0.77, groups at 1.51 / 1.38, SPARC at 7.1 / 5.6")],
 killed=[("FAILS", "NO VALUE / NO VALUE; binding pair Jeans line vs KiDS, factor 2.5e4 / 3.3e4", "MK1", 30, "The binding pair is the Jeans line against KiDS, a factor of **2.5e4 / 3.3e4**."),
         ("", "", "MK2", 1, "MK2 RESULT: the exponential dust term. NO VALUE / NO VALUE (canonical / alt).")],
)

row("B7", "Stiffness keyed on one clock variable: expansion theta (TK1), acceleration (AKD1), engineered kinetic function (CLOSE-1)",
 what=[("field term (keyed K)", "", "R02B", 61, "Dust stiffness keyed on the clock's expansion.")],
 clusters=[("NOT EVALUATED", "the collapse was not graded", "AKD1", 3, "**Part B (the collapse): NOT GRADED.**")],
 cmb=[("PASSES", "TK1 background: stiff, Jeans margin 1.19", "TK1", 6, "stiff there (Jeans line met with a margin of 1.19)"),
      ("FAILS", "AKD1: not well-posed around FRW", "AKD1", 3, "**Label, canonical and alt: BREAKS AT A1** (NOT WELL-POSED AROUND FRW).")],
 gal=[("NOT EVALUATED", "breaks before galaxies form", "TK1", 6, "It fails where every forming structure goes: through turnaround.")],
 killed=[("FAILS", "TK1 BREAKS AT TURNAROUND", "TK1", 3, "**Label, canonical and alt: BREAKS AT TURNAROUND.**"),
         ("FAILS", "CLOSE-1 FOLDS", "R02B", 63, "Engineered kinetic function with a narrow compressibility interval. | FOLDS / FOLDS")],
)

row("B8", "Gated or running K(Q) dust (11-08 family): running K-mass KR1 / KR2, cold-gas key BG1, potential-gated Jeans PJ1, merger-decohered core WD1, host khronon wind XF1",
 what=[("field term with a gate or running mass", "", "R02B", 96, "Running K-mass (DBI K(Q)); present-day mu_K window.")],
 clusters=[("FAILS", "KR2: X-COP core cannot form at any mu_K(0) in 0.1-79.43", "KR2", 1, "X-COP's core cannot be formed at any mu_K(0) in 0.1-79.43 Mpc^-1"),
           ("FAILS", "WD1: 4 of 11 gates", "R02B", 99, "4 of 11 gates; KiDS max shift 0.297")],
 cmb=[("FAILS", "BG1: dark-ages gate and discs disjoint by 400", "R02B", 97, "dark-ages gate alpha <= 2.5, discs need >= 1000: disjoint by 400"),
      ("FAILS", "PJ1: 0 of 756 cells", "R02B", 98, "0 of 756 cells per footing")],
 gal=[("FAILS", "KR1: galaxies capture the dust, SPARC rms 0.777", "KR1", 1, "the mass runs, but galaxies capture the dust"),
      ("FAILS", "XF1: Coma UDG shortfall +1.41 dex", "R02B", 100, "Coma UDG shortfall +1.412 / +1.409 dex")],
 killed=[("FAILS", "FAIL / FAIL each", "R02", 292, "Running K-mass, cold-gas key, potential-gated Jeans scale, merger-decohered core,"),
         ("", "", "R02", 293, "host wind: FAIL / FAIL each.")],
)

row("B9", "Screens on the law or on the component: own-density screening SQ1, tidal-signature switch TS1",
 what=[("rule / field term", "", "R02B", 66, "Cold component screening the phantom by its own density.")],
 clusters=[("NOT EVALUATED", "first failing gate is earlier", "SQ1", 1, "SQ1 RESULT: FAIL / FAIL (criteria 7e8fa69c63), first failing gate Q1 depletion dynamics")],
 cmb=[("NOT EVALUATED", "no CMB-era gate reached", "TS1", 1, "TS1 RESULT (criteria 4b352f2a37): every sub-variant FAILS on both footings")],
 gal=[("FAILS", "SQ1: KiDS 0.618 dex, SPARC rms 0.127", "R02B", 66, "KiDS 0.618 / 0.658 dex, SPARC rms 0.127"),
      ("FAILS", "TS1: SPARC rms 0.122 against 0.066", "R02B", 65, "switch alone SPARC rms 0.122 / 0.124 against 0.066")],
 killed=[("FAILS", "FAIL / FAIL (both footings)", "R02", 293, "Screening by the component's own density (SQ1) and a tidal switch on the law (TS1):"),
         ("", "", "R02", 294, "FAIL / FAIL. A cluster state in the action")],
)

row("B10", "QX7 switched cold-dark-energy window (iter_4-7) and its late-heated cells CE2",
 what=[("field component switched by something other than its own density", "", "EW1", 15, "R14 QX7 switched cold dark energy (iter_4 window; iter_5-7)")],
 clusters=[("FAILS", "groups <= 5/20; X-COP rms >= 0.235; iter_7 shape fail", "EW1", 15, "FAIL: rms >= 0.235 (iter_4); iter_7 SHAPE FAIL [QX7]"),
           ("FAILS", "CE2 late-heated: X-COP +0.324 / +0.287", "R02B", 91, "C3: X-COP +0.324 / +0.287")],
 cmb=[("PASSES", "primary CMB in window cells C1/C2/C4 (C3 tension)", "EW1", 15, "PASS: window cells C1/C2/C4 harmless, C3 TENSION [QX15]"),
      ("PASSES", "CMB lensing: scoped, idealised cores", "EW1", 15, "PASS_SCOPED: iter_4 270-cell window, idealised cores [QX7]")],
 gal=[("FAILS", "KiDS over-predicted by 0.15-0.27 dex", "EW1", 15, "FAIL: iter_4 window KILLED, KiDS over-predicted 0.15-0.27 dex [QX10 f8d51400c8]")],
 killed=[("FAILS", "QX10: KILLED in all four cells by galaxy lensing", "QX10", 1, "KILLED (all four cells, by iter_2: galaxy lensing)")],
)

row("B11", "Time-dependent cold component: decays late (LD1), kicked carrier (CK1 / CK2), born clumped (NC2 / NC4)",
 what=[("fluid with a history", "", "FT", 63, "graded (local, nonlocal, AeST, nuHDM), every time-dependent sector (late heating, a kick: the law's own escape speeds")],
 clusters=[("NOT DECIDED", "CK1: X-COP NO VERDICT (mixed over cells); Bullet open", "CK1", 5, "G2 X-COP, MW and G7 NO VERDICT (MIXED over the RM cells)"),
           ("FAILS", "NC4: hosts in R500 hold 0.0091 / 0.0078 of the component", "R02B", 93, "hosts in R500 hold 0.0091 / 0.0078 of the component")],
 cmb=[("FAILS", "LD1: CMB-lensing chi^2 46.3 / 53.0 against 18.48", "R02B", 90, "CMB-lensing chi^2 46.3 / 53.0 against 18.48"),
      ("FAILS", "NC2: primary CMB tolerates a clumping bias of only 0.997-1.001", "R02B", 93, "primary CMB tolerates bias 0.99670-1.00142")],
 gal=[("FAILS", "CK1 at every kick 500-650 km/s; binding gate T, the SPARC high-mass tail", "CK1", 3, "FAILS (rows) at every v_k in {500, 525, 550, 575, 600, 625, 650} km/s on both footings"),
      ("", "", "CK1", 4, "T (SPARC high-mass tail, every v_flat >= 250 km/s galaxy, every RM cell)")],
 killed=[("FAILS", "LD1 FAIL; CK1 FAILS (rows); CK2 NO RELEASE TERM; NC2 FAIL; NC4 FAILS (rows)", "LD1", 1, "LD1: a cold component that decays late cannot pass the CMB wall. FAIL, both footings")],
)

row("B12", "Late conversion or segregation of the CMB-era component (SS1 variants A-I, SS2 virial gate, SS3 into vacuum, SS4 late pressure, SS5 segregation)",
 what=[("rule (conversion) on a field component", "", "R02B", 173, "Late self-shielded conversion of the CMB-era component (R = 5.4092).")],
 clusters=[("FAILS", "groups keep 0.21-0.45 M_b against 1.23-3.46", "R02B", 173, "A: groups keep 0.21-0.45 Mb against 1.23-3.46")],
 cmb=[("FAILS", "growth: sigma8 0.654, S8 0.670 (SS2); CMB lensing NO VERDICT", "R02B", 174, "growth sigma8 0.654, S8 0.670; CMB lensing NO VERDICT"),
      ("FAILS", "SS3: BAO + SN +283 / +287", "R02B", 175, "rho_DE rises 143 % / 145 %; BAO + SN +283 / +287")],
 gal=[("FAILS", "SS4: KiDS max 0.219 / 0.204 dex", "R02B", 176, "max 0.219 / 0.204 dex")],
 killed=[("FAILS", "all fail on both footings (SS5 NO VERDICT)", "R02B", 180, "\"all fail on both footings\"")],
)

row("B13", "QX27 power-law-tail retention sector (cold until z 10, then heated once)",
 what=[("fluid (heated cold-dark-energy sector, no particle)", "", "QX27", 3, "TEST lane: COLD DARK ENERGY sector, no particle, no LCDM inputs.")],
 clusters=[("PASSES", "X-COP at n 3.5-4 on both footings; groups pass", "EW1", 16, "PASS: n 3.5-4 on both footings (canonical also n 5-6;")],
 cmb=[("FAILS", "growth + forest Delta chi^2 231-1059 against 4", "EW1", 16, "FAIL: growth + forest Delta chi2 231-1059 vs 4 [QX27 G6]"),
      ("NOT EVALUATED", "primary CMB ungraded in QX27", "EW1", 16, "R15 QX27 tail-retention sector")],
 gal=[("FAILS", "SPARC passes canonical, fails alt (Upsilon 0.49)", "EW1", 16, "SPLIT: PASS canonical / FAIL alt (U 0.49) [QX27 497936beb0]")],
 killed=[("FAILS", "G6 growth + forest and G8 phase-space capture (Liouville bound violated 1e3-7e3x)", "QX27", 1, "FAILS at G6 (growth + forest) and G8 (phase-space capture), and at G1 on the alt footing")],
)

row("B14", "SE1 shock-entropy sector at action level (wall 4)",
 what=[("fluid sector with entropy, field equations certified", "", "EW1", 20, "R19 SE1 shock-entropy sector (wall 4)")],
 clusters=[("FAILS", "strict closure X-COP f <= 0.04", "EW1", 20, "FAIL: strict closure X-COP f <= 0.04 [SE1]")],
 cmb=[("PASSES", "CMB lensing and BBN at the CMB-fixed setting", "EW1", 20, "PASS: G9 at CMB-fixed setting [SE1]"),
      ("NOT EVALUATED", "primary CMB and growth ungraded in the matrix row", "EW1", 20, "R19 SE1 shock-entropy sector (wall 4)")],
 gal=[("FAILS", "KiDS fails every alpha; no common alpha (5/3 vs <= 2/3)", "EW1", 20, "FAIL: no common alpha (needs 5/3 vs discs <= 2/3) [SE1]")],
 killed=[("FAILS", "static solutions isentropic, f <= 0.04", "SE1", 1, "SE1: the shock-entropy sector at action level. FAIL; the last physics class is closed")],
)

row("B15", "QX12 warm / isothermal sea and host-temperature step; QX13 virial-shock sector with an entropy floor",
 what=[("fluid (warm or shock-heated sector)", "", "QX12", 10, "- **T1:** cold for z > 10 (CMB peaks and lensing shape).")],
 clusters=[("FAILS", "QX12 host-temperature step: near miss, X-COP -0.075 / 0.110", "QX12", 20, "| **FAIL**, near miss | X-COP -0.075/0.110 (gas-trace -0.037/0.105) from the plain law's +0.47"),
           ("FAILS", "QX13: X-COP +0.463 / +0.430 (under) for every c_0", "QX13", 24, "**+0.463 / 0.472, FAIL (under)**")],
 cmb=[("FAILS", "QX13 CMB lensing: entropy floor 6000x above adiabatic", "EW1", 21, "FAIL: entropy floor 6000x above adiabatic J0, not primordial [QX13]")],
 gal=[("PASSES", "galaxy gates fix the sound speed", "QX13", 23, "G5 2e-4, G6 -0.045, G7 -6e-5: pass")],
 killed=[("FAILS", "every sector class graded FAILS", "QX12", 1, "QX12: the constraint triangle. Every sector class graded FAILS; one non-barotropic class is left, ungraded")],
)

row("B16", "Khronon dust at Omega_tau = Omega_dm with a mass floor (BSK2 / BSK3, 2026-09-25)",
 what=[("field (the khronon itself as FRW dust)", "", "STD", 264, "PAPER32 left exactly one route open: a khronon sector that itself behaves as dust on FRW (Blanchet–Skordis).")],
 clusters=[("NOT EVALUATED", "no cluster gate in BSK2 / BSK3", "STD", 275, "pending its second gate: BSK3, the KiDS-1000 isolated-lensing leg")],
 cmb=[("PASSES", "sigma8 only above the mass floor mu >= 4.7e-27 eV", "STD", 272, "The gate passes only above a **derived khronon-mass floor: μ ≥ 4.7×10⁻²⁷ eV**"),
      ("FAILS", "sigma8 at the published BS24 mass: 26x under", "STD", 271, "**FAILS 26× under in amplitude** (ratio 0.037)"),
      ("NOT EVALUATED", "peaks and forest not graded", "STD", 270, "**The σ₈ gate (pre-registered band [0.80, 1.20] vs 0.811):**")],
 gal=[("FAILS", "KiDS isolated lensing Delta chi^2 +373.7 / +364.1 (gate < 100)", "STD", 284, "its real-mass halos score Δχ² +373.7/+364.1 all points")],
 killed=[("FAILS", "BSK3 KiDS gate", "STD", 284, "**BSK3 — the khronon-dust KiDS gate FAILS.**")],
)

row("B17", "THE COMPLETION's single-field dark sector (v9: DBI khronon dust is Omega_dm) and the condensate polytrope; closed by the mu-pincer",
 what=[("field (one condensate carries both a0 and the dust)", "", "COMP", 10, "\"The DBI khronon's dust is Ω_dm\" (§1.2) pins")],
 clusters=[("FAILS", "shift-charge cluster route withdrawn; 23-33 % core yield withdrawn", "COMP", 268, "**withdrawn**: killed by the 1-Mpc confrontation"),
           ("FAILS", "", "STD", 408, "The 23–33% cluster-core yield built on it is **withdrawn as a live number**")],
 cmb=[("PASSES", "peaks: TT unchanged to 0.069 % (CLASS run)", "COMP", 264, "TT unchanged to **0.069%**, P(k=0.2) to 1.71%. Indistinguishable from CDM"),
      ("FAILS", "growth: P(k = 0.2) suppressed 44-100 %, 18-300x above the ceiling", "COMP", 11, "18–300× above the P(k = 0.2) ceiling; P(k = 0.2) is suppressed"),
      ("", "", "COMP", 12, "44–100%."),
      ("NOT EVALUATED", "forest not graded for this sector", "COMP", 264, "| 9 | **CMB acoustic peaks** — real CLASS run |")],
 gal=[("FAILS", "pressure cannot keep the dust out of galaxies; double counts 2.7-4.4x", "STD", 410, "**pressure cannot keep Ω_dm out of galaxies.**"),
      ("FAILS", "", "STD", 414, "A cold Ω_dm that double-counts with the boost in galaxies by 2.7–4.4×")],
 killed=[("FAILS", "mu-pincer", "STD", 410, "18–300× above the repository's own 3%-$P(k{=}0.2)$ ceiling: **the v9 single-field dark sector is excluded**"),
         ("", "", "COMP", 10, "1. **The single-field dark sector is EXCLUDED.**")],
)

row("B18", "Acceleration-triggered carrier (AT1-AT4): a state of the framework's own field that converts where y_b > y_v",
 what=[("field state + conversion rule put in by hand", "", "AT", 7, "The carrier is a state of the framework's own field, not a new particle species")],
 clusters=[("PASSES", "X-COP 1.18 / 1.23; Harvey colliding clusters +0.054 (two cells, alternative threshold set)", "AT", 13, "y_v0 = 0.1: flagship ≤ 0.074 dex at z = 0.5–2.5; galaxies +0.057 dex; X-COP 1.18/1.23"),
           ("NOT EVALUATED", "outer cluster shear and the Bullet itself are not among the graded gates", "AT3", 2, "Galaxies, X-COP, KiDS, Harvey, S_8, the forest on its observable, and the flagship at")],
 cmb=[("PASSES", "S8 0.784; forest on its flux 2.5 % (L365 rule)", "AT", 13, "S_8 0.784 (strict too); forest on the flux 2.5%."),
      ("NOT DECIDED", "strict 5.3 keV forest line not decidable in the box", "AT", 27, "The strict 5.3 keV forest line, which the record's box cannot decide."),
      ("NOT EVALUATED", "peaks: not among the graded gates; the carrier's mass is assumed", "AT", 31, "The carrier is a state of the framework's own field, and its mass is still required.")],
 gal=[("PASSES", "galaxies +0.057 dex; KiDS -27.0 / -24.5", "AT", 13, "KiDS −27.0/−24.5; Harvey fit +0.054"),
      ("FAILS", "cosmic shear, best case 1.26 against 1.2", "AT4", 83, "region cap for every kick Harvey allows, at the common cell and at the window-top corner alike (best case 1.259).")],
 killed=[("FAILS", "cosmic shear (AT4): carrier stays bound in groups and clusters", "AT", 22, "**What stops it: cosmic shear, on the resolution-free estimate (AT4).**")],
)

row("B19", "NED mutation survivors: stiffness switch keys for form B's dust (db^2/rb, No^2/rb; NED5's No^3/rb)",
 what=[("rule (switch key on the dust stiffness)", "", "NED2", 19, "every one of them is **PARTIAL (W1 ONLY)**: no stiffness key answers W2 (amount) or")],
 clusters=[("NOT EVALUATED", "W2, W3 and every T row not computed; clusters stay at the law's level", "NED2", 130, "so clusters stay at the law's level (T1 is not moved).")],
 cmb=[("PASSES", "gated early rows (cold share at the CMB, early dust, growth) for 130 formulas", "NED2", 17, "fail no gated row and have a decided settled surface; **130 do so on both footings**"),
      ("NOT DECIDED", "forest only at constant-f edges; H7 at flux level not gated", "NED2", 148, "H14 (exchange with dark energy), H4 inside a collapsing minihalo, H7 at flux level, H9 beyond the soft region,")],
 gal=[("FAILS", "amount (W2): all the dust inside 60 r_M is 1.9-3.2 M_b against 59.5", "NED5", 24, "dust inside 60 r_M is 1.9 to 3.2 M_b against 59.5.")],
 killed=[("FAILS", "NED5: frozen NOT EVALUABLE; every run DOES NOT FORM", "NED5", 14, "**What every run shows, reported beside it: DOES NOT FORM, on both footings, at every mass, in every bracket**")],
)

row("B20", "Route-E-era single-component rules: one cold component for everything (MC1), one-field phase change (PC2), max rule g = max(law, g_b + g_c) (MX1)",
 what=[("rule on one cold component", "", "R02B", 84, "Max rule g = max(law, g_b + g_c).")],
 clusters=[("FAILS", "MX1: G-OUT-M3 +3.80 / +3.28, joint p 0.017 / 0.028", "R02B", 84, "keys 13 of 15, G-OUT-M3 +3.80 / +3.28, joint p 0.017 / 0.028")],
 cmb=[("NOT EVALUATED", "no CMB-era grade in these rows", "R02B", 83, "One cold component for everything; one-field phase change.")],
 gal=[("FAILS", "66-82 % must be gone from discs; PC2 misses by -0.89 dex", "R02B", 83, "66-82 % must be gone from discs; PC2 smallest miss -0.89 dex")],
 killed=[("FAILS", "MC1 ENDS AT REQUIREMENT 4; PC2 KILLED AT GATE 1; MX1 FAILS", "R02B", 83, "MC1 ENDS AT REQUIREMENT 4; PC2 KILLED AT GATE 1")],
)

row("B21", "Cluster-level changes inside form B (CAG3 K1-K5, K2 and its blind / stellar re-runs K2B1 / K2S1, expelled-gas charge GLC2, tracers TR1)",
 what=[("rule (cluster charge level)", "", "R02", 312, "Clusters: five principled changes to the cluster level close")],
 clusters=[("FAILS", "no principled change closes the level; best K2 breaks X-COP by 0.003 dex", "CAG3", 1, "NO PRINCIPLED CHANGE TRIED HERE CLOSES IT (K1-K5)."),
           ("NOT DECIDED", "K2B1: trades the failures, cells disagree", "K2B1", 1, "It trades the failures and does not close them."),
           ("FAILS", "TR1: no tracer follows the missing mass", "TR1", 1, "TR1 RESULT: NO TRACER FOLLOWS (canonical) / NO TRACER FOLLOWS (alt), on both readings")],
 cmb=[("NOT EVALUATED", "cluster-level only; form B's carried CMB rows unchanged", "R02", 313, "nothing (CAG3); candidate K2 trades the failures (K2B1, K2S1); charge tied to expelled gas closes one sample and breaks")],
 gal=[("FAILS", "GLC2 closes one sample then breaks ten KiDS keys", "GLC2", 1, "then BREAKS ten KiDS keys and strains LoCuSS / CCCP / CLASH [FRAGILE]."),
      ("FAILS", "CAG6: no single pattern fits the law's deficit across scales", "CAG6", 1, "No single pattern (constant step, hot-gas fraction, mass or g_bar) fits the law's deficit across scales")],
 killed=[("FAILS", "GLC2 breaks ten KiDS keys; TR1 no tracer", "R02", 314, "ten KiDS keys (GLC2); no tracer follows the cluster's missing mass (TR1).")],
)

row("B22", "Dwarf-side and small-scale additions listed with clusters in 2.17 (external-field rules EFR1, form B's charge delivery CDT1, the dwarf spec DRQ1, earlier dwarf formation EFD1)",
 what=[("rule / linear-spectrum boost", "", "R02", 315, "DF4, NGC 147 and IC 1613, blind or not (EFR1, EFR1R); form B's own charge machinery cannot make the diffuse-galaxy")],
 clusters=[("NOT EVALUATED", "dwarf rows only", "R02", 316, "deficit (CDT1); no candidate meets the dwarf spec inside the record's ranges (DRQ1); boosting small-scale power breaks")],
 cmb=[("FAILS", "EFD1 forest: D ~ 26,000 against gate 4", "EFD1", 17, "at A2 **FOREST BROKEN**: D ~ 26,000 vs gate 4")],
 gal=[("FAILS", "EFR1: no external-field rule fixes row 36", "EFR1", 1, "EFR1 RESULT: NO EXTERNAL-FIELD RULE FIXES ROW 36 (both footings)"),
      ("FAILS", "CDT1: NO", "CDT1", 1, "can form B's own charge machinery produce the diffuse-system deficit? NO."),
      ("FAILS", "DRQ1", "DRQ1", 18, "**NO CANDIDATE MEETS THE SPEC INSIDE THE RECORD'S RANGES**")],
 killed=[("FAILS", "forest (EFD1); no single lensing pattern (CAG6)", "R02", 317, "the forest by about 26,000 against 4 (EFD1). Lensing: no single pattern fits the deficit across scales (CAG6).")],
)

# ----------------------------------------------------------------------------------------------
# P. Particle-type rows: OUTSIDE the no-particle rule (listed so they are not mistaken for candidates)
# ----------------------------------------------------------------------------------------------
row("P1", "[OUTSIDE THE RULE] Light / hot thermal fermion ~11 eV beside the law (HF1, VW1, HC1; rule lifted for those test lanes only)",
 what=[("particle (rule lifted for named test lanes)", "", "R02B", 186, "| HF1 (rule lifted for HF1 only) | 11-02 to 11-04 | Light thermal fermion beside the law.")],
 clusters=[("FAILS", "X-COP +0.392 / +0.360; Coma +1.120", "EW1", 19, "FAIL: +0.392 / +0.360 [HC1]")],
 cmb=[("FAILS", "CMB lensing chi^2 166-194 against 18.48; HF1 gate 1 fails at 5 of 6 masses", "EW1", 19, "FAIL: chi2 166-194 vs 18.48 [HC1 G9]")],
 gal=[("PASSES", "SPARC Z +0.012 / -0.018", "EW1", 19, "PASS: Z +0.012 / -0.018 [HC1 27edbba890]")],
 killed=[("FAILS", "HC1 FAILS 7 of 9 gates; VW1 WINDOW EMPTY", "R02B", 188, "HC1 FAILS 7 of 9 gates")],
)
row("P2", "[OUTSIDE THE RULE] Two-phase superfluid condensate, Berezhiani-Khoury class (QX28; rule relaxed for that lane; QXA1 audit)",
 what=[("condensate of a particle (rule relaxed for this lane only)", "", "QX28", 5, "The owner's no-particle rule is relaxed for this lane only, as it was for HF1.")],
 clusters=[("FAILS", "X-COP +0.120", "EW1", 17, "FAIL: +0.120 [QX28]")],
 cmb=[("FAILS", "peaks: w(1089) 3e4; growth Delta chi^2 140 / 70", "EW1", 17, "FAIL: w(1089) 3e4 [QX28 G6a]")],
 gal=[("PASSES", "SPARC; dSphs pass", "EW1", 17, "R16 QX28 two-phase superfluid (BK class)	PASS: [QX28 9d4b9dae31]")],
 killed=[("FAILS", "G3, G4, G5, G6, G8", "QX28", 1, "FAILS at G3, G4, G5, G6 and G8")],
)
row("P3", "[OUTSIDE THE RULE] Warm relic 188.7 eV (WM1), Lifshitz fermion superfluid (LSF1)",
 what=[("particle (rule lifted)", "", "R02B", 189, "Warm thermal relic 188.7 eV with baryons on the law.")],
 clusters=[("NOT EVALUATED", "first failing gate is seeding", "R02B", 189, "FAIL / FAIL, first failing gate seeding")],
 cmb=[("NOT EVALUATED", "", "R02B", 190, "KILLED AT G0 (both)")],
 gal=[("FAILS", "relic leaves 1-13 % of halos at 1e10-1e11", "R02B", 189, "relic leaves 1-13 % of halos at 1e10-1e11 Msun (line 0.5)")],
 killed=[("FAILS", "WM1 FAIL / FAIL; LSF1 KILLED AT G0", "R02B", 190, "Lifshitz fermion superfluid. | KILLED AT G0 (both)")],
)
row("P4", "[OUTSIDE THE RULE, QUARANTINED, NOT READ] Path A dark medium (particle_path_a/, owner lift 2026-11-30)",
 what=[("dark medium with its own dynamics; lane ids PA", "listed only; the folder was not opened", "PATHA", 9, "5.41 x baryon component a dark medium with its own dynamics (for example a two-phase superfluid condensate).")],
 clusters=[("NOT EVALUATED", "not read here", "PATHA", 15, "Every Path A file lives under `particle_path_a/`, at the repository root, and nowhere else.")],
 cmb=[("NOT EVALUATED", "not read here", "PATHA", 15, "Every Path A file lives under `particle_path_a/`, at the repository root, and nowhere else.")],
 gal=[("NOT EVALUATED", "not read here", "PATHA", 15, "Every Path A file lives under `particle_path_a/`, at the repository root, and nowhere else.")],
 killed=[("NOT EVALUATED", "a Path A result is never the framework's", "PATHA", 22, "No scorecard row, STANDING.md block, README block, paper or briefing page quotes a Path A number as the framework's.")],
)

# ----------------------------------------------------------------------------------------------
# Closing-paragraph citations (column "closing")
# ----------------------------------------------------------------------------------------------
CLOSING = [
 ("SC", 181, "PASSES TRIVIALLY | no | Linear content is the cold reference; the share is fitted to the CMB."),
 ("R6", 31, "(\"CAUSTIC 3 HOLDS, BLIND, FRAGILE (lam_x0.5)\", XJ1R)"),
 ("SC", 171, "The graded class reads 1.095 [0.885, 1.259] in both builds"),
 ("SC", 171, "| fragile | DEPENDS ON AN UNTESTED ASSUMPTION | yes (RB1R: the same numbers to three decimals) |"),
 ("SC", 175, "Passes only if the subcluster's stripped gas is counted; nothing measures it."),
 ("FB", 30, "the subcluster's mass inside 300 kpc is 2.6 sigma low"),
 ("FB", 34, "fail: ZN4 +4.41 with statistics only, about +3.0 to +3.5 with systematics"),
 ("SC", 176, "G-OUT-M3 falls from +4.41 / +4.07 to +3.64 / +3.31 (f* 0.034)"),
 ("FB", 31, "fail in every share rule tried"),
 ("R6", 45, "\"ROW FAILS WITH THE EXACT JUNCTION\" on both footings"),
 ("SC", 183, "Most of this fail is the one any cold component fitted to the CMB carries. Not blind."),
 ("FB", 32, "fail on B21's pooled points, worst -0.635 dex"),
 ("SC", 196, "Rule 6 does not touch them: form B's fail stays."),
 ("JCL1", 14, "**The joint is CLOSED in the member sense: it is NOT CONSTRUCTIBLE in form B's action family.**"),
 ("JCL1", 111, "Rule 6 stays NOT DERIVED, and by this statement it is not derivable inside this family, in the member sense."),
 ("R6", 34, "The clock's own flow delivers 1 to 12 % of the charge the layout needs"),
 ("NOGO1", 1, "NOGO1: a no-go for the counted-once halo of a conserved cold field"),
 ("CT", 28, "Native +0.013, 0.075 PASS"),
 ("CT", 26, "Native **12 of 15, G-OUT-M3 +4.41, +4.13**."),
 ("FG1", 1, "ROUTE E DOES NOT SURVIVE ON MEASURED DATA [GAS-CONDITIONAL]"),
 ("AT", 13, "y_v0 = 0.1: flagship ≤ 0.074 dex at z = 0.5–2.5; galaxies +0.057 dex; X-COP 1.18/1.23"),
 ("AT", 22, "**What stops it: cosmic shear, on the resolution-free estimate (AT4).**"),
 ("AT4", 83, "region cap for every kick Harvey allows, at the common cell and at the window-top corner alike (best case 1.259)."),
 ("EW1", 16, "FAIL: growth + forest Delta chi2 231-1059 vs 4 [QX27 G6]"),
 ("MK1", 27, "The CMB needs mu_K >= 2.51e4 per Mpc for its lensing shape"),
 ("MK1", 28, "It needs >= 198 just for the component to be cold by z 3400 (KD1's B1a)."),
 ("KD1", 36, "This is new in KD1: BBN alone needs mu_K >= 8.9e6 Mpc^-1."),
 ("MK1", 43, "yet nearly inert in a static well (mu_K <= 1, so about 6e8"),
 ("KQ1", 4, "No mu_K in 0.1-1e4 Mpc^-1 (28 grid values + 4 refined, per footing) passes L1-L5."),
 ("JCL1", 75, "2. **One length.** The dust's Jeans wavenumber is exactly mu_K at any density [N39]."),
 ("JCL1", 76, "galaxies cannot both hold for one stiffness."),
 ("FT", 61, "No ingredient in reach of the action connects the three facts of section 3."),
 ("FT", 75, "and no term the action can supply reconciles those three measurements."),
 ("FT", 53, "The primary CMB needs a cold, non-baryonic component of 5.41 x the baryons at recombination"),
 ("FT", 54, "Galaxies hold none of it today (f <= 0.33 / 0.19 in discs; nothing bound at 100-300 kpc)"),
 ("FT", 55, "Clusters hold it: X-COP f = 4.2 / 3.8 of the baryons"),
 ("FB", 15, "**It reopens the cold sector for this one reading.**"),
 ("JCL1", 95, "1. **Member sense.** A term nobody has written is outside it."),
 ("JCL1", 119, "A term outside the family that does what section 5 says the family cannot: source the law without the conserved"),
 ("EW1R", 1, "EW1: the everywhere matrix. NO ROW PASSES EVERY COLUMN"),
 ("RET1101", 7, "The law alone still has no account of the CMB or of cluster cores, and no action."),
]

COLS = [("what", "what it is (field, fluid, rule)"), ("clusters", "clusters (X-COP, Bullet, outer shear)"),
        ("cmb", "CMB era (peaks, growth, forest, CMB lensing)"), ("gal", "galaxies / lensing side effects"),
        ("killed", "what killed it (gate and number)")]

def check(alias, line, excerpt):
    path = P[alias]
    lines = head_lines(path)
    if line < 1 or line > len(lines):
        return False, f"line {line} out of range ({len(lines)})"
    text = lines[line - 1]
    if excerpt not in text:
        return False, "excerpt not in line: " + text[:300]
    n = len(excerpt.split())
    if n > 20:
        return False, f"excerpt has {n} words"
    return True, ""

errors = []
evidence = []
for r in ROWS:
    for key, _ in COLS:
        for (word, gloss, alias, line, excerpt) in r[key]:
            ok, msg = check(alias, line, excerpt)
            if not ok:
                errors.append(f"{r['id']} {key} {P[alias]}:{line}: {msg}")
            evidence.append(dict(row=r["id"], addition=r["addition"], column=key, word=word, gloss=gloss,
                                 path=P[alias], line=line, excerpt=excerpt))
for (alias, line, excerpt) in CLOSING:
    ok, msg = check(alias, line, excerpt)
    if not ok:
        errors.append(f"CLOSING {P[alias]}:{line}: {msg}")
    evidence.append(dict(row="CLOSING", addition="closing paragraph", column="closing", word="", gloss="",
                         path=P[alias], line=line, excerpt=excerpt))

if errors:
    print("ERRORS:")
    for e in errors:
        print(" ", e)
    sys.exit(1)

# privacy checks on all text that will be written
blob = json.dumps(evidence, ensure_ascii=False) + HEAD_TEXT + TAIL_TEXT
for bad in ["/" + "Users" + "/", "/" + "home" + "/", "@", "con" + "firmed", "Con" + "firmed", "CON" + "FIRMED"]:
    if bad in blob:
        print("PRIVACY/WORD CHECK HIT:", bad)
        sys.exit(2)

head = subprocess.run(["git", "-C", REPO, "rev-parse", "HEAD"], capture_output=True, check=True).stdout.decode().strip()
os.makedirs(OUT, exist_ok=True)
with open(os.path.join(OUT, "evidence.json"), "w") as f:
    json.dump(dict(read_at_commit=head, rule="excerpt is a verbatim substring of `git show HEAD:path` line `line`, at most 20 words",
                   words="PASSES / FAILS / NOT DECIDED / NOT EVALUATED; 'what' and 'killed' columns carry a type or kill word",
                   n_cells=len(evidence), cells=evidence), f, indent=1, ensure_ascii=False)

# ---- TABLE.md ----
def cell_text(r, key, refmap):
    parts = []
    for (word, gloss, alias, line, excerpt) in r[key]:
        ref = refmap[(P[alias], line)]
        if word and gloss:
            parts.append(f"**{word}**: {gloss} [{ref}]")
        elif word:
            parts.append(f"**{word}** [{ref}]")
        elif gloss:
            parts.append(f"{gloss} [{ref}]")
        else:
            parts.append(f"[{ref}]")
    return "; ".join(parts)

out = []
out.append(HEAD_TEXT.replace("%%HEAD%%", head[:10]))
out.append("| id | addition | what it is (field, fluid, rule) | clusters (X-COP, Bullet, outer shear) | CMB era (peaks, growth, forest, CMB lensing) | galaxies / lensing side effects | what killed it (gate and number) | path:line |")
out.append("|---|---|---|---|---|---|---|---|")
for r in ROWS:
    refmap, reflist = {}, []
    for key, _ in COLS:
        for (_, _, alias, line, _) in r[key]:
            k = (P[alias], line)
            if k not in refmap:
                refmap[k] = len(reflist) + 1
                reflist.append(k)
    refs = "<br>".join(f"[{i+1}] {p}:{l}" for i, (p, l) in enumerate(reflist))
    cells = [cell_text(r, key, refmap) for key, _ in COLS]
    line = f"| {r['id']} | {r['addition']} | " + " | ".join(cells) + f" | {refs} |"
    for c in cells + [r["addition"]]:
        assert "|" not in c.replace("\\|", ""), (r["id"], c)
    out.append(line)
out.append(TAIL_TEXT)
with open(os.path.join(OUT, "TABLE.md"), "w") as f:
    f.write("\n".join(out))
print("OK", len(evidence), "citations;", len(ROWS), "rows; HEAD", head[:10])
