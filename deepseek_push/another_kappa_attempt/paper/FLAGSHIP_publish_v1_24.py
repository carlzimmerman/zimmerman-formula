#!/usr/bin/env python3
"""Kappa-half flagship paper v1.24: publish a NEW VERSION of deposition 25673329 (v1.23) (concept 10.5281/zenodo.25331605).

  python3 -B FLAGSHIP_publish_v1_24.py --prepare
  python3 -B FLAGSHIP_publish_v1_24.py --decision <committed decision file> --check | --publish

--prepare runs every gate except the decision gate, builds the archive and prints what would be deposited. It never
contacts Zenodo and never reads the token. --check and --publish need the committed decision file.

Gates: decision file committed at HEAD as on disk and names the flagship, 1.24 and Zenodo; every deposit file is committed at
HEAD as on disk; no home path in any archived file; no home path or repository URL in the PDF text; the v1.23 receipt exists
and the v1.24 receipt does not; the source says version 1.24; metadata is version 1.24 of 25673329.
The archive holds the paper source and figures, the K14/K17/K18/K20 review companion (source and PDF), every top-level lane file
(scripts, outputs, frozen criteria, notes, Lean files and captures), the independent review folder and the TSC1/TCV1 lane
folders; the internal review handoff is left out.
Version 1.24 holds corrections in both directions and one new theorem (lane K20: (3, 2) is the only pair of whole numbers of any size
that gives 1/2). README.md lists every change and says which were on record before Carl's decision. The gate card stands as it was
(at 2026-12-26: 9 PASS / 5 FAILS / 3 NOT DECIDED on each footing, reachable maximum 11/17). The results and dated decisions behind
section 7 join the archive under their full paths. The draft keeps no v1.23 file: PDF and archive are replaced.
HTTP helpers and token() are those of DR4REC1_zenodo_publish.py, imported read-only. Information only; adopts nothing.
"""
import glob, hashlib, importlib.util, json, os, subprocess, sys, zipfile
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE)
ROOT = subprocess.run(["git", "-C", HERE, "rev-parse", "--show-toplevel"], capture_output=True, text=True).stdout.strip()
PDF = os.path.join(HERE, "kappa_half_flagship_2026.pdf"); ZIP = os.path.join(HERE, "kappa_half_flagship_archive_2026.zip")
META = os.path.join(HERE, "FLAGSHIP_v1_24.zenodo.json"); RECEIPT0 = os.path.join(HERE, "FLAGSHIP_record_v1_23.json")
RECEIPT = os.path.join(HERE, "FLAGSHIP_record_v1_24.json"); OLD_ID = 25673329
HELP = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record", "DR4REC1_zenodo_publish.py")
PAPER = ["kappa_half_flagship_2026.tex", "make_figures.py", "README.md", "FLAGSHIP_publish_v1_24.py", "FLAGSHIP_v1_24.zenodo.json", "FLAGSHIP_v1_24_audit.py", "FLAGSHIP_v1_24_audit.out", "FLAGSHIP_v1_24_audit_MUTATE.out", "kappa_logic_closure_2026.tex", "kappa_logic_closure_2026.pdf"] + \
        [os.path.relpath(p, HERE) for p in sorted(glob.glob(os.path.join(HERE, "figures", "*")))]
EXTRA = [(os.path.join(LANE, "claude_review_2026_12_17"), "independent_review"),
         (os.path.join(ROOT, "closure_2026_12_17", "TSC1_tvp_a0_scatter"), "TSC1_tvp_a0_scatter"),
         (os.path.join(ROOT, "closure_2026_12_17", "TCV1_tvp3_one_patch"), "TCV1_tvp3_one_patch"),
         (os.path.join(ROOT, "closure_2026_12_18", "AFA1_alpha_from_action"), "AFA1_alpha_from_action"),
         (os.path.join(ROOT, "closure_2026_12_18", "NRM1_field_amplitude_first_principles"), "NRM1_field_amplitude_first_principles"),
         (os.path.join(ROOT, "closure_2026_12_18", "HOL1_thermal_circle_holonomy"), "HOL1_thermal_circle_holonomy"),
         (os.path.join(ROOT, "closure_2026_12_18", "TTH1_thermal_time_clock"), "TTH1_thermal_time_clock"),
         (os.path.join(ROOT, "closure_2026_12_19", "CNG1_conditional_nogo_scalar"), "CNG1_conditional_nogo_scalar"),
         (os.path.join(ROOT, "closure_2026_12_19", "VMX1_vacuum_vs_medium"), "VMX1_vacuum_vs_medium"),
         (os.path.join(ROOT, "closure_2026_12_19", "CNG2_lorentz_invariant_nogo"), "CNG2_lorentz_invariant_nogo"),
         (os.path.join(ROOT, "closure_2026_12_19", "CONE1_subluminal_khronon_window"), "CONE1_subluminal_khronon_window"),
         (os.path.join(ROOT, "closure_2026_12_19", "LVUV1_lorentz_violating_uv"), "LVUV1_lorentz_violating_uv"),
         (os.path.join(ROOT, "closure_2026_12_19", "PFT1_preferred_frame_tests"), "PFT1_preferred_frame_tests"),
         (os.path.join(ROOT, "closure_2026_12_19", "CHER1_gravitational_cherenkov_window"), "CHER1_gravitational_cherenkov_window"),
         (os.path.join(ROOT, "closure_2026_12_19", "SPC1_superluminal_branch_cherenkov"), "SPC1_superluminal_branch_cherenkov"),
         (os.path.join(ROOT, "closure_2026_12_20", "DIP1_dipole_radiation_sensitivities"), "DIP1_dipole_radiation_sensitivities"),
         (os.path.join(ROOT, "closure_2026_12_20", "GDK1_superluminal_graviton_decay"), "GDK1_superluminal_graviton_decay"),
         (os.path.join(ROOT, "closure_2026_12_20", "GKV1_khronon_graviton_vertex"), "GKV1_khronon_graviton_vertex"),
         (os.path.join(ROOT, "closure_2026_12_20", "CWJ1_joint_area_sphere_solve"), "CWJ1_joint_area_sphere_solve"),
         (os.path.join(ROOT, "closure_2026_12_20", "TFX1_torus_flux_area_term"), "TFX1_torus_flux_area_term"),
         (os.path.join(ROOT, "closure_2026_12_20", "SPC2_superluminal_fronts_preregistered"), "SPC2_superluminal_fronts_preregistered"),
         (os.path.join(ROOT, "closure_2026_12_20", "CUT2_lab_floor_regrade"), "CUT2_lab_floor_regrade")]
CARD = """
closure_2026_12_21/RHOC2_all_rows_swing/RESULT.md
closure_2026_12_21/RHOC2_all_rows_swing/G0b/RESULT.md
closure_2026_12_21/RHOC2_all_rows_swing/G2/RESULT.md
closure_2026_12_21/RHOC2_all_rows_swing/G8/RESULT.md
closure_2026_12_21/RHOC2_all_rows_swing/G11a/RESULT.md
closure_2026_12_21/RHOC2_all_rows_swing/CARLS_DECISION_2026-12-21_RECORD_CORRECTIONS_README_STANDING.md
closure_2026_12_21/JCF1_joint_cluster_fit/CARLS_DECISION_2026-12-21_G13A_NOT_DECIDED.md
closure_2026_12_21/CLD_ten_cluster_doors/CARLS_DECISION_2026-12-21_RULE5_AS_WRITTEN_FOR_CLUSTERS.md
closure_2026_12_21/MGR1_milky_way_gate_rescore/CARLS_DECISION_2026-12-21_G12_NOT_DECIDED.md
closure_2026_12_21/MGR1_milky_way_gate_rescore/CARLS_DECISION_2026-12-21b_G12_WHO_DECIDES.md
closure_2026_12_21/MGR1_milky_way_gate_rescore/CARLS_DECISION_2026-12-22_G12_ALT_FAILS.md
closure_2026_12_21/MGR1_milky_way_gate_rescore/CARLS_DECISION_2026-12-26_G12_DENSITY_COUNTS.md
closure_2026_12_21/MGR1_milky_way_gate_rescore/g12_rule.out
closure_2026_12_21/MGR1_milky_way_gate_rescore/g12_reach.out
closure_2026_12_21/MGR1_milky_way_gate_rescore/g12_density.py
closure_2026_12_21/MGR1_milky_way_gate_rescore/g12_density.out
closure_2026_12_21/MGR1_milky_way_gate_rescore/RESULT.md
closure_2026_12_21/MCC1_monari_cepheid_curve/RESULT.md
closure_2026_12_21/SUN1_solar_motion_test/RESULT.md
closure_2026_12_21/SWP1_every_paper_since_gaia_dr4/RESULT.md
closure_2026_12_21/SWP1_every_paper_since_gaia_dr4/FROZEN_CRITERIA_ADDENDUM_A.md
closure_2026_12_21/SWP1_every_paper_since_gaia_dr4/addendum_a/swp1a_fit.out
closure_2026_12_21/SWP1_every_paper_since_gaia_dr4/addendum_a/blind/REPORT.md
closure_2026_12_21/GDC1_cluster_gas_decider/RESULT.md
closure_2026_12_21/LSC1_one_lensing_scale/RESULT.md
closure_2026_12_21/JCF1_joint_cluster_fit/RESULT.md
closure_2026_12_21/CLD_ten_cluster_doors/RESULT.md
closure_2026_12_21/NWT_new_ways_to_a_theory/NWT32R_blind_review/REVIEW.md
closure_2026_12_21/NWT_new_ways_to_a_theory/SYNTHESIS.md
closure_2026_12_21/SYN_joins_and_outside_equations/SYNTHESIS.md
closure_2026_12_21/SYN_joins_and_outside_equations/SYN17_no_outside_pull/RESULT.md
closure_2026_12_21/SYN_joins_and_outside_equations/SYN18_action_without_outside_pull/RESULT.md
closure_2026_12_21/SYN_joins_and_outside_equations/SYN20_peaks/RESULT.md
closure_2026_12_21/SYN_joins_and_outside_equations/SYN22_moving/RESULT.md
closure_2026_12_21/MBF_moving_body_form_b/SYNTHESIS_2026-12-22.md
closure_2026_12_22/RGS1_right_disc_sizes/RESULT.md
closure_2026_12_22/CLF4_moving_galaxy/RESULT.md
closure_2026_12_22/KTG1_known_truth_galaxies/RESULT.md
closure_2026_12_22/PKW_peaked_windows/CLOSING.md
closure_2026_12_22/GSH1_gas_share_of_equal_discs/RESULT_A2.md
closure_2026_12_22/CLR1_closing_rule/ADDENDUM_6.md
closure_2026_12_22/CLR1_closing_rule/ADDENDUM_10.md
closure_2026_12_24/SUR1_what_a0_follows/RESULT.md
closure_2026_12_25/THE_ANSWER_2026-12-25.md
closure_2026_12_26/SMD2_wallaby_distances_mended/RESULT.md
closure_2026_12_26/SMD3_the_pilot_discs_left/RESULT.md
closure_2026_12_26/WBM25_do_the_two_readings_agree/RESULT.md
closure_2026_12_26/WBM27_heavy_or_light_seen_apart/RESULT.md
closure_2026_12_25/HBM5_why_the_two_programs_differ/RESULT.md
closure_2026_12_19/CUT1_uv_cutoff_cherenkov/CUT1_RESULT.md
closure_2026_11_09/RB2_form_b_hosted_rows/RESULT.md
closure_2026_11_10/DSB1_dwarf_systematics_blind/RESULT.md
closure_2026_11_10/DSB1_dwarf_systematics_blind/dsb1_amended.json
closure_2026_12_27/DSB2_satellites_with_the_short_range_stiffness/FROZEN_CRITERIA.md
closure_2026_12_27/DSB2_satellites_with_the_short_range_stiffness/AMENDMENT_K3.md
closure_2026_12_27/DSB2_satellites_with_the_short_range_stiffness/RESULT.md
closure_2026_12_27/DSB2_satellites_with_the_short_range_stiffness/dsb2.py
closure_2026_12_27/DSB2_satellites_with_the_short_range_stiffness/dsb2.json
closure_2026_12_27/DSB2_satellites_with_the_short_range_stiffness/dsb2.out
closure_2026_12_27/DFB1_do_lone_discs_test_form_b/RESULT.md
closure_2026_12_27/DFB1_do_lone_discs_test_form_b/dfb1.py
closure_2026_12_27/DFB1_do_lone_discs_test_form_b/dfb1_edge.jsonl
closure_2026_12_27/DFB1_do_lone_discs_test_form_b/dfb1.out
closure_2026_12_27/DFB1_do_lone_discs_test_form_b/dfb1_diffuse.out
closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md
closure_2026_12_03/OWNER_DECISION_2026-12-03d_ADOPT_P9_STIFFNESS.md
closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md
closure_2026_11_09/CO2_form_b_amplitude_pinned/RESULT.md
closure_2026_11_14/WLJ2_power_and_lensing_amplitude_exact_junction/RESULT.md
closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md
closure_2026_12_16/TVP1_kappa_half_note/TVP1_moment_pairs.lean
covariant_push_2026_10_22/C5_health/README.md
rebuild_2026_10_22/S1_v3_hosted_small/README.md
rebuild_2026_10_22/M1_trilemma/README.md
rebuild_2026_10_22/L1_khronon_pm/README.md
campaign_fresh_gravity/CFG493_kappa_combined/README.md
campaign_fresh_gravity/CFG493_kappa_combined/cfg493_kappa_combined_results.json
kappa_1000/README.md
deepseek_push/AGENTS_2026_12_21_DR4_SWING2/DR4LIT7_third_party_dr4_mw_score/RESULT.md
deepseek_push/AGENTS_2026_12_21_DR4_SWING3/DR4LIT8_spherical_equivalent_p3/RESULT.md
""".split()   # the results and dated decisions behind section 7; kept under their full paths
LANEF = sorted(f for f in os.listdir(LANE) if os.path.isfile(os.path.join(LANE, f)) and not f.startswith("REVIEW_FOR_CLAUDE"))
MODES = ("--prepare", "--check", "--publish")

def refuse(m): sys.exit("REFUSED: " + m + " -- Zenodo not contacted, token not read")
def md5(p): return hashlib.md5(open(p, "rb").read()).hexdigest()
def head(path):
    r = subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{os.path.relpath(path, ROOT)}"], capture_output=True)
    return r.stdout if r.returncode == 0 else None

def gates(argv):
    mode = [m for m in MODES if m in argv]
    if len(mode) != 1: refuse("say exactly one of --prepare / --check / --publish")
    perm = None
    if mode[0] != "--prepare":
        if "--decision" not in argv or argv.index("--decision") + 1 >= len(argv): refuse("no --decision <committed file>")
        perm = argv[argv.index("--decision") + 1]; b = head(os.path.join(ROOT, perm))
        if b is None or open(os.path.join(ROOT, perm), "rb").read() != b: refuse(f"{perm} is not committed at HEAD as on disk")
        if b"flagship" not in b or b"Zenodo" not in b or b"1.24" not in b: refuse("decision file does not name the flagship, 1.24 and Zenodo")
    if not os.path.exists(RECEIPT0) or json.load(open(RECEIPT0))["deposition_id"] != OLD_ID: refuse("no v1.23 receipt for 25673329")
    if os.path.exists(RECEIPT): refuse("FLAGSHIP_record_v1_24.json exists: already published")
    if "(flagship version 1.24)" not in open(os.path.join(HERE, "kappa_half_flagship_2026.tex")).read(): refuse("tex is not version 1.24")
    entries = [(os.path.join(HERE, f), f"kappa_half_flagship/paper/{f}") for f in PAPER] + \
              [(os.path.join(LANE, f), f"kappa_half_flagship/lane/{f}") for f in LANEF] + \
              [(os.path.join(d, f), f"kappa_half_flagship/{tag}/{f}") for d, tag in EXTRA for f in sorted(os.listdir(d)) if os.path.isfile(os.path.join(d, f)) and not f.endswith((".zip", ".log", ".pdf"))] + \
              [(os.path.join(ROOT, f), "kappa_half_flagship/gate_card_2026_12_26/" + f) for f in CARD]
    for p, _ in entries + [(PDF, None), (META, None)]:
        if head(p) != open(p, "rb").read(): refuse(f"{os.path.relpath(p, ROOT)} is not committed at HEAD as on disk")
    with zipfile.ZipFile(ZIP, "w", zipfile.ZIP_DEFLATED) as z:
        for p, arc in entries:
            bb = open(p, "rb").read()
            if b"/" + b"Users/" in bb or b"github" + b".com/" in bb: refuse(f"home path or repository URL in {arc}")
            zi = zipfile.ZipInfo(arc, date_time=(2026, 12, 27, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED; z.writestr(zi, bb)
    meta = json.load(open(META))
    if meta["metadata"]["version"] != "1.24" or "NEW VERSION of deposition 25673329" not in meta["built_from"]["record"]: refuse("metadata is not v1.24 of 25673329")
    txt = subprocess.run(["pdftotext", PDF, "-"], capture_output=True, text=True).stdout
    if not txt or "/" + "Users/" in txt or "github" + ".com" in txt.lower(): refuse("PDF text unreadable or has a home path / repository URL")
    if "(flagship version 1.24)" not in txt: refuse("the PDF is not the version 1.24 build")
    return meta["metadata"], perm, len(entries), mode[0], txt.count("\f")

def publish(meta, perm):
    spec = importlib.util.spec_from_file_location("zhelp", HELP); H = importlib.util.module_from_spec(spec); spec.loader.exec_module(H)
    req, BASE = H.req, H.BASE; tok = H.token()
    files = [PDF, ZIP]; local = {os.path.basename(p): (md5(p), os.path.getsize(p)) for p in files}
    st, d = req("POST", f"{BASE}/deposit/depositions/{OLD_ID}/actions/newversion", tok, tries=3)
    if st not in (200, 201): sys.exit(f"newversion failed [{st}] {d}")
    st, dr = req("GET", d["links"]["latest_draft"], tok, tries=6)
    if st != 200: sys.exit(f"cannot fetch new draft [{st}]")
    dep_id = dr["id"]; bucket = dr["links"]["bucket"]; print(f"new-version draft {dep_id}")
    for f in dr.get("files", []):
        req("DELETE", f"{BASE}/deposit/depositions/{dep_id}/files/{f['id']}", tok, tries=3)
    def server():
        s, d = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        return {f["filename"]: (f.get("checksum", "").replace("md5:", ""), f.get("filesize")) for f in d.get("files", [])} if s == 200 else {}
    for p in files:
        req("PUT", f"{bucket}/{os.path.basename(p)}", tok, raw=open(p, "rb").read(), ctype="application/octet-stream", tries=1)
    got = server()
    if got != local: sys.exit(f"draft files {got} != local {local}; draft {dep_id} left unpublished")
    import datetime; meta = dict(meta); meta["publication_date"] = datetime.date.today().isoformat()
    st, x = req("PUT", f"{BASE}/deposit/depositions/{dep_id}", tok, data={"metadata": meta}, tries=6)
    if st not in (200, 201): sys.exit(f"metadata failed [{st}] {x}; draft {dep_id} left unpublished")
    st, pub = req("POST", f"{BASE}/deposit/depositions/{dep_id}/actions/publish", tok, tries=1)
    if st not in (200, 202): sys.exit(f"NOT published [{st}] {pub}; draft {dep_id}")
    after = server(); doi = pub.get("doi") or pub.get("metadata", {}).get("doi")
    print(f"PUBLISHED v1.24  DOI = {doi}  deposition {dep_id}  read-back equal: {after == local}")
    json.dump(dict(record="kappa-half flagship paper v1.24 (new version of 25673329)", deposition_id=int(dep_id), doi=doi, previous=OLD_ID,
                   conceptdoi=pub.get("conceptdoi"), decision=perm,
                   files=[dict(name=k, md5=v[0], bytes=v[1]) for k, v in sorted(after.items())], read_back_equal=after == local,
                   line="TVP completion kappa = 1/2 given TVP-1, TVP-T, TVP-3; frozen v3s kappa = 1/2 FITTED; footings never pooled."),
              open(RECEIPT, "w"), indent=1)

if __name__ == "__main__":
    meta, perm, n, mode, pages = gates(sys.argv[1:])
    if mode != "--publish":
        print(f"{mode}: gates passed; archive built ({n} files); Zenodo not contacted, token not read")
        print(f"  PDF      {os.path.basename(PDF)}  {pages} pp  {os.path.getsize(PDF)} bytes  md5 {md5(PDF)}")
        print(f"  archive  {os.path.basename(ZIP)}  {os.path.getsize(ZIP)} bytes  md5 {md5(ZIP)}")
        print(f"  metadata version {meta['version']}; new version of deposition {OLD_ID}")
        sys.exit(0)
    publish(meta, perm)
