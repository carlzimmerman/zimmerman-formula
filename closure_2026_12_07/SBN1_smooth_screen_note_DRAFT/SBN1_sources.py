#!/usr/bin/env python3
"""SBN1 sources (DRAFT, NOT PUBLISHED): read every number and quoted word of the note from git at one origin pin.

  nice -n 17 python3 -I -B closure_2026_12_07/SBN1_smooth_screen_note_DRAFT/SBN1_sources.py [PIN]

PIN defaults to the value in SBN1_pin.txt. Numbers come from the SBC1 lane's sbc1.json at the pin (json path given);
quoted words come from named files at the pin, located by a verbatim substring, and stored with path:line and the
excerpt. Writes SBN1_facts.json. Reads no network. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
"""
import json, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
LANE = "closure_2026_12_07/SBC1_smooth_convex_screen"


def show(pin, path):
    r = subprocess.run(["git", "-C", ROOT, "show", f"{pin}:{path}"], capture_output=True, text=True)
    if r.returncode:
        sys.exit(f"cannot read {path} at {pin}")
    return r.stdout


# (key, path, verbatim substring that must occur exactly once in one line; the fact's value is the substring itself)
QUOTES = [
    ("x3_smooth", "rebuild_2026_10_22/X3_switched_stiffness/README.md", "So the switch cannot be smoothed."),
    ("x3_any", "rebuild_2026_10_22/X3_switched_stiffness/README.md", "Any convex F with F″ > 0 somewhere on s < 0 puts c² < 0 there"),
    ("x3_lobes", "rebuild_2026_10_22/X3_switched_stiffness/README.md", "r ≈ 180–1555 pc"),
    ("ac21_onesided", "action_search_2026_11_05/AC21_smooth_3d/FROZEN_CRITERIA.md", "f = 0 for q <= 0; f = A q^6/30 on (0, tau]"),
    ("rts1_blend", "closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md", "f(q) = (122363904 / 44610575) q^6  for q <= 1/2"),
    ("rts1_g4", "closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md", "the tensor principal part is GR's, so $c_T=c$."),
    ("can1_word", "closure_2026_12_07/CAN1_candidate_covariant_action/RESULT.md", "## FINAL WORD: FAILS AT 4 (family A first fails at 2, family B at 4; family B also FAILS LOCALLY at 7)"),
    ("can2_word", "closure_2026_12_07/CAN2_pi_ratio_screen/RESULT.md", "## FINAL WORD: FAILS AT 4 (items 1, 2, 3 and 7 pass)"),
    ("nlw1_word", "closure_2026_12_07/NLW1_nonlocal_woodard/RESULT.md", "## FINAL WORD: FAILS AT (ii) (both footings; (iii) also FAILS)"),
    ("fq1_word", "closure_2026_12_07/FQ1_fq_route/RESULT.md", "## FINAL WORD: FAILS AT 2 (both footings; items 3 and 5b also FAIL)"),
    ("cq2x1_q2", "closure_2026_12_07/CQ2X1_cassini_efe_quadrupole/README.md", "3.114e-26"),
    ("sbc1_crit", f"{LANE}/FROZEN_CRITERIA.md", "# SBC1 frozen criteria: a smooth (C-infinity) rational screen in place of form B's Pi^6 blend"),
    ("sbc1_cg", f"{LANE}/FROZEN_CRITERIA.md", "**c_G = 1/4**"),
    ("sbc1_d2", f"{LANE}/DEPARTURE_D2_POST_RESULT.md", "# SBC1 departure D2 (POST RESULT; committed alone before the rerun)"),
    ("cassini_line", f"{LANE}/FROZEN_CRITERIA.md", "pass at a tenth, 0.9e-27, CAN1's margin"),
    ("byhand_1b", f"{LANE}/FROZEN_CRITERIA.md", "**1b SOFT-SIDE HADAMARD on both b**"),
    ("d3_word", f"{LANE}/DEPARTURE_D3_POST_RESULT.md", "item 6 reads **GRADER FAILED** on both b"),
    ("d3_cause", f"{LANE}/DEPARTURE_D3_POST_RESULT.md", "the frozen known answer of K5 was mis-specified"),
    ("lean_ok", f"{LANE}/SBC1_lean.out", "exit 0"),
    ("lean_mut", f"{LANE}/SBC1_MUTATE_lean.out", "exit 1"),
]

# (key, path, json path): metadata and DOIs read from committed JSON
META = [
    ("creator", "closure_2026_12_06/EQN1_one_postulate_and_the_32pi_DRAFT/EQN1_zenodo_metadata.json", ("metadata", "creators", 0, "name")),
    ("affil", "closure_2026_12_06/EQN1_one_postulate_and_the_32pi_DRAFT/EQN1_zenodo_metadata.json", ("metadata", "creators", 0, "affiliation")),
    ("upload_type", "closure_2026_12_06/EQN1_one_postulate_and_the_32pi_DRAFT/EQN1_zenodo_metadata.json", ("metadata", "upload_type")),
    ("pub_type", "closure_2026_12_06/EQN1_one_postulate_and_the_32pi_DRAFT/EQN1_zenodo_metadata.json", ("metadata", "publication_type")),
    ("license", "closure_2026_12_06/EQN1_one_postulate_and_the_32pi_DRAFT/EQN1_zenodo_metadata.json", ("metadata", "license")),
    ("eqn1_doi", "closure_2026_12_06/EQN1_one_postulate_and_the_32pi_DRAFT/EQN1_record.json", ("doi",)),
    ("eqn1_title", "closure_2026_12_06/EQN1_one_postulate_and_the_32pi_DRAFT/EQN1_zenodo_metadata.json", ("metadata", "title")),
    ("ara2_doi", "closure_2026_12_03/ARA2_bare_law_relativistic_action/ARA2_publish_record.json", ("doi",)),
    ("ara2_title", "closure_2026_12_03/ARA2_bare_law_relativistic_action/ARA2.zenodo.json", ("metadata", "title")),
    ("cls1_doi", "closure_2026_12_02/CLS1_closure_statement_deposit/CLS1_record.json", ("doi",)),
    ("cls1_title", "closure_2026_12_02/CLS1_closure_statement_deposit/CLS1.zenodo.json", ("metadata", "title")),
]

# (key, json path in sbc1.json)
NUMS = [
    ("b_ratio_can", None), ("b_ratio_alt", None),
    ("c2_half", ("1b_sym", "vals", "-1/2")), ("c2_one", ("1b_sym", "vals", "-1")), ("c2_two", ("1b_sym", "vals", "-2")),
    ("w1b", ("1b_sym", "word")), ("w1a", ("1a", "word")),
    ("rate_b1_can", ("1b_num", "canonical|b1", "rate_per_k")), ("rate_b1_alt", ("1b_num", "alt|b1", "rate_per_k")),
    ("rate_b2_can", ("1b_num", "canonical|b2", "rate_per_k")), ("rate_b2_alt", ("1b_num", "alt|b2", "rate_per_k")),
    ("dv_can", ("2c", "canonical|b1")), ("dv_alt", ("2c", "alt|b1")), ("w2", ("2_word",)),
    ("w3", ("3", "word")), ("w4", ("4", "word")), ("w1c", ("1c", "word")), ("w1c_exp", ("1c", "first_nonlinear_exponent")),
    ("qmin_can", ("5", "canonical|b1", "q_min")), ("qmin_alt", ("5", "alt|b1", "q_min")),
    ("eps_can", ("5", "canonical|b1", "eps")), ("eps_alt", ("5", "alt|b1", "eps")),
    ("q2b1_can", ("5", "canonical|b1", "Q2")), ("q2b1_alt", ("5", "alt|b1", "Q2")),
    ("rstar_can", ("5", "canonical|b2", "r_star_pc")), ("rstar_alt", ("5", "alt|b2", "r_star_pc")),
    ("rstarrm_can", ("5", "canonical|b2", "r_star_over_rM")), ("rstarrm_alt", ("5", "alt|b2", "r_star_over_rM")),
    ("q2hi_can", ("5", "canonical|b2", "Q2_hi")), ("q2hi_alt", ("5", "alt|b2", "Q2_hi")),
    ("q2lo_can", ("5", "canonical|b2", "Q2_lo")), ("q2lo_alt", ("5", "alt|b2", "Q2_lo")),
    ("mars", ("5", "canonical|b2", "mars_frac")), ("saturn", ("5", "canonical|b1", "saturn_frac")),
    ("rhalf_can", ("5", "canonical|b2", "r_half_AU")),
    ("q10_b2_can", ("5", "canonical|b2", "q", "10AU")), ("qrm_b2_can", ("5", "canonical|b2", "q", "rM")),
    ("w5_b1", ("5_words", "b1")), ("w5_b2", ("5_words", "b2")),
    ("w6_b1", ("6_words", "b1")), ("w6_b2", ("6_words", "b2")),
    ("n6_b1", ("6", "canonical|b1", "newtonian_points")), ("n6_b2", ("6", "canonical|b2", "newtonian_points")),
    ("n6_rts1", ("6", "canonical|RTS1 blend (info)", "newtonian_points")),
    ("med6_b2", ("6", "canonical|b2", "median")),
    ("camb_b2", ("6", "canonical|b2", "CamB", "Delta")), ("camb_b2_q", ("6", "canonical|b2", "CamB", "q")),
    ("crit_hash", ("criteria",)), ("seconds", ("seconds",)),
    ("final_b1", ("final", "b1")), ("final_b2", ("final", "b2")),
]


def dig(d, path):
    for k in path:
        d = d[k]
    return d


def read_facts(pin):
    read = {}
    for key, path, sub in QUOTES:
        lines = show(pin, path).splitlines()
        hits = [i for i, l in enumerate(lines) if sub in l]
        if not hits:
            raise SystemExit(f"{key}: substring not found in {path} at {pin}")
        i = hits[0]
        read[key] = dict(value=sub, source=f"{path}:{i + 1}", excerpt=lines[i].strip()[:240], pin=pin)
    for key, path, jp in META:
        v = dig(json.loads(show(pin, path)), jp)
        read[key] = dict(value=v, source=f"{path}:" + "/".join(map(str, jp)), excerpt=str(v)[:240], pin=pin)
    J = json.loads(show(pin, f"{LANE}/sbc1.json"))
    out = show(pin, f"{LANE}/sbc1.out").splitlines()
    for key, path in NUMS:
        if path is None:
            tag = "canonical:" if key.endswith("_can") else "alt:"
            line = next(i for i, l in enumerate(out) if l.strip().startswith(tag) and "x b1)" in l)
            v = float(out[line].split("(")[-1].split(" x b1")[0])
            read[key] = dict(value=v, source=f"{LANE}/sbc1.out:{line + 1}", excerpt=out[line].strip()[:240], pin=pin)
            continue
        v = dig(J, path)
        read[key] = dict(value=v, source=f"{LANE}/sbc1.json:" + "/".join(path), excerpt=str(v)[:240], pin=pin)
    return read


PIN = open(os.path.join(HERE, "SBN1_pin.txt")).read().split()[0] if os.path.exists(os.path.join(HERE, "SBN1_pin.txt")) else None


def main():
    pin = sys.argv[1] if len(sys.argv) > 1 else PIN
    read = read_facts(pin)
    F = dict(pin=pin, read=read, line="kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.")
    json.dump(F, open(os.path.join(HERE, "SBN1_facts.json"), "w"), indent=1, ensure_ascii=False)
    print(f"SBN1 sources: {len(read)} facts at origin {pin}")


if __name__ == "__main__":
    main()
