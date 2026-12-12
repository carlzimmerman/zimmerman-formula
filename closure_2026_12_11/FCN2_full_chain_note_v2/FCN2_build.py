#!/usr/bin/env python3
"""FCN2 build (version 2 of the FCN1 note; DRAFT, NOT PUBLISHED; adapted from FCN1_build.py with the same logic):
FCN2_facts.json -> FCN2_facts_macros.tex (every number and word of the note as a macro \\fact{key}, each with its
source path beside it, and the flag \\factEGR, 1 if lane EGR1's VERDICT.md is at the pin, else 0) -> the PDF
(tectonic, SOURCE_DATE_EPOCH 2026-12-11 00:00 UTC). Builds twice and compares md5 (reproducibility). Builds the
archive twice, its record members read from git at the pin (lane folders and Lean sources listed from git at the pin;
EGR1's folder only when the flag is 1). Writes FCN2_build.out ending "BUILD: FINAL".

  nice -n 17 python3 -I -B FCN2_build.py      (reads no network; run FCN2_sources.py first)

kappa = 1/2 FITTED, 5.41 FITTED, L* FITTED. Footings never pooled. Adopts nothing; changes no gate word."""
import hashlib, json, os, re, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT)
TEX = "FCN2_full_chain_note_2026.tex"; PDF = TEX[:-4] + ".pdf"; MAC = "FCN2_facts_macros.tex"
EPOCH = "1796947200"   # 2026-12-11 00:00:00 UTC
ZIP = "FCN2_archive_2026.zip"; MANI = "FCN2_archive_manifest.json"
C = "closure_2026_12_10/"
D11 = "closure_2026_12_11/"
# record members: archive prefix -> repository folder; the files are listed from git at the pin (lane folders: every
# committed text file, top level and the lane's mutate/ folder of twins; Lean: the libraries' sources and the
# toolchain, as SPN1; the Mathlib commit is a fact of the note)
LANE_DIRS = {
    "FPC1_first_principles_chain/": C + "FPC1_first_principles_chain/",
    "OSP1_one_stiffness_barotrope_class/": C + "OSP1_one_stiffness_barotrope_class/",
    "OSP2_local_density_key_overlap/": C + "OSP2_local_density_key_overlap/",
    "DJN1_dynamic_join/": C + "DJN1_dynamic_join/",
    "CTS1_clock_time_stiffness_regrade/": C + "CTS1_clock_time_stiffness_regrade/",
    "SHL1_shell_switch_relaxation/": C + "SHL1_shell_switch_relaxation/",
    "TKS1_theta_keyed_stiffness/": C + "TKS1_theta_keyed_stiffness/",
    "FLK1_flat_expansion_keys/": C + "FLK1_flat_expansion_keys/",
    # version 2: the later lanes whose Lean results corrected or replaced sentences of version 1
    "HIL1_hilbert_variation/": D11 + "HIL1_hilbert_variation/",
    "FEQ1_field_equations/": D11 + "FEQ1_field_equations/",
    "BHW1_hole_wide_chart/": D11 + "BHW1_hole_wide_chart/",
    "SRA1_static_reduction_from_action/": D11 + "SRA1_static_reduction_from_action/",
    "TPS1_two_potential_static/": D11 + "TPS1_two_potential_static/",
    "NVA1_nonvacuity_audit/": D11 + "NVA1_nonvacuity_audit/",
}
EGR_DIR = ("EGR1_expansion_gradient_regulator/", C + "EGR1_expansion_gradient_regulator/")   # only when the flag is 1
FIXED = {
    "BHS1_black_hole_solution/": (C + "BHS1_black_hole_solution/", ["RESULT.md", "RESULT_A1.md", "RESULT_A2.md",
                                  "RESULT_A3.md", "RESULT_A4.md", "BHS1_A4_S18_PATCH.md",
                                  "RESULT_A5.md", "BHS1_A5_S18_PATCH.md"]),
    "BHR1_black_hole_relations/": (C + "BHR1_black_hole_relations/", ["BHR1.lean", "RESULT.md"]),
    "DRV1_derivation_spine/": (C + "DRV1_derivation_spine/", ["RESULT.md", "SPINE.md", "POSTULATES.md"]),
    "RDR1_chain_reader/": (C + "RDR1_chain_reader/", ["THE_CHAIN_FOR_PHYSICISTS.md"]),
    "decisions/": (C, ["CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md", "CARLS_DECISION_2026-12-10_FRZ1_G11A_ERRATUM.md",
                       "CARLS_DECISION_2026-12-10_P14_STAYS_POSTULATE.md"]),
    "FRZ1_closure_sheet/": ("closure_2026_12_08/FRZ1_record_freeze/", ["CLOSURE_SHEET.md"]),
    "SPN1_published_note/": (C + "SPN1_derivation_spine_note_DRAFT/", ["SPN1_record.json"]),
    # version 2: the version-1 receipt, the fidelity check, SKY1's result, the later lanes on the cold term (words only)
    "FCN1_version1/": (C + "FCN1_full_chain_note_DRAFT/", ["FCN1_record.json"]),
    "PNF1_published_note_fidelity/": (D11 + "PNF1_published_note_fidelity/", ["FROZEN_CRITERIA.md", "VERDICT.md",
                                      "PNF1_FCN1.md", "PNF1_FCN1_PASS2.md"]),
    "SKY1_screen_from_the_action/": (C + "SKY1_screen_from_the_action/", ["RESULT.md"]),
    "RCM1_retained_cold_mass/": (D11 + "RCM1_retained_cold_mass/", ["VERDICT.md"]),
    "KHL1_kids_host_line/": (D11 + "KHL1_kids_host_line/", ["VERDICT.md"]),
    "FRS1_forest_row_split_law/": (C + "FRS1_forest_row_split_law/", ["VERDICT.md", "VERDICT_STAGE2.md"]),
}
LEAN_DIR = "fable_independent_2026/lean_2026/"
LEAN_RX = re.compile(r"^(DRV1|ELV1|ELV2|PNX1|BHS1|SKY1)(\.lean|/[A-Za-z0-9_]+\.lean|_[A-Za-z0-9_]+\.lean)$|^lean-toolchain$")
TEXT_EXT = (".md", ".py", ".out", ".json", ".lean", ".tsv", ".txt", ".sh")
MAX_BYTES = 400000   # no large products: a lane file above this size is left out and listed in the build log


def ls_tree(p, d):
    r = subprocess.run(["git", "-C", ROOT, "ls-tree", "-r", "-l", p, d], capture_output=True, text=True)
    if r.returncode: sys.exit(f"cannot list {d} at {p}")
    out = []
    for line in r.stdout.splitlines():
        meta, path = line.split("\t", 1)
        out.append((path[len(d):], int(meta.split()[3]) if meta.split()[3] != "-" else 0))
    return out


SKIPPED = []


def lane_files(p, d):
    keep = []
    for n, size in ls_tree(p, d):
        if not n.endswith(TEXT_EXT) or not ("/" not in n or n.startswith("mutate/")) or n.count("/") > 1: continue
        if size > MAX_BYTES: SKIPPED.append(f"{d}{n} ({size} bytes)"); continue
        keep.append(n)
    return keep


def egr_flag():
    return json.load(open(os.path.join(HERE, "FCN2_facts.json")))["facts"]["egr_present"]["value"] == "1"


def lanes(p):
    dirs = dict(LANE_DIRS)
    if egr_flag(): dirs[EGR_DIR[0]] = EGR_DIR[1]
    L = {pre: (d, lane_files(p, d)) for pre, d in dirs.items()}
    L.update(FIXED)
    L["lean/"] = (LEAN_DIR, [n for n, _ in ls_tree(p, LEAN_DIR) if LEAN_RX.match(n)])
    return L


KIT = ["README_FOR_READERS.md", "CHANGES_FROM_V1.md", "FCN2_sources.py", "FCN2_pin.txt", "FCN2_facts.json", MAC, TEX, "FCN2_build.py", "FCN2_audit.py"]


def pin(): return json.load(open(os.path.join(HERE, "FCN2_facts.json")))["pin"]


LANES = lanes(pin())
ARCHIVED = KIT + [pre + n for pre, (_, ns) in LANES.items() for n in ns]


def src_of(n):
    for pre, (d, _) in LANES.items():
        if n.startswith(pre): return d + n[len(pre):]
    return f"{REL}/{n}"


def member_bytes(n, p):
    if n in KIT: return open(os.path.join(HERE, n), "rb").read()
    r = subprocess.run(["git", "-C", ROOT, "show", f"{p}:{src_of(n)}"], capture_output=True)
    if r.returncode: sys.exit(f"cannot read {src_of(n)} at {p}")
    return r.stdout


def sha(b): return hashlib.sha256(b).hexdigest()


def build_zip():
    p = pin(); got = {}
    with zipfile.ZipFile(os.path.join(HERE, ZIP), "w", zipfile.ZIP_DEFLATED) as z:
        for n in ARCHIVED:
            b = member_bytes(n, p); got[n] = sha(b)
            zi = zipfile.ZipInfo("FCN2_archive_2026/" + n, date_time=(2026, 12, 11, 0, 0, 0)); zi.external_attr = 0o644 << 16
            zi.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(zi, b)
    json.dump(dict(pin=p, archived=got, sources={n: src_of(n) for n in ARCHIVED},
                   deposit={PDF: sha(open(os.path.join(HERE, PDF), "rb").read()), ZIP: sha(open(os.path.join(HERE, ZIP), "rb").read())},
                   line="kappa = 1/2 FITTED, 5.41 FITTED, L* FITTED. Footings never pooled. Adopts nothing; changes no gate word."), open(os.path.join(HERE, MANI), "w"), indent=1)


# The Zenodo metadata, written from the facts at every build (no number or record word typed here): {key} is a fact.
TITLE_RX = re.compile(r"\\title\{(.*?)\}\n\\author", re.S)
DESC = [
    "<p>Version 2 of this note. It corrects version 1 (doi:{v1_doi}): a sentence-by-sentence check of the published "
    "note against the Lean statements it names (lane PNF1, word {pnf_word} over three notes; {pnf_fcn_gaps} distinct "
    "gaps in this one) found prose that said more than the Lean proves on the Jeans step (it is proved on a weak-field "
    "carrier Lagrangian whose identification with the action's 1+1 reduction is cited, and it assumes the uniform "
    "background charge subtracted in Poisson's equation), on the screen's kernel (computer algebra, cited), on the "
    "independence models (models of a smaller core structure with a point-mass sphere and a matter-free background), "
    "on the vacuum density's identification with the measured Omega_Lambda and on the black hole's chart domain "
    "(between the horizons); and a later lane (PNC1) found that the static and seam conjuncts take their background "
    "slot from an all-time class that holds de Sitter and no universe with matter. Those sentences now say what the "
    "Lean says. Version 2 also re-reads the record at a later pin; later lanes' results are added where version 1 "
    "called a step cited or assumed, and listed by id and word in their own section: on the premises' background made "
    "smooth, at P = 0 with Lambda = 8 pi G rho_Lambda, the Einstein premise is the action's metric equation plus "
    "baryon dust minus the clock's stiff remainder (FEQ1); the static reduction to first order, with a remainder "
    "bounded by the sizes of the density's pieces and not zero, and what stays cited (SRA1, TPS1); and the hole's "
    "stationarity at P = 0, for smooth compactly supported variations of all fields on the chart, without a cited "
    "premise (HIL1, FEQ1 between the horizons; BHW1 through the horizon), each for potentials W, F continuous with "
    "W(0) = W'(0) = F(0) = 0 and F differentiable at 0; the law's own potential is not continuous on the whole line, so "
    "these whole-action theorems, as stated, do not cover it. Record values that read differently at the new pin are "
    "printed beside version 1's. A section lists every change.</p>"
    "<p>A research note on the assembled derivation chain of form B, an acceleration law of the MOND family whose scale "
    "is tied to the dark-energy density ({law_g}, i.e. {law}; {a0_law}; footings a0 = {a0_can} and {a0_alt} m s^-2, "
    "never pooled). One theorem of the Lean 4 proof assistant with Mathlib, full_chain, says that from one structure of "
    "{n_fields} premises ({p_principle} principles, {p_rule} rule, {p_measured} inputs typed MEASURED in the ledger "
    "({share} and L* among them; fitted on the gate card), {p_cited} cited step, {p_exist} existence and regularity "
    "fields) {n_concl} conclusions follow: the expanding background with matter on a time interval, the clock's "
    "conserved charge and constant share, the static weak-field sector with the law, the seam between the falling "
    "background and held zones, a Jeans relation (on a weak-field carrier system, with the uniform source subtracted), "
    "and a block of what is not derived. Beyond the {n_fields} fields, "
    "rule 6 (zero cold stiffness where the law acts) is written into the static action by definition, rule 5 is the "
    "hypothesis of one conjunct, the three reductions of the covariant action, the Jeans carrier's identification "
    "and the screen's kernel are cited, not proved in the chain, and the law follows in spherical symmetry. The record's word is {chain_word}: {cond_def}. {fix_impl}. Lean prints only the standard "
    "axioms ({ax_full_chain}) for the {n_decl} declarations, with {n_sorry} sorryAx, and the {n_twins} twins, each "
    "planting a false or unsupported claim, fail to compile.</p>",
    "<p>The chain leaves one problem open by construction. The background's cold sector needs a positive stiffness and "
    "the law needs zero stiffness where it acts; on a held clock one constant cannot do both. In the record's words: "
    "{seam_text}. The note states that equation and lists the mechanism lanes of 2026-12-10 that tried to resolve it, "
    "each in its own words (OSP1, OSP2, DJN1, CTS1, SHL1, TKS1, FLK1{egr_list}).</p>",
    "<p>Fitted, not derived: kappa = {kappa}, the cold share {share}, the screen length L* and the two numbers of "
    "rule 6. The derivation spine's own word is {drv1_word} The gate record by the author's decision of 2026-12-10 "
    "(file {dec_file}) reads, on each footing, {t_pass} PASSES / {t_fail} FAILS ({t_fails}) / {t_nd} NOT DECIDED / "
    "{t_nogo} NO-GO; on the letter, {t_letter}. The NO-GO word for G0b ({dec_g0b}) is the record's, set by its lanes and "
    "that decision; it is not part of the Lean chain, and the whole comparison with data is outside the Lean. The "
    "companion note on the derivation spine is doi:{spn_doi}.</p>",
    "<p><b>AI-assisted research programme; not peer reviewed. This note does not say the data favour form B, adopts "
    "nothing and changes no gate word.</b></p>",
    "<p>kappa = 1/2 FITTED, 5.41 FITTED, L* FITTED. Footings never pooled. Cold dark energy is a gravitating field "
    "component.</p>",
]


def write_meta(F, tex):
    vals = {k: v["value"] for k, v in F.items()}
    vals["egr_list"] = ", EGR1" if vals["egr_present"] == "1" else ""
    vals["dec_file"] = os.path.basename(F["c_dec"]["source"])
    title = " ".join(TITLE_RX.search(tex).group(1).replace(r"\\[2pt]", " ").split())
    meta = {"metadata": {
        "upload_type": "publication", "publication_type": "workingpaper", "language": "eng", "title": title, "version": "2.0",
        "creators": [{"name": vals["creator"], "affiliation": vals["affil"]}],
        "description": "".join(DESC).format(**vals),
        "keywords": ["modified gravity", "MOND", "dark energy", "acceleration law", "AQUAL", "Lean 4", "Mathlib",
                     "formal verification", "conditional proof", "one-stiffness problem"],
        "license": "cc-by-4.0",
        "related_identifiers": [{"identifier": vals["spn_doi"], "relation": "continues", "scheme": "doi"}]},
        "built_from": {
            "creators_upload_type_license": "closure_2026_12_09/CLN1_closure_note_DRAFT/CLN1_zenodo_metadata.json (as the SPN1 kit)",
            "record": f"NEW VERSION of record {vals['v1_depo']} (concept DOI {vals['v1_concept']}; version 1 DOI {vals['v1_doi']}); related: continues SPN1",
            "status": "UNPUBLISHED (DRAFT): publishing a new version is the lead's step on the author's decision"}}
    json.dump(meta, open("FCN2_zenodo_metadata.json", "w"), indent=1, ensure_ascii=True)
    open("FCN2_zenodo_metadata.json", "a").write("\n")


TOK = [("->", r"\ensuremath{\to}"), ("<=", r"\ensuremath{\le}"), (">=", r"\ensuremath{\ge}"), ("+-", r"\ensuremath{\pm}"), ("±", r"\ensuremath{\pm}"),
       ("–", "--"), ("−", "-"), ("<", r"\ensuremath{<}"), (">", r"\ensuremath{>}"), ("|", r"\ensuremath{|}"), ("&", r"\&"), ("%", r"\%"),
       ("$", r"\$"), ("#", r"\#"), ("_", r"\_"), ("{", r"\{"), ("}", r"\}"), ("~", r"\ensuremath{\sim}"), ("^", r"\^{}"), ("\\", r"\textbackslash{}"),
       ("\u00f6", r"\"{o}"), ("\u039b", r"\ensuremath{\Lambda}"),
       ("\u00fc", r"\"{u}"), ("\u00e4", r"\"{a}"), ("\u2014", "---"), ("\u2019", "'"), ("\u201c", "``"), ("\u201d", "''")]
TOKRX = re.compile("|".join(re.escape(a) for a, _ in TOK)); TOKMAP = dict(TOK)


URLRX = re.compile(r"(?:https?://|\b10\.\d{4,9}/)\S+?(?=[,;)]?(?:\s|$))")   # URLs and bare DOIs, kept verbatim


def esc(s):
    if URLRX.search(s):                                                              # URLs typeset with \url (line breaks)
        parts = URLRX.split(s); urls = URLRX.findall(s)
        return "".join(esc(p) + (r"\url{" + u + "}" if i < len(urls) else "") for i, (p, u) in enumerate(zip(parts, urls + [""])))
    s = re.sub(r"\b(\d{4})-(\d\d)-(\d\d)", "\\1\x04\\2\x04\\3", s)                         # dates keep their hyphens
    s = s.replace("+-", "\x05")                                                      # plus-minus before the minus rules
    s = re.sub(r"\^(-?\d+)", lambda m: "\x06" + m.group(1) + "\x07", s)                 # s^-2 -> s^{-2}
    s = re.sub(r"(\d)e-(\d+)", lambda m: m.group(1) + "\x00" + m.group(2) + "\x01", s)   # 1.9e-34 -> 1.9 x 10^-34
    s = re.sub(r"\b([A-Z]+\d+)-(?=\d+[A-Z])", "\\1\x04", s)                      # grant ids (DE-AC02-05CH11231) keep their hyphens
    s = re.sub(r"(?<=\d)-(?=\d)", "\x02", s)                                         # ranges 1-7 -> en dash
    s = re.sub(r"(?<![\w.])-(?=\d)", "\x03", s)                                       # leading minus
    out = TOKRX.sub(lambda m: TOKMAP[m.group(0)], s)
    out = (out.replace("\x00", r"\ensuremath{\times10^{-").replace("\x01", "}}").replace("\x02", "--")
           .replace("\x03", r"\ensuremath{-}").replace("\x04", "-")
           .replace("\x05", r"\ensuremath{\pm}").replace("\x06", r"\ensuremath{^{").replace("\x07", "}}"))
    if any(ord(c) > 127 for c in out): sys.exit(f"non-ASCII left in a fact: {s!r}")
    return out


def fmt(k, F):
    v = F[k]["value"]; spec = F[k].get("fmt")
    if spec: return esc(format(v, spec))
    if isinstance(v, str): return esc(v)
    return str(v)


def main():
    os.chdir(HERE); log = []
    D = json.load(open("FCN2_facts.json")); F = D["facts"]
    lines = [f"% FCN2 facts, read from git at origin {D['pin']} by FCN2_sources.py. Do not edit by hand.",
             r"\makeatletter", r"\newcommand{\fact}[1]{\@ifundefined{fact@#1}{\errmessage{FCN2: unknown fact #1}}{\csname fact@#1\endcsname}}"]
    for k in sorted(F):
        lines.append(f"\\expandafter\\def\\csname fact@{k}\\endcsname{{{fmt(k, F)}}}  % {F[k]['source']}")
    lines += [r"\makeatother", f"\\newcommand{{\\factpin}}{{{D['pin']}}}",
              f"\\newcommand{{\\factEGR}}{{{F['egr_present']['value']}}}  % 1: lane EGR1's VERDICT.md is at the pin"]
    open(MAC, "w").write("\n".join(lines) + "\n")
    log.append(f"macros: {len(F)} facts at pin {D['pin']}")
    write_meta(F, open(TEX).read()); log.append("Zenodo metadata written from the facts")
    env = dict(os.environ, SOURCE_DATE_EPOCH=EPOCH, FORCE_SOURCE_DATE="1")
    md5 = []
    for i in (1, 2):
        if os.path.exists(PDF): os.remove(PDF)
        r = subprocess.run(["tectonic", "-X", "compile", "--keep-logs", TEX], env=env, capture_output=True, text=True)
        if r.returncode:
            open("FCN2_build.out", "w").write("\n".join(log) + "\n" + r.stdout[-3000:] + r.stderr[-3000:] + "\nBUILD: FAILED\n"); print(r.stderr[-3000:]); sys.exit(1)
        md5.append(hashlib.md5(open(PDF, "rb").read()).hexdigest())
        warn = [l for l in open(TEX[:-4] + ".log", errors="ignore") if "Warning" in l or "Overfull" in l or "Missing character" in l]
        log.append(f"build {i}: md5 {md5[-1]}; warnings {len(warn)}" + ("".join("\n  " + w.strip() for w in warn[:12])))
    same = md5[0] == md5[1]
    pages = subprocess.run(["pdfinfo", PDF], capture_output=True, text=True).stdout
    m = re.search(r"Pages:\s+(\d+)", pages); log.append(f"pages: {m.group(1) if m else '?'}")
    log.append(f"reproducible: {same}")
    p = os.path.join(HERE, TEX[:-4] + ".log")
    if os.path.exists(p): os.remove(p)
    build_zip(); z1 = hashlib.md5(open(ZIP, "rb").read()).hexdigest(); build_zip(); z2 = hashlib.md5(open(ZIP, "rb").read()).hexdigest()
    same &= z1 == z2
    log.append(f"archive members: {len(ARCHIVED)}; archive reproducible: {z1 == z2}; EGR1 flag {F['egr_present']['value']}")
    log.append(f"left out as large: {SKIPPED or 'none'}")
    log += [f"md5 {PDF} {md5[-1]}", f"md5 {ZIP} {z2}"]
    log.append("BUILD: FINAL" if same else "BUILD: NOT REPRODUCIBLE")
    open("FCN2_build.out", "w").write("\n".join(log) + "\n"); print("\n".join(log))
    sys.exit(0 if same else 1)


if __name__ == "__main__":
    main()
