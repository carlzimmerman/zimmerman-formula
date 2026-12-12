#!/usr/bin/env python3
"""SPN2 build (version 2 of the SPN1 note; DRAFT, NOT PUBLISHED; adapted from SPN1_build.py; every record file is read
from git at the pin with git show, never from the working tree): SPN2_facts.json -> SPN2_facts_macros.tex (every number and word of the note as a
macro \\fact{key}, each with its source path and read rule beside it) -> the PDF (tectonic, SOURCE_DATE_EPOCH
2026-12-11 00:00 UTC). Builds twice and compares md5 (reproducibility). Builds the archive twice, its record members
read from git at the pin (lane folders and Lean sources listed from git at the pin). Writes the Zenodo metadata of a
NEW VERSION of the published record (SPN2_zenodo_metadata.json, from the facts). Writes SPN2_build.out ending
"BUILD: FINAL".

  nice -n 17 python3 -I -B SPN2_build.py      (reads no network; run SPN2_sources.py first)

kappa = 1/2 FITTED, 5.41 FITTED. Footings never pooled. Adopts nothing."""
import hashlib, json, os, re, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT)
TEX = "SPN2_spine_note_2026.tex"; PDF = TEX[:-4] + ".pdf"; MAC = "SPN2_facts_macros.tex"
EPOCH = "1796947200"   # 2026-12-11 00:00:00 UTC
ZIP = "SPN2_archive_2026.zip"; MANI = "SPN2_archive_manifest.json"
# record members: archive prefix -> repository folder; the files are listed from git at the pin (lane folders: every
# committed text file; Lean: the four libraries' sources and the toolchain; the Mathlib commit is a fact of the note)
LANE_DIRS = {
    "DRV1_derivation_spine/": "closure_2026_12_10/DRV1_derivation_spine/",
    "ELV1_variation_and_bianchi/": "closure_2026_12_10/ELV1_variation_and_bianchi/",
    "ELV2_3d_uniqueness/": "closure_2026_12_10/ELV2_3d_uniqueness/",
    "PNX1_pn_from_action/": "closure_2026_12_10/PNX1_pn_from_action/",
    "HLZ1_helmholtz_curl_term/": "closure_2026_12_10/HLZ1_helmholtz_curl_term/",
    "BST1_self_consistency_bootstrap/": "closure_2026_12_10/BST1_self_consistency_bootstrap/",
    "PNF1_published_note_fidelity/": "closure_2026_12_11/PNF1_published_note_fidelity/",
    "NVA1_nonvacuity_audit/": "closure_2026_12_11/NVA1_nonvacuity_audit/",
    "PNC1_published_note_corrections/": "closure_2026_12_11/PNC1_published_note_corrections/",
}
FIXED = {
    "decisions/": ("closure_2026_12_10/", ["CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md"]),
    "FRZ1_closure_sheet/": ("closure_2026_12_08/FRZ1_record_freeze/", ["CLOSURE_SHEET.md", "FREEZE.md"]),
    "CLN1_published_note/": ("closure_2026_12_09/CLN1_closure_note_DRAFT/", ["CLN1_record.json"]),
    "SPN1_version1/": ("closure_2026_12_10/SPN1_derivation_spine_note_DRAFT/", ["SPN1_record.json", "SPN1_pin.txt",
                                                                             "SPN1_spine_note_2026.tex"]),
    "FCN1_published_note/": ("closure_2026_12_10/FCN1_full_chain_note_DRAFT/", ["FCN1_record.json"]),
    "FPC1_interval_background/": ("closure_2026_12_10/FPC1_first_principles_chain/", ["FPC1_A13.lean"]),
    "BHS1_A11/": ("closure_2026_12_10/BHS1_black_hole_solution/", ["RESULT_A11.md"]),
    "HIL1/": ("closure_2026_12_11/HIL1_hilbert_variation/", ["VERDICT.md"]),
    "FEQ1/": ("closure_2026_12_11/FEQ1_field_equations/", ["VERDICT.md"]),
    "SRA1/": ("closure_2026_12_11/SRA1_static_reduction_from_action/", ["VERDICT.md"]),
    "TPS1/": ("closure_2026_12_11/TPS1_two_potential_static/", ["VERDICT.md"]),
    "BHW1/": ("closure_2026_12_11/BHW1_hole_wide_chart/", ["VERDICT.md"]),
    "GCW1/": ("closure_2026_12_11/GCW1_gravity_certificate_witness/", ["VERDICT.md"]),
    "PNC1_published_note_corrections/twins/": ("closure_2026_12_11/PNC1_published_note_corrections/twins/",
                                               [f"PNC1_T{i}_{k}.lean" for i in (1, 2, 3) for k in ("CONTROL", "MUTATE")]),
    "KM1_khronon_momentum/": ("real_research/khronon_momentum_2026/", ["KM1_khronon_carries_phantom.py"]),
}
LEAN_DIR = "fable_independent_2026/lean_2026/"
LEAN_RX = re.compile(r"^(DRV1|ELV1|ELV2|PNX1)(\.lean|/[A-Za-z0-9_]+\.lean|_[A-Za-z0-9_]+\.lean)$|^lean-toolchain$")
TEXT_EXT = (".md", ".py", ".out", ".json", ".lean", ".tsv", ".txt")


def ls_tree(p, d):
    r = subprocess.run(["git", "-C", ROOT, "ls-tree", "-r", "--name-only", p, d], capture_output=True, text=True)
    if r.returncode: sys.exit(f"cannot list {d} at {p}")
    return [x[len(d):] for x in r.stdout.split()]


def lanes(p):
    L = {pre: (d, [n for n in ls_tree(p, d) if n.endswith(TEXT_EXT) and "/" not in n]) for pre, d in LANE_DIRS.items()}
    L.update(FIXED)
    L["lean/"] = (LEAN_DIR, [n for n in ls_tree(p, LEAN_DIR) if LEAN_RX.match(n)])
    return L


KIT = ["README_FOR_READERS.md", "CHANGES_FROM_V1.md", "SPN2_sources.py", "SPN2_pin.txt", "SPN2_facts.json", MAC, TEX, "SPN2_build.py", "SPN2_audit.py"]


def pin(): return json.load(open(os.path.join(HERE, "SPN2_facts.json")))["pin"]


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
            zi = zipfile.ZipInfo("SPN2_archive_2026/" + n, date_time=(2026, 12, 11, 0, 0, 0)); zi.external_attr = 0o644 << 16
            zi.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(zi, b)
    json.dump(dict(pin=p, archived=got, sources={n: src_of(n) for n in ARCHIVED},
                   deposit={PDF: sha(open(os.path.join(HERE, PDF), "rb").read()), ZIP: sha(open(os.path.join(HERE, ZIP), "rb").read())},
                   line="kappa = 1/2 FITTED, 5.41 FITTED. Footings never pooled. Adopts nothing."), open(os.path.join(HERE, MANI), "w"), indent=1)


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


TITLE = ("A Machine-Checked Derivation Spine for a Dark-Energy-Scaled Acceleration Law: What Is Proved, What Is "
         "Postulated, What Is Fitted")
V1META = "closure_2026_12_10/SPN1_derivation_spine_note_DRAFT/SPN1_zenodo_metadata.json"


def write_metadata(D):
    F = D["facts"]; V = lambda k: F[k]["value"]
    r = subprocess.run(["git", "-C", ROOT, "show", f"{D['pin']}:{V1META}"], capture_output=True, text=True)
    if r.returncode: sys.exit("cannot read version 1's metadata at the pin")
    m1 = json.loads(r.stdout)["metadata"]
    desc = (
        f"<p>Version 2 of a research note on the derivation spine of form B, an acceleration law of the MOND family whose "
        f"scale is tied to the dark-energy density (nu = {V('law').split(' = ', 1)[1]}, {V('a0_law')}; footings a0 = "
        f"{V('a0_can')} and {V('a0_alt')} m s^-2, never pooled). This version 2 corrects version 1 (doi:{V('v1_doi')}) "
        f"where a sentence said more than the Lean statement it names. Three rows rest, wholly (S13c, as an expansion "
        f"history) or by one route (S9's Bianchi route, S13a's background statement), on classes that ask a positive "
        f"scale factor and the equations at every real time, which no universe with dust and a non-negative "
        f"cosmological constant meets (proved in Lean); S13a also holds through a statement that asks only a scale "
        f"factor positive at every real time, with no Friedmann equation; S15 is the counted-once rule (a postulate) plus "
        f"arithmetic; S13b is algebra on computer-algebra expressions; S13d puts the cold values in by definition; "
        f"S14a's QUMOND well-posedness is a scalar inequality; S8e is an identity; the null no-go, the uniqueness of "
        f"stationary points and the slab and cylinder results carry hypotheses version 1 did not print; the sentence "
        f"that every open gap was named is withdrawn; the scalar sector's health theorem holds on a range of constants "
        f"that, by the record's computer algebra, excludes the action's own. Version 2 also re-reads the record at a "
        f"later pin: later lanes are reported in their own section with their ids and words, and where a row's word "
        f"differs from version 1's both are printed. A section lists the changes; a file in the archive lists every "
        f"edited sentence.</p>"
        f"<p>At the record's present grading the spine has {V('n_rows9')} steps and a black-hole row: {V('c_proved')} "
        f"PROVED (with the qualification above), {V('c_pdisc')} PROVED-DISCRETE, {V('c_cwn')} COMPLETE-WITH-NUMERICS, "
        f"{V('c_post')} POSTULATE (the screen, P14, and the joint rule, P16), {V('c_fit')} FITTED (the screen length) "
        f"and {V('c_open')} OPEN, with the black-hole row OPEN as well (version 1 printed the earlier words: "
        f"{V('n_proved')} PROVED, {V('n_partial')} PROVED (PARTIAL), {V('n_postrow')} POSTULATE, {V('n_fitrow')} "
        f"POSTULATE-FITTED). The PROVED steps are Lean 4 theorems with Mathlib "
        f"and no physics axiom.</p>"
        f"<p>The law is derived from the static Lagrangian postulated as P1, in spherical symmetry: {V('law')}; action "
        f"(A)'s own static density is the full chain's static density, from which the law also follows, plus a non-zero "
        f"remainder (lane SRA1). The three-dimensional field equation is the action's Euler-Lagrange equation on any "
        f"bounded open region, field nulls included, and has at most one solution on a box with Dirichlet data; the "
        f"first of QUMOND's two Poisson solves is proved on all of space for twice continuously differentiable densities "
        f"with compact support, and the second is closed in the weak sense for QUMOND's own field and continuous "
        f"densities with compact support. The post-Newtonian field "
        f"equations of the covariant action, derived by computer algebra, are Einstein's in the screened regime; the "
        f"alpha2 formula used earlier on the record does not apply to this action (word: {V('pn_a2w')}). On the rows the "
        f"gates grade, the curl term cannot move G10c.</p>"
        f"<p>Three constants stay fitted: kappa = {V('kappa')}, the cold share {V('share')} (a free initial condition by "
        f"Carl's decision of 2026-12-10) and the screen length L*; {V('bst_n')} self-consistency closures fix none of "
        f"them.</p>"
        f"<p>The spine certifies formulas, not grades. The gate record by Carl's decision reads, on each footing, "
        f"{V('t_pass')} PASSES / {V('t_fail')} FAILS / {V('t_nd')} NOT DECIDED / {V('t_nogo')} NO-GO ({V('t_letter')} on "
        f"the letter); the closure note is doi:{V('cln_doi')}.</p>"
        f"<p><b>AI-assisted research programme; not peer reviewed. A Lean theorem shows an implication from stated "
        f"premises, not that nature obeys them. This note does not say the data favour form B, adopts nothing and "
        f"changes no gate word.</b></p>"
        f"<p>kappa = 1/2 FITTED, 5.41 FITTED, L* FITTED. Footings never pooled. Cold dark energy is a gravitating field "
        f"component.</p>")
    meta = {"metadata": {
        "upload_type": m1["upload_type"], "publication_type": m1["publication_type"], "language": m1["language"],
        "title": TITLE, "version": "2.0", "creators": m1["creators"], "description": desc,
        "keywords": m1["keywords"], "license": m1["license"], "related_identifiers": []},
        "built_from": {
            "record": (f"NEW VERSION of record {V('v1_dep')} (concept DOI {V('v1_concept')}); version 1 is "
                       f"{V('v1_doi')}. The new-version link is made by Zenodo, not by a related identifier."),
            "creators_upload_type_license_keywords": V1META,
            "status": "UNPUBLISHED: DRAFT; publishing is the lead's step on Carl's decision"}}
    json.dump(meta, open("SPN2_zenodo_metadata.json", "w"), indent=1, ensure_ascii=False)


def main():
    os.chdir(HERE); log = []
    D = json.load(open("SPN2_facts.json")); F = D["facts"]
    lines = [f"% SPN2 facts, read from git at origin {D['pin']} by SPN2_sources.py. Do not edit by hand.",
             r"\makeatletter", r"\newcommand{\fact}[1]{\@ifundefined{fact@#1}{\errmessage{SPN2: unknown fact #1}}{\csname fact@#1\endcsname}}"]
    for k in sorted(F):
        lines.append(f"\\expandafter\\def\\csname fact@{k}\\endcsname{{{fmt(k, F)}}}  % {F[k]['source']}")
    lines += [r"\makeatother", f"\\newcommand{{\\factpin}}{{{D['pin']}}}"]
    open(MAC, "w").write("\n".join(lines) + "\n")
    log.append(f"macros: {len(F)} facts at pin {D['pin']}")
    write_metadata(D); log.append("metadata: SPN2_zenodo_metadata.json (new version of record " + F["v1_dep"]["value"] + ")")
    env = dict(os.environ, SOURCE_DATE_EPOCH=EPOCH, FORCE_SOURCE_DATE="1")
    md5 = []
    for i in (1, 2):
        if os.path.exists(PDF): os.remove(PDF)
        r = subprocess.run(["tectonic", "-X", "compile", "--keep-logs", TEX], env=env, capture_output=True, text=True)
        if r.returncode:
            open("SPN2_build.out", "w").write("\n".join(log) + "\n" + r.stdout[-3000:] + r.stderr[-3000:] + "\nBUILD: FAILED\n"); print(r.stderr[-3000:]); sys.exit(1)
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
    log.append(f"archive members: {len(ARCHIVED)}; archive reproducible: {z1 == z2}")
    log += [f"md5 {PDF} {md5[-1]}", f"md5 {ZIP} {z2}"]
    log.append("BUILD: FINAL" if same else "BUILD: NOT REPRODUCIBLE")
    open("SPN2_build.out", "w").write("\n".join(log) + "\n"); print("\n".join(log))
    sys.exit(0 if same else 1)


if __name__ == "__main__":
    main()
