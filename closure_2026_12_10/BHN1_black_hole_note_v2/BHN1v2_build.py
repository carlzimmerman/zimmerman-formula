#!/usr/bin/env python3
"""BHN1 version 2 build (NOT PUBLISHED; copied from ../BHN1_black_hole_note_DRAFT/BHN1_build.py, which is left
untouched): BHN1v2_facts.json -> BHN1v2_facts_macros.tex (every number and word of the note as a macro \\fact{key},
each with its source path beside it) -> the PDF (tectonic, SOURCE_DATE_EPOCH 2026-12-11 00:00 UTC). Builds twice and
compares md5. Builds the archive twice: its record members are read from git at the pin (the lane folders, the
record files and every Lean source the kit's rebuild compiled, as listed in BHN1v2_lean_build.out); its kit members are
this folder's files. Writes the Zenodo metadata (a NEW VERSION of version 1's concept record) from the facts and
BHN1v2_build.out ending "BUILD: FINAL".

  nice -n 17 python3 -I -B BHN1v2_build.py      (reads no network; run BHN1v2_lean_build.py and BHN1v2_sources.py first)

Carl's decision (2026-12-11). kappa = 1/2 FITTED, 5.41 FITTED, L* FITTED. Footings never pooled. Adopts nothing;
changes no gate word."""
import hashlib, json, os, re, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT)
TEX = "BHN1v2_black_hole_note_2026.tex"; PDF = TEX[:-4] + ".pdf"; MAC = "BHN1v2_facts_macros.tex"
EPOCH = "1796947200"   # 2026-12-11 00:00:00 UTC
ZIP = "BHN1v2_archive_2026.zip"; MANI = "BHN1v2_archive_manifest.json"; TOP = "BHN1v2_archive_2026/"
C = "closure_2026_12_10/"; E = "closure_2026_12_11/"
# record members: archive prefix -> repository folder; every committed text file at the folder's top level
LANE_DIRS = {"BHS1_black_hole_solution/": C + "BHS1_black_hole_solution/",
             "HIL1_hilbert_variation/": E + "HIL1_hilbert_variation/",
             "FEQ1_field_equations/": E + "FEQ1_field_equations/",
             "BHW1_hole_wide_chart/": E + "BHW1_hole_wide_chart/",
             "PNF1_published_note_fidelity/": E + "PNF1_published_note_fidelity/"}
FIXED = {
    "DRV1_derivation_spine/": (C + "DRV1_derivation_spine/", ["RESULT.md", "SPINE.md", "POSTULATES.md", "FROZEN_CRITERIA_A19.md",
                                                             "FROZEN_CRITERIA_A22.md"]),
    "decisions/": (C, ["CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md", "CARLS_DECISION_2026-12-11_BHN1_ZENODO.md"]),
    "FRZ1_closure_sheet/": ("closure_2026_12_08/FRZ1_record_freeze/", ["CLOSURE_SHEET.md"]),
    "FCN1_published_note/": (C + "FCN1_full_chain_note_DRAFT/", ["FCN1_record.json"]),
    "BHN1_version_1/": (C + "BHN1_black_hole_note_DRAFT/", ["BHN1_record.json", "BHN1_pin.txt", "BHN1_black_hole_note_2026.tex",
                                                           "BHN1_facts_macros.tex", "BHN1_audit.out"]),
    "lean/": ("fable_independent_2026/lean_2026/", ["lean-toolchain", "lake-manifest.json", "BHS1_A7_MUTATE.lean", "BHS1_A11_MUTATE.lean",
                                                   "BHS1_Axioms.lean", "BHS1_A11_Axioms.lean"]),
}
TEXT_EXT = (".md", ".py", ".out", ".err", ".json", ".lean", ".tsv", ".txt", ".sh")
MAX_BYTES = 400000   # no large products: a lane file above this size is left out and listed in the build log
LEAN_PREFIX = {"fable_independent_2026/lean_2026/": "lean/", E + "GCW1_gravity_certificate_witness/gravcert_src/": "gravcert_src/",
               E + "GCW1_gravity_certificate_witness/": "GCW1_gravity_certificate_witness/", C + "FPC1_first_principles_chain/": "FPC1_first_principles_chain/",
               C + "BHR1_black_hole_relations/": "BHR1_black_hole_relations/"}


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
        if not n.endswith(TEXT_EXT) or "/" in n: continue
        if size > MAX_BYTES: SKIPPED.append(f"{d}{n} ({size} bytes)"); continue
        keep.append(n)
    return keep


def lean_closure():
    """Every Lean source the kit's rebuild compiled (BHN1v2_lean_build.out), as (archive name, repository path)."""
    out = []
    for m in re.finditer(r"^\S+ exit 0 \d+s errors 0 sorry-warnings 0 source <pin>/(\S+)$", open(os.path.join(HERE, "BHN1v2_lean_build.out")).read(), re.M):
        path = m.group(1)
        if any(path.startswith(d) and "/" not in path[len(d):] for d in LANE_DIRS.values()): continue   # archived with its lane folder
        for pre in sorted(LEAN_PREFIX, key=len, reverse=True):
            if path.startswith(pre): out.append((LEAN_PREFIX[pre] + path[len(pre):], path)); break
        else: sys.exit(f"no archive prefix for {path}")
    return out


def lanes(p):
    L = {pre: (d, lane_files(p, d)) for pre, d in LANE_DIRS.items()}
    L.update(FIXED)
    return L


KIT = ["README_FOR_READERS.md", "BHN1v2_sources.py", "BHN1v2_pin.txt", "BHN1v2_facts.json", MAC, TEX, "BHN1v2_build.py",
       "BHN1v2_audit.py", "BHN1v2_claims.json", "BHN1v2_Cited.lean", "BHN1v2_lean_build.py", "BHN1v2_lean_build.out",
       "BHN1v2_lean_axioms.out", "BHN1v2_lean_twins.out", "lean_twins/BHN1v2_TWIN_value.lean",
       "lean_twins/controls/BHN1v2_TWIN_value.lean"]


def pin(): return json.load(open(os.path.join(HERE, "BHN1v2_facts.json")))["pin"]


LANES = lanes(pin())
CLOSURE = lean_closure()
SRC = {pre + n: d + n for pre, (d, ns) in LANES.items() for n in ns}
for a, path in CLOSURE: SRC.setdefault(a, path)
ARCHIVED = KIT + sorted(SRC)


def src_of(n):
    return SRC.get(n, f"{REL}/{n}")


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
            zi = zipfile.ZipInfo(TOP + n, date_time=(2026, 12, 11, 0, 0, 0)); zi.external_attr = 0o644 << 16
            zi.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(zi, b)
    json.dump(dict(pin=p, archived=got, sources={n: src_of(n) for n in ARCHIVED},
                   deposit={PDF: sha(open(os.path.join(HERE, PDF), "rb").read()), ZIP: sha(open(os.path.join(HERE, ZIP), "rb").read())},
                   line="kappa = 1/2 FITTED, 5.41 FITTED, L* FITTED. Footings never pooled. Adopts nothing; changes no gate word."),
              open(os.path.join(HERE, MANI), "w"), indent=1)


# The Zenodo metadata, written from the facts at every build (no number or record word typed here): {key} is a fact.
TITLE_RX = re.compile(r"\\title\{(.*?)\}\n\\author", re.S)
DESC = [
    "<p>A research note, version 2. Action (A) is the covariant action of form B, an acceleration law of the MOND family "
    "whose scale is tied to the dark-energy density (a0 = kappa c sqrt(G rho_DE); footings a0 = {a0_can} and {a0_alt} m s^-2, "
    "never pooled). Besides the metric it carries a clock field T (a khronon), a covector flux P and a multiplier. The "
    "note reports a Lean 4 / Mathlib certificate that the Schwarzschild-de Sitter metric on the Painleve-Gullstrand chart, "
    "with the clock on free-fall time and P = 0, is a stationary point of (A): for every smooth (C-infinity) variation of all "
    "fields with compact support in the chart domain and symmetric metric variation, the action difference of (A), gravity "
    "part included, has derivative 0 (HIL1.total_action_stationary). No statement is cited as a premise: Hilbert's variation "
    "of the Einstein-Hilbert action is proved in Lean on a chart (HIL1.hilbert_variation). On the wider chart r > 0, f < 1, "
    "off the axis, the same holds for variations whose support crosses the black-hole horizon or lies inside it "
    "(BHW1.wide_total_stationary). Every class of variations used has an explicit non-zero member in Lean. The explicit "
    "geometry (sds_einstein, stealth_covariant), all matter variations as Lean derivatives (Sg_line, W_abs, the "
    "Euler-Lagrange operators), the chart identity, the vanishing divergence integral and the derivative-integral "
    "interchange are Lean theorems. Every cited declaration ({k_cited}) was rebuilt from zero at the note's pin: {k_std} "
    "depend only on the standard axioms, {k_none} on none, no sorryAx; the twins fail to compile ({k_twins}).</p>",
    "<p>Correction to version 1 (doi:{v1_doi}). Version 1 described its admissible variations as smooth with compact "
    "support in the chart domain. The Lean class it pinned asked the analytic level (ContDiff at the level top in the "
    "pinned Mathlib), under which a field with compact support inside the chart is zero, so version 1's Lean held only the "
    "zero variation and its cited premise constrained nothing (HIL1.varOK_trivial, BHS1.A11.old_varOK_zero). Its "
    "pointwise theorems were unaffected. The result version 1 stated is true as written on this version's pin, with the "
    "symmetric metric variation its box stated, and with Hilbert's variation proved rather than cited. Version 2 corrects "
    "the {pnf_str} sentences of version 1 that the record's sentence-by-sentence reading (PNF1) found stronger than the "
    "Lean.</p>",
    "<p>The textbook statement Lean's Hilbert variation matches is eq. ({eq_hilb}) of S. M. Carroll's Lecture Notes on "
    "General Relativity, arXiv:{cr_arxiv} (Hilbert 1915), with the Lambda term through ({eq_detg}) and a factor 1/(4K), on a "
    "chart and for compactly supported symmetric variations. The equation numbers come from the lead's reading of a copy of "
    "the PDF (the lane's departure D52). Carroll is cited for that textbook result of general relativity only and has no "
    "connection to this work; nothing here is his endorsement or review.</p>",
    "<p>Limits. Chart domains only: r > 0 with 0 < f < 1, off the axis, and the wider chart r > 0 with f < 1, off the axis; "
    "nothing is proved at r = 0, on the axis or at the bifurcation sphere. Action differences only; no atlas, no boundary "
    "term. Stealth means the metric is exactly that of general relativity, so no new black-hole observable is claimed. "
    "Background with P = 0 only: no perturbations and no stability. kappa = {kappa}, the cold share {share} and the screen "
    "length L* are FITTED, not derived. The record's derivation spine stays {drv22_word} ({drv_counts}); its row S18 has not "
    "yet graded the results reported here. The gate record (the author's decision of 2026-12-10), each footing: {t_pass} "
    "PASSES / {t_fail} FAILS ({t_fails}) / {t_nd} NOT DECIDED / {t_nogo} NO-GO; on the letter, {t_letter}. Companion note: "
    "doi:{fcn_doi}.</p>",
    "<p><b>AI-assisted research programme; not peer reviewed. This note adopts nothing and changes no gate word.</b></p>",
    "<p>kappa = 1/2 FITTED, 5.41 FITTED, L* FITTED. Footings never pooled. Cold dark energy is a gravitating field "
    "component.</p>",
]


def write_meta(F, tex):
    vals = {k: v["value"] for k, v in F.items()}
    title = " ".join(TITLE_RX.search(tex).group(1).replace(r"\\[2pt]", " ").split())
    meta = {"metadata": {
        "upload_type": "publication", "publication_type": "workingpaper", "language": "eng", "title": title, "version": "2.0",
        "creators": [{"name": vals["creator"], "affiliation": vals["affil"]}],
        "description": "".join(DESC).format(**vals),
        "keywords": ["black hole", "Schwarzschild-de Sitter", "stealth solution", "khronon", "Painleve-Gullstrand",
                     "modified gravity", "Lean 4", "Mathlib", "formal verification", "Einstein-Hilbert variation"],
        "license": "cc-by-4.0",
        "related_identifiers": [{"identifier": vals["fcn_doi"], "relation": "continues", "scheme": "doi"},
                                {"identifier": vals["v1_doi"], "relation": "isNewVersionOf", "scheme": "doi"}]},
        "built_from": {
            "creators_upload_type_license": "closure_2026_12_09/CLN1_closure_note_DRAFT/CLN1_zenodo_metadata.json (as the SPN1, FCN1 and BHN1 kits)",
            "record": f"NEW VERSION of the concept record {vals['v1_concept']} (new version of {vals['v1_doi']}, deposition read from "
                      "closure_2026_12_10/BHN1_black_hole_note_DRAFT/BHN1_record.json); related: continues FCN1",
            "status": "UNPUBLISHED: needs Carl's go in the lead chat, recorded in a committed decision file; the lead runs the publish"}}
    json.dump(meta, open("BHN1v2_zenodo_metadata.json", "w"), indent=1, ensure_ascii=True)
    open("BHN1v2_zenodo_metadata.json", "a").write("\n")


TOK = [("->", r"\ensuremath{\to}"), ("<=", r"\ensuremath{\le}"), (">=", r"\ensuremath{\ge}"), ("!=", r"\ensuremath{\neq}"),
       ("+-", r"\ensuremath{\pm}"), ("—", "---"), ("–", "--"), ("−", "-"), ("<", r"\ensuremath{<}"), (">", r"\ensuremath{>}"),
       ("|", r"\ensuremath{|}"), ("&", r"\&"), ("%", r"\%"), ("$", r"\$"), ("#", r"\#"), ("_", r"\_"), ("{", r"\{"),
       ("}", r"\}"), ("~", r"\ensuremath{\sim}"), ("^", r"\^{}"), ("\\", r"\textbackslash{}"), ('"', "''")]
TOKRX = re.compile("|".join(re.escape(a) for a, _ in TOK)); TOKMAP = dict(TOK)


def esc(s):
    s = re.sub(r"\b(\d{4})-(\d\d)-(\d\d)", "\\1\x04\\2\x04\\3", s)                         # dates keep their hyphens
    s = re.sub(r"(\d)e-(\d+)", lambda m: m.group(1) + "\x00" + m.group(2) + "\x01", s)   # 9.36e-11 -> 9.36 x 10^-11
    s = re.sub(r"(?<=\d)-(?=\d)", "\x02", s)                                         # ranges 114-116 -> en dash
    s = re.sub(r"(?<![\w.])-(?=\d)", "\x03", s)                                       # leading minus
    out = TOKRX.sub(lambda m: TOKMAP[m.group(0)], s)
    out = (out.replace("\x00", r"\ensuremath{\times10^{-").replace("\x01", "}}").replace("\x02", "--")
           .replace("\x03", r"\ensuremath{-}").replace("\x04", "-"))
    if any(ord(c) > 127 for c in out): sys.exit(f"non-ASCII left in a fact: {s!r}")
    return out


VERBATIM = ("mathlib_rev", "cr_arxiv", "fcn_doi", "v1_doi", "v1_concept", "v1_pin", "k_pin")


def fmt(k, F):
    v = F[k]["value"]
    if isinstance(v, str):
        if k.startswith("c_") or k in VERBATIM or k.startswith("eq_"):
            return v.replace("_", r"\_")                                               # ids, equation numbers, DOI: verbatim
        if k.startswith("cr_"): return esc(v).replace("''Gravitation''", "``Gravitation''")
        return esc(v)
    return str(v)


def main():
    os.chdir(HERE); log = []
    D = json.load(open("BHN1v2_facts.json")); F = D["facts"]
    lines = [f"% BHN1 version 2 facts, read from git at origin {D['pin']} by BHN1v2_sources.py. Do not edit by hand.",
             r"\makeatletter", r"\newcommand{\fact}[1]{\@ifundefined{fact@#1}{\errmessage{BHN1v2: unknown fact #1}}{\csname fact@#1\endcsname}}"]
    for k in sorted(F):
        lines.append(f"\\expandafter\\def\\csname fact@{k}\\endcsname{{{fmt(k, F)}}}  % {F[k]['source']}")
    lines += [r"\makeatother", f"\\newcommand{{\\factpin}}{{{D['pin']}}}"]
    open(MAC, "w").write("\n".join(lines) + "\n")
    log.append(f"macros: {len(F)} facts at pin {D['pin']}")
    write_meta(F, open(TEX).read()); log.append("Zenodo metadata written from the facts (new version of the concept record)")
    env = dict(os.environ, SOURCE_DATE_EPOCH=EPOCH, FORCE_SOURCE_DATE="1")
    md5 = []
    for i in (1, 2):
        if os.path.exists(PDF): os.remove(PDF)
        r = subprocess.run(["tectonic", "-X", "compile", "--keep-logs", TEX], env=env, capture_output=True, text=True)
        if r.returncode:
            open("BHN1v2_build.out", "w").write("\n".join(log) + "\n" + r.stdout[-3000:] + r.stderr[-3000:] + "\nBUILD: FAILED\n"); print(r.stderr[-3000:]); sys.exit(1)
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
    log.append(f"archive members: {len(ARCHIVED)} (Lean sources of the rebuild: {len(CLOSURE)}); archive reproducible: {z1 == z2}")
    log.append(f"left out as large: {SKIPPED or 'none'}")
    log += [f"md5 {PDF} {md5[-1]}", f"md5 {ZIP} {z2}"]
    log.append("BUILD: FINAL" if same else "BUILD: NOT REPRODUCIBLE")
    open("BHN1v2_build.out", "w").write("\n".join(log) + "\n"); print("\n".join(log))
    sys.exit(0 if same else 1)


if __name__ == "__main__":
    main()
