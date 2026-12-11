#!/usr/bin/env python3
"""BHN1 build (DRAFT, NOT PUBLISHED; adapted from FCN1_build.py): BHN1_facts.json -> BHN1_facts_macros.tex (every
number and word of the note as a macro \\fact{key}, each with its source path beside it) -> the PDF (tectonic,
SOURCE_DATE_EPOCH 2026-12-11 00:00 UTC). Builds twice and compares md5 (reproducibility). Builds the archive twice, its
record members read from git at the pin (BHS1's lane folder and the BHS1 Lean sources listed from git at the pin).
Writes the Zenodo metadata from the facts and BHN1_build.out ending "BUILD: FINAL".

  nice -n 17 python3 -I -B BHN1_build.py      (reads no network; run BHN1_sources.py first)

kappa = 1/2 FITTED, 5.41 FITTED, L* FITTED. Footings never pooled. Adopts nothing; changes no gate word."""
import hashlib, json, os, re, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT)
TEX = "BHN1_black_hole_note_2026.tex"; PDF = TEX[:-4] + ".pdf"; MAC = "BHN1_facts_macros.tex"
EPOCH = "1796947200"   # 2026-12-11 00:00:00 UTC
ZIP = "BHN1_archive_2026.zip"; MANI = "BHN1_archive_manifest.json"
C = "closure_2026_12_10/"
# record members: archive prefix -> repository folder. BHS1's lane folder: every committed text file at its top level.
LANE_DIRS = {"BHS1_black_hole_solution/": C + "BHS1_black_hole_solution/"}
FIXED = {
    "DRV1_derivation_spine/": (C + "DRV1_derivation_spine/", ["RESULT.md", "SPINE.md", "POSTULATES.md", "FROZEN_CRITERIA_A19.md"]),
    "decisions/": (C, ["CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md"]),
    "FRZ1_closure_sheet/": ("closure_2026_12_08/FRZ1_record_freeze/", ["CLOSURE_SHEET.md"]),
    "FCN1_published_note/": (C + "FCN1_full_chain_note_DRAFT/", ["FCN1_record.json"]),
}
LEAN_DIR = "fable_independent_2026/lean_2026/"
LEAN_RX = re.compile(r"^BHS1(\.lean|/[A-Za-z0-9_]+\.lean|_[A-Za-z0-9_]+\.lean)$|^lean-toolchain$")
TEXT_EXT = (".md", ".py", ".out", ".err", ".json", ".lean", ".tsv", ".txt", ".sh")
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
        if not n.endswith(TEXT_EXT) or "/" in n: continue
        if size > MAX_BYTES: SKIPPED.append(f"{d}{n} ({size} bytes)"); continue
        keep.append(n)
    return keep


def lanes(p):
    L = {pre: (d, lane_files(p, d)) for pre, d in LANE_DIRS.items()}
    L.update(FIXED)
    L["lean/"] = (LEAN_DIR, [n for n, _ in ls_tree(p, LEAN_DIR) if LEAN_RX.match(n)])
    return L


KIT = ["README_FOR_READERS.md", "BHN1_sources.py", "BHN1_pin.txt", "BHN1_facts.json", MAC, TEX, "BHN1_build.py", "BHN1_audit.py"]


def pin(): return json.load(open(os.path.join(HERE, "BHN1_facts.json")))["pin"]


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
            zi = zipfile.ZipInfo("BHN1_archive_2026/" + n, date_time=(2026, 12, 11, 0, 0, 0)); zi.external_attr = 0o644 << 16
            zi.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(zi, b)
    json.dump(dict(pin=p, archived=got, sources={n: src_of(n) for n in ARCHIVED},
                   deposit={PDF: sha(open(os.path.join(HERE, PDF), "rb").read()), ZIP: sha(open(os.path.join(HERE, ZIP), "rb").read())},
                   line="kappa = 1/2 FITTED, 5.41 FITTED, L* FITTED. Footings never pooled. Adopts nothing; changes no gate word."),
              open(os.path.join(HERE, MANI), "w"), indent=1)


# The Zenodo metadata, written from the facts at every build (no number or record word typed here): {key} is a fact.
TITLE_RX = re.compile(r"\\title\{(.*?)\}\n\\author", re.S)
DESC = [
    "<p>A research note. Action (A) is the covariant action of form B, an acceleration law of the MOND family whose "
    "scale is tied to the dark-energy density (a0 = kappa c sqrt(G rho_DE); footings a0 = {a0_can} and {a0_alt} m s^-2, "
    "never pooled). Besides the metric it carries a clock field T (a khronon), a covector flux P and a multiplier. The "
    "note reports a Lean 4 / Mathlib certificate, conditional on one cited textbook statement of general relativity, that the Schwarzschild-de Sitter metric on the Painleve-Gullstrand "
    "chart, with the clock on free-fall time and P = 0, makes the action of (A) stationary under every smooth variation "
    "of all fields with compact support in the chart domain: the explicit geometry (sds_einstein, stealth_covariant), "
    "all matter variations as Lean derivatives (Sg_line, W_abs, the Euler-Lagrange operators), the chart identity, the "
    "vanishing divergence integral and the derivative-integral interchange (stealth_action_stationary). Lean's axiom "
    "check (BHS1_Axioms.lean, {n_axlines} declarations including every main theorem) prints only the standard axioms, "
    "with {n_sorry} uses of sorryAx; the MUTATE twin fails to compile.</p>",
    "<p>One statement is cited, not proved: HilbertIntegrated, Hilbert's variation of the Einstein-Hilbert action "
    "(Hilbert 1915), located at eq. ({eq_hilb}) of S. M. Carroll's Lecture Notes on General Relativity, "
    "arXiv:{cr_arxiv}, with ({eq_split}), ({eq_stokes}) and ({eq_detg}); the comparison is exact up to a symmetry "
    "hypothesis on the variation, the Lambda term added through ({eq_detg}) (proved in Lean), a factor 1/(4K) and "
    "compact support (BHS1 A8: {w_a8}). The equation numbers come from the lead's reading of a copy of the PDF (the "
    "lane's departure D52). Carroll is cited for that textbook result of general relativity only and has no connection "
    "to this work; nothing here is his endorsement or review.</p>",
    "<p>Limits. Chart domain only: r > 0 with 0 < f < 1, off the axis (for Lambda > 0 with both horizons present: "
    "between the horizons, off the axis); the horizon and the interior are not covered. "
    "Stealth means the metric is exactly that of general relativity, so no new black-hole observable is claimed. "
    "Background with P = 0 only: no perturbations and no stability. kappa = {kappa}, the cold share {share} and the "
    "screen length L* are FITTED, not derived. The record's derivation spine stays {drv_word} ({drv_counts}); its row "
    "S18 reads {drv_r1} (Reading 1) and {drv_r2} (Reading 2, outside the counts). The gate record (the author's decision "
    "of 2026-12-10), each footing: {t_pass} PASSES / {t_fail} FAILS ({t_fails}) / {t_nd} NOT DECIDED / {t_nogo} NO-GO; "
    "on the letter, {t_letter}. Companion note: doi:{fcn_doi}.</p>",
    "<p><b>AI-assisted research programme; not peer reviewed. This note adopts nothing and changes no gate word.</b></p>",
    "<p>kappa = 1/2 FITTED, 5.41 FITTED, L* FITTED. Footings never pooled. Cold dark energy is a gravitating field "
    "component.</p>",
]


def write_meta(F, tex):
    vals = {k: v["value"] for k, v in F.items()}
    title = " ".join(TITLE_RX.search(tex).group(1).replace(r"\\[2pt]", " ").split())
    meta = {"metadata": {
        "upload_type": "publication", "publication_type": "workingpaper", "language": "eng", "title": title, "version": "1.0",
        "creators": [{"name": vals["creator"], "affiliation": vals["affil"]}],
        "description": "".join(DESC).format(**vals),
        "keywords": ["black hole", "Schwarzschild-de Sitter", "stealth solution", "khronon", "Painleve-Gullstrand",
                     "modified gravity", "Lean 4", "Mathlib", "formal verification", "Einstein-Hilbert variation"],
        "license": "cc-by-4.0",
        "related_identifiers": [{"identifier": vals["fcn_doi"], "relation": "continues", "scheme": "doi"}]},
        "built_from": {
            "creators_upload_type_license": "closure_2026_12_09/CLN1_closure_note_DRAFT/CLN1_zenodo_metadata.json (as the SPN1 and FCN1 kits)",
            "record": "NEW standalone record (not a new version of any other record); related: continues FCN1",
            "status": "UNPUBLISHED: needs the author's typed 'publish' recorded in a committed decision file"}}
    json.dump(meta, open("BHN1_zenodo_metadata.json", "w"), indent=1, ensure_ascii=True)
    open("BHN1_zenodo_metadata.json", "a").write("\n")


TOK = [("->", r"\ensuremath{\to}"), ("<=", r"\ensuremath{\le}"), (">=", r"\ensuremath{\ge}"), ("!=", r"\ensuremath{\neq}"),
       ("+-", r"\ensuremath{\pm}"), ("–", "--"), ("−", "-"), ("<", r"\ensuremath{<}"), (">", r"\ensuremath{>}"),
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


def fmt(k, F):
    v = F[k]["value"]
    if isinstance(v, str):
        if k.startswith("c_") or k == "mathlib_rev" or k.startswith("eq_") or k == "cr_arxiv" or k == "fcn_doi":
            return v.replace("_", r"\_")                                               # ids, equation numbers, DOI: verbatim
        if k.startswith("cr_"): return esc(v).replace("''Gravitation''", "``Gravitation''")
        return esc(v)
    return str(v)


def main():
    os.chdir(HERE); log = []
    D = json.load(open("BHN1_facts.json")); F = D["facts"]
    lines = [f"% BHN1 facts, read from git at origin {D['pin']} by BHN1_sources.py. Do not edit by hand.",
             r"\makeatletter", r"\newcommand{\fact}[1]{\@ifundefined{fact@#1}{\errmessage{BHN1: unknown fact #1}}{\csname fact@#1\endcsname}}"]
    for k in sorted(F):
        lines.append(f"\\expandafter\\def\\csname fact@{k}\\endcsname{{{fmt(k, F)}}}  % {F[k]['source']}")
    lines += [r"\makeatother", f"\\newcommand{{\\factpin}}{{{D['pin']}}}"]
    open(MAC, "w").write("\n".join(lines) + "\n")
    log.append(f"macros: {len(F)} facts at pin {D['pin']}")
    write_meta(F, open(TEX).read()); log.append("Zenodo metadata written from the facts")
    env = dict(os.environ, SOURCE_DATE_EPOCH=EPOCH, FORCE_SOURCE_DATE="1")
    md5 = []
    for i in (1, 2):
        if os.path.exists(PDF): os.remove(PDF)
        r = subprocess.run(["tectonic", "-X", "compile", "--keep-logs", TEX], env=env, capture_output=True, text=True)
        if r.returncode:
            open("BHN1_build.out", "w").write("\n".join(log) + "\n" + r.stdout[-3000:] + r.stderr[-3000:] + "\nBUILD: FAILED\n"); print(r.stderr[-3000:]); sys.exit(1)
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
    log.append(f"left out as large: {SKIPPED or 'none'}")
    log += [f"md5 {PDF} {md5[-1]}", f"md5 {ZIP} {z2}"]
    log.append("BUILD: FINAL" if same else "BUILD: NOT REPRODUCIBLE")
    open("BHN1_build.out", "w").write("\n".join(log) + "\n"); print("\n".join(log))
    sys.exit(0 if same else 1)


if __name__ == "__main__":
    main()
