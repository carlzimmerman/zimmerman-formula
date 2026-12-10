#!/usr/bin/env python3
"""SPN1 build (DRAFT, NOT PUBLISHED; adapted from HUDN1_build.py): SPN1_facts.json -> SPN1_facts_macros.tex (every number and word of the note as a
macro \\fact{key}, each with its source path and read rule beside it) -> the PDF (tectonic, SOURCE_DATE_EPOCH
2026-12-10 00:00 UTC). Builds twice and compares md5 (reproducibility). Builds the archive twice, its record members
read from git at the pin (lane folders and Lean sources listed from git at the pin). Writes SPN1_build.out ending "BUILD: FINAL".

  nice -n 17 python3 -I -B SPN1_build.py      (reads no network; run SPN1_sources.py first)

kappa = 1/2 FITTED, 5.41 FITTED. Footings never pooled. Adopts nothing."""
import hashlib, json, os, re, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT)
TEX = "SPN1_spine_note_2026.tex"; PDF = TEX[:-4] + ".pdf"; MAC = "SPN1_facts_macros.tex"
EPOCH = "1796860800"   # 2026-12-10 00:00:00 UTC
ZIP = "SPN1_archive_2026.zip"; MANI = "SPN1_archive_manifest.json"
# record members: archive prefix -> repository folder; the files are listed from git at the pin (lane folders: every
# committed text file; Lean: the four libraries' sources and the toolchain; the Mathlib commit is a fact of the note)
LANE_DIRS = {
    "DRV1_derivation_spine/": "closure_2026_12_10/DRV1_derivation_spine/",
    "ELV1_variation_and_bianchi/": "closure_2026_12_10/ELV1_variation_and_bianchi/",
    "ELV2_3d_uniqueness/": "closure_2026_12_10/ELV2_3d_uniqueness/",
    "PNX1_pn_from_action/": "closure_2026_12_10/PNX1_pn_from_action/",
    "HLZ1_helmholtz_curl_term/": "closure_2026_12_10/HLZ1_helmholtz_curl_term/",
    "BST1_self_consistency_bootstrap/": "closure_2026_12_10/BST1_self_consistency_bootstrap/",
}
FIXED = {
    "decisions/": ("closure_2026_12_10/", ["CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md"]),
    "FRZ1_closure_sheet/": ("closure_2026_12_08/FRZ1_record_freeze/", ["CLOSURE_SHEET.md", "FREEZE.md"]),
    "CLN1_published_note/": ("closure_2026_12_09/CLN1_closure_note_DRAFT/", ["CLN1_record.json"]),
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


KIT = ["README_FOR_READERS.md", "SPN1_sources.py", "SPN1_pin.txt", "SPN1_facts.json", MAC, TEX, "SPN1_build.py", "SPN1_audit.py"]


def pin(): return json.load(open(os.path.join(HERE, "SPN1_facts.json")))["pin"]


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
            zi = zipfile.ZipInfo("SPN1_archive_2026/" + n, date_time=(2026, 12, 10, 0, 0, 0)); zi.external_attr = 0o644 << 16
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


def main():
    os.chdir(HERE); log = []
    D = json.load(open("SPN1_facts.json")); F = D["facts"]
    lines = [f"% SPN1 facts, read from git at origin {D['pin']} by SPN1_sources.py. Do not edit by hand.",
             r"\makeatletter", r"\newcommand{\fact}[1]{\@ifundefined{fact@#1}{\errmessage{SPN1: unknown fact #1}}{\csname fact@#1\endcsname}}"]
    for k in sorted(F):
        lines.append(f"\\expandafter\\def\\csname fact@{k}\\endcsname{{{fmt(k, F)}}}  % {F[k]['source']}")
    lines += [r"\makeatother", f"\\newcommand{{\\factpin}}{{{D['pin']}}}"]
    open(MAC, "w").write("\n".join(lines) + "\n")
    log.append(f"macros: {len(F)} facts at pin {D['pin']}")
    env = dict(os.environ, SOURCE_DATE_EPOCH=EPOCH, FORCE_SOURCE_DATE="1")
    md5 = []
    for i in (1, 2):
        if os.path.exists(PDF): os.remove(PDF)
        r = subprocess.run(["tectonic", "-X", "compile", "--keep-logs", TEX], env=env, capture_output=True, text=True)
        if r.returncode:
            open("SPN1_build.out", "w").write("\n".join(log) + "\n" + r.stdout[-3000:] + r.stderr[-3000:] + "\nBUILD: FAILED\n"); print(r.stderr[-3000:]); sys.exit(1)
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
    open("SPN1_build.out", "w").write("\n".join(log) + "\n"); print("\n".join(log))
    sys.exit(0 if same else 1)


if __name__ == "__main__":
    main()
