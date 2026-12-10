#!/usr/bin/env python3
"""HUDN1 build (DRAFT, NOT PUBLISHED; adapted from CLN1_build.py): HUDN1_facts.json -> HUDN1_facts_macros.tex (every number and word of the note as a
macro \\fact{key}, each with its source path and read rule beside it) -> the PDF (tectonic, SOURCE_DATE_EPOCH
2026-12-09 00:00 UTC). Builds twice and compares md5 (reproducibility). Builds the archive twice, its record members
read from git at the pin. Writes HUDN1_build.out ending "BUILD: FINAL".

  nice -n 17 python3 -I -B HUDN1_build.py      (reads no network; run HUDN1_sources.py first)

kappa = 1/2 FITTED, 5.41 FITTED. Footings never pooled. Adopts nothing."""
import hashlib, json, os, re, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT)
TEX = "HUDN1_hud_note_2026.tex"; PDF = TEX[:-4] + ".pdf"; MAC = "HUDN1_facts_macros.tex"
EPOCH = "1796774400"   # 2026-12-09 00:00:00 UTC
ZIP = "HUDN1_archive_2026.zip"; MANI = "HUDN1_archive_manifest.json"
# record members: archive prefix -> repository folder, files (read from git at the pin)
LANES = {
    "FRZ1_closure_sheet/": ("closure_2026_12_08/FRZ1_record_freeze/", ["CLOSURE_SHEET.md", "FREEZE.md"]),
    "LFX1_ledger/": ("closure_2026_12_08/LFX1_like_for_like_fail_ledger/", ["LFX1_CRITERIA.md", "RESULT.md", "LFX1.lean", "LFX1_lean.out"]),
    "LCU1_lcdm_on_huds/": ("closure_2026_11_19/LCU1_lcdm_on_hud_wall/", ["FROZEN_CRITERIA.md", "AMENDMENTS.md", "RESULT.md", "lcu1.py", "lcu1.out"]),
    "HCR1_joint_corner/": ("closure_2026_12_08/HCR1_hud_joint_corner/", ["HCR1_CRITERIA.md", "RESULT.md", "hcr1.json"]),
    "RAW10_raw_hi/": ("closure_2026_12_09/RAW10_g10c_raw_hi/", ["FROZEN_CRITERIA.md", "ASSUMPTIONS_LEDGER.md", "DEPARTURES.md", "RESULT.md"]),
    "RAW_CUBE_agc114905/": ("deepseek_push/AGENTS_2026_12_10/RAW_CUBE/", ["FROZEN_CRITERIA.md", "DEPARTURES.md", "RESULT.md", "CARLS_DECISION_2026-12-09_D7.md"]),
    "escapes/": ("deepseek_push/", ["AGENTS_2026_12_09/G10C_BIAS/REPORT.md", "AGENTS_2026_12_09_WAVE3/G10C_DISP/REPORT.md",
                                  "AGENTS_2026_12_09_WAVE2/G10C_KEY/REPORT.md", "AGENTS_2026_12_09_WAVE7/EFE_MATCH/CRITERIA_AND_DISCLOSURE.md",
                                  "AGENTS_2026_12_09_WAVE7/EFE_MATCH/REPORT.md"]),
    "lanes/": ("closure_2026_12_09/", ["BPL1_bandpass_like_for_like/FROZEN_CRITERIA.md", "BPL1_bandpass_like_for_like/RESULT.md",
                                     "SMR1_hi_size_mass_radius_g10c/FROZEN_CRITERIA_S.md", "SMR1_hi_size_mass_radius_g10c/RESULT_S.md",
                                     "SMR1_hi_size_mass_radius_g10c/numbers_S.json",
                                     "SRF2_speed_free_symbolic_regression/FROZEN_CRITERIA.md", "SRF2_speed_free_symbolic_regression/RESULT.md",
                                     "HLD1_holdout_survivor_test/FROZEN_CRITERIA.md", "HLD1_holdout_survivor_test/RESULT.md",
                                     "LAW1_varying_law_search/FROZEN_CRITERIA.md", "LAW1_varying_law_search/RESULT.md",
                                     "LAW2_first_principles_search/FROZEN_CRITERIA.md", "LAW2_first_principles_search/RESULT.md",
                                     "ORI1_orientation_free_g10c/FROZEN_CRITERIA.md", "ORI1_orientation_free_g10c/DEPARTURES.md",
                                     "ORI1_orientation_free_g10c/RESULT.md"]),
    "PRX1_preregistration/": ("closure_2026_12_08/PRX1_open_row_preregistration/", ["PREREG_OPEN_ROWS.md", "PRX1_ADDENDUM_A1_FRD1_AND_G16_RULE.md"]),
    "decisions/": ("closure_2026_12_08/", ["CARLS_DECISION_2026-12-09b_PRX1_ADOPTED.md"]),
    "FRD1_seal_only/": ("closure_2026_11_19/FRD1_frida_udg_sealed_prediction/", ["SEAL.md"]),
    "HIP1_published_note/": ("closure_2026_12_09/HIP1_hi_test_preregistration_DRAFT/", ["HIP1_record.json", "FREEZE.md"]),
    "acknowledgements/": ("closure_2026_12_09/CLN1_closure_note_DRAFT/", ["DATA_ACKNOWLEDGEMENTS.md"]),
}
KIT = ["README_FOR_READERS.md", "HUDN1_sources.py", "HUDN1_pin.txt", "HUDN1_facts.json", MAC, TEX, "HUDN1_build.py", "HUDN1_audit.py"]
ARCHIVED = KIT + [pre + n for pre, (_, ns) in LANES.items() for n in ns]


def pin(): return json.load(open(os.path.join(HERE, "HUDN1_facts.json")))["pin"]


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
            zi = zipfile.ZipInfo("HUDN1_archive_2026/" + n, date_time=(2026, 12, 9, 0, 0, 0)); zi.external_attr = 0o644 << 16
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
    D = json.load(open("HUDN1_facts.json")); F = D["facts"]
    lines = [f"% HUDN1 facts, read from git at origin {D['pin']} by HUDN1_sources.py. Do not edit by hand.",
             r"\makeatletter", r"\newcommand{\fact}[1]{\@ifundefined{fact@#1}{\errmessage{HUDN1: unknown fact #1}}{\csname fact@#1\endcsname}}"]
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
            open("HUDN1_build.out", "w").write("\n".join(log) + "\n" + r.stdout[-3000:] + r.stderr[-3000:] + "\nBUILD: FAILED\n"); print(r.stderr[-3000:]); sys.exit(1)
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
    open("HUDN1_build.out", "w").write("\n".join(log) + "\n"); print("\n".join(log))
    sys.exit(0 if same else 1)


if __name__ == "__main__":
    main()
