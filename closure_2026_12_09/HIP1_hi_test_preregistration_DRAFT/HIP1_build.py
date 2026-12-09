#!/usr/bin/env python3
"""HIP1 build (DRAFT, NOT PUBLISHED): HIP1_facts.json -> HIP1_facts_macros.tex (every number and word of the note as a
macro \\fact{key}, each with its source path and read rule beside it) and HIP1_targets_table.tex (the frozen subset and
reserves, typeset from the facts) -> the PDF (tectonic, SOURCE_DATE_EPOCH 2026-12-09 00:00 UTC). Builds twice and
compares md5 (reproducibility). Builds the archive twice, its record members read from git at the pin. Writes
HIP1_build.out ending "BUILD: FINAL".

  nice -n 17 python3 -I -B HIP1_build.py      (reads no network; run HIP1_sources.py first)

kappa = 1/2 FITTED, 5.41 FITTED. Footings never pooled. Adopts nothing."""
import hashlib, json, os, re, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT)
TEX = "HIP1_hi_test_note_2026.tex"; PDF = TEX[:-4] + ".pdf"; MAC = "HIP1_facts_macros.tex"; TAB = "HIP1_targets_table.tex"
EPOCH = "1796774400"   # 2026-12-09 00:00:00 UTC
ZIP = "HIP1_archive_2026.zip"; MANI = "HIP1_archive_manifest.json"
# record members: archive prefix -> repository folder, files (read from git at the pin)
LANES = {
    "plan/": (REL + "/plan/", ["hip1_plan.py", "plan_numbers.json", "targets_ranked_97.csv"]),
    "freeze/": (REL + "/", ["FREEZE.md"]),
    "parent_list/": ("deepseek_push/AGENTS_2026_12_09_WAVE8/RHI_MEASURE/", ["targets_105.csv"]),
    "FRZ1_closure_sheet/": ("closure_2026_12_08/FRZ1_record_freeze/", ["CLOSURE_SHEET.md", "FREEZE.md"]),
    "HCR1_joint_corner/": ("closure_2026_12_08/HCR1_hud_joint_corner/", ["HCR1_CRITERIA.md", "RESULT.md", "hcr1.json", "hcr1_table.csv", "hcr1.py"]),
    "SMR1_size_mass_radius/": ("closure_2026_12_09/SMR1_hi_size_mass_radius_g10c/", ["RESULT.md", "RESULT_S.md", "numbers.json", "numbers_S.json", "rows.csv"]),
    "RAW10_raw_hi/": ("closure_2026_12_09/RAW10_g10c_raw_hi/", ["RESULT.md"]),
    "deepseek_g10c/": ("deepseek_push/", ["AGENTS_2026_12_09/G10C_BIAS/REPORT.md", "AGENTS_2026_12_09_WAVE3/G10C_DISP/REPORT.md"]),
    "PRX1_preregistration/": ("closure_2026_12_08/PRX1_open_row_preregistration/", ["PREREG_OPEN_ROWS.md", "PRX1_ADDENDUM_A1_FRD1_AND_G16_RULE.md"]),
    "decisions/": ("closure_2026_12_08/", ["CARLS_DECISION_2026-12-09b_PRX1_ADOPTED.md"]),
    "FRD1_seal_only/": ("closure_2026_11_19/FRD1_frida_udg_sealed_prediction/", ["SEAL.md"]),
}
KIT = ["README_FOR_READERS.md", "HIP1_sources.py", "HIP1_pin.txt", "HIP1_facts.json", MAC, TAB, TEX, "HIP1_build.py", "HIP1_audit.py"]
ARCHIVED = KIT + [pre + n for pre, (_, ns) in LANES.items() for n in ns]


def pin(): return json.load(open(os.path.join(HERE, "HIP1_facts.json")))["pin"]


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
            zi = zipfile.ZipInfo("HIP1_archive_2026/" + n, date_time=(2026, 12, 9, 0, 0, 0)); zi.external_attr = 0o644 << 16
            zi.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(zi, b)
    json.dump(dict(pin=p, archived=got, sources={n: src_of(n) for n in ARCHIVED},
                   deposit={PDF: sha(open(os.path.join(HERE, PDF), "rb").read()), ZIP: sha(open(os.path.join(HERE, ZIP), "rb").read())},
                   line="kappa = 1/2 FITTED, 5.41 FITTED. Footings never pooled. Adopts nothing."), open(os.path.join(HERE, MANI), "w"), indent=1)


TOK = [("->", r"\ensuremath{\to}"), ("<=", r"\ensuremath{\le}"), (">=", r"\ensuremath{\ge}"), ("+-", r"\ensuremath{\pm}"), ("±", r"\ensuremath{\pm}"),
       ("–", "--"), ("−", "-"), ("<", r"\ensuremath{<}"), (">", r"\ensuremath{>}"), ("|", r"\ensuremath{|}"), ("&", r"\&"), ("%", r"\%"),
       ("$", r"\$"), ("#", r"\#"), ("_", r"\_"), ("{", r"\{"), ("}", r"\}"), ("~", r"\ensuremath{\sim}"), ("^", r"\^{}"), ("\\", r"\textbackslash{}")]
TOKRX = re.compile("|".join(re.escape(a) for a, _ in TOK)); TOKMAP = dict(TOK)


def esc(s):
    s = re.sub(r"\b(\d{4})-(\d\d)-(\d\d)", "\\1\x04\\2\x04\\3", s)                         # dates keep their hyphens
    s = s.replace("+-", "\x05")                                                      # plus-minus before the minus rules
    s = re.sub(r"\^(-?\d+)", lambda m: "\x06" + m.group(1) + "\x07", s)                 # s^-2 -> s^{-2}
    s = re.sub(r"(\d)e-(\d+)", lambda m: m.group(1) + "\x00" + m.group(2) + "\x01", s)   # 1.9e-34 -> 1.9 x 10^-34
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
    if isinstance(v, str) and re.fullmatch(r"\d\.\de\d+", v):          # 2.5e20 -> 2.5 x 10^20
        a, b = v.split("e"); return rf"\ensuremath{{{a}\times10^{{{b}}}}}"
    if isinstance(v, str): return esc(v)
    return str(v)


def sexa(deg, hours):
    v = float(deg) / (15.0 if hours else 1.0); sg = "-" if v < 0 else ("" if hours else "+"); v = abs(v)
    a = int(v); m = int((v - a) * 60); s = ((v - a) * 60 - m) * 60
    if round(s, 1 if hours else 0) >= 60: s = 0; m += 1
    if m >= 60: m = 0; a += 1
    return f"{sg}{a:02d}:{m:02d}:{s:04.1f}" if hours else f"{sg}{a:02d}:{m:02d}:{s:02.0f}"


def num(x, spec):
    t = format(float(x), spec)
    return t.replace("-", r"$-$") if t.startswith("-") else t


def table(F):
    """Typeset the frozen rows; every cell is a value read from the committed CSV at the pin (columns as in HIP1_sources.ROWCOLS)."""
    out = ["% HIP1 targets, typeset by HIP1_build.py from HIP1_facts.json (rows_subset, rows_reserve). Do not edit by hand."]
    def rows(key):
        L = []
        for r in F[key]["value"]:
            rank, agc, q, fac, D, lm, th, bk, S, W, i, sd, b, ba, lc, ra, dec = r
            L.append(" & ".join([rank, agc, sexa(ra, True), sexa(dec, False), "Q" + q, fac.replace("-C", "~C"), num(D, ".0f"),
                                 num(lm, ".2f"), num(th, ".0f"), num(bk, ".1f"), num(S, ".2f"), num(W, ".0f"), num(i, ".0f"),
                                 num(b, "+.2f"), num(ba, "+.2f"), num(lc, "+.2f"), num(sd, ".2f")]) + r" \\")
        return L
    head = (r"rank & AGC & RA (J2000) & Dec (J2000) & quart. & facility & $D$ & $\log M_{\rm HI}$ & $\theta_{\rm HI}$ & beams & "
            r"$S_{\rm HI}$ & $W_{50}$ & $i_{\rm opt}$ & $D_B$ can & $D_B$ alt & $D_{\Lambda}$ & $\sigma_D$ \\")
    units = r" & & h:m:s & d:m:s & & & Mpc & M$_\odot$ & arcsec & & Jy\,km/s & km/s & deg & dex & dex & dex & dex \\"
    out += [r"\begin{table*}", r"\centering\scriptsize\setlength{\tabcolsep}{3pt}", r"\resizebox{\textwidth}{!}{%", r"\begin{tabular}{rlllllrrrrrrrrrrr}", r"\hline", head, units, r"\hline",
            r"\multicolumn{17}{l}{\emph{The frozen subset (" + str(len(F["rows_subset"]["value"])) + r" targets)}} \\"]
    out += rows("rows_subset")
    out += [r"\hline", r"\multicolumn{17}{l}{\emph{Reserves (" + str(F["res_per_q"]["value"]) + r" per quartile; a substitute comes from its target's quartile)}} \\"]
    out += rows("rows_reserve")
    out += [r"\hline", r"\end{tabular}}", r"\caption{\TABCAPTION}", r"\label{tab:targets}", r"\end{table*}"]
    return "\n".join(out) + "\n"


def main():
    os.chdir(HERE); log = []
    D = json.load(open("HIP1_facts.json")); F = D["facts"]
    lines = [f"% HIP1 facts, read from git at origin {D['pin']} by HIP1_sources.py. Do not edit by hand.",
             r"\makeatletter", r"\newcommand{\fact}[1]{\@ifundefined{fact@#1}{\errmessage{HIP1: unknown fact #1}}{\csname fact@#1\endcsname}}"]
    for k in sorted(F):
        if isinstance(F[k]["value"], list): continue          # the target rows are typeset into HIP1_targets_table.tex
        lines.append(f"\\expandafter\\def\\csname fact@{k}\\endcsname{{{fmt(k, F)}}}  % {F[k]['source']}")
    lines += [r"\makeatother", f"\\newcommand{{\\factpin}}{{{D['pin']}}}"]
    open(MAC, "w").write("\n".join(lines) + "\n")
    log.append(f"macros: {len(F)} facts at pin {D['pin']}")
    open(TAB, "w").write(table(F)); log.append(f"table: {len(F['rows_subset']['value'])} targets, {len(F['rows_reserve']['value'])} reserves")
    env = dict(os.environ, SOURCE_DATE_EPOCH=EPOCH, FORCE_SOURCE_DATE="1")
    md5 = []
    for i in (1, 2):
        if os.path.exists(PDF): os.remove(PDF)
        r = subprocess.run(["tectonic", "-X", "compile", "--keep-logs", TEX], env=env, capture_output=True, text=True)
        if r.returncode:
            open("HIP1_build.out", "w").write("\n".join(log) + "\n" + r.stdout[-3000:] + r.stderr[-3000:] + "\nBUILD: FAILED\n"); print(r.stderr[-3000:]); sys.exit(1)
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
    open("HIP1_build.out", "w").write("\n".join(log) + "\n"); print("\n".join(log))
    sys.exit(0 if same else 1)


if __name__ == "__main__":
    main()
