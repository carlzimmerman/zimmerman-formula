#!/usr/bin/env python3
"""SBN1 build (DRAFT, NOT PUBLISHED): SBN1_facts.json -> SBN1_facts_macros.tex (every number and quoted word of the note as
a macro, each with its fact key, source path:line and origin commit beside it) -> the PDF (tectonic, SOURCE_DATE_EPOCH
2026-12-07 00:00 UTC) -> SBN1_archive_2026.zip (fixed member order and dates) and SBN1_archive_manifest.json (sha256).
Writes SBN1_build.out, which ends "BUILD: FINAL" and prints the PDF's and archive's md5.

  nice -n 17 python3 -I -B SBN1_build.py        (from this folder or anywhere; reads no network)

Run SBN1_sources.py first (it writes SBN1_facts.json from git). The note is not published by anything here.
Copied from closure_2026_12_06/EQN1_one_postulate_and_the_32pi_DRAFT/EQN1_build.py (names, macros and archive list changed).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import hashlib, json, os, re, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
TEX = "SBN1_smooth_screen_note_2026.tex"; PDF = TEX[:-4] + ".pdf"
ZIP = "SBN1_archive_2026.zip"; MANI = "SBN1_archive_manifest.json"; MAC = "SBN1_facts_macros.tex"
EPOCH = "1796601600"   # 2026-12-07 00:00:00 UTC
LANE_FILES = ["FROZEN_CRITERIA.md", "DEPARTURE_D1.md", "DEPARTURE_D2_POST_RESULT.md", "RESULT.md", "sbc1.py", "sbc1.out", "sbc1.json",
              "sbc1_run1.out", "sbc1_MUTATE.out", "sbc1_MUTATE.json", "SBC1.lean", "SBC1_MUTATE.lean", "SBC1_lean.out", "SBC1_MUTATE_lean.out"]
LANE_DIR = os.path.join(HERE, "..", "SBC1_smooth_convex_screen")
ARCHIVED = ["README_FOR_READERS.md", "SBN1_sources.py", "SBN1_facts.json", MAC, TEX, "SBN1_build.py", "SBN1_audit.py"] + \
           ["SBC1_lane/" + n for n in LANE_FILES]


def path_of(n):
    return os.path.join(LANE_DIR, n.split("/", 1)[1]) if n.startswith("SBC1_lane/") else os.path.join(HERE, n)


def sci(x, d):
    """x in TeX scientific notation with d digits after the point: 1.65\\times10^{-34}."""
    m, e = f"{float(x):.{d}e}".split("e")
    return f"\\ensuremath{{{m}\\times10^{{{int(e)}}}}}"


def fix(x, d): return f"{float(x):.{d}f}"


def frac(s):
    """'-3841/9826' -> TeX fraction in math."""
    s = str(s); neg = s.startswith("-"); s = s.lstrip("-")
    if "/" in s:
        a, b = s.split("/"); return f"\\ensuremath{{{'-' if neg else ''}{a}/{b}}}"
    return f"\\ensuremath{{{'-' if neg else ''}{s}}}"


def tex_text(s):
    """A quoted string as TeX text (the record's unicode and markdown as TeX)."""
    s = str(s).replace("**", "").replace("$c_T=c$", "c_T = c")
    rep = {"\\": r"\textbackslash{}", "&": r"\&", "%": r"\%", "_": r"\_", "#": r"\#", "$": r"\$", "^": r"\^{}",
           "~": r"\textasciitilde{}", "Λ": r"$\Lambda$", "²": r"$^2$", "″": r"$''$", "≈": r"$\approx$", "–": "--", "π": r"$\pi$",
           "κ": r"$\kappa$", "ρ": r"$\rho$", "<": r"$<$", ">": r"$>$", "γ": r"$\gamma$"}
    return "".join(rep.get(ch, ch) for ch in s).replace(r"c\_T", "$c_T$").replace(r"c\_G", "$c_G$")


def num_in(s, d):
    """The first number in a quoted string, in TeX scientific notation."""
    return sci(float(re.search(r"\d+(?:\.\d+)?e-?\d+", s).group(0)), d)


# macro name, fact key, formatter
MACROS = [
    ("bRatioCan", "b_ratio_can", lambda v: sci(v, 2)), ("bRatioAlt", "b_ratio_alt", lambda v: sci(v, 2)),
    ("cTwoHalf", "c2_half", frac), ("cTwoOne", "c2_one", frac), ("cTwoTwo", "c2_two", frac),
    ("wOneA", "w1a", tex_text), ("wOneB", "w1b", tex_text), ("wOneC", "w1c", tex_text), ("oneCexp", "w1c_exp", frac),
    ("rateBoneCan", "rate_b1_can", lambda v: fix(v, 2)), ("rateBoneAlt", "rate_b1_alt", lambda v: fix(v, 2)),
    ("rateBtwoCan", "rate_b2_can", lambda v: sci(v, 2)), ("rateBtwoAlt", "rate_b2_alt", lambda v: sci(v, 2)),
    ("dvCan", "dv_can", lambda v: sci(v, 1)), ("dvAlt", "dv_alt", lambda v: sci(v, 1)), ("wTwo", "w2", tex_text),
    ("wThree", "w3", tex_text), ("wFour", "w4", tex_text),
    ("qminCan", "qmin_can", lambda v: sci(v, 2)), ("qminAlt", "qmin_alt", lambda v: sci(v, 2)),
    ("epsCan", "eps_can", lambda v: sci(v, 1)), ("epsAlt", "eps_alt", lambda v: sci(v, 1)),
    ("qtwoBoneCan", "q2b1_can", lambda v: sci(v, 2)), ("qtwoBoneAlt", "q2b1_alt", lambda v: sci(v, 2)),
    ("rstarCan", "rstar_can", lambda v: fix(v, 2)), ("rstarAlt", "rstar_alt", lambda v: fix(v, 2)),
    ("rstarRmCan", "rstarrm_can", lambda v: fix(v, 0)), ("rstarRmAlt", "rstarrm_alt", lambda v: fix(v, 0)),
    ("qtwoHiCan", "q2hi_can", lambda v: sci(v, 2)), ("qtwoHiAlt", "q2hi_alt", lambda v: sci(v, 2)),
    ("qtwoLoCan", "q2lo_can", lambda v: sci(v, 2)), ("qtwoLoAlt", "q2lo_alt", lambda v: sci(v, 2)),
    ("passLine", "cassini_line", lambda v: num_in(v, 1)),
    ("marsFrac", "mars", lambda v: fix(v, 3)), ("saturnFrac", "saturn", lambda v: fix(v, 3)),
    ("rhalfCan", "rhalf_can", lambda v: sci(v, 1)), ("qTenBtwo", "q10_b2_can", lambda v: fix(v, 2)),
    ("qRmBtwo", "qrm_b2_can", lambda v: fix(v, 2)),
    ("wFiveBone", "w5_b1", tex_text), ("wFiveBtwo", "w5_b2", tex_text), ("wSixBone", "w6_b1", tex_text), ("wSixBtwo", "w6_b2", tex_text),
    ("nSixBone", "n6_b1", lambda v: f"{v:d}"), ("nSixBtwo", "n6_b2", lambda v: f"{v:d}"), ("nSixRts", "n6_rts1", lambda v: f"{v:d}"),
    ("medSixBtwo", "med6_b2", lambda v: sci(v, 1)), ("cambBtwo", "camb_b2", lambda v: sci(v, 1)), ("cambBtwoQ", "camb_b2_q", lambda v: fix(v, 2)),
    ("wSixFrozen", "d3_word", lambda v: tex_text(re.search(r"\*\*(.+?)\*\*", v).group(1))),
    ("finalBone", "final_b1", tex_text), ("finalBtwo", "final_b2", tex_text),
    ("critHash", "crit_hash", tex_text),
    ("qXthreeSmooth", "x3_smooth", tex_text), ("qXthreeAny", "x3_any", tex_text), ("qXthreeLobes", "x3_lobes", tex_text),
    ("qAConeSided", "ac21_onesided", tex_text), ("qRtsBlend", "rts1_blend", tex_text), ("qRtsGfour", "rts1_g4", tex_text),
    ("qCanOne", "can1_word", lambda v: tex_text(v.replace("## FINAL WORD: ", ""))),
    ("qCanTwo", "can2_word", lambda v: tex_text(v.replace("## FINAL WORD: ", ""))),
    ("qNlwOne", "nlw1_word", lambda v: tex_text(v.replace("## FINAL WORD: ", ""))),
    ("qFqOne", "fq1_word", lambda v: tex_text(v.replace("## FINAL WORD: ", ""))),
    ("qCqQtwo", "cq2x1_q2", lambda v: sci(v, 3)),
    ("qByHand", "byhand_1b", tex_text), ("qDthreeCause", "d3_cause", tex_text), ("qCg", "sbc1_cg", tex_text),
    ("leanOk", "lean_ok", tex_text), ("leanMut", "lean_mut", tex_text),
    ("eqnDOI", "eqn1_doi", tex_text), ("eqnTitle", "eqn1_title", tex_text),
    ("araDOI", "ara2_doi", tex_text), ("araTitle", "ara2_title", tex_text),
    ("clsDOI", "cls1_doi", tex_text), ("clsTitle", "cls1_title", tex_text),
    ("authorName", "creator", tex_text), ("affil", "affil", tex_text),
]


def macro_value(F, key):
    d = F["read"][key]
    return d["value"], d["source"], F["pin"]


def write_macros(F):
    lines = ["% SBN1 facts as macros (generated by SBN1_build.py from SBN1_facts.json; do not edit by hand).",
             f"% Every value: git show {F['pin']}:<path>, at the line or JSON path given.",
             "% kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing."]
    for name, key, fmt in MACROS:
        v, src, pin = macro_value(F, key)
        lines.append(f"\\newcommand{{\\{name}}}{{{fmt(v)}}} % {key} | {src} | origin {pin[:10]}")
    open(os.path.join(HERE, MAC), "w").write("\n".join(lines) + "\n")
    return len(MACROS)


def md5(p): return hashlib.md5(open(p, "rb").read()).hexdigest()
def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()


def build_zip():
    zp = os.path.join(HERE, ZIP)
    with zipfile.ZipFile(zp, "w", zipfile.ZIP_DEFLATED) as z:
        for n in ARCHIVED:
            zi = zipfile.ZipInfo("SBN1_archive_2026/" + n, date_time=(2026, 12, 7, 0, 0, 0)); zi.external_attr = 0o644 << 16
            zi.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(zi, open(path_of(n), "rb").read())
    mani = dict(archived={n: sha(path_of(n)) for n in ARCHIVED},
                deposit={PDF: sha(os.path.join(HERE, PDF)), ZIP: sha(zp)},
                line="kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
    json.dump(mani, open(os.path.join(HERE, MANI), "w"), indent=1)


def main():
    out = ["SBN1 build (DRAFT, NOT PUBLISHED)"]
    F = json.load(open(os.path.join(HERE, "SBN1_facts.json")))
    out.append(f"facts pinned at origin {F['pin']}; {len(F['read'])} read")
    out.append(f"macros written: {write_macros(F)}")
    env = dict(os.environ, SOURCE_DATE_EPOCH=EPOCH)
    r = subprocess.run(["tectonic", "--keep-logs", "--chatter", "minimal", TEX], cwd=HERE, env=env, capture_output=True, text=True)
    log = (r.stdout + r.stderr).strip()
    if r.returncode:
        out.append("tectonic FAILED:\n" + log); print("\n".join(out)); open(os.path.join(HERE, "SBN1_build.out"), "w").write("\n".join(out) + "\n"); sys.exit(1)
    for ext in (".log", ".aux", ".out"):
        p = os.path.join(HERE, TEX[:-4] + ext)
        if os.path.exists(p): os.remove(p)
    pi = subprocess.run(["pdfinfo", PDF], cwd=HERE, capture_output=True, text=True).stdout
    pages = re.search(r"Pages:\s+(\d+)", pi)
    out.append(f"tectonic exit 0; warnings: {len([l for l in log.splitlines() if 'warning' in l.lower()])}; pages {pages.group(1) if pages else '?'}")
    build_zip()
    out.append(f"archive members: {len(ARCHIVED)}")
    out += [f"md5 {PDF} {md5(os.path.join(HERE, PDF))}", f"md5 {ZIP} {md5(os.path.join(HERE, ZIP))}", "BUILD: FINAL"]
    print("\n".join(out)); open(os.path.join(HERE, "SBN1_build.out"), "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
