#!/usr/bin/env python3
"""EQN1 build (DRAFT, NOT PUBLISHED): EQN1_facts.json -> EQN1_facts_macros.tex (every number and quoted word of the note as
a macro, each with its fact key, source path:line and origin commit beside it) -> the PDF (tectonic, SOURCE_DATE_EPOCH
2026-12-06 00:00 UTC) -> EQN1_archive_2026.zip (fixed member order and dates) and EQN1_archive_manifest.json (sha256).
Writes EQN1_build.out, which ends "BUILD: FINAL" and prints the PDF's and archive's md5.

  nice -n 17 python3 -I -B EQN1_build.py        (from this folder or anywhere; reads no network)

Run EQN1_sources.py first (it writes EQN1_facts.json from git). The note is not published by anything here.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import hashlib, json, math, os, re, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
TEX = "EQN1_one_postulate_and_the_32pi_2026.tex"; PDF = TEX[:-4] + ".pdf"
ZIP = "EQN1_archive_2026.zip"; MANI = "EQN1_archive_manifest.json"; MAC = "EQN1_facts_macros.tex"
EPOCH = "1796515200"   # 2026-12-06 00:00:00 UTC
ARCHIVED = ["README_FOR_READERS.md", "EQN1_reader.py", "EQN1_reader.out", "EQN1_sources.py", "EQN1_facts.json", MAC, TEX,
            "EQN1_build.py", "EQN1_audit.py", "EQN1.lean", "EQN1_MUTATE.lean", "compile.txt", "compile_MUTATE.txt"]


def sci(x, d):
    """x in TeX scientific notation with d significant digits after the point: 9.3603\\times10^{-11}."""
    m, e = f"{x:.{d}e}".split("e")
    return f"\\ensuremath{{{m}\\times10^{{{int(e)}}}}}"


def fix(x, d): return f"{x:.{d}f}"


def tex_text(s):
    """A quoted string as TeX text (the record's unicode as math)."""
    rep = {"\\": r"\textbackslash{}", "&": r"\&", "%": r"\%", "_": r"\_", "#": r"\#", "$": r"\$",
           "Λ": r"$\Lambda$", "²": r"$^2$", "√": r"$\surd$", "π": r"$\pi$", "κ": r"$\kappa$", "ρ": r"$\rho$"}
    return "".join(rep.get(ch, ch) for ch in s)


# macro name, fact key ('r:' read, 'd:' derived), formatter
MACROS = [
    ("cVal", "r:c", lambda v: f"{v:.0f}"), ("GVal", "r:G", lambda v: sci(v, 5)), ("HzeroVal", "r:H0_m_s_Mpc", lambda v: fix(v / 1000, 1)),
    ("OmegaL", "r:Omega_L", lambda v: fix(v, 4)),
    ("rhoCan", "d:rho_can", lambda v: sci(v, 3)), ("rhoAlt", "d:rho_alt", lambda v: sci(v, 3)),
    ("LCan", "d:L_can", lambda v: sci(v, 3)), ("LAlt", "d:L_alt", lambda v: sci(v, 3)),
    ("LCanGly", "d:L_can_Gly", lambda v: fix(v, 1)), ("LAltGly", "d:L_alt_Gly", lambda v: fix(v, 1)),
    ("aCan", "d:a0_can", lambda v: sci(v, 4)), ("aAlt", "d:a0_alt", lambda v: sci(v, 4)),
    ("aCanRec", "r:a0_can_record", lambda v: sci(v, 4)), ("aAltRec", "r:a0_alt_record", lambda v: sci(v, 4)),
    ("LamCan", "d:Lambda_can", lambda v: sci(v, 4)), ("LamAlt", "d:Lambda_alt", lambda v: sci(v, 4)),
    ("ratioFoot", "d:ratio_alt_can", lambda v: fix(v, 3)), ("ratioDex", "d:ratio_dex", lambda v: fix(v, 3)),
    ("halfGapDex", "d:ratio_dex", lambda v: fix(v / 2, 3)), ("halfGapPct", "d:half_gap_pct", lambda v: fix(v, 0)),
    ("vRel", "r:kfp1_k3_v", lambda v: fix(v, 4)), ("vRelCalc", "d:v_over_c_rel", lambda v: fix(v, 4)),
    ("cHratio", "d:two_sqrt_8pi_3", lambda v: fix(v, 2)), ("holdSTwo", "r:hold1_s2", lambda v: fix(v, 2)),
    ("kCanC", "r:cfg493_can", lambda v: fix(v, 3)), ("kCanCe", "r:cfg493_can_err", lambda v: fix(v, 3)),
    ("kAltC", "r:cfg493_alt", lambda v: fix(v, 3)), ("kAltCe", "r:cfg493_alt_err", lambda v: fix(v, 3)),
    ("floorPct", "r:cfg493_floor_pct", lambda v: fix(v, 1)), ("floorDex", "r:cfg493_floor_dex", lambda v: fix(v, 4)),
    ("kapCan", "r:kap1_can_best", lambda v: fix(v, 3)), ("kapCanLo", "r:kap1_can_lo", lambda v: fix(v, 4)),
    ("kapCanHi", "r:kap1_can_hi", lambda v: fix(v, 4)), ("kapAlt", "r:kap1_alt_best", lambda v: fix(v, 4)),
    ("kapAltLo", "r:kap1_alt_lo", lambda v: fix(v, 4)), ("kapAltHi", "r:kap1_alt_hi", lambda v: fix(v, 4)),
    ("wordKDRlimit", "r:kap1_limit", tex_text),
    ("sparcCan", "r:sparc_can", lambda v: fix(v, 4)), ("sparcAlt", "r:sparc_alt", lambda v: fix(v, 4)),
    ("sparcLine", "r:sparc_line", lambda v: fix(v, 4)),
    ("holdCan", "r:hold1_trade_can", lambda v: fix(v, 1)), ("holdAlt", "r:hold1_trade_alt", lambda v: fix(v, 1)),
    ("kCanSigRec", "r:cfg493_sig_can", lambda v: fix(v, 2)), ("kAltSigRec", "r:cfg493_sig_alt", lambda v: fix(v, 2)),
    ("errDex", "r:cfg493_err_dex", lambda v: fix(v, 3)), ("wordCFGverdict", "r:cfg493_verdict", tex_text),
    ("milgromSig", "r:cfg493_milgrom_sig", lambda v: fix(v, 2)),
    ("kernLo", "r:cfg493_kernel_lo", lambda v: fix(v, 2)), ("kernHi", "r:cfg493_kernel_hi", lambda v: fix(v, 2)),
    ("kernKappa", "r:cfg493_kernel_kappa", lambda v: fix(v, 3)),
    ("wordKDRafter", "r:kap1_after", tex_text), ("wordKDRself", "r:kap1_selfbuilt", tex_text), ("wordKDRindep", "r:kap1_notindep", tex_text),
    ("envCanLo", "r:kap1_env_can_lo", lambda v: fix(v, 4)), ("envCanHi", "r:kap1_env_can_hi", lambda v: fix(v, 4)),
    ("envAltLo", "r:kap1_env_alt_lo", lambda v: fix(v, 4)), ("envAltHi", "r:kap1_env_alt_hi", lambda v: fix(v, 4)),
    ("nGates", "r:rts1_total", lambda v: f"{v:.0f}"), ("nPass", "r:rts1_pass_n", lambda v: f"{v:.0f}"), ("nFail", "r:rts1_fail_n", lambda v: f"{v:.0f}"), ("nND", "r:rts1_nd_n", lambda v: f"{v:.0f}"),
    ("nPassFrozen", "r:rts1_frozen_pass", lambda v: f"{v:.0f}"), ("nFailFrozen", "r:rts1_frozen_fail", lambda v: f"{v:.0f}"),
    ("failList", "r:rts1_fail_list", tex_text), ("wordGlobal", "r:rts1_global", tex_text), ("wordGzero", "r:rts1_g0", tex_text),
    ("wordGtwo", "r:rts1_g2", tex_text), ("wordGten", "r:rts1_g10", tex_text), ("wordGeleven", "r:rts1_g11", tex_text),
    ("wordGthirteen", "r:rts1_g13", tex_text), ("wordNoReg", "r:rts1_noreg", tex_text), ("wordFiveFortyOne", "r:rts1_541", tex_text),
    ("wordGtwoFails", "r:g2_fails", tex_text), ("wordSparcPasses", "r:g10_sparc", tex_text), ("wordXray", "r:g10d_xray", tex_text),
    ("wordAZT", "r:azt1_word", tex_text),
    ("kSevenFourLabel", "r:k074", lambda v: tex_text(v[0])), ("kSevenFour", "r:k074", lambda v: v[1]),
    ("kThreeFourSeven", "r:k347", lambda v: v[1]),
    ("kFourEightNineLabel", "r:k489", lambda v: tex_text(v[0])), ("kFourEightNine", "r:k489", lambda v: v[1]),
    ("kFourEightNineWord", "r:k489_word", tex_text), ("kFiveFiveNine", "r:k559", lambda v: v[1]),
    ("milgromAlt", "d:milgrom_kappa_alt", lambda v: fix(v, 3)), ("milgromCan", "d:milgrom_kappa_can", lambda v: fix(v, 3)),
    ("dSradii", "d:dS_radii_2L", lambda v: fix(v, 2)),
    ("wordKFP", "r:kfp1_word", tex_text), ("wordPone", "r:kfp1_p1", tex_text), ("wordSTR", "r:str1_word", tex_text),
    ("wordKVR", "r:kvr1_word", tex_text), ("wordKDL", "r:kdl1_word", tex_text), ("wordOCT", "r:oct1_word", tex_text),
    ("wordHOLD", "r:hold1_word", tex_text), ("wordWB", "r:wb_undecided", tex_text),
    ("wordISO", "r:iso1_rindler", tex_text), ("wordKME", "r:kme1_rindler", lambda v: tex_text(v[0])),
    ("wordKMEf", "r:kme1_rindler", lambda v: tex_text(v[1])),
    ("pasDOI", "r:pas_doi", tex_text), ("pasTitle", "r:pas_title", tex_text),
    ("khsDOI", "r:khs1_doi", tex_text), ("khsTitle", "r:khs1_title", tex_text),
    ("juneDOI", "r:june_doi", tex_text), ("juneTitle", "r:june_title", tex_text),
    ("kThreeTwoTwo", "r:k322", tex_text), ("authorName", "r:khs1_creator", tex_text), ("affil", "r:khs1_affil", tex_text),
]


def macro_value(F, key):
    kind, k = key.split(":", 1)
    if kind == "r":
        return F["read"][k]["value"], F["read"][k]["source"], F["pin"]
    return F["derived"][k], F["read"]["c"]["source"] + "-10 (derived in SI by EQN1_sources.derive() from c, G, Mpc, H0, Omega_L)", F["pin"]


def write_macros(F):
    lines = ["% EQN1 facts as macros (generated by EQN1_build.py from EQN1_facts.json; do not edit by hand).",
             f"% Every read value: git show {F['pin']}:<path>, line as given. Derived values: SI arithmetic from the read constants.",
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
            zi = zipfile.ZipInfo("EQN1_archive_2026/" + n, date_time=(2026, 12, 6, 0, 0, 0)); zi.external_attr = 0o644 << 16
            zi.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(zi, open(os.path.join(HERE, n), "rb").read())
    mani = dict(archived={n: sha(os.path.join(HERE, n)) for n in ARCHIVED},
                deposit={PDF: sha(os.path.join(HERE, PDF)), ZIP: sha(zp)},
                line="kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
    json.dump(mani, open(os.path.join(HERE, MANI), "w"), indent=1)


def main():
    out = ["EQN1 build (DRAFT, NOT PUBLISHED)"]
    F = json.load(open(os.path.join(HERE, "EQN1_facts.json")))
    out.append(f"facts pinned at origin {F['pin']}; {len(F['read'])} read, {len(F['derived'])} derived")
    out.append(f"macros written: {write_macros(F)}")
    env = dict(os.environ, SOURCE_DATE_EPOCH=EPOCH)
    r = subprocess.run(["tectonic", "--keep-logs", "--chatter", "minimal", TEX], cwd=HERE, env=env, capture_output=True, text=True)
    log = (r.stdout + r.stderr).strip()
    if r.returncode:
        out.append("tectonic FAILED:\n" + log); print("\n".join(out)); open(os.path.join(HERE, "EQN1_build.out"), "w").write("\n".join(out) + "\n"); sys.exit(1)
    for ext in (".log", ".aux", ".out"):
        p = os.path.join(HERE, TEX[:-4] + ext)
        if os.path.exists(p): os.remove(p)
    pi = subprocess.run(["pdfinfo", PDF], cwd=HERE, capture_output=True, text=True).stdout
    pages = re.search(r"Pages:\s+(\d+)", pi)
    out.append(f"tectonic exit 0; warnings: {len([l for l in log.splitlines() if 'warning' in l.lower()])}; pages {pages.group(1) if pages else '?'}")
    build_zip()
    out.append(f"archive members: {len(ARCHIVED)}")
    out += [f"md5 {PDF} {md5(os.path.join(HERE, PDF))}", f"md5 {ZIP} {md5(os.path.join(HERE, ZIP))}", "BUILD: FINAL"]
    print("\n".join(out)); open(os.path.join(HERE, "EQN1_build.out"), "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
