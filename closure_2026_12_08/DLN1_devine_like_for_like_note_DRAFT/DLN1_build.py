#!/usr/bin/env python3
"""DLN1 build (DRAFT, NOT PUBLISHED): DLN1_facts.json -> DLN1_facts_macros.tex (every number and word of the note as a
macro \\fact{key}, each with its source path and json path beside it) -> the PDF (tectonic, SOURCE_DATE_EPOCH
2026-12-08 00:00 UTC). Builds twice and compares md5 (reproducibility). Writes DLN1_build.out ending "BUILD: FINAL".

  nice -n 17 python3 -I -B DLN1_build.py      (reads no network; run DLN1_sources.py first)

kappa = 1/2 FITTED. Footings never pooled. Adopts nothing."""
import hashlib, json, os, shutil, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
TEX = "DLN1_devine_like_for_like_note_2026.tex"; PDF = TEX[:-4] + ".pdf"; MAC = "DLN1_facts_macros.tex"
EPOCH = "1796688000"   # 2026-12-08 00:00:00 UTC
ZIP = "DLN1_archive_2026.zip"; MANI = "DLN1_archive_manifest.json"
LANES = {"DLC1_lane/": "../DLC1_devine_catalogue_like_for_like/", "DR4LIT5_scan/": "../DR4LIT5_post_release_scan_day_six/"}
LANE_FILES = {
    "DLC1_lane/": ["FROZEN_CRITERIA.md", "DEPARTURES.md", "RESULT.md", "dlc1.py", "dlc1_mapping.json", "dlc1_build.json", "dlc1_fit.out",
                   "dlc1.json", "dlc1_words.out", "dlc1_MUTATE.json", "dlc1_words_MUTATE.out", "dlc1_k2b.py", "dlc1_k2b.out",
                   "dlc1_K2b_D1_deep_x1p10.json", "dlc1_k2b_MUTATE.out", "dlc1_K2b_MUTATE_x1p00.json", "dlc1_lean.py", "DLC1.lean",
                   "DLC1_MUTATE.lean", "DLC1_lean.out", "DLC1_MUTATE_lean.out"]
                  + ["rows/" + r + ".csv.fit.json" for r in ("K1_ours_all", "D1", "D0", "D3", "D4", "O", "H", "U", "U30_ours_vt_lt_3",
                                                              "K2_D1_v_x1p10", "K2b_D1_deep_x1p10", "K2b_MUTATE_x1p00")],
    "DR4LIT5_scan/": ["SCAN.md"]}
ARCHIVED = ["README_FOR_READERS.md", "DLN1_sources.py", "DLN1_pin.txt", "DLN1_facts.json", MAC, TEX, "DLN1_build.py", "DLN1_audit.py"] + \
           [pre + n for pre, ns in LANE_FILES.items() for n in ns]


def path_of(n):
    for pre, d in LANES.items():
        if n.startswith(pre): return os.path.join(HERE, d, n[len(pre):])
    return os.path.join(HERE, n)


def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()


def build_zip():
    with zipfile.ZipFile(os.path.join(HERE, ZIP), "w", zipfile.ZIP_DEFLATED) as z:
        for n in ARCHIVED:
            zi = zipfile.ZipInfo("DLN1_archive_2026/" + n, date_time=(2026, 12, 8, 0, 0, 0)); zi.external_attr = 0o644 << 16
            zi.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(zi, open(path_of(n), "rb").read())
    json.dump(dict(archived={n: sha(path_of(n)) for n in ARCHIVED}, deposit={PDF: sha(os.path.join(HERE, PDF)), ZIP: sha(os.path.join(HERE, ZIP))},
                   line="kappa = 1/2 FITTED. Footings never pooled. Adopts nothing."), open(os.path.join(HERE, MANI), "w"), indent=1)

FMT = {  # key suffix/prefix rules applied in fmt()
}


def fmt(k, v):
    if isinstance(v, str) and k.endswith("_sha"):
        return v[:16] + r"\ldots"
    if isinstance(v, str):
        return v.replace("&", r"\&").replace("_", r"\_").replace("<", r"\ensuremath{<}").replace("+-", r"\ensuremath{\pm}")
    if isinstance(v, int) and not isinstance(v, bool):
        return f"{v:,}".replace(",", "{,}") if v >= 10000 else str(v)
    if k.startswith("K3_median"): return f"{100 * v:.3f}\\,\\%"
    if k.startswith(("zref", "znewt")): return f"{v:.1f}"
    if k.endswith(("_g", "_s")): return f"{v:.4f}"
    return f"{v:g}"


def main():
    os.chdir(HERE); log = []
    D = json.load(open("DLN1_facts.json")); F = D["facts"]
    lines = [f"% DLN1 facts, read from git at origin {D['pin']} by DLN1_sources.py. Do not edit by hand.",
             r"\makeatletter", r"\newcommand{\fact}[1]{\@ifundefined{fact@#1}{\errmessage{DLN1: unknown fact #1}}{\csname fact@#1\endcsname}}"]
    for k in sorted(F):
        lines.append(f"\\expandafter\\def\\csname fact@{k}\\endcsname{{{fmt(k, F[k]['value'])}}}  % {F[k]['source']} {F[k]['json_path']}")
    lines += [r"\makeatother", f"\\newcommand{{\\factpin}}{{{D['pin']}}}"]
    open(MAC, "w").write("\n".join(lines) + "\n")
    log.append(f"macros: {len(F)} facts at pin {D['pin']}")
    env = dict(os.environ, SOURCE_DATE_EPOCH=EPOCH, FORCE_SOURCE_DATE="1")
    md5 = []
    for i in (1, 2):
        if os.path.exists(PDF): os.remove(PDF)
        r = subprocess.run(["tectonic", "-X", "compile", "--keep-logs", TEX], env=env, capture_output=True, text=True)
        if r.returncode:
            open("DLN1_build.out", "w").write("\n".join(log) + "\n" + r.stdout[-3000:] + r.stderr[-3000:] + "\nBUILD: FAILED\n"); sys.exit(1)
        md5.append(hashlib.md5(open(PDF, "rb").read()).hexdigest())
        warn = [l for l in open(TEX[:-4] + ".log", errors="ignore") if "Warning" in l or "Overfull" in l]
        log.append(f"build {i}: md5 {md5[-1]}; warnings {len(warn)}" + ("".join("\n  " + w.strip() for w in warn[:12])))
    same = md5[0] == md5[1]
    log.append(f"reproducible: {same}")
    for ext in (".log",):
        p = os.path.join(HERE, TEX[:-4] + ext)
        if os.path.exists(p): os.remove(p)
    build_zip(); z1 = hashlib.md5(open(ZIP, "rb").read()).hexdigest(); build_zip(); z2 = hashlib.md5(open(ZIP, "rb").read()).hexdigest()
    same &= z1 == z2
    log.append(f"archive members: {len(ARCHIVED)}; archive reproducible: {z1 == z2}")
    log += [f"md5 {PDF} {md5[-1]}", f"md5 {ZIP} {z2}"]
    log.append("BUILD: FINAL" if same else "BUILD: NOT REPRODUCIBLE")
    open("DLN1_build.out", "w").write("\n".join(log) + "\n"); print("\n".join(log))
    sys.exit(0 if same else 1)


if __name__ == "__main__":
    main()
