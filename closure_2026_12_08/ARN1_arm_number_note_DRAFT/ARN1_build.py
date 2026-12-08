#!/usr/bin/env python3
"""ARN1 build (DRAFT, NOT PUBLISHED): ARN1_facts.json -> ARN1_facts_macros.tex (every number and word of the note as a
macro \\fact{key}, each with its source path and json path beside it) -> the PDF (tectonic, SOURCE_DATE_EPOCH
2026-12-08 00:00 UTC). Builds twice and compares md5 (reproducibility). Writes ARN1_build.out ending "BUILD: FINAL".

  nice -n 17 python3 -I -B ARN1_build.py      (reads no network; run ARN1_sources.py first)

kappa = 1/2 FITTED. Footings never pooled. Adopts nothing."""
import hashlib, json, os, shutil, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
TEX = "ARN1_arm_number_note_2026.tex"; PDF = TEX[:-4] + ".pdf"; MAC = "ARN1_facts_macros.tex"
EPOCH = "1796688000"   # 2026-12-08 00:00:00 UTC
ZIP = "ARN1_archive_2026.zip"; MANI = "ARN1_archive_manifest.json"
LANES = {"ARM1_lane/": "../ARM1_spiral_arm_number/", "ARM2_lane/": "../ARM2_counted_arms_savchenko/",
         "ARM3_lane/": "../ARM3_phangs_power_forecast/", "data_savchenko2020/": "../../real_research/data/savchenko2020/",
         "data_phangs/": "../../real_research/data/phangs_arm3/"}
LANE_FILES = {
    "ARM1_lane/": ["ARM1_CRITERIA.md", "RESULT.md", "arm1.py", "arm1.json", "arm1.out", "run_arm1.txt", "arm1_MUTATE.json", "arm1_MUTATE.out",
                   "run_arm1_MUTATE.txt", "ARM1.lean", "ARM1_MUTATE.lean"],
    "ARM2_lane/": ["ARM2_CRITERIA.md", "RESULT.md", "arm2.py", "arm2.json", "arm2.out", "run_arm2.txt", "arm2_MUTATE.json", "arm2_MUTATE.out",
                   "run_arm2_MUTATE.txt", "ARM2.lean", "ARM2_MUTATE.lean"],
    "ARM3_lane/": ["ARM3_CRITERIA.md", "RESULT.md", "arm3.py", "arm3.json", "arm3.out", "run_arm3.txt", "arm3_MUTATE.json", "arm3_MUTATE.out",
                   "run_arm3_MUTATE.txt", "ARM3.lean", "ARM3_MUTATE.lean"],
    "data_savchenko2020/": ["savchenko2020_table1.tsv", "savchenko2020_table2.tsv"],
    "data_phangs/": ["leroy2021_galaxies.tsv", "lang2020_table1.tsv", "lang2020_tabled1.tsv"]}
ARCHIVED = ["README_FOR_READERS.md", "ARN1_sources.py", "ARN1_pin.txt", "ARN1_facts.json", MAC, TEX, "ARN1_build.py", "ARN1_audit.py"] + \
           [pre + n for pre, ns in LANE_FILES.items() for n in ns]


def path_of(n):
    for pre, d in LANES.items():
        if n.startswith(pre): return os.path.join(HERE, d, n[len(pre):])
    return os.path.join(HERE, n)


def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()


def build_zip():
    with zipfile.ZipFile(os.path.join(HERE, ZIP), "w", zipfile.ZIP_DEFLATED) as z:
        for n in ARCHIVED:
            zi = zipfile.ZipInfo("ARN1_archive_2026/" + n, date_time=(2026, 12, 8, 0, 0, 0)); zi.external_attr = 0o644 << 16
            zi.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(zi, open(path_of(n), "rb").read())
    json.dump(dict(archived={n: sha(path_of(n)) for n in ARCHIVED}, deposit={PDF: sha(os.path.join(HERE, PDF)), ZIP: sha(os.path.join(HERE, ZIP))},
                   line="kappa = 1/2 FITTED. Footings never pooled. Adopts nothing."), open(os.path.join(HERE, MANI), "w"), indent=1)

FMT = {  # key prefix -> python format; first match wins
    "a1_P_": "pct1", "a1_mH": ".2f", "a1_mL": ".2f", "a1_medlog": "+.2f",
    "a2_K2": "+.2f", "a2_sigma_s": ".2f", "a2_corr": "+.2f", "a2_beta": "+.2f", "a2_s": "+.2f", "a2_resid": ".2f",
    "a3_ss": ".2f", "a3_corr": "+.2f", "a3_bm": ".2f", "a3_sdb": ".3f", "a3_K3": "+.2f",
    "c_sig": ".2f", "c_p1": "pct1", "c_ss": ".2f", "c_d1": ".2f",
}


def fmt(k, v):
    if isinstance(v, str):
        return v.replace("&", r"\&").replace("_", r"\_")
    if isinstance(v, int) and not isinstance(v, bool):
        return str(v)
    for p, f in FMT.items():
        if k.startswith(p):
            if f == "pct1": return f"{100 * v:.1f}\\,\\%"
            s = format(v, f); return s.replace("-", "$-$") if s.startswith("-") else s
    return f"{v:g}"


def main():
    os.chdir(HERE); log = []
    D = json.load(open("ARN1_facts.json")); F = D["facts"]
    lines = [f"% ARN1 facts, read from git at origin {D['pin']} by ARN1_sources.py. Do not edit by hand.",
             r"\makeatletter", r"\newcommand{\fact}[1]{\@ifundefined{fact@#1}{\errmessage{ARN1: unknown fact #1}}{\csname fact@#1\endcsname}}"]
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
            open("ARN1_build.out", "w").write("\n".join(log) + "\n" + r.stdout[-3000:] + r.stderr[-3000:] + "\nBUILD: FAILED\n"); sys.exit(1)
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
    open("ARN1_build.out", "w").write("\n".join(log) + "\n"); print("\n".join(log))
    sys.exit(0 if same else 1)


if __name__ == "__main__":
    main()
