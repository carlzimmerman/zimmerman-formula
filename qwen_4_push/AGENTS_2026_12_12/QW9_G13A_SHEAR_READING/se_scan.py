#!/usr/bin/env python3
"""QW9_G13A_SHEAR_READING, script 1: the frozen whole-record scan (FROZEN_CRITERIA.md section 3).

Reads only. Walks the frozen roots with the frozen file filter and the frozen token sets, and writes
  <prefix>.json  (machine-readable: counts, hit lists, data-file inventory, tool and config hashes)
  <prefix>.out   (the same, printed)

No number about G13a is produced here: this script only says WHERE the record talks about shear, the
h cells and the row. The graded artifacts are se_candidates (the admissibility table) and se_label
(the registered label).

Token sets and roots are hard-frozen in FROZEN_CRITERIA.md section 3 and repeated here verbatim.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))          # lane is 3 levels below root

ROOT_PREFIXES = ("closure_", "cw_lanes_", "astra_", "qwen_4_push",
                 "rebuild_2026_10_22", "particle_path_a", "covariant_push_",
                 "compatibility_matrix_")
EXT = (".md", ".py", ".out", ".json", ".txt", ".lean", ".log", ".csv", ".sh", ".yml", ".yaml")
SKIP_DIRS = {".git", "node_modules", "build", ".lake", "raw", "__pycache__", "as4_scratch"}
MAX_BYTES = 4_000_000

TOKENS = {
    "A_row": ["G-OUT-M3", "G13a", "row 20", "outer shear", "outer cluster shear",
              "tangential shear", "DeltaSigma", "Delta Sigma", "excess surface density", "ESD"],
    "B_survey": ["KiDS-1000", "KiDS-Legacy", "Legacy", "HSC", "DES Y3", "DES Y6", "DES-Y3",
                 "Euclid", "Planck", "ACT"],
    "C_cells": ["h0672", "h0686", "0.672", "0.686"],
    "D_cov": ["covariance", "jackknife", "bootstrap"],
}
# printed navigation subset only (not a graded filter): specific ways a survey can be named as the
# owner of a measured cluster-shear profile
SURVEY_PHRASES = ["HSC-Y3", "HSC-SSP", "HSC shear", "HSC-SSP S19A", "DES Y3", "DES Y6", "DES-Y3",
                  "Euclid", "KiDS-Legacy", "PSZ2", "ACT DR5", "ACT x HSC"]
DATA_HINTS = ("shear", "esd", "stack", "cluster", "kids", "legacy", "hsc", "des", "euclid",
              "lensing", "erass1")
DATA_EXT = (".fits", ".npz", ".csv", ".npy")


def roots():
    out = []
    for d in sorted(os.listdir(REPO)):
        if os.path.isdir(os.path.join(REPO, d)) and d.startswith(ROOT_PREFIXES):
            out.append(d)
    return out


def config():
    return {"roots": roots(), "ext": list(EXT), "skip_dirs": sorted(SKIP_DIRS),
            "max_bytes": MAX_BYTES, "tokens": TOKENS}


def config_sha256(cfg):
    return hashlib.sha256(json.dumps(cfg, sort_keys=True).encode()).hexdigest()


def rg_version():
    rg = shutil.which("rg")
    if not rg:
        return None
    p = subprocess.run([rg, "--version"], capture_output=True, text=True)
    return p.stdout.splitlines()[0].strip() if p.returncode == 0 else None


def _rg_base(patterns_file):
    rg = shutil.which("rg")
    cmd = [rg, "--no-messages", "--no-heading"]
    for e in EXT:
        cmd += ["-g", "*" + e]
    for s in SKIP_DIRS:
        cmd += ["--glob", "!**/" + s + "/**"]
    return cmd, patterns_file


def rg_counts(cfg):
    rg = shutil.which("rg")
    if not rg:
        return None
    scratch = os.path.join(HERE, "_scratch")
    os.makedirs(scratch, exist_ok=True)
    out = {}
    for g, toks in cfg["tokens"].items():
        patfile = os.path.join(scratch, "pats_%s.txt" % g)
        with open(patfile, "w") as f:
            f.write("\n".join(toks) + "\n")
        cmd, _ = _rg_base(patfile)
        cmd = cmd[:1] + ["-c", "-F", "-f", patfile] + cmd[1:] + \
            [os.path.join(REPO, r) for r in cfg["roots"]]
        p = subprocess.run(cmd, capture_output=True, text=True)
        d = {}
        for line in p.stdout.splitlines():
            if ":" not in line:
                continue
            path, _, cnt = line.rpartition(":")
            try:
                n = int(cnt)
            except ValueError:
                continue
            d[os.path.relpath(path, REPO)] = n
        out[g] = d
    return out


def py_counts(cfg):
    out = {}
    for g, toks in cfg["tokens"].items():
        pats = [t.encode() for t in toks]
        d = {}
        for r in cfg["roots"]:
            for dp, dns, fns in os.walk(os.path.join(REPO, r)):
                dns[:] = sorted(x for x in dns if x not in SKIP_DIRS)
                for fn in sorted(fns):
                    if not fn.lower().endswith(EXT):
                        continue
                    p = os.path.join(dp, fn)
                    try:
                        if os.path.getsize(p) > MAX_BYTES:
                            continue
                        b = open(p, "rb").read()
                    except OSError:
                        continue
                    n = sum(1 for q in pats if q in b)
                    if n:
                        d[os.path.relpath(p, REPO)] = n
        out[g] = d
    return out


def rg_files(patterns, cfg):
    """sorted repo-relative file list containing any of `patterns` (literal)."""
    rg = shutil.which("rg")
    if not rg:
        pats = [x.encode() for x in patterns]
        hits = set()
        for r in cfg["roots"]:
            for dp, dns, fns in os.walk(os.path.join(REPO, r)):
                dns[:] = sorted(x for x in dns if x not in SKIP_DIRS)
                for fn in sorted(fns):
                    if not fn.lower().endswith(EXT):
                        continue
                    p = os.path.join(dp, fn)
                    try:
                        if os.path.getsize(p) > MAX_BYTES:
                            continue
                        b = open(p, "rb").read()
                    except OSError:
                        continue
                    if any(q in b for q in pats):
                        hits.add(os.path.relpath(p, REPO))
        return sorted(hits)
    scratch = os.path.join(HERE, "_scratch")
    os.makedirs(scratch, exist_ok=True)
    patfile = os.path.join(scratch, "pats_list.txt")
    with open(patfile, "w") as f:
        f.write("\n".join(patterns) + "\n")
    cmd, _ = _rg_base(patfile)
    cmd = cmd[:1] + ["-l", "-F", "-f", patfile] + cmd[1:] + \
        [os.path.join(REPO, r) for r in cfg["roots"]]
    p = subprocess.run(cmd, capture_output=True, text=True)
    return sorted(os.path.relpath(x, REPO) for x in p.stdout.splitlines() if x.strip())


def data_files(cfg):
    have = []
    for r in cfg["roots"]:
        for dp, dns, fns in os.walk(os.path.join(REPO, r)):
            dns[:] = sorted(d for d in dns if d not in SKIP_DIRS)
            for fn in sorted(fns):
                if not fn.lower().endswith(DATA_EXT):
                    continue
                low = fn.lower()
                if not any(h in low for h in DATA_HINTS):
                    continue
                p = os.path.join(dp, fn)
                try:
                    sz = os.path.getsize(p)
                except OSError:
                    sz = None
                have.append({"path": os.path.relpath(p, REPO), "bytes": sz})
    lr = os.path.join("real_research", "data", "lensing_rar")
    cat = []
    if os.path.isdir(os.path.join(REPO, lr)):
        for fn in sorted(os.listdir(os.path.join(REPO, lr))):
            p = os.path.join(REPO, lr, fn)
            if os.path.isfile(p):
                cat.append({"name": fn, "bytes": os.path.getsize(p)})
            elif os.path.isdir(p):
                for fn2 in sorted(os.listdir(p)):
                    p2 = os.path.join(p, fn2)
                    cat.append({"name": os.path.join(lr, fn2),
                                "bytes": os.path.getsize(p2) if os.path.isfile(p2) else None})
    return have, cat


def main():
    prefix = "se_scan"
    if "--out-prefix" in sys.argv:
        prefix = sys.argv[sys.argv.index("--out-prefix") + 1]
    t0 = time.time()
    cfg = config()
    ver = rg_version()
    cnt = rg_counts(cfg) if ver else py_counts(cfg)
    A, B, C = cnt["A_row"], cnt["B_survey"], cnt["C_cells"]
    tri = sorted(set(A) & set(B) & set(C))
    gfiles = rg_files(["G-OUT-M3"], cfg)
    nav = sorted(set(rg_files(SURVEY_PHRASES, cfg)) & set(gfiles))
    df, cat = data_files(cfg)
    payload = {
        "started_unix": t0,
        "finished_unix": time.time(),
        "tool": ver or "python-fallback",
        "config_sha256": config_sha256(cfg),
        "config": {"roots": cfg["roots"], "file_types": cfg["ext"], "max_bytes": MAX_BYTES,
                   "skip_dirs": cfg["skip_dirs"], "tokens": cfg["tokens"],
                   "nav_survey_phrases": SURVEY_PHRASES},
        "hit_files": {g: len(cnt[g]) for g in cnt},
        "hit_files_total_union": len(set().union(*[set(v) for v in cnt.values()])),
        "triple_hits_row_survey_cells": tri,
        "triple_hit_count": len(tri),
        "triple_hit_list_sha256": hashlib.sha256(("\n".join(tri) + "\n").encode()).hexdigest(),
        "g_out_m3_files": gfiles,
        "g_out_m3_file_count": len(gfiles),
        "g_out_m3_list_sha256": hashlib.sha256(("\n".join(gfiles) + "\n").encode()).hexdigest(),
        "nav_subset_survey_phrase": nav,
        "nav_subset_count": len(nav),
        "data_files_with_shear_hints": df,
        "lensing_rar_listing": cat,
    }
    with open(os.path.join(HERE, prefix + ".json"), "w") as f:
        json.dump(payload, f, indent=1, sort_keys=True)
    L = []
    L.append("QW9_G13A_SHEAR_READING: frozen whole-record scan (FROZEN_CRITERIA.md section 3)")
    L.append("repo root: . (all paths repo-relative); tool: " + payload["tool"])
    L.append("config sha256: " + payload["config_sha256"])
    L.append("roots scanned: %d (closure_*, cw_lanes_*, astra_*, qwen_4_push, rebuild_2026_10_22," % len(cfg["roots"]))
    L.append("                particle_path_a, covariant_push_*, compatibility_matrix_*)")
    L.append("file types: " + " ".join(EXT) + "; max bytes %d" % MAX_BYTES)
    L.append("files hit, per token group: A_row %d, B_survey %d, C_cells %d, D_cov %d; union %d"
             % (payload["hit_files"]["A_row"], payload["hit_files"]["B_survey"],
                payload["hit_files"]["C_cells"], payload["hit_files"]["D_cov"],
                payload["hit_files_total_union"]))
    L.append("files holding a row token AND a survey token AND a cell token: %d (sha256 %s)"
             % (len(tri), payload["triple_hit_list_sha256"]))
    L.append("files containing 'G-OUT-M3': %d (sha256 %s)"
             % (len(gfiles), payload["g_out_m3_list_sha256"]))
    L.append("")
    L.append("--- navigation subset (printed, not graded): files containing 'G-OUT-M3' AND a specific")
    L.append("    independent-survey phrase (HSC-Y3, HSC-SSP, HSC shear, DES Y3/Y6, Euclid,")
    L.append("    KiDS-Legacy, PSZ2, ACT DR5, ACT x HSC): %d files ---" % len(nav))
    for x in nav:
        L.append("  " + x)
    L.append("")
    L.append("--- shear / lensing data products on disk (frozen data-file filter) ---")
    L.append("data files whose names carry a shear/lensing/cluster hint: %d; the shear catalogues and" % len(df))
    L.append("stacks among them (shear/esd/stack/kids/legacy/hsc/des/euclid in the file name):")
    keyed = [d for d in df if any(h in os.path.basename(d["path"]).lower()
                                  for h in ("shear", "esd", "stack", "kids", "legacy", "hsc",
                                            "des", "euclid"))]
    for d in keyed:
        L.append("  %-84s %s bytes" % (d["path"], d["bytes"]))
    L.append("  (%d files listed; the remaining %d are cluster/gas/lensing-adjacent tables)"
             % (len(keyed), len(df) - len(keyed)))
    L.append("")
    L.append("--- real_research/data/lensing_rar: every survey shear product on disk ---")
    for c in cat:
        if str(c["name"]).lower().endswith((".fits", ".npz", ".csv", ".tar")):
            L.append("  %-62s %s bytes" % (c["name"], c["bytes"]))
    L.append("")
    L.append("No row number is produced by this scan. The graded artifacts are se_candidates")
    L.append("(the admissibility table) and se_label (the registered label).")
    with open(os.path.join(HERE, prefix + ".out"), "w") as f:
        f.write("\n".join(L) + "\n")
    print("\n".join(L))
    return 0


if __name__ == "__main__":
    sys.exit(main())
