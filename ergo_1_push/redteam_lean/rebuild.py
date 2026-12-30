#!/usr/bin/env python3
"""Independent rebuild of the ERGO1 certificate.

Written fresh for the red-team audit; it does not import or reuse
ergo_1_push/lean/build.py.  It compiles the two copied .lean files into a
throw-away directory against the repository Mathlib cache
(fable_independent_2026/lean_2026), captures the full stdout/stderr and the
exit code of each compile, and writes them under capture/.
"""
import json
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
KIT = REPO / "fable_independent_2026" / "lean_2026"
CAP = HERE / "capture"
TMP = HERE / "build_tmp"


def run(cmd, **kw):
    return subprocess.run(cmd, capture_output=True, text=True, **kw)


def main():
    CAP.mkdir(exist_ok=True)
    TMP.mkdir(exist_ok=True)
    for p in TMP.iterdir():
        if p.is_file():
            p.unlink()

    lean = run(["elan", "which", "lean"], cwd=str(KIT), check=True).stdout.strip()
    libs = run(["lake", "env", "printenv", "LEAN_PATH"], cwd=str(KIT), check=True).stdout.strip()
    env = {**os.environ, "LEAN_PATH": os.pathsep.join([str(TMP), libs]),
           "LEAN_NUM_THREADS": "2"}

    log = {"lean": lean, "lean_version": run([lean, "--version"], cwd=str(KIT)).stdout.strip(),
           "kit": str(KIT), "env_lean_path": env["LEAN_PATH"], "compiles": {}}

    def compile_one(src, olean, tag):
        cmd = [lean, "-R", str(HERE), "-o", str(TMP / olean), str(HERE / src)]
        t0 = time.time()
        r = run(cmd, cwd=str(KIT), env=env, timeout=1800)
        dt = round(time.time() - t0, 1)
        text = f"# exit_code={r.returncode}\n# seconds={dt}\n# cmd={' '.join(cmd)}\n\n"
        text += r.stdout + ("\n=== STDERR ===\n" + r.stderr if r.stderr else "")
        (CAP / f"{tag}.out").write_text(text)
        (CAP / f"{tag}.exit").write_text(f"{r.returncode}\n")
        log["compiles"][tag] = {"exit": r.returncode, "seconds": dt, "source": src,
                                "capture": f"capture/{tag}.out"}
        print(f"{tag}: exit={r.returncode} seconds={dt} chars={len(text)}")
        return r.returncode, r.stdout + r.stderr

    rc_main, out_main = compile_one("GravityFirstPrinciples.lean",
                                    "GravityFirstPrinciples.olean", "lean_main")
    rc_mut, out_mut = compile_one("GravityMUTATE.lean", "GravityMUTATE.olean", "lean_mutate")

    (HERE / "build_log.json").write_text(json.dumps(log, indent=2) + "\n")
    print(json.dumps({k: v["exit"] for k, v in log["compiles"].items()}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
