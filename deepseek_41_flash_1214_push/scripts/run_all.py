#!/usr/bin/env python3
"""run_all.py -- run every script in this folder's scripts/ and save stdout to ../outputs/.

Usage: python3 deepseek_41_flash_1214_push/scripts/run_all.py
"""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
os.makedirs(OUT, exist_ok=True)
SCRIPTS = sorted(
    f for f in os.listdir(HERE)
    if f.endswith(".py") and f not in ("run_all.py",) and f[0] == "s" and f[1].isdigit()
)
fail = 0
for f in SCRIPTS:
    p = os.path.join(HERE, f)
    r = subprocess.run([sys.executable, "-B", p], capture_output=True, text=True)
    out = os.path.join(OUT, f[:-3] + ".out")
    with open(out, "w") as fh:
        fh.write(r.stdout)
        if r.stderr:
            fh.write("\n[stderr]\n" + r.stderr)
    status = "ok" if r.returncode == 0 else "EXIT %d" % r.returncode
    print("%-28s %s  -> %s" % (f, status, os.path.relpath(out)))
    if r.returncode != 0:
        fail += 1
        print(r.stderr[-1000:])
sys.exit(1 if fail else 0)
