#!/usr/bin/env python3
"""Builds the eight published sources again and compares the text with the published PDFs. python3 -B wcn1_rebuild.py -> rebuild.out"""
import sys; sys.dont_write_bytecode = True
import concurrent.futures, os, shutil, subprocess, tempfile
import wcn1_make as K
def one(n):
    c = K.SPEC[n]; tex = os.path.join(K.ROOT, c["tex"]); kit = os.path.dirname(tex); b = os.path.basename(tex); txt = lambda p: subprocess.run(["pdftotext", p, "-"], capture_output=True).stdout
    with tempfile.TemporaryDirectory() as d:
        shutil.copy(tex, d)
        for a in c["also"]: p = os.path.join(K.ROOT, a[1:]) if a[0] == "/" else os.path.join(kit, a); (shutil.copytree if os.path.isdir(p) else shutil.copy)(p, os.path.join(d, os.path.basename(a)))
        subprocess.run(["tectonic", os.path.join(d, b)], capture_output=True); q = b[:-4] + ".pdf"; return f"{n}: " + ("same text" if txt(os.path.join(d, q)) == txt(os.path.join(kit, q)) else "DIFFERS")
with concurrent.futures.ThreadPoolExecutor(4) as ex: r = list(ex.map(one, K.SPEC))
open(os.path.join(K.HERE, "rebuild.out"), "w").write("\n".join(r) + "\n"); print("\n".join(r))
