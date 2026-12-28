#!/usr/bin/env python3
"""Builds GFL2N_archive_2026.zip from the committed files alone and checks it unpacked. No network, no Zenodo, no token.  python3 -B build_archive.py
Refuses if a file differs from its commit, holds a home path or a mail address, or if the unpacked archive does not pass its own check.py. Same commit and same public history of the work, same bytes (the archive's own commits are left out of HISTORY.txt)."""
import hashlib, io, os, re, subprocess, sys, tempfile, zipfile
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); ZIP, TOP = "GFL2N_archive_2026.zip", "GFL2N_archive_2026"
ME = "closure_2026_12_27/GFL2N_crispy_galaxy_from_lumps_paper"; LANES = ["closure_2026_12_24/LCC1_calm_charge_in_lean", "closure_2026_12_24/GFL2_galaxy_from_lumps_again", "closure_2026_12_24/GFL2B_blind_galaxy_from_lumps", "closure_2026_12_27/GFL2C_why_the_softening_row_failed", ME]
G1, D22 = "closure_2026_12_24/GFL1_galaxy_from_lumps/", "closure_2026_12_22/"; MORE = [G1 + f for f in ("gfl1_lib.py", "gfl1.py", "gfl1_beside.py", "gfl1_check.py", "FROZEN_CRITERIA.md", "RESULT.md", "DEPARTURES.md")] + [D22 + f for f in ("TCL2_growing_cluster/tcl2_lib.py", "TCL3_lumpy_cluster/tcl3_lib.py", "TCL4_lumpy_cluster_again/tcl4_lib.py", "HEQ4_threshold_halo_forms/heq4_lib.py")]      # what the first program loads, and the first attempt's pages
KIT = ("GFL2N_publish.py", "GFL2N_record.json", "CARLS_DECISION_GFL2N_ZENODO.md")      # the deposit itself, not part of the work
OUT = {ME + "/" + f for f in ("galaxy_from_lumps_2026.pdf", ZIP, "STATUS.md", "build_archive.py", "build_archive.out", "make_zenodo_text.py", "GFL2N.zenodo.json", *KIT)}; UP = ME + "/archive_files/"      # UP: files that go to the top of the archive
def git(*a): return subprocess.run(["git", "-C", ROOT, *a], capture_output=True, check=True).stdout
def refuse(s): sys.exit("REFUSED: " + s)
names = [n for n in git("ls-tree", "-r", "--name-only", "HEAD", *[l + "/" for l in LANES], *MORE).decode().split("\n") if n and n not in OUT]; put = {}
if set(MORE) - set(names): refuse(f"not committed: {set(MORE) - set(names)}")
for n in names:
    b = git("show", "HEAD:" + n)
    if open(os.path.join(ROOT, n), "rb").read() != b: refuse(n + " is not as committed")
    put[n[len(UP):] if n.startswith(UP) else n] = b
log = git("log", "origin/main", "--date=format:%Y-%m-%d %H:%M:%S %z", "--format=%h  %ad  %s", "--", *LANES, *[f":(exclude){ME}/{x}" for x in ("archive_files", "STATUS.md", "build_archive.py", "build_archive.out", "make_zenodo_text.py", "GFL2N.zenodo.json", ZIP, *KIT)]).decode(); log = "\n".join(sorted(log.strip().split("\n"), key=lambda l: l.split("  ")[1])) + "\n"; put["HISTORY.txt"] = ("Public commits that touch these folders, oldest first: name, time of the commit on our machine (not of the push), title\n" + log).encode()
for n, b in put.items():
    if re.search(rb"/Users/|/home/\w|/private/tmp|[\w.]+@(gmail|icloud|yahoo|hotmail|outlook)\.", b): refuse(n + " holds a home path or a mail address")
    if re.search(rb"-----BEGIN|access_token\s*=\s*['\"]\w", b): refuse(n + " looks like a key")
put["SHA256SUMS"] = "".join(f"{hashlib.sha256(b).hexdigest()}  {n}\n" for n, b in sorted(put.items())).encode()
f = io.BytesIO()
with zipfile.ZipFile(f, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
    for n, b in sorted(put.items()):
        i = zipfile.ZipInfo(f"{TOP}/{n}", (2026, 12, 27, 0, 0, 0)); i.external_attr = 0o644 << 16; i.compress_type = zipfile.ZIP_DEFLATED; z.writestr(i, b)
d = tempfile.mkdtemp(); zipfile.ZipFile(io.BytesIO(f.getvalue())).extractall(d); r = subprocess.run([sys.executable, "-B", os.path.join(d, TOP, "check.py")], capture_output=True, text=True)
if r.returncode: refuse("the unpacked archive fails its own check: " + r.stdout[-400:] + r.stderr[-300:])
open(os.path.join(HERE, ZIP), "wb").write(f.getvalue()); o = [f"built from commit content of {len(names)} files, {len(put)} in the archive, {len(f.getvalue()):,} bytes, sha256 {hashlib.sha256(f.getvalue()).hexdigest()}"] + ["unpacked: " + l for l in r.stdout.splitlines()]
print("\n".join(o)); open(os.path.join(HERE, "build_archive.out"), "w").write("\n".join(o) + "\n")
