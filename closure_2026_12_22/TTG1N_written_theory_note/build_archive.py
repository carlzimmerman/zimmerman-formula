#!/usr/bin/env python3
"""Builds TTG1N_archive_2026.zip from the committed files alone and checks it unpacked. No network, no Zenodo, no token.  python3 -B build_archive.py
Refuses if a file differs from its commit, holds a home path or a mail address, or if the unpacked archive does not pass its own check.py. Same commit and same public history of the work, same bytes (the archive's own commits are left out of HISTORY.txt)."""
import hashlib, io, os, re, subprocess, sys, tempfile, zipfile
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); ZIP, TOP = "TTG1N_archive_2026.zip", "TTG1N_archive_2026"
ME = "closure_2026_12_22/TTG1N_written_theory_note"; LANES = ["closure_2026_12_22/TTG1_three_theory_gates", "closure_2026_12_22/ACW1_any_cold_component_web", ME]
def pages():      # every page and output the paper's number check reads
    s = open(os.path.join(HERE, "trace_numbers.py"), encoding="utf-8").read(); g = dict(__file__=os.path.join(HERE, "trace_numbers.py"), __name__="pages"); so, av = sys.stdout, sys.argv; sys.stdout, sys.argv = io.StringIO(), ["trace_numbers.py"]
    try: exec(compile(s, "trace_numbers.py", "exec"), g)
    except SystemExit as e: assert not e.code, "trace_numbers.py does not hold"
    finally: sys.stdout, sys.argv = so, av
    return sorted(p for p in g["seen"] if not any(p.startswith(l + "/") for l in LANES))
MORE = pages()
KIT = ("TTG1N_publish.py", "TTG1N_record.json", "CARLS_DECISION_TTG1N_ZENODO.md")      # the deposit itself, not part of the work
OUT = {ME + "/" + f for f in ("written_theory_2026.pdf", ZIP, "STATUS.md", "build_archive.py", "build_archive.out", "make_zenodo_text.py", "TTG1N.zenodo.json", *KIT)}; UP = ME + "/archive_files/"      # UP: files that go to the top of the archive
def git(*a): return subprocess.run(["git", "-C", ROOT, *a], capture_output=True, check=True).stdout
def refuse(s): sys.exit("REFUSED: " + s)
names = [n for n in git("ls-tree", "-r", "--name-only", "HEAD", *[l + "/" for l in LANES], *MORE).decode().split("\n") if n and n not in OUT]; put, moved = {}, []
if set(MORE) - set(names): refuse(f"not committed: {set(MORE) - set(names)}")
r, i, B = subprocess.run(["git", "-C", ROOT, "cat-file", "--batch"], input="".join(f"HEAD:{n}\n" for n in names).encode(), capture_output=True, check=True).stdout, 0, {}
for n in names: j = r.index(b"\n", i); k = int(r[i:j].split()[2]); B[n] = r[j + 1:j + 1 + k]; i = j + 2 + k      # all files in one call
for n in names:
    b = B[n]
    if open(os.path.join(ROOT, n), "rb").read() != b: refuse(n + " is not as committed")
    c = re.sub(rb"/private/tmp[\w./+-]*", b"TMP", re.sub(rb"/Users/\w+/new_physics/zimmerman-formula", b"REPO", b)) if n != ME + "/build_archive.py" else b      # paths of the author's computer; README.md says so
    if c != b: moved.append(n)
    put[n[len(UP):] if n.startswith(UP) else n] = c
log = git("log", "origin/main", "--date=format:%Y-%m-%d %H:%M:%S %z", "--format=%h  %ad  %s", "--", *LANES, *[f":(exclude){ME}/{x}" for x in ("archive_files", "STATUS.md", "build_archive.py", "build_archive.out", "make_zenodo_text.py", "TTG1N.zenodo.json", ZIP, *KIT)]).decode(); log = "\n".join(sorted(log.strip().split("\n"), key=lambda l: l.split("  ")[1])) + "\n"; put["HISTORY.txt"] = ("Public commits that touch these folders, oldest first: name, time of the commit on our machine (not of the push), title\n" + log).encode()
for n, b in put.items():
    if re.search(rb"/Users/|/home/\w|/private/tmp|[\w.]+@(gmail|icloud|yahoo|hotmail|outlook)\.", b): refuse(n + " holds a home path or a mail address")
    if re.search(rb"-----BEGIN|access_token\s*=\s*['\"]\w", b): refuse(n + " looks like a key")
put["SHA256SUMS"] = "".join(f"{hashlib.sha256(b).hexdigest()}  {n}\n" for n, b in sorted(put.items())).encode()
f = io.BytesIO()
with zipfile.ZipFile(f, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
    for n, b in sorted(put.items()):
        i = zipfile.ZipInfo(f"{TOP}/{n}", (2026, 12, 28, 0, 0, 0)); i.external_attr = 0o644 << 16; i.compress_type = zipfile.ZIP_DEFLATED; z.writestr(i, b)
d = tempfile.mkdtemp(); zipfile.ZipFile(io.BytesIO(f.getvalue())).extractall(d); r = subprocess.run([sys.executable, "-B", os.path.join(d, TOP, "check.py")], capture_output=True, text=True)
if r.returncode: refuse("the unpacked archive fails its own check: " + r.stdout[-400:] + r.stderr[-300:])
open(os.path.join(HERE, ZIP), "wb").write(f.getvalue()); o = [f"path of the author's computer replaced in {len(moved)} files"] + [f"built from commit content of {len(names)} files, {len(put)} in the archive, {len(f.getvalue()):,} bytes, sha256 {hashlib.sha256(f.getvalue()).hexdigest()}"] + ["unpacked: " + l for l in r.stdout.splitlines()]
print("\n".join(o)); open(os.path.join(HERE, "build_archive.out"), "w").write("\n".join(o) + "\n")
