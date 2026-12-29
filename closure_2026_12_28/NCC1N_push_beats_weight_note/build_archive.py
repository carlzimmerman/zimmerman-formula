#!/usr/bin/env python3
"""Builds NCC1N_archive_2026.zip from committed files alone and checks it unpacked. No network, no Zenodo, no token.  python3 -B build_archive.py
Refuses if a file differs from its commit or holds a home path, a mail address or a key, or if the unpacked archive fails note/ncc1n_check.py. Same commit, same bytes."""
import hashlib, io, os, re, subprocess, sys, tempfile, zipfile
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); ME = "closure_2026_12_28/NCC1N_push_beats_weight_note"; P = "closure_2026_12_25/NCC1_what_the_law_of_galaxies_takes"; L = "fable_independent_2026/lean_2026"
ZIP, TOP = "NCC1N_archive_2026.zip", "NCC1N_archive_2026"
def git(*a): return subprocess.run(["git", "-C", ROOT, *a], capture_output=True, check=True).stdout
def refuse(s): sys.exit("REFUSED: " + s)
src = {n: "proof/" + os.path.basename(n) for n in git("ls-tree", "--name-only", "HEAD", P + "/").decode().split()}
src |= {f"{L}/{n}": "lean_2026/" + n for n in ("lean-toolchain", "lake-manifest.json", "lakefile.toml")}
src |= {f"{ME}/{n}": "note/" + n for n in ("push_beats_weight_2026.tex", "ncc1n_check.py", "ncc1n_check.out", "ncc1n_check_MUTATE.out")} | {f"{ME}/rebuild.out": "rebuild.out", f"{ME}/archive_README.md": "README.md"}
put = {}
for n, to in src.items():
    b = git("show", "HEAD:" + n)
    if open(os.path.join(ROOT, n), "rb").read() != b: refuse(n + " is not as committed")
    if re.search(rb"/Users/|/home/\w|/private/tmp|[\w.]+@(gmail|icloud|yahoo|hotmail|outlook)\.|-----BEGIN|access_token\s*=\s*['\"]\w", b): refuse(n + " holds a home path, a mail address or a key")
    put[to] = b
if sum(k.startswith("proof/NCC1_") and k.endswith(".lean") for k in put) != 19: refuse("not 19 Lean files")
put["SHA256SUMS"] = "".join(f"{hashlib.sha256(b).hexdigest()}  {n}\n" for n, b in sorted(put.items())).encode(); f = io.BytesIO()
with zipfile.ZipFile(f, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
    for n, b in sorted(put.items()):
        i = zipfile.ZipInfo(f"{TOP}/{n}", (2026, 12, 28, 0, 0, 0)); i.external_attr = 0o644 << 16; i.compress_type = zipfile.ZIP_DEFLATED; z.writestr(i, b)
d = tempfile.mkdtemp(); zipfile.ZipFile(io.BytesIO(f.getvalue())).extractall(d); r = subprocess.run([sys.executable, "-I", os.path.join(d, TOP, "note", "ncc1n_check.py")], capture_output=True, text=True)
if r.returncode or "all checks pass" not in r.stdout: refuse("the unpacked archive fails its own check: " + r.stdout[-400:] + r.stderr[-300:])
open(os.path.join(HERE, ZIP), "wb").write(f.getvalue()); print(f"{len(put)} files, {len(f.getvalue()):,} bytes, sha256 {hashlib.sha256(f.getvalue()).hexdigest()}\nunpacked: all checks pass")
