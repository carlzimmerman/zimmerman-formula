#!/usr/bin/env python3
"""Builds CIRN_archive_2026.zip from the committed files alone and checks it unpacked. No network, no Zenodo, no token.  python3 -B build_archive.py
Refuses if a file differs from its commit, holds a home path or a mail address, or if the unpacked archive does not pass its own check.py. Same committed files, same bytes: HISTORY.txt stops at a fixed public commit, the last one before the paper's own text."""
import hashlib, io, os, re, shutil, subprocess, sys, tempfile, zipfile
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); ZIP, TOP = "CIRN_archive_2026.zip", "CIRN_archive_2026"; PIN = "3262c37b0a"
DAY = "closure_2026_12_26/"; ME = DAY + "CIRN_satellite_pairs_paper"; TEST = DAY + "CIR1_do_companions_circle"; LANES = [TEST, ME]
# programs of earlier work that made the lists of galaxies (to read; only the first runs from here alone), and the versions of Lean's library. Taken from the public commit PIN, since other work goes on in some of them
MORE = ["closure_2026_12_22/TNG1_second_gas_simulation/tng1_fetch.py", "closure_2026_12_24/CGS1_companions_by_gas_share/cgs1_lib.py", "closure_2026_12_23/LSP1_light_against_spin/lsp1_lib.py", "closure_2026_12_22/CNL1_ladder_by_companions/cnl1_fresh.py", "closure_2026_12_22/SUP2_pairs_on_new_sky/sup2_sdss.py", "closure_2026_11_19/DTF1_desi_dr1_tully_fisher/dtf1_fetch.py"] + ["fable_independent_2026/lean_2026/" + f for f in ("lakefile.toml", "lake-manifest.json", "lean-toolchain")]
OUT = {ME + "/" + f for f in ("satellite_pairs_2026.pdf", ZIP, "STATUS.md", "build_archive.py", "build_archive.out", "make_zenodo_text.py", "CIRN.zenodo.json", "CIRN_publish.py", "CIRN_record.json")} | {TEST + "/ibata2014_table1.csv"}      # the deposit itself, and a table that belongs to others
UP = ME + "/archive_files/"      # these go to the top of the archive
def git(*a): return subprocess.run(["git", "-C", ROOT, *a], capture_output=True, check=True).stdout
def refuse(s): sys.exit("REFUSED: " + s)
names = [n for n in git("ls-tree", "-r", "--name-only", "HEAD", *[l + "/" for l in LANES]).decode().split("\n") if n and n not in OUT and not os.path.basename(n).startswith("CARLS_DECISION")]; put = {n: git("show", PIN + ":" + n) for n in MORE}
for n in names:
    b = git("show", "HEAD:" + n)
    if open(os.path.join(ROOT, n), "rb").read() != b: refuse(n + " is not as committed")
    put[n[len(UP):] if n.startswith(UP) else n] = b
log = git("log", PIN, "--date=format:%Y-%m-%d %H:%M:%S %z", "--format=%h  %ad  %s", "--", *LANES).decode().strip().split("\n"); put["HISTORY.txt"] = ("The public commits that touch these two folders up to %s, oldest first: name, time of the commit on our machine (not of the push), title. Later ones brought the paper's text and this archive.\n" % PIN + "\n".join(sorted(log, key=lambda l: l.split("  ")[1])) + "\n").encode()
for n, b in put.items():
    if re.search(rb"/Users/|/home/\w|/private/tmp|[\w.]+@(gmail|icloud|yahoo|hotmail|outlook)\.", b): refuse(n + " holds a home path or a mail address")
    if re.search(rb"-----BEGIN|access_token\s*=\s*['\"]\w", b): refuse(n + " looks like a key")
put["SHA256SUMS"] = "".join(f"{hashlib.sha256(b).hexdigest()}  {n}\n" for n, b in sorted(put.items())).encode()
f = io.BytesIO()
with zipfile.ZipFile(f, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
    for n, b in sorted(put.items()):
        i = zipfile.ZipInfo(f"{TOP}/{n}", (2026, 12, 26, 0, 0, 0)); i.external_attr = 0o644 << 16; i.compress_type = zipfile.ZIP_DEFLATED; z.writestr(i, b)
d = tempfile.mkdtemp(); zipfile.ZipFile(io.BytesIO(f.getvalue())).extractall(d); r = subprocess.run([sys.executable, "-B", os.path.join(d, TOP, "check.py")], capture_output=True, text=True); shutil.rmtree(d)
if r.returncode: refuse("the unpacked archive fails its own check: " + r.stdout[-600:] + r.stderr[-300:])
open(os.path.join(HERE, ZIP), "wb").write(f.getvalue()); o = [f"built from commit content of {len(names) + len(MORE)} files, {len(put)} in the archive, {len(f.getvalue()):,} bytes, sha256 {hashlib.sha256(f.getvalue()).hexdigest()}"] + ["unpacked: " + l for l in r.stdout.splitlines()]
print("\n".join(o)); open(os.path.join(HERE, "build_archive.out"), "w").write("\n".join(o) + "\n")
