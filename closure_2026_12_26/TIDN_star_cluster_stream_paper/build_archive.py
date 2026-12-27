#!/usr/bin/env python3
"""Builds TIDN_archive_2026.zip from the committed files alone and checks it unpacked. No network, no Zenodo, no token.  python3 -B build_archive.py
Refuses if a file differs from its commit, holds a home path or a mail address, or if the unpacked archive does not pass its own check.py. Same commit and same public history of the four tests, same bytes (the paper's own folder is left out of HISTORY.txt)."""
import hashlib, io, os, re, subprocess, sys, tempfile, zipfile
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); ZIP, TOP = "TIDN_archive_2026.zip", "TIDN_archive_2026"
DAY = "closure_2026_12_26/"; ME = DAY + "TIDN_star_cluster_stream_paper"; TESTS = [DAY + d for d in ("TID1_does_the_tide_move_small_star_clusters", "TID2_the_shape_of_star_clusters", "TID3_does_the_outside_pull_stretch_star_clusters", "TID4_the_right_sign_in_the_squeeze")]; LANES = TESTS + [ME]
MORE = ["fable_independent_2026/lean_2026/" + f for f in ("lakefile.toml", "lake-manifest.json", "lean-toolchain")] + ["real_research/data/opencluster_hr24/fetch_members.py", "closure_2026_12_25/OCL1_do_star_clusters_follow_the_galaxy_law/ocl1_lib.py", "closure_2026_12_25/OCL3_star_clusters_with_gaia_dr4/ocl3_lib.py"]
KIT = ("TIDN_publish.py", "TIDN_record.json", "CARLS_DECISION_TIDN_ZENODO.md")      # the deposit itself, not part of the work
OUT = {ME + "/" + f for f in ("star_cluster_stream_2026.pdf", ZIP, "STATUS.md", "build_archive.py", "build_archive.out", "build_asked.py", "build_asked.out", "make_zenodo_text.py", "TIDN.zenodo.json", *KIT)}; UP = ME + "/archive_files/"      # UP: files that go to the top of the archive
def git(*a): return subprocess.run(["git", "-C", ROOT, *a], capture_output=True, check=True).stdout
def refuse(s): sys.exit("REFUSED: " + s)
names = [n for n in git("ls-tree", "-r", "--name-only", "HEAD", *[l + "/" for l in LANES], *MORE).decode().split("\n") if n and n not in OUT]; put = {}
if set(MORE) - set(names): refuse(f"not committed: {set(MORE) - set(names)}")
for n in names:
    b = git("show", "HEAD:" + n)
    if open(os.path.join(ROOT, n), "rb").read() != b: refuse(n + " is not as committed")
    put[n[len(UP):] if n.startswith(UP) else n] = b
log = git("log", "origin/main", "--date=format:%Y-%m-%d %H:%M:%S %z", "--format=%h  %ad  %s", "--", *TESTS).decode(); log = "\n".join(sorted(log.strip().split("\n"), key=lambda l: l.split("  ")[1])) + "\n"; put["HISTORY.txt"] = ("Public commits that touch the four tests, oldest first: name, time of the commit on our machine (not of the push), title\n" + log).encode()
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
