"""JWP1: builds the archive from committed files alone; same commit, same bytes. No network."""
import hashlib, io, re, subprocess, sys, tempfile, zipfile; from pathlib import Path
H = Path(__file__).resolve().parent; R = H.parents[1]; ME = H.relative_to(R).as_posix(); git = lambda *a: subprocess.run(["git", "-C", str(R), *a], capture_output=True, check=True).stdout
F = ["campaign_fresh_gravity/CFG667_j0946_jwst_prereg", "campaign_fresh_gravity/CFG666_lens_perturbers", ME]
put, skip = {}, []
for n in git("ls-tree", "-r", "--name-only", "HEAD", *F).decode().split("\n"):
    if not n or n.endswith((".zip", ".npz", ".npy", ".fits")) or n.endswith("build_archive.py") or "DECISION" in n or n.endswith("_record.json"): continue
    b = git("show", "HEAD:" + n)
    if b.startswith(b"version https://git-lfs"): skip.append(n); continue
    if re.search(rb"/Users/|/home/\w|[\w.]+@(gmail|icloud|yahoo|hotmail|outlook)\.|-----BEGIN|access_token\s*=\s*['\"]\w", b): sys.exit("REFUSED: " + n + " holds a home path, a mail address or a key")
    put[n] = b
put["README.md"] = put.pop(ME + "/archive_README.md").replace(b"`paper/`", b"`" + ME.encode() + b"/`").replace(b"paper/.../", ME.encode() + b"/"); put["SHA256SUMS"] = "".join("%s  %s\n" % (hashlib.sha256(b).hexdigest(), n) for n, b in sorted(put.items())).encode(); f = io.BytesIO()
with zipfile.ZipFile(f, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
    for n, b in sorted(put.items()): i = zipfile.ZipInfo("JWP1_archive_2027/" + n, (2027, 1, 2, 0, 0, 0)); i.external_attr = 0o644 << 16; i.compress_type = zipfile.ZIP_DEFLATED; z.writestr(i, b)
d = tempfile.mkdtemp(); zipfile.ZipFile(io.BytesIO(f.getvalue())).extractall(d); r = subprocess.run([sys.executable, "-I", d + "/JWP1_archive_2027/" + ME + "/jwp1_check.py"], capture_output=True, text=True)
if r.returncode: sys.exit("REFUSED: the unpacked archive fails its check: " + r.stdout[-300:] + r.stderr[-300:])
(H / "JWP1_archive_2027.zip").write_bytes(f.getvalue()); print(len(put), "files,", len(f.getvalue()), "bytes, left out (LFS):", skip, "| unpacked: all checks pass")
