"""WPN1: builds the archive from committed files alone; same commit, same bytes. No network."""
import hashlib, io, re, subprocess, sys, tempfile, zipfile; from pathlib import Path
H = Path(__file__).resolve().parent; R = H.parents[1]; ME = H.relative_to(R).as_posix(); git = lambda *a: subprocess.run(["git", "-C", str(R), *a], capture_output=True, check=True).stdout
F = ["closure_2026_12_05/DR4TIA1_blind_triple_injection_audit/RESULT.md", "closure_2026_12_23/WBM1_full_map_of_wide_pairs/RESULT.md", "closure_2026_12_23/WBM1_full_map_of_wide_pairs/CORRECTIONS.md", "closure_2026_12_23/WBM2_every_repair_at_once", "closure_2026_12_23/WBM3_orbit_sizes_from_positions/RESULT.md", "closure_2026_12_24/WBM5_wide_against_close_pairs/RESULT.md", "closure_2026_12_24/WBM7_pairs_never_used/RESULT.md", "closure_2026_12_24/WBM10_why_the_readings_differ/RESULT.md", "closure_2026_12_25/WBM17_pairs_with_a_solved_star/RESULT.md", "closure_2026_12_25/WBM19_wide_companions_of_resolved_pairs", "closure_2026_12_25/WBM20_companion_census/RESULT.md", "closure_2026_12_26/WBM25_do_the_two_readings_agree/RESULT.md", "closure_2026_12_25/WBM21_hidden_share_by_sign", "closure_2026_12_26/WBM23_how_heavy_are_the_hidden_stars", "closure_2026_12_26/WBM27_heavy_or_light_seen_apart", "closure_2026_12_28/WBM32_white_dwarfs_and_the_lightest_stars", "closure_2026_12_28/WBM33_the_widest_pairs"] + sorted({p for p in git("ls-tree", "--name-only", "HEAD", "closure_2026_12_29/").decode().split() if re.search(r"/WPD[2-6]", p)}) + [ME]
put, skip = {}, []
for n in git("ls-tree", "-r", "--name-only", "HEAD", *F).decode().split("\n"):
    if not n or n.endswith((".zip", ".npz", ".npy")) or n.endswith("build_archive.py") or "DECISION" in n: continue
    b = git("show", "HEAD:" + n)
    if b.startswith(b"version https://git-lfs"): skip.append(n); continue
    if re.search(rb"/Users/|/home/\w|[\w.]+@(gmail|icloud|yahoo|hotmail|outlook)\.|-----BEGIN|access_token\s*=\s*['\"]\w", b): sys.exit("REFUSED: " + n + " holds a home path, a mail address or a key")
    put[n] = b
put["README.md"] = put.pop(ME + "/archive_README.md").replace(b"`paper/`", b"`" + ME.encode() + b"/`").replace(b"paper/.../", ME.encode() + b"/"); put["SHA256SUMS"] = "".join("%s  %s\n" % (hashlib.sha256(b).hexdigest(), n) for n, b in sorted(put.items())).encode(); f = io.BytesIO()
with zipfile.ZipFile(f, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
    for n, b in sorted(put.items()): i = zipfile.ZipInfo("WPN1_archive_2026/" + n, (2026, 12, 29, 0, 0, 0)); i.external_attr = 0o644 << 16; i.compress_type = zipfile.ZIP_DEFLATED; z.writestr(i, b)
d = tempfile.mkdtemp(); zipfile.ZipFile(io.BytesIO(f.getvalue())).extractall(d); r = subprocess.run([sys.executable, "-I", d + "/WPN1_archive_2026/" + ME + "/wpn1_check.py"], capture_output=True, text=True)
if r.returncode: sys.exit("REFUSED: the unpacked archive fails its check: " + r.stdout[-300:] + r.stderr[-300:])
(H / "WPN1_archive_2026.zip").write_bytes(f.getvalue()); print(len(put), "files,", len(f.getvalue()), "bytes, left out (LFS):", skip, "| unpacked: all checks pass")
