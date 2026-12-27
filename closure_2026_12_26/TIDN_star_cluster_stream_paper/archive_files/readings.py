#!/usr/bin/env python3
"""Repeats the main readings of the paper from the star lists and compares each output with the stored one, byte for byte. Everything runs in a copy of the programs; nothing stored is changed.
python3 readings.py               as first read                                                     -> folder again/
python3 readings.py right_sign    with the right squeeze of the disc (paper, "Slips"; lane TID4)     -> folder again_right_sign/
Needed: the star lists (python3 -I check_data.py says whether they are there and the same as ours), the numbers of TIDN_asked_2026.zip unpacked here, and a C compiler for one small file.
Up to five programs run side by side. Another version of numpy or another processor may change last digits; then compare the two files by eye."""
import glob, os, re, shutil, subprocess, sys, threading, time
TOP = os.path.dirname(os.path.abspath(__file__)); D, E = "closure_2026_12_26", "_external_data"; J = os.path.join
if sys.argv[1:] not in ([], ["right_sign"]): sys.exit(__doc__)
RIGHT = bool(sys.argv[1:]); M = J(TOP, "again_right_sign" if RIGHT else "again")
L1, L2, L3, L4 = "TID1_does_the_tide_move_small_star_clusters", "TID2_the_shape_of_star_clusters", "TID3_does_the_outside_pull_stretch_star_clusters", "TID4_the_right_sign_in_the_squeeze"
lack = [p for p in (E + "/ocl3/clusters.parquet", E + "/ocl3/members.parquet", "real_research/data/oc_hunt2024_clusters.tsv", "real_research/data/opencluster_hr24/members", E + "/tid2/ask_base_0.npz") if not os.path.exists(J(TOP, p))]
if lack: sys.exit("not there yet: " + ", ".join(lack) + "   (README, part 3)")

# ---- the copy: programs; links to the lists and to the asked numbers; what the programs make lands in the copy
def link(a, b): os.makedirs(os.path.dirname(b), exist_ok=True); os.path.lexists(b) or os.symlink(a, b)
for lane in (L1, L2, L3): shutil.copytree(J(TOP, D, lane), J(M, D, lane), dirs_exist_ok=True)
os.makedirs(J(TOP, E, "ocl1"), exist_ok=True)
for p in ("closure_2026_12_25", "real_research", E + "/ocl1", E + "/ocl3"): link(J(TOP, p), J(M, p))
for d in ("tid1", "tid2", "tid3", "tid1_blind", "tid2_blind", "tid3_blind"):
    os.makedirs(J(M, E, d), exist_ok=True)
    for base in ([J(TOP, E, "right_sign", d)] if RIGHT else []) + [J(TOP, E, d)]:
        for f in glob.glob(J(base, "*.npz")): link(f, J(M, E, d, os.path.basename(f)))
def change(name, a, b):
    t = open(J(M, D, name)).read(); assert t.count(a) == 1, name; open(J(M, D, name), "w").write(t.replace(a, b)); print("changed: " + name)
if RIGHT:
    for part in re.split(r"(?m)^--- ", open(J(TOP, D, L4, "right_sign.diff")).read())[1:]:
        l = part.split("\n"); [change(l[0].strip(), a[1:], b[1:]) for a, b in zip([x for x in l[2:] if x.startswith("-")], [x for x in l[2:] if x.startswith("+")])]
    change(L1 + "/BLIND/nb.py", "NU2 = 4 * np.pi * G * 0.1 * 1e6 / K2\n", "NU2 = (4 * np.pi * G * 0.1 * 1e6 + 2 * (A * A - Bo * Bo)) / K2\n")

# ---- the programs, each after the ones it needs
bad = []
def run(lane, prog, *a, out=None, cmd=None):
    d = J(M, D, lane); t = time.time(); r = subprocess.run(cmd or [sys.executable, "-B", "-W", "ignore", prog, *a], cwd=d, capture_output=True, text=True)
    if out: open(J(d, out), "w").write(r.stdout)
    print(f"   {lane.split('/')[-2 if 'BLIND' in lane else -1][:4]}{' second program' if 'BLIND' in lane else '':16s} {prog:20s} {'done' if r.returncode == 0 else 'FAILED'} in {time.time() - t:.0f} s", flush=True)
    if r.returncode: bad.append(prog); print(r.stderr[-900:]); raise SystemExit
def together(*f): th = [threading.Thread(target=g) for g in f]; [x.start() for x in th]; [x.join() for x in th]
B1, B2, B3 = L1 + "/BLIND", L2 + "/BLIND", L3 + "/BLIND"
def first():
    run(L1, "tid1_flow_read.py"); together(lambda: run(L1, "tid1_read.py"), lambda: (run(L2, "tid2_read.py", "real", "yes", out="tid2_read.out"), run(L3, "tid3_read.py", "real", "yes")))
def drift(): run(B1, "nb.c", cmd=["cc", "-O3", "-ffast-math", "-shared", "-fPIC", "-o", J(M, E, "tid1_blind", "nb.dylib"), "nb.c", "-lm"]); run(B1, "sample.py"); run(B1, "realslopes.py"); run(B1, "read.py", out="OUT_read.txt")
def shapes_and_hearts(): run(B2, "sample.py"); run(B2, "read.py", out="OUT_read.txt"); run(B3, "read3.py", out="OUT_read3.txt")
print("running in " + os.path.relpath(M, TOP) + "/"); t0 = time.time()
if not os.path.exists(J(TOP, E, "ocl1", "members.npz")): run("../closure_2026_12_25/OCL1_do_star_clusters_follow_the_galaxy_law", "ocl1_lib.members()", cmd=[sys.executable, "-B", "-c", "import ocl1_lib; ocl1_lib.members()"])
together(first, drift, *([] if RIGHT else [shapes_and_hearts])); print(f"all programs: {time.time() - t0:.0f} s")

# ---- each output against the stored one
F = [(lane, n + e) for lane, n in ((L1, "tid1_flow_read"), (L1, "tid1_read"), (L2, "tid2_read"), (L3, "tid3_read")) for e in (".out", ".json")]
P = [(J(lane, f), J(L4, lane[:4], f) if RIGHT else J(lane, f)) for lane, f in F] + ([(B1 + "/OUT_read.txt", L4 + "/second_drift.out")] if RIGHT else [(B1 + "/OUT_read.txt",) * 2, (B2 + "/OUT_read.txt",) * 2, (B3 + "/OUT_read3.txt",) * 2]); n = 0
for new, old in P:
    a, b = (open(J(q, D, f)).read() if os.path.exists(J(q, D, f)) else "" for q, f in ((M, new), (TOP, old))); n += a == b
    print(("same      " if a == b else "DIFFERENT ") + old + ("" if a == b else "   first line that differs: " + next((repr(x[:90]) + " / " + repr(y[:90]) for x, y in zip(a.split("\n"), b.split("\n")) if x != y), "one is longer")))
print(f"{n} of {len(P)} outputs the same as stored, byte for byte"); sys.exit(0 if n == len(P) and not bad else 1)
