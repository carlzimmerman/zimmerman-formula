#!/usr/bin/env python3
"""CONE1N: build the archive, then publish ONE new standalone Zenodo record (never a new version of anything).

  python3 -B CONE1N_publish.py --prepare                                       every gate but the decision gate; no network; token not read
  python3 -B CONE1N_publish.py --decision <committed decision file> --check    all gates; no network; token not read
  python3 -B CONE1N_publish.py --decision <committed decision file> --publish  all gates, then the record

Gates: the decision file is this folder's CARLS_DECISION_<date>_CONE1N_ZENODO.md, committed at HEAD as on disk and naming
CONE1 and Zenodo (not in --prepare; no other committed file can stand in for it); no receipt yet; the
Lean rebuild logs equal the lane's committed logs, the good build ends "exit 0" with four axiom lines and no sorryAx, the
false twin ends "exit 1"; the lane's committed outputs carry 8/8 and its word, and each mutation its registered bite;
rerun_compare.py re-runs with exit 0; cone1n_independent_modes.py re-runs 12/12 with exit 0 and its false twin exits 1
(about three minutes, the two in parallel); the deposit holds the files tracked at HEAD in the five folders, each equal to
its copy on disk after the re-runs; no
home path in any archived file or in the PDF text; the PDF is the v1.0 build. HTTP helpers and token() are those of
DR4REC1_zenodo_publish.py, imported read-only and only in --publish. Information only. The note states on its first page that
the subluminal window is closed by cosmic-ray Cherenkov losses unless the new sector decouples (lane CHER1). kappa = 1/2
FITTED. Footings never pooled. Adopts nothing.
"""
import hashlib, importlib.util, json, os, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT)
PDFN = "CONE1_subluminal_window_2026.pdf"; ZIPN = "CONE1N_archive_2026.zip"; RECN = "CONE1N_record.json"
PDF = os.path.join(HERE, PDFN); ZIP = os.path.join(HERE, ZIPN); RECEIPT = os.path.join(HERE, RECN)
META = os.path.join(HERE, "CONE1N.zenodo.json")
HELP = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record", "DR4REC1_zenodo_publish.py")
SKIP = {PDFN, ZIPN, RECN}
LANE = "closure_2026_12_19/CONE1_subluminal_khronon_window"
FOLDERS = [(REL, "note"), (LANE, "lane_CONE1"), ("covariant_push_2026_10_22/C5_health", "C5_health"),
           ("closure_2026_12_19/CHER1_gravitational_cherenkov_window", "lane_CHER1"),
           ("closure_2026_12_19/LVUV1_lorentz_violating_uv", "lane_LVUV1")]
MODES = ("--prepare", "--check", "--publish")

def refuse(m): sys.exit("REFUSED: " + m + " -- Zenodo not contacted, token not read")
def md5(p): return hashlib.md5(open(p, "rb").read()).hexdigest()
def rd(rel): return open(os.path.join(ROOT, rel), "rb").read()
def head(rel):
    r = subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{rel}"], capture_output=True); return r.stdout if r.returncode == 0 else None

def gates(argv):
    mode = [m for m in MODES if m in argv]
    if len(mode) != 1: refuse("say exactly one of --prepare / --check / --publish")
    mode, perm = mode[0], None
    if mode == "--prepare":
        if "--decision" in argv: refuse("--prepare takes no decision file; it never deposits")
    else:
        if "--decision" not in argv or argv.index("--decision") + 1 >= len(argv): refuse("no --decision <committed file>")
        perm = argv[argv.index("--decision") + 1]; bn = os.path.basename(perm)
        if os.path.dirname(perm) != REL or not (bn.startswith("CARLS_DECISION_") and bn.endswith("_CONE1N_ZENODO.md")):
            refuse(f"the decision file must be {REL}/CARLS_DECISION_<date>_CONE1N_ZENODO.md")
        b = head(perm)
        if b is None or rd(perm) != b: refuse(f"{perm} is not committed at HEAD as on disk")
        if b"CONE1" not in b or b"Zenodo" not in b: refuse("the decision file does not name CONE1 and Zenodo")
    if os.path.exists(RECEIPT): refuse(f"{RECN} exists: already published")

    # Lean: this note's rebuild equals the lane's committed logs; good build clean, twin fails
    good, twin = rd(f"{REL}/lean_rebuild.out"), rd(f"{REL}/lean_rebuild_MUTATE.out")
    if good != rd(f"{LANE}/compile.txt") or twin != rd(f"{LANE}/compile_MUTATE.txt"): refuse("Lean rebuild logs differ from the lane's")
    g = good.decode()
    if not g.rstrip().endswith("exit 0") or g.count("depends on axioms: [propext, Classical.choice, Quot.sound]") != 4 \
            or "sorryAx" in g or "error" in g: refuse("SubluminalWindow.lean does not build cleanly with four theorems")
    if not twin.decode().rstrip().endswith("exit 1"): refuse("the Lean false twin does not fail")
    if b"sorry" in rd(f"{LANE}/SubluminalWindow.lean"): refuse("SubluminalWindow.lean contains sorry")

    # the lane's committed outputs
    if "CONE1 8/8 checks PASS   VERDICT CONE1-SUBLUMINAL-HEALTHY-WINDOW" not in rd(f"{LANE}/cone1_window.out").decode():
        refuse("the lane's output does not carry 8/8 and its word")
    for m, bite in (("M1", "C3"), ("M2", "C5"), ("M3", "C4")):
        if f"mutation {m}: registered bite {bite} FAILS as registered" not in rd(f"{LANE}/cone1_window_MUTATE_{m}.out").decode():
            refuse(f"the lane's mutation {m} does not show its registered bite")

    # this note's checks, re-run (the two long ones in parallel)
    py = [sys.executable, "-I", "-B"]
    pn = subprocess.Popen(py + ["cone1n_independent_modes.py"], cwd=HERE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    pm = subprocess.Popen(py + ["cone1n_independent_modes.py", "--mutate"], cwd=HERE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    r = subprocess.run(py + ["rerun_compare.py"], capture_output=True, text=True, cwd=HERE)
    on, om = pn.communicate()[0], pm.communicate()[0]
    if r.returncode != 0 or "V1 PASS" not in r.stdout: refuse("rerun_compare.py does not re-run with V1 PASS")
    if pn.returncode != 0 or "CONE1N V3: 12/12 checks PASS" not in on: refuse("cone1n_independent_modes.py does not re-run 12/12")
    if pm.returncode != 1 or "CONE1N V3: 12/12" in om: refuse("the false twin of cone1n_independent_modes.py does not exit 1")

    # every deposit file committed at HEAD as on disk; archive
    entries = []
    for rel, arc in FOLDERS:                      # the deposit holds the files tracked at HEAD; untracked run logs are not part of it
        ls = subprocess.run(["git", "-C", ROOT, "ls-tree", "--name-only", "HEAD", rel + "/"], capture_output=True, text=True)
        names = sorted(os.path.basename(q) for q in ls.stdout.split("\n") if q.strip())
        if ls.returncode != 0 or not names: refuse(f"no tracked files under {rel}")
        for fn in names:
            if rel == REL and fn in SKIP: continue
            if not os.path.isfile(os.path.join(ROOT, rel, fn)): refuse(f"{rel}/{fn} is tracked but is not a file on disk")
            entries.append((f"{rel}/{fn}", f"CONE1/{arc}/{fn}"))
    for rel, _ in entries + [(f"{REL}/{PDFN}", None)]:
        if head(rel) != rd(rel): refuse(f"{rel} is not committed at HEAD as on disk")
    with zipfile.ZipFile(ZIP, "w", zipfile.ZIP_DEFLATED) as z:
        for rel, arc in entries:
            bb = rd(rel)
            if b"/" + b"Users/" in bb: refuse(f"home path in {rel}")
            zi = zipfile.ZipInfo(arc, date_time=(2026, 12, 19, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(zi, bb)
    txt = subprocess.run(["pdftotext", PDF, "-"], capture_output=True, text=True).stdout
    if not txt or "/" + "Users/" in txt or "note CONE1, version 1.0" not in txt: refuse("PDF text unreadable, has a home path, or is not the v1.0 build")
    if "It is not a viable theory as it stands" not in " ".join(txt.split()): refuse("the PDF's first-page Cherenkov statement is missing")
    print(f"archive: {len(entries)} files, {os.path.getsize(ZIP)} bytes; PDF {txt.count(chr(12))} pp")
    meta = json.load(open(META))
    if "not a new version" not in meta["built_from"]["record"]: refuse("metadata does not declare a new standalone record")
    return mode, meta["metadata"], perm

def publish(meta, perm):
    spec = importlib.util.spec_from_file_location("dr4rec1pub", HELP); H = importlib.util.module_from_spec(spec); spec.loader.exec_module(H)
    req, BASE = H.req, H.BASE; tok = H.token()
    files = [PDF, ZIP]; local = {os.path.basename(p): (md5(p), os.path.getsize(p)) for p in files}
    st, dep = req("POST", f"{BASE}/deposit/depositions", tok, data={})
    if st not in (200, 201): sys.exit(f"create failed [{st}]")
    dep_id = dep["id"]; bucket = dep["links"]["bucket"]; print(f"draft {dep_id}")
    def server():
        s, d = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        return {f["filename"]: (f.get("checksum", "").replace("md5:", ""), f.get("filesize")) for f in d.get("files", [])} if s == 200 else {}
    for p in files:
        fn = os.path.basename(p); req("PUT", f"{bucket}/{fn}", tok, raw=open(p, "rb").read(), ctype="application/octet-stream", tries=1)
    got = server()
    if got != local: sys.exit(f"draft files {got} != local {local}; draft {dep_id} left unpublished")
    st, _ = req("PUT", f"{BASE}/deposit/depositions/{dep_id}", tok, data={"metadata": meta}, tries=6)
    if st not in (200, 201): sys.exit(f"metadata failed [{st}]; draft {dep_id}")
    st, pub = req("POST", f"{BASE}/deposit/depositions/{dep_id}/actions/publish", tok, tries=1)
    if st not in (200, 202): sys.exit(f"NOT published [{st}]; draft {dep_id}")
    after = server(); doi = pub.get("doi") or pub.get("metadata", {}).get("doi")
    print(f"PUBLISHED  DOI = {doi}  deposition {dep_id}  read-back equal: {after == local}")
    json.dump(dict(record="CONE1 note v1.0 (new standalone record)", deposition_id=int(dep_id), doi=doi,
                   conceptdoi=pub.get("conceptdoi"), decision=os.path.relpath(os.path.abspath(os.path.join(ROOT, perm)), ROOT),
                   files=[dict(name=k, md5=v[0], bytes=v[1]) for k, v in sorted(after.items())], read_back_equal=after == local,
                   line="CONE1-SUBLUMINAL-HEALTHY-WINDOW: linear health and causal cones only; the Cherenkov closure (CHER1) is stated on the first page. kappa = 1/2 FITTED. Footings never pooled. Adopts nothing."),
              open(RECEIPT, "w"), indent=1)

if __name__ == "__main__":
    mode, meta, perm = gates(sys.argv[1:])
    if mode == "--prepare": print("--prepare: gates passed (decision gate not run); archive built; Zenodo not contacted, token not read"); sys.exit(0)
    if mode == "--check": print("--check: gates passed; archive built; Zenodo not contacted, token not read"); sys.exit(0)
    publish(meta, perm)
