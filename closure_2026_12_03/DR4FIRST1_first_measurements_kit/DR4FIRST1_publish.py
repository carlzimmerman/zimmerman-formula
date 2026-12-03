#!/usr/bin/env python3
"""DR4FIRST1 deposit kit, step 3: publish ONE NEW standalone Zenodo record (never a new version of anything).
NOT RUN in publish mode by the lane that built it; a person runs it after the owner's decision is committed.

  python3 -B DR4FIRST1_publish.py --owner-permission-recorded <decision file> --check     every gate; network not used; token not read
  python3 -B DR4FIRST1_publish.py --owner-permission-recorded <decision file> --publish   gates, then the record; token read, never printed
  ... --publish --resume <draft id>                                                       finish a draft this script created

Refuses without --owner-permission-recorded <path>. For --publish the decision file must be committed at HEAD, unchanged on
disk, and name DR4FIRST1 and Zenodo. --check runs every other gate and reports the decision file's state (it exits 0 when
every other gate passes, so the kit can be checked before the owner decides). Other gates (all before any import of the
HTTP helpers or any token read): DR4FIRST1_build.out ends "BUILD: FINAL"; the PDF's and archive's md5 equal those the build
printed; the audit re-runs here and ends "AUDIT: PASS"; every deposit file is committed at HEAD byte for byte (an LFS
pointer is compared by oid and size); the metadata declares a new standalone record; no receipt exists yet.
Token mechanism: the HTTP helpers and token() of closure_2026_11_15/DR4REC1_gaia_dr4_predata_record/DR4REC1_zenodo_publish.py,
imported read-only inside publish() only. Receipt: DR4FIRST1_record.json.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
"""
import hashlib, importlib.util, json, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT)
PDF = os.path.join(HERE, "DR4FIRST1_gaia_dr4_first_measurements_2026.pdf"); ZIP = os.path.join(HERE, "DR4FIRST1_archive_2026.zip")
META = os.path.join(HERE, "DR4FIRST1.zenodo.json"); RECEIPT = os.path.join(HERE, "DR4FIRST1_record.json")
HELP = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record", "DR4REC1_zenodo_publish.py")
COMMITTED = ("DR4FIRST1_gaia_dr4_first_measurements_2026.pdf", "DR4FIRST1_archive_2026.zip", "DR4FIRST1.zenodo.json", "DR4FIRST1.lean",
             "DR4FIRST1_build.out", "DR4FIRST1_audit.out", "DR4FIRST1_archive_manifest.json")

def refuse(msg): sys.exit("REFUSED: " + msg + " -- Zenodo not contacted, token not read")
def md5(p): return hashlib.md5(open(p, "rb").read()).hexdigest()
def head_bytes(rel):
    r = subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{rel}"], capture_output=True); return r.stdout if r.returncode == 0 else None

def permission(argv, publish):
    if "--owner-permission-recorded" not in argv: refuse("no --owner-permission-recorded <decision file>")
    i = argv.index("--owner-permission-recorded")
    if i + 1 >= len(argv) or argv[i + 1].startswith("--"): refuse("--owner-permission-recorded needs a path")
    perm = argv[i + 1]; b = head_bytes(perm); disk = os.path.join(ROOT, perm)
    problems = []
    if b is None or not os.path.isfile(disk): problems.append(f"the decision file {perm!r} is not committed at HEAD")
    elif open(disk, "rb").read() != b: problems.append("the decision file differs from its committed copy")
    elif b"DR4FIRST1" not in b or b"Zenodo" not in b: problems.append("the decision file does not name DR4FIRST1 and Zenodo")
    if problems and publish: refuse(problems[0])
    return perm, problems

def gates(argv):
    if ("--check" in argv) == ("--publish" in argv): refuse("say exactly one of --check / --publish")
    publish = "--publish" in argv
    perm, problems = permission(argv, publish)
    if os.path.exists(RECEIPT) and "--resume" not in argv: refuse("DR4FIRST1_record.json exists: the record is already published (run once)")
    bo = os.path.join(HERE, "DR4FIRST1_build.out")
    lines = [l for l in open(bo).read().splitlines() if l.strip()] if os.path.exists(bo) else []
    if not lines or lines[-1] != "BUILD: FINAL": refuse("the build is not FINAL")
    for p in (PDF, ZIP):
        if not os.path.isfile(p) or f"md5 {os.path.basename(p)} {md5(p)}" not in lines: refuse(f"{os.path.basename(p)} is not the file the build made")
    r = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "DR4FIRST1_audit.py")], capture_output=True, text=True)
    last = [l for l in r.stdout.splitlines() if l.strip()][-1:] or [""]
    if r.returncode != 0 or not last[0].startswith("AUDIT: PASS"): refuse(f"the audit does not pass ({last[0]!r})")
    for fn in COMMITTED:
        hb, disk = head_bytes(f"{REL}/{fn}"), open(os.path.join(HERE, fn), "rb").read()
        if hb is not None and hb.startswith(b"version https://git-lfs.github.com/spec/v1"):
            ptr = dict(l.split(" ", 1) for l in hb.decode().splitlines() if " " in l)
            same = ptr.get("oid") == "sha256:" + hashlib.sha256(disk).hexdigest() and ptr.get("size") == str(len(disk))
        else:
            same = hb == disk
        if not same: refuse(f"{fn} is not committed at HEAD as it is on disk")
    meta = json.load(open(META))
    if "not a new version" not in meta["built_from"]["record"]: refuse("the metadata does not declare a new standalone record")
    return meta["metadata"], perm, problems, last[0]

def publish(meta, perm):
    spec = importlib.util.spec_from_file_location("dr4rec1pub", HELP); P = importlib.util.module_from_spec(spec); spec.loader.exec_module(P)
    req, BASE = P.req, P.BASE
    tok = P.token()                                    # read where the owner keeps it; never printed
    files = [PDF, ZIP]; local = {os.path.basename(p): (md5(p), os.path.getsize(p)) for p in files}
    if "--resume" in sys.argv:
        dep_id = sys.argv[sys.argv.index("--resume") + 1]
        st, dep = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        if st != 200: sys.exit(f"cannot fetch draft {dep_id} [{st}]")
    else:
        st, dep = req("POST", f"{BASE}/deposit/depositions", tok, data={})
        if st not in (200, 201): sys.exit(f"create failed [{st}]")
        dep_id = dep["id"]
    print(f"draft {dep_id} (new standalone record); rerun with --resume {dep_id} if anything below fails")
    bucket = dep["links"]["bucket"]
    def server_files():
        st, d = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        return {f["filename"]: (f.get("checksum", "").replace("md5:", ""), f.get("filesize")) for f in d.get("files", [])} if st == 200 else {}
    for p in files:
        fn = os.path.basename(p)
        if server_files().get(fn) == local[fn]: print(f"already on server: {fn}"); continue
        st, _ = req("PUT", f"{bucket}/{fn}", tok, raw=open(p, "rb").read(), ctype="application/octet-stream", tries=1)
        if server_files().get(fn) != local[fn]: sys.exit(f"upload of {fn} not confirmed (PUT {st}); rerun with --resume {dep_id}")
        print(f"uploaded {fn} ({local[fn][1]} bytes, md5 {local[fn][0]})")
    got = server_files()
    if got != local: sys.exit(f"draft file list {sorted(got)} is not exactly {sorted(local)} with equal checksums -- refusing to publish")
    print("read back (draft): " + "; ".join(f"{k} md5 {v[0]} {v[1]} bytes, equal" for k, v in sorted(got.items())))
    st, _ = req("PUT", f"{BASE}/deposit/depositions/{dep_id}", tok, data={"metadata": meta}, tries=6)
    if st not in (200, 201): sys.exit(f"metadata failed [{st}]; rerun with --resume {dep_id}")
    st, pub = req("POST", f"{BASE}/deposit/depositions/{dep_id}/actions/publish", tok, tries=1)
    if st not in (200, 202):
        vst, vd = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        if vst == 200 and vd.get("submitted"): pub = vd
        else: sys.exit(f"NOT published [{st}]; rerun with --resume {dep_id}")
    after = server_files(); same = after == local
    print("read back (published): every file's md5 and size equal to the local copy" if same else f"WARNING: published files {after} differ from local {local}; tell the owner")
    doi = pub.get("doi") or pub.get("metadata", {}).get("doi")
    print(f"PUBLISHED  DOI = {doi}  deposition {dep_id}")
    json.dump(dict(record="DR4FIRST1 Gaia DR4 first measurements, version 1.0 (new standalone record)", deposition_id=int(dep_id), doi=doi,
                   conceptdoi=pub.get("conceptdoi"), permission=perm, files=[dict(name=k, md5=v[0], bytes=v[1]) for k, v in sorted(after.items())],
                   read_back_equal=same, line="kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing."),
              open(RECEIPT, "w"), indent=1)

if __name__ == "__main__":
    meta, perm, problems, last = gates(sys.argv[1:])
    if "--check" in sys.argv:
        print(f"--check: build FINAL, md5 equal, {last}, deposit files committed, metadata a new standalone record")
        print("--check: owner decision file " + (f"{perm!r} OK" if not problems else f"{perm!r} NOT READY ({problems[0]}); --publish would refuse"))
        print("--check: gates passed except as stated; Zenodo not contacted, token not read"); sys.exit(0)
    publish(meta, perm)
