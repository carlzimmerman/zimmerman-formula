#!/usr/bin/env python3
"""KIL1 deposit kit (DRAFT, NOT PUBLISHED), step 3: publish ONE NEW standalone Zenodo record (never a new version of anything).
Copied from FBL1_publish.py (closure_2026_12_03/FBL1_form_b_lensing_note/) with one gate added: the decision file must be a
dated owner decision (file name OWNER_DECISION_YYYY-MM-DD*.md) that names KIL1 and Zenodo. Never run without that file.

  python3 -B KIL1_publish.py --owner-permission-recorded <committed decision file> --check     gates only; no network; token not read
  python3 -B KIL1_publish.py --owner-permission-recorded <committed decision file> --publish   gates, then the record; token read, never printed
  ... --publish --resume <draft id>                                                             finish a draft this script created

Gates (all before any import of the HTTP helpers or any token read): the decision file exists, is committed at HEAD and names
KIL1; KIL1_build.out ends "BUILD: FINAL"; the audit re-runs here and must end "AUDIT: PASS"; the PDF's and archive's md5
equal those the build printed; every deposit file is committed at HEAD byte for byte; no receipt exists yet (run once).
Token mechanism: the HTTP helpers and token() of closure_2026_11_15/DR4REC1_gaia_dr4_predata_record/DR4REC1_zenodo_publish.py,
imported read-only. Receipt: KIL1_record.json (deposition id, DOI, md5 and size of every file read back from Zenodo).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import hashlib, importlib.util, json, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT)
PDF = os.path.join(HERE, "KIL1_kids_isolation_leakage_2026.pdf"); ZIP = os.path.join(HERE, "KIL1_archive_2026.zip")
META = os.path.join(HERE, "KIL1.zenodo.json"); RECEIPT = os.path.join(HERE, "KIL1_record.json")
HELP = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record", "DR4REC1_zenodo_publish.py")
COMMITTED = ("KIL1_kids_isolation_leakage_2026.pdf", "KIL1_archive_2026.zip", "KIL1.zenodo.json", "KIL1.lean",
             "KIL1_facts.json", "KIL1_build.out", "KIL1_audit.out")

def refuse(msg): sys.exit("REFUSED: " + msg + " -- Zenodo not contacted, token not read")
def md5(p): return hashlib.md5(open(p, "rb").read()).hexdigest()
def head_bytes(rel):
    r = subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{rel}"], capture_output=True); return r.stdout if r.returncode == 0 else None

def gates(argv):
    if "--check" in argv and "--publish" in argv or ("--check" not in argv and "--publish" not in argv):
        refuse("say exactly one of --check / --publish")
    if "--owner-permission-recorded" not in argv: refuse("no --owner-permission-recorded <committed decision file>")
    i = argv.index("--owner-permission-recorded")
    if i + 1 >= len(argv): refuse("--owner-permission-recorded needs a path")
    perm = argv[i + 1]; b = head_bytes(perm)
    if b is None or not os.path.isfile(os.path.join(ROOT, perm)): refuse(f"the decision file {perm!r} is not committed at HEAD")
    if open(os.path.join(ROOT, perm), "rb").read() != b: refuse("the decision file differs from its committed copy")
    if not re.fullmatch(r"OWNER_DECISION_20\d\d-\d\d-\d\d[A-Za-z0-9_.-]*\.md", os.path.basename(perm)):
        refuse("the decision file is not a dated owner decision (OWNER_DECISION_YYYY-MM-DD...md)")
    if b"KIL1" not in b or b"Zenodo" not in b: refuse("the decision file does not name KIL1 and Zenodo")
    if os.path.exists(RECEIPT) and "--resume" not in argv: refuse("KIL1_record.json exists: the record is already published (run once)")
    lines = [l for l in open(os.path.join(HERE, "KIL1_build.out")).read().splitlines() if l.strip()] if os.path.exists(os.path.join(HERE, "KIL1_build.out")) else []
    if not lines or lines[-1] != "BUILD: FINAL": refuse("the build is not FINAL")
    for p in (PDF, ZIP):
        if f"md5 {os.path.basename(p)} {md5(p)}" not in lines: refuse(f"{os.path.basename(p)} is not the file the build made")
    r = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "KIL1_audit.py")], capture_output=True, text=True)
    last = [l for l in r.stdout.splitlines() if l.strip()][-1:] or [""]
    if r.returncode != 0 or not last[0].startswith("AUDIT: PASS"): refuse(f"the audit does not pass ({last[0]!r})")
    for fn in COMMITTED:
        hb, disk = head_bytes(f"{REL}/{fn}"), open(os.path.join(HERE, fn), "rb").read()
        if hb is not None and hb.startswith(b"version https://git-lfs.github.com/spec/v1"):     # LFS pointer: compare oid and size
            ptr = dict(l.split(" ", 1) for l in hb.decode().splitlines() if " " in l)
            same = ptr.get("oid") == "sha256:" + hashlib.sha256(disk).hexdigest() and ptr.get("size") == str(len(disk))
        else:
            same = hb == disk
        if not same: refuse(f"{fn} is not committed at HEAD as it is on disk")
    meta = json.load(open(META))
    if "not a new version" not in meta["built_from"]["record"]: refuse("the metadata does not declare a new standalone record")
    return meta["metadata"], perm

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
    json.dump(dict(record="KIL1 isolation-leakage note, version 1.0 (new standalone record)", deposition_id=int(dep_id), doi=doi,
                   conceptdoi=pub.get("conceptdoi"), permission=perm, files=[dict(name=k, md5=v[0], bytes=v[1]) for k, v in sorted(after.items())],
                   read_back_equal=same, line="kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."),
              open(RECEIPT, "w"), indent=1)

if __name__ == "__main__":
    meta, perm = gates(sys.argv[1:])
    if "--check" in sys.argv: print("--check: gates passed; Zenodo not contacted, token not read"); sys.exit(0)
    publish(meta, perm)
