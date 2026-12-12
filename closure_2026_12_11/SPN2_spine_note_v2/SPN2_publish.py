#!/usr/bin/env python3
"""SPN2 kit: publish the corrected note SPN2 on Zenodo as a NEW VERSION of the existing record of SPN1 (same concept
DOI), only on Carl's recorded decision. Gates copied in logic from the version-1 kit's publish script
(closure_2026_12_10/SPN1_derivation_spine_note_DRAFT/SPN1_publish.py); the Zenodo steps are the new-version flow used before in this repository
(closure_2026_11_13/FRZ6Z_zenodo_record/frz6z_zenodo_newversion.py): newversion on the version-1 deposition, remove the
inherited files, upload this kit's two files, attach the metadata, publish, read back.

  python3 -B SPN2_publish.py --decision-recorded <committed decision file> --check     gates only; no network; token not read
  python3 -B SPN2_publish.py --decision-recorded <committed decision file> --publish   gates, then Zenodo; token read, never printed
  ... --publish --resume <draft id>                                                             finish a new-version draft this script created

kappa = 1/2 FITTED, 5.41 FITTED, L* FITTED. Footings never pooled. Adopts nothing; changes no gate word.
"""
import hashlib, importlib.util, json, os, re, subprocess, sys, time

ID, V1ID = "SPN2", "SPN1"
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT)
V1DIR = os.path.join(ROOT, "closure_2026_12_10/SPN1_derivation_spine_note_DRAFT")
PDF = os.path.join(HERE, "SPN2_spine_note_2026.pdf"); ZIP = os.path.join(HERE, "SPN2_archive_2026.zip")
META = os.path.join(HERE, ID + "_zenodo_metadata.json"); MANI = os.path.join(HERE, ID + "_archive_manifest.json")
RECEIPT = os.path.join(HERE, ID + "_record.json")
AUDIT = os.path.join(HERE, ID + "_audit.py")
HELP = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record", "DR4REC1_zenodo_publish.py")
COMMITTED = (os.path.basename(PDF), os.path.basename(ZIP), ID + "_zenodo_metadata.json", ID + "_archive_manifest.json",
             ID + "_facts.json", ID + "_build.out", ID + "_audit.out")
DECISION_DIR = "closure_2026_12_11"
V1REC = json.load(open(os.path.join(V1DIR, V1ID + "_record.json")))
REC = int(V1REC["deposition_id"])                                     # the version-1 deposition (latest version)
V1FILES = {f["name"] for f in V1REC.get("files", [])}
RELATED = tuple(r["identifier"] for r in json.load(open(os.path.join(V1DIR, V1ID + "_zenodo_metadata.json")))["metadata"].get("related_identifiers", []))
_spec = importlib.util.spec_from_file_location(ID.lower() + "build", os.path.join(HERE, ID + "_build.py")); _B = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_B)
LANES = {pre: d for pre, (d, _) in _B.LANES.items()}


def src_of(name):
    for pre, path in LANES.items():
        if name.startswith(pre): return path + name[len(pre):]
    return f"{REL}/{name}"

AFFIRM = re.compile(("^(?:[-*][ \\t]*)?DECISION: publish the note %s on Zenodo\\.?[ \\t]*$" % ID).encode(), re.M)
NEGATE = re.compile(rb"(?:do not|don't|dont|not|never|no longer)\s+(?:yet\s+)?(?:publish|deposit|upload)|\bno (?:publication|deposit)\b|\bhold off\b|\bwithdraw|\bwait\b|\bnot yet\b|\bcancel|\brevoke|\brescind", re.I)


def refuse(msg): sys.exit("REFUSED: " + msg + " -- Zenodo not contacted, token not read")
def md5(p): return hashlib.md5(open(p, "rb").read()).hexdigest()
def _git(*a): return subprocess.run(["git", "-C", ROOT] + list(a), capture_output=True, text=True)
def ref_bytes(ref, rel):
    r = subprocess.run(["git", "-C", ROOT, "show", f"{ref}:{rel}"], capture_output=True); return r.stdout if r.returncode == 0 else None
def head_bytes(rel): return ref_bytes("HEAD", rel)


def committed_as_on_disk(rel, disk):
    """HEAD's copy equals the disk bytes; for a Git LFS pointer, its oid and size must equal the disk file's."""
    hb = head_bytes(rel)
    if hb is not None and hb.startswith(b"version https://git-lfs.github" b".com/spec/v1"):
        ptr = dict(l.split(" ", 1) for l in hb.decode().splitlines() if " " in l)
        return ptr.get("oid") == "sha256:" + hashlib.sha256(disk).hexdigest() and ptr.get("size") == str(len(disk))
    return hb == disk


def read_decision(perm):
    hb = head_bytes(perm)
    disk = open(os.path.join(ROOT, perm), "rb").read() if os.path.isfile(os.path.join(ROOT, perm)) else None
    hist = _git("log", "--format=%H", "--", perm).stdout.split()
    add = _git("log", "--diff-filter=A", "--format=%H", "--", perm).stdout.split()
    commits = [(h, _git("show", "--name-only", "--format=", h).stdout.split()) for h in hist]
    kit_last = _git("log", "-1", "--format=%H", "--", REL).stdout.strip()
    after = bool(add and kit_last and add[-1] != kit_last and _git("merge-base", "--is-ancestor", kit_last, add[-1]).returncode == 0)
    return dict(head=hb, disk=disk, add_files=(commits[-1][1] if commits else None), commits=commits, after_kit=after)


def kit_date():
    out = _git("log", "-1", "--format=%cs", "--", REL).stdout.strip()
    return out or "9999-12-31"


def decision_gate(perm, dec, kdate):
    b = dec["head"]
    if b is None or dec["disk"] is None: refuse(f"the decision file {perm!r} is not committed at HEAD")
    if dec["disk"] != b: refuse("the decision file differs from its committed copy")
    m = re.fullmatch(r"CARLS_DECISION_(20\d\d-\d\d-\d\d)[A-Za-z0-9_.-]*\.md", os.path.basename(perm))
    if not m: refuse("the decision file is not a dated decision of Carl (CARLS_DECISION_YYYY-MM-DD...md)")
    if not os.path.basename(perm).endswith(f"_{ID}_ZENODO.md"): refuse(f"the decision file's name does not end _{ID}_ZENODO.md")
    if os.path.dirname(os.path.normpath(perm)) != DECISION_DIR: refuse(f"the decision file is not in {DECISION_DIR}/")
    if NEGATE.search(b): refuse("the decision file negates publishing")
    n = len(AFFIRM.findall(b))
    if n == 0: refuse(f"the decision file does not carry the line 'DECISION: publish the note {ID} on Zenodo'")
    if n != 1: refuse("the decision line appears more than once")
    if m.group(1) < kdate: refuse(f"the decision is dated {m.group(1)}, before the kit ({kdate})")
    if dec["add_files"] != [perm]: refuse("the decision file was not committed by itself")
    if not dec.get("commits") or any(files != [perm] for _, files in dec["commits"]): refuse("a commit that touched the decision file also touched other files")
    if not dec.get("after_kit"): refuse("the decision was not committed after the kit's last commit (history order)")
    return "new version"


def gates(argv):
    if ("--check" in argv) == ("--publish" in argv): refuse("say exactly one of --check / --publish")
    if "--decision-recorded" not in argv: refuse("no --decision-recorded <committed decision file>")
    i = argv.index("--decision-recorded")
    if i + 1 >= len(argv) or argv[i + 1].startswith("--"): refuse("--decision-recorded needs a path")
    perm = argv[i + 1]
    if "--resume" in argv:
        j = argv.index("--resume")
        if j + 1 >= len(argv) or not re.fullmatch(r"\d{1,12}", argv[j + 1]): refuse("--resume needs a deposition id (digits)")
    decision_gate(perm, read_decision(perm), kit_date())
    if os.path.exists(RECEIPT) and "--resume" not in argv: refuse(f"{ID}_record.json exists: already published (run once)")
    if not V1REC.get("doi") or not V1REC.get("conceptdoi"): refuse("the version-1 receipt carries no DOI / concept DOI")
    bo = os.path.join(HERE, ID + "_build.out")
    lines = [l for l in open(bo).read().splitlines() if l.strip()] if os.path.exists(bo) else []
    if not lines or lines[-1] != "BUILD: FINAL": refuse("the build is not FINAL")
    for p in (PDF, ZIP):
        if f"md5 {os.path.basename(p)} {md5(p)}" not in lines: refuse(f"{os.path.basename(p)} is not the file the build made")
    r = subprocess.run([sys.executable, "-I", "-B", AUDIT], capture_output=True, text=True, cwd=ROOT)
    last = [l for l in r.stdout.splitlines() if l.strip()][-1:] or [""]
    if r.returncode != 0 or not last[0].startswith("AUDIT: PASS"): refuse(f"the audit does not pass ({last[0]!r})")
    man = json.load(open(MANI))
    for fn in COMMITTED:
        if not committed_as_on_disk(f"{REL}/{fn}", open(os.path.join(HERE, fn), "rb").read()): refuse(f"{fn} is not committed at HEAD as it is on disk")
    pin = open(os.path.join(HERE, ID + "_pin.txt")).read().split()[0]
    if not re.fullmatch(r"[0-9a-f]{7,40}", pin): refuse("the pin file does not start with a commit")
    for ref in ("HEAD", "origin/main"):
        if _git("merge-base", "--is-ancestor", pin, ref).returncode != 0: refuse(f"the pin {pin} is not an ancestor of {ref}")
    for name, h in man["archived"].items():
        src = src_of(name)
        if src.startswith(REL + "/"):                                 # the kit's own files: HEAD's committed copy
            if hashlib.sha256(head_bytes(src) or b"").hexdigest() != h: refuse(f"{name} in the archive is not the committed copy at HEAD")
        else:                                                         # record files: the copy at the pin
            if hashlib.sha256(ref_bytes(pin, src) or b"").hexdigest() != h: refuse(f"{name} in the archive is not the record's copy at the pin {pin}")
    for name, h in man["deposit"].items():
        if hashlib.sha256(open(os.path.join(HERE, name), "rb").read()).hexdigest() != h: refuse(f"{name} differs from the manifest")
    meta = json.load(open(META))
    rel_ids = {r_["identifier"] for r_ in meta["metadata"].get("related_identifiers", [])}
    if f"NEW VERSION of record {REC}" not in meta["built_from"]["record"]: refuse(f"the metadata does not declare a new version of record {REC}")
    if str(meta["metadata"].get("version")) != "2.0": refuse("the metadata's version is not 2.0")
    if not set(RELATED) <= rel_ids: refuse("the metadata dropped a related identifier of version 1")
    if {os.path.basename(PDF), os.path.basename(ZIP)} & V1FILES: refuse("a deposit file has the name of a version-1 file")
    return meta["metadata"], perm


def resume_check(dep, new_names):
    """Before any upload on --resume: an unpublished draft holding only this record's files or inherited version-1 files."""
    if dep.get("submitted"): sys.exit("REFUSED (resume): the deposition to resume is already published -- nothing uploaded")
    got = {f.get("filename") for f in dep.get("files", [])}
    if not got <= set(new_names) | V1FILES: sys.exit(f"REFUSED (resume): the deposition to resume holds other files: {sorted(got)} -- nothing uploaded")
    return True


def helpers():
    spec = importlib.util.spec_from_file_location("dr4rec1pub", HELP); P = importlib.util.module_from_spec(spec); spec.loader.exec_module(P)
    return P


def _listing(req, BASE, tok, dep_id):
    st, d = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
    return d.get("files", []) if st == 200 else None


def _server_files(req, BASE, tok, dep_id):
    fl = _listing(req, BASE, tok, dep_id) or []
    return {f["filename"]: (f.get("checksum", "").replace("md5:", ""), f.get("filesize")) for f in fl}


def publish(meta, perm):
    P = helpers(); req, BASE = P.req, P.BASE
    tok = P.token()                                    # read where Carl keeps it; never printed
    new = {os.path.basename(p): (md5(p), os.path.getsize(p)) for p in (PDF, ZIP)}
    if "--resume" in sys.argv:
        dep_id = sys.argv[sys.argv.index("--resume") + 1]
        st, dep = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        if st != 200: sys.exit(f"cannot fetch draft {dep_id} [{st}]")
        resume_check(dep, list(new))
    else:
        st, nv = req("POST", f"{BASE}/deposit/depositions/{REC}/actions/newversion", tok, tries=1)
        if st not in (200, 201): sys.exit(f"newversion failed [{st}]: {str(nv)[:300]}")
        st, dep = req("GET", nv["links"]["latest_draft"], tok, tries=6)
        if st != 200: sys.exit(f"cannot fetch the new-version draft [{st}]")
        dep_id = dep["id"]
        if dep.get("submitted"): sys.exit(f"the new-version draft {dep_id} reads as published -- stopping")
    print(f"new-version draft {dep_id} of record {REC}; rerun with --resume {dep_id} if anything below fails")
    bucket = dep["links"]["bucket"]
    fl = _listing(req, BASE, tok, dep_id)
    if fl is None: sys.exit(f"cannot list the draft's files; rerun with --resume {dep_id}")
    for f in fl:                                       # inherited version-1 files, and stale copies of ours, go first
        fn = f.get("filename")
        if fn not in new or (f.get("checksum", "").replace("md5:", ""), f.get("filesize")) != new[fn]:
            st, _ = req("DELETE", f"{BASE}/deposit/depositions/{dep_id}/files/{f['id']}", tok, tries=4)
            print(f"removed from the draft: {fn} [{st}]")
    for p in (PDF, ZIP):
        fn = os.path.basename(p)
        if _server_files(req, BASE, tok, dep_id).get(fn) == new[fn]: print(f"already on server: {fn}"); continue
        st, _ = req("PUT", f"{bucket}/{fn}", tok, raw=open(p, "rb").read(), ctype="application/octet-stream", tries=1)
        for _ in range(6):
            if _server_files(req, BASE, tok, dep_id).get(fn) == new[fn]: break
            time.sleep(3)
        else: sys.exit(f"upload of {fn} not acknowledged (PUT {st}); rerun with --resume {dep_id}")
        print(f"uploaded {fn} ({new[fn][1]} bytes, md5 {new[fn][0]})")
    got = _server_files(req, BASE, tok, dep_id)
    if got != new: sys.exit(f"draft file list {sorted(got)} is not exactly {sorted(new)} with equal checksums -- refusing to publish; rerun with --resume {dep_id}")
    st, md = req("PUT", f"{BASE}/deposit/depositions/{dep_id}", tok, data={"metadata": meta}, tries=6)
    if st not in (200, 201): sys.exit(f"metadata failed [{st}]: {str(md)[:300]}; rerun with --resume {dep_id}")
    st, pub = req("POST", f"{BASE}/deposit/depositions/{dep_id}/actions/publish", tok, tries=1)
    if st not in (200, 202):
        vst, vd = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        if vst == 200 and vd.get("submitted"): pub = vd
        else: sys.exit(f"NOT published [{st}]: {str(pub)[:300]}; rerun with --resume {dep_id}")
    after = _server_files(req, BASE, tok, dep_id); same = after == new
    doi = pub.get("doi") or pub.get("metadata", {}).get("doi")
    cdoi = pub.get("conceptdoi")
    print(f"PUBLISHED  DOI = {doi}  deposition {dep_id}  (new version of {V1REC['doi']}; concept DOI {cdoi}); " +
          ("every file's md5 and size read back equal" if same else "WARNING: read-back differs; tell Carl") +
          ("" if cdoi == V1REC.get("conceptdoi") else "; WARNING: the concept DOI differs from version 1's; tell Carl"))
    json.dump(dict(record=f"{ID}: version 2.0 of the note published as {V1ID} (new version of deposition {REC})", deposition_id=int(dep_id),
                   doi=doi, conceptdoi=cdoi, version="2.0", new_version_of=V1REC["doi"], permission=perm, related=list(RELATED),
                   files=[dict(name=k, md5=v[0], bytes=v[1]) for k, v in sorted(after.items())], read_back_equal=same,
                   concept_doi_equal=(cdoi == V1REC.get("conceptdoi")),
                   line="kappa = 1/2 FITTED, 5.41 FITTED, L* FITTED. Footings never pooled. Adopts nothing."),
              open(RECEIPT, "w"), indent=1)


if __name__ == "__main__":
    meta, perm = gates(sys.argv[1:])
    if "--check" in sys.argv: print("--check: gates passed; Zenodo not contacted, token not read"); sys.exit(0)
    publish(meta, perm)
