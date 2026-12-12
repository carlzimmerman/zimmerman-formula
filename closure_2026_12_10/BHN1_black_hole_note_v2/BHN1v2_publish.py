#!/usr/bin/env python3
"""BHN1 version 2 kit: publish version 2 of the BHN1 note on Zenodo as a NEW VERSION of version 1's concept record,
only on Carl's recorded decision, and only when the lead runs it. Adapted from
../BHN1_black_hole_note_DRAFT/BHN1_publish.py (left untouched); the gates are unchanged in logic except the names, the
decision line ("DECISION: publish version 2 of the note BHN1 on Zenodo"), the decision file's name ending
(_BHN1_V2_ZENODO.md) and the record kind (new version of the concept record, isNewVersionOf version 1's DOI).

DRY-RUN ONLY in this kit: DRY_RUN_ONLY below is True, so --publish refuses before any network call. The lead sets it
to False, in a commit of its own, only after Carl's go in the lead chat is recorded in the decision file.

  python3 -B BHN1v2_publish.py --dry-run                                                     gates that need no decision; prints the plan
  python3 -B BHN1v2_publish.py --owner-permission-recorded <committed decision file> --check gates; no network; token not read
  python3 -B BHN1v2_publish.py --owner-permission-recorded <committed decision file> --publish   (refused while DRY_RUN_ONLY)

Zenodo's new-version flow (what --publish would do): POST deposit/depositions/<version 1's deposition id>/actions/newversion;
open the draft named by links.latest_draft; delete the files the draft inherited from version 1; upload the version-2 PDF
and archive; check every file's md5 and size read back; PUT the metadata (version 2.0, related identifiers: FCN1
continues, version 1 isNewVersionOf); POST .../actions/publish; write BHN1v2_record.json.

Carl's decision (2026-12-11). kappa = 1/2 FITTED, 5.41 FITTED, L* FITTED. Footings never pooled. Adopts nothing;
changes no gate word.
"""
import hashlib, importlib.util, json, os, re, subprocess, sys

DRY_RUN_ONLY = True

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT)
PDF = os.path.join(HERE, "BHN1v2_black_hole_note_2026.pdf"); ZIP = os.path.join(HERE, "BHN1v2_archive_2026.zip")
META = os.path.join(HERE, "BHN1v2_zenodo_metadata.json"); MANI = os.path.join(HERE, "BHN1v2_archive_manifest.json")
RECEIPT = os.path.join(HERE, "BHN1v2_record.json")
V1REC = os.path.join(ROOT, "closure_2026_12_10", "BHN1_black_hole_note_DRAFT", "BHN1_record.json")
AUDIT = os.path.join(HERE, "BHN1v2_audit.py")
HELP = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record", "DR4REC1_zenodo_publish.py")
COMMITTED = ("BHN1v2_black_hole_note_2026.pdf", "BHN1v2_archive_2026.zip", "BHN1v2_zenodo_metadata.json", "BHN1v2_archive_manifest.json",
             "BHN1v2_facts.json", "BHN1v2_build.out", "BHN1v2_audit.out", "BHN1v2_lean_build.out", "BHN1v2_lean_axioms.out")
DECISION_DIR = "closure_2026_12_10"
_F = json.load(open(os.path.join(HERE, "BHN1v2_facts.json")))["facts"]
RELATED = {_F["fcn_doi"]["value"]: "continues", _F["v1_doi"]["value"]: "isNewVersionOf"}
_spec = importlib.util.spec_from_file_location("bhn1v2build", os.path.join(HERE, "BHN1v2_build.py")); _B = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_B)

AFFIRM = re.compile(rb"^(?:[-*][ \t]*)?DECISION: publish version 2 of the note BHN1 on Zenodo\.?[ \t]*$", re.M)
NEGATE = re.compile(rb"(?:do not|don't|dont|not|never|no longer)\s+(?:yet\s+)?(?:publish|deposit|upload)|\bno (?:publication|deposit)\b|\bhold off\b|\bwithdraw|\bwait\b|\bnot yet\b|\bcancel|\brevoke|\brescind", re.I)


def refuse(msg): sys.exit("REFUSED: " + msg + " -- Zenodo not contacted, token not read")
def md5(p): return hashlib.md5(open(p, "rb").read()).hexdigest()
def _git(*a): return subprocess.run(["git", "-C", ROOT] + list(a), capture_output=True, text=True)
def head_bytes(rel):
    r = subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{rel}"], capture_output=True); return r.stdout if r.returncode == 0 else None


def committed_as_on_disk(rel, disk):
    """HEAD's copy equals the disk bytes; for a Git LFS pointer, its oid and size must equal the disk file's (as version 1's)."""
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


def decision_gate(perm, dec, kdate):
    b = dec["head"]
    if b is None or dec["disk"] is None: refuse(f"the decision file {perm!r} is not committed at HEAD")
    if dec["disk"] != b: refuse("the decision file differs from its committed copy")
    m = re.fullmatch(r"CARLS_DECISION_(20\d\d-\d\d-\d\d)[A-Za-z0-9_.-]*\.md", os.path.basename(perm))
    if not m: refuse("the decision file is not a dated decision of Carl (CARLS_DECISION_YYYY-MM-DD...md)")
    if not os.path.basename(perm).endswith("_BHN1_V2_ZENODO.md"): refuse("the decision file's name does not end _BHN1_V2_ZENODO.md")
    if os.path.dirname(os.path.normpath(perm)) != DECISION_DIR: refuse(f"the decision file is not in {DECISION_DIR}/")
    if NEGATE.search(b): refuse("the decision file negates publishing")
    n = len(AFFIRM.findall(b))
    if n == 0: refuse("the decision file does not carry the line 'DECISION: publish version 2 of the note BHN1 on Zenodo'")
    if n != 1: refuse("the decision line appears more than once")
    if m.group(1) < kdate: refuse(f"the decision is dated {m.group(1)}, before the kit ({kdate})")
    if dec["add_files"] != [perm]: refuse("the decision file was not committed by itself")
    if not dec.get("commits") or any(files != [perm] for _, files in dec["commits"]): refuse("a commit that touched the decision file also touched other files")
    if not dec.get("after_kit"): refuse("the decision was not committed after the kit's last commit (history order)")


def kit_gates():
    """Every gate that needs no decision file: build FINAL, files as built, audit PASS, committed copies, metadata."""
    if os.path.exists(RECEIPT) and "--resume" not in sys.argv: refuse("BHN1v2_record.json exists: already published (run once)")
    bo = os.path.join(HERE, "BHN1v2_build.out")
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
    for name, h in man["archived"].items():
        if hashlib.sha256(head_bytes(man["sources"][name]) or b"").hexdigest() != h: refuse(f"{name} in the archive is not the committed copy at HEAD")
    for name, h in man["deposit"].items():
        if hashlib.sha256(open(os.path.join(HERE, name), "rb").read()).hexdigest() != h: refuse(f"{name} differs from the manifest")
    meta = json.load(open(META))
    rel = {r_["identifier"]: r_["relation"] for r_ in meta["metadata"].get("related_identifiers", [])}
    if rel != RELATED or meta["metadata"].get("version") != "2.0" or "NEW VERSION of the concept record" not in meta["built_from"]["record"]:
        refuse("the metadata does not declare version 2.0, a new version of version 1 that continues FCN1")
    v1 = json.load(open(V1REC))
    if v1.get("doi") != _F["v1_doi"]["value"] or v1.get("conceptdoi") != _F["v1_concept"]["value"]: refuse("version 1's record and the facts disagree")
    return meta["metadata"], v1


def plan(meta, v1):
    return [f"POST deposit/depositions/{v1['deposition_id']}/actions/newversion   (version 1: {v1['doi']}, concept {v1['conceptdoi']})",
            "GET links.latest_draft; DELETE every file the draft inherited from version 1",
            f"PUT {os.path.basename(PDF)} ({os.path.getsize(PDF)} bytes, md5 {md5(PDF)})",
            f"PUT {os.path.basename(ZIP)} ({os.path.getsize(ZIP)} bytes, md5 {md5(ZIP)})",
            "check: the draft holds exactly these two files with these md5 and sizes",
            f"PUT metadata: title {meta['title']!r}, version {meta['version']}, related {meta['related_identifiers']}",
            "POST actions/publish; read back every file's md5 and size; write BHN1v2_record.json"]


def publish(meta, v1, perm):
    if DRY_RUN_ONLY: refuse("this kit's publish script is dry-run only (DRY_RUN_ONLY = True); the lead runs the publish")
    spec = importlib.util.spec_from_file_location("dr4rec1pub", HELP); H = importlib.util.module_from_spec(spec); spec.loader.exec_module(H)
    req, BASE = H.req, H.BASE; tok = H.token()
    new = {os.path.basename(p): (md5(p), os.path.getsize(p)) for p in (PDF, ZIP)}
    def files(dep_id):
        st, d = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        return ({f["filename"]: (f.get("checksum", "").replace("md5:", ""), f.get("filesize")) for f in d.get("files", [])}, d) if st == 200 else ({}, {})
    if "--resume" in sys.argv:
        dep_id = sys.argv[sys.argv.index("--resume") + 1]
    else:
        st, d = req("POST", f"{BASE}/deposit/depositions/{v1['deposition_id']}/actions/newversion", tok, tries=1)
        if st not in (200, 201): sys.exit(f"newversion failed [{st}]")
        dep_id = d["links"]["latest_draft"].rstrip("/").split("/")[-1]
    print(f"draft {dep_id} (new version of {v1['doi']}); rerun with --resume {dep_id} if anything below fails")
    got, dep = files(dep_id)
    if dep.get("submitted"): sys.exit("REFUSED: the draft is already published -- nothing uploaded")
    for f in dep.get("files", []):
        if f["filename"] not in new or (f.get("checksum", "").replace("md5:", ""), f.get("filesize")) != new[f["filename"]]:
            st, _ = req("DELETE", f"{BASE}/deposit/depositions/{dep_id}/files/{f['id']}", tok, tries=3)
            if st not in (200, 204): sys.exit(f"could not remove inherited file {f['filename']} [{st}]; rerun with --resume {dep_id}")
    for p in (PDF, ZIP):
        fn = os.path.basename(p)
        if files(dep_id)[0].get(fn) == new[fn]: print(f"already on server: {fn}"); continue
        st, _ = req("PUT", f"{dep['links']['bucket']}/{fn}", tok, raw=open(p, "rb").read(), ctype="application/octet-stream", tries=1)
        if files(dep_id)[0].get(fn) != new[fn]: sys.exit(f"upload of {fn} not confirmed (PUT {st}); rerun with --resume {dep_id}")
    if files(dep_id)[0] != new: sys.exit(f"draft files are not exactly {sorted(new)}; rerun with --resume {dep_id}")
    st, _ = req("PUT", f"{BASE}/deposit/depositions/{dep_id}", tok, data={"metadata": meta}, tries=6)
    if st not in (200, 201): sys.exit(f"metadata failed [{st}]; rerun with --resume {dep_id}")
    st, pub = req("POST", f"{BASE}/deposit/depositions/{dep_id}/actions/publish", tok, tries=1)
    if st not in (200, 202): sys.exit(f"NOT published [{st}]; rerun with --resume {dep_id}")
    after = files(dep_id)[0]
    doi = pub.get("doi") or pub.get("metadata", {}).get("doi")
    print(f"PUBLISHED  DOI = {doi}  deposition {dep_id}; " + ("every file's md5 and size read back equal" if after == new else "WARNING: read-back differs"))
    json.dump(dict(record="BHN1 note, version 2.0 (new version of " + v1["doi"] + ")", deposition_id=int(dep_id), doi=doi,
                   conceptdoi=pub.get("conceptdoi"), permission=perm, related=RELATED,
                   files=[dict(name=k, md5=v[0], bytes=v[1]) for k, v in sorted(after.items())], read_back_equal=after == new,
                   line="kappa = 1/2 FITTED, 5.41 FITTED, L* FITTED. Footings never pooled. Adopts nothing."), open(RECEIPT, "w"), indent=1)


if __name__ == "__main__":
    a = sys.argv[1:]
    if "--dry-run" in a:
        meta, v1 = kit_gates()
        print("DRY RUN: every gate that needs no decision file passed; Zenodo not contacted, token not read. Plan:")
        for s in plan(meta, v1): print("  " + s)
        sys.exit(0)
    if ("--check" in a) == ("--publish" in a): refuse("say exactly one of --dry-run / --check / --publish")
    if "--owner-permission-recorded" not in a: refuse("no --owner-permission-recorded <committed decision file>")
    i = a.index("--owner-permission-recorded")
    if i + 1 >= len(a) or a[i + 1].startswith("--"): refuse("--owner-permission-recorded needs a path")
    perm = a[i + 1]
    kdate = _git("log", "-1", "--format=%cs", "--", REL).stdout.strip() or "9999-12-31"
    decision_gate(perm, read_decision(perm), kdate)
    meta, v1 = kit_gates()
    if "--check" in a: print("--check: gates passed; Zenodo not contacted, token not read"); sys.exit(0)
    publish(meta, v1, perm)
