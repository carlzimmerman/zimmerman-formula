#!/usr/bin/env python3
"""OORT1E deposit kit (DRAFT, NOT FILED), step 3: file the Oort erratum on Zenodo, in ONE of two modes, only on the owner's
recorded decision. Never run without that decision. Nothing in this kit has run it.

The decision file must be a dated owner decision (file name OWNER_DECISION_YYYY-MM-DD*.md), dated not before the commit that
holds this kit's PDF, committed by itself (its adding commit touches that one file), with no negation of filing or publishing
anywhere in it, and it must carry exactly one of these two lines (a line of its own):

    DECISION: file the Oort erratum as version 2 of 10.5281/zenodo.21966645
    DECISION: publish the Oort erratum as a standalone record

The line chooses the mode:
- version 2: the repository's new-version flow (closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_publish.py): POST
  actions/newversion on the version-1 deposition; the draft must hold exactly the four version-1 files with the md5 and size
  Zenodo listed for them (OORT1E_version2_plan.json); the erratum PDF and the archive are added; the draft is read back as
  exactly those six files; the metadata (OORT1E.zenodo_v2.json) is set; publish; read back. No version-1 file is ever deleted
  or replaced: this script has no delete call.
- standalone: a new record (OORT1E.zenodo_standalone.json) whose metadata relate it to 10.5281/zenodo.21966646; files: the
  erratum PDF and the archive.

  python3 -B OORT1E_publish.py --owner-permission-recorded <committed decision file> --check     gates only; no network; token not read
  python3 -B OORT1E_publish.py --owner-permission-recorded <committed decision file> --publish   gates, then Zenodo; token read, never printed
  ... --publish --resume <draft id>                                                             finish a draft this script created

Gates (all before any import of the HTTP helpers or any token read): the decision gate (every commit that touched the
decision file touched only it; its adding commit descends from the kit's last commit; D12); --resume carries an id; OORT1E_build.out ends "BUILD: FINAL";
the PDF's and archive's md5 equal those the build printed; the audit re-runs here and must end "AUDIT: PASS"; every deposit
file and every kit file in the archive is committed at HEAD byte for byte; no receipt exists yet (run once); the mode's plan
and metadata check out. Token mechanism: the HTTP helpers and token() of
closure_2026_11_15/DR4REC1_gaia_dr4_predata_record/DR4REC1_zenodo_publish.py, imported read-only, only inside publish_*().
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import hashlib, importlib.util, json, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT)
PDF = os.path.join(HERE, "OORT1E_oort_erratum_2026.pdf"); ZIP = os.path.join(HERE, "OORT1E_archive_2026.zip")
META = {"v2": os.path.join(HERE, "OORT1E.zenodo_v2.json"), "standalone": os.path.join(HERE, "OORT1E.zenodo_standalone.json")}
PLAN = os.path.join(HERE, "OORT1E_version2_plan.json"); MANI = os.path.join(HERE, "OORT1E_archive_manifest.json")
RECEIPT = {"v2": os.path.join(HERE, "OORT1E_record_v2.json"), "standalone": os.path.join(HERE, "OORT1E_record_standalone.json")}
HELP = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record", "DR4REC1_zenodo_publish.py")
COMMITTED = ("OORT1E_oort_erratum_2026.pdf", "OORT1E_archive_2026.zip", "OORT1E.zenodo_v2.json", "OORT1E.zenodo_standalone.json",
             "OORT1E_version2_plan.json", "OORT1E_archive_manifest.json", "OORT1E.lean", "OORT1E_facts.json", "OORT1E_build.out", "OORT1E_audit.out")
V1_DEP, V1_DOI, V1_CONCEPT = 21966646, "10.5281/zenodo.21966646", "10.5281/zenodo.21966645"

AFFIRM = {"v2": re.compile(rb"^[ \t]*(?:[-*][ \t]*)?DECISION: file the Oort erratum as version 2 of 10\.5281/zenodo\.21966645\.?[ \t]*$", re.M),
          "standalone": re.compile(rb"^[ \t]*(?:[-*][ \t]*)?DECISION: publish the Oort erratum as a standalone record\.?[ \t]*$", re.M)}
NEGATE = re.compile(rb"(?:do not|don't|dont|not|never|no longer)\s+(?:yet\s+)?(?:file|publish|deposit)|\bno (?:filing|publication|deposit)\b|\bhold off\b|\bwithdraw", re.I)


def refuse(msg): sys.exit("REFUSED: " + msg + " -- Zenodo not contacted, token not read")
def md5(p): return hashlib.md5(open(p, "rb").read()).hexdigest()
def head_bytes(rel):
    r = subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{rel}"], capture_output=True); return r.stdout if r.returncode == 0 else None


def committed_as_on_disk(rel, disk):
    """HEAD's copy equals the disk bytes; for a Git LFS pointer (the archive zip), its oid and size must equal the disk file's."""
    hb = head_bytes(rel)
    if hb is not None and hb.startswith(b"version https://git-lfs.github.com/spec/v1"):
        ptr = dict(l.split(" ", 1) for l in hb.decode().splitlines() if " " in l)
        return ptr.get("oid") == "sha256:" + hashlib.sha256(disk).hexdigest() and ptr.get("size") == str(len(disk))
    return hb == disk


def _git(*a): return subprocess.run(["git", "-C", ROOT] + list(a), capture_output=True, text=True)


def read_decision(perm):
    """The decision file: its bytes at HEAD and on disk; the files touched by EVERY commit that touched it (D12, S12 i);
    whether its adding commit descends from the kit's last commit (S12 ii)."""
    hb = head_bytes(perm)
    disk = open(os.path.join(ROOT, perm), "rb").read() if os.path.isfile(os.path.join(ROOT, perm)) else None
    hist = _git("log", "--format=%H", "--", perm).stdout.split()
    add = _git("log", "--diff-filter=A", "--format=%H", "--", perm).stdout.split()
    commits = [(h, _git("show", "--name-only", "--format=", h).stdout.split()) for h in hist]
    kit_last = _git("log", "-1", "--format=%H", "--", REL).stdout.strip()
    after = bool(add and kit_last and add[-1] != kit_last and _git("merge-base", "--is-ancestor", kit_last, add[-1]).returncode == 0)
    return dict(head=hb, disk=disk, add_files=(commits[-1][1] if commits else None), commits=commits, after_kit=after)


def kit_date():
    out = subprocess.run(["git", "-C", ROOT, "log", "-1", "--format=%cs", "--", os.path.relpath(PDF, ROOT)], capture_output=True, text=True).stdout.strip()
    return out or "9999-12-31"


def decision_gate(perm, dec, kdate):
    """Returns the mode ('v2' or 'standalone') the decision names, or refuses."""
    b = dec["head"]
    if b is None or dec["disk"] is None: refuse(f"the decision file {perm!r} is not committed at HEAD")
    if dec["disk"] != b: refuse("the decision file differs from its committed copy")
    m = re.fullmatch(r"OWNER_DECISION_(20\d\d-\d\d-\d\d)[A-Za-z0-9_.-]*\.md", os.path.basename(perm))
    if not m: refuse("the decision file is not a dated owner decision (OWNER_DECISION_YYYY-MM-DD...md)")
    if NEGATE.search(b): refuse("the decision file negates filing or publishing")
    hits = {k: len(p_.findall(b)) for k, p_ in AFFIRM.items()}
    if sum(hits.values()) == 0: refuse("the decision file carries neither decision line")
    if hits["v2"] and hits["standalone"]: refuse("the decision file carries both decision lines")
    if sum(hits.values()) != 1: refuse("the decision line appears more than once")
    if m.group(1) < kdate: refuse(f"the decision is dated {m.group(1)}, before the kit ({kdate})")
    if dec["add_files"] != [perm]: refuse("the decision file was not committed by itself")
    if not dec.get("commits") or any(files != [perm] for _, files in dec["commits"]): refuse("a commit that touched the decision file also touched other files")
    if not dec.get("after_kit"): refuse("the decision was not committed after the kit's last commit (history order)")
    return "v2" if hits["v2"] else "standalone"


def gates(argv):
    if ("--check" in argv) == ("--publish" in argv): refuse("say exactly one of --check / --publish")
    if "--owner-permission-recorded" not in argv: refuse("no --owner-permission-recorded <committed decision file>")
    i = argv.index("--owner-permission-recorded")
    if i + 1 >= len(argv) or argv[i + 1].startswith("--"): refuse("--owner-permission-recorded needs a path")
    perm = argv[i + 1]
    if "--resume" in argv:
        j = argv.index("--resume")
        if j + 1 >= len(argv) or not re.fullmatch(r"\d{1,12}", argv[j + 1]): refuse("--resume needs a deposition id (digits)")
    mode = decision_gate(perm, read_decision(perm), kit_date())
    if os.path.exists(RECEIPT[mode]) and "--resume" not in argv: refuse(f"{os.path.basename(RECEIPT[mode])} exists: already filed (run once)")
    if os.path.exists(RECEIPT["v2" if mode == "standalone" else "standalone"]): refuse("the erratum was already filed in the other mode")
    bo = os.path.join(HERE, "OORT1E_build.out")
    lines = [l for l in open(bo).read().splitlines() if l.strip()] if os.path.exists(bo) else []
    if not lines or lines[-1] != "BUILD: FINAL": refuse("the build is not FINAL")
    for p in (PDF, ZIP):
        if f"md5 {os.path.basename(p)} {md5(p)}" not in lines: refuse(f"{os.path.basename(p)} is not the file the build made")
    r = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "OORT1E_audit.py")], capture_output=True, text=True, cwd=ROOT)
    last = [l for l in r.stdout.splitlines() if l.strip()][-1:] or [""]
    if r.returncode != 0 or not last[0].startswith("AUDIT: PASS"): refuse(f"the audit does not pass ({last[0]!r})")
    man = json.load(open(MANI))
    for fn in COMMITTED:
        if not committed_as_on_disk(f"{REL}/{fn}", open(os.path.join(HERE, fn), "rb").read()): refuse(f"{fn} is not committed at HEAD as it is on disk")
    for rel in man["kit_files"]:
        if rel in man["archived"] and hashlib.sha256(head_bytes(rel) or b"").hexdigest() != man["archived"][rel]:
            refuse(f"{rel} in the archive is not the committed copy at HEAD")
    meta = json.load(open(META[mode]))
    plan = json.load(open(PLAN))
    if mode == "v2":
        if plan.get("deleted") != [] or len(plan["inherited_from_version_1"]) != 4: refuse("the version-2 plan must inherit the four version-1 files and delete none")
        for f_ in plan["inherited_from_version_1"]:
            lp = os.path.join(ROOT, plan["local_copies_of_version_1_files"][f_["name"]])
            if md5(lp) != f_["md5"] or os.path.getsize(lp) != f_["size"]: refuse(f"the local copy of {f_['name']} is not the version-1 file")
        if {os.path.basename(PDF), os.path.basename(ZIP)} & {f_["name"] for f_ in plan["inherited_from_version_1"]}: refuse("a new file name collides with a version-1 file")
        if not meta["metadata"]["version"].startswith("v2") or str(V1_DEP) not in meta["built_from"]["record"]: refuse("the metadata is not version 2 of the August record")
    else:
        if "not a new version" not in meta["built_from"]["record"] or not any(r_["identifier"] == V1_DOI for r_ in meta["metadata"].get("related_identifiers", [])):
            refuse("the standalone metadata does not declare a new record related to the August DOI")
    return mode, meta["metadata"], plan, perm


def resume_check(mode, dep, inherited_names, new_names):
    """Before any upload on --resume (S12 iii): the deposition must be an unpublished draft of THIS record."""
    if dep.get("submitted"): refuse_after_token("the deposition to resume is already published")
    got = {f.get("filename") for f in dep.get("files", [])}
    if mode == "v2":
        if str(dep.get("conceptrecid")) != V1_CONCEPT.rsplit(".", 1)[1]: refuse_after_token("the deposition to resume is not a draft of concept " + V1_CONCEPT)
        if not got <= set(inherited_names) | set(new_names): refuse_after_token(f"the deposition to resume holds other files: {sorted(got)}")
    else:
        if str(dep.get("conceptrecid") or "") == V1_CONCEPT.rsplit(".", 1)[1]: refuse_after_token("standalone mode cannot resume a draft of the August concept")
        if not got <= set(new_names): refuse_after_token(f"the deposition to resume holds other files: {sorted(got)}")
    return True


def refuse_after_token(msg): sys.exit("REFUSED (resume): " + msg + " -- nothing uploaded")


def latest_is_version_1(status, record):
    """D14. Zenodo's links.latest on a deposition is a pointer address (.../records/<id>/versions/latest), so it is resolved
    and the record it returns is compared with version 1: status 200, record id 21966646, concept 21966645."""
    if status != 200 or not isinstance(record, dict): return False
    concept = V1_CONCEPT.rsplit(".", 1)[1]
    return str(record.get("id")) == str(V1_DEP) and (str(record.get("conceptrecid")) == concept or record.get("conceptdoi") == V1_CONCEPT)


def helpers():
    spec = importlib.util.spec_from_file_location("dr4rec1pub", HELP); P = importlib.util.module_from_spec(spec); spec.loader.exec_module(P)
    return P


def _server_files(req, BASE, tok, dep_id):
    st, d = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
    return {f["filename"]: (f.get("checksum", "").replace("md5:", ""), f.get("filesize")) for f in d.get("files", [])} if st == 200 else {}


def _finish(req, BASE, tok, dep_id, meta, local, record, perm, extra):
    got = _server_files(req, BASE, tok, dep_id)
    if got != local: sys.exit(f"draft file list {sorted(got)} is not exactly {sorted(local)} with equal checksums -- refusing to publish; rerun with --resume {dep_id}")
    print("read back (draft): " + "; ".join(f"{k} md5 {v[0]} {v[1]} bytes, equal" for k, v in sorted(got.items())))
    st, _ = req("PUT", f"{BASE}/deposit/depositions/{dep_id}", tok, data={"metadata": meta}, tries=6)
    if st not in (200, 201): sys.exit(f"metadata failed [{st}]; rerun with --resume {dep_id}")
    st, pub = req("POST", f"{BASE}/deposit/depositions/{dep_id}/actions/publish", tok, tries=1)
    if st not in (200, 202):
        vst, vd = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        if vst == 200 and vd.get("submitted"): pub = vd
        else: sys.exit(f"NOT published [{st}]; rerun with --resume {dep_id}")
    after = _server_files(req, BASE, tok, dep_id); same = after == local
    print("read back (published): every file's md5 and size equal" if same else f"WARNING: published files {after} differ from {local}; tell the owner")
    doi = pub.get("doi") or pub.get("metadata", {}).get("doi")
    print(f"FILED  DOI = {doi}  deposition {dep_id}")
    json.dump(dict(record=record, deposition_id=int(dep_id), doi=doi, conceptdoi=pub.get("conceptdoi"), permission=perm,
                   files=[dict(name=k, md5=v[0], bytes=v[1]) for k, v in sorted(after.items())], read_back_equal=same, **extra,
                   line="kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."),
              open(RECEIPT["v2" if "version 2" in record else "standalone"], "w"), indent=1)


def _upload(req, BASE, tok, dep, dep_id, local_new):
    for p in (PDF, ZIP):
        fn = os.path.basename(p)
        if _server_files(req, BASE, tok, dep_id).get(fn) == local_new[fn]: print(f"already on server: {fn}"); continue
        st, _ = req("PUT", f"{dep['links']['bucket']}/{fn}", tok, raw=open(p, "rb").read(), ctype="application/octet-stream", tries=1)
        if _server_files(req, BASE, tok, dep_id).get(fn) != local_new[fn]: sys.exit(f"upload of {fn} not confirmed (PUT {st}); rerun with --resume {dep_id}")
        print(f"uploaded {fn} ({local_new[fn][1]} bytes, md5 {local_new[fn][0]})")


def publish_v2(meta, plan, perm):
    P = helpers(); req, BASE = P.req, P.BASE
    tok = P.token()                                    # read where the owner keeps it; never printed
    inherited = {f_["name"]: (f_["md5"], f_["size"]) for f_ in plan["inherited_from_version_1"]}
    new = {os.path.basename(p): (md5(p), os.path.getsize(p)) for p in (PDF, ZIP)}
    if "--resume" in sys.argv:
        dep_id = sys.argv[sys.argv.index("--resume") + 1]
        st, dep = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        if st != 200: sys.exit(f"cannot fetch draft {dep_id} [{st}]")
        resume_check("v2", dep, list(inherited), list(new))
    else:
        st, v1 = req("GET", f"{BASE}/deposit/depositions/{V1_DEP}", tok, tries=6)
        if st != 200 or not v1.get("submitted") or v1.get("conceptdoi") != V1_CONCEPT or v1.get("doi") != V1_DOI:
            sys.exit(f"version 1 (deposition {V1_DEP}) is not the published record of concept {V1_CONCEPT} [{st}]")
        if _server_files(req, BASE, tok, V1_DEP) != inherited: sys.exit("version 1's files on Zenodo are not the four the plan lists -- refusing")
        latest = (v1.get("links") or {}).get("latest", "")
        if latest:                                         # D14: resolve the pointer, then compare the record with version 1
            st, lat = req("GET", latest, tok, tries=6)
            if not latest_is_version_1(st, lat):
                got = lat.get("id") if isinstance(lat, dict) else None
                sys.exit(f"version 1 is not the latest version of the concept ({latest} resolves to record {got} [{st}]) -- tell the owner")
        st, nv = req("POST", f"{BASE}/deposit/depositions/{V1_DEP}/actions/newversion", tok, tries=1)
        if st not in (200, 201): sys.exit(f"newversion failed [{st}]")
        st, dep = req("GET", nv["links"]["latest_draft"], tok, tries=6)
        if st != 200: sys.exit(f"cannot fetch the new-version draft [{st}]")
        dep_id = dep["id"]
        if _server_files(req, BASE, tok, dep_id) != inherited:
            sys.exit(f"the new-version draft {dep_id} does not hold exactly the four version-1 files -- refusing (nothing is deleted; tell the owner)")
    print(f"draft {dep_id} (version 2, new version of deposition {V1_DEP}); rerun with --resume {dep_id} if anything below fails")
    _upload(req, BASE, tok, dep, dep_id, new)
    got = _server_files(req, BASE, tok, dep_id)
    for k, v in inherited.items():
        if got.get(k) != v: sys.exit(f"inherited version-1 file {k} missing or not its deposited md5 -- refusing")
    _finish(req, BASE, tok, dep_id, meta, dict(inherited, **new), "Oort erratum, version 2 of the August record", perm,
            dict(new_version_of=dict(deposition_id=V1_DEP, doi=V1_DOI, conceptdoi=V1_CONCEPT)))


def publish_standalone(meta, perm):
    P = helpers(); req, BASE = P.req, P.BASE
    tok = P.token()                                    # read where the owner keeps it; never printed
    new = {os.path.basename(p): (md5(p), os.path.getsize(p)) for p in (PDF, ZIP)}
    if "--resume" in sys.argv:
        dep_id = sys.argv[sys.argv.index("--resume") + 1]
        st, dep = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        if st != 200: sys.exit(f"cannot fetch draft {dep_id} [{st}]")
        resume_check("standalone", dep, [], list(new))
    else:
        st, dep = req("POST", f"{BASE}/deposit/depositions", tok, data={})
        if st not in (200, 201): sys.exit(f"create failed [{st}]")
        dep_id = dep["id"]
    print(f"draft {dep_id} (new standalone record); rerun with --resume {dep_id} if anything below fails")
    _upload(req, BASE, tok, dep, dep_id, new)
    _finish(req, BASE, tok, dep_id, meta, new, "Oort erratum, standalone record", perm, dict(related_to=V1_DOI))


if __name__ == "__main__":
    mode, meta, plan, perm = gates(sys.argv[1:])
    if "--check" in sys.argv: print(f"--check: gates passed for mode {mode}; Zenodo not contacted, token not read"); sys.exit(0)
    publish_v2(meta, plan, perm) if mode == "v2" else publish_standalone(meta, perm)
