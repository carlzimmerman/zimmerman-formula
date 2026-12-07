#!/usr/bin/env python3
"""SBN1 kit (DRAFT, NOT PUBLISHED): publish the SBN1 results note on the SBC1 smooth-screen lane on Zenodo as a NEW
standalone record, only on the owner's recorded decision. Never run without that decision. Nothing in this kit has run it.

The decision file must be a dated owner decision named OWNER_DECISION_YYYY-MM-DD*_SBN1_ZENODO.md in closure_2026_12_07/,
dated not before the kit's last commit, committed by itself (every commit that touched it touched only that file), in a
commit that descends from the kit's last commit, with no negation of publishing anywhere in it, and it must carry exactly
once this line (a line of its own, at the left margin):

    DECISION: publish the note SBN1 on Zenodo

  python3 -B SBN1_publish.py --owner-permission-recorded <committed decision file> --check     gates only; no network; token not read
  python3 -B SBN1_publish.py --owner-permission-recorded <committed decision file> --publish   gates, then Zenodo; token read, never printed
  ... --publish --resume <draft id>                                                            finish a draft this script created

Gates (all before any import of the HTTP helper or any token read): the decision gate; --resume carries a numeric id;
SBN1_build.out ends "BUILD: FINAL"; the PDF's and archive's md5 equal those the build printed; the audit (SBN1_audit.py)
re-runs here and must end "AUDIT: PASS"; every deposit file and every file in the archive is committed at HEAD byte for
byte; no receipt exists yet (run once); the metadata declares a NEW standalone record related to the three earlier DOIs
(ARA2, CLS1, EQN1). Token mechanism: the HTTP helpers and token() of
closure_2026_11_15/DR4REC1_gaia_dr4_predata_record/DR4REC1_zenodo_publish.py, imported read-only, only inside publish().
Copied from closure_2026_12_06/EQN1_one_postulate_and_the_32pi_DRAFT/EQN1_publish.py (itself copied from WBN1's) with its gates unchanged in logic
(names, the decision line, the decision folder, the deposit files and the related DOIs changed) and one gate added: the
decision file's name must end "_SBN1_ZENODO.md". Archive members named SBC1_lane/<file> are the lane's own committed files
(closure_2026_12_07/SBC1_smooth_convex_screen/<file>) and are checked there at HEAD.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import hashlib, importlib.util, json, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT)
PDF = os.path.join(HERE, "SBN1_smooth_screen_note_2026.pdf"); ZIP = os.path.join(HERE, "SBN1_archive_2026.zip")
META = os.path.join(HERE, "SBN1_zenodo_metadata.json"); MANI = os.path.join(HERE, "SBN1_archive_manifest.json")
RECEIPT = os.path.join(HERE, "SBN1_record.json")
AUDIT = os.path.join(HERE, "SBN1_audit.py")
HELP = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record", "DR4REC1_zenodo_publish.py")
COMMITTED = ("SBN1_smooth_screen_note_2026.pdf", "SBN1_archive_2026.zip", "SBN1_zenodo_metadata.json", "SBN1_archive_manifest.json",
             "SBN1_facts.json", "SBN1_build.out", "SBN1_audit.out")
DECISION_DIR = "closure_2026_12_07"
RELATED = ("10.5281/zenodo.24782161", "10.5281/zenodo.24764103", "10.5281/zenodo.24900125")   # ARA2 (bare law made relativistic), CLS1 (closure statement after DR4), EQN1 (checked against the metadata)

AFFIRM = re.compile(rb"^(?:[-*][ \t]*)?DECISION: publish the note SBN1 on Zenodo\.?[ \t]*$", re.M)   # at column 0 (review O1)
NEGATE = re.compile(rb"(?:do not|don't|dont|not|never|no longer)\s+(?:yet\s+)?(?:publish|deposit|upload)|\bno (?:publication|deposit)\b|\bhold off\b|\bwithdraw|\bwait\b|\bnot yet\b|\bcancel|\brevoke|\brescind", re.I)   # widened (review O1)


def refuse(msg): sys.exit("REFUSED: " + msg + " -- Zenodo not contacted, token not read")
def md5(p): return hashlib.md5(open(p, "rb").read()).hexdigest()
def _git(*a): return subprocess.run(["git", "-C", ROOT] + list(a), capture_output=True, text=True)
def head_bytes(rel):
    r = subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{rel}"], capture_output=True); return r.stdout if r.returncode == 0 else None


def committed_as_on_disk(rel, disk):
    """HEAD's copy equals the disk bytes; for a Git LFS pointer, its oid and size must equal the disk file's."""
    hb = head_bytes(rel)
    if hb is not None and hb.startswith(b"version https://git-lfs.github.com/spec/v1"):
        ptr = dict(l.split(" ", 1) for l in hb.decode().splitlines() if " " in l)
        return ptr.get("oid") == "sha256:" + hashlib.sha256(disk).hexdigest() and ptr.get("size") == str(len(disk))
    return hb == disk


def read_decision(perm):
    """The decision file's bytes at HEAD and on disk; the files touched by every commit that touched it; whether its
    adding commit descends from the kit's last commit."""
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
    m = re.fullmatch(r"OWNER_DECISION_(20\d\d-\d\d-\d\d)[A-Za-z0-9_.-]*\.md", os.path.basename(perm))
    if not m: refuse("the decision file is not a dated owner decision (OWNER_DECISION_YYYY-MM-DD...md)")
    if not os.path.basename(perm).endswith("_SBN1_ZENODO.md"): refuse("the decision file's name does not end _SBN1_ZENODO.md")
    if os.path.dirname(os.path.normpath(perm)) != DECISION_DIR: refuse(f"the decision file is not in {DECISION_DIR}/")
    if NEGATE.search(b): refuse("the decision file negates publishing")
    n = len(AFFIRM.findall(b))
    if n == 0: refuse("the decision file does not carry the line 'DECISION: publish the note SBN1 on Zenodo'")
    if n != 1: refuse("the decision line appears more than once")
    if m.group(1) < kdate: refuse(f"the decision is dated {m.group(1)}, before the kit ({kdate})")
    if dec["add_files"] != [perm]: refuse("the decision file was not committed by itself")
    if not dec.get("commits") or any(files != [perm] for _, files in dec["commits"]): refuse("a commit that touched the decision file also touched other files")
    if not dec.get("after_kit"): refuse("the decision was not committed after the kit's last commit (history order)")
    return "standalone"


def gates(argv):
    if ("--check" in argv) == ("--publish" in argv): refuse("say exactly one of --check / --publish")
    if "--owner-permission-recorded" not in argv: refuse("no --owner-permission-recorded <committed decision file>")
    i = argv.index("--owner-permission-recorded")
    if i + 1 >= len(argv) or argv[i + 1].startswith("--"): refuse("--owner-permission-recorded needs a path")
    perm = argv[i + 1]
    if "--resume" in argv:
        j = argv.index("--resume")
        if j + 1 >= len(argv) or not re.fullmatch(r"\d{1,12}", argv[j + 1]): refuse("--resume needs a deposition id (digits)")
    decision_gate(perm, read_decision(perm), kit_date())
    if os.path.exists(RECEIPT) and "--resume" not in argv: refuse("SBN1_record.json exists: already published (run once)")
    bo = os.path.join(HERE, "SBN1_build.out")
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
        src = f"closure_2026_12_07/SBC1_smooth_convex_screen/{name[len('SBC1_lane/'):]}" if name.startswith("SBC1_lane/") else f"{REL}/{name}"
        if hashlib.sha256(head_bytes(src) or b"").hexdigest() != h:
            refuse(f"{name} in the archive is not the committed copy at HEAD")
    for name, h in man["deposit"].items():
        if hashlib.sha256(open(os.path.join(HERE, name), "rb").read()).hexdigest() != h: refuse(f"{name} differs from the manifest")
    meta = json.load(open(META))
    rel_ids = {r_["identifier"] for r_ in meta["metadata"].get("related_identifiers", [])}
    if "NEW standalone record" not in meta["built_from"]["record"] or not set(RELATED) <= rel_ids:
        refuse("the metadata does not declare a new standalone record related to the three earlier DOIs")
    return meta["metadata"], perm


def resume_check(dep, new_names):
    """Before any upload on --resume: the deposition must be an unpublished draft holding only this record's files."""
    if dep.get("submitted"): sys.exit("REFUSED (resume): the deposition to resume is already published -- nothing uploaded")
    got = {f.get("filename") for f in dep.get("files", [])}
    if not got <= set(new_names): sys.exit(f"REFUSED (resume): the deposition to resume holds other files: {sorted(got)} -- nothing uploaded")
    return True


def helpers():
    spec = importlib.util.spec_from_file_location("dr4rec1pub", HELP); P = importlib.util.module_from_spec(spec); spec.loader.exec_module(P)
    return P


def _server_files(req, BASE, tok, dep_id):
    st, d = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
    return {f["filename"]: (f.get("checksum", "").replace("md5:", ""), f.get("filesize")) for f in d.get("files", [])} if st == 200 else {}


def publish(meta, perm):
    P = helpers(); req, BASE = P.req, P.BASE
    tok = P.token()                                    # read where the owner keeps it; never printed
    new = {os.path.basename(p): (md5(p), os.path.getsize(p)) for p in (PDF, ZIP)}
    if "--resume" in sys.argv:
        dep_id = sys.argv[sys.argv.index("--resume") + 1]
        st, dep = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        if st != 200: sys.exit(f"cannot fetch draft {dep_id} [{st}]")
        resume_check(dep, list(new))
    else:
        st, dep = req("POST", f"{BASE}/deposit/depositions", tok, data={})
        if st not in (200, 201): sys.exit(f"create failed [{st}]")
        dep_id = dep["id"]
    print(f"draft {dep_id} (new standalone record); rerun with --resume {dep_id} if anything below fails")
    for p in (PDF, ZIP):
        fn = os.path.basename(p)
        if _server_files(req, BASE, tok, dep_id).get(fn) == new[fn]: print(f"already on server: {fn}"); continue
        st, _ = req("PUT", f"{dep['links']['bucket']}/{fn}", tok, raw=open(p, "rb").read(), ctype="application/octet-stream", tries=1)
        if _server_files(req, BASE, tok, dep_id).get(fn) != new[fn]: sys.exit(f"upload of {fn} not confirmed (PUT {st}); rerun with --resume {dep_id}")
        print(f"uploaded {fn} ({new[fn][1]} bytes, md5 {new[fn][0]})")
    got = _server_files(req, BASE, tok, dep_id)
    if got != new: sys.exit(f"draft file list {sorted(got)} is not exactly {sorted(new)} with equal checksums -- refusing to publish; rerun with --resume {dep_id}")
    st, _ = req("PUT", f"{BASE}/deposit/depositions/{dep_id}", tok, data={"metadata": meta}, tries=6)
    if st not in (200, 201): sys.exit(f"metadata failed [{st}]; rerun with --resume {dep_id}")
    st, pub = req("POST", f"{BASE}/deposit/depositions/{dep_id}/actions/publish", tok, tries=1)
    if st not in (200, 202):
        vst, vd = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        if vst == 200 and vd.get("submitted"): pub = vd
        else: sys.exit(f"NOT published [{st}]; rerun with --resume {dep_id}")
    after = _server_files(req, BASE, tok, dep_id); same = after == new
    doi = pub.get("doi") or pub.get("metadata", {}).get("doi")
    print(f"PUBLISHED  DOI = {doi}  deposition {dep_id}; " + ("every file's md5 and size read back equal" if same else "WARNING: read-back differs; tell the owner"))
    json.dump(dict(record="SBN1 note on the SBC1 smooth-screen lane, version 1.0 (new standalone record)", deposition_id=int(dep_id), doi=doi,
                   conceptdoi=pub.get("conceptdoi"), permission=perm, related=list(RELATED),
                   files=[dict(name=k, md5=v[0], bytes=v[1]) for k, v in sorted(after.items())], read_back_equal=same,
                   line="kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."),
              open(RECEIPT, "w"), indent=1)


if __name__ == "__main__":
    meta, perm = gates(sys.argv[1:])
    if "--check" in sys.argv: print("--check: gates passed; Zenodo not contacted, token not read"); sys.exit(0)
    publish(meta, perm)
