#!/usr/bin/env python3
"""DR4OC1 version 1.2: a new version of the outcome-complete registration (latest version 24640777) that keeps
version 1.1's eleven files and adds three: the second addendum (PDF), the owner decision of 2026-11-28b (byte for byte
as committed alone) and one archive of lane LFL1's twelve files as committed. The HTTP helpers (req, token) are imported
read-only from closure_2026_11_15/DR4REC1_gaia_dr4_predata_record/DR4REC1_zenodo_publish.py; that file is not edited.
No origin gate: the repository is held still until Gaia DR4, so this deposit is the public time stamp.
Usage: python3 -B DR4OC1_v1_2_publish.py --build     write LFL1_lane_2026.zip and LFL1_lane_manifest.json from the commits
       python3 -B DR4OC1_v1_2_publish.py --check     gates only; never reads the token or contacts Zenodo
       python3 -B DR4OC1_v1_2_publish.py --publish   new version; only on the owner's explicit go
       python3 -B DR4OC1_v1_2_publish.py --publish --resume DRAFT_ID
kappa = 1/2 FITTED; not theory closed. Nothing here says the data favour the framework.
"""
import hashlib, importlib.util, io, json, os, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
V10 = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record")
PREV = os.path.join(ROOT, "closure_2026_11_28", "DR4LP1_last_predata_items", "DR4OC1_v1_1.zenodo.json")
REC = "24640777"
L = "closure_2026_11_28/LFL1_like_for_like_milky_way/"
DEC_NAME = "OWNER_DECISION_2026-11-28b_DR4_LIKE_FOR_LIKE.md"
DEC_REL = "prep_2026/gaia_dr4_prep/" + DEC_NAME
DEC_SHA = "0d09b402d99aed7fea36e9b240f9f7150d1039e7c89390c159d8833ecca1659a"
C_CRI, C_RUN, C_DEC = "a191b4f001", "8085f60556", "d454d3b5a0"
LANE = ["FROZEN_CRITERIA.md", "RESULT.md", "lfl1_score.py", "lfl1_checks.out", "lfl1_checks_MUTATE1.out", "lfl1_checks_MUTATE2.out",
        "lfl1_dr3_rehearsal.out", "lfl1_dr3_rehearsal.json", "LFL1.lean", "LFL1_MUTATE.lean", "compile.txt", "compile_MUTATE.txt"]
TEX = os.path.join(HERE, "DR4OC1_v1_2_addendum_2026.tex")
PDF = os.path.join(HERE, "DR4OC1_v1_2_addendum_2026.pdf")
META = os.path.join(HERE, "DR4OC1_v1_2.zenodo.json")
AUDIT = os.path.join(HERE, "DR4OC1_v1_2_audit.py")
ZIP = os.path.join(HERE, "LFL1_lane_2026.zip")
MAN = os.path.join(HERE, "LFL1_lane_manifest.json")
MUTATE = os.environ.get("MUTATE", "0")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def git(*a):
    return subprocess.run(["git", "-C", ROOT, *a], capture_output=True).stdout


def fail(msg):
    sys.exit("REFUSING: " + msg)


def lane_zip():
    """The archive, rebuilt from the commits: deterministic bytes, plus its manifest."""
    rows, buf = [], io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for name in sorted(LANE):
            commit = C_CRI if name == "FROZEN_CRITERIA.md" else C_RUN
            blob = git("show", f"{commit}:{L}{name}")
            if not blob:
                fail(f"commit {commit} does not hold {L}{name}")
            if blob != open(os.path.join(ROOT, L, name), "rb").read():
                fail(f"{L}{name} differs from commit {commit}")
            zi = zipfile.ZipInfo(L + name, date_time=(2026, 11, 28, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(zi, blob)
            rows.append(dict(path=L + name, sha256=sha(blob), bytes=len(blob), commit=commit))
    zb = buf.getvalue()
    return zb, dict(count=len(rows), zip_sha256=sha(zb), zip_bytes=len(zb), files=rows)


def build():
    zb, man = lane_zip()
    open(ZIP, "wb").write(zb); json.dump(man, open(MAN, "w"), indent=1)
    print(f"built {os.path.basename(ZIP)}: {man['count']} files, {man['zip_bytes']} bytes, sha256 {man['zip_sha256'][:16]}")


def gates():
    n = 0
    dec = open(os.path.join(ROOT, DEC_REL), "rb").read()
    if MUTATE == "1":
        dec += b" "
    if sha(dec) != DEC_SHA:
        fail(f"{DEC_NAME} sha256 {sha(dec)[:12]} is not {DEC_SHA[:12]}")
    if sha(git("show", f"{C_DEC}:{DEC_REL}")) != DEC_SHA:
        fail(f"commit {C_DEC} does not hold the decision with sha256 {DEC_SHA[:12]}")
    if git("diff-tree", "--no-commit-id", "--name-only", "-r", C_DEC).decode().split() != [DEC_REL]:
        fail(f"commit {C_DEC} does not hold the decision alone")
    if git("diff-tree", "--no-commit-id", "--name-only", "-r", C_CRI).decode().split() != [L + "FROZEN_CRITERIA.md"]:
        fail(f"commit {C_CRI} does not hold the criteria alone")
    n += 4
    zb, man = lane_zip()
    if not os.path.exists(ZIP) or open(ZIP, "rb").read() != zb:
        fail("LFL1_lane_2026.zip is missing or is not the archive the commits give: run --build")
    if json.load(open(MAN)) != man:
        fail("LFL1_lane_manifest.json does not describe the archive: run --build")
    n += 2
    tex = open(TEX, encoding="utf-8").read()
    for c in (C_CRI, C_RUN, C_DEC):
        if c not in tex:
            fail(f"the note does not state commit {c}")
        n += 1
    if os.path.getmtime(PDF) < os.path.getmtime(TEX):
        fail("the PDF is older than the TeX: rebuild with tectonic")
    n += 1
    a = subprocess.run([sys.executable, "-B", AUDIT], capture_output=True, text=True)
    if a.returncode != 0 or "extra checks failed: 0" not in a.stdout:
        fail("the audit does not pass:\n" + a.stdout[-600:])
    m = subprocess.run([sys.executable, "-B", AUDIT, "--mutate"], capture_output=True, text=True)
    if m.returncode != 0:
        fail("the audit's mutation twin does not bite:\n" + m.stdout[-300:])
    n += 2
    for p in [PDF, META, TEX, MAN]:
        b = open(p, "rb").read()
        if b"/Users/" in b or os.path.expanduser("~").encode() in b:
            fail(f"{os.path.basename(p)} holds an absolute home path")
        n += 1
    meta = json.load(open(META))["metadata"]
    if MUTATE == "2":
        meta["version"] = "1.1"
    if meta.get("version") != "1.2" or "Yes, deposit it" not in meta.get("description", ""):
        fail("metadata is not version 1.2 or does not state the decision")
    n += 1
    print(f"gates passed: {n} checks ({a.stdout.strip().splitlines()[-1]}; {m.stdout.strip().splitlines()[-1]}; criteria {C_CRI} and decision "
          f"{C_DEC} each alone; archive of {man['count']} files equal to the commits, sha256 {man['zip_sha256'][:12]}; PDF current; no home path; metadata 1.2)")
    return zb


def helpers():
    spec = importlib.util.spec_from_file_location("v10pub", os.path.join(V10, "DR4REC1_zenodo_publish.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def publish(zb):
    P = helpers()
    req, BASE = P.req, P.BASE
    tok = P.token()
    meta = json.load(open(META))["metadata"]
    old = {f["name"]: f["md5"] for f in json.load(open(PREV))["deposited"]["files"]}
    new = [(os.path.basename(PDF), open(PDF, "rb").read()), (DEC_NAME, git("show", f"{C_DEC}:{DEC_REL}")), (os.path.basename(ZIP), zb)]
    if "--resume" in sys.argv:
        dep_id = sys.argv[sys.argv.index("--resume") + 1]
    else:
        st, nv = req("POST", f"{BASE}/deposit/depositions/{REC}/actions/newversion", tok, tries=1)
        if st not in (200, 201):
            sys.exit(f"newversion failed [{st}]: {nv}")
        st, dep = req("GET", nv["links"]["latest_draft"], tok, tries=6)
        if st != 200:
            sys.exit(f"cannot fetch the new-version draft [{st}]")
        dep_id = dep["id"]
    print(f"draft {dep_id} (new version of {REC}); rerun with --resume {dep_id} if anything below fails")
    st, dep = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
    if st != 200:
        sys.exit(f"cannot fetch draft [{st}]")
    bucket = dep["links"]["bucket"]
    have = {f["filename"]: f for f in dep.get("files", [])}
    for name, md5 in old.items():   # version 1.1's files are kept, and must be version 1.1's bytes
        if name not in have or have[name].get("checksum", "").replace("md5:", "") != md5:
            sys.exit(f"inherited file {name} missing or not version 1.1's md5 -- refusing")
    print(f"inherited files kept, md5 equal to version 1.1: {len(old)} files")
    for fn, blob in new:
        md5 = hashlib.md5(blob).hexdigest()
        if fn in have and have[fn].get("checksum", "").replace("md5:", "") == md5:
            print(f"already on server: {fn}"); continue
        st, up = req("PUT", f"{bucket}/{fn}", tok, raw=blob, ctype="application/octet-stream", tries=1)
        st2, d = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        ok = any(f["filename"] == fn and f.get("checksum", "").replace("md5:", "") == md5 for f in d.get("files", []))
        if not ok:
            sys.exit(f"upload of {fn} not confirmed (PUT {st}); rerun with --resume {dep_id}")
        print(f"uploaded {fn} ({len(blob)} bytes, md5 {md5})")
    st, d = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
    names = sorted(f["filename"] for f in d.get("files", []))
    want = sorted(list(old) + [fn for fn, _ in new])
    if names != want:
        sys.exit(f"file list {names} is not {want} -- refusing to publish")
    print(f"file list clean: {len(names)} files")
    st, md = req("PUT", f"{BASE}/deposit/depositions/{dep_id}", tok, data={"metadata": meta}, tries=6)
    if st not in (200, 201):
        sys.exit(f"metadata failed [{st}]: {md}")
    print("metadata attached")
    st, pub = req("POST", f"{BASE}/deposit/depositions/{dep_id}/actions/publish", tok, tries=1)
    if st not in (200, 202):
        vst, vd = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        if vst == 200 and vd.get("submitted"):
            pub = vd; print("publish response lost, but the record is live")
        else:
            sys.exit(f"NOT published [{st}]; files uploaded; rerun with --resume {dep_id}")
    print(f"PUBLISHED  DOI = {pub.get('doi') or pub.get('metadata', {}).get('doi')}  "
          f"URL = {pub.get('links', {}).get('record_html') or pub.get('links', {}).get('latest_html')}  deposition {dep_id}")


if __name__ == "__main__":
    if "--build" in sys.argv:
        build(); sys.exit(0)
    zb = gates()
    if "--publish" in sys.argv:
        publish(zb)
    else:
        print("--check: Zenodo not contacted, token not read")
