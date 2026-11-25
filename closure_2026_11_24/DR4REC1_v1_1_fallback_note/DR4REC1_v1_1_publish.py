#!/usr/bin/env python3
"""DR4REC1 version 1.1: a new version of Zenodo record 24248715 that keeps v1.0's two files and adds two:
the owner decision of 2026-11-24 (byte for byte as committed in 824023a706) and a one-page addendum PDF.
The HTTP helpers (req, token) are imported read-only from v1.0's DR4REC1_zenodo_publish.py; that file is not edited.
Unlike v1.0 there is no origin/main gate: the repository is held still until Gaia DR4, so the decision is local only,
and this deposit is its public time stamp.
Usage: python3 DR4REC1_v1_1_publish.py --check     gates only; never reads the token or contacts Zenodo
       python3 DR4REC1_v1_1_publish.py --publish   new version of 24248715; only on the owner's explicit go
       python3 DR4REC1_v1_1_publish.py --publish --resume DRAFT_ID
kappa = 1/2 FITTED; not theory closed. Nothing here says the data favour the framework.
"""
import hashlib, importlib.util, json, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
V10 = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record")
REC = "24248715"
DEC_NAME = "OWNER_DECISION_2026-11-24_DR4_SEED_MEAN_FALLBACK.md"
DEC_REPO = "prep_2026/gaia_dr4_prep/" + DEC_NAME
DEC_SHA = "d2168c4fa9a589b35298506fbcfbea214e88d750e4ab33cbc020dc888c720f91"
COMMIT = "824023a706"
DEC = os.path.join(HERE, DEC_NAME)
TEX = os.path.join(HERE, "DR4REC1_v1_1_addendum_2026.tex")
PDF = os.path.join(HERE, "DR4REC1_v1_1_addendum_2026.pdf")
META = os.path.join(HERE, "DR4REC1_v1_1.zenodo.json")
NEW = [PDF, DEC]
MUTATE = os.environ.get("MUTATE", "0")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def git(*a):
    return subprocess.run(["git", "-C", ROOT, *a], capture_output=True).stdout


def fail(msg):
    sys.exit("REFUSING: " + msg)


def gates():
    n = 0
    dec = open(DEC, "rb").read()
    if MUTATE == "1":
        dec += b" "
    if sha(dec) != DEC_SHA:
        fail(f"{DEC_NAME} sha256 {sha(dec)[:12]} is not the decision's {DEC_SHA[:12]}")
    n += 1
    if sha(git("show", f"{COMMIT}:{DEC_REPO}")) != DEC_SHA:
        fail(f"commit {COMMIT} does not hold the decision with sha256 {DEC_SHA[:12]}")
    n += 1
    if git("diff-tree", "--no-commit-id", "--name-only", "-r", COMMIT).decode().split() != [DEC_REPO]:
        fail(f"commit {COMMIT} does not hold the decision alone")
    n += 1
    tex = open(TEX, encoding="utf-8").read()
    if os.path.getmtime(PDF) < os.path.getmtime(TEX):
        fail("the PDF is older than the TeX: rebuild with tectonic")
    n += 1
    # every literal the note states, checked against its source
    dry = open(os.path.join(HERE, "dry_run_dr3_2026-11-24.out"), encoding="utf-8").read()
    v10meta = json.load(open(os.path.join(V10, "DR4REC1_gaia_dr4_predata_record_2026.zenodo.json")))
    wrapper = open(os.path.join(ROOT, "dr4_push_2026_11_05/DP3_release_day/dr4_release_day.sh"), encoding="utf-8").read()
    dectext = dec.decode()
    lits = [
        (DEC_SHA, DEC_SHA),
        (COMMIT, COMMIT),
        ("10.5281/zenodo.24248715", v10meta["deposited"]["doi"]),
        ("``Undecided, no fallback''", '"Undecided, no fallback"' if '"Undecided, no fallback"' in dectext else None),
        ("all 30 pinned files", "30" if len([l for l in wrapper.split('HASHES="', 1)[1].split('"', 1)[0].splitlines() if l.strip()]) == 30 else None),
        ("(6,210 pairs)", "6,210 pairs" if "6,210 pairs" in dry else None),
        ("$\\hat\\gamma = 1.0750$", "1.0750" if "1.0750" in dry else None),
        ("2 December 2026", "2026-12-02" if 'RELEASE_DATE=2026-12-02' in wrapper else None),
        ("22 amendments", "22" if os.path.exists(os.path.join(ROOT, "prep_2026/gaia_dr4_prep/AMENDMENT22_HASH.txt"))
            and not os.path.exists(os.path.join(ROOT, "prep_2026/gaia_dr4_prep/AMENDMENT23_HASH.txt")) else None),
        ("$K = 50$", "K 50" if "--K 50" in wrapper else None),
    ]
    if MUTATE == "2":
        lits.append(("6,211 pairs", "6,211 pairs"))
    for frag, src in lits:
        if src is None:
            fail(f"the source for {frag!r} does not hold it")
        if frag not in tex:
            fail(f"the note does not state {frag!r}")
        n += 1
    for p in NEW + [META, TEX]:
        b = open(p, "rb").read()
        if b"/Users/" in b or os.path.expanduser("~").encode() in b:
            fail(f"{os.path.basename(p)} holds an absolute home path")
        n += 1
    meta = json.load(open(META))["metadata"]
    if meta.get("version") != "1.1" or "UNDECIDED" not in meta.get("description", ""):
        fail("metadata is not version 1.1 or does not state the decision")
    n += 1
    print(f"gates passed: {n} checks (decision sha256 {DEC_SHA[:12]}, commit {COMMIT} alone, PDF current, "
          f"{len(lits)} literals sourced, no home path, metadata 1.1)")


def v10():
    spec = importlib.util.spec_from_file_location("v10pub", os.path.join(V10, "DR4REC1_zenodo_publish.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def publish():
    P = v10()
    req, BASE = P.req, P.BASE
    tok = P.token()
    meta = json.load(open(META))["metadata"]
    old = {f["name"]: f["md5"] for f in json.load(open(os.path.join(V10, "DR4REC1_gaia_dr4_predata_record_2026.zenodo.json")))["deposited"]["files"]}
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
    for name, md5 in old.items():   # v1.0's files are kept, and must be v1.0's bytes
        if name not in have or have[name].get("checksum", "").replace("md5:", "") != md5:
            sys.exit(f"inherited file {name} missing or not v1.0's md5 -- refusing")
    print(f"inherited files kept, md5 equal to v1.0: {sorted(old)}")
    for path in NEW:
        fn = os.path.basename(path); blob = open(path, "rb").read()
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
    want = sorted(list(old) + [os.path.basename(p) for p in NEW])
    if names != want:
        sys.exit(f"file list {names} is not {want} -- refusing to publish")
    print(f"file list clean: {names}")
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
    gates()
    if "--publish" in sys.argv:
        publish()
    else:
        print("--check: Zenodo not contacted, token not read")
