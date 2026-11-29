#!/usr/bin/env python3
"""DR4OC1 version 1.1: a new version of Zenodo record 24540577 that keeps v1.0's two files and adds nine:
the addendum PDF; SB1's Amendment A2 and the owner decision of 2026-11-28 (byte for byte as committed, each in a
commit of its own); the corrected curve script with its check and the check's output, and the naming script with its two self-test outputs (as committed). The HTTP helpers (req, token) are imported read-only from
closure_2026_11_15/DR4REC1_gaia_dr4_predata_record/DR4REC1_zenodo_publish.py; that file is not edited.
No origin gate: the repository is held still until Gaia DR4, so the two files are local only and this deposit is
their public time stamp.
Usage: python3 -B DR4OC1_v1_1_publish.py --check     gates only; never reads the token or contacts Zenodo
       python3 -B DR4OC1_v1_1_publish.py --publish   new version of 24540577; only on the owner's explicit go
       python3 -B DR4OC1_v1_1_publish.py --publish --resume DRAFT_ID
kappa = 1/2 FITTED; not theory closed. Nothing here says the data favour the framework.
"""
import hashlib, importlib.util, json, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
V10 = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record")
OC10 = os.path.join(ROOT, "closure_2026_11_25", "DR4OC1_outcome_complete_paper", "DR4OC1.zenodo.json")
REC = "24540577"
# (name on Zenodo, path in the repository, sha256, the local commit that holds it, whether that commit holds it alone)
SB1 = "closure_2026_11_25/SB1_self_built_dr4_curve/"
LP = "closure_2026_11_28/DR4LP1_last_predata_items/"
C_A2, C_DEC, C_RUN = "340c642e9d", "d54789322f", "d6be873447"
CARRIED = [
    ("SB1_AMENDMENT_A2.md", SB1 + "AMENDMENT_A2.md", "e0b675cfbb5a894c0e7448b0909db547183c09277e72a639f42c2ad15c4a60ba", C_A2, True),
    ("OWNER_DECISION_2026-11-28_DR4_LAST_PREDATA_ITEMS.md",
     "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-28_DR4_LAST_PREDATA_ITEMS.md", "65941b96971f2afbe5a5fdf764fd16f9d3d4f437ab66576e05ebcd108c620466", C_DEC, True),
    ("sb1_curve_a2.py", SB1 + "sb1_curve_a2.py", "4b431be25cfdf0e84a4327b8faf38b35d69234ff1fc45fed66640d52a337ecfa", C_RUN, False),
    ("sb1_a2_check.py", SB1 + "sb1_a2_check.py", "da69a720e4763bb8b91f8c094482d513cbd56a08eeacc21b066cc2cdff3ec0c6", C_RUN, False),
    ("sb1_a2_check.out", SB1 + "sb1_a2_check.out", "cb59cf23e36e90715059ba18edf5deb235b99b0c3b5a21a66c1c2c4f139b47cb", C_RUN, False),
    ("dr4lp1_name_stopped.py", LP + "dr4lp1_name_stopped.py", "39ab7064a23626db0e713b69c942b376d2218485c1119b476850eef1e8604bf6", C_RUN, False),
    ("dr4lp1_name_stopped_selftest.out", LP + "dr4lp1_name_stopped_selftest.out", "b43cbd0424454bef06c976c21836c81b88cfb5cbde52713d192d0967c03e41a1", C_RUN, False),
    ("dr4lp1_name_stopped_selftest_MUTATE.out", LP + "dr4lp1_name_stopped_selftest_MUTATE.out", "01b27128165f7f0dc12a3e0af73610c54c0d3d33ed8665275dc1fbba9bc507c4", C_RUN, False),
]
TEX = os.path.join(HERE, "DR4OC1_v1_1_addendum_2026.tex")
PDF = os.path.join(HERE, "DR4OC1_v1_1_addendum_2026.pdf")
META = os.path.join(HERE, "DR4OC1_v1_1.zenodo.json")
AUDIT = os.path.join(HERE, "DR4OC1_v1_1_audit.py")
MUTATE = os.environ.get("MUTATE", "0")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def git(*a):
    return subprocess.run(["git", "-C", ROOT, *a], capture_output=True).stdout


def fail(msg):
    sys.exit("REFUSING: " + msg)


def gates():
    n = 0
    tex = open(TEX, encoding="utf-8").read()
    if "PENDING" in tex:
        fail("the note still says PENDING: fill in the three commit ids and rebuild")
    n += 1
    for name, rel, want, commit, alone in CARRIED:
        if "PENDING" in want or "PENDING" in commit:
            fail(f"{name}: sha256 or commit not filled in")
        blob = open(os.path.join(ROOT, rel), "rb").read()
        if MUTATE == "1":
            blob += b" "
        if sha(blob) != want:
            fail(f"{rel} sha256 {sha(blob)[:12]} is not {want[:12]}")
        if sha(git("show", f"{commit}:{rel}")) != want:
            fail(f"commit {commit} does not hold {rel} with sha256 {want[:12]}")
        if alone and git("diff-tree", "--no-commit-id", "--name-only", "-r", commit).decode().split() != [rel]:
            fail(f"commit {commit} does not hold {rel} alone")
        if commit not in tex:
            fail(f"the note does not state commit {commit}")
        n += 4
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
    for p in [PDF, META, TEX]:
        b = open(p, "rb").read()
        if b"/Users/" in b or os.path.expanduser("~").encode() in b:
            fail(f"{os.path.basename(p)} holds an absolute home path")
        n += 1
    meta = json.load(open(META))["metadata"]
    if MUTATE == "2":
        meta["version"] = "1.0"
    if meta.get("version") != "1.1" or "Accept all (a)" not in meta.get("description", ""):
        fail("metadata is not version 1.1 or does not state the decision")
    n += 1
    print(f"gates passed: {n} checks ({a.stdout.strip().splitlines()[-1]}; {m.stdout.strip().splitlines()[-1]}; "
          f"commits {C_A2} and {C_DEC} each alone, {C_RUN} for the corrected script; PDF current; no home path; metadata 1.1)")


def helpers():
    spec = importlib.util.spec_from_file_location("v10pub", os.path.join(V10, "DR4REC1_zenodo_publish.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def publish():
    P = helpers()
    req, BASE = P.req, P.BASE
    tok = P.token()
    meta = json.load(open(META))["metadata"]
    old = {f["name"]: f["md5"] for f in json.load(open(OC10))["deposited"]["files"]}
    new = [(os.path.basename(PDF), open(PDF, "rb").read())]
    new += [(name, git("show", f"{commit}:{rel}")) for name, rel, _, commit, _ in CARRIED]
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
