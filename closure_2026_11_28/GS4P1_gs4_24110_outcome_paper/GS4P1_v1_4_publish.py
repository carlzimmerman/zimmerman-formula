#!/usr/bin/env python3
"""GS4P1 v1.4: a NEW VERSION of Zenodo record 24640922 that keeps the eight files of v1.0 to v1.3 and adds the v1.4 note and archive
(only on the owner's explicit go).

  python3 -B GS4P1_v1_4_publish.py --build      write GS4P1_v1_4_archive_2026.zip + GS4P1_v1_4_archive_manifest.json (files must equal HEAD)
  python3 -B GS4P1_v1_4_publish.py --check      gates only (audit, manifest, no home path, every file equal to HEAD); no network
  python3 -B GS4P1_v1_4_publish.py --publish    gates, then the new version (the files of v1.0 to v1.3 kept, v1.4's PDF + zip added); reads the token, never prints it
  python3 -B GS4P1_v1_4_publish.py --publish --resume DRAFT_ID
The HTTP helpers are imported read-only from closure_2026_11_15/DR4REC1_gaia_dr4_predata_record/DR4REC1_zenodo_publish.py.
No origin gate: the repository is held still until Gaia DR4 (owner, 2026-11-15); the deposit is the public time stamp.
kappa = 1/2 FITTED; not theory closed.
"""
import hashlib, importlib.util, io, json, os, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
PDF = os.path.join(HERE, "GS4P1_gs4_24110_sealed_test_outcome_2026_v1_4.pdf")
ZIP = os.path.join(HERE, "GS4P1_v1_4_archive_2026.zip")
MAN = os.path.join(HERE, "GS4P1_v1_4_archive_manifest.json")
META = os.path.join(HERE, "GS4P1_v1_4.zenodo.json")
V10META = os.path.join(HERE, "GS4P1.zenodo.json")
V11META = os.path.join(HERE, "GS4P1_v1_1.zenodo.json")
V12META = os.path.join(HERE, "GS4P1_v1_2.zenodo.json")
V13META = os.path.join(HERE, "GS4P1_v1_3.zenodo.json")
REC = 24640922
HELP = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record")   # HTTP helpers only
DIRS = ["closure_2026_11_28/CIA1_gs4_24110_ci21_aperture_search", "closure_2026_11_28/GS4P1_gs4_24110_outcome_paper",
        "campaign_fresh_gravity/CFG809_gs4_24110_ci21_scoring"]
FN2 = "finish_2026_11_04/FN2_dated_tests/"
FILES = [FN2 + "RESULT_2026-11-28_GS4.md", FN2 + "OWNER_APPROVAL_2026-11-04_GS4.md", FN2 + "fn2_gs4_release_day.sh",
         FN2 + "release_2026_11_28/member.uid___A001_X3845_X3a.Pointing-F_sci.spw31.cube.I.pbcor.fits.sha256",
         FN2 + "release_2026_11_28/member.uid___A001_X3845_X3a.Pointing-F_sci.spw25_27_29_31.cont.I.pbcor.fits.sha256",
         "campaign_fresh_gravity/CFG942_alma_scoring_readiness/cfg942_gs4.py",
         "campaign_fresh_gravity/CFG942_alma_scoring_readiness/cfg942_common.py",
         "campaign_fresh_gravity/CFG942_alma_scoring_readiness/FROZEN_CRITERIA.md",
         "campaign_fresh_gravity/CFG571_prereg_proprietary_alma/cfg571_prereg_results.json",
         "campaign_fresh_gravity/CFG571_prereg_proprietary_alma/PREDICTIONS_HASH.txt",
         "campaign_fresh_gravity/CFG571_prereg_proprietary_alma/FROZEN_CRITERIA.md",
         "campaign_fresh_gravity/CFG571_prereg_proprietary_alma/cfg571_prereg.py",
         "campaign_fresh_gravity/CFG572_gs4_24110_gas_now/cfg572_gas_results.json",
         "campaign_fresh_gravity/CFG572_gs4_24110_gas_now/FROZEN_CRITERIA.md",
         "doors_push_2026_10_22/D4_alma_status/README.md", "argon_push/AG5_november_alma_scoring/README.md",
         "qwen_claude_field_theory/papers_2026/PAPER46_DEPOSIT.md", "closure_2026_11_28/lean_compile_cia1.sh",
         "closure_2026_11_28/lean_compile_cia1_co76.sh", "closure_2026_11_28/lean_compile_cia1_a3.sh", "closure_2026_11_28/lean_compile_cia1_a4.sh", "closure_2026_11_28/lean_compile_cia1_a5.sh"]
SKIP = ("GS4P1_archive_2026.zip", "GS4P1_archive_manifest.json", "GS4P1_v1_1_archive_2026.zip", "GS4P1_v1_1_archive_manifest.json",
        "GS4P1_v1_2_archive_2026.zip", "GS4P1_v1_2_archive_manifest.json",
        "GS4P1_v1_3_archive_2026.zip", "GS4P1_v1_3_archive_manifest.json",
        "GS4P1_v1_4_archive_2026.zip", "GS4P1_v1_4_archive_manifest.json", "__pycache__")


def git(*a):
    return subprocess.run(["git", "-C", ROOT, *a], capture_output=True).stdout


def listed():
    out = list(FILES)
    for d in DIRS:
        for p in git("ls-files", "--", d).decode().split("\n"):
            if p and not any(s in p for s in SKIP):
                out.append(p)
    return sorted(set(out))


def build():
    rows, buf = [], io.BytesIO()
    head = git("rev-parse", "--short=10", "HEAD").decode().strip()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for p in listed():
            blob = open(os.path.join(ROOT, p), "rb").read()
            if blob != git("show", f"HEAD:{p}"):
                sys.exit(f"REFUSED: {p} differs from HEAD; commit it first")
            zi = zipfile.ZipInfo(p, date_time=(2026, 11, 28, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(zi, blob)
            rows.append(dict(path=p, sha256=hashlib.sha256(blob).hexdigest(), bytes=len(blob)))
    zb = buf.getvalue(); open(ZIP, "wb").write(zb)
    json.dump(dict(count=len(rows), sha256=hashlib.sha256(zb).hexdigest(), zip_bytes=len(zb), head=head,
                   note="every file equals the local commit HEAD when built; the repository is not pushed (owner's freeze)",
                   files=rows), open(MAN, "w"), indent=1)
    print(f"built {os.path.basename(ZIP)}: {len(rows)} files, {len(zb) / 1e6:.2f} MB, at local HEAD {head}")


def gates():
    r = subprocess.run([sys.executable, "-B", os.path.join(HERE, "GS4P1_v1_4_audit.py")], capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit("REFUSED: audit failed: " + r.stdout.strip()[-300:])
    print("audit gate: " + r.stdout.strip().splitlines()[-1])
    man = json.load(open(MAN)); zb = open(ZIP, "rb").read()
    if hashlib.sha256(zb).hexdigest() != man["sha256"]:
        sys.exit("REFUSED: the zip is not the manifest's")
    z = zipfile.ZipFile(io.BytesIO(zb))
    for row in man["files"]:
        blob = z.read(row["path"])
        if hashlib.sha256(blob).hexdigest() != row["sha256"] or blob != git("show", f"HEAD:{row['path']}"):
            sys.exit(f"REFUSED: {row['path']} is not HEAD's copy")
        if b"/Users/" in blob and not row["path"].endswith((".py",)):
            sys.exit(f"REFUSED: {row['path']} holds a home path")
    for p in (PDF, META):
        if b"/Users/" in open(p, "rb").read():
            sys.exit(f"REFUSED: {os.path.basename(p)} holds a home path")
    if open(PDF, "rb").read() != git("show", "HEAD:" + os.path.relpath(PDF, ROOT)):
        sys.exit("REFUSED: the PDF is not HEAD's copy")
    print(f"archive gate: {man['count']} files, every one equal to the local commit {man['head']}")


def publish():
    spec = importlib.util.spec_from_file_location("v10pub", os.path.join(HELP, "DR4REC1_zenodo_publish.py"))
    P = importlib.util.module_from_spec(spec); spec.loader.exec_module(P)
    req, BASE = P.req, P.BASE
    tok = P.token()
    meta = json.load(open(META))["metadata"]
    old = {f["name"]: f["md5"] for f in json.load(open(V10META))["deposited"]["files"] + json.load(open(V11META))["deposited"]["files"] + json.load(open(V12META))["deposited"]["files"] + json.load(open(V13META))["deposited"]["files"]}
    if len(old) != 8: sys.exit("the inherited file list is not eight files -- refusing")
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
    bucket = dep["links"]["bucket"]; have = {f["filename"]: f for f in dep.get("files", [])}
    for name, md5 in old.items():
        if name not in have or have[name].get("checksum", "").replace("md5:", "") != md5:
            sys.exit(f"inherited file {name} missing or not its deposited md5 -- refusing")
    print(f"inherited files kept, md5 equal to versions 1.0 to 1.3: {sorted(old)}")
    for path in (PDF, ZIP):
        fn = os.path.basename(path); blob = open(path, "rb").read(); md5 = hashlib.md5(blob).hexdigest()
        if fn in have and have[fn].get("checksum", "").replace("md5:", "") == md5:
            print(f"already on server: {fn}"); continue
        st, _ = req("PUT", f"{bucket}/{fn}", tok, raw=blob, ctype="application/octet-stream", tries=1)
        st2, d = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        if not any(f["filename"] == fn and f.get("checksum", "").replace("md5:", "") == md5 for f in d.get("files", [])):
            sys.exit(f"upload of {fn} not confirmed (PUT {st}); rerun with --resume {dep_id}")
        print(f"uploaded {fn} ({len(blob)} bytes, md5 {md5})")
    st, d = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
    names = sorted(f["filename"] for f in d.get("files", []))
    want = sorted(list(old) + [os.path.basename(PDF), os.path.basename(ZIP)])
    if names != want:
        sys.exit(f"file list {names} is not {want} -- refusing to publish")
    st, md = req("PUT", f"{BASE}/deposit/depositions/{dep_id}", tok, data={"metadata": meta}, tries=6)
    if st not in (200, 201):
        sys.exit(f"metadata failed [{st}]: {md}")
    st, pub = req("POST", f"{BASE}/deposit/depositions/{dep_id}/actions/publish", tok, tries=1)
    if st not in (200, 202):
        vst, vd = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        if vst == 200 and vd.get("submitted"):
            pub = vd
        else:
            sys.exit(f"NOT published [{st}]; rerun with --resume {dep_id}")
    print(f"PUBLISHED  DOI = {pub.get('doi') or pub.get('metadata', {}).get('doi')}  deposition {dep_id}")


if __name__ == "__main__":
    if "--build" in sys.argv:
        build()
    else:
        gates()
        if "--publish" in sys.argv:
            publish()
        else:
            print("--check: Zenodo not contacted, token not read")
