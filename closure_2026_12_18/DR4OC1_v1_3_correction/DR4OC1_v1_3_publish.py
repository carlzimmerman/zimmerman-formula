#!/usr/bin/env python3
"""DR4OC1 version 1.3: a NEW VERSION of deposition 24641587 (version 1.2; concept 10.5281/zenodo.24540576) that keeps
version 1.2's fourteen files and adds three: the third addendum (a correction, PDF), Carl's dated decision to deposit
it, and one archive of the seven files of lane DR4LFC1 as committed.

  python3 -B DR4OC1_v1_3_publish.py --build                       write DR4LFC1_lane_2026.zip and its manifest from the commits
  python3 -B DR4OC1_v1_3_publish.py --prepare                     every gate but the decision gate; prints what would be deposited
  python3 -B DR4OC1_v1_3_publish.py --public-check                reads the public record of version 1.2 (no token) and compares its files
  python3 -B DR4OC1_v1_3_publish.py --decision <file> --check     every gate
  python3 -B DR4OC1_v1_3_publish.py --decision <file> --publish [--resume DRAFT_ID]     only on Carl's explicit go

--build, --prepare and --check never contact Zenodo and never read the token. --public-check reads public metadata only.
Gates: the version 1.2 receipt names deposition 24641587 and fourteen files; no version 1.3 receipt exists; the archive
is the one the commits give and every archived file equals the working tree; every deposit file and the audit are
committed at HEAD as on disk; the note names both commits; the PDF text is the version 1.3 build; the audit passes and
its mutated twin bites; no home path or repository URL in any deposit file; the metadata is version 1.3 of 24641587;
the decision file is committed on its own, as on disk, and names DR4OC1, 1.3 and Zenodo.
HTTP helpers and token() are those of closure_2026_11_15/DR4REC1_gaia_dr4_predata_record/DR4REC1_zenodo_publish.py,
imported read-only. This version is a correction made after the data: it changes no registered rule, scorer,
threshold, prediction or label. kappa = 1/2 FITTED; footings never pooled; nothing here says the data favour the framework.
"""
import datetime, hashlib, importlib.util, io, json, os, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
HELP = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record", "DR4REC1_zenodo_publish.py")
PREV = os.path.join(ROOT, "closure_2026_11_28", "LFL1_like_for_like_milky_way", "DR4OC1_v1_2.zenodo.json")
OLD_ID = 24641587
LFC = "closure_2026_12_02/DR4LFC1_lfl1_inner_reach_correction/"
C1, C2 = "dd7a2499f7", "032cacd9d2"
LANE = {"CORRECTION.md": C1, "lfc1_check.py": C1, "lfc1_check.out": C1, "BAND_SCAN_2026-12-18.md": C2,
        "lfc1_band_scan.py": C2, "lfc1_band_scan.out": C2, "lfc1_band_scan_MUTATE.out": C2}
TEX = os.path.join(HERE, "DR4OC1_v1_3_correction_2026.tex")
PDF = os.path.join(HERE, "DR4OC1_v1_3_correction_2026.pdf")
META = os.path.join(HERE, "DR4OC1_v1_3.zenodo.json")
AUDIT = os.path.join(HERE, "DR4OC1_v1_3_audit.py")
AOUT = [os.path.join(HERE, "DR4OC1_v1_3_audit.out"), os.path.join(HERE, "DR4OC1_v1_3_audit_MUTATE.out")]
ZIP = os.path.join(HERE, "DR4LFC1_lane_2026.zip")
MAN = os.path.join(HERE, "DR4LFC1_lane_manifest.json")
RECEIPT = os.path.join(HERE, "DR4OC1_v1_3_record.json")
BADS = (b"/" + b"Users/", b"github" + b".com/")
MODES = ("--build", "--prepare", "--public-check", "--check", "--publish")


def refuse(m):
    sys.exit("REFUSED: " + m + " -- nothing deposited")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def md5(b):
    return hashlib.md5(b).hexdigest()


def git(*a):
    return subprocess.run(["git", "-C", ROOT, *a], capture_output=True).stdout


def head(path):
    r = subprocess.run(["git", "-C", ROOT, "show", "HEAD:" + os.path.relpath(path, ROOT)], capture_output=True)
    return r.stdout if r.returncode == 0 else None


def committed(path):
    """True if the file at HEAD is the file on disk. An archive kept in Git LFS is compared through its pointer's sha256."""
    b = head(path)
    if b is None or not os.path.exists(path):
        return False
    disk = open(path, "rb").read()
    if b.startswith(b"version https://git-lfs"):
        return ("oid sha256:" + sha(disk)).encode() in b
    return b == disk


def lane_zip():
    """The archive, rebuilt from the commits: deterministic bytes, plus its manifest."""
    rows, buf = [], io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for name in sorted(LANE):
            blob = git("show", f"{LANE[name]}:{LFC}{name}")
            if not blob:
                refuse(f"commit {LANE[name]} does not hold {LFC}{name}")
            if blob != open(os.path.join(ROOT, LFC, name), "rb").read():
                refuse(f"{LFC}{name} differs from commit {LANE[name]}")
            if any(b in blob for b in BADS):
                refuse(f"home path or repository URL in {LFC}{name}")
            zi = zipfile.ZipInfo(LFC + name, date_time=(2026, 12, 18, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(zi, blob)
            rows.append(dict(path=LFC + name, sha256=sha(blob), bytes=len(blob), commit=LANE[name]))
    zb = buf.getvalue()
    return zb, dict(count=len(rows), zip_sha256=sha(zb), zip_md5=md5(zb), zip_bytes=len(zb), files=rows)


def previous():
    d = json.load(open(PREV))["deposited"]
    if d["deposition_id"] != OLD_ID or len(d["files"]) != 14:
        refuse("the version 1.2 receipt does not name deposition 24641587 with fourteen files")
    return {f["name"]: f["md5"] for f in d["files"]}


def gates(mode, argv):
    n = 0
    old = previous(); n += 1
    if os.path.exists(RECEIPT):
        refuse("DR4OC1_v1_3_record.json exists: already published")
    n += 1
    zb, man = lane_zip()
    if not os.path.exists(ZIP) or open(ZIP, "rb").read() != zb:
        refuse("DR4LFC1_lane_2026.zip is missing or is not the archive the commits give: run --build")
    if json.load(open(MAN)) != man:
        refuse("DR4LFC1_lane_manifest.json does not describe the archive: run --build")
    n += 2
    for p in [TEX, PDF, META, AUDIT, ZIP, MAN, os.path.abspath(__file__)] + AOUT:
        if not committed(p):
            refuse(f"{os.path.relpath(p, ROOT)} is not committed at HEAD as on disk")
        n += 1
    tex = open(TEX, encoding="utf-8").read()
    if C1 not in tex or C2 not in tex or "Registration, Version 1.3" not in tex:
        refuse("the note does not name both commits and version 1.3")
    n += 1
    txt = subprocess.run(["pdftotext", PDF, "-"], capture_output=True, text=True).stdout
    if not txt or "Version 1.3" not in txt or C2 not in txt or "A correction, made after the data" not in txt:
        refuse("the PDF text is unreadable or is not the version 1.3 build")
    if "/" + "Users/" in txt or "github" + ".com" in txt.lower():
        refuse("home path or repository URL in the PDF text")
    n += 2
    a = subprocess.run([sys.executable, "-B", AUDIT], capture_output=True, text=True)
    if a.returncode != 0 or "extra checks failed: 0" not in a.stdout:
        refuse("the audit does not pass:\n" + a.stdout[-600:])
    m = subprocess.run([sys.executable, "-B", AUDIT, "--mutate"], capture_output=True, text=True)
    if m.returncode != 0:
        refuse("the audit's mutated twin does not bite:\n" + m.stdout[-300:])
    subprocess.run([sys.executable, "-B", AUDIT], capture_output=True)   # leave the unmutated output as the last one written
    for p in AOUT:
        if not committed(p):
            refuse(f"{os.path.basename(p)} as committed is not what the audit writes now")
    n += 3
    for p in [TEX, PDF, META, MAN] + AOUT:
        if any(b in open(p, "rb").read() for b in BADS):
            refuse(f"home path or repository URL in {os.path.basename(p)}")
        n += 1
    meta = json.load(open(META))
    md = meta["metadata"]
    if md.get("version") != "1.3" or f"NEW VERSION of deposition {OLD_ID}" not in meta["built_from"]["record"] or "That was wrong" not in md["description"]:
        refuse("the metadata is not the version 1.3 correction of 24641587")
    n += 1
    dec = None
    if mode in ("--check", "--publish"):
        if "--decision" not in argv or argv.index("--decision") + 1 >= len(argv):
            refuse("no --decision <committed file>")
        rel = argv[argv.index("--decision") + 1]; path = os.path.join(ROOT, rel); b = head(path)
        if b is None or not os.path.exists(path) or open(path, "rb").read() != b:
            refuse(f"{rel} is not committed at HEAD as on disk")
        last = git("log", "-1", "--format=%H", "--", rel).decode().strip()
        if git("diff-tree", "--no-commit-id", "--name-only", "-r", last).decode().split() != [rel]:
            refuse(f"commit {last[:10]} does not hold the decision alone")
        if b"DR4OC1" not in b or b"1.3" not in b or b"Zenodo" not in b or any(x in b for x in BADS):
            refuse("the decision file does not name DR4OC1, 1.3 and Zenodo, or holds a home path")
        base = os.path.basename(rel)
        if not (base.startswith("CARLS_DECISION_2026-") and base.endswith("_DR4OC1_V1_3_ZENODO.md")) or os.path.dirname(path) != HERE:
            refuse("the decision file is not CARLS_DECISION_<date>_DR4OC1_V1_3_ZENODO.md in this lane")
        dec = (rel, b, last[:10]); n += 4
    return dict(n=n, old=old, zb=zb, man=man, meta=md, dec=dec, pages=txt.count("\f"),
                audit=a.stdout.strip().splitlines()[-1], twin=m.stdout.strip().splitlines()[-1])


def public_check():
    import urllib.request
    old = previous()
    def get(url):
        with urllib.request.urlopen(urllib.request.Request(url, headers={"Accept": "application/json"}), timeout=40) as r:
            return json.load(r)
    rec = get(f"https://zenodo.org/api/records/{OLD_ID}")
    got = {f["key"]: f["checksum"].replace("md5:", "") for f in rec["files"]}
    vers = get(f"https://zenodo.org/api/records/{OLD_ID}/versions?size=25")["hits"]["hits"]
    latest = max(int(h["id"]) for h in vers)
    print(f"public record {OLD_ID}: version {rec['metadata'].get('version')}, {len(got)} files; names and md5 equal to the version 1.2 receipt: {got == old}")
    print(f"versions on record: {len(vers)}; latest deposition {latest}; version 1.2 is the latest: {latest == OLD_ID}")
    return 0 if got == old and latest == OLD_ID else 1


def publish(g):
    spec = importlib.util.spec_from_file_location("zhelp", HELP); H = importlib.util.module_from_spec(spec); spec.loader.exec_module(H)
    req, BASE = H.req, H.BASE
    tok = H.token()
    old, (rel, decb, dech) = g["old"], g["dec"]
    new = [(os.path.basename(PDF), open(PDF, "rb").read()), (os.path.basename(rel), decb), (os.path.basename(ZIP), g["zb"])]
    if "--resume" in sys.argv:
        dep_id = sys.argv[sys.argv.index("--resume") + 1]
    else:
        st, nv = req("POST", f"{BASE}/deposit/depositions/{OLD_ID}/actions/newversion", tok, tries=1)
        if st not in (200, 201):
            sys.exit(f"newversion failed [{st}]: {nv}")
        st, dep = req("GET", nv["links"]["latest_draft"], tok, tries=6)
        if st != 200:
            sys.exit(f"cannot fetch the new-version draft [{st}]")
        dep_id = dep["id"]
    print(f"draft {dep_id} (new version of {OLD_ID}); rerun with --resume {dep_id} if anything below fails")

    def server():
        s, d = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        if s != 200:
            sys.exit(f"cannot fetch draft [{s}]; rerun with --resume {dep_id}")
        return d, {f["filename"]: f.get("checksum", "").replace("md5:", "") for f in d.get("files", [])}
    dep, have = server()
    for name, m in old.items():   # version 1.2's files are kept, and must be version 1.2's bytes
        if have.get(name) != m:
            sys.exit(f"inherited file {name} missing or not version 1.2's md5 -- refusing; draft {dep_id} left unpublished")
    print(f"inherited files kept, md5 equal to version 1.2: {len(old)} files")
    for fn, blob in new:
        if have.get(fn) == md5(blob):
            print(f"already on server: {fn}"); continue
        req("PUT", f"{dep['links']['bucket']}/{fn}", tok, raw=blob, ctype="application/octet-stream", tries=1)
        _, have = server()
        if have.get(fn) != md5(blob):
            sys.exit(f"upload of {fn} not confirmed; rerun with --resume {dep_id}")
        print(f"uploaded {fn} ({len(blob)} bytes, md5 {md5(blob)})")
    want = dict(old); want.update({fn: md5(blob) for fn, blob in new})
    _, have = server()
    if have != want:
        sys.exit(f"draft files are not version 1.2's fourteen plus the three new ones -- refusing to publish; draft {dep_id}")
    print(f"file list clean: {len(have)} files")
    meta = dict(g["meta"]); meta["publication_date"] = datetime.date.today().isoformat()
    st, x = req("PUT", f"{BASE}/deposit/depositions/{dep_id}", tok, data={"metadata": meta}, tries=6)
    if st not in (200, 201):
        sys.exit(f"metadata failed [{st}]: {x}; draft {dep_id} left unpublished")
    print("metadata attached")
    st, pub = req("POST", f"{BASE}/deposit/depositions/{dep_id}/actions/publish", tok, tries=1)
    if st not in (200, 202):
        d, _ = server()
        if d.get("submitted"):
            pub = d; print("publish response lost, but the record is live")
        else:
            sys.exit(f"NOT published [{st}]; files uploaded; rerun with --resume {dep_id}")
    _, after = server()
    doi = pub.get("doi") or pub.get("metadata", {}).get("doi")
    print(f"PUBLISHED v1.3  DOI = {doi}  deposition {dep_id}  read-back equal: {after == want}")
    json.dump(dict(record="DR4OC1 version 1.3 (a correction; new version of 24641587)", deposition_id=int(dep_id), doi=doi, previous=OLD_ID,
                   conceptdoi=pub.get("conceptdoi"), decision=rel, decision_commit=dech, publication_date=meta["publication_date"],
                   files=[dict(name=k, md5=v) for k, v in sorted(after.items())], read_back_equal=after == want,
                   line="A correction made after the data; no registered rule, scorer, threshold, prediction or label changes."),
              open(RECEIPT, "w"), indent=1)


if __name__ == "__main__":
    mode = [m for m in MODES if m in sys.argv]
    if len(mode) != 1:
        refuse("say exactly one of " + " / ".join(MODES))
    mode = mode[0]
    if mode == "--build":
        zb, man = lane_zip()
        open(ZIP, "wb").write(zb); json.dump(man, open(MAN, "w"), indent=1)
        print(f"built {os.path.basename(ZIP)}: {man['count']} files, {man['zip_bytes']} bytes, sha256 {man['zip_sha256'][:16]}"); sys.exit(0)
    if mode == "--public-check":
        sys.exit(public_check())
    g = gates(mode, sys.argv)
    if mode == "--publish":
        publish(g); sys.exit(0)
    print(f"{mode}: gates passed, {g['n']} checks ({g['audit']}; {g['twin']}); Zenodo not contacted, token not read")
    print(f"  kept     version 1.2's {len(g['old'])} files, byte for byte (deposition {OLD_ID})")
    print(f"  add      {os.path.basename(PDF)}  {g['pages']} pp  {os.path.getsize(PDF)} bytes  md5 {md5(open(PDF, 'rb').read())}")
    print(f"  add      {os.path.basename(ZIP)}  {g['man']['count']} files  {g['man']['zip_bytes']} bytes  md5 {g['man']['zip_md5']}")
    if g["dec"]:
        print(f"  add      {os.path.basename(g['dec'][0])}  {len(g['dec'][1])} bytes  md5 {md5(g['dec'][1])}  (alone in commit {g['dec'][2]})")
    else:
        print("  add      the decision file, once it is committed on its own (--decision <file> --check)")
    print(f"  metadata version {g['meta']['version']}; new version of deposition {OLD_ID}")
