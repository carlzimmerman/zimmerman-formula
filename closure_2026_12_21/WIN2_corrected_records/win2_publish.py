#!/usr/bin/env python3
"""One deposit kit for the corrected records of WIN2: each is a NEW VERSION of a live Zenodo record, never a new record.

  python3 -B win2_publish.py RECORD --prepare                    every gate but the decision; never contacts Zenodo or reads the token
  python3 -B win2_publish.py RECORD --public-check               reads the public record without a token: is it still the latest version, with our files?
  python3 -B win2_publish.py RECORD --decision <file> --check    every gate
  python3 -B win2_publish.py RECORD --decision <file> --publish  only on Carl's explicit go
RECORD is DR4FIRST1, WBC14, WBC16 or DR4RES1 (version 2.1, prepared 22 December, not deposited).

Gates: the receipt of the live version names the deposition; no receipt of this version exists; every file to deposit is
committed as it is on disk; the audit passes and its mutated twin fails, and both outputs are the committed ones; the PDF
says what this version must say; no home path or repository URL in any file, archive member or PDF text; the metadata is
this version of that deposition; nothing is on hold (HOLD.md in the record's folder stops the kit); the decision file is
committed on its own, as on disk, in the record's folder, and names the record, the version and Zenodo.
HTTP helpers and token() are those of closure_2026_11_15/DR4REC1_gaia_dr4_predata_record/DR4REC1_zenodo_publish.py.
"""
import datetime, hashlib, importlib.util, io, json, os, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
HELP = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record", "DR4REC1_zenodo_publish.py")
W14, W16 = "closure_2026_12_18/WBC14_wbc13_verification", "closure_2026_12_18/WBC16_wbc15_verification"
KIT = "closure_2026_12_03/DR4FIRST1_first_measurements_kit"
REC = {
    "DR4FIRST1": dict(dir="DR4FIRST1_v1_1", version="1.1", old=24808043, receipt=f"{KIT}/DR4FIRST1_record.json", audit="dr4first1_v1_1_audit.py",
                      files=["DR4FIRST1_gaia_dr4_first_measurements_2026.pdf", f"/{KIT}/DR4FIRST1_archive_2026.zip", "OCR1C_lane_2026.zip"],
                      says=["version 1.1, 21 December 2026", "one number corrected", "227.4"]),
    "WBC14": dict(dir="WBC14_v1_2", version="1.2", old=25397900, receipt=f"{W14}/note/WBC14_zenodo_record_v1_1.json", audit="wbc14_v1_2_audit.py",
                  files=["NOTE.pdf", "WBC14_new_v1_2.csv", "WBC14_listed_before_v1_2.csv", "WBC14_v1_2_archive.zip"], says=["Correction to version 1.1"], also=["../win2_star_audit.py", "../win2_star_notes.py", "NOTE.typ"]),
    "WBC16": dict(dir="WBC16_v1_1", version="1.1", old=25400156, receipt=f"{W16}/note/WBC16_zenodo_record.json", audit="wbc16_v1_1_audit.py",
                  files=["NOTE.pdf", "WBC16_new_v1_1.csv", "WBC16_listed_before_v1_1.csv", "WBC16_v1_1_archive.zip"], says=["Correction to version 1.0"], also=["../win2_star_audit.py", "../win2_star_notes.py", "NOTE.typ"]),
    "DR4RES1": dict(dir="../../closure_2026_12_22/DR4RES1_v2_1_parallax", version="2.1", old=24763220, receipt="closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_record_v2_0.json", audit="dr4res1_v2_1_audit.py",
                    files=["DR4RES1_gaia_dr4_results_2026.pdf", "DR4RES1_v2_1_correction_2026.zip"], says=["Version 2.1, 22 December 2026", "something this note did not say", "1.1100"], also=["dr4res1_v2_1_make.py", "zenodo_make.py"]),
}
BADS = (b"/" + b"Users/", b"github" + b".com/carl")


def refuse(m): sys.exit("REFUSED: " + m + " -- nothing deposited")
def md5(b): return hashlib.md5(b).hexdigest()
def rd(p): return open(p, "rb").read()
def git(*a): return subprocess.run(["git", "-C", ROOT, *a], capture_output=True)


def committed(p):
    r = git("show", "HEAD:" + os.path.relpath(p, ROOT))
    if r.returncode or not os.path.exists(p): return False
    if r.stdout.startswith(b"version https://git-lfs"): return ("oid sha256:" + hashlib.sha256(rd(p)).hexdigest()).encode() in r.stdout
    return r.stdout == rd(p)


def clean(name, b):
    if any(x in b for x in BADS): refuse(f"home path or repository URL in {name}")
    if name.endswith(".zip"):
        z = zipfile.ZipFile(io.BytesIO(b))
        for n in z.namelist(): clean(f"{name}:{n}", z.read(n))


def gates(name, argv, decide):
    c = REC[name]; D = os.path.normpath(os.path.join(HERE, c["dir"])); n = 0
    path = lambda f: os.path.join(ROOT, f[1:]) if f.startswith("/") else os.path.join(D, f)
    if json.load(open(os.path.join(ROOT, c["receipt"])))["deposition_id"] != c["old"]: refuse(f"the receipt does not name deposition {c['old']}")
    receipt = os.path.join(D, "zenodo_record.json")
    if os.path.exists(receipt): refuse("zenodo_record.json exists: already deposited")
    if os.path.exists(os.path.join(D, "HOLD.md")): refuse("HOLD.md: " + open(os.path.join(D, "HOLD.md")).read().strip().splitlines()[0])
    n += 3
    audit = os.path.join(D, c["audit"]); outs = [audit[:-3] + ".out", audit[:-3] + "_MUTATE.out"]; meta_p = os.path.join(D, "zenodo.json")
    local = {}
    for f in c["files"]:
        if not committed(path(f)): refuse(f"{os.path.basename(f)} is not committed at HEAD as on disk")
        b = rd(path(f)); clean(os.path.basename(f), b); local[os.path.basename(f)] = b; n += 2
    a = subprocess.run([sys.executable, "-B", audit], capture_output=True, text=True, cwd=D)
    if a.returncode: refuse("the audit does not pass:\n" + (a.stdout + a.stderr)[-600:])
    m = subprocess.run([sys.executable, "-B", audit, "--mutate"], capture_output=True, text=True, cwd=D)
    if m.returncode: refuse("the audit's mutated twin does not bite:\n" + (m.stdout + m.stderr)[-300:])
    for p in [audit, meta_p, os.path.abspath(__file__)] + outs + [os.path.normpath(os.path.join(D, x)) for x in c.get("also", [])]:
        if not committed(p): refuse(f"{os.path.basename(p)} is not committed at HEAD as on disk")
        clean(os.path.basename(p), rd(p) if p != os.path.abspath(__file__) else b""); n += 1
    txt = subprocess.run(["pdftotext", path(c["files"][0]), "-"], capture_output=True, text=True).stdout; flat = " ".join(txt.split())
    if any(s not in flat for s in c["says"]) or "/" + "Users/" in txt or "github" + ".com/carl" in txt.lower(): refuse("the PDF is not this version's build, or holds a home path or repository URL")
    meta = json.load(open(meta_p)); md = meta["metadata"]
    if md["version"] != c["version"] or f"NEW VERSION of deposition {c['old']}" not in meta["built_from"]["record"]: refuse(f"the metadata is not version {c['version']} of {c['old']}")
    n += 4; dec = None
    if decide:
        if "--decision" not in argv or argv.index("--decision") + 1 >= len(argv): refuse("no --decision <committed file>")
        rel = argv[argv.index("--decision") + 1]; p = os.path.join(ROOT, rel)
        if not committed(p) or os.path.dirname(os.path.abspath(p)) != D: refuse(f"{rel} is not committed in {c['dir']} as on disk")
        last = git("log", "-1", "--format=%H", "--", rel).stdout.decode().strip()
        if git("diff-tree", "--no-commit-id", "--name-only", "-r", last).stdout.decode().split() != [rel]: refuse(f"commit {last[:10]} does not hold the decision alone")
        b = rd(p); clean(rel, b)
        if any(w not in b for w in (name.encode(), c["version"].encode(), b"Zenodo")): refuse(f"the decision does not name {name}, {c['version']} and Zenodo")
        local[os.path.basename(rel)] = b; dec = (rel, last[:10]); n += 5
    return dict(c=c, n=n, local=local, meta=md, dec=dec, receipt=receipt, pages=txt.count("\f"), audit=a.stdout.strip().splitlines()[-1], twin=m.stdout.strip().splitlines()[-1])


def public_check(name):
    import urllib.request
    c = REC[name]; r = json.load(open(os.path.join(ROOT, c["receipt"])))
    get = lambda u: json.load(urllib.request.urlopen(urllib.request.Request(u, headers={"Accept": "application/json"}), timeout=40))
    rec = get(f"https://zenodo.org/api/records/{c['old']}"); got = {f["key"]: f["checksum"].replace("md5:", "") for f in rec["files"]}
    latest = max(int(h["id"]) for h in get(f"https://zenodo.org/api/records/{c['old']}/versions?size=25")["hits"]["hits"])
    same = got == {f["name"]: f["md5"] for f in r["files"]}
    print(f"{name}: live version {rec['metadata'].get('version')}, {len(got)} files, equal to our receipt: {same}; it is the latest version: {latest == c['old']}")
    return int(not (same and latest == c["old"]))


def publish(name, g):
    spec = importlib.util.spec_from_file_location("zhelp", HELP); H = importlib.util.module_from_spec(spec); spec.loader.exec_module(H)
    if public_check(name): sys.exit("the live record is not the version this one replaces -- nothing deposited")
    req, BASE, tok = H.req, H.BASE, H.token(); old = g["c"]["old"]; want = {k: md5(b) for k, b in g["local"].items()}
    st, nv = req("POST", f"{BASE}/deposit/depositions/{old}/actions/newversion", tok, tries=1)
    if st not in (200, 201): sys.exit(f"newversion failed [{st}] {nv}")
    st, dep = req("GET", nv["links"]["latest_draft"], tok, tries=6)
    if st != 200: sys.exit(f"cannot fetch the draft [{st}]")
    dep_id = dep["id"]; print(f"draft {dep_id} (new version of {old})")
    for f in dep.get("files", []): req("DELETE", f"{BASE}/deposit/depositions/{dep_id}/files/{f['id']}", tok, tries=3)   # inherited copies in the draft only
    for k, b in g["local"].items(): req("PUT", f"{dep['links']['bucket']}/{k}", tok, raw=b, ctype="application/octet-stream", tries=2)

    def server():
        s, d = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        return {f["filename"]: f.get("checksum", "").replace("md5:", "") for f in d.get("files", [])} if s == 200 else {}
    if server() != want: sys.exit(f"the draft's files are not the local ones; draft {dep_id} left unpublished")
    meta = dict(g["meta"]); meta["publication_date"] = datetime.date.today().isoformat()
    st, x = req("PUT", f"{BASE}/deposit/depositions/{dep_id}", tok, data={"metadata": meta}, tries=6)
    if st not in (200, 201): sys.exit(f"metadata failed [{st}] {x}; draft {dep_id} left unpublished")
    st, pub = req("POST", f"{BASE}/deposit/depositions/{dep_id}/actions/publish", tok, tries=1)
    if st not in (200, 202): sys.exit(f"NOT published [{st}] {pub}; draft {dep_id}")
    after = server(); doi = pub.get("doi") or pub.get("metadata", {}).get("doi")
    print(f"PUBLISHED {name} {g['c']['version']}  DOI = {doi}  deposition {dep_id}  read-back equal: {after == want}")
    json.dump(dict(record=f"{name} version {g['c']['version']} (a correction; new version of {old})", deposition_id=int(dep_id), doi=doi, previous=old,
                   conceptdoi=pub.get("conceptdoi"), decision=g["dec"][0], decision_commit=g["dec"][1], files=[dict(name=k, md5=v) for k, v in sorted(after.items())],
                   read_back_equal=after == want), open(g["receipt"], "w"), indent=1)


if __name__ == "__main__":
    mode = [m for m in ("--prepare", "--public-check", "--check", "--publish") if m in sys.argv]
    if len(sys.argv) < 3 or sys.argv[1] not in REC or len(mode) != 1: sys.exit(__doc__)
    name, mode = sys.argv[1], mode[0]
    if mode == "--public-check": sys.exit(public_check(name))
    g = gates(name, sys.argv, mode != "--prepare")
    if mode == "--publish": publish(name, g); sys.exit(0)
    print(f"{name} {mode}: gates passed, {g['n']} checks ({g['audit']}; {g['twin']}); Zenodo not contacted, token not read")
    for k, b in g["local"].items(): print(f"  {k}  {len(b)} bytes  md5 {md5(b)}")
    print(f"  version {g['c']['version']}, a new version of deposition {g['c']['old']}; note {g['pages']} pages; " + ("decision " + g["dec"][0] if g["dec"] else "needs Carl's dated decision file, committed on its own"))
