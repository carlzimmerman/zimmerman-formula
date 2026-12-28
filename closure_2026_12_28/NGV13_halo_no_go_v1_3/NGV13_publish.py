#!/usr/bin/env python3
"""NGV13: errata-only NEW VERSION 1.3 of "A No-Go for the Counted-Once Halo of a Conserved Cold Field" (version 1.2 =
deposition 24651726, concept DOI 10.5281/zenodo.24504172). Never a new record. Adapted from
closure_2026_12_27/RGV7_rapidity_gap_errata/RGV7_publish.py.

  python3 -B NGV13_publish.py --prepare                                       file gates only; no network; token not read
  python3 -B NGV13_publish.py --decision <committed decision file> --check    all gates; no network; token not read
  python3 -B NGV13_publish.py --decision <committed decision file> --publish  all gates, then the new version; run once
  ... --publish --draft <id>   the same, continuing the unpublished new-version draft an interrupted run left behind

Gates in every mode: no receipt yet; the check program is run again and must pass, its twin must fail as declared; its
stored output must certify exactly the files on disk (md5); both files differ from version 1.2's.
Only reported in --prepare, refused in --check and --publish: a file not committed at HEAD as on disk; a draft mark in the
TeX or PDF; a status other than READY; a publication date other than that of the decision file. The decision file is this
folder's CARLS_DECISION_<date>_NGV13_ZENODO.md, committed, naming Zenodo, the record and version 1.3.
When Carl decides, the version line and the status must be changed in ngv13_build.py and ngv13_check.py, then rebuilt.
In --publish: version 1.2 must still serve its two files; the draft is read back (names, md5, sizes) before publishing
and again after. HTTP helpers and token() are those of DR4REC1_zenodo_publish.py, loaded only in --publish.
Information only: errata. kappa = 1/2 FITTED. Adopts nothing.
"""
import hashlib, importlib.util, json, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT); STEM = "NOGO1_counted_once_halo_no_go"
HELP = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record", "DR4REC1_zenodo_publish.py")
PIN = "closure_2026_11_28/deposit_nogo1_v1_2/readback.json"
TEX, PDF, META, SUPP = (f"{REL}/{STEM}_{x}" for x in ("2026.tex", "2026.pdf", "2026.zenodo.json", "supplement_2026.zip"))
KIT = [f"{REL}/{n}" for n in ("NGV13_BLOCK.tex", "NGV13_PARAGRAPH.html", "ngv13_build.py", "ngv13_check.py", "ngv13_check.out",
                              "ngv13_check_MUTATE.out", "NGV13_publish.py")]
RECEIPT = os.path.join(HERE, "NGV13_record.json"); OLD, CONCEPT = 24651726, "24504172"
MODES = ("--prepare", "--check", "--publish")


def as_committed(p):      # zips are kept by Git LFS: the commit holds a pointer with the file's sha256
    h, d = head(p), rd(p)
    return h == d or bool(h) and h.startswith(b"version https://git-lfs") and f"oid sha256:{hashlib.sha256(d).hexdigest()}".encode() in h
def refuse(m): sys.exit("REFUSED: " + m + " -- Zenodo not contacted, token not read")
def md5(b): return hashlib.md5(b).hexdigest()
def rd(rel): return open(os.path.join(ROOT, rel), "rb").read()
def head(rel):
    r = subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{rel}"], capture_output=True)
    return r.stdout if r.returncode == 0 else None


def gates(argv):
    mode = [m for m in MODES if m in argv]; perm = day = None
    if len(mode) != 1: refuse("say exactly one of --prepare / --check / --publish")
    mode = mode[0]
    if mode == "--prepare":
        if "--decision" in argv: refuse("--prepare takes no decision file; it never deposits")
    else:
        if "--decision" not in argv or argv.index("--decision") + 1 >= len(argv): refuse("no --decision <committed file>")
        perm = argv[argv.index("--decision") + 1]
        d = re.fullmatch(re.escape(REL) + r"/CARLS_DECISION_(\d{4}-\d\d-\d\d)_NGV13_ZENODO\.md", perm)
        if not d: refuse(f"the decision file must be {REL}/CARLS_DECISION_<date>_NGV13_ZENODO.md")
        day = d[1]; b = head(perm)
        if b is None or not os.path.exists(os.path.join(ROOT, perm)) or rd(perm) != b: refuse(f"{perm} is not committed at HEAD as on disk")
        if any(w not in b for w in (b"Zenodo", b"Counted-Once Halo", b"version 1.3", str(OLD).encode())): refuse("the decision file does not name Zenodo, the record and version 1.3")
    if os.path.exists(RECEIPT): refuse("NGV13_record.json exists: already published")

    owed = [f"not committed at HEAD as on disk: {os.path.basename(p)}" for p in [TEX, PDF, META, SUPP] + KIT if not as_committed(p)]
    stored = {n: rd(f"{REL}/{n}") for n in ("ngv13_check.out", "ngv13_check_MUTATE.out")}
    for args, name, code in (([], "ngv13_check.out", 0), (["MUTATE"], "ngv13_check_MUTATE.out", 1)):
        r = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "ngv13_check.py")] + args, capture_output=True)
        if r.returncode != code or r.stdout != stored[name]: refuse(f"ngv13_check.py {' '.join(args)} does not exit {code} with its stored output")
    log = stored["ngv13_check.out"].decode()
    if "ALL CHECKS PASS" not in log or "FAIL" in log or any(md5(rd(p)) not in log for p in (TEX, PDF, META, SUPP)): refuse("ngv13_check.out does not certify the files on disk")
    if "TWIN: DETECTED" not in stored["ngv13_check_MUTATE.out"].decode(): refuse("the sabotaged twin is not detected as declared")
    prev = {f["key"]: (f["checksum"][4:], f["size"]) for f in json.loads(rd(PIN))["files"]}
    local = {os.path.basename(p): p for p in (PDF, SUPP)}
    if set(prev) != set(local): refuse("the two files are not those of version 1.2 by name")
    for n, p in local.items():
        if md5(rd(p)) == prev[n][0]: refuse(f"{n} is to be replaced but equals version 1.2")

    txt = subprocess.run(["pdftotext", os.path.join(ROOT, PDF), "-"], capture_output=True, text=True).stdout
    whole = json.loads(rd(META)); meta = whole["metadata"]
    if meta["version"] != "1.3": refuse("the metadata version is not 1.3")
    if re.search(r"not deposited|draft of", " ".join(txt.split())): owed.append("the paper still carries its draft mark")
    if whole["prepared"]["status"] != "READY": owed.append(f"the record text says {whole['prepared']['status']}")
    if day and meta["publication_date"] != day: owed.append("publication_date is not the day of the decision")
    if owed and mode != "--prepare": refuse("; ".join(owed))
    for o in owed: print("still owed before --check or --publish:", o)
    print(f"2 files replaced ({', '.join(f'{n} {len(rd(p))} bytes' for n, p in local.items())}); metadata version {meta['version']}")
    return mode, meta, perm, prev, local


def publish(meta, perm, prev, local, draft=None):
    spec = importlib.util.spec_from_file_location("dr4rec1pub", HELP); K = importlib.util.module_from_spec(spec); spec.loader.exec_module(K)
    req, BASE = K.req, K.BASE; tok = K.token()
    def listing(i):
        s, d = req("GET", f"{BASE}/deposit/depositions/{i}", tok, tries=6)
        return ({f["filename"]: (f.get("checksum", "").replace("md5:", ""), f.get("filesize")) for f in d.get("files", [])}, d) if s == 200 else ({}, {})
    if listing(OLD)[0] != prev: sys.exit(f"the live version ({OLD}) does not serve the pinned files; nothing created")
    want = {n: (md5(rd(p)), len(rd(p))) for n, p in local.items()}
    if draft is None:
        st, d = req("POST", f"{BASE}/deposit/depositions/{OLD}/actions/newversion", tok, tries=1)
        if st not in (200, 201): sys.exit(f"newversion failed [{st}] {d}")
        url = d["links"]["latest_draft"]
    else: url = f"{BASE}/deposit/depositions/{draft}"
    st, dr = req("GET", url, tok, tries=6)
    if st != 200: sys.exit(f"cannot fetch the new draft [{st}]")
    if dr.get("submitted") or str(dr.get("conceptrecid")) != CONCEPT: sys.exit(f"{dr.get('id')} is not an unpublished draft of this record")
    i, bucket = dr["id"], dr["links"]["bucket"]; print(f"new-version draft {i}")
    for f in dr.get("files", []):
        if want.get(f["filename"], ("",))[0] != f.get("checksum", "").replace("md5:", ""):
            req("DELETE", f"{BASE}/deposit/depositions/{i}/files/{f['id']}", tok, tries=3)
    for n, p in local.items():
        if listing(i)[0].get(n) == want[n]: continue
        st, _ = req("PUT", f"{bucket}/{n}", tok, raw=rd(p), ctype="application/octet-stream", tries=3)
        if st not in (200, 201) and listing(i)[0].get(n) != want[n]: sys.exit(f"upload failed {n} [{st}]; draft {i} left unpublished")
    if listing(i)[0] != want: sys.exit(f"draft files differ from the local ones; draft {i} left unpublished")
    st, _ = req("PUT", f"{BASE}/deposit/depositions/{i}", tok, data={"metadata": meta}, tries=6)
    if st not in (200, 201): sys.exit(f"metadata failed [{st}]; draft {i} left unpublished")
    st, pub = req("POST", f"{BASE}/deposit/depositions/{i}/actions/publish", tok, tries=1)
    if st not in (200, 202):
        _, pub = listing(i)
        if not pub.get("submitted"): sys.exit(f"NOT published [{st}]; draft {i}")
    after, _ = listing(i); doi = pub.get("doi") or pub.get("metadata", {}).get("doi")
    print(f"PUBLISHED 1.3  DOI = {doi}  deposition {i}  read-back equal: {after == want}")
    json.dump(dict(record="A No-Go for the Counted-Once Halo of a Conserved Cold Field, version 1.3 (errata only)", deposition_id=int(i), doi=doi,
                   conceptdoi=pub.get("conceptdoi"), previous=OLD, decision=perm, files=[dict(name=k, md5=v[0], bytes=v[1]) for k, v in sorted(after.items())],
                   read_back_equal=after == want, line="Errata only, four corrections. kappa = 1/2 FITTED. Adopts nothing."), open(RECEIPT, "w"), indent=1)


if __name__ == "__main__":
    mode, meta, perm, prev, local = gates(sys.argv[1:])
    if mode != "--publish":
        print(f"{mode}: file gates passed{' (decision gate not run)' if mode == '--prepare' else ''}; Zenodo not contacted, token not read"); sys.exit(0)
    publish(meta, perm, prev, local, sys.argv[sys.argv.index("--draft") + 1] if "--draft" in sys.argv else None)
