#!/usr/bin/env python3
"""Kappa-half flagship paper v1.9: publish a NEW VERSION of deposition 25365928 (v1.8) (concept 10.5281/zenodo.25331605).

  python3 -B FLAGSHIP_publish_v1_9.py --decision <committed decision file> --check | --publish

Gates: decision file committed at HEAD as on disk and names the flagship and Zenodo; every deposit file is committed at
HEAD as on disk; no home path in any archived file; no home path or repository URL in the PDF text; the v1.8 receipt exists and the v1.9 receipt does not; metadata is version 1.9 of 25365928.
The archive adds the K14 review paper (source and PDF), the independent review folder and the TSC1/TCV1 lane folders; the internal review handoff is left out.
The draft keeps no v1.8 file: PDF and archive are replaced.
HTTP helpers and token() are those of DR4REC1_zenodo_publish.py, imported read-only. Information only; adopts nothing.
"""
import glob, hashlib, importlib.util, json, os, subprocess, sys, zipfile
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE)
ROOT = subprocess.run(["git", "-C", HERE, "rev-parse", "--show-toplevel"], capture_output=True, text=True).stdout.strip()
PDF = os.path.join(HERE, "kappa_half_flagship_2026.pdf"); ZIP = os.path.join(HERE, "kappa_half_flagship_archive_2026.zip")
META = os.path.join(HERE, "FLAGSHIP_v1_9.zenodo.json"); RECEIPT0 = os.path.join(HERE, "FLAGSHIP_record_v1_8.json")
RECEIPT = os.path.join(HERE, "FLAGSHIP_record_v1_9.json"); OLD_ID = 25365928
HELP = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record", "DR4REC1_zenodo_publish.py")
PAPER = ["kappa_half_flagship_2026.tex", "make_figures.py", "README.md", "FLAGSHIP_publish_v1_9.py", "FLAGSHIP_v1_9.zenodo.json", "kappa_logic_closure_2026.tex", "kappa_logic_closure_2026.pdf"] + \
        [os.path.relpath(p, HERE) for p in sorted(glob.glob(os.path.join(HERE, "figures", "*")))]
EXTRA = [(os.path.join(LANE, "claude_review_2026_12_17"), "independent_review"),
         (os.path.join(ROOT, "closure_2026_12_17", "TSC1_tvp_a0_scatter"), "TSC1_tvp_a0_scatter"),
         (os.path.join(ROOT, "closure_2026_12_17", "TCV1_tvp3_one_patch"), "TCV1_tvp3_one_patch")]
LANEF = sorted(f for f in os.listdir(LANE) if os.path.isfile(os.path.join(LANE, f)) and not f.startswith("REVIEW_FOR_CLAUDE"))

def refuse(m): sys.exit("REFUSED: " + m + " -- Zenodo not contacted, token not read")
def md5(p): return hashlib.md5(open(p, "rb").read()).hexdigest()
def head(path):
    r = subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{os.path.relpath(path, ROOT)}"], capture_output=True)
    return r.stdout if r.returncode == 0 else None

def gates(argv):
    if ("--check" in argv) == ("--publish" in argv): refuse("say exactly one of --check / --publish")
    if "--decision" not in argv or argv.index("--decision") + 1 >= len(argv): refuse("no --decision <committed file>")
    perm = argv[argv.index("--decision") + 1]; b = head(os.path.join(ROOT, perm))
    if b is None or open(os.path.join(ROOT, perm), "rb").read() != b: refuse(f"{perm} is not committed at HEAD as on disk")
    if b"flagship" not in b or b"Zenodo" not in b or b"1.9" not in b: refuse("decision file does not name the flagship, 1.9 and Zenodo")
    if not os.path.exists(RECEIPT0) or json.load(open(RECEIPT0))["deposition_id"] != OLD_ID: refuse("no v1.8 receipt for 25365928")
    if os.path.exists(RECEIPT): refuse("FLAGSHIP_record_v1_9.json exists: already published")
    if "(flagship version 1.9)" not in open(os.path.join(HERE, "kappa_half_flagship_2026.tex")).read(): refuse("tex is not version 1.9")
    entries = [(os.path.join(HERE, f), f"kappa_half_flagship/paper/{f}") for f in PAPER] + \
              [(os.path.join(LANE, f), f"kappa_half_flagship/lane/{f}") for f in LANEF] + \
              [(os.path.join(d, f), f"kappa_half_flagship/{tag}/{f}") for d, tag in EXTRA for f in sorted(os.listdir(d)) if os.path.isfile(os.path.join(d, f))]
    for p, _ in entries + [(PDF, None), (META, None)]:
        if head(p) != open(p, "rb").read(): refuse(f"{os.path.relpath(p, ROOT)} is not committed at HEAD as on disk")
    with zipfile.ZipFile(ZIP, "w", zipfile.ZIP_DEFLATED) as z:
        for p, arc in entries:
            bb = open(p, "rb").read()
            if b"/" + b"Users/" in bb or b"github" + b".com/" in bb: refuse(f"home path or repository URL in {arc}")
            zi = zipfile.ZipInfo(arc, date_time=(2026, 12, 17, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED; z.writestr(zi, bb)
    meta = json.load(open(META))
    if meta["metadata"]["version"] != "1.9" or "NEW VERSION of deposition 25365928" not in meta["built_from"]["record"]: refuse("metadata is not v1.9 of 25365928")
    txt = subprocess.run(["pdftotext", PDF, "-"], capture_output=True, text=True).stdout
    if not txt or "/" + "Users/" in txt or "github" + ".com" in txt.lower(): refuse("PDF text unreadable or has a home path / repository URL")
    return meta["metadata"], perm, len(entries)

def publish(meta, perm):
    spec = importlib.util.spec_from_file_location("zhelp", HELP); H = importlib.util.module_from_spec(spec); spec.loader.exec_module(H)
    req, BASE = H.req, H.BASE; tok = H.token()
    files = [PDF, ZIP]; local = {os.path.basename(p): (md5(p), os.path.getsize(p)) for p in files}
    st, d = req("POST", f"{BASE}/deposit/depositions/{OLD_ID}/actions/newversion", tok, tries=3)
    if st not in (200, 201): sys.exit(f"newversion failed [{st}] {d}")
    st, dr = req("GET", d["links"]["latest_draft"], tok, tries=6)
    if st != 200: sys.exit(f"cannot fetch new draft [{st}]")
    dep_id = dr["id"]; bucket = dr["links"]["bucket"]; print(f"new-version draft {dep_id}")
    for f in dr.get("files", []):
        req("DELETE", f"{BASE}/deposit/depositions/{dep_id}/files/{f['id']}", tok, tries=3)
    def server():
        s, d = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        return {f["filename"]: (f.get("checksum", "").replace("md5:", ""), f.get("filesize")) for f in d.get("files", [])} if s == 200 else {}
    for p in files:
        req("PUT", f"{bucket}/{os.path.basename(p)}", tok, raw=open(p, "rb").read(), ctype="application/octet-stream", tries=1)
    got = server()
    if got != local: sys.exit(f"draft files {got} != local {local}; draft {dep_id} left unpublished")
    import datetime; meta = dict(meta); meta["publication_date"] = datetime.date.today().isoformat()
    st, x = req("PUT", f"{BASE}/deposit/depositions/{dep_id}", tok, data={"metadata": meta}, tries=6)
    if st not in (200, 201): sys.exit(f"metadata failed [{st}] {x}; draft {dep_id} left unpublished")
    st, pub = req("POST", f"{BASE}/deposit/depositions/{dep_id}/actions/publish", tok, tries=1)
    if st not in (200, 202): sys.exit(f"NOT published [{st}] {pub}; draft {dep_id}")
    after = server(); doi = pub.get("doi") or pub.get("metadata", {}).get("doi")
    print(f"PUBLISHED v1.9  DOI = {doi}  deposition {dep_id}  read-back equal: {after == local}")
    json.dump(dict(record="kappa-half flagship paper v1.9 (new version of 25365928)", deposition_id=int(dep_id), doi=doi, previous=OLD_ID,
                   conceptdoi=pub.get("conceptdoi"), decision=perm,
                   files=[dict(name=k, md5=v[0], bytes=v[1]) for k, v in sorted(after.items())], read_back_equal=after == local,
                   line="TVP completion kappa = 1/2 given TVP-1, TVP-T, TVP-3; frozen v3s kappa = 1/2 FITTED; footings never pooled."),
              open(RECEIPT, "w"), indent=1)

if __name__ == "__main__":
    meta, perm, n = gates(sys.argv[1:])
    if "--check" in sys.argv: print(f"--check: gates passed; archive built ({n} files); Zenodo not contacted, token not read"); sys.exit(0)
    publish(meta, perm)
