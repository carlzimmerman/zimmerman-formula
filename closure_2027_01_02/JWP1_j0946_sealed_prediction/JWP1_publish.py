#!/usr/bin/env python3
"""JWP1: publish ONE new standalone Zenodo record (never a new version of anything): the note and its archive.

  python3 -B JWP1_publish.py --prepare              every gate but the decision gate; no network; token not read
  python3 -B JWP1_publish.py --check                all gates; no network; token not read
  python3 -B JWP1_publish.py --publish [--draft ID] all gates, then the record (ID: finish a draft of ours that an earlier try left behind)

Gates: DECISION is committed as on disk and names JWP1 and Zenodo; no receipt yet; every file of the kit is committed as on disk; build_archive.py makes the same archive again,
byte for byte; jwp1_check.py passes and its twin fails; the source, compiled again, gives the same pages as the PDF; first-page statement, date and version are there, no open reference.
HTTP helpers and token() are those of DR4REC1_zenodo_publish.py, imported read-only and only in --publish. Information only. Adopts nothing. kappa = 1/2 FITTED. Footings never pooled.
"""
import hashlib, importlib.util, json, os, subprocess, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); REL = os.path.relpath(HERE, ROOT)
TEXN, PDFN, ZIPN, METN, RECN, DECISION = "j0946_prediction_2027.tex", "j0946_prediction_2027.pdf", "JWP1_archive_2027.zip", "JWP1.zenodo.json", "JWP1_record.json", "CARLS_DECISION_JWP1_ZENODO.md"
PDF, ZIP, RECEIPT = (os.path.join(HERE, n) for n in (PDFN, ZIPN, RECN)); SEND = (PDF, ZIP); HELP = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record", "DR4REC1_zenodo_publish.py")
def refuse(m): sys.exit("REFUSED: " + m + " -- Zenodo not contacted, token not read")
def rd(n): return open(os.path.join(HERE, n), "rb").read()
def md5(p): return hashlib.md5(open(p, "rb").read()).hexdigest()
def as_committed(n): return subprocess.run(["git", "-C", ROOT, "diff", "--quiet", "HEAD", "--", f"{REL}/{n}"]).returncode == 0 and subprocess.run(["git", "-C", ROOT, "ls-files", "--error-unmatch", f"{REL}/{n}"], capture_output=True).returncode == 0
def text(p): return " ".join(subprocess.run(["pdftotext", p, "-"], capture_output=True, text=True, check=True).stdout.split())

def gates(argv):
    if not argv or argv[0] not in ("--prepare", "--check", "--publish") or (len(argv) != 1 and not (argv[0] == "--publish" and len(argv) == 3 and argv[1] == "--draft" and argv[2].isdigit())): refuse("say --prepare, --check or --publish [--draft ID]")
    mode = argv[0]
    if mode != "--prepare":
        if not os.path.isfile(os.path.join(HERE, DECISION)) or not as_committed(DECISION): refuse(f"{DECISION} is not committed as on disk")
        if b"JWP1" not in rd(DECISION) or b"Zenodo" not in rd(DECISION): refuse("the decision file does not name JWP1 and Zenodo")
    if os.path.exists(RECEIPT): refuse(f"{RECN} exists: already published")
    for n in (TEXN, PDFN, ZIPN, METN, "build_archive.py", "archive_README.md", "jwp1_check.py", "jwp1_check.out", "jwp1_check_MUTATE.out", "JWP1.lean", "JWP1_MUTATE.lean", "compile.txt", "compile_MUTATE.txt", "compile_lean.sh", "figure.py", "figure.pdf", os.path.basename(__file__)):
        if not as_committed(n): refuse(f"{n} is not committed as on disk")
    z = rd(ZIPN); r = subprocess.run([sys.executable, "-B", "build_archive.py"], cwd=HERE, capture_output=True, text=True)
    if r.returncode or "unpacked: all checks pass" not in r.stdout: refuse("the archive does not build: " + (r.stdout + r.stderr)[-400:])
    if rd(ZIPN) != z: refuse("building the archive again gives other bytes")
    for a, code, want in (([], 0, "all checks pass"), (["mutate"], 1, "1 checks fail")):
        r = subprocess.run([sys.executable, "-I", "jwp1_check.py", *a], cwd=HERE, capture_output=True, text=True)
        if r.returncode != code or want not in r.stdout: refuse(f"jwp1_check.py {a} does not end as it should: " + r.stdout[-300:])
    with tempfile.TemporaryDirectory() as d:
        r = subprocess.run(["tectonic", "-X", "compile", "--outdir", d, os.path.join(HERE, TEXN)], capture_output=True, text=True)
        if r.returncode: refuse("the source does not compile: " + r.stderr[-300:])
        if text(os.path.join(d, PDFN)) != text(PDF): refuse("the PDF does not read like its source compiled again")
    t = text(PDF)
    if "2 January 2027, version 1.0" not in t or "not peer reviewed" not in t or "no evidence for the law over it" not in t or "7c3029fa5dc3d7f9302b3e464679e780bb7488089611a7a95e1060529fc769fd" not in t or "??" in t or "[?]" in t or "/" + "Users/" in t: refuse("the PDF lacks its date, version or first-page statement, or has an open reference or a home path")
    m = json.loads(rd(METN)); M = m["metadata"]
    if "not a new version" not in m["built_from"]["record"] or M["license"] != "cc-by-4.0" or M["version"] != "1.0" or "not peer reviewed" not in M["description"] or "no evidence for the law over it" not in M["description"] or "7c3029fa5dc3d7f9302b3e464679e780bb7488089611a7a95e1060529fc769fd" not in M["description"]: refuse("the Zenodo text lacks a needed line")
    for p in SEND: print(f"to send: {os.path.basename(p)}  {os.path.getsize(p)} bytes  md5 {md5(p)}")
    return mode, M, (argv[2] if len(argv) == 3 else None)

def publish(meta, old):
    spec = importlib.util.spec_from_file_location("dr4rec1pub", HELP); H = importlib.util.module_from_spec(spec); spec.loader.exec_module(H)
    req, API = H.req, H.BASE + "/deposit/depositions"; tok = H.token(); local = {os.path.basename(p): (md5(p), os.path.getsize(p)) for p in SEND}
    mine, page = [], 1
    while True:
        st, d = req("GET", f"{API}?size=100&page={page}&sort=mostrecent", tok, tries=4)
        if st != 200 or not isinstance(d, list): sys.exit(f"could not list our depositions [{st}]; nothing made")
        mine += d; page += 1
        if len(d) < 100: break
    same = [(d.get("id"), d.get("state"), d.get("submitted")) for d in mine if (d.get("title") or d.get("metadata", {}).get("title", "")).strip().lower().startswith("a sealed prediction for jwst go 12088") and str(d.get("id")) != str(old)]
    if same: sys.exit(f"a deposition of ours with this title exists already {same}; nothing made")
    print(f"{len(mine)} depositions of ours looked through, none other with this title", flush=True)
    if old:
        st, dep = req("GET", f"{API}/{old}", tok, tries=4)
        if st != 200 or dep.get("submitted"): sys.exit(f"draft {old} is not an open draft [{st}]")
    else:
        st, dep = req("POST", API, tok, data={}, tries=1)
        if st not in (200, 201): sys.exit(f"create failed [{st}]; nothing published")
    i, bucket = dep["id"], dep["links"]["bucket"]; print(f"draft {i}", flush=True)
    def server():
        s, d = req("GET", f"{API}/{i}", tok, tries=6); return {f["filename"]: (f.get("checksum", "").replace("md5:", ""), f.get("filesize")) for f in d.get("files", [])} if s == 200 else {}
    for p in SEND: req("PUT", f"{bucket}/{os.path.basename(p)}", tok, raw=open(p, "rb").read(), ctype="application/octet-stream", tries=1)
    got = server()
    if got != local: sys.exit(f"draft files {got} are not ours {local}; draft {i} left unpublished")
    st, d = req("PUT", f"{API}/{i}", tok, data={"metadata": meta}, tries=6)
    if st not in (200, 201): sys.exit(f"metadata failed [{st}] {str(d)[:300]}; draft {i} left unpublished")
    bad = [k for k in ("title", "version", "license", "publication_type") if str(d["metadata"].get(k)).lower() != str(meta[k]).lower()]
    if bad or len(d["metadata"].get("related_identifiers", [])) != len(meta["related_identifiers"]): sys.exit(f"the draft's text differs from ours in {bad or 'the links'}; draft {i} left unpublished")
    st, pub = req("POST", f"{API}/{i}/actions/publish", tok, tries=1)
    if st not in (200, 201, 202): sys.exit(f"publish answered [{st}]; look at deposition {i} BEFORE trying again")
    after = server(); doi = pub.get("doi") or pub.get("metadata", {}).get("doi"); print(f"PUBLISHED  DOI = {doi}  deposition {i}  read-back equal: {after == local}")
    json.dump(dict(record="JWP1 note v1.0 (new standalone record)", deposition_id=int(i), doi=doi, conceptdoi=pub.get("conceptdoi"), decision=f"{REL}/{DECISION}", files=[dict(name=k, md5=v[0], bytes=v[1]) for k, v in sorted(after.items())], read_back_equal=after == local,
                   line="JWP1: the CFG667 (CFG672) sealed prediction for JWST GO 12088, restated unchanged and re-run byte for byte: inside 0.3 kpc lensing mass / normal mass <= 1.08 / 1.09, normal matter >= 90 per cent; a dark-dominated centre falsifies the law; a pass is no evidence over dark-matter cosmology. Information only. Adopts nothing. kappa = 1/2 FITTED."), open(RECEIPT, "w"), indent=1)

if __name__ == "__main__":
    mode, meta, old = gates(sys.argv[1:])
    if mode != "--publish": print(f"{mode}: gates passed" + (" (decision gate not run)" if mode == "--prepare" else "") + "; Zenodo not contacted, token not read"); sys.exit(0)
    publish(meta, old)
