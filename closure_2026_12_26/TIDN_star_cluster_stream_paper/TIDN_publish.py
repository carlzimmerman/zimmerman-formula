#!/usr/bin/env python3
"""TIDN: publish ONE new standalone Zenodo record (never a new version of anything): the paper and its two archives.

  python3 -B TIDN_publish.py --prepare    every gate but the decision gate; no network; token not read
  python3 -B TIDN_publish.py --check      all gates; no network; token not read
  python3 -B TIDN_publish.py --publish    all gates, then the record

Gates: DECISION is committed at HEAD as on disk and names TIDN and Zenodo; no receipt yet; paper, source, archive, Zenodo text and this kit are
committed as on disk; build_archive.py makes the same archive again, byte for byte, and it passes its own check unpacked; the second archive
(outside git, too large) has the checksum committed in build_asked.out and holds the files of asked_sums.txt; tidn_check.py holds;
make_zenodo_text.py makes the same text again; the PDF is the version 1.0 build, newer than its source, with its first-page statement.
HTTP helpers and token() are those of DR4REC1_zenodo_publish.py, imported read-only and only in --publish.
Information only. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Adopts nothing.
"""
import hashlib, importlib.util, json, os, subprocess, sys, zipfile
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); REL = os.path.relpath(HERE, ROOT)
TEXN, PDFN, ZIPN, METN, RECN, DECISION, ASKN = "star_cluster_stream_2026.tex", "star_cluster_stream_2026.pdf", "TIDN_archive_2026.zip", "TIDN.zenodo.json", "TIDN_record.json", "CARLS_DECISION_TIDN_ZENODO.md", "TIDN_asked_2026.zip"
PDF, ZIP, RECEIPT = (os.path.join(HERE, n) for n in (PDFN, ZIPN, RECN)); ASK = os.path.join(ROOT, "_external_data", "tidn_squeeze", ASKN); SEND = (PDF, ZIP, ASK); HELP = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record", "DR4REC1_zenodo_publish.py")
MODES = ("--prepare", "--check", "--publish")
def refuse(m): sys.exit("REFUSED: " + m + " -- Zenodo not contacted, token not read")
def rd(n): return open(os.path.join(HERE, n), "rb").read()
def md5(p): return hashlib.md5(open(p, "rb").read()).hexdigest()
def as_committed(n): return subprocess.run(["git", "-C", ROOT, "diff", "--quiet", "HEAD", "--", f"{REL}/{n}"]).returncode == 0 and subprocess.run(["git", "-C", ROOT, "ls-files", "--error-unmatch", f"{REL}/{n}"], capture_output=True).returncode == 0
def run(n): return subprocess.run([sys.executable, "-B", n], cwd=HERE, capture_output=True, text=True)

def gates(argv):
    if len(argv) != 1 or argv[0] not in MODES: refuse("say exactly one of --prepare / --check / --publish")
    mode = argv[0]
    if mode != "--prepare":
        if not os.path.isfile(os.path.join(HERE, DECISION)) or not as_committed(DECISION): refuse(f"{DECISION} is not committed as on disk")
        if b"TIDN" not in rd(DECISION) or b"Zenodo" not in rd(DECISION): refuse("the decision file does not name TIDN and Zenodo")
    if os.path.exists(RECEIPT): refuse(f"{RECN} exists: already published")
    for n in (TEXN, PDFN, ZIPN, METN, "build_archive.py", "build_asked.py", "build_asked.out", "archive_files/asked_sums.txt", "make_zenodo_text.py", "tidn_check.py", os.path.basename(__file__)):
        if not as_committed(n): refuse(f"{n} is not committed as on disk")
    z, m = rd(ZIPN), rd(METN)
    r = run("build_archive.py")
    if r.returncode or "unpacked: ALL IN ORDER" not in r.stdout: refuse("the archive does not build: " + (r.stdout + r.stderr)[-400:])
    if rd(ZIPN) != z: refuse("building the archive again gives other bytes")
    if not os.path.isfile(ASK) or "sha256 " + hashlib.sha256(open(ASK, "rb").read()).hexdigest() not in rd("build_asked.out").decode(): refuse(f"{ASKN} is not there or not the one in build_asked.out")
    with zipfile.ZipFile(ASK) as q:
        if "".join(f"{hashlib.sha256(q.read(n)).hexdigest()}  {n}\n" for n in sorted(q.namelist())) != rd("archive_files/asked_sums.txt").decode(): refuse(f"{ASKN} does not hold the files of asked_sums.txt")
    r = run("tidn_check.py")
    if r.returncode or "all numbers hold" not in r.stdout: refuse("tidn_check.py does not hold: " + r.stdout[-300:])
    r = run("make_zenodo_text.py")
    if r.returncode or rd(METN) != m: refuse("make_zenodo_text.py gives another text")
    txt = " ".join(subprocess.run(["pdftotext", PDF, "-"], capture_output=True, text=True).stdout.split())
    if "27 December 2026, version 1.0" not in txt or "not peer reviewed" not in txt or "??" in txt or "/" + "Users/" in txt: refuse("the PDF is not the version 1.0 build, lacks its first-page statement, or has an open reference or a home path")
    if os.path.getmtime(PDF) < os.path.getmtime(os.path.join(HERE, TEXN)): refuse("the PDF is older than its source")
    meta = json.loads(m)
    if "not a new version" not in meta["built_from"]["record"] or meta["metadata"]["license"] != "cc-by-4.0" or meta["metadata"]["version"] != "1.0": refuse("the Zenodo text does not say new record, version 1.0, CC BY 4.0")
    for p in SEND: print(f"to send: {os.path.basename(p)}  {os.path.getsize(p)} bytes  md5 {md5(p)}")
    return mode, meta["metadata"]

def publish(meta):
    spec = importlib.util.spec_from_file_location("dr4rec1pub", HELP); H = importlib.util.module_from_spec(spec); spec.loader.exec_module(H)
    req, API = H.req, H.BASE + "/deposit/depositions"; tok = H.token(); local = {os.path.basename(p): (md5(p), os.path.getsize(p)) for p in SEND}
    u = H.urllib.request.urlopen; H.urllib.request.urlopen = lambda r, timeout: u(r, timeout=1800)      # the second archive is large: half an hour for one file, not three minutes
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
    json.dump(dict(record="TIDN paper v1.0 (new standalone record)", deposition_id=int(i), doi=doi, conceptdoi=pub.get("conceptdoi"), decision=f"{REL}/{DECISION}", files=[dict(name=k, md5=v[0], bytes=v[1]) for k, v in sorted(after.items())],
                   read_back_equal=after == local, line="TIDN: the stars of 664 near open clusters drift apart along the line to the Galaxy's centre, about as Newton's gravity and the tide ask; the galaxies' relation is not a law for every weak pull. Shapes: CANNOT TELL. Hearts: not stretched as MOND's two field theories ask, fragile. Information only. Adopts nothing."), open(RECEIPT, "w"), indent=1)

if __name__ == "__main__":
    mode, meta = gates(sys.argv[1:])
    if mode != "--publish": print(f"{mode}: gates passed" + (" (decision gate not run)" if mode == "--prepare" else "") + "; Zenodo not contacted, token not read"); sys.exit(0)
    publish(meta)
