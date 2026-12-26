#!/usr/bin/env python3
"""CIRN: publish ONE new standalone Zenodo record (never a new version of anything): the paper and its archive.

  python3 -B CIRN_publish.py --prepare    every gate but the two for the decision and the public copy; no network; token not read
  python3 -B CIRN_publish.py --check      all gates; no network; token not read
  python3 -B CIRN_publish.py --publish    all gates, then the record

Gates: DECISION is committed at HEAD as on disk and names CIRN and Zenodo; the paper and every repository file of the archive stand on origin/main as here, since the paper says they do (fetch first; this looks at the last fetch); no receipt yet; paper, source, archive, Zenodo text and this kit are
committed as on disk; build_archive.py makes the same archive again, byte for byte, and it passes its own check unpacked; cirn_check.py holds;
make_zenodo_text.py makes the same text again; the PDF is the version 1.0 build, newer than its source, with its first-page statement. That lean/build.out was made from these very proofs is checked in cirn_check.py.
HTTP helpers and token() are those of DR4REC1_zenodo_publish.py, imported read-only and only in --publish.
Information only. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Adopts nothing.
"""
import glob, hashlib, importlib.util, json, os, subprocess, sys, zipfile
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); REL = os.path.relpath(HERE, ROOT)
TEXN, PDFN, ZIPN, METN, RECN, DECISION = "satellite_pairs_2026.tex", "satellite_pairs_2026.pdf", "CIRN_archive_2026.zip", "CIRN.zenodo.json", "CIRN_record.json", "CARLS_DECISION_*_CIRN_ZENODO.md"
PDF, ZIP, RECEIPT = (os.path.join(HERE, n) for n in (PDFN, ZIPN, RECN)); HELP = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record", "DR4REC1_zenodo_publish.py")
MODES = ("--prepare", "--check", "--publish")
def refuse(m): sys.exit("REFUSED: " + m + " -- Zenodo not contacted, token not read")
def rd(n): return open(os.path.join(HERE, n), "rb").read()
def md5(p): return hashlib.md5(open(p, "rb").read()).hexdigest()
def as_committed(n): return subprocess.run(["git", "-C", ROOT, "diff", "--quiet", "HEAD", "--", f"{REL}/{n}"]).returncode == 0 and subprocess.run(["git", "-C", ROOT, "ls-files", "--error-unmatch", f"{REL}/{n}"], capture_output=True).returncode == 0
def decision(): f = glob.glob(os.path.join(HERE, DECISION)); return os.path.basename(f[0]) if len(f) == 1 else None      # exactly one dated file
def not_public():      # what the paper calls public and is not, or not in this form
    tree = lambda r: {l.split("\t")[1]: l.split()[2] for l in subprocess.run(["git", "-C", ROOT, "ls-tree", "-r", r], capture_output=True, text=True, check=True).stdout.splitlines()}
    here, there = tree("HEAD"), tree("origin/main"); day = os.path.dirname(REL) + "/"      # files at the top of the archive live in archive_files/; the two named below are made by the builder; those of earlier work come from a public commit
    inside = [n if "/" in n else f"{REL}/archive_files/{n}" for n in (m.split("/", 1)[1] for m in zipfile.ZipFile(ZIP).namelist()) if n not in ("SHA256SUMS", "HISTORY.txt")] + [f"{REL}/{PDFN}"]; return sorted(n for n in inside if n.startswith(day) and (n not in here or there.get(n) != here[n]))
def run(n): return subprocess.run([sys.executable, "-B", n], cwd=HERE, capture_output=True, text=True)

def gates(argv):
    if len(argv) != 1 or argv[0] not in MODES: refuse("say exactly one of --prepare / --check / --publish")
    mode = argv[0]
    if mode != "--prepare":
        d = decision()
        if not d or not as_committed(d): refuse(f"no one {DECISION} that is committed as on disk")
        if b"CIRN" not in rd(d) or b"Zenodo" not in rd(d): refuse("the decision file does not name CIRN and Zenodo")
        if not_public(): refuse(f"the paper says its files are on GitHub, and {len(not_public())} are not there as here, e.g. {not_public()[0]}")
    if os.path.exists(RECEIPT): refuse(f"{RECN} exists: already published")
    for n in (TEXN, PDFN, ZIPN, METN, "build_archive.py", "make_zenodo_text.py", "cirn_check.py", os.path.basename(__file__)):
        if not as_committed(n): refuse(f"{n} is not committed as on disk")
    z, m = rd(ZIPN), rd(METN)
    r = run("build_archive.py")
    if r.returncode or "unpacked: ALL IN ORDER" not in r.stdout: refuse("the archive does not build: " + (r.stdout + r.stderr)[-400:])
    if rd(ZIPN) != z: refuse("building the archive again gives other bytes")
    r = run("cirn_check.py")
    if r.returncode or "all numbers hold" not in r.stdout: refuse("cirn_check.py does not hold: " + r.stdout[-300:])
    r = run("make_zenodo_text.py")
    if r.returncode or rd(METN) != m: refuse("make_zenodo_text.py gives another text")
    txt = " ".join(subprocess.run(["pdftotext", PDF, "-"], capture_output=True, text=True).stdout.split())
    if "26 December 2026, version 1.0" not in txt or "not peer reviewed" not in txt or "??" in txt or "/" + "Users/" in txt: refuse("the PDF is not the version 1.0 build, lacks its first-page statement, or has an open reference or a home path")
    if os.path.getmtime(PDF) < os.path.getmtime(os.path.join(HERE, TEXN)): refuse("the PDF is older than its source")
    meta = json.loads(m)
    if "not a new version" not in meta["built_from"]["record"] or meta["metadata"]["license"] != "cc-by-4.0" or meta["metadata"]["version"] != "1.0": refuse("the Zenodo text does not say new record, version 1.0, CC BY 4.0")
    for p in (PDF, ZIP): print(f"to send: {os.path.basename(p)}  {os.path.getsize(p)} bytes  md5 {md5(p)}")
    return mode, meta["metadata"]

def publish(meta):
    spec = importlib.util.spec_from_file_location("dr4rec1pub", HELP); H = importlib.util.module_from_spec(spec); spec.loader.exec_module(H)
    req, API = H.req, H.BASE + "/deposit/depositions"; tok = H.token(); local = {os.path.basename(p): (md5(p), os.path.getsize(p)) for p in (PDF, ZIP)}
    st, dep = req("POST", API, tok, data={}, tries=1)
    if st not in (200, 201): sys.exit(f"create failed [{st}]; nothing published")
    i, bucket = dep["id"], dep["links"]["bucket"]; print(f"draft {i}", flush=True)
    def server():
        s, d = req("GET", f"{API}/{i}", tok, tries=6); return {f["filename"]: (f.get("checksum", "").replace("md5:", ""), f.get("filesize")) for f in d.get("files", [])} if s == 200 else {}
    for p in (PDF, ZIP): req("PUT", f"{bucket}/{os.path.basename(p)}", tok, raw=open(p, "rb").read(), ctype="application/octet-stream", tries=1)
    got = server()
    if got != local: sys.exit(f"draft files {got} are not ours {local}; draft {i} left unpublished")
    st, d = req("PUT", f"{API}/{i}", tok, data={"metadata": meta}, tries=6)
    if st not in (200, 201): sys.exit(f"metadata failed [{st}] {str(d)[:300]}; draft {i} left unpublished")
    bad = [k for k in ("title", "version", "license", "publication_type") if str(d["metadata"].get(k)).lower() != str(meta[k]).lower()]
    if bad or len(d["metadata"].get("related_identifiers", [])) != len(meta["related_identifiers"]): sys.exit(f"the draft's text differs from ours in {bad or 'the links'}; draft {i} left unpublished")
    st, pub = req("POST", f"{API}/{i}/actions/publish", tok, tries=1)
    if st not in (200, 201, 202): sys.exit(f"publish answered [{st}]; look at deposition {i} BEFORE trying again")
    after = server(); doi = pub.get("doi") or pub.get("metadata", {}).get("doi"); print(f"PUBLISHED  DOI = {doi}  deposition {i}  read-back equal: {after == local}")
    json.dump(dict(record="CIRN paper v1.0 (new standalone record)", deposition_id=int(i), doi=doi, conceptdoi=pub.get("conceptdoi"), decision=f"{REL}/{decision()}", files=[dict(name=k, md5=v[0], bytes=v[1]) for k, v in sorted(after.items())],
                   read_back_equal=after == local, line="CIRN: the 2014 claim that satellites circle lone galaxies is not repeated in new pairs; the 2024 claim about heavier galaxies stays open. Information only. Adopts nothing."), open(RECEIPT, "w"), indent=1)

if __name__ == "__main__":
    mode, meta = gates(sys.argv[1:])
    if mode != "--publish": print(f"{mode}: gates passed" + (f" (the decision not asked for; {len(not_public())} files of the paper not yet on GitHub as here)" if mode == "--prepare" else "") + "; Zenodo not contacted, token not read"); sys.exit(0)
    publish(meta)
