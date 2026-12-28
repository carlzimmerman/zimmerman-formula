#!/usr/bin/env python3
"""TTG1N: publish ONE new standalone Zenodo record (never a new version of anything): the paper and its archive.

  python3 -B TTG1N_publish.py --prepare    every gate but the decision gate; no network; token not read
  python3 -B TTG1N_publish.py --check      all gates; no network; token not read
  python3 -B TTG1N_publish.py --publish    all gates, then the record
  python3 -B TTG1N_publish.py --publish --draft ID    the same, finishing the unpublished draft an interrupted run of this kit left behind

Gates: DECISION is committed at HEAD as on disk and names TTG1N and Zenodo; no receipt yet; paper, source, archive, Zenodo text, Lean files and this kit are
committed as on disk; build_archive.py makes the same archive again, byte for byte, and it passes its own check unpacked; trace_numbers.py --final holds and its altered twin fails;
the stored Lean build is clean and its altered twin refused; make_zenodo_text.py makes the same text again; the PDF is the version 1.0 build, newer than its source, with its first-page statement and no draft line.
HTTP helpers and token() are those of DR4REC1_zenodo_publish.py, imported read-only and only in --publish.
Information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
"""
import hashlib, importlib.util, json, os, subprocess, sys, zipfile
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); REL = os.path.relpath(HERE, ROOT)
TEXN, PDFN, ZIPN, METN, RECN, DECISION = "written_theory_2026.tex", "written_theory_2026.pdf", "TTG1N_archive_2026.zip", "TTG1N.zenodo.json", "TTG1N_record.json", "CARLS_DECISION_TTG1N_ZENODO.md"
PDF, ZIP, RECEIPT = (os.path.join(HERE, n) for n in (PDFN, ZIPN, RECN)); SEND = (PDF, ZIP); HELP = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record", "DR4REC1_zenodo_publish.py")
MODES = ("--prepare", "--check", "--publish")
LEAN = ("lean/TTG1N.lean", "lean/TTG1N_MUTATE.lean", "lean/compile.sh", "lean/compile.txt", "lean/compile_MUTATE.txt")
def refuse(m): sys.exit("REFUSED: " + m + " -- Zenodo not contacted, token not read")
def rd(n): return open(os.path.join(HERE, n), "rb").read()
def md5(p): return hashlib.md5(open(p, "rb").read()).hexdigest()
def as_committed(n): return subprocess.run(["git", "-C", ROOT, "diff", "--quiet", "HEAD", "--", f"{REL}/{n}"]).returncode == 0 and subprocess.run(["git", "-C", ROOT, "ls-files", "--error-unmatch", f"{REL}/{n}"], capture_output=True).returncode == 0
def run(n): return subprocess.run([sys.executable, "-B", n], cwd=HERE, capture_output=True, text=True)

def gates(argv):
    if not (len(argv) == 1 and argv[0] in MODES or len(argv) == 3 and argv[:2] == ["--publish", "--draft"] and argv[2].isdigit()): refuse("say exactly one of --prepare / --check / --publish")
    mode = argv[0]
    if mode != "--prepare":
        if not os.path.isfile(os.path.join(HERE, DECISION)) or not as_committed(DECISION): refuse(f"{DECISION} is not committed as on disk")
        if b"TTG1N" not in rd(DECISION) or b"Zenodo" not in rd(DECISION): refuse("the decision file does not name TTG1N and Zenodo")
    if os.path.exists(RECEIPT): refuse(f"{RECN} exists: already published")
    for n in (TEXN, PDFN, ZIPN, METN, "build_archive.py", "make_zenodo_text.py", "trace_numbers.py", "archive_files/check.py", "archive_files/README.md", *LEAN, os.path.basename(__file__)):
        if not as_committed(n): refuse(f"{n} is not committed as on disk")
    z, m = rd(ZIPN), rd(METN)
    r = run("build_archive.py")
    if r.returncode or "unpacked: ALL GOOD" not in r.stdout: refuse("the archive does not build: " + (r.stdout + r.stderr)[-400:])
    if rd(ZIPN) != z: refuse("building the archive again gives other bytes")
    r = subprocess.run([sys.executable, "-B", "trace_numbers.py", "--final"], cwd=HERE, capture_output=True, text=True)
    if r.returncode or "all printed numbers match" not in r.stdout: refuse("trace_numbers.py --final does not hold: " + r.stdout[-300:])
    r = subprocess.run([sys.executable, "-B", "trace_numbers.py"], cwd=HERE, capture_output=True, text=True, env=dict(os.environ, TTG1N_MUTATE="1"))
    if r.returncode != 1 or {l.split()[1].rstrip(":") for l in r.stdout.splitlines() if l.startswith("WRONG ")} != {"clump_can", "satlow", "same_can", "counted:g11", "webr"}: refuse("the altered twin of trace_numbers.py is not caught at exactly its five altered numbers")
    if "TTG1N.lean exit 0 (0 wanted), 10 of 10 theorems on the three standard axioms, 0 on sorryAx (0 wanted)" not in rd("lean/compile.txt").decode() or "4 of 4 altered statements unproved, 4 unproved in all (4 wanted)" not in rd("lean/compile_MUTATE.txt").decode(): refuse("the stored Lean build is not clean, or its twin was not refused")
    if b"HOLD" in rd("make_zenodo_text.py"): refuse("make_zenodo_text.py still carries a HOLD line")
    r = run("make_zenodo_text.py")
    if r.returncode or rd(METN) != m: refuse("make_zenodo_text.py gives another text")
    txt = " ".join(subprocess.run(["pdftotext", PDF, "-"], capture_output=True, text=True).stdout.split())
    if "Version 1.0, 28 December 2026" not in txt or "not peer reviewed" not in txt or "draft 7" in txt or "not deposited" in txt or "Extra Pull" not in txt or "??" in txt or "/" + "Users/" in txt: refuse("the PDF is not the version 1.0 build, lacks its first-page statement, or has an open reference or a home path")
    if os.path.getmtime(PDF) < os.path.getmtime(os.path.join(HERE, TEXN)): refuse("the PDF is older than its source")
    meta = json.loads(m)
    if "not a new version" not in meta["built_from"]["record"] or meta["metadata"]["license"] != "cc-by-4.0" or meta["metadata"]["version"] != "1.0": refuse("the Zenodo text does not say new record, version 1.0, CC BY 4.0")
    for p in SEND: print(f"to send: {os.path.basename(p)}  {os.path.getsize(p)} bytes  md5 {md5(p)}")
    return mode, meta["metadata"]

def publish(meta, draft=None):
    spec = importlib.util.spec_from_file_location("dr4rec1pub", HELP); H = importlib.util.module_from_spec(spec); spec.loader.exec_module(H)
    req, API = H.req, H.BASE + "/deposit/depositions"; tok = H.token(); local = {os.path.basename(p): (md5(p), os.path.getsize(p)) for p in SEND}
    mine, page = [], 1      # Zenodo gives at most 100 a page
    while True:
        st, d = req("GET", f"{API}?size=100&page={page}&sort=mostrecent", tok, tries=4)
        if st != 200 or not isinstance(d, list): sys.exit(f"could not list our depositions [{st}]; nothing made")
        mine += d; page += 1
        if len(d) < 100: break
    same = [(d.get("id"), d.get("state"), d.get("submitted")) for d in mine if (d.get("title") or d.get("metadata", {}).get("title", "")).strip().lower().startswith("gravity\u2019s extra pull") or (d.get("title") or d.get("metadata", {}).get("title", "")).strip().lower().startswith("gravity's extra pull")]
    same = [x for x in same if str(x[0]) != str(draft)]
    if same: sys.exit(f"a deposition of ours with this title exists already {same}; nothing made")
    print(f"{len(mine)} depositions of ours looked through, none with this title", flush=True)
    if draft:
        st, dep = req("GET", f"{API}/{draft}", tok, tries=6)
        if st != 200 or dep.get("submitted") or str(dep.get("id")) != str(draft) or any(f["filename"] not in local for f in dep.get("files", [])): sys.exit(f"{draft} is not an unpublished draft with only our files [{st}]; nothing published")
    else:
        st, dep = req("POST", API, tok, data={}, tries=1)
        if st not in (200, 201): sys.exit(f"create failed [{st}]; nothing published")
    i, bucket = dep["id"], dep["links"]["bucket"]; print(f"draft {i}", flush=True)
    def server():
        s, d = req("GET", f"{API}/{i}", tok, tries=6); return {f["filename"]: (f.get("checksum", "").replace("md5:", ""), f.get("filesize")) for f in d.get("files", [])} if s == 200 else {}
    have = server() if draft else {}
    for p in SEND:
        if have.get(os.path.basename(p)) != local[os.path.basename(p)]: req("PUT", f"{bucket}/{os.path.basename(p)}", tok, raw=open(p, "rb").read(), ctype="application/octet-stream", tries=4)
    got = server()
    if got != local: sys.exit(f"draft files {got} are not ours {local}; draft {i} left unpublished")
    st, d = req("PUT", f"{API}/{i}", tok, data={"metadata": meta}, tries=6)
    if st not in (200, 201): sys.exit(f"metadata failed [{st}] {str(d)[:300]}; draft {i} left unpublished")
    bad = [k for k in ("title", "version", "license", "publication_type") if str(d["metadata"].get(k)).lower() != str(meta[k]).lower()]
    if bad or len(d["metadata"].get("related_identifiers", [])) != len(meta["related_identifiers"]): sys.exit(f"the draft's text differs from ours in {bad or 'the links'}; draft {i} left unpublished")
    st, pub = req("POST", f"{API}/{i}/actions/publish", tok, tries=1)
    if st not in (200, 201, 202): sys.exit(f"publish answered [{st}]; look at deposition {i} BEFORE trying again")
    after = server(); doi = pub.get("doi") or pub.get("metadata", {}).get("doi"); print(f"PUBLISHED  DOI = {doi}  deposition {i}  read-back equal: {after == local}")
    json.dump(dict(record="TTG1N paper v1.0 (new standalone record)", deposition_id=int(i), doi=doi, conceptdoi=pub.get("conceptdoi"), decision=f"{REL}/{DECISION}", files=[dict(name=k, md5=v[0], bytes=v[1]) for k, v in sorted(after.items())],
                   read_back_equal=after == local, line="TTG1N: one written theory in which the law listens to ordinary matter alone; it can be written, its amounts are ordinary full halos, and it fails there and on cosmic shear; no verdict on the law itself. Information only. Adopts nothing."), open(RECEIPT, "w"), indent=1)

if __name__ == "__main__":
    mode, meta = gates(sys.argv[1:])
    if mode != "--publish": print(f"{mode}: gates passed" + (" (decision gate not run)" if mode == "--prepare" else "") + "; Zenodo not contacted, token not read"); sys.exit(0)
    publish(meta, sys.argv[3] if len(sys.argv) == 4 else None)
