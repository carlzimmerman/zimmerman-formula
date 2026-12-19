#!/usr/bin/env python3
"""CNG2: build the archive, then publish ONE new standalone Zenodo record (never a new version of anything).

  python3 -B CNG2_publish.py --decision <committed decision file> --check     gates only; no network; token not read
  python3 -B CNG2_publish.py --decision <committed decision file> --publish   gates, then the record

Gates: the decision file is committed at HEAD and names CNG2 and Zenodo; both Lean certificates build with exit 0 and their
#print axioms show no sorryAx; both false twins end "exit 1"; cng2_lorentz_nogo.py re-runs 12/12 with word CNG2-PARTIAL and
cng2_a1_drift.py re-runs 5/5; every deposit file is committed at HEAD as it is on disk (after the re-runs); no home path in
any archived file or in the PDF text; no receipt yet. HTTP helpers and token() are those of DR4REC1_zenodo_publish.py, imported
read-only. Information only. The no-go is conditional on the Adams et al. (2006) premise. kappa = 1/2 FITTED. Adopts nothing.
"""
import hashlib, importlib.util, json, os, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT)
PDF = os.path.join(HERE, "CNG2_lorentz_nogo_2026.pdf"); ZIP = os.path.join(HERE, "CNG2_archive_2026.zip")
META = os.path.join(HERE, "CNG2.zenodo.json"); RECEIPT = os.path.join(HERE, "CNG2_record.json")
HELP = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record", "DR4REC1_zenodo_publish.py")
SKIP = {"CNG2_lorentz_nogo_2026.pdf", "CNG2_archive_2026.zip", "CNG2_record.json"}

def refuse(m): sys.exit("REFUSED: " + m + " -- Zenodo not contacted, token not read")
def md5(p): return hashlib.md5(open(p, "rb").read()).hexdigest()
def head(rel):
    r = subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{rel}"], capture_output=True); return r.stdout if r.returncode == 0 else None

def gates(argv):
    if ("--check" in argv) == ("--publish" in argv): refuse("say exactly one of --check / --publish")
    if "--decision" not in argv or argv.index("--decision") + 1 >= len(argv): refuse("no --decision <committed file>")
    perm = argv[argv.index("--decision") + 1]; b = head(perm)
    if b is None or open(os.path.join(ROOT, perm), "rb").read() != b: refuse(f"{perm} is not committed at HEAD as on disk")
    if b"CNG2" not in b or b"Zenodo" not in b: refuse("the decision file does not name CNG2 and Zenodo")
    if os.path.exists(RECEIPT): refuse("CNG2_record.json exists: already published")
    for stem in ("LorentzNoGo", "DriftNoGo"):
        bo = open(os.path.join(HERE, f"{stem}_build.out")).read(); ax = open(os.path.join(HERE, f"{stem}_axioms.out")).read()
        mo = open(os.path.join(HERE, f"{stem}_MUTATE_build.out")).read()
        if not bo.startswith("exit 0") or "sorryAx" in ax or "error" in ax: refuse(f"{stem} does not build cleanly")
        if not mo.rstrip().endswith("exit 1"): refuse(f"{stem} false twin does not fail")
        if "sorry" in open(os.path.join(HERE, f"{stem}.lean")).read(): refuse(f"{stem}.lean contains sorry")
    r = subprocess.run([sys.executable, "-I", "-B", "cng2_lorentz_nogo.py"], capture_output=True, text=True, cwd=HERE)
    if r.returncode != 0 or "checks 12/12   WORD: CNG2-PARTIAL" not in r.stdout: refuse("cng2_lorentz_nogo.py does not re-run 12/12 CNG2-PARTIAL")
    r = subprocess.run([sys.executable, "-I", "-B", "cng2_a1_drift.py"], capture_output=True, text=True, cwd=HERE)
    if r.returncode != 0 or "checks 5/5" not in r.stdout: refuse("cng2_a1_drift.py does not re-run 5/5")
    files = sorted(f for f in os.listdir(HERE) if os.path.isfile(os.path.join(HERE, f)) and f not in SKIP and not f.startswith("."))
    for fn in files + ["CNG2_lorentz_nogo_2026.pdf"]:
        if head(f"{REL}/{fn}") != open(os.path.join(HERE, fn), "rb").read(): refuse(f"{fn} is not committed at HEAD as on disk")
    with zipfile.ZipFile(ZIP, "w", zipfile.ZIP_DEFLATED) as z:
        for fn in files:
            bb = open(os.path.join(HERE, fn), "rb").read()
            if b"/" + b"Users/" in bb: refuse(f"home path in {fn}")
            zi = zipfile.ZipInfo(f"CNG2/{fn}", date_time=(2026, 12, 19, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(zi, bb)
    txt = subprocess.run(["pdftotext", PDF, "-"], capture_output=True, text=True).stdout
    if not txt or "/" + "Users/" in txt or "note CNG2, version 1.0" not in txt: refuse("PDF text unreadable, has a home path, or is not the v1.0 build")
    print(f"archive: {len(files)} files; PDF {txt.count(chr(12))} pp")
    meta = json.load(open(META))
    if "not a new version" not in meta["built_from"]["record"]: refuse("metadata does not declare a new standalone record")
    return meta["metadata"], perm

def publish(meta, perm):
    spec = importlib.util.spec_from_file_location("dr4rec1pub", HELP); H = importlib.util.module_from_spec(spec); spec.loader.exec_module(H)
    req, BASE = H.req, H.BASE; tok = H.token()
    files = [PDF, ZIP]; local = {os.path.basename(p): (md5(p), os.path.getsize(p)) for p in files}
    st, dep = req("POST", f"{BASE}/deposit/depositions", tok, data={})
    if st not in (200, 201): sys.exit(f"create failed [{st}]")
    dep_id = dep["id"]; bucket = dep["links"]["bucket"]; print(f"draft {dep_id}")
    def server():
        s, d = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        return {f["filename"]: (f.get("checksum", "").replace("md5:", ""), f.get("filesize")) for f in d.get("files", [])} if s == 200 else {}
    for p in files:
        fn = os.path.basename(p); req("PUT", f"{bucket}/{fn}", tok, raw=open(p, "rb").read(), ctype="application/octet-stream", tries=1)
    got = server()
    if got != local: sys.exit(f"draft files {got} != local {local}; draft {dep_id} left unpublished")
    st, _ = req("PUT", f"{BASE}/deposit/depositions/{dep_id}", tok, data={"metadata": meta}, tries=6)
    if st not in (200, 201): sys.exit(f"metadata failed [{st}]; draft {dep_id}")
    st, pub = req("POST", f"{BASE}/deposit/depositions/{dep_id}/actions/publish", tok, tries=1)
    if st not in (200, 202): sys.exit(f"NOT published [{st}]; draft {dep_id}")
    after = server(); doi = pub.get("doi") or pub.get("metadata", {}).get("doi")
    print(f"PUBLISHED  DOI = {doi}  deposition {dep_id}  read-back equal: {after == local}")
    json.dump(dict(record="CNG2 note v1.0 (new standalone record)", deposition_id=int(dep_id), doi=doi,
                   conceptdoi=pub.get("conceptdoi"), decision=os.path.relpath(os.path.abspath(os.path.join(ROOT, perm)), ROOT),
                   files=[dict(name=k, md5=v[0], bytes=v[1]) for k, v in sorted(after.items())],
                   read_back_equal=after == local, line="CNG2-PARTIAL. Conditional on Adams et al. (2006). kappa = 1/2 FITTED. Footings never pooled. Adopts nothing."),
              open(RECEIPT, "w"), indent=1)

if __name__ == "__main__":
    meta, perm = gates(sys.argv[1:])
    if "--check" in sys.argv: print("--check: gates passed; archive built; Zenodo not contacted, token not read"); sys.exit(0)
    publish(meta, perm)
