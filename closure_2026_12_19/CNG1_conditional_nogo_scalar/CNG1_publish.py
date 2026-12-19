#!/usr/bin/env python3
"""CNG1: build the archive, then publish ONE new standalone Zenodo record (never a new version of anything).

  python3 -B CNG1_publish.py --decision <committed decision file> --check     gates only; no network; token not read
  python3 -B CNG1_publish.py --decision <committed decision file> --publish   gates, then the record

Gates: the decision file is committed at HEAD and names CNG1 and Zenodo; compile.txt ends "exit 0" with no error;
compile_MUTATE.txt does not end "exit 0"; cng1_conditional_nogo.py re-runs 7/7 with word CNG1-CONDITIONAL-NOGO; the companion lane VMX1 is committed; every deposit file is committed at HEAD as
it is on disk; no receipt yet. HTTP helpers and token() are those of DR4REC1_zenodo_publish.py, imported read-only.
Information only. The no-go is conditional on the Adams et al. (2006) premise. kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.
"""
import hashlib, importlib.util, json, os, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT)
PDF = os.path.join(HERE, "CNG1_conditional_nogo_2026.pdf"); ZIP = os.path.join(HERE, "CNG1_archive_2026.zip")
META = os.path.join(HERE, "CNG1.zenodo.json"); RECEIPT = os.path.join(HERE, "CNG1_record.json")
HELP = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record", "DR4REC1_zenodo_publish.py")
ARCH = ("FROZEN_CRITERIA.md", "cng1_conditional_nogo.py", "cng1_conditional_nogo.out", "cng1_conditional_nogo_MUTATE.out", "cng1_results.json",
        "cng1_results_MUTATE.json", "ConditionalNoGo.lean", "ConditionalNoGo_MUTATE.lean", "compile.txt", "compile_MUTATE.txt",
        "ConditionalNoGo_axioms.out", "CNG1_RESULT.md", "CNG1_conditional_nogo_2026.tex", "CNG1_publish.py", "CARLS_DECISION_2026-12-19_CNG1_ZENODO.md")
COMPANIONS = ("VMX1_vacuum_vs_medium",)
COMMITTED = ARCH + ("CNG1_conditional_nogo_2026.pdf", "CNG1.zenodo.json")

def refuse(m): sys.exit("REFUSED: " + m + " -- Zenodo not contacted, token not read")
def md5(p): return hashlib.md5(open(p, "rb").read()).hexdigest()
def head(rel):
    r = subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{rel}"], capture_output=True); return r.stdout if r.returncode == 0 else None

def gates(argv):
    if ("--check" in argv) == ("--publish" in argv): refuse("say exactly one of --check / --publish")
    if "--decision" not in argv or argv.index("--decision") + 1 >= len(argv): refuse("no --decision <committed file>")
    perm = argv[argv.index("--decision") + 1]; b = head(perm)
    if b is None or open(os.path.join(ROOT, perm), "rb").read() != b: refuse(f"{perm} is not committed at HEAD as on disk")
    if b"CNG1" not in b or b"Zenodo" not in b: refuse("the decision file does not name CNG1 and Zenodo")
    if os.path.exists(RECEIPT): refuse("CNG1_record.json exists: already published")
    c = open(os.path.join(HERE, "compile.txt")).read(); cm = open(os.path.join(HERE, "compile_MUTATE.txt")).read()
    if not c.rstrip().endswith("exit 0") or "error" in c or "sorry" in c: refuse("the certificate does not compile cleanly")
    if cm.rstrip().endswith("exit 0"): refuse("the negated twin compiles")
    r = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "cng1_conditional_nogo.py")], capture_output=True, text=True, cwd=HERE)
    if r.returncode != 0 or "word: CNG1-CONDITIONAL-NOGO" not in r.stdout or "7/7 checks pass" not in r.stdout: refuse("cng1_conditional_nogo.py does not pass 7/7")
    for fn in COMMITTED:
        if head(f"{REL}/{fn}") != open(os.path.join(HERE, fn), "rb").read(): refuse(f"{fn} is not committed at HEAD as on disk")
    entries = [(os.path.join(HERE, fn), f"CNG1/{fn}") for fn in ARCH]
    for lane in COMPANIONS:
        d = os.path.join(HERE, "..", lane)
        for fn in sorted(os.listdir(d)):
            p = os.path.join(d, fn)
            if not os.path.isfile(p): continue
            rel = f"closure_2026_12_19/{lane}/{fn}"
            if head(rel) != open(p, "rb").read(): refuse(f"{rel} is not committed at HEAD as on disk")
            entries.append((p, f"companions/{lane}/{fn}"))
    with zipfile.ZipFile(ZIP, "w", zipfile.ZIP_DEFLATED) as z:
        for p, arc in entries:
            bb = open(p, "rb").read()
            if b"/" + b"Users/" in bb: refuse(f"home path in {arc}")
            zi = zipfile.ZipInfo(arc, date_time=(2026, 12, 19, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(zi, bb)
    print(f"archive: {len(entries)} files")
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
    json.dump(dict(record="CNG1 conditional no-go note v1.0 (new standalone record)", deposition_id=int(dep_id), doi=doi,
                   conceptdoi=pub.get("conceptdoi"), decision=os.path.relpath(os.path.abspath(os.path.join(ROOT, perm)), ROOT), files=[dict(name=k, md5=v[0], bytes=v[1]) for k, v in sorted(after.items())],
                   read_back_equal=after == local, line="kappa = 1/2 FITTED. Footings never pooled. Adopts nothing."), open(RECEIPT, "w"), indent=1)

if __name__ == "__main__":
    meta, perm = gates(sys.argv[1:])
    if "--check" in sys.argv: print("--check: gates passed; archive built; Zenodo not contacted, token not read"); sys.exit(0)
    publish(meta, perm)
