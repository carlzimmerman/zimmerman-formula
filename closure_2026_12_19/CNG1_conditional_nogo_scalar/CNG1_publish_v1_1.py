#!/usr/bin/env python3
"""CNG1 version 1.1 (correction: credit the known superluminality result): publish a NEW VERSION of deposition 25423011.

  python3 -B CNG1_publish_v1_1.py --decision <committed decision file> --check | --publish

Gates: decision file committed at HEAD, names CNG1, 1.1 and Zenodo; certificate compiles and its twin fails; the script re-runs
7/7 with its word; every deposit file committed at HEAD as on disk; CNG1_record.json (v1.0) exists and CNG1_record_v1_1.json does
not; the PDF says version 1.1 and carries the correction section. Archive = v1.0's plus CORRECTION_v1_1.md and this script.
Information only. kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.
"""
import importlib.util, json, os, subprocess, sys, zipfile
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("cng1pub", os.path.join(HERE, "CNG1_publish.py")); G = importlib.util.module_from_spec(spec); spec.loader.exec_module(G)
RECEIPT0 = os.path.join(HERE, "CNG1_record.json"); RECEIPT = os.path.join(HERE, "CNG1_record_v1_1.json"); OLD_ID = 25423011
ARCH = G.ARCH + ("CORRECTION_v1_1.md", "CNG1_publish_v1_1.py")
def refuse(m): sys.exit("REFUSED: " + m + " -- Zenodo not contacted, token not read")

def gates(argv):
    if ("--check" in argv) == ("--publish" in argv): refuse("say exactly one of --check / --publish")
    if "--decision" not in argv or argv.index("--decision") + 1 >= len(argv): refuse("no --decision <committed file>")
    perm = argv[argv.index("--decision") + 1]; b = G.head(perm)
    if b is None or open(os.path.join(G.ROOT, perm), "rb").read() != b: refuse(f"{perm} is not committed at HEAD as on disk")
    if b"CNG1" not in b or b"1.1" not in b or b"Zenodo" not in b: refuse("the decision file does not name CNG1, 1.1 and Zenodo")
    if not os.path.exists(RECEIPT0) or json.load(open(RECEIPT0))["deposition_id"] != OLD_ID: refuse("no v1.0 receipt for 25423011")
    if os.path.exists(RECEIPT): refuse("v1.1 already published")
    c = open(os.path.join(HERE, "compile.txt")).read(); cm = open(os.path.join(HERE, "compile_MUTATE.txt")).read()
    if not c.rstrip().endswith("exit 0") or "error" in c or "sorry" in c: refuse("the certificate does not compile cleanly")
    if cm.rstrip().endswith("exit 0"): refuse("the negated twin compiles")
    r = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "cng1_conditional_nogo.py")], capture_output=True, text=True, cwd=HERE)
    if r.returncode != 0 or "word: CNG1-CONDITIONAL-NOGO" not in r.stdout or "7/7 checks pass" not in r.stdout: refuse("cng1_conditional_nogo.py does not pass 7/7")
    txt = subprocess.run(["pdftotext", G.PDF, "-"], capture_output=True, text=True).stdout
    if "version 1.1" not in txt or "Correction in version 1.1" not in txt or "Bruneton" not in txt: refuse("the PDF is not the corrected v1.1 build")
    for fn in ARCH + ("CNG1_conditional_nogo_2026.pdf", "CNG1.zenodo.json"):
        if G.head(f"{G.REL}/{fn}") != open(os.path.join(HERE, fn), "rb").read(): refuse(f"{fn} is not committed at HEAD as on disk")
    entries = [(os.path.join(HERE, fn), f"CNG1/{fn}") for fn in ARCH]
    for lane in G.COMPANIONS:
        d = os.path.join(HERE, "..", lane)
        for fn in sorted(os.listdir(d)):
            p = os.path.join(d, fn)
            if not os.path.isfile(p): continue
            rel = f"closure_2026_12_19/{lane}/{fn}"
            if G.head(rel) != open(p, "rb").read(): refuse(f"{rel} is not committed at HEAD as on disk")
            entries.append((p, f"companions/{lane}/{fn}"))
    with zipfile.ZipFile(G.ZIP, "w", zipfile.ZIP_DEFLATED) as z:
        for p, arc in entries:
            bb = open(p, "rb").read()
            if b"/" + b"Users/" in bb: refuse(f"home path in {arc}")
            zi = zipfile.ZipInfo(arc, date_time=(2026, 12, 19, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED; z.writestr(zi, bb)
    print(f"archive: {len(entries)} files")
    meta = json.load(open(G.META))
    if meta["metadata"]["version"] != "1.1" or "NEW VERSION of deposition 25423011" not in meta["built_from"]["record"]: refuse("metadata is not v1.1 of 25423011")
    return meta["metadata"], perm

def publish(meta, perm):
    spec = importlib.util.spec_from_file_location("dr4rec1pub", G.HELP); H = importlib.util.module_from_spec(spec); spec.loader.exec_module(H)
    req, BASE = H.req, H.BASE; tok = H.token()
    files = [G.PDF, G.ZIP]; local = {os.path.basename(p): (G.md5(p), os.path.getsize(p)) for p in files}
    st, d = req("POST", f"{BASE}/deposit/depositions/{OLD_ID}/actions/newversion", tok, tries=3)
    if st not in (200, 201): sys.exit(f"newversion failed [{st}] {d}")
    st, dr = req("GET", d["links"]["latest_draft"], tok, tries=6)
    if st != 200: sys.exit(f"cannot fetch new draft [{st}]")
    dep_id = dr["id"]; bucket = dr["links"]["bucket"]; print(f"new-version draft {dep_id}")
    for f in dr.get("files", []):
        req("DELETE", f"{BASE}/deposit/depositions/{dep_id}/files/{f['id']}", tok, tries=3)
    def server():
        s, x = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        return {f["filename"]: (f.get("checksum", "").replace("md5:", ""), f.get("filesize")) for f in x.get("files", [])} if s == 200 else {}
    for p in files:
        req("PUT", f"{bucket}/{os.path.basename(p)}", tok, raw=open(p, "rb").read(), ctype="application/octet-stream", tries=1)
    got = server()
    if got != local: sys.exit(f"draft files {got} != local {local}; draft {dep_id} left unpublished")
    st, _ = req("PUT", f"{BASE}/deposit/depositions/{dep_id}", tok, data={"metadata": meta}, tries=6)
    if st not in (200, 201): sys.exit(f"metadata failed [{st}]; draft {dep_id}")
    st, pub = req("POST", f"{BASE}/deposit/depositions/{dep_id}/actions/publish", tok, tries=1)
    if st not in (200, 202): sys.exit(f"NOT published [{st}]; draft {dep_id}")
    after = server(); doi = pub.get("doi") or pub.get("metadata", {}).get("doi")
    print(f"PUBLISHED v1.1  DOI = {doi}  concept {pub.get('conceptdoi')}  deposition {dep_id}  read-back equal: {after == local}")
    json.dump(dict(record="CNG1 conditional no-go note v1.1 correction (new version of 25423011)", deposition_id=int(dep_id), doi=doi,
                   conceptdoi=pub.get("conceptdoi"), previous=OLD_ID, decision=perm,
                   files=[dict(name=k, md5=v[0], bytes=v[1]) for k, v in sorted(after.items())], read_back_equal=after == local,
                   line="kappa = 1/2 FITTED. Footings never pooled. Adopts nothing."), open(RECEIPT, "w"), indent=1)

if __name__ == "__main__":
    meta, perm = gates(sys.argv[1:])
    if "--check" in sys.argv: print(f"--check: gates passed; archive rebuilt; new version of {OLD_ID} ready; Zenodo not contacted"); sys.exit(0)
    publish(meta, perm)
