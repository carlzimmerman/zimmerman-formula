#!/usr/bin/env python3
"""GQS1 version 1.1: publish a NEW VERSION of deposition 25266423 (DOI 10.5281/zenodo.25266423). Text-only change (AMENDMENT_v1_1.md).

  python3 -B GQS1_publish_v1_1.py --decision <committed decision file> --check | --publish

Gates: decision file committed at HEAD, names GQS1, v1.1 and Zenodo; GQS1_build.out ends "BUILD: READY" with this PDF's md5;
the certificate compiles; every deposit file is committed at HEAD as on disk; GQS1_record.json (v1.0) exists and
GQS1_record_v1_1.json does not. The archive is rebuilt exactly as v1.0's, with AMENDMENT_v1_1.md and this script added.
Information only. kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.
"""
import importlib.util, json, os, subprocess, sys, zipfile
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("gqs1pub", os.path.join(HERE, "GQS1_publish.py")); G = importlib.util.module_from_spec(spec); spec.loader.exec_module(G)
RECEIPT0 = os.path.join(HERE, "GQS1_record.json"); RECEIPT = os.path.join(HERE, "GQS1_record_v1_1.json")
ARCH = G.ARCH + ("AMENDMENT_v1_1.md", "GQS1_publish_v1_1.py")
def refuse(m): sys.exit("REFUSED: " + m + " -- Zenodo not contacted, token not read")

def gates(argv):
    if ("--check" in argv) == ("--publish" in argv): refuse("say exactly one of --check / --publish")
    if "--decision" not in argv or argv.index("--decision") + 1 >= len(argv): refuse("no --decision <committed file>")
    perm = argv[argv.index("--decision") + 1]; b = G.head(perm)
    if b is None or open(os.path.join(G.ROOT, perm), "rb").read() != b: refuse(f"{perm} is not committed at HEAD as on disk")
    if b"GQS1" not in b or b"1.1" not in b or b"Zenodo" not in b: refuse("the decision file does not name GQS1, 1.1 and Zenodo")
    if not os.path.exists(RECEIPT0): refuse("no v1.0 receipt")
    if os.path.exists(RECEIPT): refuse("v1.1 already published")
    lines = [l for l in open(os.path.join(HERE, "GQS1_build.out")).read().splitlines() if l.strip()]
    if lines[-1] != "BUILD: READY" or f"md5 {os.path.basename(G.PDF)} {G.md5(G.PDF)}" not in lines: refuse("the build is not READY for this PDF")
    c = open(os.path.join(HERE, "compile.txt")).read()
    if not c.rstrip().endswith("exit 0") or "error" in c or "sorry" in c: refuse("the certificate does not compile cleanly")
    for fn in ARCH + ("GQS1_group_quiescence_2026.pdf", "GQS1.zenodo.json"):
        if G.head(f"{G.REL}/{fn}") != open(os.path.join(HERE, fn), "rb").read(): refuse(f"{fn} is not committed at HEAD as on disk")
    with zipfile.ZipFile(G.ZIP, "w", zipfile.ZIP_DEFLATED) as z:
        items = [(os.path.join(HERE, fn), f"GQS1/{fn}") for fn in ARCH]
        for lane in G.LANES:
            out = subprocess.run(["git", "-C", G.ROOT, "ls-tree", "-r", "--name-only", "HEAD", lane], capture_output=True, text=True).stdout.split()
            if not out: refuse(f"no committed files in {lane}")
            items += [(os.path.join(G.ROOT, rel), f"GQS1/lanes/{rel}") for rel in out]
        for src, arc in items:
            bb = open(src, "rb").read()
            if b"/" + b"Users/" in bb: refuse(f"home path in {arc}")
            zi = zipfile.ZipInfo(arc, date_time=(2026, 12, 15, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED; z.writestr(zi, bb)
    meta = json.load(open(G.META))
    if meta["metadata"]["version"] != "1.1" or "NEW VERSION of deposition 25266423" not in meta["built_from"]["record"]: refuse("metadata is not v1.1 of 25266423")
    return meta["metadata"], perm, json.load(open(RECEIPT0))["deposition_id"]

def publish(meta, perm, old_id):
    spec = importlib.util.spec_from_file_location("dr4rec1pub", G.HELP); H = importlib.util.module_from_spec(spec); spec.loader.exec_module(H)
    req, BASE = H.req, H.BASE; tok = H.token()
    files = [G.PDF, G.ZIP]; local = {os.path.basename(p): (G.md5(p), os.path.getsize(p)) for p in files}
    st, d = req("POST", f"{BASE}/deposit/depositions/{old_id}/actions/newversion", tok, tries=3)
    if st not in (200, 201): sys.exit(f"newversion failed [{st}] {d}")
    draft_url = d["links"]["latest_draft"]; st, dr = req("GET", draft_url, tok, tries=6)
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
    json.dump(dict(record="GQS1 group quiescence note v1.1 (new version of 25266423)", deposition_id=int(dep_id), doi=doi,
                   conceptdoi=pub.get("conceptdoi"), previous=old_id, decision=perm,
                   files=[dict(name=k, md5=v[0], bytes=v[1]) for k, v in sorted(after.items())], read_back_equal=after == local,
                   line="kappa = 1/2 FITTED. Footings never pooled. Adopts nothing."), open(RECEIPT, "w"), indent=1)

if __name__ == "__main__":
    meta, perm, old = gates(sys.argv[1:])
    if "--check" in sys.argv: print(f"--check: gates passed; archive rebuilt; new version of {old} ready; Zenodo not contacted"); sys.exit(0)
    publish(meta, perm, old)
