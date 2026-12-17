#!/usr/bin/env python3
"""TVP1 version 1.1: publish a NEW VERSION of deposition 25311998 (DOI 10.5281/zenodo.25311998).

  python3 -B TVP1_publish_v1_1.py --decision <committed decision file> --check | --publish

Gates: decision file committed at HEAD as on disk and names TVP1, 1.1 and Zenodo; the PDF, tex and
this script are committed at HEAD as on disk; the tex says version 1.1; the v1.0 receipt exists and
the v1.1 receipt does not; no home path in any deposit file. Metadata is v1.0's, carried over by
Zenodo's newversion action, with version 1.1, today's date and a version note prepended.
Files deposited: PDF and tex, as in v1.0. Information only; adopts nothing.
"""
import hashlib, importlib.util, json, os, subprocess, sys, datetime
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = subprocess.run(["git", "-C", HERE, "rev-parse", "--show-toplevel"], capture_output=True, text=True).stdout.strip()
REL = os.path.relpath(HERE, ROOT)
HELP = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record", "DR4REC1_zenodo_publish.py")
FILES = ["TVP1_kappa_half_2026.pdf", "TVP1_kappa_half_2026.tex"]
RECEIPT0 = os.path.join(HERE, "TVP1_zenodo_record.json"); RECEIPT = os.path.join(HERE, "TVP1_zenodo_record_v1_1.json")
OLD_ID = 25311998
NOTE = ("<p><b>Version 1.1</b> corrects version 1.0. Version 1.0 said that fixing the mean Unruh temperature to the "
        "de Sitter temperature gives a_T = cH/2&pi;, and called TVP-1 the completion's only postulate. Unruh matching "
        "gives a_T = cH (and &kappa; = &pi;). The normalisation a_T = c k_B T_dS/&hbar; = cH/2&pi; (Milgrom's scale) is "
        "now stated as a second postulate, TVP-T, and the moment assignment (TVP-3) as a physical reading. The Lean "
        "statement is narrowed to the algebraic identities, moment lemmas and finite-set Gibbs/maximum-entropy theorems; "
        "the continuum Gaussian step is analytic. The value &kappa; = 1/2 inside the completion, the uniqueness results "
        "and the frozen-action status (&kappa; fitted) are unchanged.</p>")
def refuse(m): sys.exit("REFUSED: " + m + " -- Zenodo not contacted, token not read")
def md5(p): return hashlib.md5(open(p, "rb").read()).hexdigest()
def head(rel):
    r = subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{rel}"], capture_output=True)
    return r.stdout if r.returncode == 0 else None

def gates(argv):
    if ("--check" in argv) == ("--publish" in argv): refuse("say exactly one of --check / --publish")
    if "--decision" not in argv or argv.index("--decision") + 1 >= len(argv): refuse("no --decision <committed file>")
    perm = argv[argv.index("--decision") + 1]; b = head(perm)
    if b is None or open(os.path.join(ROOT, perm), "rb").read() != b: refuse(f"{perm} is not committed at HEAD as on disk")
    if b"TVP1" not in b or b"1.1" not in b or b"Zenodo" not in b: refuse("decision file does not name TVP1, 1.1 and Zenodo")
    if not os.path.exists(RECEIPT0): refuse("no v1.0 receipt")
    if json.load(open(RECEIPT0))["deposition_id"] != OLD_ID: refuse("v1.0 receipt names another deposition")
    if os.path.exists(RECEIPT): refuse("v1.1 already published")
    for fn in FILES + [os.path.basename(__file__)]:
        if head(f"{REL}/{fn}") != open(os.path.join(HERE, fn), "rb").read(): refuse(f"{fn} is not committed at HEAD as on disk")
    for fn in FILES:
        if b"/" + b"Users/" in open(os.path.join(HERE, fn), "rb").read(): refuse(f"home path in {fn}")
    if "(version 1.1)" not in open(os.path.join(HERE, FILES[1])).read(): refuse("tex is not version 1.1")
    return perm

def publish(perm):
    spec = importlib.util.spec_from_file_location("zhelp", HELP); H = importlib.util.module_from_spec(spec); spec.loader.exec_module(H)
    req, BASE = H.req, H.BASE; tok = H.token()
    paths = [os.path.join(HERE, f) for f in FILES]; local = {os.path.basename(p): (md5(p), os.path.getsize(p)) for p in paths}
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
    for p in paths:
        req("PUT", f"{bucket}/{os.path.basename(p)}", tok, raw=open(p, "rb").read(), ctype="application/octet-stream", tries=1)
    got = server()
    if got != local: sys.exit(f"draft files {got} != local {local}; draft {dep_id} left unpublished")
    meta = dict(dr["metadata"]); meta.pop("doi", None); meta.pop("prereserve_doi", None)
    meta["version"] = "1.1"; meta["publication_date"] = datetime.date.today().isoformat()
    meta["description"] = NOTE + meta.get("description", "")
    st, x = req("PUT", f"{BASE}/deposit/depositions/{dep_id}", tok, data={"metadata": meta}, tries=6)
    if st not in (200, 201): sys.exit(f"metadata failed [{st}] {x}; draft {dep_id} left unpublished")
    st, pub = req("POST", f"{BASE}/deposit/depositions/{dep_id}/actions/publish", tok, tries=1)
    if st not in (200, 202): sys.exit(f"NOT published [{st}] {pub}; draft {dep_id}")
    after = server(); doi = pub.get("doi") or pub.get("metadata", {}).get("doi")
    print(f"PUBLISHED v1.1  DOI = {doi}  concept {pub.get('conceptdoi')}  deposition {dep_id}  read-back equal: {after == local}")
    json.dump(dict(record="TVP1 kappa-half note v1.1 (new version of 25311998)", deposition_id=int(dep_id), doi=doi,
                   conceptdoi=pub.get("conceptdoi"), previous=OLD_ID, decision=perm,
                   files=[dict(name=k, md5=v[0], bytes=v[1]) for k, v in sorted(after.items())], read_back_equal=after == local,
                   line="TVP completion kappa = 1/2 given TVP-1, TVP-T, TVP-3; frozen v3s kappa = 1/2 FITTED; footings never pooled."),
              open(RECEIPT, "w"), indent=1)

if __name__ == "__main__":
    perm = gates(sys.argv[1:])
    if "--check" in sys.argv: print(f"--check: gates passed; new version of {OLD_ID} ready; Zenodo not contacted"); sys.exit(0)
    publish(perm)
