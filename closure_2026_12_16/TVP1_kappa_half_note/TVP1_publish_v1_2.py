#!/usr/bin/env python3
"""TVP1 version 1.2: publish a NEW VERSION of deposition 25329104 (v1.1) (concept 10.5281/zenodo.25311997).

  python3 -B TVP1_publish_v1_2.py --prepare
  python3 -B TVP1_publish_v1_2.py --check | --publish

--prepare runs every gate except the decision gate and prints what would be deposited. --prepare and --check never contact Zenodo
and never read the token. --check and --publish need the committed decision file.

Gates: the decision file of this folder is committed at HEAD as on disk and prints the checksums of the four files to be deposited;
every deposit file, the description, the audit and this script are committed at HEAD as on disk; the audit is run again here, passes
whole, fails whole when sabotaged, and gives the stored outputs; the PDF has the text that the tex gives when it is built again; no
home path and no repository address in the text of the PDF or in any deposit file; the v1.1 receipt exists and the v1.2 receipt does
not; tex, PDF and metadata say version 1.2. --publish first asks Zenodo whether v1.1 is still the latest version. If the answer to
the publish call is lost, the state of the deposition is read back before anything else, so that no second run can publish twice.
Files deposited: PDF, tex, the new Lean file and the record of the repeat. The description is written anew (TVP1_v1_2.zenodo.json), not put in front of the
old one, because the old one still gives the withdrawn argument from scatter. Information only; adopts nothing.
"""
import hashlib, importlib.util, json, os, re, subprocess, sys, tempfile, time, urllib.request
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = subprocess.run(["git", "-C", HERE, "rev-parse", "--show-toplevel"], capture_output=True, text=True).stdout.strip()
HELP = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record", "DR4REC1_zenodo_publish.py")
FILES = ["TVP1_kappa_half_2026.pdf", "TVP1_kappa_half_2026.tex", "TVP1_moment_pairs.lean", "TVP1_repeat.out"]
BESIDE = ["TVP1_v1_2.zenodo.json", "TVP1_v1_2_audit.py", "TVP1_v1_2_audit.out", "TVP1_v1_2_audit_MUTATE.out", "TVP1_moment_pairs.out", "TVP1_moment_pairs_MUTATE.lean", "TVP1_moment_pairs_MUTATE.out", "TVP1_repeat.py"]
RECEIPT0 = os.path.join(HERE, "TVP1_zenodo_record_v1_1.json"); RECEIPT = os.path.join(HERE, "TVP1_zenodo_record_v1_2.json"); OLD_ID = 25329104
DECISION = os.path.join(HERE, "CARLS_DECISION_2026-12-26_TVP1_V1_2_ZENODO.md")
MODES = ("--prepare", "--check", "--publish"); here = lambda f: os.path.join(HERE, f)


def refuse(m): sys.exit("REFUSED: " + m + " -- Zenodo not contacted, token not read")
def md5(p): return hashlib.md5(open(p, "rb").read()).hexdigest()
def head(path):
    r = subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{os.path.relpath(path, ROOT)}"], capture_output=True)
    return r.stdout if r.returncode == 0 else None


def gates(argv):
    mode = [m for m in MODES if m in argv]
    if len(mode) != 1: refuse("say exactly one of --prepare / --check / --publish")
    perm = None
    if mode[0] != "--prepare":
        b = head(DECISION); perm = os.path.relpath(DECISION, ROOT)
        if b is None or open(DECISION, "rb").read() != b: refuse(f"{perm} is not committed at HEAD as on disk")
        words = b.decode()
        if "publish version 1.2 of the short note TVP1 on Zenodo" not in words or str(OLD_ID) not in words: refuse("the decision file does not decide this deposit")
        for f in FILES:
            if md5(here(f)) not in words: refuse(f"the decision file does not print the checksum of {f}")
    if not os.path.exists(RECEIPT0) or json.load(open(RECEIPT0))["deposition_id"] != OLD_ID: refuse(f"no v1.1 receipt for {OLD_ID}")
    if os.path.exists(RECEIPT): refuse("TVP1_zenodo_record_v1_2.json exists: already published")
    for f in FILES + BESIDE + [os.path.basename(__file__)]:
        if head(here(f)) != open(here(f), "rb").read(): refuse(f"{f} is not committed at HEAD as on disk")
    outs = ("TVP1_v1_2_audit.out", "TVP1_v1_2_audit_MUTATE.out"); stored = [open(here(f), encoding="utf-8").read() for f in outs]
    code = [subprocess.run([sys.executable, "-B", here("TVP1_v1_2_audit.py")] + a, capture_output=True).returncode for a in ([], ["--mutate"])]
    if code != [0, 0] or [open(here(f), encoding="utf-8").read() for f in outs] != stored: refuse("the audit does not pass, or its sabotaged run does not fail whole, or the outputs differ from the stored ones")
    last = [t.strip().split("\n")[-1] for t in stored]
    a = re.fullmatch(r"AUDIT: (\d+) of (\d+) entries pass; extra checks failed: 0 of (\d+)", last[0]); m = re.fullmatch(r"MUTATE: (\d+) of (\d+) entries fail \(every one must\)", last[1])
    if not a or a[1] != a[2] or not m or m[1] != m[2] or m[2] != a[2]: refuse("the stored audit does not pass whole, or its sabotaged run does not fail whole")
    text = lambda p: subprocess.run(["pdftotext", p, "-"], capture_output=True, text=True).stdout
    with tempfile.TemporaryDirectory() as t:
        subprocess.run(["tectonic", "-X", "compile", here(FILES[1]), "--outdir", t], capture_output=True); new = os.path.join(t, FILES[0])
        if not os.path.exists(new) or not text(new).strip() or text(new) != text(here(FILES[0])): refuse("the PDF is not what the tex gives when it is built again")
    bad = ("/" + "Users/", "github" + ".com", "/private" + "/tmp")
    txt = text(here(FILES[0]))
    for name, t in [("the PDF text", txt)] + [(f, open(here(f), encoding="utf-8").read()) for f in FILES[1:] + BESIDE[:1]]:
        if not t or any(w in t for w in bad): refuse(f"{name} is unreadable or holds a home path or a repository address")
    if any(w.encode() in open(here(FILES[0]), "rb").read() for w in bad): refuse("home path inside the PDF")
    if "(version 1.2, 26 December 2026)" not in txt or "(version 1.2, 26 December 2026)" not in open(here(FILES[1]), encoding="utf-8").read(): refuse("PDF or tex is not version 1.2")
    meta = json.load(open(here(BESIDE[0]), encoding="utf-8"))
    if meta["metadata"]["version"] != "1.2" or f"NEW VERSION of deposition {OLD_ID}" not in meta["built_from"]["record"]: refuse(f"metadata is not v1.2 of {OLD_ID}")
    return meta["metadata"], perm, mode[0], txt.count("\f")


def publish(meta, perm):
    spec = importlib.util.spec_from_file_location("zhelp", HELP); H = importlib.util.module_from_spec(spec); spec.loader.exec_module(H)
    req, BASE = H.req, H.BASE
    pub0 = json.load(urllib.request.urlopen(f"{BASE}/records/{OLD_ID}", timeout=60))
    if not pub0["metadata"]["relations"]["version"][0]["is_last"]: sys.exit(f"{OLD_ID} is no longer the latest version of the note; nothing was sent, token not read")
    tok = H.token()
    local = {f: (md5(here(f)), os.path.getsize(here(f))) for f in FILES}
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
    for f in FILES:
        req("PUT", f"{bucket}/{f}", tok, raw=open(here(f), "rb").read(), ctype="application/octet-stream", tries=1)
    got = server()
    if got != local: sys.exit(f"draft files {got} != local {local}; draft {dep_id} left unpublished")
    import datetime; meta = dict(meta); meta["publication_date"] = datetime.date.today().isoformat()
    st, x = req("PUT", f"{BASE}/deposit/depositions/{dep_id}", tok, data={"metadata": meta}, tries=6)
    if st not in (200, 201): sys.exit(f"metadata failed [{st}] {x}; draft {dep_id} left unpublished")
    st, pub = req("POST", f"{BASE}/deposit/depositions/{dep_id}/actions/publish", tok, tries=1)
    if st not in (200, 202):   # an answer can be lost although the deposit went through: read the state back before saying anything
        for k in range(6):
            time.sleep(10); s2, x = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=3)
            if s2 == 200 and x.get("submitted"): st, pub = 200, x; break
        else: sys.exit(f"publish answered [{st}] {pub}; after a minute the deposition {dep_id} is not shown as published. Look at it on Zenodo before any second run")
    after = server(); doi = pub.get("doi") or pub.get("metadata", {}).get("doi")
    print(f"PUBLISHED v1.2  DOI = {doi}  concept {pub.get('conceptdoi')}  deposition {dep_id}  read-back equal: {after == local}")
    json.dump(dict(record="TVP1 kappa-half note v1.2 (new version of 25329104)", deposition_id=int(dep_id), doi=doi, conceptdoi=pub.get("conceptdoi"),
                   previous=OLD_ID, decision=perm, files=[dict(name=k, md5=v[0], bytes=v[1]) for k, v in sorted(after.items())], read_back_equal=after == local,
                   line="TVP completion kappa = 1/2 given TVP-1, TVP-T, TVP-3; frozen v3s kappa = 1/2 FITTED; footings never pooled."),
              open(RECEIPT, "w"), indent=1)


if __name__ == "__main__":
    meta, perm, mode, pages = gates(sys.argv[1:])
    if mode != "--publish":
        print(f"{mode}: gates passed; new version of {OLD_ID} ready; Zenodo not contacted, token not read")
        for f in FILES: print(f"  {f}  {os.path.getsize(here(f))} bytes  md5 {md5(here(f))}" + (f"  {pages} pages" if f.endswith(".pdf") else ""))
        sys.exit(0)
    publish(meta, perm)
