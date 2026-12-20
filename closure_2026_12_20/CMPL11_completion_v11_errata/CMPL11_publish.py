#!/usr/bin/env python3
"""CMPL11: THE COMPLETION version 11 (errata only: item 5, credit to Blanchet & Skordis), a NEW VERSION of Zenodo
deposition 24521154 (version 10). Never a new record.

  python3 -B CMPL11_publish.py --prepare                                       every gate but the decision gate; no network; token not read
  python3 -B CMPL11_publish.py --decision <committed decision file> --check    all gates; no network; token not read
  python3 -B CMPL11_publish.py --decision <committed decision file> --publish  all gates, then the new version

Gates. The decision file is this folder's CARLS_DECISION_<date>_CMPL11_ZENODO.md, committed at HEAD as on disk and naming
THE COMPLETION, v11 and Zenodo (not in --prepare; no other committed file can stand in for it). No receipt yet.
ERRATA ONLY: v10_record_files.json pins the 76 files of version 10 as Zenodo serves them; 72 must be byte for byte
unchanged; the four that change are the two sources and their two PDFs. Each source, with its marked v11 block removed
(and, in the markdown, the v11 date taken out of the version line), must be the version 10 file exactly. The metadata
file, with its v11 paragraph removed and the version string put back, must be the version 10 metadata file exactly. Both
PDFs carry the erratum and no home path. One file is added (the errata note). Every deposit file is committed at HEAD as
on disk. No e-mail address, phone number or home path in the changed text files or the metadata. No script is re-run:
none changed, and each is byte for byte the file version 10 published.
In --publish: version 10 must still serve the pinned files; the files of the new-version draft are replaced by the 77
local ones; names, md5 and sizes are read back and must equal the local ones before publishing, and again after.
HTTP helpers and token() are those of DR4REC1_zenodo_publish.py, imported read-only and only in --publish.
Information only: an erratum. The document stays a non-viable field theory (v10 errata). kappa = 1/2 FITTED. Adopts nothing.
"""
import hashlib, importlib.util, json, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT)
PIN = f"{REL}/v10_record_files.json"; RECN = "CMPL11_record.json"; RECEIPT = os.path.join(HERE, RECN)
NOTE = f"{REL}/THE_COMPLETION_V11_ERRATA_NOTE.md"
HELP = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record", "DR4REC1_zenodo_publish.py")
OLD_ID = 24521154; VERSION = "2026-12-20-v11"
MD, TEX = "THE_COMPLETION.md", "THE_COMPLETION_PAPER.tex"
CHANGED = {MD, TEX, "THE_COMPLETION.pdf", "THE_COMPLETION_PAPER.pdf"}
MODES = ("--prepare", "--check", "--publish")
EMAIL_RE = re.compile(r"[\w.+-]+@[\w-]+\.[\w.]{2,}")
PHONE_RE = re.compile(r"(?<!\d)(?:\+?1[-.\s]?)?\(?\d{3}\)?[-.\s]\d{3}[-.\s]\d{4}(?!\d)")
HOME = "/" + "Users/"

def refuse(m): sys.exit("REFUSED: " + m + " -- Zenodo not contacted, token not read")
def md5(b): return hashlib.md5(b).hexdigest()
def rd(rel): return open(os.path.join(ROOT, rel), "rb").read()
def head(rel):
    r = subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{rel}"], capture_output=True); return r.stdout if r.returncode == 0 else None

def gates(argv):
    mode = [m for m in MODES if m in argv]
    if len(mode) != 1: refuse("say exactly one of --prepare / --check / --publish")
    mode, perm = mode[0], None
    if mode == "--prepare":
        if "--decision" in argv: refuse("--prepare takes no decision file; it never deposits")
    else:
        if "--decision" not in argv or argv.index("--decision") + 1 >= len(argv): refuse("no --decision <committed file>")
        perm = argv[argv.index("--decision") + 1]; bn = os.path.basename(perm)
        if os.path.dirname(perm) != REL or not (bn.startswith("CARLS_DECISION_") and bn.endswith("_CMPL11_ZENODO.md")):
            refuse(f"the decision file must be {REL}/CARLS_DECISION_<date>_CMPL11_ZENODO.md")
        b = head(perm)
        if b is None or rd(perm) != b: refuse(f"{perm} is not committed at HEAD as on disk")
        if b"THE COMPLETION" not in b or b"v11" not in b or b"Zenodo" not in b: refuse("the decision file does not name THE COMPLETION, v11 and Zenodo")
    if os.path.exists(RECEIPT): refuse(f"{RECN} exists: already published")

    # the pinned version 10 file list
    if head(PIN) != rd(PIN): refuse(f"{PIN} is not committed at HEAD as on disk")
    pin = json.loads(rd(PIN)); v10 = {f["name"]: f for f in pin["files"]}
    if pin["deposition_id"] != OLD_ID or len(v10) != 76 or not CHANGED <= set(v10): refuse("the pinned list is not version 10's 76 files")

    # errata only: 72 files unchanged, 4 changed, 1 added; every one committed as on disk
    deposit, same = [], 0
    for name, f in sorted(v10.items()):
        b = rd(f["path"])
        if head(f["path"]) != b: refuse(f"{f['path']} is not committed at HEAD as on disk")
        if name in CHANGED:
            if md5(b) == f["md5"]: refuse(f"{name} is listed as changed but equals version 10")
        else:
            if md5(b) != f["md5"] or len(b) != f["bytes"]: refuse(f"{name} differs from version 10 but is not an errata file")
            same += 1
        deposit.append((name, f["path"]))
    if head(NOTE) != rd(NOTE) or os.path.basename(NOTE) in v10: refuse("the errata note is not committed as on disk, or its name is taken")
    deposit.append((os.path.basename(NOTE), NOTE))
    if same != 72 or len(deposit) != 77 or len({n for n, _ in deposit}) != 77: refuse("the file set is not 72 unchanged + 4 changed + 1 added")

    # the two sources are version 10's plus one marked block each
    path = {n: p for n, p in deposit}
    md = rd(path[MD]).decode("utf-8"); tex = rd(path[TEX]).decode("utf-8")
    md0, n1 = re.subn(r"<!-- v11 erratum begin -->.*?<!-- v11 erratum end -->", "", md, flags=re.S)
    clause = "; v11 2026-12-20 (errata only)"
    if n1 != 1 or md0.count(clause) != 1 or md5(md0.replace(clause, "").encode("utf-8")) != v10[MD]["md5"]:
        refuse("THE_COMPLETION.md is not version 10 plus the marked v11 block and the v11 date")
    tex0, n2 = re.subn(r"% v11 erratum begin\n.*?% v11 erratum end\n", "", tex, flags=re.S)
    if n2 != 1 or md5(tex0.encode("utf-8")) != v10[TEX]["md5"]: refuse("THE_COMPLETION_PAPER.tex is not version 10 plus the marked v11 block")
    for name, src in ((MD, md), (TEX, tex)):
        blk = src[src.index("v11 erratum begin"):src.index("v11 erratum end")]
        for w in ("Blanchet", "4.3.3", "withdrawn", "arXiv:2404.06584"):
            if w not in blk: refuse(f"the v11 block of {name} does not carry {w!r}")

    # the two PDFs are rebuilt and carry the erratum
    for name in ("THE_COMPLETION.pdf", "THE_COMPLETION_PAPER.pdf"):
        txt = subprocess.run(["pdftotext", os.path.join(ROOT, path[name]), "-"], capture_output=True, text=True).stdout
        flat = " ".join(txt.split())
        if not txt or HOME in txt: refuse(f"{name}: text unreadable or has a home path")
        for w in ("2026-12-20", "Blanchet & Skordis introduce in Sec. 4.3.3", "arXiv:2404.06584", "withdrawn"):
            if w not in flat: refuse(f"{name} does not carry the v11 erratum ({w!r} missing)")

    # metadata: version 10's plus one paragraph and the version string
    mrel = pin["metadata_file"]; mt = rd(mrel).decode("utf-8")
    if head(mrel) != rd(mrel): refuse(f"{mrel} is not committed at HEAD as on disk")
    hit = re.findall(r"<p><strong>v11 \(2026-12-20\).*?</p>(?=<p><strong>v10 \(2026-10-12\))", mt, flags=re.S)
    if len(hit) != 1 or hit[0].count("<p>") != 1 or hit[0].count("</p>") != 1: refuse("the metadata does not carry exactly one v11 paragraph before version 10's")
    m0 = mt.replace(hit[0], "", 1).replace(f'"version": "{VERSION}"', f'"version": "{pin["version"]}"')
    if md5(m0.encode("utf-8")) != pin["metadata_file_md5_v10"]: refuse("the metadata is not version 10's plus the v11 paragraph and version")
    meta = json.loads(mt)["metadata"]
    if meta["version"] != VERSION or meta["title"] != pin["title"] or not meta["description"].startswith("<p><strong>v11 (2026-12-20) -- ERRATA ONLY"):
        refuse("metadata version, title or leading paragraph is wrong")
    if any("@" in json.dumps(c) for c in meta["creators"]): refuse("an e-mail address in creators")

    # no personal string in what changed
    for rel in (path[MD], path[TEX], NOTE, mrel):
        s = rd(rel).decode("utf-8"); hits = EMAIL_RE.findall(s) + PHONE_RE.findall(s)
        if hits or HOME in s: refuse(f"e-mail, phone number or home path in {rel}")

    print(f"files: {len(deposit)} = {same} unchanged from version 10 + {len(CHANGED)} changed + 1 added; metadata {meta['version']}")
    return mode, meta, perm, deposit, pin

def publish(meta, perm, deposit, pin):
    spec = importlib.util.spec_from_file_location("dr4rec1pub", HELP); H = importlib.util.module_from_spec(spec); spec.loader.exec_module(H)
    req, BASE = H.req, H.BASE; tok = H.token()
    def listing(dep_id):
        s, d = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        return ({f["filename"]: (f.get("checksum", "").replace("md5:", ""), f.get("filesize")) for f in d.get("files", [])}, d) if s == 200 else ({}, {})
    live, _ = listing(OLD_ID)
    if live != {f["name"]: (f["md5"], f["bytes"]) for f in pin["files"]}: sys.exit(f"version 10 ({OLD_ID}) does not serve the pinned files; nothing created")
    local = {n: (md5(rd(p)), len(rd(p))) for n, p in deposit}
    st, d = req("POST", f"{BASE}/deposit/depositions/{OLD_ID}/actions/newversion", tok, tries=3)
    if st not in (200, 201): sys.exit(f"newversion failed [{st}] {d}")
    st, dr = req("GET", d["links"]["latest_draft"], tok, tries=6)
    if st != 200: sys.exit(f"cannot fetch the new draft [{st}]")
    dep_id = dr["id"]; bucket = dr["links"]["bucket"]; print(f"new-version draft {dep_id}; {len(dr.get('files', []))} files in it are replaced")
    for f in dr.get("files", []):
        req("DELETE", f"{BASE}/deposit/depositions/{dep_id}/files/{f['id']}", tok, tries=3)
    for n, p in deposit:
        st, up = req("PUT", f"{bucket}/{n}", tok, raw=rd(p), ctype="application/octet-stream", tries=3)
        if st not in (200, 201): sys.exit(f"upload failed {n} [{st}]; draft {dep_id} left unpublished")
    got, _ = listing(dep_id)
    if got != local: sys.exit(f"draft files differ from local ({len(got)} vs {len(local)}); draft {dep_id} left unpublished")
    st, _ = req("PUT", f"{BASE}/deposit/depositions/{dep_id}", tok, data={"metadata": meta}, tries=6)
    if st not in (200, 201): sys.exit(f"metadata failed [{st}]; draft {dep_id} left unpublished")
    st, pub = req("POST", f"{BASE}/deposit/depositions/{dep_id}/actions/publish", tok, tries=1)
    if st not in (200, 202):
        _, chk = listing(dep_id)
        if not chk.get("submitted"): sys.exit(f"NOT published [{st}]; draft {dep_id}")
        pub = chk
    after, _ = listing(dep_id); doi = pub.get("doi") or pub.get("metadata", {}).get("doi")
    print(f"PUBLISHED v11  DOI = {doi}  concept {pub.get('conceptdoi')}  deposition {dep_id}  read-back equal: {after == local}")
    json.dump(dict(record="THE COMPLETION v11, errata only (new version of 24521154)", deposition_id=int(dep_id), doi=doi,
                   conceptdoi=pub.get("conceptdoi"), previous=OLD_ID, version=VERSION, decision=perm,
                   files=[dict(name=k, md5=v[0], bytes=v[1]) for k, v in sorted(after.items())], read_back_equal=after == local,
                   line="Errata only: item 5 credits Blanchet & Skordis (JCAP 11 (2024) 040, Sec. 4.3.3) and withdraws four claims. "
                        "The document stays a non-viable field theory. kappa = 1/2 FITTED. Adopts nothing."), open(RECEIPT, "w"), indent=1)

if __name__ == "__main__":
    mode, meta, perm, deposit, pin = gates(sys.argv[1:])
    if mode == "--prepare": print("--prepare: gates passed (decision gate not run); Zenodo not contacted, token not read"); sys.exit(0)
    if mode == "--check": print("--check: gates passed; Zenodo not contacted, token not read"); sys.exit(0)
    publish(meta, perm, deposit, pin)
