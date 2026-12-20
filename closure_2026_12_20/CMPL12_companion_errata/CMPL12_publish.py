#!/usr/bin/env python3
"""CMPL12: errata-only NEW VERSIONS of the two records that carry the wording corrected in THE COMPLETION v11
(DOI 10.5281/zenodo.25451343). Never a new record.

  FE   The Completion, For Everyone                                   v1 (deposition 21865866) -> v2
  CMI  A local, generally covariant field theory of modified inertia  v7 (deposition 21863384) -> v8

  python3 -B CMPL12_publish.py --record FE|CMI --prepare                                       every gate but the decision gate; no network; token not read
  python3 -B CMPL12_publish.py --record FE|CMI --decision <committed decision file> --check    all gates; no network; token not read
  python3 -B CMPL12_publish.py --record FE|CMI --decision <committed decision file> --publish  all gates, then the new version

Gates. The decision file is this folder's CARLS_DECISION_<date>_CMPL12_ZENODO.md, committed at HEAD as on disk and naming
Zenodo, the record and its new version (not in --prepare; no other committed file can stand in for it; one file may name
both records). No receipt yet for the record. ERRATA ONLY: <key>_previous_record_files.json pins the files of the live
version as Zenodo serves them. Two files are replaced, the paper and its PDF; every other file is kept from the previous
version on the server and is never uploaded. The paper, with its marked erratum block removed and the new version taken
out of its version line, must be the previous version's file exactly. The block names Blanchet & Skordis's Sec. 4.3.3,
the withdrawals and the status notice. The PDF is rebuilt, carries the erratum and has no home path. The metadata file,
with its one new paragraph removed and the version string put back, must be the previous metadata file exactly. Both
replaced files and the metadata are committed at HEAD as on disk. No e-mail address, phone number or home path in them.
In --publish: the live version must still serve the pinned files; in the new-version draft only the two replaced files
(and anything that is not a pinned file) are deleted, then the two local files are uploaded; names, md5 and sizes of the
whole draft are read back and must equal pinned + local before publishing, and again after.
HTTP helpers and token() are those of DR4REC1_zenodo_publish.py, imported read-only and only in --publish.
Information only: errata. kappa = 1/2 FITTED. Adopts nothing.
"""
import hashlib, importlib.util, json, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT)
HELP = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record", "DR4REC1_zenodo_publish.py")
RECORDS = {
    "FE": dict(stem="THE_COMPLETION_FOR_EVERYONE", tag="v2", clause="; version 2, 2026-12-20 (errata only)",
               names=(b"For Everyone", b"v2"), label="The Completion, For Everyone v2 (errata only)"),
    "CMI": dict(stem="COVARIANT_MI_FIELD_THEORY", tag="v8", clause="; version 8 (2026-12-20, errata only)",
                names=(b"modified inertia", b"v8"), label="A local, generally covariant field theory of modified inertia v8 (errata only)"),
}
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
    if "--record" not in argv or argv.index("--record") + 1 >= len(argv) or argv[argv.index("--record") + 1] not in RECORDS:
        refuse("say --record FE or --record CMI")
    key = argv[argv.index("--record") + 1]; R = RECORDS[key]; mode, perm = mode[0], None
    receipt = os.path.join(HERE, f"CMPL12_{key}_record.json")
    if mode == "--prepare":
        if "--decision" in argv: refuse("--prepare takes no decision file; it never deposits")
    else:
        if "--decision" not in argv or argv.index("--decision") + 1 >= len(argv): refuse("no --decision <committed file>")
        perm = argv[argv.index("--decision") + 1]; bn = os.path.basename(perm)
        if os.path.dirname(perm) != REL or not (bn.startswith("CARLS_DECISION_") and bn.endswith("_CMPL12_ZENODO.md")):
            refuse(f"the decision file must be {REL}/CARLS_DECISION_<date>_CMPL12_ZENODO.md")
        b = head(perm)
        if b is None or rd(perm) != b: refuse(f"{perm} is not committed at HEAD as on disk")
        if b"Zenodo" not in b or any(w not in b for w in R["names"]): refuse(f"the decision file does not name Zenodo, the record and its new version ({key})")
    if os.path.exists(receipt): refuse(f"{os.path.basename(receipt)} exists: already published")

    # the pinned file list of the live version
    prel = f"{REL}/{key}_previous_record_files.json"
    if head(prel) != rd(prel): refuse(f"{prel} is not committed at HEAD as on disk")
    pin = json.loads(rd(prel)); prev = {f["name"]: f for f in pin["files"]}
    mdn, pdfn = R["stem"] + ".md", R["stem"] + ".pdf"
    changed = {n: f["path"] for n, f in prev.items() if f["changed_in_new_version"]}
    if pin["key"] != key or set(changed) != {mdn, pdfn}: refuse("the pinned list does not mark exactly the paper and its PDF as replaced")
    for n, p in changed.items():
        if head(p) != rd(p): refuse(f"{p} is not committed at HEAD as on disk")
        if md5(rd(p)) == prev[n]["md5"]: refuse(f"{n} is to be replaced but equals the previous version")

    # the paper is the previous version's plus one marked block and the version clause
    tag = R["tag"]; src = rd(changed[mdn]).decode("utf-8")
    blocks = re.findall(rf"<!-- {tag} erratum begin -->.*?<!-- {tag} erratum end -->\n\n", src, flags=re.S)
    if len(blocks) != 1 or src.count(R["clause"]) != 1: refuse(f"{mdn} does not carry exactly one marked {tag} block and the version clause")
    if md5(src.replace(blocks[0], "", 1).replace(R["clause"], "", 1).encode("utf-8")) != prev[mdn]["md5"]:
        refuse(f"{mdn} is not the previous version plus the marked {tag} block and the version clause")
    flat = " ".join(blocks[0].split())
    for w in ("Blanchet", "4.3.3", "ithdrawn", "arXiv:2404.06584", "10.5281/zenodo.25451343", "no longer"):
        if w not in flat: refuse(f"the {tag} block of {mdn} does not carry {w!r}")

    # the PDF is rebuilt and carries the erratum
    txt = subprocess.run(["pdftotext", os.path.join(ROOT, changed[pdfn]), "-"], capture_output=True, text=True).stdout
    flat = " ".join(txt.split())
    if not txt or HOME in txt: refuse(f"{pdfn}: text unreadable or has a home path")
    for w in ("ERRATA (2026-12-20)", "4.3.3", "arXiv:2404.06584", "10.5281/zenodo.25451343", "ithdrawn"):
        if w not in flat: refuse(f"{pdfn} does not carry the erratum ({w!r} missing)")

    # metadata: the previous file plus one paragraph and the version string
    mrel = pin["metadata_file"]; mt = rd(mrel).decode("utf-8")
    if head(mrel) != rd(mrel): refuse(f"{mrel} is not committed at HEAD as on disk")
    lead = '"description": "'; start = pin["description_prev_start"]
    if mt.count(lead) != 1 or mt.count(start) != 1: refuse("the metadata description is not laid out as expected")
    i = mt.index(lead) + len(lead); j = mt.index(start); para = mt[i:j]
    if j < i or para.count("<p>") != 1 or para.count("</p>") != 1 or not para.endswith("</p>") \
            or not para.startswith(f"<p><strong>{tag} (2026-12-20) -- ERRATA ONLY"):
        refuse(f"the metadata does not carry exactly one {tag} paragraph before the previous description")
    m0 = (mt[:i] + mt[j:]).replace(f'"version": "{pin["new_version"]}"', f'"version": "{pin["version"]}"')
    if md5(m0.encode("utf-8")) != pin["metadata_file_md5_prev"]: refuse("the metadata is not the previous file plus the new paragraph and version")
    meta = json.loads(mt)["metadata"]
    if meta["version"] != pin["new_version"] or meta["title"] != pin["title"]: refuse("metadata version or title is wrong")
    if any("@" in json.dumps(c) for c in meta["creators"]): refuse("an e-mail address in creators")

    # no personal string in what changed
    for rel in (changed[mdn], mrel):
        s = rd(rel).decode("utf-8"); hits = EMAIL_RE.findall(s) + PHONE_RE.findall(s)
        if hits or HOME in s: refuse(f"e-mail, phone number or home path in {rel}")

    kept = {n: (f["md5"], f["bytes"]) for n, f in prev.items() if n not in changed}
    print(f"{key}: {len(prev)} files = {len(kept)} kept from {pin['version']} on the server + {len(changed)} replaced; metadata {meta['version']}")
    return mode, key, meta, perm, pin, changed, kept, receipt

def publish(key, meta, perm, pin, changed, kept, receipt):
    spec = importlib.util.spec_from_file_location("dr4rec1pub", HELP); H = importlib.util.module_from_spec(spec); spec.loader.exec_module(H)
    req, BASE = H.req, H.BASE; tok = H.token(); old = pin["deposition_id"]
    def listing(dep_id):
        s, d = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        return ({f["filename"]: (f.get("checksum", "").replace("md5:", ""), f.get("filesize")) for f in d.get("files", [])}, d) if s == 200 else ({}, {})
    live, _ = listing(old)
    if live != {f["name"]: (f["md5"], f["bytes"]) for f in pin["files"]}: sys.exit(f"the live version ({old}) does not serve the pinned files; nothing created")
    local = {n: (md5(rd(p)), len(rd(p))) for n, p in changed.items()}; want = dict(kept); want.update(local)
    st, d = req("POST", f"{BASE}/deposit/depositions/{old}/actions/newversion", tok, tries=3)
    if st not in (200, 201): sys.exit(f"newversion failed [{st}] {d}")
    st, dr = req("GET", d["links"]["latest_draft"], tok, tries=6)
    if st != 200: sys.exit(f"cannot fetch the new draft [{st}]")
    dep_id = dr["id"]; bucket = dr["links"]["bucket"]; gone = 0
    for f in dr.get("files", []):
        n = f["filename"]; c = f.get("checksum", "").replace("md5:", "")
        if n in changed or n not in kept or kept[n][0] != c:
            req("DELETE", f"{BASE}/deposit/depositions/{dep_id}/files/{f['id']}", tok, tries=3); gone += 1
    print(f"new-version draft {dep_id}; {len(dr.get('files', []))} files in it, {gone} removed, {len(dr.get('files', [])) - gone} kept")
    for n, p in changed.items():
        st, up = req("PUT", f"{bucket}/{n}", tok, raw=rd(p), ctype="application/octet-stream", tries=3)
        if st not in (200, 201): sys.exit(f"upload failed {n} [{st}]; draft {dep_id} left unpublished")
    got, _ = listing(dep_id)
    if got != want: sys.exit(f"draft files differ from pinned + local ({len(got)} vs {len(want)}); draft {dep_id} left unpublished")
    st, _ = req("PUT", f"{BASE}/deposit/depositions/{dep_id}", tok, data={"metadata": meta}, tries=6)
    if st not in (200, 201): sys.exit(f"metadata failed [{st}]; draft {dep_id} left unpublished")
    st, pub = req("POST", f"{BASE}/deposit/depositions/{dep_id}/actions/publish", tok, tries=1)
    if st not in (200, 202):
        _, chk = listing(dep_id)
        if not chk.get("submitted"): sys.exit(f"NOT published [{st}]; draft {dep_id}")
        pub = chk
    after, _ = listing(dep_id); doi = pub.get("doi") or pub.get("metadata", {}).get("doi")
    print(f"PUBLISHED {key} {meta['version']}  DOI = {doi}  concept {pub.get('conceptdoi')}  deposition {dep_id}  read-back equal: {after == want}")
    json.dump(dict(record=RECORDS[key]["label"], deposition_id=int(dep_id), doi=doi, conceptdoi=pub.get("conceptdoi"), previous=old,
                   version=meta["version"], decision=perm, replaced=sorted(changed),
                   files=[dict(name=k, md5=v[0], bytes=v[1]) for k, v in sorted(after.items())], read_back_equal=after == want,
                   line="Errata only: a status notice pointing to the errata of THE COMPLETION, and credit to Blanchet & Skordis "
                        "(JCAP 11 (2024) 040, Sec. 4.3.3) with four claims withdrawn. kappa = 1/2 FITTED. Adopts nothing."), open(receipt, "w"), indent=1)

if __name__ == "__main__":
    mode, key, meta, perm, pin, changed, kept, receipt = gates(sys.argv[1:])
    if mode == "--prepare": print("--prepare: gates passed (decision gate not run); Zenodo not contacted, token not read"); sys.exit(0)
    if mode == "--check": print("--check: gates passed; Zenodo not contacted, token not read"); sys.exit(0)
    publish(key, meta, perm, pin, changed, kept, receipt)
