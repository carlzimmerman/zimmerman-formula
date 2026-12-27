#!/usr/bin/env python3
"""RGV7: errata-only NEW VERSION 7 of "A causal variational worldline action for modified inertia: the rapidity gap"
(version 6 = deposition 21853543, concept DOI 10.5281/zenodo.21845411). Never a new record.
Adapted from closure_2026_12_20/CMPL12_companion_errata/CMPL12_publish.py; new here: three check scripts are added.

  python3 -B RGV7_publish.py --prepare                                       every gate but the decision gate; no network; token not read
  python3 -B RGV7_publish.py --decision <committed decision file> --check    all gates; no network; token not read
  python3 -B RGV7_publish.py --decision <committed decision file> --publish  all gates, then the new version; run once
  ... --publish --draft <id>   the same, continuing the unpublished new-version draft an interrupted run left behind

Gates. The decision file is this folder's CARLS_DECISION_<date>_RGV7_ZENODO.md, committed at HEAD as on disk and naming
Zenodo, the record and version 7. No receipt yet. ERRATA ONLY: RGV7_previous_record_files.json pins the 16 files of
version 6 as Zenodo serves them. The paper and its PDF are replaced, three scripts are added, the other 14 files are kept
on the server and never uploaded. The paper without its marked block and the longer version line must be version 6
exactly. rgv7_build.out must report ALL CHECKS PASS for exactly the paper and PDF on disk (md5). The PDF carries the
notices, no draft mark and no home path. The three scripts are run and must exit 0 with the committed outputs. The
metadata without its one new paragraph, the new sentences of the notes and the new version string must be version 6's
file exactly. Everything that is sent is committed at HEAD as on disk. No e-mail address, phone number or home path.
In --publish: version 6 must still serve the pinned files; the whole draft is read back (names, md5, sizes) and must
equal pinned + local before publishing, and again after.
HTTP helpers and token() are those of DR4REC1_zenodo_publish.py, imported read-only and only in --publish.
Information only: errata. kappa = 1/2 FITTED. Adopts nothing.
"""
import hashlib, importlib.util, json, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT); PAP = "opus_48_extended_research/papers"; STEM = "RAPIDITY_GAP_MI_ACTION"
HELP = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record", "DR4REC1_zenodo_publish.py")
MD, PDF, META = f"{PAP}/{STEM}.md", f"{PAP}/pdf/{STEM}.pdf", f"{PAP}/{STEM}.zenodo.json"
SCRIPTS = [f"{REL}/{n}.py" for n in ("rgv7_orbits", "rgv7_stability", "rgv7_moving_sun")]
PIN, RECEIPT = f"{REL}/RGV7_previous_record_files.json", os.path.join(HERE, "RGV7_record.json")
OLD, NEWV, OLDV = 21853543, "2026-12-27-v7", "2026-08-08-v6"
CLAUSE = ("(2026-08-08); version 7 (2026-12-27, errata only). Changes", "(2026-08-08). Changes")
BLOCK_RE = r"\n<!-- v7 erratum begin -->\n.*?<!-- v7 erratum end -->\n"
MODES = ("--prepare", "--check", "--publish")
EMAIL_RE = re.compile(r"[\w.+-]+@[\w-]+\.[\w.]{2,}")
PHONE_RE = re.compile(r"(?<!\d)(?:\+?1[-.\s]?)?\(?\d{3}\)?[-.\s]\d{3}[-.\s]\d{4}(?!\d)")
HOME = "/" + "Users/"

def refuse(m): sys.exit("REFUSED: " + m + " -- Zenodo not contacted, token not read")
def md5(b): return hashlib.md5(b).hexdigest()
def rd(rel): return open(os.path.join(ROOT, rel), "rb").read()
def head(rel):
    r = subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{rel}"], capture_output=True); return r.stdout if r.returncode == 0 else None

def gates(argv, run_scripts=True):
    mode = [m for m in MODES if m in argv]; perm = None
    if len(mode) != 1: refuse("say exactly one of --prepare / --check / --publish")
    mode = mode[0]
    if mode == "--prepare":
        if "--decision" in argv: refuse("--prepare takes no decision file; it never deposits")
    else:
        if "--decision" not in argv or argv.index("--decision") + 1 >= len(argv): refuse("no --decision <committed file>")
        perm = argv[argv.index("--decision") + 1]; bn = os.path.basename(perm)
        if os.path.dirname(perm) != REL or not (bn.startswith("CARLS_DECISION_") and bn.endswith("_RGV7_ZENODO.md")):
            refuse(f"the decision file must be {REL}/CARLS_DECISION_<date>_RGV7_ZENODO.md")
        b = head(perm)
        if b is None or rd(perm) != b: refuse(f"{perm} is not committed at HEAD as on disk")
        if any(w not in b for w in (b"Zenodo", b"rapidity gap", b"version 7", str(OLD).encode())): refuse("the decision file does not name Zenodo, the record and version 7")
    if os.path.exists(RECEIPT): refuse("RGV7_record.json exists: already published")

    out = f"{REL}/rgv7_build.out"
    for rel in [PIN, MD, PDF, META, out] + SCRIPTS + [s[:-3] + ".out" for s in SCRIPTS]:
        if head(rel) != rd(rel): refuse(f"{rel} is not committed at HEAD as on disk")
    prev = {f["name"]: (f["md5"], f["bytes"]) for f in json.loads(rd(PIN))["files"]}
    changed = {STEM + ".md": MD, STEM + ".pdf": PDF}; added = {os.path.basename(s): s for s in SCRIPTS}
    if len(prev) != 16 or not set(changed) <= set(prev) or set(added) & set(prev): refuse("the pinned list is not the 16 files of version 6")
    for n, p in changed.items():
        if md5(rd(p)) == prev[n][0]: refuse(f"{n} is to be replaced but equals version 6")

    # the paper is version 6 plus one marked block and the version clause
    src = rd(MD).decode("utf-8"); blocks = re.findall(BLOCK_RE, src, flags=re.S)
    if len(blocks) != 1 or src.count(CLAUSE[0]) != 1: refuse("the paper does not carry exactly one marked v7 block and the version clause")
    if md5(src.replace(blocks[0], "", 1).replace(*CLAUSE, 1).encode("utf-8")) != prev[STEM + ".md"][0]:
        refuse("the paper is not version 6 plus the marked v7 block and the version clause")
    flat = " ".join(blocks[0].split())
    for w in ("VERSION 7 ERRATA (2026-12-27)", "Seven notices", "not a viable fundamental theory", "Milgrom, *Ann. Phys.* **229** (1994) 384", "eq. (44)", "eq. (57)",
              "**Stability: withdrawn.**", "\"Ostrogradsky-free\" (opening page, abstract, Secs. 3 and 5) is withdrawn too", "arXiv:1904.07321",
              "bound on the memory time is withdrawn", "Eq. (23) is withdrawn", "below about 47 years (canonical) or 39 years (alternative)", "at rest in the preferred frame",
              "\"Unique\" and \"forced\" are withdrawn", "10.5281/zenodo.25452517", "$\\kappa=\\tfrac12$ is fitted"):
        if w not in flat: refuse(f"the v7 block does not carry {w!r}")

    # the PDF is the one the build checked, and carries the notices
    log = rd(out).decode()
    if "ALL CHECKS PASS" not in log or "FAIL" in log or any(md5(rd(p)) not in log for p in changed.values()): refuse("rgv7_build.out does not certify the paper and PDF on disk")
    txt = subprocess.run(["pdftotext", os.path.join(ROOT, PDF), "-"], capture_output=True, text=True).stdout; flat = " ".join(txt.split())
    if not txt or HOME in txt or "$" in txt or re.search(r"not deposited|draft of", flat): refuse("PDF: text unreadable, a home path, a stray dollar sign or a draft mark")
    for w in ("VERSION 7 ERRATA (2026-12-27)", "Stability: withdrawn", "10.5281/zenodo.25452517", "astro-ph/9303012", "What stands"):
        if w not in flat: refuse(f"the PDF does not carry the errata ({w!r} missing)")

    # metadata: version 6's file plus one paragraph, two sentences in the notes and the version string
    mt = rd(META).decode("utf-8"); lead, start = '"description": "', "<p><strong>VERSION 6: the bound on the kernel memory time"
    nlead, nstart = '"notes": "', "VERSION 6. The lambda bound was 808x"
    if any(mt.count(x) != 1 for x in (lead, start, nlead, nstart)): refuse("the metadata is not laid out as expected")
    i, j, k, l = mt.index(lead) + len(lead), mt.index(start), mt.index(nlead) + len(nlead), mt.index(nstart)
    para, note = mt[i:j], mt[k:l]
    if para.count("<p>") != 1 or para.count("</p>") != 1 or not para.endswith("</p>") or not para.startswith("<p><strong>v7 (2026-12-27) -- ERRATA ONLY. READ BEFORE CITING.</strong>"):
        refuse("the metadata does not carry exactly one v7 paragraph before the previous description")
    if not note.startswith("VERSION 7. Errata only") or len(note) > 260: refuse("the notes do not start with the short version 7 pointer")
    m0 = mt.replace(note, "", 1).replace(para, "", 1).replace(f'"version": "{NEWV}"', f'"version": "{OLDV}"')
    if md5(m0.encode("utf-8")) != json.loads(rd(PIN))["metadata_file_md5_prev"]: refuse("the metadata is not version 6's file plus the new paragraph, note and version")
    meta = json.loads(mt)["metadata"]
    if meta["version"] != NEWV: refuse("the metadata version is not raised")
    if any("@" in json.dumps(c) for c in meta["creators"]): refuse("an e-mail address in creators")

    for rel in [MD, META] + SCRIPTS:
        s = rd(rel).decode("utf-8")
        if EMAIL_RE.findall(s) + PHONE_RE.findall(s) or HOME in s: refuse(f"e-mail, phone number or home path in {rel}")
    if run_scripts:
        runs = [(s, subprocess.Popen([sys.executable, "-B", os.path.join(ROOT, s)], stdout=subprocess.PIPE, stderr=subprocess.STDOUT)) for s in SCRIPTS]
        for s, r in runs:
            o = r.communicate()[0]
            if r.returncode != 0 or o != rd(s[:-3] + ".out"): refuse(f"{s} does not exit 0 with its committed output")
    kept = {n: v for n, v in prev.items() if n not in changed}
    print(f"{len(prev) + len(added)} files = {len(kept)} kept from {OLDV} on the server + {len(changed)} replaced + {len(added)} added; metadata {meta['version']}")
    return mode, meta, perm, prev, dict(changed, **added), kept

def publish(meta, perm, prev, local_paths, kept, draft=None):
    spec = importlib.util.spec_from_file_location("dr4rec1pub", HELP); H = importlib.util.module_from_spec(spec); spec.loader.exec_module(H)
    req, BASE = H.req, H.BASE; tok = H.token()
    def listing(dep_id):
        s, d = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        return ({f["filename"]: (f.get("checksum", "").replace("md5:", ""), f.get("filesize")) for f in d.get("files", [])}, d) if s == 200 else ({}, {})
    live, _ = listing(OLD)
    if live != prev: sys.exit(f"the live version ({OLD}) does not serve the pinned files; nothing created")
    want = dict(kept); want.update({n: (md5(rd(p)), len(rd(p))) for n, p in local_paths.items()})
    if draft is None:
        st, d = req("POST", f"{BASE}/deposit/depositions/{OLD}/actions/newversion", tok, tries=3)
        if st not in (200, 201): sys.exit(f"newversion failed [{st}] {d}")
        url = d["links"]["latest_draft"]
    else: url = f"{BASE}/deposit/depositions/{draft}"
    st, dr = req("GET", url, tok, tries=6)
    if st != 200: sys.exit(f"cannot fetch the new draft [{st}]")
    if dr.get("submitted") or str(dr.get("conceptrecid")) != "21845411": sys.exit(f"{dr.get('id')} is not an unpublished draft of this record")
    dep_id = dr["id"]; bucket = dr["links"]["bucket"]; gone = 0
    for f in dr.get("files", []):
        n = f["filename"]; c = f.get("checksum", "").replace("md5:", "")
        if n not in want or want[n][0] != c:
            req("DELETE", f"{BASE}/deposit/depositions/{dep_id}/files/{f['id']}", tok, tries=3); gone += 1
    print(f"new-version draft {dep_id}; {len(dr.get('files', []))} files in it, {gone} removed, {len(dr.get('files', [])) - gone} kept")
    for n, p in local_paths.items():
        if listing(dep_id)[0].get(n) == want[n]: print(f"  {n}: already in the draft with the right checksum"); continue
        st, up = req("PUT", f"{bucket}/{n}", tok, raw=rd(p), ctype="application/octet-stream", tries=3)
        if st not in (200, 201) and listing(dep_id)[0].get(n) != want[n]: sys.exit(f"upload failed {n} [{st}]; draft {dep_id} left unpublished")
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
    print(f"PUBLISHED {meta['version']}  DOI = {doi}  concept {pub.get('conceptdoi')}  deposition {dep_id}  read-back equal: {after == want}")
    json.dump(dict(record="A causal variational worldline action for modified inertia: the rapidity gap, version 7 (errata only)",
                   deposition_id=int(dep_id), doi=doi, conceptdoi=pub.get("conceptdoi"), previous=OLD, version=meta["version"], decision=perm,
                   replaced=[STEM + ".md", STEM + ".pdf"], added=[os.path.basename(s) for s in SCRIPTS],
                   files=[dict(name=k, md5=v[0], bytes=v[1]) for k, v in sorted(after.items())], read_back_equal=after == want,
                   line="Errata only, seven notices. kappa = 1/2 FITTED. Adopts nothing."), open(RECEIPT, "w"), indent=1)

if __name__ == "__main__":
    mode, meta, perm, prev, local_paths, kept = gates(sys.argv[1:])
    if mode != "--publish": print(f"{mode}: gates passed{' (decision gate not run)' if mode == '--prepare' else ''}; Zenodo not contacted, token not read"); sys.exit(0)
    publish(meta, perm, prev, local_paths, kept, sys.argv[sys.argv.index("--draft") + 1] if "--draft" in sys.argv else None)
