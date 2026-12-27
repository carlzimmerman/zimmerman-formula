#!/usr/bin/env python3
"""CMI9: errata-only NEW VERSION 9 of "A local, generally covariant field theory of modified inertia"
(version 8 = deposition 25452517, concept DOI 10.5281/zenodo.21854914). Never a new record.
Adapted from closure_2026_12_27/RGV7_rapidity_gap_errata/RGV7_publish.py; here one check script is added.

  python3 -B CMI9_publish.py --prepare                                       every gate but the decision gate; no network; token not read
  python3 -B CMI9_publish.py --decision <committed decision file> --check    all gates; no network; token not read
  python3 -B CMI9_publish.py --decision <committed decision file> --publish  all gates, then the new version; run once
  ... --publish --draft <id>   the same, continuing the unpublished new-version draft an interrupted run left behind

Gates: as in RGV7_publish.py. CMI9_previous_record_files.json pins the 26 files of version 8 as Zenodo serves them; the
paper and its PDF are replaced, cmi9_checks.py is added, the other 24 files are kept on the server and never uploaded.
The paper without its marked v9 block and with the version line put back must be version 8 exactly; cmi9_build.out must
certify exactly the paper and PDF on disk; the metadata without its new paragraph, the new start of the notes and the new
version string must be version 8's file exactly; everything sent is committed at HEAD as on disk; the whole draft is read
back before publishing and again after. Information only: errata. kappa = 1/2 FITTED. Adopts nothing.
"""
import hashlib, importlib.util, json, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT); PAP = "opus_48_extended_research/papers"; STEM = "COVARIANT_MI_FIELD_THEORY"
HELP = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record", "DR4REC1_zenodo_publish.py")
MD, PDF, META = f"{PAP}/{STEM}.md", f"{PAP}/pdf/{STEM}.pdf", f"{PAP}/{STEM}.zenodo.json"
SCRIPTS = [f"{REL}/cmi9_checks.py"]
PIN, RECEIPT = f"{REL}/CMI9_previous_record_files.json", os.path.join(HERE, "CMI9_record.json")
OLD, NEWV, OLDV = 25452517, "2026-12-27-v9", "2026-12-20-v8"
CLAUSE = ("; versions 8 (2026-12-20) and 9 (2026-12-27), errata only. Changes", "; version 8 (2026-12-20, errata only). Changes")
BLOCK_RE = r"\n<!-- v9 erratum begin -->\n.*?<!-- v9 erratum end -->\n"
BLOCK_WORDS = ("VERSION 9 ERRATA (2026-12-27)", "Six notices", "10.5281/zenodo.25696000", "are withdrawn for matter", "The memory time in the table of §2 is withdrawn",
               "**How the exponential function enters matters for the Solar System.**", "The Sun's own motion is not examined here", "A tilt of the orbit grows too", "is not a prediction of this action", "leaves out the memory force", "at rest in the preferred frame", "in an outside field is withdrawn", "eq. (44)", "eq. (57)",
               "is superseded", "$\\kappa=\\tfrac12$ is fitted", "**What stands:**")
PDF_WORDS = ("VERSION 9 ERRATA (2026-12-27)", "VERSION 8 ERRATA (2026-12-20)", "are withdrawn for matter", "10.5281/zenodo.25696000", "What stands")
MODES = ("--prepare", "--check", "--publish")
EMAIL_RE = re.compile(r"[\w.+-]+@[\w-]+\.[\w.]{2,}")
PHONE_RE = re.compile(r"(?<!\d)(?:\+?1[-.\s]?)?\(?\d{3}\)?[-.\s]\d{3}[-.\s]\d{4}(?!\d)")
HOME = "/" + "Users/"
DRAFT_RE = re.compile(r"not deposited|(?<!first )(?i:draft of)")      # a leftover draft mark; the paper itself says "A first draft of" three times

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
        if os.path.dirname(perm) != REL or not (bn.startswith("CARLS_DECISION_") and bn.endswith("_CMI9_ZENODO.md")):
            refuse(f"the decision file must be {REL}/CARLS_DECISION_<date>_CMI9_ZENODO.md")
        b = head(perm)
        if b is None or rd(perm) != b: refuse(f"{perm} is not committed at HEAD as on disk")
        if any(w not in b for w in (b"Zenodo", b"covariant field theory", b"version 9", str(OLD).encode())): refuse("the decision file does not name Zenodo, the record and version 9")
    if os.path.exists(RECEIPT): refuse("CMI9_record.json exists: already published")

    out = f"{REL}/cmi9_build.out"
    for rel in [PIN, MD, PDF, META, out] + SCRIPTS + [s[:-3] + ".out" for s in SCRIPTS]:
        if head(rel) != rd(rel): refuse(f"{rel} is not committed at HEAD as on disk")
    prev = {f["name"]: (f["md5"], f["bytes"]) for f in json.loads(rd(PIN))["files"]}
    changed = {STEM + ".md": MD, STEM + ".pdf": PDF}; added = {os.path.basename(s): s for s in SCRIPTS}
    if len(prev) != 26 or not set(changed) <= set(prev) or set(added) & set(prev): refuse("the pinned list is not the 26 files of version 8")
    for n, p in changed.items():
        if md5(rd(p)) == prev[n][0]: refuse(f"{n} is to be replaced but equals version 8")

    # the paper is version 8 plus one marked block and the version clause
    src = rd(MD).decode("utf-8"); blocks = re.findall(BLOCK_RE, src, flags=re.S)
    if len(blocks) != 1 or src.count(CLAUSE[0]) != 1: refuse("the paper does not carry exactly one marked v9 block and the version clause")
    if md5(src.replace(blocks[0], "", 1).replace(*CLAUSE, 1).encode("utf-8")) != prev[STEM + ".md"][0]:
        refuse("the paper is not version 8 plus the marked v9 block and the version clause")
    flat = " ".join(blocks[0].split())
    for w in BLOCK_WORDS:
        if w not in flat: refuse(f"the v9 block does not carry {w!r}")

    # the PDF is the one the build checked, and carries the notices
    log = rd(out).decode()
    if "ALL CHECKS PASS" not in log or "FAIL" in log or any(md5(rd(p)) not in log for p in changed.values()): refuse("cmi9_build.out does not certify the paper and PDF on disk")
    txt = subprocess.run(["pdftotext", os.path.join(ROOT, PDF), "-"], capture_output=True, text=True).stdout; flat = " ".join(txt.split())
    if not txt or HOME in txt or "$" in txt or DRAFT_RE.search(flat): refuse("PDF: text unreadable, a home path, a stray dollar sign or a draft mark")
    for w in PDF_WORDS:
        if w not in flat: refuse(f"the PDF does not carry the errata ({w!r} missing)")

    # metadata: version 8's file plus one paragraph, two sentences in the notes and the version string
    mt = rd(META).decode("utf-8"); lead, start = '"description": "', "<p><strong>v8 (2026-12-20) -- ERRATA ONLY."
    nlead, nstart = '"notes": "', "VERSION 6. The paper now carries its own most serious limitation"
    if any(mt.count(x) != 1 for x in (lead, start, nlead, nstart)): refuse("the metadata is not laid out as expected")
    i, j, k, l = mt.index(lead) + len(lead), mt.index(start), mt.index(nlead) + len(nlead), mt.index(nstart)
    para, note = mt[i:j], mt[k:l]
    if para.count("<p>") != 1 or para.count("</p>") != 1 or not para.endswith("</p>") or not para.startswith("<p><strong>v9 (2026-12-27) -- ERRATA ONLY. READ BEFORE CITING.</strong>"):
        refuse("the metadata does not carry exactly one v9 paragraph before the previous description")
    if not note.startswith("VERSION 9. Errata only") or len(note) > 260: refuse("the notes do not start with the short version 9 pointer")
    m0 = mt.replace(note, "", 1).replace(para, "", 1).replace(f'"version": "{NEWV}"', f'"version": "{OLDV}"')
    if md5(m0.encode("utf-8")) != json.loads(rd(PIN))["metadata_file_md5_prev"]: refuse("the metadata is not version 8's file plus the new paragraph, note and version")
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
    if dr.get("submitted") or str(dr.get("conceptrecid")) != "21854914": sys.exit(f"{dr.get('id')} is not an unpublished draft of this record")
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
    json.dump(dict(record="A local, generally covariant field theory of modified inertia, version 9 (errata only)",
                   deposition_id=int(dep_id), doi=doi, conceptdoi=pub.get("conceptdoi"), previous=OLD, version=meta["version"], decision=perm,
                   replaced=[STEM + ".md", STEM + ".pdf"], added=[os.path.basename(s) for s in SCRIPTS],
                   files=[dict(name=k, md5=v[0], bytes=v[1]) for k, v in sorted(after.items())], read_back_equal=after == want,
                   line="Errata only, six notices. kappa = 1/2 FITTED. Adopts nothing."), open(RECEIPT, "w"), indent=1)

if __name__ == "__main__":
    mode, meta, perm, prev, local_paths, kept = gates(sys.argv[1:])
    if mode != "--publish": print(f"{mode}: gates passed{' (decision gate not run)' if mode == '--prepare' else ''}; Zenodo not contacted, token not read"); sys.exit(0)
    publish(meta, perm, prev, local_paths, kept, sys.argv[sys.argv.index("--draft") + 1] if "--draft" in sys.argv else None)
