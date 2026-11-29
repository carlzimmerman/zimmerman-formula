#!/usr/bin/env python3
"""NOGO1 KIT v1.2 (2026-11-29, folder closure_2026_11_28/deposit_nogo1_v1_2).
Publish version 1.2 of the NOGO1 note, "A No-Go for the Counted-Once Halo of a Conserved Cold Field", to Zenodo
(production) as a NEW VERSION of record 24517095 (version 1.1, DOI 10.5281/zenodo.24517095; version 1.0 is 24504173): the
note's PDF and the supplement zip. Version 1.1's script (closure_2026_11_24/deposit_nogo1_v1_1) with: the record id, two
more audit mutate modes, the version 1.2 strings in the PDF gate, and a metadata gate (every number of the description's
version 1.2 block must occur in the PDF text; the metadata's version must be 1.2). Published on the owner's word of 2026-11-29; the repository is not pushed. Version 1.1's text follows. It references the elimination note v1.3 (DOI 10.5281/zenodo.24465082). Publishing needs the owner's word.
Adapted from elm_zenodo_publish.py (closure_2026_11_23/deposit_v1_3); the gates and the upload, confirmation and publish
steps are that script's, unchanged; the --newversion branch is that script's (it deletes the files the new-version draft
inherits from version 1.0 before uploading). Without --newversion or a DRAFT_ID it refuses (no separate new record
for version 1.1).
The folder is untracked (commit freeze until Gaia DR4) and the repository is NOT pushed, so the supplement gate checks
every file against the WORKING TREE copy named in the manifest by sha256.
Gates (all before the token is read): no pending marker; zip equals its manifest and every file equals the working tree;
nogo1_note_audit.py exits 0 and its --mutate and --mutate-tex modes bite; the PDF is newer than the TeX and its text
carries the note's numbers and caveats.
Reads ZENODO_ACCESS_TOKEN from the workspace .env above the repository -- NEVER printed.
Usage: python3 -I -B nogo1_zenodo_publish.py --check | --newversion 24517095 (version 1.2) | DRAFT_ID (resume that draft)
kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.
"""
import json, os, subprocess, sys, time, urllib.request, urllib.error

ENV = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".env")   # the same workspace .env
PDF = os.path.join(os.path.dirname(os.path.abspath(__file__)), "NOGO1_counted_once_halo_no_go_2026.pdf")
META = os.path.join(os.path.dirname(os.path.abspath(__file__)), "NOGO1_counted_once_halo_no_go_2026.zenodo.json")
if "--meta" in sys.argv:
    META = sys.argv[sys.argv.index("--meta") + 1]
BASE = "https://zenodo.org/api"
AUDIT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "nogo1_note_audit.py")
TEX = os.path.join(os.path.dirname(os.path.abspath(__file__)), "NOGO1_counted_once_halo_no_go_2026.tex")
SUPP = os.path.join(os.path.dirname(os.path.abspath(__file__)), "NOGO1_counted_once_halo_no_go_supplement_2026.zip")
MAN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "NOGO1_counted_once_halo_no_go_supplement_manifest.json")
FILES = [PDF, SUPP]


def supplement_gate():
    """Refuse to publish unless the supplement zip is the one the manifest describes."""
    import hashlib, zipfile
    if not (os.path.exists(SUPP) and os.path.exists(MAN)):
        sys.exit("REFUSING TO PUBLISH: supplement zip or manifest missing -- run nogo1_build_supplement.py")
    man = json.load(open(MAN))
    blob = open(SUPP, "rb").read()
    names = zipfile.ZipFile(SUPP).namelist()
    nfiles = len([n for n in names if not n.endswith("/")])
    if hashlib.sha256(blob).hexdigest() != man["sha256"] or nfiles != man["count"] or len(blob) != man["zip_bytes"]:
        sys.exit("REFUSING TO PUBLISH: supplement zip does not match its manifest -- rebuild it")
    if any(("/" + "Users/") in n or n.startswith("/") for n in names):
        sys.exit("REFUSING TO PUBLISH: supplement holds an absolute path")
    root = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
    for row in man["files"]:
        p = os.path.join(root, row["path"])
        if not os.path.exists(p) or hashlib.sha256(open(p, "rb").read()).hexdigest() != row["sha256"]:
            sys.exit(f"REFUSING TO PUBLISH: {row['path']} changed since the supplement was built -- rebuild")
    print(f"supplement gate passed: {man['count']} files, {man['zip_bytes']/1e6:.2f} MB, every file equal to the working tree (not committed, not pushed)")


def pending_gate():
    """Refuse to publish a draft that still carries a pending-lane placeholder."""
    tex = open(TEX, encoding="utf-8").read()
    left = [l.strip() for l in tex.splitlines() if l.startswith("% PENDING")]
    body = tex.split("\\begin{document}", 1)[-1]
    left += ["\\pend{" + m.split("}", 1)[0] + "}" for m in body.split("\\pend{")[1:]]
    if left:
        sys.exit(f"REFUSING TO PUBLISH: pending placeholders remain in the TeX: {left} -- fold the lane in, rebuild, re-audit")
    print("pending gate passed: no placeholder left")


def audit_gate():
    """Refuse to publish unless the paper's audit passes (exit 0) on the PDF that would be uploaded."""
    r = subprocess.run([sys.executable, "-I", AUDIT], capture_output=True, text=True, cwd=os.path.dirname(AUDIT))
    lines = r.stdout.strip().splitlines()
    last = lines[-1] if lines else "(no output)"
    if r.returncode != 0:
        sys.exit(f"REFUSING TO PUBLISH: {os.path.basename(AUDIT)} exited {r.returncode} -- {last}")
    for mode in ("--mutate", "--mutate-tex", "--mutate-tdk1", "--mutate-mse1", "--mutate-krr1", "--mutate-tex11", "--mutate-v12", "--mutate-tex12"):
        rm = subprocess.run([sys.executable, "-I", AUDIT, mode], capture_output=True, text=True, cwd=os.path.dirname(AUDIT))
        ml = (rm.stdout.strip().splitlines() or ["(no output)"])[-1]
        if rm.returncode != 0 or not ml.endswith("BITES"):
            sys.exit(f"REFUSING TO PUBLISH: {os.path.basename(AUDIT)} {mode} does not bite -- {ml}")
        print(f"audit gate: {mode} {ml}")
    print(f"audit gate passed: {last}")

def pdf_gate():
    """Refuse unless the PDF is newer than the TeX and its text carries the note's numbers."""
    if os.path.getmtime(PDF) < os.path.getmtime(TEX):
        sys.exit("REFUSING TO PUBLISH: PDF older than TeX -- rebuild")
    t = subprocess.run(["pdftotext", PDF, "-"], capture_output=True, text=True).stdout
    need = ["version 1.2", "29 November 2026", "Lanes added in version 1.2", "Closure statement", "10.5281/zenodo.24517095", "Changes from version 1.1",
            "NO OUTLET IN THE ACTION AS WRITTEN", "NO CARRIER IN THE CLASS", "NO CONSTRUCT", "CONSTRUCTED (CANDIDATE)", "WINDOW (CANDIDATE)",
            "member sense", "not a theorem about every term that could be written", "not a complete relativistic theory", "PROVISIONAL",
            "2.80-21.46", "2.22-16.98", "1.22e-6", "1.35e-6", "533-1621", "576-1756", "5.653-128.6", "10.62-241.5", "0.0087-0.0353",
            "3.5092e8", "329-360", "414-449", "0.9901-0.9955", "76.21-217.2", "0.13-0.90", "0.12-0.76", "184-519", "202-572", "308.6",
            "102.9", "0.64-0.83", "0.61-0.82", "11.6 / 11.4", "1.53 / 1.39", "88 of 88", "FLH1.lean", "OUT1.lean", "CKC1.lean", "TCM1.lean",
            "AEK1.lean", "JCL1.lean", "not frozen in advance",
            "A No-Go for the Counted-Once Halo of a Conserved Cold Field", "version 1.1", "10.5281/zenodo.24465082",
            "10.5281/zenodo.24504173", "Lanes added in version 1.1", "FAILS COSMOLOGY", "FAILS AT THE SUPPLY WALL", "UNHEALTHY",
            "DOES NOT BALANCE", "STILL FAILS", "0.13-0.24", "0.12-0.23", "0.26-0.49", "0.25-0.46", "1.65-3.17", "1.74-3.33",
            "6.5-7.0", "6.4-6.9", "+0.16 to +0.18", "0.95-1.33", "0.20-0.49", "not a verdict", "says nothing about LCDM in general",
            "POST HOC", "Changes from version 1.0",
            "9.3603", "1.1312", "FITTED; not theory closed", "never a particle", "never pooled", "Adopts nothing",
            "Newtonian order", "single-stream", "post hoc", "certifies the logic only", "What a working theory must drop",
            "59.49", "59.50", "84.1", "92.4", "83.6-231.8", "91.9-254.9", "216-723", "249-833", "+3.92", "+3.88", "+24.62",
            "+24.58", "+1.80", "+1.76", "0.263 / 0.310", "3.5e8", "3.9e8", "1.320-1.485", "1.361-1.526", "0.41-0.79",
            "0.39-0.75", "9.9e-3", "8.0e-3", "1.727", "NOT EVALUABLE", "NO VERDICT", "not droppable"]
    t = " ".join(t.split()).replace("\ufb01", "fi").replace("\ufb02", "fl")   # undo the PDF's fi / fl ligatures
    import re
    t = re.sub(r"(?<=\d)- (?=\d)", "-", t)                                     # v1.2: a range broken after its hyphen at a line end
    miss = [m for m in need if m not in t]
    if miss:
        sys.exit(f"REFUSING TO PUBLISH: PDF text lacks {miss}")
    print("pdf gate passed: newer than the TeX, carries the note's numbers")

def meta_gate():
    """Refuse unless the metadata is version 1.2 and every number of the description's version 1.2 block is in the PDF text."""
    import re
    md = json.load(open(META)); m = md.get("metadata", md)
    if m.get("version") != "1.2" or m.get("publication_date") != "2026-11-29" or "deposited" in md:
        sys.exit("REFUSING TO PUBLISH: metadata is not an unpublished version 1.2 dated 2026-11-29")
    d = m["description"]
    a, b = d.index("<p><strong>Version 1.2 (2026-11-29)</strong>"), d.index("<p><strong>What a working theory must drop</strong>")
    blk = re.sub(r"<[^>]+>", " ", d[a:b])
    t = subprocess.run(["pdftotext", PDF, "-"], capture_output=True, text=True).stdout
    t = " ".join(t.split()).replace("\ufb01", "fi").replace("\ufb02", "fl")
    t = re.sub(r"(?<=\d)- (?=\d)", "-", t)
    toks = sorted(set(re.findall(r"\d+(?:\.\d+)?(?:e-?\d+)?(?:-\d+(?:\.\d+)?)?", blk)))
    skip = {"1.2", "2026-11", "29", "28", "1.1", "2"}          # the version, the dates, and the exponent of A^2
    miss = [k for k in toks if k not in skip and not re.search(r"(?<![\d.])" + re.escape(k) + r"(?!\d)", t)]
    if miss:
        sys.exit(f"REFUSING TO PUBLISH: numbers of the description's version 1.2 block not in the PDF text: {miss}")
    for w in ("EMPTY", "NO OUTLET IN THE ACTION AS WRITTEN", "NO CARRIER IN THE CLASS", "NO CONSTRUCT", "member sense", "PROVISIONAL",
              "not a complete relativistic theory", "10.5281/zenodo.24517095"):
        if w not in d:
            sys.exit(f"REFUSING TO PUBLISH: description lacks {w!r}")
    print(f"metadata gate passed: version 1.2, dated 2026-11-29, {len(toks) - len(skip & set(toks))} numbers of the version 1.2 block found in the PDF text")


def token():
    for line in open(ENV):
        if line.startswith("ZENODO_ACCESS_TOKEN="):
            return line.split("=", 1)[1].strip().strip('"').strip("'")
    sys.exit("ERROR: ZENODO_ACCESS_TOKEN not found in .env")

def _parse(body):
    """Zenodo returns HTML on 5xx/gateway errors -- never let that raise."""
    try:
        return json.loads(body or "{}")
    except json.JSONDecodeError:
        return {"_nonjson": body[:200]}

def req(method, url, tok, data=None, ctype="application/json", raw=None, tries=4):
    headers = {"Authorization": f"Bearer {tok}"}
    if data is not None:
        body = json.dumps(data).encode(); headers["Content-Type"] = "application/json"
    elif raw is not None:
        body = raw; headers["Content-Type"] = ctype
    else:
        body = None
    for attempt in range(tries):
        r = urllib.request.Request(url, data=body, headers=headers, method=method)
        try:
            with urllib.request.urlopen(r, timeout=180) as resp:
                return resp.status, _parse(resp.read().decode())
        except urllib.error.HTTPError as e:
            st, payload = e.code, _parse(e.read().decode())
        except Exception as e:            # socket timeout / reset
            st, payload = 599, {"_exc": repr(e)[:200]}
        # retry only on transient server-side failures; never on 4xx
        if st < 500 or attempt == tries - 1:
            return st, payload
        wait = 5 * (attempt + 1)
        print(f"  transient [{st}] on {method} -- retrying in {wait}s")
        time.sleep(wait)

def main():
    pending_gate()                         # never deposit a draft with an unfolded lane
    supplement_gate()                      # never deposit a supplement that is not the manifest's
    audit_gate()                           # never contact Zenodo unless the audit exits 0
    pdf_gate()
    meta_gate()
    if "--check" in sys.argv:
        print("--check: gates passed; Zenodo not contacted, token not read")
        return
    tok = token()
    meta = json.load(open(META))
    meta = meta.get("metadata", meta)      # the .zenodo.json files wrap the fields in a top-level 'metadata' key

    # 1) a new version of a published record (version 1.2: --newversion 24517095), or reuse a DRAFT id
    #    (copied from elm_zenodo_publish.py, closure_2026_11_23/deposit_v1_3)
    if "--newversion" in sys.argv:
        rec = sys.argv[sys.argv.index("--newversion") + 1]
        if rec != "24517095":
            sys.exit(f"REFUSING: version 1.2 is a new version of 24517095, not of {rec}")
        st, nv = req("POST", f"{BASE}/deposit/depositions/{rec}/actions/newversion", tok, tries=1)
        if st not in (200, 201):
            sys.exit(f"newversion failed [{st}]: {nv}")
        draft_url = nv["links"]["latest_draft"]
        st, dep = req("GET", draft_url, tok, tries=6)
        if st != 200:
            sys.exit(f"cannot fetch new-version draft [{st}]: {dep}")
        print(f"new-version draft {dep['id']} of record {rec} -- rerun with this id if anything below fails")
        for f in dep.get("files", []):   # the inherited previous-version files
            dst, _ = req("DELETE", f"{BASE}/deposit/depositions/{dep['id']}/files/{f['id']}", tok, tries=4)
            print(f"  removed inherited file {f.get('filename')!r} [{dst}]")
        st, dep = req("GET", f"{BASE}/deposit/depositions/{dep['id']}", tok, tries=6)
        if st != 200 or dep.get("files"):
            sys.exit(f"inherited files remain ({[f.get('filename') for f in dep.get('files', [])]}) -- refusing to continue")
    elif len(sys.argv) > 1 and not sys.argv[1].startswith("--"):
        st, dep = req("GET", f"{BASE}/deposit/depositions/{sys.argv[1]}", tok)
        if st != 200:
            sys.exit(f"reuse fetch failed [{st}]: {dep}")
        if dep.get("submitted"):
            sys.exit(f"deposition {sys.argv[1]} is already published -- refusing to touch it")
        print(f"reusing draft deposition {sys.argv[1]}")
    else:
        sys.exit("REFUSING: version 1.2 is a new version of 24517095 -- use --newversion 24517095 (or a DRAFT_ID to resume)")
    dep_id = dep["id"]; bucket = dep["links"]["bucket"]
    print(f"deposition id = {dep_id}")

    # 2) upload the PDF and the supplement into the bucket.
    # Zenodo can 504 on the PUT and still have stored the object, so never trust
    # the PUT status -- confirm from the server's own file list, by size.
    def landed(fn, want):
        st, d = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok)
        if st != 200:
            return None
        for f in d.get("files", []):
            if f.get("filename") == fn and f.get("filesize") == want:
                return True
        return False

    for path in FILES:
        fn = os.path.basename(path)
        blob = open(path, "rb").read()
        want = len(blob)
        for attempt in range(1, 9):
            if landed(fn, want):
                print(f"confirmed on server: {fn} ({want} bytes)")
                break
            st, up = req("PUT", f"{bucket}/{fn}", tok, raw=blob,
                         ctype="application/octet-stream", tries=1)
            if landed(fn, want):
                print(f"uploaded {fn} ({want} bytes) [PUT returned {st}]")
                break
            # Zenodo reports a broken file-transfer backend as HTTP 400 with
            # "The file upload transfer failed, please try again." -- a RETRYABLE
            # server-side fault wearing a 4xx code. Log the message, not just the status.
            msg = up.get("message") or up.get("_nonjson") or up.get("_exc") or ""
            wait = min(20 * attempt, 90)
            print(f"  upload attempt {attempt} of {fn} not confirmed (PUT {st}: {msg[:80]}) -- retrying in {wait}s")
            time.sleep(wait)
        else:
            sys.exit(f"upload of {fn} never confirmed after 8 attempts -- Zenodo degraded, rerun later "
                     f"with: python {os.path.basename(__file__)} {dep_id}")

    # 2b) refuse to publish a contaminated record. A 504 on an upload can still store
    # the object, so diagnostic probes may have landed invisibly. Delete anything
    # that is not the paper before this goes live.
    st, d = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
    if st != 200:
        sys.exit(f"cannot verify file list before publish [{st}] -- refusing to publish blind")
    expected = sorted(os.path.basename(p) for p in FILES)
    strays = [f for f in d.get("files", []) if f.get("filename") not in expected]
    for s in strays:
        sid = s.get("id")
        dst, _ = req("DELETE", f"{BASE}/deposit/depositions/{dep_id}/files/{sid}", tok, tries=4)
        print(f"  removed stray file {s.get('filename')!r} [{dst}]")
    if strays:
        st, d = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        names = [f.get("filename") for f in d.get("files", [])]
        if st != 200 or sorted(names) != expected:
            sys.exit(f"stray files remain ({names}) -- refusing to publish")
    print(f"file list clean: {[f.get('filename') for f in d.get('files', [])]}")

    # 3) attach metadata (idempotent -- safe to retry)
    st, md = req("PUT", f"{BASE}/deposit/depositions/{dep_id}", tok, data={"metadata": meta}, tries=6)
    if st not in (200, 201):
        sys.exit(f"metadata failed [{st}]: {md}")
    print("metadata attached")

    # 4) publish. IRREVERSIBLE, so it is never auto-retried: a 504 here may mean the
    # record went live without us seeing the response. Verify state, then decide.
    st, pub = req("POST", f"{BASE}/deposit/depositions/{dep_id}/actions/publish", tok, tries=1)
    if st not in (200, 202):
        print(f"publish returned [{st}] -- verifying whether it went live anyway")
        vst, vd = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        if vst == 200 and vd.get("submitted"):
            pub = vd
            print("  it DID publish; the gateway just dropped the response")
        else:
            sys.exit(f"NOT published (state={vd.get('state')!r}). File is uploaded; rerun with: "
                     f"python {os.path.basename(__file__)} {dep_id}")
    doi = pub.get("doi") or pub.get("metadata", {}).get("doi", "?")
    url = pub.get("links", {}).get("record_html") or pub.get("links", {}).get("latest_html", "?")
    print(f"PUBLISHED  DOI = {doi}  URL = {url}")
    print(f"deposition id = {dep_id}; record this DOI in the .zenodo.json 'deposited' block")

if __name__ == "__main__":
    main()
