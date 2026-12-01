#!/usr/bin/env python3
"""kappa-branch closure KIT v1.2 (2026-12-01, folder closure_2026_11_30/deposit_kappa_branch_closure_v1_2).
Publish version 1.2 of "The kappa = 1/2 Branch, Closed as a Boundary" to Zenodo (production) as a NEW VERSION under
concept 10.5281/zenodo.24697558, made from the latest published version, record 24717012 (v1.1): the note's PDF and the
supplement zip. Copied from the v1.1 kit's publish script with file names, the record id and the PDF gate's strings
changed. Published on the owner's word of 2026-12-01 (v1.2 adding PID1, QLR1 and ELM1, approved via the coordinator).
Gates (all before the token is read): no pending marker; zip equals its manifest and every file equals the working tree;
kbc_note_audit.py exits 0 and its --mutate and --mutate-tex modes bite; the PDF is newer than the TeX and its text
carries the note's numbers and caveats.
Reads ZENODO_ACCESS_TOKEN from the workspace .env above the repository -- NEVER printed.
Usage: python3 -I -B kbc_zenodo_publish.py --check | --newversion 24717012 | DRAFT_ID (resume that draft)
kappa = 1/2 and 5.41 FITTED; footings never pooled; the theory is not closed (this closes the kappa branch only).
Nothing here says the data favour the framework.
"""
import json, os, subprocess, sys, time, urllib.request, urllib.error

ENV = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".env")   # the same workspace .env
PDF = os.path.join(os.path.dirname(os.path.abspath(__file__)), "KBC_kappa_branch_closure_2026_v1_2.pdf")
META = os.path.join(os.path.dirname(os.path.abspath(__file__)), "KBC_kappa_branch_closure_2026_v1_2.zenodo.json")
if "--meta" in sys.argv:
    META = sys.argv[sys.argv.index("--meta") + 1]
BASE = "https://zenodo.org/api"
AUDIT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "kbc_note_audit.py")
TEX = os.path.join(os.path.dirname(os.path.abspath(__file__)), "KBC_kappa_branch_closure_2026_v1_2.tex")
SUPP = os.path.join(os.path.dirname(os.path.abspath(__file__)), "KBC_kappa_branch_closure_supplement_2026_v1_2.zip")
MAN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "KBC_kappa_branch_closure_supplement_manifest_v1_2.json")
FILES = [PDF, SUPP]


def supplement_gate():
    """Refuse to publish unless the supplement zip is the one the manifest describes."""
    import hashlib, zipfile
    if not (os.path.exists(SUPP) and os.path.exists(MAN)):
        sys.exit("REFUSING TO PUBLISH: supplement zip or manifest missing -- run kbc_build_supplement.py")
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
    for mode in ("--mutate", "--mutate-tex"):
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
    need = ["Closed as a Boundary", "version 1.2", "10.5281/zenodo.24697559", "10.5281/zenodo.24717012",
            "PREMISE A NOT REACHABLE", "LOOPS DECOUPLE", "PI-ODD", "ELIMINATED ON PROVEN PREMISES", "0.326", "0.564", "K853", "NO RHO-SOURCED HORIZON",
            "PREMISE EQUIVALENCE: TRUE", "0.345", "7.52", "K850", "10.5281/zenodo.24670247", "10.5281/zenodo.24651726",
            "10.5281/zenodo.24667558", "10.5281/zenodo.24667539", "9.3603", "1.1312", "NOT DERIVED", "NOT closed",
            "Rule 6 stays ADOPTED", "never a particle", "never pooled", "Adopts nothing", "CLOSURE OVER THE GRAMMAR",
            "D = 4 FORCED", "MENU AT D = 4", "2562", "2212", "511", "315.827", "18.493", "11024", "0.461", "0.482",
            "DEAD AT T0", "3.145", "2.602", "K848", "K849", "Lean 4.34.0-rc2"]
    t = " ".join(t.split()).replace("\ufb03", "ffi").replace("\ufb04", "ffl").replace("\ufb00", "ff").replace("\ufb01", "fi").replace("\ufb02", "fl")   # undo the PDF's fi / fl ligatures
    miss = [m for m in need if m not in t]
    if miss:
        sys.exit(f"REFUSING TO PUBLISH: PDF text lacks {miss}")
    print("pdf gate passed: newer than the TeX, carries the note's numbers")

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
    if "--check" not in sys.argv and "--newversion" not in sys.argv and not (len(sys.argv) > 1 and sys.argv[1].isdigit()):
        sys.exit("REFUSING: this kit makes a NEW VERSION from 24717012 only; pass --newversion 24717012 (or a draft id)")
    pending_gate()                         # never deposit a draft with an unfolded lane
    supplement_gate()                      # never deposit a supplement that is not the manifest's
    audit_gate()                           # never contact Zenodo unless the audit exits 0
    pdf_gate()
    if "--check" in sys.argv:
        print("--check: gates passed; Zenodo not contacted, token not read")
        return
    tok = token()
    meta = json.load(open(META))
    meta = meta.get("metadata", meta)      # the .zenodo.json files wrap the fields in a top-level 'metadata' key

    # 1) a new version of the published v1.1 record, or reuse this kit's own DRAFT id
    if "--newversion" in sys.argv:
        rec = sys.argv[sys.argv.index("--newversion") + 1]
        if rec != "24717012":
            sys.exit(f"REFUSING: --newversion {rec} is not this note's latest record 24717012 (v1.1)")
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
    else:
        st, dep = req("GET", f"{BASE}/deposit/depositions/{sys.argv[1]}", tok)
        if st != 200:
            sys.exit(f"reuse fetch failed [{st}]: {dep}")
        if dep.get("submitted"):
            sys.exit(f"deposition {sys.argv[1]} is already published -- refusing to touch it")
        print(f"reusing draft deposition {sys.argv[1]}")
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
