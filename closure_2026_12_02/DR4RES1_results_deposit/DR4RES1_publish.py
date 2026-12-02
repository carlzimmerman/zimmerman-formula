#!/usr/bin/env python3
"""DR4RES1: publish the Gaia DR4 results to Zenodo. With --early-note: version 1 of the results record, the early note of decision
2026-12-02j (PDF only), and early_note/DR4RES1_record_v1.json is written. Without it: the full results, published as a NEW VERSION of
that record (POST .../actions/newversion on the id in DR4RES1_record_v1.json; the early-note PDF is kept and its md5 checked; refused
if that file is missing unless --no-early-note-record). Early-note interlock: --early-note --owner-permission-recorded
prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02j_DR4_EARLY_NOTE_DEPOSIT.md --final-confirmed-by-release-session "<text>"
--fit-lines-reproduced-sha256 <64 hex>; the hash must equal the release folder's pipeline_dr4_fitlines.out and the one the early note
was built from. Full results (below, as before): (the PDF and the archive zip), citing the
pre-data registrations. Run ONCE, by a person, only when the results are final.

HARD INTERLOCK (checked before anything else, even before --help or --check): the script exits at once (code 2)
unless it is called with BOTH
    --owner-permission-recorded prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02f_DR4_RESULTS_DEPOSIT.md
    --final-confirmed-by-release-session "<the release-day session's words that the results are final>"

  python3 -B DR4RES1_publish.py <interlock> --check      gates only; no network; the token is not read
  python3 -B DR4RES1_publish.py <interlock> --publish    gates, then a new Zenodo record; reads the token, never prints it
  python3 -B DR4RES1_publish.py <interlock> --publish --resume DRAFT_ID

Gates, in order (any failure refuses; Zenodo is not contacted): DR4RES1_build.out ends "BUILD: FINAL"; the manifest
says FINAL with nothing missing; DR4RES1_audit.out ends "AUDIT: PASS" and a fresh run of DR4RES1_audit.py --final
exits 0; the zip is the manifest's; every archive member equals its committed copy at HEAD; the PDF is the manifest's;
no home path in the PDF, the metadata or the manifest; the metadata title carries no PARTIAL mark.
Publish, in order: create the deposition; upload the PDF and the zip, each confirmed from the server's own file list by
md5 and size; read back the draft's file list (exactly these two files, every checksum equal); set the metadata;
publish; read back the published record and compare every file's checksum again; print the DOI.
The token mechanism is the earlier deposits': the HTTP helpers and token() are imported read-only from
closure_2026_11_15/DR4REC1_gaia_dr4_predata_record/DR4REC1_zenodo_publish.py (it reads the workspace file above the
repository; the value is never printed). Keep the output: python3 -B ... | tee publish_<date>.out
kappa = 1/2 FITTED; footings never pooled; a Newton-side result is "survives", never "confirmed".
"""
import os, re, sys

PERMISSION = "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02f_DR4_RESULTS_DEPOSIT.md"
PERM_WORDS = "you have my permission"
PERMISSION_EARLY = "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02j_DR4_EARLY_NOTE_DEPOSIT.md"
PERM_WORDS_EARLY = "Yes, deposit it"
EARLY = "--early-note" in sys.argv


def interlock(argv):
    def vals(flag):
        out = []
        for i, x in enumerate(argv):
            if x == flag:
                out.append(argv[i + 1] if i + 1 < len(argv) and not argv[i + 1].startswith("--") else "")
        return out
    perms, confs = vals("--owner-permission-recorded"), vals("--final-confirmed-by-release-session")
    here = os.path.dirname(os.path.abspath(__file__))
    root = os.path.abspath(os.path.join(here, "..", ".."))
    need, words = (PERMISSION_EARLY, PERM_WORDS_EARLY) if EARLY else (PERMISSION, PERM_WORDS)
    why = None
    if not perms or not confs:
        why = "both --owner-permission-recorded and --final-confirmed-by-release-session are required"
    elif need not in perms or any(p not in (PERMISSION, PERMISSION_EARLY) for p in perms):
        why = f"--owner-permission-recorded must name {need} exactly" + (" (the early note's own permission)" if EARLY else "")
    elif not os.path.isfile(os.path.join(root, need)) or words not in " ".join(open(os.path.join(root, need), encoding="utf-8").read().split()):
        why = "the permission file is missing or does not hold the owner's recorded words"
    elif len(confs[0].strip()) < 20:
        why = "--final-confirmed-by-release-session needs the release-day session's own words" + (" that the primary fit is final" if EARLY else " that the results are final")
    elif EARLY:
        h = vals("--fit-lines-reproduced-sha256")
        if not h or not re.fullmatch(r"[0-9a-f]{64}", h[0]):
            why = "--fit-lines-reproduced-sha256 <64 hex> (the sha256 of the independent re-run's fit lines) is required for the early note"
    if why:
        print("REFUSED (interlock): " + why + ". Nothing was read, built or sent.")
        sys.exit(2)
    return confs[0].strip()


CONFIRMATION = interlock(sys.argv)      # nothing below runs without the interlock

import hashlib, importlib.util, io, json, subprocess, zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
MAN = os.path.join(HERE, "DR4RES1_archive_manifest.json")
META = os.path.join(HERE, "DR4RES1.zenodo.json")
BUILD_OUT = os.path.join(HERE, "DR4RES1_build.out")
AUDIT_OUT = os.path.join(HERE, "DR4RES1_audit.out")
AUDIT = os.path.join(HERE, "DR4RES1_audit.py")
HELP = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record")   # HTTP helpers and token() only


def refuse(msg):
    sys.exit("REFUSED: " + msg + " -- Zenodo not contacted, token not read")


def last_line(path):
    if not os.path.isfile(path):
        return ""
    lines = [l for l in open(path, encoding="utf-8").read().splitlines() if l.strip()]
    return lines[-1] if lines else ""


def git_show(rel):
    return subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{rel}"], capture_output=True).stdout


def gates():
    if last_line(BUILD_OUT) != "BUILD: FINAL":
        refuse(f"the build is not FINAL (DR4RES1_build.out ends {last_line(BUILD_OUT)!r})")
    man = json.load(open(MAN))
    if man.get("status") != "FINAL" or man.get("missing"):
        refuse(f"the manifest says {man.get('status')} with {len(man.get('missing') or [])} required files missing")
    if not last_line(AUDIT_OUT).startswith("AUDIT: PASS"):
        refuse(f"DR4RES1_audit.out does not end with AUDIT: PASS ({last_line(AUDIT_OUT)!r})")
    r = subprocess.run([sys.executable, "-I", "-B", AUDIT, "--final"], cwd=ROOT, capture_output=True, text=True)
    if r.returncode != 0 or not r.stdout.strip().splitlines()[-1].startswith("AUDIT: PASS"):
        refuse("a fresh DR4RES1_audit.py --final does not pass: " + (r.stdout.strip().splitlines() or ["(no output)"])[-1])
    print("audit gate: " + r.stdout.strip().splitlines()[-1])
    zp = os.path.join(HERE, man["zip"])
    zb = open(zp, "rb").read()
    if hashlib.sha256(zb).hexdigest() != man["sha256"]:
        refuse("the zip is not the manifest's")
    z = zipfile.ZipFile(io.BytesIO(zb))
    for row in man["files"]:
        blob = z.read(row["path"])
        if hashlib.sha256(blob).hexdigest() != row["sha256"] or blob != git_show(row["path"]):
            refuse(f"{row['path']} is not the committed copy at HEAD; commit it, rebuild, re-audit")
    pdf = os.path.join(HERE, man["pdf"])
    if hashlib.sha256(open(pdf, "rb").read()).hexdigest() != man["pdf_sha256"]:
        refuse("the PDF is not the manifest's")
    for p in (pdf, META, MAN):
        if b"/Users/" in open(p, "rb").read() or os.path.expanduser("~").encode() in open(p, "rb").read():
            refuse(f"{os.path.basename(p)} holds a home path")
    meta = json.load(open(META))["metadata"]
    if "PARTIAL" in meta["title"]:
        refuse("the metadata title carries the PARTIAL mark")
    print(f"archive gate: {man['count']} files, every one equal to the committed copy at HEAD; PDF and metadata checked")
    return man, meta, pdf, zp


EARLY_DIR = os.path.join(HERE, "early_note")
RECORD_V1 = os.path.join(EARLY_DIR, "DR4RES1_record_v1.json")


def helpers():
    spec = importlib.util.spec_from_file_location("dr4rec1pub", os.path.join(HELP, "DR4REC1_zenodo_publish.py"))
    P = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(P)
    return P


def early_gates():
    """The early note (decision 2026-12-02j): built from the release folder, audited, fit lines reproduced, committed."""
    bo = os.path.join(EARLY_DIR, "DR4RES1_early_build.out")
    if last_line(bo) != "EARLY NOTE BUILD: EARLY NOTE BUILT":
        refuse(f"the early note is not built from the release folder (DR4RES1_early_build.out ends {last_line(bo)!r})")
    man = json.load(open(os.path.join(EARLY_DIR, "DR4RES1_early_manifest.json")))
    if man.get("rehearsal") or "REHEARSAL" in man.get("status", "") or man.get("status") != "EARLY NOTE BUILT":
        refuse("the early note is a rehearsal or not built")
    if not last_line(os.path.join(EARLY_DIR, "DR4RES1_early_audit.out")).startswith("EARLY AUDIT: PASS"):
        refuse("early_note/DR4RES1_early_audit.out does not end with EARLY AUDIT: PASS")
    r = subprocess.run([sys.executable, "-I", "-B", AUDIT, "--early-note"], cwd=ROOT, capture_output=True, text=True)
    if r.returncode != 0:
        refuse("a fresh early-note audit does not pass: " + (r.stdout.strip().splitlines() or ["(no output)"])[-1])
    print("early audit gate: " + r.stdout.strip().splitlines()[-1])
    fl = os.path.join(ROOT, man["fitlines"])
    have = hashlib.sha256(open(fl, "rb").read()).hexdigest()
    want = sys.argv[sys.argv.index("--fit-lines-reproduced-sha256") + 1]
    if have != man["fitlines_sha256"]:
        refuse("the release folder's fit lines changed since the early note was built; rebuild and re-audit")
    if have != want:
        refuse(f"the independent re-run's fit lines (sha256 {want[:16]}...) differ from the release folder's ({have[:16]}...)")
    print(f"fit-lines gate: the independent re-run's sha256 equals the release folder's fit lines ({have[:16]}...)")
    pdf = os.path.join(EARLY_DIR, man["pdf"])
    if hashlib.sha256(open(pdf, "rb").read()).hexdigest() != man["pdf_sha256"]:
        refuse("the early-note PDF is not the manifest's")
    for rel in (man["fitlines"], os.path.relpath(pdf, ROOT), os.path.relpath(os.path.join(EARLY_DIR, "DR4RES1_early_note.tex"), ROOT)):
        if open(os.path.join(ROOT, rel), "rb").read() != git_show(rel):
            refuse(f"{rel} is not the committed copy at HEAD; commit it first")
    meta = json.load(open(os.path.join(EARLY_DIR, "DR4RES1.zenodo.json")))["metadata"]
    for p in (pdf, os.path.join(EARLY_DIR, "DR4RES1.zenodo.json")):
        if b"/Users/" in open(p, "rb").read() or os.path.expanduser("~").encode() in open(p, "rb").read():
            refuse(f"{os.path.basename(p)} holds a home path")
    if "REHEARSAL" in meta["title"] or not meta["version"].startswith("1.0"):
        refuse("the early-note metadata is a rehearsal's or not version 1.0")
    if os.path.exists(RECORD_V1):
        refuse("early_note/DR4RES1_record_v1.json exists: version 1 of the results record was already published")
    print("early-note gates passed: release-folder build, audit, reproduced fit lines, committed files, metadata")
    return meta, pdf


def early_publish(meta, pdf):
    P = helpers()
    req, BASE = P.req, P.BASE
    tok = P.token()                                   # read where the owner keeps it; never printed
    fn = os.path.basename(pdf)
    local = {fn: (hashlib.md5(open(pdf, "rb").read()).hexdigest(), os.path.getsize(pdf))}
    if "--resume" in sys.argv:
        dep_id = sys.argv[sys.argv.index("--resume") + 1]
        st, dep = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
    else:
        st, dep = req("POST", f"{BASE}/deposit/depositions", tok, data={})
        if st not in (200, 201):
            sys.exit(f"create failed [{st}]")
        dep_id = dep["id"]
    print(f"draft {dep_id} (version 1 of the results record); rerun with --resume {dep_id} if anything below fails")

    def server_files():
        st, d = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        return {f["filename"]: (f.get("checksum", "").replace("md5:", ""), f.get("filesize")) for f in d.get("files", [])} if st == 200 else {}
    if server_files().get(fn) != local[fn]:
        st, _ = req("PUT", f"{dep['links']['bucket']}/{fn}", tok, raw=open(pdf, "rb").read(), ctype="application/octet-stream", tries=1)
        if server_files().get(fn) != local[fn]:
            sys.exit(f"upload of {fn} not confirmed (PUT {st}); rerun with --resume {dep_id}")
    if server_files() != local:
        sys.exit(f"draft files {server_files()} are not exactly {local} -- refusing to publish")
    print(f"read back (draft): {fn} md5 {local[fn][0]}, {local[fn][1]} bytes, equal")
    st, md = req("PUT", f"{BASE}/deposit/depositions/{dep_id}", tok, data={"metadata": meta}, tries=6)
    if st not in (200, 201):
        sys.exit(f"metadata failed [{st}]; rerun with --resume {dep_id}")
    st, pub = req("POST", f"{BASE}/deposit/depositions/{dep_id}/actions/publish", tok, tries=1)
    if st not in (200, 202):
        vst, vd = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        if vst == 200 and vd.get("submitted"):
            pub = vd
        else:
            sys.exit(f"NOT published [{st}]; rerun with --resume {dep_id}")
    after = server_files()
    print("read back (published): " + ("equal" if after == local else f"DIFFERS {after} -- tell the owner"))
    doi = pub.get("doi") or pub.get("metadata", {}).get("doi")
    json.dump(dict(record="DR4RES1 results record, version 1 (early note, decision 2026-12-02j)", deposition_id=int(dep_id), doi=doi,
                   concept_recid=pub.get("conceptrecid"), concept_doi=pub.get("conceptdoi"),
                   files=[dict(name=fn, md5=local[fn][0], bytes=local[fn][1])],
                   release_session_confirmation=CONFIRMATION), open(RECORD_V1, "w"), indent=1)
    print(f"PUBLISHED  DOI = {doi}  deposition {dep_id}; wrote early_note/DR4RES1_record_v1.json (the full results publish as its new version)")


def publish(man, meta, pdf, zp):
    P = helpers()
    req, BASE = P.req, P.BASE
    tok = P.token()                                   # read where the owner keeps it; never printed
    files = [pdf, zp]
    local = {os.path.basename(p): (hashlib.md5(open(p, "rb").read()).hexdigest(), os.path.getsize(p)) for p in files}
    inherited = {}
    if os.path.exists(RECORD_V1):                     # new version of the record the early note created (as DR4OC1 v1.1 / v1.2, GS4P1 v1.x)
        v1 = json.load(open(RECORD_V1))
        inherited = {f["name"]: (f["md5"], f["bytes"]) for f in v1["files"]}
    elif "--no-early-note-record" not in sys.argv:
        sys.exit("REFUSED: early_note/DR4RES1_record_v1.json is missing; the full results publish as a new version of the early note's record "
                 "(pass --no-early-note-record only if the owner decides on a separate record)")
    if "--resume" in sys.argv:
        dep_id = sys.argv[sys.argv.index("--resume") + 1]
        st, dep = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        if st != 200:
            sys.exit(f"cannot fetch draft {dep_id} [{st}]")
    elif inherited:
        st, nv = req("POST", f"{BASE}/deposit/depositions/{v1['deposition_id']}/actions/newversion", tok, tries=1)
        if st not in (200, 201):
            sys.exit(f"newversion failed [{st}]")
        st, dep = req("GET", nv["links"]["latest_draft"], tok, tries=6)
        if st != 200:
            sys.exit(f"cannot fetch the new-version draft [{st}]")
        dep_id = dep["id"]
    else:
        st, dep = req("POST", f"{BASE}/deposit/depositions", tok, data={})
        if st not in (200, 201):
            sys.exit(f"create failed [{st}]")
        dep_id = dep["id"]
    print(f"draft {dep_id}" + (f" (new version of {v1['deposition_id']})" if inherited else "") + f"; rerun with --resume {dep_id} if anything below fails")
    bucket = dep["links"]["bucket"]

    def server_files():
        st, d = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        return {f["filename"]: (f.get("checksum", "").replace("md5:", ""), f.get("filesize")) for f in d.get("files", [])} if st == 200 else {}
    for p in files:
        fn = os.path.basename(p)
        if server_files().get(fn) == local[fn]:
            print(f"already on server: {fn}")
            continue
        st, _ = req("PUT", f"{bucket}/{fn}", tok, raw=open(p, "rb").read(), ctype="application/octet-stream", tries=1)
        if server_files().get(fn) != local[fn]:
            sys.exit(f"upload of {fn} not confirmed (PUT {st}); rerun with --resume {dep_id}")
        print(f"uploaded {fn} ({local[fn][1]} bytes, md5 {local[fn][0]})")
    got = server_files()
    for k, v in inherited.items():
        if got.get(k) != v:
            sys.exit(f"inherited early-note file {k} missing or not its deposited md5 -- refusing")
    local = dict(local, **inherited)
    if got != local:
        sys.exit(f"draft file list {sorted(got)} is not exactly {sorted(local)} with equal checksums -- refusing to publish")
    print("read back (draft): " + "; ".join(f"{k} md5 {v[0]} {v[1]} bytes, equal" for k, v in sorted(got.items())))
    st, md = req("PUT", f"{BASE}/deposit/depositions/{dep_id}", tok, data={"metadata": meta}, tries=6)
    if st not in (200, 201):
        sys.exit(f"metadata failed [{st}]; rerun with --resume {dep_id}")
    st, pub = req("POST", f"{BASE}/deposit/depositions/{dep_id}/actions/publish", tok, tries=1)
    if st not in (200, 202):
        vst, vd = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        if vst == 200 and vd.get("submitted"):
            pub = vd
        else:
            sys.exit(f"NOT published [{st}]; rerun with --resume {dep_id}")
    after = server_files()
    if after != local:
        print(f"WARNING: the published record's files {after} differ from the local copies {local}; tell the owner")
    else:
        print("read back (published): every file's md5 and size equal to the local copy")
    print(f"PUBLISHED  DOI = {pub.get('doi') or pub.get('metadata', {}).get('doi')}  deposition {dep_id}")
    print(f"release-session confirmation recorded with this run: {CONFIRMATION!r}")


if __name__ == "__main__":
    if not ("--check" in sys.argv or "--publish" in sys.argv):
        print("nothing to do: give --check or --publish (after the interlock)")
        sys.exit(2)
    if EARLY:
        em = early_gates()
        if "--publish" in sys.argv:
            early_publish(*em)
        else:
            print("--check: early-note gates passed; Zenodo not contacted, token not read")
        sys.exit(0)
    m = gates()
    if "--publish" in sys.argv:
        publish(*m)
    else:
        print("--check: gates passed; Zenodo not contacted, token not read")
