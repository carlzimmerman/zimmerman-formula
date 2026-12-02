#!/usr/bin/env python3
"""Publish this deposit kit to Zenodo as a NEW record (not a version of any existing record), on owner decision
prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02q_DEPOSIT_CLOSURE_AND_DR5_PREREG.md ("deposit the closure and DR5
prereg on zenodo"). The same file serves both kits; the kit is the file-name prefix (CLS1 = the closure statement after
Gaia DR4; DR5PRE1 = the pre-registration filed before Gaia DR5). Modelled on DR4RES1_publish.py's early-note path.

HARD INTERLOCK (checked before anything else, even before --check): the script exits at once (code 2) unless called with
    --owner-permission-recorded prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02q_DEPOSIT_CLOSURE_AND_DR5_PREREG.md
    --final-confirmed-by-release-session "<the release-day session's own words that this kit is final>"
and the decision file holds the owner's words "deposit the closure and DR5 prereg on zenodo".

  python3 -B <KIT>_publish.py <interlock> --check      every gate; never reads the token, never contacts Zenodo
  python3 -B <KIT>_publish.py <interlock> --publish    the gates, then a new Zenodo record; reads the token, never prints it
  python3 -B <KIT>_publish.py <interlock> --publish --resume DRAFT_ID

Gates, in order (any failure refuses; Zenodo is not contacted): <KIT>_build.out ends "BUILD: BUILT" and the manifest says
BUILT; <KIT>_audit.out ends "AUDIT: PASS" and a fresh <KIT>_audit.py exits 0; <KIT>_audit_twin.out ends "TWINS: PASS";
the Lean certificate's compile output ends "exit 0" and the twin's does not; the PDF is the manifest's; the markdown,
PDF, TeX, Lean files, metadata and kit scripts equal their committed copies at HEAD; no home path in the PDF or the
metadata; the metadata title carries the record's fixed phrase, the keywords carry no "negative results", no related
identifier is a "isNewVersionOf"; <KIT>_record.json does not exist yet (not published before).
Publish, in order: create a new deposition; upload the PDF and confirm it from the server's own file list by md5 and size;
read back the draft's file list (exactly this one file, checksum equal); set the metadata; publish; read back the
published record's files again; write <KIT>_record.json (receipt: deposition id, DOI, concept DOI, md5, size).
The token mechanism is the earlier deposits': the HTTP helpers and token() are imported read-only from
closure_2026_11_15/DR4REC1_gaia_dr4_predata_record/DR4REC1_zenodo_publish.py, and only in --publish mode.
Keep the output: python3 -B ... | tee <KIT>_publish_<date>.out
kappa = 1/2 FITTED; footings never pooled. Adopts nothing.
"""
import os, sys

PERMISSION = "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02q_DEPOSIT_CLOSURE_AND_DR5_PREREG.md"
PERM_WORDS = "deposit the closure and DR5 prereg on zenodo"


def interlock(argv):
    def vals(flag):
        return [argv[i + 1] if i + 1 < len(argv) and not argv[i + 1].startswith("--") else "" for i, x in enumerate(argv) if x == flag]
    perms, confs = vals("--owner-permission-recorded"), vals("--final-confirmed-by-release-session")
    root = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
    why = None
    if not perms or not confs:
        why = "both --owner-permission-recorded and --final-confirmed-by-release-session are required"
    elif perms != [PERMISSION]:
        why = f"--owner-permission-recorded must name {PERMISSION} exactly, once"
    elif not os.path.isfile(os.path.join(root, PERMISSION)) or \
            PERM_WORDS not in " ".join(open(os.path.join(root, PERMISSION), encoding="utf-8").read().split()):
        why = f"the permission file is missing or does not hold the owner's recorded words ({PERM_WORDS!r})"
    elif len(confs[0].strip()) < 20:
        why = "--final-confirmed-by-release-session needs the release-day session's own words that this kit is final"
    if why:
        print("REFUSED (interlock): " + why + ". Nothing was read, built or sent.")
        sys.exit(2)
    return confs[0].strip()


CONFIRMATION = interlock(sys.argv)      # nothing below runs without the interlock

import hashlib, importlib.util, json, subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
KIT = os.path.basename(os.path.abspath(__file__)).split("_")[0]
_s = importlib.util.spec_from_file_location(f"{KIT.lower()}spec_p", os.path.join(HERE, f"{KIT}_spec.py"))
S = importlib.util.module_from_spec(_s)
_s.loader.exec_module(S)
META = os.path.join(HERE, f"{KIT}.zenodo.json")
MAN = os.path.join(HERE, f"{KIT}_manifest.json")
RECORD = os.path.join(HERE, f"{KIT}_record.json")
HELP = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record", "DR4REC1_zenodo_publish.py")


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
    if os.path.exists(RECORD):
        refuse(f"{os.path.basename(RECORD)} exists: this record was already published")
    if last_line(os.path.join(HERE, f"{KIT}_build.out")) != "BUILD: BUILT":
        refuse(f"the build is not BUILT ({KIT}_build.out ends {last_line(os.path.join(HERE, f'{KIT}_build.out'))!r})")
    man = json.load(open(MAN))
    if man.get("status") != "BUILT":
        refuse(f"the manifest says {man.get('status')!r}")
    if not last_line(os.path.join(HERE, f"{KIT}_audit.out")).startswith("AUDIT: PASS"):
        refuse(f"{KIT}_audit.out does not end with AUDIT: PASS")
    r = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, f"{KIT}_audit.py"), "--no-write"], cwd=ROOT, capture_output=True, text=True)
    lines = r.stdout.strip().splitlines() or ["(no output)"]
    if r.returncode != 0 or not lines[-1].startswith("AUDIT: PASS"):
        refuse("a fresh audit does not pass: " + lines[-1])
    print("audit gate: " + lines[-1])
    if not last_line(os.path.join(HERE, f"{KIT}_audit_twin.out")).startswith("TWINS: PASS"):
        refuse(f"{KIT}_audit_twin.out does not end with TWINS: PASS")
    print("twin gate: " + last_line(os.path.join(HERE, f"{KIT}_audit_twin.out")))
    if last_line(os.path.join(HERE, f"{KIT}_lean.out")) != "exit 0" or last_line(os.path.join(HERE, f"{KIT}_lean_MUTATE.out")) in ("exit 0", ""):
        refuse("Lean: the certificate did not compile with exit 0, or the twin did")
    print(f"Lean gate: {KIT}.lean {last_line(os.path.join(HERE, f'{KIT}_lean.out'))}; {KIT}_MUTATE.lean {last_line(os.path.join(HERE, f'{KIT}_lean_MUTATE.out'))}")
    pdf = os.path.join(HERE, man["pdf"])
    if hashlib.sha256(open(pdf, "rb").read()).hexdigest() != man["pdf_sha256"]:
        refuse("the PDF is not the manifest's")
    rels = [S.MD] + [os.path.relpath(os.path.join(HERE, x), ROOT) for x in
                     (man["pdf"], man["tex"], f"{KIT}.lean", f"{KIT}_MUTATE.lean", f"{KIT}.zenodo.json", f"{KIT}_manifest.json", f"{KIT}_facts.json",
                      f"{KIT}_spec.py", f"{KIT}_build.py", f"{KIT}_audit.py", f"{KIT}_audit_twin.py", f"{KIT}_publish.py",
                      f"{KIT}_audit.out", f"{KIT}_audit_twin.out", f"{KIT}_lean.out", f"{KIT}_lean_MUTATE.out", f"{KIT}_build.out")]
    for rel in rels:
        if open(os.path.join(ROOT, rel), "rb").read() != git_show(rel):
            refuse(f"{rel} is not the committed copy at HEAD; commit it first")
    print(f"commit gate: {len(rels)} files equal their committed copies at HEAD")
    home = os.path.expanduser("~").encode()
    for p in (pdf, META, MAN):
        b = open(p, "rb").read()
        if (b"/" + b"Users/") in b or home in b:
            refuse(f"{os.path.basename(p)} holds a home path")
    meta = json.load(open(META))["metadata"]
    if S.TITLE_MUST not in meta["title"] or meta["title"] != S.TITLE:
        refuse("the metadata title is not the fixed one")
    if any("negative" in k.lower() for k in meta["keywords"]):
        refuse("the keywords carry 'negative results'")
    if any(r.get("relation") in ("isNewVersionOf", "isVersionOf") for r in meta.get("related_identifiers", [])):
        refuse("a related identifier makes this a version of another record; it is a new record")
    print(f"metadata gate: title {meta['title']!r}; version {meta['version']}; keywords {meta['keywords']}; "
          f"{len(meta['related_identifiers'])} related identifiers ({', '.join(r['identifier'] for r in meta['related_identifiers'])})")
    return meta, pdf


def publish(meta, pdf):
    spec = importlib.util.spec_from_file_location("dr4rec1pub", HELP)
    P = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(P)
    req, BASE = P.req, P.BASE
    tok = P.token()                                   # read where the owner keeps it; never printed
    fn = os.path.basename(pdf)
    local = {fn: (hashlib.md5(open(pdf, "rb").read()).hexdigest(), os.path.getsize(pdf))}
    if "--resume" in sys.argv:
        dep_id = sys.argv[sys.argv.index("--resume") + 1]
        st, dep = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        if st != 200:
            sys.exit(f"cannot fetch draft {dep_id} [{st}]")
    else:
        st, dep = req("POST", f"{BASE}/deposit/depositions", tok, data={})
        if st not in (200, 201):
            sys.exit(f"create failed [{st}]")
        dep_id = dep["id"]
    print(f"draft {dep_id} (new record, {KIT}); rerun with --resume {dep_id} if anything below fails")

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
    json.dump(dict(record=f"{KIT}: {meta['title']}", decision=PERMISSION, deposition_id=int(dep_id), doi=doi,
                   concept_recid=pub.get("conceptrecid"), concept_doi=pub.get("conceptdoi"),
                   files=[dict(name=fn, md5=local[fn][0], bytes=local[fn][1])], read_back_equal=(after == local),
                   release_session_confirmation=CONFIRMATION), open(RECORD, "w"), indent=1)
    print(f"PUBLISHED  DOI = {doi}  deposition {dep_id}; wrote {os.path.basename(RECORD)}")


if __name__ == "__main__":
    if not ("--check" in sys.argv or "--publish" in sys.argv):
        print("nothing to do: give --check or --publish (after the interlock)")
        sys.exit(2)
    m = gates()
    if "--publish" in sys.argv:
        if CONFIRMATION.upper().startswith("TEST ONLY"):
            refuse("a TEST ONLY confirmation can never publish")
        publish(*m)
    else:
        print(f"--check: every gate passed for {KIT}; Zenodo not contacted, token not read")
