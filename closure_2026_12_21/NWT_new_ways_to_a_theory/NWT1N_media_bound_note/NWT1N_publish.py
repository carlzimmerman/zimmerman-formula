#!/usr/bin/env python3
"""NWT1N: build the archive, then publish ONE new standalone Zenodo record (never a new version of anything).

  python3 -B NWT1N_publish.py --prepare                                       every gate but the decision gate; no network; token not read
  python3 -B NWT1N_publish.py --decision <committed decision file> --check    all gates; no network; token not read
  python3 -B NWT1N_publish.py --decision <committed decision file> --publish  all gates, then the record

Gates: the decision file is this folder's CARLS_DECISION_<date>_NWT1N_ZENODO.md, committed at HEAD as on disk and naming NWT1N
and Zenodo; no receipt yet; the Lean logs say 17 theorems on standard axioms, exit 0, and a failing twin; nwt1n_check.py 33/33,
trace_numbers.py 129/129 and its failing twin and trace_every_digit.py are run again here (about a minute); refcheck.out says 42/42;
every archived file is tracked, equals its copy at HEAD after the reruns, and holds no home path; the PDF is the version 1.0 build and
carries no draft wording. HTTP helpers and token() are those of DR4REC1_zenodo_publish.py, imported read-only and only in --publish.
Information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
"""
import hashlib, importlib.util, json, os, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
REL = os.path.relpath(HERE, ROOT); UP = os.path.dirname(REL)
PDFN, ZIPN, RECN = "media_response_bound_2026.pdf", "NWT1N_archive_2026.zip", "NWT1N_record.json"
PDF, ZIP, RECEIPT, META = (os.path.join(HERE, n) for n in (PDFN, ZIPN, RECN, "NWT1N.zenodo.json"))
HELP = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record", "DR4REC1_zenodo_publish.py")
FOLDERS = [(REL, "NWT1N_media_bound_note"), (f"{UP}/NWT1_response_bound", "NWT1_response_bound"), (f"{UP}/NWT1R_blind_review", "NWT1R_blind_review")]
MODES = ("--prepare", "--check", "--publish")

def refuse(m): sys.exit("REFUSED: " + m + " -- Zenodo not contacted, token not read")
def md5(p): return hashlib.md5(open(p, "rb").read()).hexdigest()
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
        if os.path.dirname(perm) != REL or not (bn.startswith("CARLS_DECISION_") and bn.endswith("_NWT1N_ZENODO.md")):
            refuse(f"the decision file must be {REL}/CARLS_DECISION_<date>_NWT1N_ZENODO.md")
        b = head(perm)
        if b is None or rd(perm) != b: refuse(f"{perm} is not committed at HEAD as on disk")
        if b"NWT1N" not in b or b"Zenodo" not in b: refuse("the decision file does not name NWT1N and Zenodo")
    if os.path.exists(RECEIPT): refuse(f"{RECN} exists: already published")

    good, twin = rd(f"{REL}/compile.txt").decode(), rd(f"{REL}/compile_MUTATE.txt").decode()
    if not good.rstrip().endswith("exit 0") or good.count("depends on axioms: [propext, Classical.choice, Quot.sound]") != 17 or "sorry" in good or "error" in good:
        refuse("the Lean log does not show 17 theorems on standard axioms and exit 0")
    if not twin.rstrip().endswith("exit 1"): refuse("the altered Lean statements do not fail")
    env = {k: v for k, v in os.environ.items() if k != "NWT1N_MUTATE"}
    run = lambda f, **e: subprocess.Popen([sys.executable, "-B", f], cwd=HERE, env={**env, **e}, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    p = run("nwt1n_check.py"); o = p.communicate()[0]
    if p.returncode != 0 or "33/33" not in o: refuse("nwt1n_check.py does not rerun 33/33")
    a, m = run("trace_numbers.py"), run("trace_numbers.py", NWT1N_MUTATE="1"); oa, om = a.communicate()[0], m.communicate()[0]
    if a.returncode != 0 or "129/129 ok" not in oa: refuse("trace_numbers.py does not rerun 129/129")
    if m.returncode != 1 or "119/129" not in om: refuse("the twin of trace_numbers.py does not fail as before")
    t = run("trace_every_digit.py"); o = t.communicate()[0]
    if t.returncode != 0 or ", 0 missed" not in o.rstrip().split("\n")[-1]: refuse("trace_every_digit.py misses a change")
    if "42/42 ok" not in rd(f"{REL}/refcheck.out").decode() or "35/42 ok" not in rd(f"{REL}/refcheck_MUTATE.out").decode(): refuse("the reference check is not 42/42 with a failing twin")

    entries = [(f"{UP}/FROZEN_CRITERIA.md", "NWT1N/FROZEN_CRITERIA.md")]
    for rel, arc in FOLDERS:
        ls = subprocess.run(["git", "-C", ROOT, "ls-tree", "--name-only", "HEAD", rel + "/"], capture_output=True, text=True)
        names = sorted(os.path.basename(q) for q in ls.stdout.split("\n") if q.strip())
        if ls.returncode != 0 or not names: refuse(f"no tracked files under {rel}")
        entries += [(f"{rel}/{fn}", f"NWT1N/{arc}/{fn}") for fn in names if not (rel == REL and fn in (PDFN, ZIPN, RECN))]
    for rel, _ in entries + [(f"{REL}/{PDFN}", None)]:
        if not os.path.isfile(os.path.join(ROOT, rel)) or head(rel) != rd(rel): refuse(f"{rel} is not committed at HEAD as on disk")
    if f"{REL}/{os.path.basename(__file__)}" not in [e[0] for e in entries] or f"{REL}/NWT1N.zenodo.json" not in [e[0] for e in entries]: refuse("the kit itself is not committed")
    with zipfile.ZipFile(ZIP, "w", zipfile.ZIP_DEFLATED) as z:
        for rel, arc in entries:
            bb = rd(rel)
            if b"/" + b"Users/" in bb: refuse(f"home path in {rel}")
            zi = zipfile.ZipInfo(arc, date_time=(2026, 12, 23, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED; z.writestr(zi, bb)
    txt = " ".join(subprocess.run(["pdftotext", PDF, "-"], capture_output=True, text=True).stdout.split())
    if "23 December 2026, version 1.0" not in txt or "/" + "Users/" in txt: refuse("the PDF is unreadable, has a home path, or is not the version 1.0 build")
    if "draft for reading" in txt or "not deposited" in txt: refuse("the PDF still carries draft wording")
    if "not peer reviewed" not in txt or "The method is known" not in txt: refuse("the PDF's first-page statements are missing")
    meta = json.load(open(META))
    if "not a new version" not in meta["built_from"]["record"]: refuse("metadata does not declare a new standalone record")
    print(f"archive: {len(entries)} files, {os.path.getsize(ZIP)} bytes; PDF {os.path.getsize(PDF)} bytes")
    return mode, meta["metadata"], perm

def publish(meta, perm):
    spec = importlib.util.spec_from_file_location("dr4rec1pub", HELP); H = importlib.util.module_from_spec(spec); spec.loader.exec_module(H)
    req, BASE = H.req, H.BASE; tok = H.token()
    files = [PDF, ZIP]; local = {os.path.basename(p): (md5(p), os.path.getsize(p)) for p in files}
    st, dep = req("POST", f"{BASE}/deposit/depositions", tok, data={})
    if st not in (200, 201): sys.exit(f"create failed [{st}]")
    dep_id = dep["id"]; bucket = dep["links"]["bucket"]; print(f"draft {dep_id}")
    def server():
        s, d = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        return {f["filename"]: (f.get("checksum", "").replace("md5:", ""), f.get("filesize")) for f in d.get("files", [])} if s == 200 else {}
    for p in files: req("PUT", f"{bucket}/{os.path.basename(p)}", tok, raw=open(p, "rb").read(), ctype="application/octet-stream", tries=1)
    got = server()
    if got != local: sys.exit(f"draft files {got} != local {local}; draft {dep_id} left unpublished")
    st, _ = req("PUT", f"{BASE}/deposit/depositions/{dep_id}", tok, data={"metadata": meta}, tries=6)
    if st not in (200, 201): sys.exit(f"metadata failed [{st}]; draft {dep_id}")
    st, pub = req("POST", f"{BASE}/deposit/depositions/{dep_id}/actions/publish", tok, tries=1)
    if st not in (200, 202): sys.exit(f"NOT published [{st}]; draft {dep_id}")
    after = server(); doi = pub.get("doi") or pub.get("metadata", {}).get("doi")
    print(f"PUBLISHED  DOI = {doi}  deposition {dep_id}  read-back equal: {after == local}")
    json.dump(dict(record="NWT1N note v1.0 (new standalone record)", deposition_id=int(dep_id), doi=doi, conceptdoi=pub.get("conceptdoi"), decision=perm,
                   files=[dict(name=k, md5=v[0], bytes=v[1]) for k, v in sorted(after.items())], read_back_equal=after == local,
                   line="NWT1N: a necessary least density for passive, linear media at rest; the method is known. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing."),
              open(RECEIPT, "w"), indent=1)

if __name__ == "__main__":
    mode, meta, perm = gates(sys.argv[1:])
    if mode != "--publish": print(f"{mode}: gates passed" + (" (decision gate not run)" if mode == "--prepare" else "") + "; archive built; Zenodo not contacted, token not read"); sys.exit(0)
    publish(meta, perm)
