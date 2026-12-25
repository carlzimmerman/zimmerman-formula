#!/usr/bin/env python3
"""FDS1N: build the archive, then publish ONE new standalone Zenodo record (never a new version of anything).

  python3 -B FDS1N_publish.py --prepare                                       every gate but the decision gate; no network; token not read
  python3 -B FDS1N_publish.py --decision <committed decision file> --check    all gates; no network; token not read
  python3 -B FDS1N_publish.py --decision <committed decision file> --publish  all gates, then the record

Gates: the decision file is this folder's CARLS_DECISION_<date>_FDS1N_ZENODO.md, committed at HEAD as on disk and naming FDS1N and Zenodo;
no receipt yet; the Lean log shows seven theorems on standard axioms and the four altered ones are refused; the grade and the paper's
numbers come out of the stored runs again, and the check's twin fails; every archived file is tracked, equals its copy at HEAD and holds
no home path; the PDF is the version 1.0 build, newer than its source, and carries its first-page statements.
HTTP helpers and token() are those of DR4REC1_zenodo_publish.py, imported read-only and only in --publish.
Information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
"""
import hashlib, importlib.util, json, os, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT); L1 = "closure_2026_12_24/FDS1_flat_disc_run_forward"
TEXN, PDFN, ZIPN, RECN, METN = "flat_galaxy_run_forward_2026.tex", "flat_galaxy_run_forward_2026.pdf", "FDS1N_archive_2026.zip", "FDS1N_record.json", "FDS1N.zenodo.json"
PDF, ZIP, RECEIPT, META = (os.path.join(HERE, n) for n in (PDFN, ZIPN, RECN, METN))
HELP = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record", "DR4REC1_zenodo_publish.py")
FOLDERS = [(REL, "paper"), (L1, "FDS1_flat_disc_run_forward"), ("closure_2026_12_24/FDS1B_blind_flat_disc", "FDS1B_blind_flat_disc"),
           ("closure_2026_12_24/MWF1_milky_way_with_free_ordinary_matter", "MWF1_milky_way_with_free_ordinary_matter"), ("closure_2026_12_24/MWF1B_blind_milky_way", "MWF1B_blind_milky_way")]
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
        if os.path.dirname(perm) != REL or not (bn.startswith("CARLS_DECISION_") and bn.endswith("_FDS1N_ZENODO.md")): refuse(f"the decision file must be {REL}/CARLS_DECISION_<date>_FDS1N_ZENODO.md")
        b = head(perm)
        if b is None or rd(perm) != b: refuse(f"{perm} is not committed at HEAD as on disk")
        if b"FDS1N" not in b or b"Zenodo" not in b: refuse("the decision file does not name FDS1N and Zenodo")
    if os.path.exists(RECEIPT): refuse(f"{RECN} exists: already published")

    good, twin = rd(f"{L1}/lean/compile.txt").decode(), rd(f"{L1}/lean/compile_MUTATE.txt").decode()
    if good.count("depends on axioms: [propext, Classical.choice, Quot.sound]") != 7 or "FDS1.lean exit 0" not in good or "error" in good or "sorry" in good: refuse("the Lean log does not show seven theorems on standard axioms")
    if "exit 1" not in twin or any(f"FDS1_MUTATE.lean:{n}:" not in twin for n in (7, 15, 21, 23)): refuse("the four altered Lean statements are not all refused")
    env = {k: v for k, v in os.environ.items() if k != "FDS1N_MUTATE"}
    run = lambda **e: subprocess.run([sys.executable, "-B", "fds1n_check.py"], cwd=HERE, env={**env, **e}, capture_output=True, text=True)
    p, m = run(), run(FDS1N_MUTATE="1")
    if p.returncode != 0 or "all checks pass" not in p.stdout: refuse("fds1n_check.py does not pass: " + p.stdout[-400:])
    if m.returncode != 1 or "checks fail" not in m.stdout: refuse("the twin of fds1n_check.py does not fail")

    entries = []
    for rel, arc in FOLDERS:
        ls = subprocess.run(["git", "-C", ROOT, "ls-tree", "-r", "--name-only", "HEAD", rel + "/"], capture_output=True, text=True); names = sorted(q for q in ls.stdout.split("\n") if q.strip())
        if ls.returncode != 0 or not names: refuse(f"no tracked files under {rel}")
        entries += [(q, f"FDS1N/{arc}/{os.path.relpath(q, rel)}") for q in names if not (rel == REL and os.path.basename(q) in (PDFN, ZIPN, RECN))]
    for rel in [e[0] for e in entries] + [f"{REL}/{PDFN}"]:
        if not os.path.isfile(os.path.join(ROOT, rel)) or head(rel) != rd(rel): refuse(f"{rel} is not committed at HEAD as on disk")
    if any(f"{REL}/{n}" not in [e[0] for e in entries] for n in (os.path.basename(__file__), METN, TEXN)): refuse("the kit itself is not committed")
    with zipfile.ZipFile(ZIP, "w", zipfile.ZIP_DEFLATED) as z:
        for rel, arc in entries:
            bb = rd(rel)
            if b"/" + b"Users/" in bb: refuse(f"home path in {rel}")
            zi = zipfile.ZipInfo(arc, date_time=(2026, 12, 24, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED; z.writestr(zi, bb)
    txt = " ".join(subprocess.run(["pdftotext", PDF, "-"], capture_output=True, text=True).stdout.split())
    if "December 2026, version 1.0" not in txt or "/" + "Users/" in txt: refuse("the PDF is unreadable, has a home path, or is not the version 1.0 build")
    if os.path.getmtime(PDF) < os.path.getmtime(os.path.join(HERE, TEXN)): refuse("the PDF is older than its source")
    if "draft" in txt.lower() or "??" in txt: refuse("the PDF carries draft wording or an open reference")
    if "not peer reviewed" not in txt: refuse("the PDF's first-page statement is missing")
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
    json.dump(dict(record="FDS1N note v1.0 (new standalone record)", deposition_id=int(dep_id), doi=doi, conceptdoi=pub.get("conceptdoi"), decision=perm,
                   files=[dict(name=k, md5=v[0], bytes=v[1]) for k, v in sorted(after.items())], read_back_equal=after == local,
                   line="FDS1N: a flat model galaxy run forward in time under a halo rule that gives the MOND law at rest. Information only. Adopts nothing."), open(RECEIPT, "w"), indent=1)

if __name__ == "__main__":
    mode, meta, perm = gates(sys.argv[1:])
    if mode != "--publish": print(f"{mode}: gates passed" + (" (decision gate not run)" if mode == "--prepare" else "") + "; archive built; Zenodo not contacted, token not read"); sys.exit(0)
    publish(meta, perm)
