#!/usr/bin/env python3
"""FEXN: build the archive, then publish ONE new standalone Zenodo record (never a new version of anything).

  python3 -B FEXN_publish.py --prepare                                       every gate but the decision gate; no network; token not read
  python3 -B FEXN_publish.py --decision <committed decision file> --check    all gates; no network; token not read
  python3 -B FEXN_publish.py --decision <committed decision file> --publish  all gates, then the record

Gates: the decision file is this folder's CARLS_DECISION_<date>_FEXN_ZENODO.md, committed at HEAD as on disk and naming FEXN
and Zenodo; no receipt yet; the Lean log says 45 files on standard axioms and four altered statements refused; every theorem the
paper names is in a log; fexn_check.py passes and its twin fails; every archived file is tracked, equals its copy at HEAD and holds
no home path; the PDF is the version 1.0 build and carries no draft wording. HTTP helpers and token() are those of DR4REC1_zenodo_publish.py, imported read-only and only in --publish.
Information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
"""
import hashlib, importlib.util, json, os, re, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT)
PDFN, ZIPN, RECN = "one_field_every_body_2026.pdf", "FEXN_archive_2026.zip", "FEXN_record.json"
PDF, ZIP, RECEIPT, META = (os.path.join(HERE, n) for n in (PDFN, ZIPN, RECN, "FEXN.zenodo.json"))
HELP = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record", "DR4REC1_zenodo_publish.py")
FOLDERS = [(REL, "FEXN_one_field_note")] + [(f"closure_2026_12_22/{d}", d) for d in ("FEX1_field_everywhere", "FEX5_field_smooth", "FEX6_every_shape")]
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
        if os.path.dirname(perm) != REL or not (bn.startswith("CARLS_DECISION_") and bn.endswith("_FEXN_ZENODO.md")):
            refuse(f"the decision file must be {REL}/CARLS_DECISION_<date>_FEXN_ZENODO.md")
        b = head(perm)
        if b is None or rd(perm) != b: refuse(f"{perm} is not committed at HEAD as on disk")
        if b"FEXN" not in b or b"Zenodo" not in b: refuse("the decision file does not name FEXN and Zenodo")
    if os.path.exists(RECEIPT): refuse(f"{RECN} exists: already published")

    F6 = "closure_2026_12_22/FEX6_every_shape"; good, twin = rd(f"{F6}/compile.txt").decode(), rd(f"{F6}/compile_MUTATE.txt").decode()
    odd = [l for l in good.split("\n") if "depends on axioms" in l and "[propext, Classical.choice, Quot.sound]" not in l]
    if good.count(".lean exit 0") != 45 or odd or "sorry" in good or "error" in good: refuse("the Lean log does not show 45 files accepted on standard axioms")
    if twin.count("error: Type mismatch") != 4: refuse("the four altered Lean statements are not all refused")
    tex = rd(f"{REL}/one_field_every_body_2026.tex").decode(); names = [n.replace("\\_", "_") for n in re.findall(r"\\lean\{((?:FEX[456]\.|Rev\.)[^}]*)\}", tex)]
    logs = "".join(rd(f"closure_2026_12_22/{d}/compile.txt").decode() for d in ("FEX1_field_everywhere", "FEX5_field_smooth", "FEX6_every_shape"))
    for n in names:
        if f"'{n}' depends on axioms: [propext, Classical.choice, Quot.sound]" not in logs: refuse(f"the paper names {n}, which no Lean log shows")
    if len(names) < 14: refuse("the paper names fewer theorems than expected")
    env = {k: v for k, v in os.environ.items() if k != "FEXN_MUTATE"}
    run = lambda **e: subprocess.run([sys.executable, "-B", "fexn_check.py"], cwd=HERE, env={**env, **e}, capture_output=True, text=True)
    p, m = run(), run(FEXN_MUTATE="1")
    if p.returncode != 0 or "all checks pass" not in p.stdout: refuse("fexn_check.py does not pass")
    if m.returncode != 1 or "5 checks fail" not in m.stdout: refuse("the twin of fexn_check.py does not fail as before")

    G, L = "astra_63_push/gravity", "fable_independent_2026/lean_2026"
    entries = [(f"{G}/{n}.lean", f"FEXN/gravity/{n}.lean") for n in "S2b/FormB Gap Modular Domain Source Trial Minimum WeakTest LocalL2 Gradients WholeSpace".split()]
    entries += [(f"{L}/{n}", f"FEXN/lean_2026/{n}") for n in ("DRV1/Lattice.lean", "DRV1/Law.lean", "ELV1/FormB3.lean", "ELV1/Variation3.lean", "SOB1/Pointwise.lean", "lean-toolchain", "lake-manifest.json")]
    for rel, arc in FOLDERS:
        ls = subprocess.run(["git", "-C", ROOT, "ls-tree", "--name-only", "HEAD", rel + "/"], capture_output=True, text=True)
        names = sorted(os.path.basename(q) for q in ls.stdout.split("\n") if q.strip())
        if ls.returncode != 0 or not names: refuse(f"no tracked files under {rel}")
        entries += [(f"{rel}/{fn}", f"FEXN/{arc}/{fn}") for fn in names if not (rel == REL and fn in (PDFN, ZIPN, RECN))]
    for rel, _ in entries + [(f"{REL}/{PDFN}", None)]:
        if not os.path.isfile(os.path.join(ROOT, rel)) or head(rel) != rd(rel): refuse(f"{rel} is not committed at HEAD as on disk")
    if f"{REL}/{os.path.basename(__file__)}" not in [e[0] for e in entries] or f"{REL}/FEXN.zenodo.json" not in [e[0] for e in entries]: refuse("the kit itself is not committed")
    with zipfile.ZipFile(ZIP, "w", zipfile.ZIP_DEFLATED) as z:
        for rel, arc in entries:
            bb = rd(rel)
            if b"/" + b"Users/" in bb: refuse(f"home path in {rel}")
            zi = zipfile.ZipInfo(arc, date_time=(2026, 12, 23, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED; z.writestr(zi, bb)
    txt = " ".join(subprocess.run(["pdftotext", PDF, "-"], capture_output=True, text=True).stdout.split())
    if "23 December 2026, version 1.0" not in txt or "/" + "Users/" in txt: refuse("the PDF is unreadable, has a home path, or is not the version 1.0 build")
    if "draft for reading" in txt or "not deposited" in txt: refuse("the PDF still carries draft wording")
    if "not peer reviewed" not in txt or "No new physics" not in txt: refuse("the PDF's first-page statements are missing")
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
    json.dump(dict(record="FEXN note v1.0 (new standalone record)", deposition_id=int(dep_id), doi=doi, conceptdoi=pub.get("conceptdoi"), decision=perm,
                   files=[dict(name=k, md5=v[0], bytes=v[1]) for k, v in sorted(after.items())], read_back_equal=after == local,
                   line="FEXN: a machine-checked proof that a known MOND field equation is well posed; no new physics. Says nothing about a0 or whether nature uses the law. Adopts nothing."),
              open(RECEIPT, "w"), indent=1)

if __name__ == "__main__":
    mode, meta, perm = gates(sys.argv[1:])
    if mode != "--publish": print(f"{mode}: gates passed" + (" (decision gate not run)" if mode == "--prepare" else "") + "; archive built; Zenodo not contacted, token not read"); sys.exit(0)
    publish(meta, perm)
