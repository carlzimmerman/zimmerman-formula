#!/usr/bin/env python3
"""GQS1: build the archive, then publish ONE new standalone Zenodo record (never a new version of anything).

  python3 -B GQS1_publish.py --decision <committed decision file> --check     gates only; no network; token not read
  python3 -B GQS1_publish.py --decision <committed decision file> --publish   gates, then the record

Gates: the decision file is committed at HEAD and names GQS1 and Zenodo; compile.txt ends "exit 0" with no error;
GQS1_build.out ends "BUILD: READY" with this PDF md5; the certificate compiles; every deposit file is committed at HEAD as
it is on disk; no receipt yet. HTTP helpers and token() are those of DR4REC1_zenodo_publish.py, imported read-only.
Information only. kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.
"""
import hashlib, importlib.util, json, os, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT)
PDF = os.path.join(HERE, "GQS1_group_quiescence_2026.pdf"); ZIP = os.path.join(HERE, "GQS1_archive_2026.zip")
META = os.path.join(HERE, "GQS1.zenodo.json"); RECEIPT = os.path.join(HERE, "GQS1_record.json")
HELP = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record", "DR4REC1_zenodo_publish.py")
ARCH = ("FROZEN_CRITERIA.md", "FROZEN_CRITERIA.md.sha256", "GQS1_build.py", "GQS1_build.out", "GQS1_template.tex", "GQS1_facts.json",
        "GQS1_printed.json", "GQS1.lean", "GQS1_MUTATE.lean", "compile.txt", "compile_MUTATE.txt", "GQS1_group_quiescence_2026.tex", "GQS1_publish.py")
LANES = ("qwen_4_push/AGENTS_2026_12_12/QW18_RESIDUAL_FEATURES", "qwen_4_push/AGENTS_2026_12_12/QW19_COMBINED_RESIDUAL",
         "qwen_4_push/AGENTS_2026_12_12/QW20_GAS_ML_DECIDER", "qwen_4_push/AGENTS_2026_12_12/QW21_FINDER_CONFOUNDER",
         "qwen_4_push/AGENTS_2026_12_12/QW22_ANISOTROPY", "deepseek_push/AGENTS_2026_12_14_CLOSURE/QW23_APERTURE_SCAN",
         "deepseek_push/AGENTS_2026_12_14_CLOSURE/QW24_CENTRAL_SPLIT", "deepseek_push/AGENTS_2026_12_14_CLOSURE/QW25_PHASE_SPACE",
         "deepseek_push/AGENTS_2026_12_14_CLOSURE/QW26_STRUCTURE_CONTROLS", "deepseek_push/AGENTS_2026_12_15_CLOSURE/QW27_LOCAL_DENSITY",
         "deepseek_push/AGENTS_2026_12_15_CLOSURE/QW28_VELOCITY_BIAS", "deepseek_push/AGENTS_2026_12_15_CLOSURE/QW29_FORM_HALVES")
COMMITTED = ARCH + ("GQS1_group_quiescence_2026.pdf", "GQS1.zenodo.json")

def refuse(m): sys.exit("REFUSED: " + m + " -- Zenodo not contacted, token not read")
def md5(p): return hashlib.md5(open(p, "rb").read()).hexdigest()
def head(rel):
    r = subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{rel}"], capture_output=True); return r.stdout if r.returncode == 0 else None

def gates(argv):
    if ("--check" in argv) == ("--publish" in argv): refuse("say exactly one of --check / --publish")
    if "--decision" not in argv or argv.index("--decision") + 1 >= len(argv): refuse("no --decision <committed file>")
    perm = argv[argv.index("--decision") + 1]; b = head(perm)
    if b is None or open(os.path.join(ROOT, perm), "rb").read() != b: refuse(f"{perm} is not committed at HEAD as on disk")
    if b"GQS1" not in b or b"Zenodo" not in b: refuse("the decision file does not name GQS1 and Zenodo")
    if os.path.exists(RECEIPT): refuse("GQS1_record.json exists: already published")
    lines = [l for l in open(os.path.join(HERE, "GQS1_build.out")).read().splitlines() if l.strip()]
    if not lines or lines[-1] != "BUILD: READY": refuse("the build is not READY")
    if f"md5 {os.path.basename(PDF)} {md5(PDF)}" not in lines: refuse("the PDF is not the file the build made")
    c = open(os.path.join(HERE, "compile.txt")).read()
    if not c.rstrip().endswith("exit 0") or "error" in c or "sorry" in c: refuse("the certificate does not compile cleanly")
    for fn in COMMITTED:
        if head(f"{REL}/{fn}") != open(os.path.join(HERE, fn), "rb").read(): refuse(f"{fn} is not committed at HEAD as on disk")
    with zipfile.ZipFile(ZIP, "w", zipfile.ZIP_DEFLATED) as z:
        items = [(os.path.join(HERE, fn), f"GQS1/{fn}") for fn in ARCH]
        for lane in LANES:
            out = subprocess.run(["git", "-C", ROOT, "ls-tree", "-r", "--name-only", "HEAD", lane], capture_output=True, text=True).stdout.split()
            if not out: refuse(f"no committed files in {lane}")
            items += [(os.path.join(ROOT, rel), f"GQS1/lanes/{rel}") for rel in out]
        for src, arc in items:
            bb = open(src, "rb").read()
            if b"/" + b"Users/" in bb: refuse(f"home path in {arc}")
            zi = zipfile.ZipInfo(arc, date_time=(2026, 12, 15, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(zi, bb)
    meta = json.load(open(META))
    if "not a new version" not in meta["built_from"]["record"]: refuse("metadata does not declare a new standalone record")
    return meta["metadata"], perm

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
    for p in files:
        fn = os.path.basename(p); req("PUT", f"{bucket}/{fn}", tok, raw=open(p, "rb").read(), ctype="application/octet-stream", tries=1)
    got = server()
    if got != local: sys.exit(f"draft files {got} != local {local}; draft {dep_id} left unpublished")
    st, _ = req("PUT", f"{BASE}/deposit/depositions/{dep_id}", tok, data={"metadata": meta}, tries=6)
    if st not in (200, 201): sys.exit(f"metadata failed [{st}]; draft {dep_id}")
    st, pub = req("POST", f"{BASE}/deposit/depositions/{dep_id}/actions/publish", tok, tries=1)
    if st not in (200, 202): sys.exit(f"NOT published [{st}]; draft {dep_id}")
    after = server(); doi = pub.get("doi") or pub.get("metadata", {}).get("doi")
    print(f"PUBLISHED  DOI = {doi}  deposition {dep_id}  read-back equal: {after == local}")
    json.dump(dict(record="GQS1 group quiescence note v1.0 (new standalone record)", deposition_id=int(dep_id), doi=doi,
                   conceptdoi=pub.get("conceptdoi"), decision=perm, files=[dict(name=k, md5=v[0], bytes=v[1]) for k, v in sorted(after.items())],
                   read_back_equal=after == local, line="kappa = 1/2 FITTED. Footings never pooled. Adopts nothing."), open(RECEIPT, "w"), indent=1)

if __name__ == "__main__":
    meta, perm = gates(sys.argv[1:])
    if "--check" in sys.argv: print("--check: gates passed; archive built; Zenodo not contacted, token not read"); sys.exit(0)
    publish(meta, perm)
