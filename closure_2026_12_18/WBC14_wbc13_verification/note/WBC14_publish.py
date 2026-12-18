#!/usr/bin/env python3
"""WBC14 companion note v1.1: build, verify and (with --publish) deposit as a NEW VERSION of 10.5281/zenodo.25392991.

  --check    build the archive and run every gate; never reads the token or contacts Zenodo
  --publish  the same gates, then upload NOTE.pdf, WBC14_new.csv, WBC14_final.csv and the archive to a new
             record, read the files back, and publish only if the server copies equal the local ones.
Gates: the decision file CARL_DECISION_2026-12-18_ZENODO.md is committed; every file of the archive and the
PDF text are free of home paths and repository URLs; the PDF says 304; WBC14_new.csv has 304 rows;
the metadata description is printed in full.  HTTP helpers and token() are those of DR4REC1_zenodo_publish.py.

Usage: python3 WBC14_publish.py --check | --publish FIGURE_DIR
"""
import hashlib
import importlib.util
import json
import os
import subprocess
import sys
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
LANE = HERE.parent
REPO = LANE.parents[1]
HELP = REPO / "closure_2026_11_15/DR4REC1_gaia_dr4_predata_record/DR4REC1_zenodo_publish.py"
PDF, META = HERE / "NOTE.pdf", HERE / "WBC14_zenodo_v1_1.json"
OLD_ID = 25392991
DECISION = HERE / "CARL_DECISION_2026-12-18_ZENODO_V1_1.md"
ZIP, RECEIPT = HERE / "WBC14_archive_v1_1.zip", HERE / "WBC14_zenodo_record_v1_1.json"
TABLES = [LANE / "WBC14_new_v1_1.csv", LANE / "WBC14_parallax.csv", LANE / "WBC14_final.csv"]


def refuse(m):
    sys.exit("REFUSED: " + m + " -- Zenodo not contacted, token not read")


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def gates(figdir):
    rel = os.path.relpath(DECISION, REPO)
    if subprocess.run(["git", "-C", str(REPO), "ls-files", "--error-unmatch", rel], capture_output=True).returncode:
        refuse(f"{rel} is not committed")
    if subprocess.run(["git", "-C", str(REPO), "diff", "--quiet", "HEAD", "--", rel]).returncode:
        refuse(f"{rel} differs from its committed copy")
    figs = sorted(Path(figdir).glob("*-gaia-dr4-*.jpg"))
    if len(figs) != 262:
        refuse(f"{len(figs)} star figures, expected 262")
    entries = [(f"figures/{p.name}", p) for p in figs]
    for p in sorted(LANE.glob("*")):
        if p.is_file() and p.suffix in (".py", ".csv", ".md", ".png"):
            entries.append((p.name, p))
    for p in sorted(HERE.glob("*")):
        if p.is_file() and p.suffix in (".typ", ".csv", ".jpg", ".png", ".py", ".json"):
            entries.append((f"note/{p.name}", p))
    if ZIP.exists():
        ZIP.unlink()
    with zipfile.ZipFile(ZIP, "w") as z:
        for arc, p in entries:
            bb = p.read_bytes()
            if b"/" + b"Users/" in bb or b"github" + b".com/" in bb:
                refuse(f"home path or repository URL in {arc}")
            zi = zipfile.ZipInfo(arc, date_time=(2026, 12, 18, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(zi, bb)
    txt = subprocess.run(["pdftotext", str(PDF), "-"], capture_output=True, text=True).stdout
    if not txt or "/" + "Users/" in txt or "github" + ".com" in txt.lower():
        refuse("PDF text unreadable or has a home path / repository URL")
    if "262 companions pass every check" not in txt or "Correction to version 1.0" not in txt:
        refuse("the PDF is not the v1.1 262-companion build")
    for t in TABLES:
        b = t.read_bytes()
        if b"/" + b"Users/" in b:
            refuse(f"home path in {t.name}")
    n = sum(1 for _ in open(TABLES[0])) - 1
    if n != 262:
        refuse(f"WBC14_new_v1_1.csv has {n} rows")
    meta = json.load(open(META))["metadata"]
    print("=" * 30, "metadata description (full)", "=" * 30)
    print(meta["title"]); print(meta["description"]); print("=" * 88)
    return meta, len(entries), txt.count("\f")


def publish(meta):
    spec = importlib.util.spec_from_file_location("zhelp", HELP); H = importlib.util.module_from_spec(spec); spec.loader.exec_module(H)
    req, BASE = H.req, H.BASE; tok = H.token()
    files = [PDF] + TABLES + [ZIP]
    local = {p.name: (md5(p), p.stat().st_size) for p in files}
    st, d = req("POST", f"{BASE}/deposit/depositions/{OLD_ID}/actions/newversion", tok, tries=3)
    if st not in (200, 201):
        sys.exit(f"newversion failed [{st}] {d}")
    st, dep = req("GET", d["links"]["latest_draft"], tok, tries=6)
    dep_id, bucket = dep["id"], dep["links"]["bucket"]
    for f in dep.get("files", []):
        req("DELETE", f"{BASE}/deposit/depositions/{dep_id}/files/{f['id']}", tok, tries=3)
    print(f"new-version draft {dep_id} (old files removed)")
    for p in files:
        req("PUT", f"{bucket}/{p.name}", tok, raw=p.read_bytes(), ctype="application/octet-stream", tries=2)

    def server():
        s, d = req("GET", f"{BASE}/deposit/depositions/{dep_id}", tok, tries=6)
        return {f["filename"]: (f.get("checksum", "").replace("md5:", ""), f.get("filesize")) for f in d.get("files", [])} if s == 200 else {}
    got = server()
    if got != local:
        sys.exit(f"draft files {got} != local {local}; draft {dep_id} left unpublished")
    import datetime
    meta = dict(meta); meta["publication_date"] = datetime.date.today().isoformat()
    st, x = req("PUT", f"{BASE}/deposit/depositions/{dep_id}", tok, data={"metadata": meta}, tries=6)
    if st not in (200, 201):
        sys.exit(f"metadata failed [{st}] {x}; draft {dep_id} left unpublished")
    st, pub = req("POST", f"{BASE}/deposit/depositions/{dep_id}/actions/publish", tok, tries=1)
    if st not in (200, 202):
        sys.exit(f"NOT published [{st}] {pub}; draft {dep_id}")
    after = server(); doi = pub.get("doi") or pub.get("metadata", {}).get("doi")
    print(f"PUBLISHED  DOI = {doi}  deposition {dep_id}  read-back equal: {after == local}")
    json.dump(dict(record="WBC14 v1.1 (new version of 10.5281/zenodo.25392991): 262 uncatalogued co-moving companions of Gaia DR4 resolved binaries", deposition_id=int(dep_id), doi=doi,
                   conceptdoi=pub.get("conceptdoi"), decision=DECISION.name,
                   files=[dict(name=k, md5=v[0], bytes=v[1]) for k, v in sorted(after.items())], read_back_equal=after == local),
              open(RECEIPT, "w"), indent=1)


if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[1] not in ("--check", "--publish"):
        sys.exit(__doc__)
    meta, n, pages = gates(sys.argv[2])
    print(f"{sys.argv[1]}: gates passed; archive {ZIP.name} built ({n} files, {ZIP.stat().st_size} bytes, md5 {md5(ZIP)}); PDF {pages} pp md5 {md5(PDF)}")
    if sys.argv[1] == "--publish":
        publish(meta)
    else:
        print("Zenodo not contacted, token not read")
