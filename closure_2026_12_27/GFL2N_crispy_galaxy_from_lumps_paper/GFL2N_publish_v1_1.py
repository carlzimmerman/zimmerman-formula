#!/usr/bin/env python3
"""GFL2N: version 1.1 of Zenodo record 25702260 (new title only). Never a new record.
  python3 -B GFL2N_publish_v1_1.py --check      all gates; no network; token not read
  python3 -B GFL2N_publish_v1_1.py --publish    all gates, then the new version; run once
Gates: no receipt yet; decision, paper, source, archive, text, checks and this kit committed as on disk; the archive and the text build again to the same bytes; gfl2n_check.py holds;
the source is version 1.0's (commit 2ee0b44bc2) but for title and version line. In --publish: the live record must serve the files of GFL2N_record.json; the draft is read back before and after.
Information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing."""
import hashlib, importlib.util, json, os, subprocess, sys
H = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(H, "..", "..")); REL = os.path.relpath(H, ROOT); OLD, CONCEPT = 25702260, "25702259"; REC = os.path.join(H, "GFL2N_record_v1_1.json"); DEC = "CARLS_DECISION_GFL2N_V1_1_ZENODO.md"
HELP = os.path.join(ROOT, "closure_2026_11_15", "DR4REC1_gaia_dr4_predata_record", "DR4REC1_zenodo_publish.py"); SEND = ("GFL2N_archive_2026.zip", "galaxy_from_lumps_2026.pdf"); TITLE = "A Lone Galaxy Grown out of Lumps Settles on the Law of Galaxies, in the Slow Limit"
def rd(n): return open(os.path.join(H, n), "rb").read()
def refuse(m): sys.exit("REFUSED: " + m + " -- Zenodo not contacted, token not read")
def head(n, c="HEAD"): r = subprocess.run(["git", "-C", ROOT, "show", f"{c}:{REL}/{n}"], capture_output=True); return r.stdout if r.returncode == 0 else None
def run(n): return subprocess.run([sys.executable, "-B", n], cwd=H, capture_output=True, text=True)
size = lambda b: (hashlib.md5(b).hexdigest(), len(b))
def gates():
    if os.path.exists(REC): refuse("already published")
    for n in (*SEND, "galaxy_from_lumps_2026.tex", "GFL2N.zenodo.json", "GFL2N_record.json", "build_archive.py", "make_zenodo_text.py", "gfl2n_check.py", "archive_files/README.md", DEC, os.path.basename(__file__)):
        if any(subprocess.run(["git", "-C", ROOT, *c, f"{REL}/{n}"], capture_output=True).returncode for c in (("ls-files", "--error-unmatch"), ("diff", "--quiet", "HEAD", "--"))): refuse(n + " is not committed as on disk")          # git diff, since the archive is kept by git-lfs
    if str(OLD).encode() not in rd(DEC) or TITLE.encode() not in rd(DEC): refuse("the decision does not name the record and the title")
    z, m = rd(SEND[0]), rd("GFL2N.zenodo.json"); a, b, c = run("build_archive.py"), run("make_zenodo_text.py"), run("gfl2n_check.py")
    if a.returncode or "unpacked: ALL GOOD" not in a.stdout or rd(SEND[0]) != z: refuse("the archive does not build again to the same bytes: " + (a.stdout + a.stderr)[-300:])
    if b.returncode or rd("GFL2N.zenodo.json") != m: refuse("the text does not build again")
    if c.returncode or ", 0 wrong" not in c.stdout: refuse("gfl2n_check.py does not hold")
    o, n = head("galaxy_from_lumps_2026.tex", "2ee0b44bc2").decode().split("\n"), rd("galaxy_from_lumps_2026.tex").decode().split("\n"); d = [i + 1 for i, (x, y) in enumerate(zip(o, n)) if x != y]
    if len(o) != len(n) or d != [11, 14, 16]: refuse(f"the source differs from version 1.0 in lines {d}")
    t = " ".join(subprocess.run(["pdftotext", os.path.join(H, SEND[1]), "-"], capture_output=True, text=True).stdout.split())
    if "Version 1.1, 27 December 2026" not in t or "not peer reviewed" not in t or "Crispy" in t or "??" in t or "/" + "Users/" in t: refuse("the PDF is not the version 1.1 build")
    meta = json.loads(m)["metadata"]
    if meta["title"] != TITLE or meta["version"] != "1.1" or "rispy" in json.dumps(meta): refuse("title or version in the text of the record")
    return meta
def publish(meta):
    s = importlib.util.spec_from_file_location("dr4rec1pub", HELP); P = importlib.util.module_from_spec(s); s.loader.exec_module(P); req, D = P.req, P.BASE + "/deposit/depositions"; tok = P.token(); want = {n: size(rd(n)) for n in SEND}
    def ls(i): st, d = req("GET", f"{D}/{i}", tok, tries=6); return ({f["filename"]: (f.get("checksum", "").replace("md5:", ""), f.get("filesize")) for f in d.get("files", [])}, d) if st == 200 else ({}, {})
    if ls(OLD)[0] != {f["name"]: (f["md5"], f["bytes"]) for f in json.loads(rd("GFL2N_record.json"))["files"]}: sys.exit("the live record does not serve version 1.0's files; nothing made")
    st, d = req("POST", f"{D}/{OLD}/actions/newversion", tok, tries=1)
    if st not in (200, 201): sys.exit(f"newversion failed [{st}] {str(d)[:300]}; look before trying again")
    st, dr = req("GET", d["links"]["latest_draft"], tok, tries=6)
    if st != 200 or dr.get("submitted") or str(dr.get("conceptrecid")) != CONCEPT or int(dr["id"]) == OLD: sys.exit(f"not a fresh draft of this record [{st}] {dr.get('id')}")
    i = dr["id"]; print("draft", i, flush=True)
    for f in dr.get("files", []): req("DELETE", f"{D}/{i}/files/{f['id']}", tok, tries=3)
    for n in SEND: req("PUT", f"{dr['links']['bucket']}/{n}", tok, raw=rd(n), ctype="application/octet-stream", tries=2)
    got = ls(i)[0]
    if got != want: sys.exit(f"draft files {got} are not ours; draft {i} left unpublished")
    st, d = req("PUT", f"{D}/{i}", tok, data={"metadata": meta}, tries=4)
    if st not in (200, 201) or d["metadata"].get("title") != meta["title"] or str(d["metadata"].get("version")) != "1.1": sys.exit(f"metadata [{st}] {str(d)[:300]}; draft {i} left unpublished")
    st, p = req("POST", f"{D}/{i}/actions/publish", tok, tries=1)
    if st not in (200, 201, 202): sys.exit(f"publish answered [{st}]; look at deposition {i} BEFORE trying again")
    after = ls(i)[0]; doi = p.get("doi") or p.get("metadata", {}).get("doi"); print(f"PUBLISHED  DOI = {doi}  deposition {i}  read-back equal: {after == want}")
    json.dump(dict(record="GFL2N paper v1.1 (new title only)", deposition_id=int(i), doi=doi, conceptdoi=p.get("conceptdoi"), previous=OLD, title=TITLE, decision=f"{REL}/{DEC}", files=[dict(name=k, md5=v[0], bytes=v[1]) for k, v in sorted(after.items())], read_back_equal=after == want), open(REC, "w"), indent=1)
if __name__ == "__main__":
    if sys.argv[1:] not in (["--check"], ["--publish"]): refuse("say --check or --publish")
    meta = gates(); print("gates passed")
    if sys.argv[1] == "--publish": publish(meta)
