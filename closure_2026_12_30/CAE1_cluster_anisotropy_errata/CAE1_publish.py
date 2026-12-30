#!/usr/bin/env python3
"""Deposit version 2 (errata only) of CLUSTER_ANISOTROPY_MI_TEST_2026 on Zenodo as a NEW VERSION of record 21104820.

  python3 CAE1_publish.py                 checks only: the gates below; nothing is sent
  python3 CAE1_publish.py --publish       the deposit (irreversible), then the files are read back without the token
  python3 CAE1_publish.py --publish --draft ID     go on with an unpublished draft left by a run that stopped

Gates, all needed: Carl's decision file is in this folder; cae1_check.py passes; the files to upload are the ones
cae1_build.out names (md5); the metadata is version 2 and cites the paper that prompted it. The token is read from the
.env file one folder above the repository and is never printed.
"""
import hashlib
import json
import os
import re
import subprocess
import sys
import time
import urllib.error
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
TOP = os.path.normpath(os.path.join(HERE, "..", ".."))
PAPERS = os.path.join(TOP, "real_research", "papers")
STEM = "CLUSTER_ANISOTROPY_MI_TEST_2026"
BASE = "https://zenodo.org/api"
V1_ID, CONCEPT = 21104820, "21104819"
WHEN = "2026-12-30"
DECISION = "CARLS_DECISION_2026-12-30_CAE1_ZENODO.md"
FILES = [os.path.join(PAPERS, STEM + ".pdf"), os.path.join(PAPERS, STEM + ".md"), os.path.join(HERE, "cae1_check.py")]


def md5(path):
    return hashlib.md5(open(path, "rb").read()).hexdigest()


def token():
    for line in open(os.path.join(TOP, "..", ".env")):
        if line.startswith("ZENODO_ACCESS_TOKEN="):
            return line.split("=", 1)[1].strip().strip('"').strip("'")
    sys.exit("no ZENODO_ACCESS_TOKEN in the .env file")


def req(method, url, tok=None, data=None, raw=None, tries=4):
    headers = {"Authorization": "Bearer " + tok} if tok else {}
    body = None
    if data is not None:
        body, headers["Content-Type"] = json.dumps(data).encode(), "application/json"
    elif raw is not None:
        body, headers["Content-Type"] = raw, "application/octet-stream"
    for n in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, data=body, headers=headers, method=method),
                                        timeout=120) as r:
                t = r.read()
                return r.status, (json.loads(t.decode()) if t.strip().startswith((b"{", b"[")) else t)
        except urllib.error.HTTPError as e:
            if e.code < 500 or n == tries - 1:
                return e.code, e.read().decode(errors="replace")[:400]
        except (urllib.error.URLError, TimeoutError) as e:
            if n == tries - 1:
                return 0, str(e)
        time.sleep(5 * (n + 1))


def gates():
    bad = []
    def gate(name, ok):
        print(("PASS  " if ok else "FAIL  ") + name)
        if not ok:
            bad.append(name)
    gate("Carl's decision file is in this folder", os.path.exists(os.path.join(HERE, DECISION)))
    gate("cae1_check.py passes", subprocess.run([sys.executable, "-I", os.path.join(HERE, "cae1_check.py")],
                                                capture_output=True).returncode == 0)
    out = open(os.path.join(HERE, "cae1_build.out")).read()
    gate("the build passed every check", "ALL CHECKS PASS" in out)
    for p in FILES[:2]:
        m = re.search("wrote " + re.escape(os.path.basename(p)) + r" \d+ bytes, md5 (\w+)", out)
        gate("the " + os.path.splitext(p)[1][1:] + " is the one the build wrote", bool(m) and m.group(1) == md5(p))
    meta = json.load(open(os.path.join(PAPERS, STEM + ".zenodo.json"), encoding="utf-8"))
    gate("the metadata is version 2, begins with the errata paragraph and cites the paper that prompted it",
         meta["version"] == WHEN + "-v2" and meta["description"].startswith("VERSION 2 (" + WHEN + "), ERRATA ONLY")
         and any(r["identifier"] == "10.5281/zenodo.24962904" for r in meta["related_identifiers"]))
    text = open(FILES[1], encoding="utf-8").read()
    gate("the paper carries the block once", text.count("<!-- v2 errata begin -->") == 1
         and text.count("VERSION 2 ERRATA (" + WHEN + ")") == 1)
    meta["publication_date"] = WHEN
    return bad, meta


def main():
    bad, meta = gates()
    if bad:
        sys.exit(f"{len(bad)} gate(s) failed; nothing sent")
    if "--publish" not in sys.argv:
        print("all gates pass; nothing sent (run with --publish to deposit)")
        return 0
    tok = token()
    if "--draft" in sys.argv:
        did = int(sys.argv[sys.argv.index("--draft") + 1])
    else:
        st, d = req("POST", f"{BASE}/deposit/depositions/{V1_ID}/actions/newversion", tok)
        if st not in (200, 201):
            sys.exit(f"new version refused [{st}]: {d}")
        did = int(d["links"]["latest_draft"].rstrip("/").split("/")[-1])
    st, d = req("GET", f"{BASE}/deposit/depositions/{did}", tok)
    if st != 200 or d.get("submitted"):
        sys.exit(f"draft {did} not usable [{st}]")
    print("draft", did)
    for f in d.get("files", []):                       # the copies of version 1's files
        st, r = req("DELETE", f"{BASE}/deposit/depositions/{did}/files/{f['id']}", tok)
        if st not in (200, 204):
            sys.exit(f"could not remove {f['filename']} from the draft [{st}]: {r}")
    for p in FILES:
        st, r = req("PUT", d["links"]["bucket"] + "/" + os.path.basename(p), tok, raw=open(p, "rb").read())
        if st not in (200, 201):
            sys.exit(f"upload of {os.path.basename(p)} failed [{st}]: {r}; draft {did} is left unpublished")
        print("uploaded", os.path.basename(p), r.get("size"), r.get("checksum"))
    st, r = req("PUT", f"{BASE}/deposit/depositions/{did}", tok, data={"metadata": meta})
    if st != 200:
        sys.exit(f"metadata refused [{st}]: {r}; draft {did} is left unpublished")
    st, r = req("GET", f"{BASE}/deposit/depositions/{did}", tok)
    names = sorted(f["filename"] for f in r["files"])
    sums = {f["filename"]: f["checksum"] for f in r["files"]}
    if names != sorted(os.path.basename(p) for p in FILES) or any(sums[os.path.basename(p)] != md5(p) for p in FILES):
        sys.exit(f"the draft's files are not the local ones: {sums}; draft {did} is left unpublished")
    st, pub = req("POST", f"{BASE}/deposit/depositions/{did}/actions/publish", tok, tries=1)
    if st not in (200, 202):
        sys.exit(f"publish refused [{st}]: {pub}; draft {did} is left unpublished")
    doi = pub.get("doi") or pub.get("metadata", {}).get("doi")
    print("PUBLISHED", doi)
    ok = False
    for n in range(8):                                 # read back from outside, without the token
        time.sleep(6)
        st, rec = req("GET", f"{BASE}/records/{did}")
        if st == 200 and isinstance(rec, dict) and rec.get("files"):
            got = {f["key"]: f["checksum"].split(":")[-1] for f in rec["files"]}
            same = all(got.get(os.path.basename(p)) == md5(p) for p in FILES) and len(got) == len(FILES)
            body = {}
            for p in FILES:
                s2, raw = req("GET", f"{BASE}/records/{did}/files/{os.path.basename(p)}/content")
                body[os.path.basename(p)] = s2 == 200 and isinstance(raw, bytes) and hashlib.md5(raw).hexdigest() == md5(p)
            ok = same and all(body.values()) and str(rec.get("conceptrecid")) == CONCEPT
            print("read back without the token:", "checksums equal" if same else f"CHECKSUMS DIFFER {got}",
                  "| downloaded bytes equal" if all(body.values()) else f"| DOWNLOADS DIFFER {body}",
                  "| concept", rec.get("conceptrecid"), "| version", rec["metadata"].get("version"))
            json.dump({"doi": rec.get("doi"), "id": rec.get("id"), "conceptdoi": rec.get("conceptdoi"),
                       "version": rec["metadata"].get("version"), "publication_date": rec["metadata"].get("publication_date"),
                       "files": got, "read_back_equal": ok, "previous_version": "10.5281/zenodo.21104820"},
                      open(os.path.join(HERE, "CAE1_record.json"), "w"), indent=2)
            break
    print("READ BACK EQUAL" if ok else "READ BACK NOT CONFIRMED: look at the record by hand")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
