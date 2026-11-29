#!/usr/bin/env python3
"""Read a published Zenodo record back from the public API (no token) and compare its files with the local ones.
Usage: python3 fbc1_zenodo_readback.py RECORD_ID
Prints one line per file and a final line; exit 0 only if the record is published, open, and both files' size and md5
equal the local files. kappa = 1/2 FITTED; not theory closed. Adopts nothing."""
import hashlib, json, os, sys, urllib.request

H = os.path.dirname(os.path.abspath(__file__))
LOCAL = ["FBC1_form_b_lean_certificate_2026.pdf", "FBC1_form_b_lean_certificate_supplement_2026.zip"]


def main():
    rec = sys.argv[1]
    req = urllib.request.Request(f"https://zenodo.org/api/records/{rec}", headers={"Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=120) as r:
        d = json.loads(r.read().decode())
    md = d.get("metadata", {})
    files = {}
    for f in d.get("files", []):
        name = f.get("key") or f.get("filename")
        files[name] = (f.get("size") or f.get("filesize"), (f.get("checksum") or "").replace("md5:", ""))
    ok = True
    for n in LOCAL:
        blob = open(os.path.join(H, n), "rb").read()
        want = (len(blob), hashlib.md5(blob).hexdigest())
        got = files.get(n)
        same = got == want
        ok = ok and same
        print(f"{'EQUAL ' if same else 'DIFFERS'} {n}: local {want[0]} B md5 {want[1]}; record {got}")
    extra = sorted(set(files) - set(LOCAL))
    state = d.get("status") or d.get("state")
    access = md.get("access_right")
    print(f"title: {md.get('title')}")
    print(f"version {md.get('version')}; status {state}; access {access}; doi {d.get('doi') or md.get('doi')}; "
          f"concept doi {d.get('conceptdoi')}; publication date {md.get('publication_date')}; extra files {extra}")
    ok = ok and not extra and access == "open"
    print("READBACK " + ("OK" if ok else "FAILED"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
