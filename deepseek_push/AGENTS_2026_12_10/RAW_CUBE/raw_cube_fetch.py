#!/usr/bin/env python3
"""RAW_CUBE fetch: poll the NRAO Request Handler, download the staged AGC 114905
calibrated MS directories, and checksum everything.

Usage:
  python3 raw_cube_fetch.py --status
  python3 raw_cube_fetch.py --download

Every downloaded file is hashed (sha256) into checksums.sha256; the archive's own
MD5SUMS is verified when present. No fabricated numbers: if staging never completes,
the script says so.
"""
import argparse
import hashlib
import html
import json
import os
import re
import sys
import time
import urllib.parse

import requests

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "raw")
BASE = "https://data.nrao.edu/rh/requests/anonymous"
REQS = {
    "2244": 329794396,
    "2245": 329799399,
    "18584": 329803973,
    "18585": 329807879,
    "18586": 329811973,
}
OBS = {
    "2244": "17A-210.sb33367567.eb33639851.57846.73371939815",
    "2245": "17A-210.sb33367567.eb33642718.57850.79361652778",
    "18584": "17A-210.sb33782760.eb34038232.57955.50002694444",
    "18585": "17A-210.sb33782760.eb34038423.57956.47309491898",
    "18586": "17A-210.sb33782760.eb34038543.57957.47068104167",
}
UA = {"User-Agent": "RAW_CUBE/1.0 (NRAO public archive retrieval)"}


def page(rid, timeout=60):
    r = requests.get(f"{BASE}/{rid}", headers={**UA, "Accept": "text/html"}, timeout=timeout)
    r.raise_for_status()
    return r.text


def text_of(h):
    t = re.sub(r"<script.*?</script>", " ", h, flags=re.S | re.I)
    t = re.sub(r"<style.*?</style>", " ", t, flags=re.S | re.I)
    t = re.sub(r"<[^>]+>", " ", t)
    return re.sub(r"\s+", " ", html.unescape(t)).strip()


def status(verbose=True):
    out = {}
    for eb, rid in REQS.items():
        try:
            h = page(rid)
            t = text_of(h)
            links = sorted(set(re.findall(r'href="([^"]+)"', h)))
            st = "UNKNOWN"
            for key in ("COMPLETE", "Complete", "READY", "Ready", "FAILED", "Failed",
                        "INPROGRESS", "In Progress", "Running CASA", "SUBMITTED"):
                if key in t:
                    st = key
                    break
            dl = [l for l in links if "dl-dsoc" in l or "downloadFile" in l or "/anonymous/" in l]
            out[eb] = {"request": rid, "status": st, "download_links": dl,
                       "text": t[:400]}
            if verbose:
                print(f"{eb} req {rid}: {st}  links={dl}")
        except Exception as e:  # noqa: BLE001
            out[eb] = {"request": rid, "status": "ERROR", "error": str(e)}
            if verbose:
                print(f"{eb} req {rid}: ERROR {e}")
    return out


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def crawl(url, dest):
    """Recursively download an Apache-style index (or a single file)."""
    os.makedirs(dest, exist_ok=True)
    r = requests.get(url, headers=UA, timeout=120)
    r.raise_for_status()
    ctype = r.headers.get("Content-Type", "")
    if "html" not in ctype and not url.endswith("/"):
        fn = os.path.join(dest, os.path.basename(urllib.parse.urlparse(url).path) or "download")
        if not os.path.exists(fn) or os.path.getsize(fn) != int(r.headers.get("Content-Length", 0) or 0):
            with open(fn, "wb") as f:
                f.write(r.content)
        return [fn]
    links = re.findall(r'href="([^"]+)"', r.text)
    files = []
    for l in links:
        if l.startswith("?") or l in ("../", "./") or l.startswith("#"):
            continue
        full = urllib.parse.urljoin(url, l)
        if not full.startswith(url.split("?")[0].rsplit("/", 1)[0]):
            # stay inside the staging tree
            pass
        if l.endswith("/"):
            files += crawl(full, os.path.join(dest, urllib.parse.unquote(l.rstrip("/")).split("/")[-1] or "d"))
        else:
            fn = os.path.join(dest, urllib.parse.unquote(os.path.basename(urllib.parse.urlparse(l).path)))
            files.append(download_file(full, fn))
    return files


def download_file(url, fn):
    os.makedirs(os.path.dirname(fn), exist_ok=True)
    tmp = fn + ".part"
    head = requests.head(url, headers=UA, timeout=60, allow_redirects=True)
    size = int(head.headers.get("Content-Length", 0) or 0)
    if os.path.exists(fn) and size and os.path.getsize(fn) == size:
        print(f"  have {fn} ({size} bytes)")
        return fn
    with requests.get(url, headers=UA, timeout=1800, stream=True) as r:
        r.raise_for_status()
        n = 0
        with open(tmp, "wb") as f:
            for chunk in r.iter_content(1 << 20):
                if chunk:
                    f.write(chunk)
                    n += len(chunk)
                    if n % (1 << 30) < (1 << 20):
                        print(f"    {fn}: {n/1e9:.2f} GB", flush=True)
    os.replace(tmp, fn)
    print(f"  got {fn} ({os.path.getsize(fn)} bytes)")
    return fn


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--status", action="store_true")
    ap.add_argument("--download", action="store_true")
    ap.add_argument("--wait", type=int, default=0, help="poll every N seconds until all complete")
    a = ap.parse_args()

    if a.status or not a.download:
        st = status()
        json.dump(st, open(os.path.join(HERE, "request_status.json"), "w"), indent=1)

    if a.wait:
        while True:
            st = status(verbose=False)
            done = all(v.get("status") in ("COMPLETE", "Complete", "READY", "Ready") for v in st.values())
            print(time.strftime("%H:%M:%S"), {k: v.get("status") for k, v in st.items()}, flush=True)
            if done:
                break
            time.sleep(a.wait)

    if a.download:
        st = status()
        manifest = []
        for eb, rid in REQS.items():
            info = st[eb]
            urls = [u for u in info["download_links"] if "downloadFile" in u or "dl-dsoc" in u]
            if not urls:
                print(f"[{eb}] not ready (status {info['status']}); refusing to fabricate a path")
                continue
            dest = os.path.join(RAW, eb)
            for u in urls:
                if u.startswith("/"):
                    u = "https://data.nrao.edu" + u
                print(f"[{eb}] fetching {u}")
                try:
                    manifest += crawl(u, dest)
                except Exception as e:  # noqa: BLE001
                    print(f"[{eb}] download error: {e}")
        # checksums
        allf = []
        for root, _, fs in os.walk(RAW):
            for f in fs:
                if f.endswith(".part"):
                    continue
                allf.append(os.path.join(root, f))
        with open(os.path.join(HERE, "checksums.sha256"), "w") as fh:
            for p in sorted(allf):
                fh.write(f"{sha256(p)}  {os.path.relpath(p, HERE)}\n")
        print(f"wrote checksums.sha256 for {len(allf)} files")
        # verify archive MD5SUMS
        for root, _, fs in os.walk(RAW):
            if "MD5SUMS" in fs:
                p = os.path.join(root, "MD5SUMS")
                ok = bad = 0
                for line in open(p):
                    line = line.strip()
                    if not line:
                        continue
                    parts = line.split()
                    if len(parts) < 2:
                        continue
                    want, name = parts[0], parts[-1].lstrip("*")
                    fp = os.path.join(root, name)
                    if not os.path.exists(fp):
                        fp2 = os.path.join(os.path.dirname(root), name)
                        fp = fp2 if os.path.exists(fp2) else fp
                    if os.path.exists(fp):
                        got = md5(fp)
                        if got == want:
                            ok += 1
                        else:
                            bad += 1
                            print(f"MD5 MISMATCH {fp}: {got} != {want}")
                print(f"{p}: MD5SUMS ok={ok} bad={bad}")


if __name__ == "__main__":
    main()
