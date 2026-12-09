#!/usr/bin/env python3
"""Fast parallel downloader for one NRAO staged MS tree (range requests, files in parallel).

Usage: python3 fetch_eb_fast.py <eb> <base_url_of_ms_dir> [<sha1sums_url>]
"""
import hashlib
import os
import re
import sys
import time
import urllib.parse
from concurrent.futures import ThreadPoolExecutor, as_completed

import requests

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "raw")
UA = {"User-Agent": "RAW_CUBE/1.0 (NRAO public archive retrieval)"}
CHUNK = 32 << 20
FILE_WORKERS = 4          # files at once
CHUNK_WORKERS = 8         # connections per large file


def index(url):
    r = requests.get(url, headers=UA, timeout=180)
    r.raise_for_status()
    return r.text


def listing(url):
    t = index(url)
    out = []
    for href, name in re.findall(r'<a href="([^"]+)">([^<]*)</a>', t):
        if href.startswith("?") or href.startswith("/") or name == "Parent Directory":
            continue
        out.append((href, name))
    return out


def size_of(url):
    h = requests.head(url, headers=UA, timeout=60, allow_redirects=True)
    return int(h.headers.get("Content-Length", 0) or 0)


def dl_range(url, fn, s, e):
    for attempt in range(4):
        try:
            r = requests.get(url, headers={**UA, "Range": f"bytes={s}-{e}"}, timeout=900)
            if r.status_code not in (200, 206):
                raise IOError(f"HTTP {r.status_code}")
            with open(fn, "r+b") as f:
                f.seek(s)
                f.write(r.content)
            return len(r.content)
        except Exception:
            if attempt == 3:
                raise
            time.sleep(2 * (attempt + 1))


def download(url, fn):
    done = fn + ".done"
    if os.path.exists(done):
        return fn
    size = size_of(url)
    os.makedirs(os.path.dirname(fn), exist_ok=True)
    if size < 4 * CHUNK:
        r = requests.get(url, headers=UA, timeout=1800)
        r.raise_for_status()
        with open(fn, "wb") as f:
            f.write(r.content)
    else:
        with open(fn, "wb") as f:
            f.truncate(size)
        ranges = [(s, min(s + CHUNK - 1, size - 1)) for s in range(0, size, CHUNK)]
        with ThreadPoolExecutor(CHUNK_WORKERS) as ex:
            list(ex.map(lambda se: dl_range(url, fn, se[0], se[1]), ranges))
        if os.path.getsize(fn) != size:
            raise IOError(f"{fn}: bad size")
    open(done, "w").write(str(size))
    return fn


def collect(base, url=None, rel=""):
    url = url or base
    out = []
    for href, name in listing(url):
        full = urllib.parse.urljoin(url, href)
        if not full.startswith(base):
            continue
        rp = os.path.join(rel, urllib.parse.unquote(name.rstrip("/")))
        if href.endswith("/"):
            out += collect(base, full, rp)
        else:
            out.append((full, rp))
    return out


def sha1(path):
    h = hashlib.sha1()
    with open(path, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def main():
    eb, base = sys.argv[1], sys.argv[2]
    sha_url = sys.argv[3] if len(sys.argv) > 3 else None
    dest = os.path.join(RAW, eb)
    msname = os.path.basename(base.rstrip("/"))
    print(f"[{eb}] collecting file list", flush=True)
    files = collect(base, rel=msname)
    print(f"[{eb}] {len(files)} files", flush=True)

    def job(item):
        url, rel = item
        return download(url, os.path.join(dest, rel))

    with ThreadPoolExecutor(FILE_WORKERS) as ex:
        futs = [ex.submit(job, it) for it in files]
        n = 0
        for f in as_completed(futs):
            n += 1
            if n % 20 == 0:
                print(f"[{eb}] {n}/{len(files)} files", flush=True)
    print(f"[{eb}] downloads done", flush=True)

    if sha_url:
        txt = index(sha_url)
        ok = bad = miss = 0
        for line in txt.splitlines():
            p = line.split()
            if len(p) < 2 or ".ms/" not in p[-1]:
                continue
            want, name = p[0], p[-1]
            rel = name.split(".ms/", 1)[1]
            fp = os.path.join(dest, msname, rel)
            if not os.path.exists(fp):
                miss += 1
                continue
            if sha1(fp) == want:
                ok += 1
            else:
                bad += 1
                print(f"SHA1 MISMATCH {fp}")
        print(f"[{eb}] SHA1SUMS ok={ok} bad={bad} missing={miss}", flush=True)


if __name__ == "__main__":
    main()
