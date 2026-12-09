#!/usr/bin/env python3
"""Download one NRAO Request-Handler restored MS tree (Apache index) with path fidelity.

Usage: python3 fetch_eb.py <eb> <base_url_of_ms_dir> [<sha1sums_url>]
"""
import hashlib
import html
import os
import re
import sys
import urllib.parse

import requests

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "raw")
UA = {"User-Agent": "RAW_CUBE/1.0 (NRAO public archive retrieval)"}


def index(url):
    r = requests.get(url, headers=UA, timeout=180)
    r.raise_for_status()
    return r.text


def links(url):
    t = index(url)
    out = []
    for href, name in re.findall(r'<a href="([^"]+)">([^<]*)</a>', t):
        if href.startswith("?") or href.startswith("/") or name in ("Parent Directory",):
            continue
        out.append((href, name))
    return out


def download(url, path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    if os.path.exists(path):
        return path
    tmp = path + ".part"
    with requests.get(url, headers=UA, timeout=3600, stream=True) as r:
        r.raise_for_status()
        with open(tmp, "wb") as f:
            for chunk in r.iter_content(1 << 20):
                if chunk:
                    f.write(chunk)
    os.replace(tmp, path)
    return path


def crawl(base, dest, url=None, rel=""):
    url = url or base
    n = 0
    for href, name in links(url):
        full = urllib.parse.urljoin(url, href)
        # keep inside the MS tree
        if not full.startswith(base):
            continue
        rp = os.path.join(rel, urllib.parse.unquote(name.rstrip("/")))
        if href.endswith("/"):
            n += crawl(base, dest, full, rp)
        else:
            download(full, os.path.join(dest, rp))
            n += 1
            if n % 50 == 0:
                print(f"  {n} files", flush=True)
    return n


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
    print(f"[{eb}] crawling {base}")
    n = crawl(base, dest, rel=os.path.basename(base.rstrip("/")))
    print(f"[{eb}] downloaded/verified {n} files under {dest}")
    if sha_url:
        txt = index(sha_url)
        ok = bad = miss = 0
        for line in txt.splitlines():
            p = line.split()
            if len(p) < 2:
                continue
            want, name = p[0], p[-1]
            if ".ms/" not in name:
                continue
            rel = name.split(".ms/", 1)[1]
            fp = os.path.join(dest, os.path.basename(base.rstrip("/")), rel)
            if not os.path.exists(fp):
                miss += 1
                continue
            got = sha1(fp)
            if got == want:
                ok += 1
            else:
                bad += 1
                print(f"SHA1 MISMATCH {fp}")
        print(f"[{eb}] SHA1SUMS: ok={ok} bad={bad} missing={miss}")


if __name__ == "__main__":
    main()
