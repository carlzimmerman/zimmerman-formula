#!/usr/bin/env python3
"""DR4EA1 read-only fetcher for DIRECTORY LISTINGS, checksum/size lists and ESA documentation pages only.
Refuses any URL that is not an HTML index page, a '_*.txt' listing file, a README/documentation page, or a page under
ESA's public DR4 documentation. HEAD requests (no body) are allowed for file sizes. One connection at a time, anonymous
HTTPS, generic User-Agent. Every request is appended to fetch_log.tsv (URL, UTC time, method, status, bytes, sha256).
Pages under 2 MB are saved in fetched/; larger ones keep only their hash and a parsed summary.
  python3 -I -B ea1_fetch_listing.py URL [URL ...]          (GET)
  python3 -I -B ea1_fetch_listing.py --head URL [URL ...]   (HEAD only)
"""
import hashlib, os, re, sys, time, urllib.request, datetime
HERE = os.path.dirname(os.path.abspath(__file__))
UA = "Mozilla/5.0 (compatible; generic-listing-reader)"
ALLOWED = ("https://cdn.gea.esac.esa.int/Gaia/gdr4/", "https://gea.esac.esa.int/archive/documentation/GDR4/")
LOG = os.path.join(HERE, "fetch_log.tsv")


def ok_get(url):
    if not url.startswith(ALLOWED): return False
    if url.startswith(ALLOWED[1]): return url.endswith((".html", "/"))
    if re.fullmatch(r"https://cdn\.gea\.esac\.esa\.int/Gaia/gdr4/\?(prefix=[A-Za-z0-9_=/.-]*&)?delimiter=/(&marker=[^&]*)?", url): return True  # S3-style listing XML
    tail = url.rsplit("/", 1)[-1]
    return url.endswith("/") or (tail.startswith("_") and tail.endswith(".txt")) or re.search(r"(?i)readme|\.(html?|md|txt|pdf)$", tail) and not re.search(r"(?i)\.(parquet|csv|gz|fits|ecsv|vot|zip|bz2|xz)", tail)


def log(row):
    new = not os.path.exists(LOG)
    with open(LOG, "a") as f:
        if new: f.write("utc\tmethod\turl\tstatus\tbytes\tsha256\tsaved_as\n")
        f.write("\t".join(str(x) for x in row) + "\n")


def fname(url):
    return re.sub(r"[^A-Za-z0-9._-]+", "__", url.split("://", 1)[1]).strip("_")[:180] + ("index.html" if url.endswith("/") else "")


def main(args):
    head = args and args[0] == "--head"
    if head: args = args[1:]
    for url in args:
        utc = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        if not url.startswith(ALLOWED) or (not head and not ok_get(url)):
            print("REFUSED", url); log([utc, "REFUSED", url, "-", 0, "-", "-"]); continue
        req = urllib.request.Request(url, method="HEAD" if head else "GET", headers={"User-Agent": UA})
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                st = r.status
                if head:
                    n = r.headers.get("Content-Length", "?"); log([utc, "HEAD", url, st, n, "-", "-"]); print("HEAD", st, n, url); continue
                body = r.read(20_000_000 + 1)
        except Exception as e:
            st = getattr(e, "code", "ERR"); print("FAIL", st, url, str(e)[:120]); log([utc, "HEAD" if head else "GET", url, st, 0, "-", str(e)[:80]]); time.sleep(1); continue
        h = hashlib.sha256(body).hexdigest(); saved = "-"
        if len(body) < 2_000_000:
            saved = "fetched/" + fname(url); open(os.path.join(HERE, saved), "wb").write(body)
        else:
            tmp = os.path.join(os.environ.get("EA1_SCRATCH", "/tmp"), fname(url)); open(tmp, "wb").write(body); saved = "NOT KEPT (>2 MB); scratch copy for parsing"
        log([utc, "GET", url, st, len(body), h, saved]); print("GET", st, len(body), h[:16], saved, url)
        time.sleep(1)


if __name__ == "__main__":
    main(sys.argv[1:])
