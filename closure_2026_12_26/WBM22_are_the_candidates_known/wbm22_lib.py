"""WBM22 tools: ask VizieR for rows by Gaia number, in batches that each carry a star known to be in the table. Only Gaia numbers are sent.
Star tables live in _external_data/wbm22, never in this folder. Information only; adopts nothing; no gate word moves."""
import csv, json, re, subprocess, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; REPO = HERE.parents[1]; OUT = REPO / "_external_data" / "wbm22"; OUT.mkdir(exist_ok=True)
URLS = ("https://vizier.idia.ac.za/viz-bin/asu-tsv", "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv")
RULER = re.compile(r"^-+(\t-+)*\s*$")


def stars(): return dict(np.load(REPO / "_external_data" / "wbm20" / "cand338.npz"))


def curl(url, args, wait=100):
    time.sleep(3)                                                         # one call at a time, with a pause: the mirrors are small
    a = [x for k in args for x in ("--data-urlencode", k)]; r = subprocess.run(["curl", "-s", "-m", str(wait), "-A", "star-catalogue-check", url] + a, capture_output=True)
    return r.stdout.decode("utf-8", "replace") if r.returncode == 0 else ""


def rows(text):
    """VizieR's text table as a list of dicts (text only: Gaia numbers never become floats); None if the answer is no table answer at all"""
    if "VizieR" not in text or "QUERY_STATUS=ERROR" in text or "not currently reachable" in text or re.search(r"#RESOURCE=\s*\n", text): return None
    L = text.split("\n"); R = []
    for i, l in enumerate(L):
        if RULER.match(l) and i >= 2:
            h = L[i - 2].split("\t")
            for x in L[i + 1:]:
                if not x.strip() or x.startswith("#"): break
                R.append(dict(zip(h, [v.strip() for v in x.split("\t")])))
    return R


def ask(table, col, ids, out=None, size=85, tries=3):
    """rows of `table` whose `col` is one of `ids`. Each batch also asks for one number the table is known to hold, and is asked again without it coming back. Returns (rows, open batches)."""
    k = None
    for t in range(tries):
        k = rows(curl(URLS[t % 2], ["-source=" + table, "-out=" + col, "-out.max=20", col + "=!="]) or "") or rows(curl(URLS[t % 2], ["-source=" + table, "-out=" + col, "-out.max=20"]) or "")
        k = [r[col] for r in k or [] if r.get(col, "").isdigit()]
        if k: break
    if not k: return [], -1
    known = k[0]; got, bad = [], 0; ids = [str(i) for i in ids]
    for j in range(0, len(ids), size):
        b = ids[j:j + size]
        for t in range(tries):
            r = rows(curl(URLS[t % 2], ["-source=" + table, "-out.max=9999", col + "==," + ",".join(b + [known])] + ["-out=" + (",".join([col] + out) if out else "**")]))
            if r and any(x.get(col) == known for x in r): got += [x for x in r if x.get(col) in b]; break
            time.sleep(2)
        else: bad += 1
    return got, bad
