#!/usr/bin/env python3
"""WBC18: take the id, position and magnitude columns out of the full El-Badry+2021 catalogue (Zenodo 4435257,
all_columns_catalog.fits.gz) without unpacking it to disk. Ids go from 64-bit integers straight to text.

Usage: python3 -I wbc18_extract_er21.py all_columns_catalog.fits.gz OUT_DIR
"""
import gzip
import re
import sys
from pathlib import Path

import numpy as np

WANT = ["source_id1", "source_id2", "dr2_source_id1", "dr2_source_id2", "ra1", "dec1", "ra2", "dec2",
        "phot_g_mean_mag1", "phot_g_mean_mag2", "parallax1", "parallax2", "R_chance_align"]
CODE = {"K": ">i8", "J": ">i4", "I": ">i2", "D": ">f8", "E": ">f4", "L": "S1", "B": "u1"}


def header(f):
    cards = {}
    while True:
        b = f.read(2880).decode("ascii")
        for i in range(0, 2880, 80):
            c = b[i:i + 80]
            if c.startswith("END "):
                return cards
            if c[8:10] == "= ":
                v = c[10:].split("/")[0].strip() if "'" not in c else c[10:].split("'")[1].strip()
                cards[c[:8].strip()] = v


def main():
    src, out = sys.argv[1], Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    with gzip.open(src, "rb") as f:
        header(f)
        h = header(f)
        n, w, nf = int(h["NAXIS2"]), int(h["NAXIS1"]), int(h["TFIELDS"])
        fields = []
        for k in range(1, nf + 1):
            m = re.match(r"(\d*)([A-Z])", h[f"TFORM{k}"])
            r, c = int(m.group(1) or 1), m.group(2)
            t = f"S{r}" if c == "A" else CODE[c]
            fields.append((h[f"TTYPE{k}"], t) if c == "A" or r == 1 else (h[f"TTYPE{k}"], t, (r,)))
        dt = np.dtype(fields)
        assert dt.itemsize == w, (dt.itemsize, w)
        miss = [c for c in WANT if c not in dt.names]
        assert not miss, miss
        keep, done, step = [], 0, 20000
        while done < n:
            k = min(step, n - done)
            a = np.frombuffer(f.read(k * w), dtype=dt, count=k)
            keep.append({c: a[c].copy() for c in WANT})
            done += k
    cols = {c: np.concatenate([d[c] for d in keep]) for c in WANT}
    with open(out / "table.tsv", "w") as g:
        g.write("\t".join(WANT) + "\n")
        txt = [[str(v) for v in cols[c].tolist()] for c in WANT]  # python ints and floats: exact
        for row in zip(*txt):
            g.write("\t".join(row) + "\n")
    (out / "nrows.txt").write_text(f"all_columns_catalog.fits.gz header {n} written {len(txt[0])}\n")
    print("PASS" if len(txt[0]) == n else "FAIL", "er21 header", n, "written", len(txt[0]))


if __name__ == "__main__":
    main()
