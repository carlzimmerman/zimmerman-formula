#!/usr/bin/env python3
"""KLG1 arrival check (KLG1_CRITERIA.md section 6 and PRX1 section 0 item 1): size and sha256 of the downloaded file, and
the FITS header's row count, column names, formats and units, compared with the criteria's section 4. Reads only the
bytes (for the hash) and the header; no table data are loaded.
  nice -n 17 python3 -I -B klg1_arrival.py --gz <downloaded .fits.gz> [--fits <gunzipped .fits>]
    -> klg1_arrival.out / .json
kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import argparse, hashlib, json, os, sys
from astropy.io import fits

HERE = os.path.dirname(os.path.abspath(__file__))
ap = argparse.ArgumentParser(); ap.add_argument("--gz", required=True); ap.add_argument("--fits"); a = ap.parse_args()
EXP = dict(name="KiDS_Legacy_NS_unblind_final.fits.gz", bytes=7179531549, rows=40894394,
           read=["RAJ2000", "DECJ2000", "e1", "e2", "weight", "Z_B"], present=["TOMOBIN", "THELI_NAME", "PATCH"])
OUT = []; RES = dict(lane="KLG1", step="arrival check", expected=EXP, departures=[])
def P(s=""): OUT.append(s); print(s, flush=True)
def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 24), b""): h.update(blk)
    return h.hexdigest()
gz = os.path.abspath(a.gz); RES["file"] = os.path.basename(gz); RES["bytes"] = os.path.getsize(gz); RES["sha256_gz"] = sha(gz)
P(f"file {RES['file']}: {RES['bytes']:,} bytes; sha256 {RES['sha256_gz']}")
if RES["file"] != EXP["name"]: RES["departures"].append(f"file name {RES['file']} != {EXP['name']}")
if RES["bytes"] != EXP["bytes"]: RES["departures"].append(f"size {RES['bytes']} != {EXP['bytes']}")
hdr_src = os.path.abspath(a.fits) if a.fits else gz
if a.fits: RES["bytes_fits"] = os.path.getsize(hdr_src); P(f"gunzipped {os.path.basename(hdr_src)}: {RES['bytes_fits']:,} bytes")
with fits.open(hdr_src, memmap=True, lazy_load_hdus=True) as h:
    tab = [i for i, x in enumerate(h) if isinstance(x, fits.BinTableHDU)]
    RES["n_hdu"] = len(h); RES["table_hdus"] = tab
    if len(tab) != 1: RES["departures"].append(f"{len(tab)} binary tables (expected one)")
    hd = h[tab[0]].header; n = int(hd["NAXIS2"]); nc = int(hd["TFIELDS"])
    cols = [(hd.get(f"TTYPE{i}"), hd.get(f"TFORM{i}"), hd.get(f"TUNIT{i}", "")) for i in range(1, nc + 1)]
RES["rows"] = n; RES["columns"] = cols
P(f"table HDU {tab[0]}: {n:,} rows, {nc} columns")
for c in cols: P(f"  {c[0]:<28} {c[1]:<8} {c[2]}")
if n != EXP["rows"]: RES["departures"].append(f"rows {n} != {EXP['rows']}")
up = {str(c[0]).upper(): c for c in cols}
for k in EXP["read"] + EXP["present"]:
    if k.upper() not in up: RES["departures"].append(f"column {k} missing")
# KSY1's col() resolves by upper-case name with fallbacks; print what each of its six reads will pick
PICK = [("RAJ2000", "ALPHA_J2000", "RA"), ("DECJ2000", "DELTA_J2000", "DEC"), ("e1", "BIAS_CORRECTED_E1"), ("e2", "BIAS_CORRECTED_E2"),
        ("weight", "RECAL_WEIGHT", "LFWEIGHT"), ("Z_B", "ZB", "Z_B_BPZ")]
RES["ksy1_col_picks"] = {}
for names in PICK:
    got = next((up[n.upper()][0] for n in names if n.upper() in up), None); RES["ksy1_col_picks"][names[0]] = got
    P(f"  KSY1 col{names} -> {got}")
    if got != names[0] and not (got and got.upper() == names[0].upper()): RES["departures"].append(f"KSY1's reader picks {got} for {names[0]}")
P("departures from criteria section 4: " + ("none" if not RES["departures"] else "; ".join(RES["departures"])))
json.dump(RES, open(os.path.join(HERE, "klg1_arrival.json"), "w"), indent=1)
open(os.path.join(HERE, "klg1_arrival.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if not RES["departures"] else 1)
