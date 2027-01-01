#!/usr/bin/env python3
"""PRG1: parse the ATNF fetch (criteria section 1; only the listed columns were requested) into the lane's input list.

    python3 -I -B prg1_parse.py <fetched csv-style html> <out csv>

The fetch is ATNF psrcat v2.7.0, style "Long csv with errors", condition exist(PB), columns JName RAJ DecJ GL GB PX
Dist Dist_DM Dist_A PB BinComp Type Assoc Survey. Fields per row (';'): #, PSRJ, ref, RAJ, err, ref, DECJ, err, ref,
Gl, Gb, PX, PX err, ref, DIST, DIST_DM, ref, DIST_A, err, ref, PB, err, ref, BINCOMP, TYPE, ASSOC, SURVEY.
Reads no acceleration, no period derivative. Information only; adopts nothing; no gate word moves.
"""
import csv, re, sys

src, out = sys.argv[1], sys.argv[2]
txt = open(src, encoding="utf-8", errors="replace").read()
body = txt.split("<pre>", 1)[1].split("</pre>", 1)[0]
lines = [l for l in body.splitlines() if re.match(r"^\d+;", l)]
HEAD = ["name", "raj", "decj", "gl_deg", "gb_deg", "px_mas", "px_err_mas", "dist_kpc", "dist_dm_kpc", "dist_a_kpc",
        "dist_a_err_kpc", "pb_days", "bincomp", "type", "assoc", "survey"]


def val(s):
    s = s.strip()
    return "" if s in ("*", "") else s


rows = []
for l in lines:
    f = l.split(";")
    if len(f) < 27:
        raise SystemExit(f"short row: {f[:3]}")
    rows.append([val(f[1]), val(f[3]), val(f[6]), val(f[9]), val(f[10]), val(f[11]), val(f[12]), val(f[14]), val(f[15]),
                 val(f[17]), val(f[18]), val(f[20]), re.sub(r"\[.*?\]", "", val(f[23])), re.sub(r"\[.*?\]", "", val(f[24])),
                 re.sub(r"\[.*?\]", "", val(f[25])), val(f[26])])
with open(out, "w", newline="") as fh:
    fh.write("# PRG1 input: ATNF psrcat v2.7.0, rows with PB, listed columns only (positions, parallax, distances, PB, "
             "companion, type, association, survey). No acceleration or period derivative.\n")
    w = csv.writer(fh); w.writerow(HEAD); w.writerows(rows)
print(len(rows), "rows written to", out)
