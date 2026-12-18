#!/usr/bin/env python3
"""ZUD1 reader for the machine-readable Table 2 of Zhou et al. 2026 (ApJ 1009, 5; arXiv 2608.24225).

    python3 -I -B zud1_table.py      -> zud1_availability.out   (column checks only; no residual, no model)

The table is untrusted downloaded data: it is parsed by the byte ranges of its own header, never executed.
"""
import os, sys, math, hashlib

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "raw", "iop", "apjae99dct2_mrt.txt")
RAW_SHA256 = "ad9500d1bce403b8a66f2c224ebdd9d97a628a88ad7112c93ae093f7d175b91c"

# (label, first byte, last byte, kind) copied from the file's own byte-by-byte description
COLS = [("Name", 1, 18, str), ("Type", 20, 30, str), ("ID", 32, 42, str), ("RAoc", 44, 50, float), ("DEoc", 52, 57, float),
        ("RAhi", 59, 65, float), ("DEhi", 67, 72, float), ("gmag", 74, 79, float), ("rmag", 95, 100, float),
        ("mu0g", 116, 121, float), ("reff_as", 137, 142, float), ("ba", 158, 162, float), ("E_ba", 164, 168, float),
        ("e_ba", 170, 174, float), ("f_ba", 176, 176, str), ("W20", 178, 183, float), ("e_W20", 185, 189, float),
        ("W50", 191, 196, float), ("e_W50", 198, 202, float), ("Vhel", 204, 211, float), ("Dist", 218, 223, float),
        ("e_Dist", 225, 229, float), ("logMHI", 231, 234, float), ("e_logMHI", 236, 239, float), ("logMs", 241, 245, float),
        ("E_logMs", 247, 251, float), ("e_logMs", 253, 257, float), ("Reff", 259, 264, float), ("E_Reff", 266, 270, float),
        ("e_Reff", 272, 276, float)]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        h.update(fh.read())
    return h.hexdigest()


def load(path=RAW):
    """rows of the table as dicts; a blank numeric field becomes None."""
    if path == RAW and sha256(path) != RAW_SHA256:
        raise SystemExit("ZUD1: the table on disk is not the file the lane was frozen on")
    lines = open(path, encoding="ascii", errors="replace").read().split("\n")
    seps = [i for i, l in enumerate(lines) if l.startswith("-----")]
    rows = []
    for l in lines[seps[-1] + 1:]:
        if not l.strip():
            continue
        r = {}
        for lab, a, b, kind in COLS:
            s = l[a - 1:b].strip()
            if kind is str:
                r[lab] = s
            else:
                try:
                    r[lab] = float(s)
                except ValueError:
                    r[lab] = None
        r["kind"] = "UDG" if r["Type"].startswith("UDG") else "LSB"
        r["survey"] = "FASHI" if "FASHI" in r["Type"] else "ALFALFA"
        rows.append(r)
    return rows


if __name__ == "__main__":
    out = []

    def P(s=""):
        print(s)
        out.append(str(s))

    rows = load()
    P(f"file sha256 {sha256(RAW)}")
    P(f"rows {len(rows)}")
    for k in ("UDG", "LSB"):
        for sv in ("FASHI", "ALFALFA"):
            P(f"  {k:3s} {sv:7s} {sum(1 for r in rows if r['kind'] == k and r['survey'] == sv)}")
    P("missing values per needed column: " + ", ".join(
        f"{c} {sum(1 for r in rows if r[c] is None)}" for c in ("W20", "e_W20", "W50", "e_W50", "ba", "Dist", "logMHI", "logMs", "Reff", "reff_as")))
    # width columns
    bad = [r for r in rows if r["W50"] is not None and r["W20"] is not None and r["W50"] > r["W20"]]
    P(f"rows with W50 > W20 (impossible for one profile): {len(bad)}")
    d = [rows[i + 1]["W50"] - rows[i]["W50"] for i in range(len(rows) - 1)]
    run = best = 0
    for x in d:
        run = run + 1 if abs(x - 1.0) < 0.005 else 0
        best = max(best, run)
    P(f"longest run of consecutive rows with W50 rising by exactly 1.00 km/s: {best + 1 if best else 0} rows")
    diff = sorted(r["W20"] - r["W50"] for r in rows)
    P(f"W20 - W50 over all rows: min {diff[0]:.2f}, median {diff[len(diff) // 2]:.2f}, max {diff[-1]:.2f} km/s")
    for k in ("UDG", "LSB"):
        dd = sorted(r["W20"] - r["W50"] for r in rows if r["kind"] == k)
        P(f"  {k}: median W20 - W50 {dd[len(dd) // 2]:.2f} km/s, 16-84 % {dd[int(0.16 * len(dd))]:.2f} to {dd[int(0.84 * len(dd))]:.2f}")
    rat = sorted(r["e_W50"] / r["e_W20"] for r in rows if r["e_W20"])
    P(f"e_W50 / e_W20: min {rat[0]:.3f}, median {rat[len(rat) // 2]:.3f}, max {rat[-1]:.3f}")
    P(f"rows with gmag == rmag exactly: {sum(1 for r in rows if r['gmag'] == r['rmag'])}")
    # physical radius against angular radius and distance
    rr = sorted(r["Reff"] / (r["reff_as"] * math.pi / 648000.0 * r["Dist"] * 1e3) for r in rows)
    P(f"Reff[kpc] / (reff[arcsec] x Dist): min {rr[0]:.4f}, median {rr[len(rr) // 2]:.4f}, max {rr[-1]:.4f}")
    # HI-mass and distance conventions
    hh = sorted(r["Vhel"] / r["Dist"] for r in rows)
    P(f"Vhelio / Dist: min {hh[0]:.1f}, median {hh[len(hh) // 2]:.1f}, max {hh[-1]:.1f} km/s/Mpc")
    for sv in ("FASHI", "ALFALFA"):
        h2 = sorted(r["Vhel"] / r["Dist"] for r in rows if r["survey"] == sv and r["Dist"] > 40)
        P(f"  {sv} rows beyond 40 Mpc: median Vhelio / Dist {h2[len(h2) // 2]:.1f} (n {len(h2)})")
    P(f"Dist range {min(r['Dist'] for r in rows):.1f} to {max(r['Dist'] for r in rows):.1f} Mpc")
    P(f"rows with W20 = 0 (no W20 measured): {[r['Name'] + ' ' + r['Type'] for r in rows if r['W20'] == 0]}")
    P(f"rows with W50 = 0: {sum(1 for r in rows if r['W50'] == 0)}")
    P(f"rows with gmag == rmag by type: " + ", ".join(f"{t} {sum(1 for r in rows if r['Type'] == t and r['gmag'] == r['rmag'])} of {sum(1 for r in rows if r['Type'] == t)}" for t in sorted(set(r['Type'] for r in rows))))
    ids = [r["ID"] for r in rows]
    P(f"duplicate IDs {len(ids) - len(set(ids))}; duplicate names {len(rows) - len(set(r['Name'] for r in rows))}")
    P(f"b/a flag = 1 rows: {sum(1 for r in rows if r['f_ba'] == '1')}")
    open(os.path.join(HERE, "zud1_availability.out"), "w").write("\n".join(out) + "\n")
