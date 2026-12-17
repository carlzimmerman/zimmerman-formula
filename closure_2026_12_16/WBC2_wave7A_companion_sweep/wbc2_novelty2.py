#!/usr/bin/env python3
"""Parse the VizieR novelty raw tables and decide whether candidate C is catalogued."""
import os
import json, re, subprocess, time
from pathlib import Path
import numpy as np, pandas as pd

W = Path(os.environ.get("WBC_WORK", "wbc_work"))  # scratch dir holding the chunk outputs
RAW = W / "novelty_raw"; RAW.mkdir(exist_ok=True)
A = pd.read_csv(W / "wbc2_all_reliable_bound.csv", dtype={"third_sid": "int64", "sid_A": "int64", "sid_B": "int64"})
CATS = {"WDS": "B/wds/wds", "SUPERWIDE": "J/ApJS/247/66", "Tian2020": "J/ApJS/246/4", "ER18": "J/MNRAS/480/4884",
        "ER21": "J/MNRAS/506/2269", "NESSI": "J/AJ/170/91", "Moschella2022": "J/MNRAS/514/1071",
        "GonzalezPayo2023": "J/A+A/670/A102"}


def curl(args, timeout=45):
    return subprocess.run(["curl", "-s", "-m", str(timeout), "-G"] + args, capture_output=True, text=True).stdout


def fetch_cat(cat, ra, dec, tag, rs=0.085):
    f = RAW / f"{tag}_{cat.replace('/','_')}.tsv"
    if f.exists() and f.stat().st_size > 200:
        return f.read_text()
    out = curl(["https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", "--data-urlencode", f"-source={cat}",
                "--data-urlencode", f"-c={ra} {dec}", "--data-urlencode", f"-c.rs={int(rs*3600)}",
                "--data-urlencode", "-out.max=80"])
    f.write_text(out)
    return out


def parse_tsv(text):
    ls = text.split("\n")
    i = 0
    while i < len(ls) and (ls[i].startswith("#") or ls[i].strip() == ""):
        i += 1
    if i >= len(ls):
        return None, []
    header = [c.strip() for c in ls[i].split("\t")]
    j = i + 1
    while j < len(ls) and not ls[j].startswith("---"):
        j += 1
    j += 1
    rows = []
    while j < len(ls) and ls[j].strip() != "" and not ls[j].startswith("#"):
        cells = ls[j].split("\t")
        if len(cells) == len(header):
            rows.append(dict(zip(header, [c.strip() for c in cells])))
        j += 1
    return header, rows


def angsep(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(np.radians, (ra1, dec1, ra2, dec2))
    h = np.sin((d2 - d1) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((r2 - r1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(h, 0, 1)))) * 3600


def parse_sexage(ras, decs):
    def one(s, sep):
        s = s.strip().strip('"')
        parts = re.split(r"[ :]+", s)
        if len(parts) < 2:
            return None
        try:
            if sep == 0:  # hours
                h = float(parts[0]); m = float(parts[1]); sec = float(parts[2]) if len(parts) > 2 else 0.0
                return (h + m / 60 + sec / 3600) * 15.0
            sign = -1 if parts[0].startswith("-") else 1
            d = abs(float(parts[0])); m = float(parts[1]); sec = float(parts[2]) if len(parts) > 2 else 0.0
            return sign * (d + m / 60 + sec / 3600)
        except Exception:
            return None
    return one(ras, 0), one(decs, 1)


def matches_c(rows, cid, cra, cdec, header):
    """Return (catalogued_by_id, catalogued_by_position, evidence)."""
    sid = str(int(cid))
    id_cols = [c for c in header if re.search(r"Gaia|Source|ID|source_id", c, re.I)]
    # WDS geometry route
    for r in rows:
        for c in id_cols:
            if r.get(c, "").strip().strip('"') == sid:
                return True, True, f"id in col {c}"
        # any cell equals sid (covers odd column names)
        for c, v in r.items():
            if v.strip().strip('"') == sid:
                return True, True, f"id in col {c}"
    # coordinate route: find RA/Dec columns
    racol = next((c for c in header if c.upper() in ("RA_ICRS", "RAJ2000", "RA_DEG", "RA2000", "_RA.ICRS", "RA")), None)
    decol = next((c for c in header if c.upper() in ("DE_ICRS", "DEJ2000", "DE_DEG", "DE2000", "_DE.ICRS", "DE")), None)
    if racol is None:
        racol = next((c for c in header if c.upper().startswith("RA")), None)
    if decol is None:
        decol = next((c for c in header if c.upper().startswith("DE")), None)
    if racol and decol:
        for r in rows:
            try:
                if ":" in r[racol] or " " in r[racol].strip().strip('"'):
                    ra, dec = parse_sexage(r[racol], r[decol])
                else:
                    ra, dec = float(r[racol]), float(r[decol])
            except Exception:
                continue
            if ra is None or dec is None:
                continue
            if angsep(ra, dec, cra, cdec) < 3.0:
                return True, True, f"position ({racol}) matches C"
    return False, False, ""


def wds_geometry(rows, C):
    """Check whether a WDS entry's secondary position matches C (or its primary does)."""
    for r in rows:
        ra, dec = parse_sexage(r.get("RAJ2000", ""), r.get("DEJ2000", ""))
        if ra is None or dec is None:
            continue
        if angsep(ra, dec, C["ra"], C["dec"]) < 3.0:
            return True, f"WDS {r.get('WDS')} primary at C"
        for sk, pk in (("sep1", "pa1"), ("sep2", "pa2")):
            try:
                sep = float(r.get(sk, "")); pa = float(r.get(pk, ""))
            except Exception:
                continue
            if not (sep > 0 and pa >= 0):
                continue
            # secondary position from primary at PA (deg east of north)
            rr = np.radians(ra); dd = np.radians(dec)
            pos = np.radians(sep / 3600.0)
            d2 = np.arcsin(np.sin(dd) * np.cos(pos) + np.cos(dd) * np.sin(pos) * np.cos(np.radians(pa)))
            ra2 = rr + np.arctan2(np.sin(np.radians(pa)) * np.sin(pos) * np.cos(dd), np.cos(pos) - np.sin(dd) * np.sin(d2))
            ra2d, dec2d = np.degrees(ra2), np.degrees(d2)
            if angsep(ra2d, dec2d, C["ra"], C["dec"]) < 3.0:
                return True, f"WDS {r.get('WDS')} {r.get('Comp','')} secondary sep={sep} pa={pa} matches C"
    return False, ""


def main():
    out = []
    for i in range(len(A)):
        r = A.iloc[i]
        C = dict(chunk=r.chunk, pair_id=int(r.pair_id), third_sid=int(r.third_sid), G=float(r.G), th=float(r.th_min),
                 sep_AU=float(r.sep_AU), d_pc=float(r.d_pc), ratio=float(r.bound_ratio), ruwe=float(r.ruwe_asa) if "ruwe_asa" in r else np.nan,
                 ra=float(r.ra), dec=float(r.dec), sid_A=int(r.sid_A), sid_B=int(r.sid_B))
        tag = f"{r.chunk}_{int(r.pair_id)}"
        rec = dict(C)
        for name, cat in CATS.items():
            txt = fetch_cat(cat, C["ra"], C["dec"], tag)
            header, rows = parse_tsv(txt)
            if header is None:
                rec["n_" + name] = -1; rec["in_" + name] = None; rec["ev_" + name] = "no table"
                continue
            rec["n_" + name] = len(rows)
            if name == "WDS":
                byid, ev = False, ""
                for rr in rows:
                    pass
                hit, ev = wds_geometry(rows, C)
                rec["in_" + name] = hit; rec["ev_" + name] = ev
            else:
                hit, _, ev = matches_c(rows, C["third_sid"], C["ra"], C["dec"], header)
                # also check pair-mate ids
                if not hit:
                    hit2, _, ev2 = matches_c(rows, C["sid_A"], C["ra"], C["dec"], header)
                rec["in_" + name] = hit; rec["ev_" + name] = ev
        out.append(rec)
        print(i, C["chunk"], C["pair_id"], {k: rec["in_" + k] for k in CATS}, flush=True)
    R = pd.DataFrame(out)
    R.to_csv(W / "wbc2_novelty2.csv", index=False)


if __name__ == "__main__":
    main()
