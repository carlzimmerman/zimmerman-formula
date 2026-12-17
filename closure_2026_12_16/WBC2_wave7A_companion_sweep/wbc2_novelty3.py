#!/usr/bin/env python3
"""Multi-table parser for cached VizieR asu-tsv outputs: decides whether candidate C is catalogued."""
import os
import glob, re
from pathlib import Path
import numpy as np, pandas as pd

W = Path(os.environ.get("WBC_WORK", "wbc_work"))  # scratch dir holding the chunk outputs
RAW = W / "novelty_raw"
A = pd.read_csv(W / "wbc2_all_reliable_bound.csv", dtype={"third_sid": "int64", "sid_A": "int64", "sid_B": "int64"})
CATS = {"WDS": "B_wds_wds", "SUPERWIDE": "J_ApJS_247_66", "Tian2020": "J_ApJS_246_4", "ER18": "J_MNRAS_480_4884",
        "ER21": "J_MNRAS_506_2269", "NESSI": "J_AJ_170_91", "Moschella2022": "J_MNRAS_514_1071",
        "GonzalezPayo2023": "J_A+A_670_A102"}


def parse_all(text):
    """return list of (header, rows) for every table block in an asu-tsv file."""
    ls = text.split("\n")
    out = []
    i = 0
    while i < len(ls):
        l = ls[i]
        if l and not l.startswith("#") and "\t" in l:
            # candidate header if a dashes line follows within 2 lines
            j = i + 1
            while j < min(i + 3, len(ls)) and not ls[j].startswith("---"):
                j += 1
            if j < len(ls) and ls[j].startswith("---"):
                header = [c.strip() for c in l.split("\t")]
                rows = []
                k = j + 1
                while k < len(ls) and ls[k].strip() != "" and not ls[k].startswith("#"):
                    cells = ls[k].split("\t")
                    if len(cells) == len(header):
                        rows.append(dict(zip(header, [c.strip() for c in cells])))
                    k += 1
                out.append((header, rows))
                i = k
                continue
        i += 1
    return out


def angsep(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(np.radians, (ra1, dec1, ra2, dec2))
    h = np.sin((d2 - d1) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((r2 - r1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(h, 0, 1)))) * 3600


def parse_sexage(ras, decs):
    def one(s, isra):
        s = s.strip().strip('"')
        parts = re.split(r"[ :]+", s)
        if len(parts) < 2:
            return None
        try:
            if isra:
                h = float(parts[0]); m = float(parts[1]); sec = float(parts[2]) if len(parts) > 2 else 0.0
                return (h + m / 60 + sec / 3600) * 15.0
            sign = -1 if parts[0].startswith("-") else 1
            d = abs(float(parts[0])); m = float(parts[1]); sec = float(parts[2]) if len(parts) > 2 else 0.0
            return sign * (d + m / 60 + sec / 3600)
        except Exception:
            return None
    return one(ras, True), one(decs, False)


def check_cat(tag, catfile, cid, cra, cdec, is_wds):
    fs = glob.glob(str(RAW / f"{tag}_{catfile}.tsv"))
    if not fs:
        return None, "no file"
    text = Path(fs[0]).read_text()
    tables = parse_all(text)
    if not tables:
        return False, "no rows"
    rows = []
    for h, rr in tables:
        rows.extend([(h, r) for r in rr])
    sid = str(int(cid))
    # id match
    for h, r in rows:
        for c, v in r.items():
            if v.strip().strip('"') == sid:
                return True, f"id in {c}"
    # position match (any row coordinate within 3 arcsec of C)
    for h, r in rows:
        for rc in [c for c in h if c.upper() in ("RA_ICRS", "RAJ2000", "RA_DEG", "_RA.ICRS", "RA") or c.upper().startswith("RA")]:
            dc = next((c for c in h if c.upper() in ("DE_ICRS", "DEJ2000", "DE_DEG", "_DE.ICRS", "DE") or c.upper().startswith("DE")), None)
            if dc is None:
                continue
            try:
                if ":" in r[rc] or " " in r[rc].strip().strip('"'):
                    ra, dec = parse_sexage(r[rc], r[dc])
                else:
                    ra, dec = float(r[rc]), float(r[dc])
            except Exception:
                continue
            if ra is None or dec is None:
                continue
            if angsep(ra, dec, cra, cdec) < 3.0:
                return True, f"position matches C ({rc})"
            break
    if is_wds:
        # geometry: secondary position from primary + sep/pa
        for h, r in rows:
            if "WDS" not in r:
                continue
            try:
                ra, dec = parse_sexage(r["RAJ2000"], r["DEJ2000"])
            except Exception:
                continue
            if ra is None:
                continue
            if angsep(ra, dec, cra, cdec) < 3.0:
                return True, f"WDS primary at C ({r['WDS']})"
            for sk, pk in (("sep1", "pa1"), ("sep2", "pa2")):
                try:
                    sep = float(r[sk]); pa = float(r[pk])
                except Exception:
                    continue
                if not (sep > 0 and pa >= 0):
                    continue
                rr = np.radians(ra); dd = np.radians(dec); pos = np.radians(sep / 3600.0)
                d2 = np.arcsin(np.sin(dd) * np.cos(pos) + np.cos(dd) * np.sin(pos) * np.cos(np.radians(pa)))
                ra2 = rr + np.arctan2(np.sin(np.radians(pa)) * np.sin(pos) * np.cos(dd), np.cos(pos) - np.sin(dd) * np.sin(d2))
                if angsep(np.degrees(ra2), np.degrees(d2), cra, cdec) < 3.0:
                    return True, f"WDS secondary matches C ({r.get('WDS')})"
    return False, ""


res = []
for i in range(len(A)):
    r = A.iloc[i]
    tag = f"{r.chunk}_{int(r.pair_id)}"
    rec = dict(chunk=r.chunk, pair_id=int(r.pair_id), third_sid=int(r.third_sid), G=float(r.G), th_min=float(r.th_min),
               sep_AU=float(r.sep_AU), d_pc=float(r.d_pc), bound_ratio=float(r.bound_ratio), dmu=float(r.dmu),
               v_rel=float(r.v_rel), v_esc=float(r.v_esc), M_C=float(r.M_C), ruwe=float(r.ruwe_asa),
               aen=float(r.astrometric_excess_noise_asa), ipd=int(r.ipd_frac_multi_peak_asa),
               ntr=int(r.matched_transits_asa), ra=float(r.ra), dec=float(r.dec),
               sid_A=int(r.sid_A), sid_B=int(r.sid_B))
    for name, cf in CATS.items():
        hit, ev = check_cat(tag, cf, r.third_sid, float(r.ra), float(r.dec), is_wds=(name == "WDS"))
        rec["in_" + name] = hit
        rec["ev_" + name] = ev
    res.append(rec)
    print(i, tag, {k: rec["in_" + k] for k in CATS}, flush=True)
R = pd.DataFrame(res)
R["any_cat"] = R[["in_" + c for c in CATS]].apply(lambda s: s.map(lambda x: bool(x) if isinstance(x, (bool, np.bool_)) else False)).any(axis=1)
R.to_csv(W / "wbc2_novelty3.csv", index=False)
print("catalogued:", R.any_cat.sum(), "not:", (~R.any_cat).sum())
