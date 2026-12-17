#!/usr/bin/env python3
"""WBC5 novelty lookups (FROZEN_CRITERIA.md section 5) for a target list.

Input CSV columns: label, sid_C, ra, dec, pmra, pmdec, sid_A, sid_B, ra_A, dec_A, ra_B, dec_B
For each target and lookup the status is MATCH / NO_MATCH / FAILED (a failed lookup is never "no match").
  VizieR (CfA mirror, CDS fallback): WDS, SUPERWIDE, ER21, ER18, Tian+2020  (cone at C covering A and B)
  SIMBAD TAP (CfA mirror, CDS fallback): objects within tol of C; identifier 'Gaia DR3 <id>' / 'Gaia DR2 <id>'
  Gaia DR4 NSS (ESA TAP): resolved_pair (either side), multiplicity, two_body_orbit, acceleration_astro, resolved_pair_orbit
  skydex.org: llms.txt + cached wide-multiple finding pages, grep DR4/DR3/DR2 ids
Also records whether the host A-B pair (A or B positions) appears in each catalogue.
Usage: python3 WBC5_novelty.py targets.csv out.csv --work DIR
"""
import argparse
import glob
import io
import re
import subprocess
import time
from pathlib import Path

import numpy as np
import pandas as pd

VIZ = ["https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", "https://vizier.cds.unistra.fr/viz-bin/asu-tsv"]
SIM = ["https://simbad.cfa.harvard.edu/simbad/sim-tap/sync", "https://simbad.cds.unistra.fr/simbad/sim-tap/sync"]
GAIA = "https://gea.esac.esa.int/tap-server/tap/sync"
CATS = {"WDS": "B/wds/wds", "SUPERWIDE": "J/ApJS/247/66", "ER21": "J/MNRAS/506/2269", "ER18": "J/MNRAS/480/4884",
        "Tian2020": "J/ApJS/246/4"}


def curl(args, timeout=90):
    return subprocess.run(["curl", "-s", "-m", str(timeout)] + args, capture_output=True, text=True).stdout


def angsep(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(np.radians, (ra1, dec1, ra2, dec2))
    h = np.sin((d2 - d1) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((r2 - r1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(h, 0, 1)))) * 3600


def adql(url, q, tries=3):
    for a in range(tries):
        out = curl(["-X", "POST", url, "--data-urlencode", "REQUEST=doQuery", "--data-urlencode", "LANG=ADQL",
                    "--data-urlencode", "FORMAT=csv", "--data-urlencode", "QUERY=" + q])
        if out and not out.lstrip().startswith("<") and not out.lstrip().startswith("{"):
            return pd.read_csv(io.StringIO(out), dtype=str)
        time.sleep(2 + 2 * a)
    return None


def parse_tsv(text):
    """all table blocks of a VizieR asu-tsv response -> list of DataFrames (str)."""
    ls = text.split("\n")
    out, i = [], 0
    while i < len(ls):
        l = ls[i]
        if l and not l.startswith("#") and "\t" in l and i + 2 < len(ls) and ls[i + 2].startswith("--"):
            header = [c.strip() for c in l.split("\t")]
            k, rows = i + 3, []
            while k < len(ls) and ls[k].strip() != "" and not ls[k].startswith("#"):
                cells = [c.strip() for c in ls[k].split("\t")]
                if len(cells) == len(header):
                    rows.append(cells)
                k += 1
            out.append(pd.DataFrame(rows, columns=header))
            i = k
            continue
        i += 1
    return out


def sexa(s, isra):
    s = s.strip().strip('"')
    p = re.split(r"[ :]+", s)
    try:
        if len(p) == 1:
            return float(p[0])
        v = abs(float(p[0])) + float(p[1]) / 60 + (float(p[2]) if len(p) > 2 else 0) / 3600
        if isra:
            return v * 15
        return -v if p[0].startswith("-") else v
    except Exception:
        return np.nan


def coord_pairs(df):
    """(ra, dec) arrays for every RA-like column with a matching DE-like column (same name, ra->de/dec)."""
    cols = set(df.columns)
    res = []
    for c in df.columns:
        if not re.match(r"^_?(RA|ra|Ra)", c) or re.match(r"^_?RAh", c):
            continue
        best = None
        for d in (c.replace("RA", "DE", 1), c.replace("ra", "de", 1), c.replace("RA", "Dec", 1),
                  c.replace("ra", "dec", 1), c.replace("RA", "DEC", 1), c.replace("Ra", "De", 1)):
            if d != c and d in cols:
                best = d
                break
        if best is None:
            continue
        sexag = df[c].astype(str).str.contains(r"\d [0-9]|:").any()
        f = (lambda isra: (lambda v: sexa(v, isra))) if sexag else (lambda isra: (lambda v: pd.to_numeric(v, errors="coerce")))
        ra = df[c].map(f(True)).astype(float).values
        de = df[best].map(f(False)).astype(float).values
        res.append((c, best, ra, de))
    return res


def wds_secondaries(df):
    out = []
    if "WDS" not in df.columns:
        return out
    for _, r in df.iterrows():
        try:
            ra = sexa(r["RAJ2000"], True); dec = sexa(r["DEJ2000"], False)
        except Exception:
            continue
        for sk, pk in (("sep2", "pa2"), ("sep1", "pa1")):
            try:
                sep = float(r[sk]); pa = float(r[pk])
            except Exception:
                continue
            rr, dd, pos = np.radians(ra), np.radians(dec), np.radians(sep / 3600)
            d2 = np.arcsin(np.sin(dd) * np.cos(pos) + np.cos(dd) * np.sin(pos) * np.cos(np.radians(pa)))
            r2 = rr + np.arctan2(np.sin(np.radians(pa)) * np.sin(pos) * np.cos(dd), np.cos(pos) - np.sin(dd) * np.sin(d2))
            out.append((r["WDS"], sk, np.degrees(r2), np.degrees(d2)))
    return out


def vizier(cat, ra, dec, rad, raw):
    for url in VIZ:
        out = curl(["-G", url, "--data-urlencode", f"-source={cat}", "--data-urlencode", f"-c={ra:.7f} {dec:+.7f}",
                    "--data-urlencode", f"-c.rs={rad:.1f}", "--data-urlencode", "-out.all",
                    "--data-urlencode", "-out.add=_RAJ,_DEJ", "--data-urlencode", "-oc.form=d",
                    "--data-urlencode", "-out.max=3000"])
        if out.startswith("#") and "VizieR" in out[:2000]:
            raw.write_text(out)
            return out, url
    return None, None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("targets"); ap.add_argument("out"); ap.add_argument("--work", required=True)
    a = ap.parse_args()
    W = Path(a.work); (W / "viz").mkdir(parents=True, exist_ok=True)
    T = pd.read_csv(a.targets, dtype={"sid_C": np.int64, "sid_A": np.int64, "sid_B": np.int64})
    sky = "\n".join(Path(f).read_text() for f in glob.glob(str(W.parent / "skydex" / "*")) if Path(f).is_file())
    recs = []
    for _, t in T.iterrows():
        ids = {"C": t.sid_C, "A": t.sid_A, "B": t.sid_B}
        tol = 3.0 + np.hypot(t.pmra, t.pmdec) * 17.5 / 1000
        r = dict(label=t.label, sid_C=t.sid_C, tol_arcsec=tol, date=time.strftime("%Y-%m-%d"))
        # DR3 / DR2 ids of C
        n3 = adql(GAIA, f"select source_id,dr3_source_id,angular_distance from gaiadr4.dr3_neighbourhood where source_id={t.sid_C}")
        dr3 = n3.dr3_source_id.iloc[0] if n3 is not None and len(n3) else ""
        n2 = adql(GAIA, f"select dr2_source_id,dr3_source_id from gaiadr3.dr2_neighbourhood where dr3_source_id={dr3}") if dr3 else None
        dr2 = n2.dr2_source_id.iloc[0] if n2 is not None and len(n2) else ""
        r["dr3_id_C"] = dr3; r["dr2_id_C"] = dr2
        cid = {str(t.sid_C), str(dr3), str(dr2)} - {""}
        rad = max(angsep(t.ra, t.dec, t.ra_A, t.dec_A), angsep(t.ra, t.dec, t.ra_B, t.dec_B)) + 15.0
        rad = min(rad, 1200.0)
        for name, cat in CATS.items():
            out, url = vizier(cat, t.ra, t.dec, rad, W / "viz" / f"{t.label}_{name}.tsv")
            if out is None:
                r[name] = "FAILED"; continue
            tabs = parse_tsv(out)
            hitC, hitHost, ev = False, False, []
            for df in tabs:
                for c in df.columns:
                    v = df[c].astype(str).str.strip()
                    if v.isin(cid).any():
                        hitC = True; ev.append(f"id in {c}")
                for c, d, ra, de in coord_pairs(df):
                    s = angsep(ra, de, t.ra, t.dec)
                    sA = angsep(ra, de, t.ra_A, t.dec_A); sB = angsep(ra, de, t.ra_B, t.dec_B)
                    okC = (s < tol) & (s < sA) & (s < sB)  # catalogue star nearer to C than to A or B
                    if okC.any():
                        hitC = True; ev.append(f"pos {c}/{d} {np.nanmin(s[okC]):.2f}\"")
                    if np.nanmin(np.minimum(sA, sB), initial=1e9) < 3.0 + 2.0:
                        hitHost = True
                if name == "WDS":
                    for w, sk, ra2, de2 in wds_secondaries(df):
                        if angsep(ra2, de2, t.ra, t.dec) < tol + 2.0:
                            hitC = True; ev.append(f"WDS {w} {sk} secondary at C")
            r[name] = "MATCH" if hitC else "NO_MATCH"
            r[name + "_ev"] = ";".join(sorted(set(ev)))[:300]
            r[name + "_host_listed"] = hitHost
            r[name + "_nrows"] = int(sum(len(df) for df in tabs))
            r[name + "_mirror"] = "CfA" if "cfa" in url else "CDS"
        # SIMBAD
        sb = None
        for url in SIM:
            q = (f"SELECT main_id,otype,ra,dec,DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{t.ra},{t.dec}))*3600 AS d "
                 f"FROM basic WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{t.ra},{t.dec},{tol / 3600:.6f}))=1")
            sb = adql(url, q)
            if sb is not None:
                r["SIMBAD_mirror"] = "CfA" if "cfa" in url else "CDS"
                idq = " OR ".join(f"id='Gaia {k} {v}'" for k, v in (("DR3", dr3), ("DR2", dr2)) if v)
                si = adql(url, f"SELECT oidref,id FROM ident WHERE {idq}") if idq else pd.DataFrame()
                break
        if sb is None:
            r["SIMBAD"] = "FAILED"
        else:
            hit = len(sb) > 0 or (si is not None and len(si) > 0)
            r["SIMBAD"] = "MATCH" if hit else "NO_MATCH"
            r["SIMBAD_ev"] = ";".join(f"{m}({o},{float(d):.2f}\")" for m, o, d in zip(sb.main_id, sb.otype, sb.d))[:300]
            if si is not None and len(si):
                r["SIMBAD_ev"] += " | ident:" + ";".join(si.id)
        # Gaia DR4 NSS
        L = ",".join(str(v) for v in ids.values())
        nss = {}
        for tab in ("nss_two_body_orbit", "nss_acceleration_astro", "nss_multiplicity"):
            d = adql(GAIA, f"select * from gaiadr4.{tab} where source_id in ({L})")
            nss[tab] = d
        for tab in ("nss_resolved_pair", "resolved_pair_orbit"):
            nss[tab] = adql(GAIA, f"select source_id,source_id_secondary from gaiadr4.{tab} "
                                  f"where source_id in ({L}) or source_id_secondary in ({L})")
        # (a LIKE scan of related_sources over the whole table times out on the ESA TAP; every member of a
        #  multiplicity group has its own row, so the source_id query above covers A, B and C)
        mrel = None
        failed = [k for k, v in nss.items() if v is None]
        r["NSS_failed"] = ";".join(failed)
        ev, link = [], False
        for k, v in nss.items():
            if v is None or not len(v):
                continue
            for _, row in v.iterrows():
                who = [n for n, s in ids.items() if str(s) in (str(row.get("source_id")), str(row.get("source_id_secondary", "")))]
                ev.append(f"{k}:{'/'.join(who)}")
                if k in ("nss_resolved_pair", "resolved_pair_orbit") and "C" in who and len(who) >= 2:
                    link = True
                if k in ("nss_resolved_pair", "resolved_pair_orbit") and "C" in who and len(who) == 1:
                    ev.append("C paired with a non-A/B star")
                if k == "nss_multiplicity":
                    rel = str(row.get("related_sources", ""))
                    ev.append(f"related={rel[:80]}")
                    if (str(t.sid_C) in rel or str(t.sid_C) == str(row.source_id)) and \
                            any(str(ids[x]) in rel or str(ids[x]) == str(row.source_id) for x in "AB"):
                        link = True
        if mrel is not None and len(mrel):
            for _, row in mrel.iterrows():
                ev.append(f"multiplicity(related):{row.source_id}")
                if str(row.source_id) in (str(t.sid_A), str(t.sid_B)):
                    link = True
        r["NSS"] = "FAILED" if failed else ("MATCH" if link else "NO_MATCH")
        r["NSS_ev"] = ";".join(ev)[:300]
        # skydex
        if sky:
            hits = [i for i in cid if i and i in sky]
            r["skydex"] = "MATCH" if hits else "NO_MATCH"; r["skydex_ev"] = "id:" + ";".join(hits)
        else:
            r["skydex"] = "FAILED"
        recs.append(r)
        print(t.label, {k: r.get(k) for k in list(CATS) + ["SIMBAD", "NSS", "skydex"]}, r.get("NSS_ev", ""), flush=True)
    R = pd.DataFrame(recs)
    look = list(CATS) + ["SIMBAD", "NSS", "skydex"]
    R["any_match"] = (R[look] == "MATCH").any(axis=1)
    R["any_failed"] = (R[look] == "FAILED").any(axis=1)
    R.to_csv(a.out, index=False)


if __name__ == "__main__":
    main()
