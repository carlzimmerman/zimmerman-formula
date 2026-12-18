#!/usr/bin/env python3
"""WBC16 section 1: WDS by host and separation (FROZEN_CRITERIA.md).

Every WDS entry within 60" of either host component (DR4 position propagated from 2017.5 to J2000 with its
DR4 proper motion). An entry matches the target if, for X = the host component nearer the entry's
position, |sep2 - theta_XC| <= max(1.0", 0.15 theta_XC) and |pa2 - PA(X->C)| <= 15 deg.
Entries whose position lies within 3" of C (J2000) are also listed (C as a WDS primary).

Usage: python3 WBC16_wds.py --targets WBC16_targets.csv --stage-a STAGE_A.npz --wds wds.tsv --out WBC16_wds.csv
(wds.tsv: VizieR asu-tsv of B/wds/wds, columns WDS;Disc;Comp;Obs2;pa2;sep2;RAJ2000;DEJ2000)
"""
import argparse
import sys

import numpy as np
import pandas as pd

DT = 2000.0 - 2017.5


def to_j2000(ra, dec, pmra, pmdec):
    d = dec + pmdec * DT / 3.6e6
    r = ra + pmra * DT / 3.6e6 / np.cos(np.radians(dec))
    return r, d


def sep_pa(ra1, de1, ra2, de2):
    r1, d1, r2, d2 = map(np.radians, (ra1, de1, ra2, de2))
    dra = r2 - r1
    s = np.degrees(np.arccos(np.clip(np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) * np.cos(dra), -1, 1))) * 3600
    pa = np.degrees(np.arctan2(np.sin(dra) * np.cos(d2), np.cos(d1) * np.sin(d2) - np.sin(d1) * np.cos(d2) * np.cos(dra))) % 360
    return s, pa


def read_wds(path):
    W = pd.read_csv(path, sep=";", comment="#", skiprows=[1, 2] if False else None, dtype=str, skip_blank_lines=True)
    W = W[W.WDS.str.match(r"^\d{5}[+-]\d{4}$", na=False)].copy()
    hms = W.RAJ2000.str.split(expand=True).astype(float)
    dms = W.DEJ2000.str.strip()
    sgn = np.where(dms.str.startswith("-"), -1.0, 1.0)
    dd = dms.str.replace("+", "", regex=False).str.replace("-", "", regex=False).str.split(expand=True).astype(float)
    W["ra"] = 15 * (hms[0] + hms[1] / 60 + hms[2] / 3600)
    W["dec"] = sgn * (dd[0] + dd[1] / 60 + dd[2] / 3600)
    for k in ("pa2", "sep2"):
        W[k] = pd.to_numeric(W[k], errors="coerce")
    return W.dropna(subset=["ra", "dec"]).reset_index(drop=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--targets", required=True); ap.add_argument("--stage-a", required=True)
    ap.add_argument("--wds", required=True); ap.add_argument("--out", required=True)
    a = ap.parse_args()
    T = pd.read_csv(a.targets, dtype={"third_sid": np.int64, "sid_A": np.int64, "sid_B": np.int64})
    Z = np.load(a.stage_a)
    H = pd.DataFrame({k: Z[k] for k in ("ra", "dec", "pmra", "pmdec")}, index=Z["source_id"].astype(np.int64))
    H = H[~H.index.duplicated()]
    W = read_wds(a.wds)
    print(f"WDS entries with positions: {len(W)}")
    wr, wd = W.ra.values, W.dec.values
    out = []
    for t in T.itertuples():
        hA, hB = H.loc[t.sid_A], H.loc[t.sid_B]
        rA, dA = to_j2000(hA.ra, hA.dec, hA.pmra, hA.pmdec)
        rB, dB = to_j2000(hB.ra, hB.dec, hB.pmra, hB.pmdec)
        rC, dC = to_j2000(t.ra, t.dec, t.pmra, t.pmdec)
        near = (np.abs(wd - dA) < 0.05) & (np.abs(((wr - rA + 180) % 360) - 180) * np.cos(np.radians(dA)) < 0.05)
        cand = W[near]
        sA, _ = sep_pa(rA, dA, cand.ra.values, cand.dec.values)
        sB, _ = sep_pa(rB, dB, cand.ra.values, cand.dec.values)
        sCe, _ = sep_pa(rC, dC, cand.ra.values, cand.dec.values)
        thAC, paAC = sep_pa(rA, dA, rC, dC)
        thBC, paBC = sep_pa(rB, dB, rC, dC)
        matches, nearby, c_primary = [], [], []
        for j, e in enumerate(cand.itertuples()):
            if sCe[j] <= 3.0:
                c_primary.append(f"{e.WDS} {e.Disc.strip()} {str(e.Comp).strip()}")
            if min(sA[j], sB[j]) > 60:
                continue
            X = "A" if sA[j] <= sB[j] else "B"
            th, pa = (thAC, paAC) if X == "A" else (thBC, paBC)
            lab = f"{e.WDS} {e.Disc.strip()} {str(e.Comp).strip()} sep2={e.sep2} pa2={e.pa2}"
            nearby.append(lab)
            if np.isfinite(e.sep2) and np.isfinite(e.pa2):
                dpa = abs(((e.pa2 - pa) + 180) % 360 - 180)
                if abs(e.sep2 - th) <= max(1.0, 0.15 * th) and dpa <= 15:
                    matches.append(f"{lab} vs {X}C {th:.2f}\" {pa:.0f}deg")
        out.append(dict(third_sid=t.third_sid, sid_A=t.sid_A, sid_B=t.sid_B, tier=t.tier, th_AC=thAC, pa_AC=paAC, th_BC=thBC, pa_BC=paBC,
                        n_wds_near_host=len(nearby), CATALOGUED_WDS=len(matches) > 0, wds_match="; ".join(matches),
                        wds_C_primary="; ".join(c_primary), wds_near_host="; ".join(nearby)))
    O = pd.DataFrame(out)
    O.to_csv(a.out, index=False)
    print(f"targets {len(O)}; host has a WDS entry within 60\": {int((O.n_wds_near_host > 0).sum())}; "
          f"CATALOGUED_WDS (sep+PA match): {int(O.CATALOGUED_WDS.sum())}; C within 3\" of a WDS position: {int((O.wds_C_primary != '').sum())}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
