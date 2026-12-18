#!/usr/bin/env python3
"""WBC14 addendum A (added after the freeze): is any target already published under its Gaia id?

For every target, the DR4 id and the DR3 id (gaiadr4.dr3_neighbourhood, probable match) are searched as exact
strings in the Zenodo records API and the OpenAlex works API (title/abstract/full text where indexed), and in the
text of every Skydex finding (a local checkout of the Skydex findings folder). A positive control (an id known to
appear in a record) is queried first; if the control fails the run stops.

Usage: python3 WBC14_literature.py WBC14_targets.csv DR3_NEIGHBOURHOOD.csv SKYDEX_FINDINGS_DIR CONTROL_ID OUT.csv
"""
import json
import subprocess
import sys
import time
import urllib.parse
from pathlib import Path

import pandas as pd


def get(url):
    for a in range(6):
        r = subprocess.run(["curl", "-s", "-m", "60", "-A", "wbc14-literature-check", url], capture_output=True, text=True).stdout
        try:
            return json.loads(r)
        except json.JSONDecodeError:
            time.sleep(5 * (a + 1))
    return None


def zenodo(s):
    j = get("https://zenodo.org/api/records?size=5&q=" + urllib.parse.quote(f'"{s}"'))
    if j is None:
        return None, ""
    hits = j.get("hits", {}).get("hits", [])
    return j.get("hits", {}).get("total", 0), "; ".join(h.get("doi", "") for h in hits)


def openalex(s):
    j = get("https://api.openalex.org/works?per-page=5&search=" + urllib.parse.quote(f'"{s}"'))
    if j is None:
        return None, ""
    return j.get("meta", {}).get("count", 0), "; ".join(h.get("doi") or h.get("id", "") for h in j.get("results", []))


def main():
    T = pd.read_csv(sys.argv[1])
    N = pd.read_csv(sys.argv[2]).set_index("source_id")
    sky = "\n".join(p.read_text(errors="ignore") for p in Path(sys.argv[3]).rglob("*") if p.is_file() and p.suffix in (".md", ".csv", ".json"))
    ctrl = sys.argv[4]
    cz, _ = zenodo(ctrl)
    print(f"control {ctrl}: zenodo hits {cz}")
    if not cz:
        sys.exit("positive control not found on Zenodo; stopping")
    rows = []
    for t in T.itertuples():
        dr3 = int(N.loc[t.third_sid, "dr3_source_id"]) if t.third_sid in N.index else None
        ids = [str(t.third_sid)] + ([str(dr3)] if dr3 and dr3 != t.third_sid else [])
        r = dict(third_sid=t.third_sid, dr3_source_id=dr3)
        zt, ot, zl, ol, err = 0, 0, [], [], False
        for s in ids:
            z, zd = zenodo(s)
            o, od = openalex(s)
            err |= z is None or o is None
            zt += z or 0; ot += o or 0
            if z: zl.append(zd)
            if o: ol.append(od)
            time.sleep(1.0)
        r.update(zenodo_hits=zt, zenodo_records="; ".join(zl), openalex_hits=ot, openalex_works="; ".join(ol),
                 skydex_hit=any(s in sky for s in ids), lookup_error=err)
        rows.append(r)
        print(t.third_sid, zt, ot, r["skydex_hit"], "ERR" if err else "", flush=True)
    O = pd.DataFrame(rows)
    O.to_csv(sys.argv[5], index=False)
    print(f"zenodo>0 {int((O.zenodo_hits > 0).sum())}; openalex>0 {int((O.openalex_hits > 0).sum())}; "
          f"skydex {int(O.skydex_hit.sum())}; errors {int(O.lookup_error.sum())}")


if __name__ == "__main__":
    main()
