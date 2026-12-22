#!/usr/bin/env python3
"""WBC18 addendum B: SIMBAD asked by Gaia name through the Harvard name service (rules in ADDENDUM_B_SIMBAD_BY_NAME.md).

Can only remove stars; it does not complete the SIMBAD step. Resumable: every reply is kept in CACHE_DIR/names_<shard>.json.
Usage: python3 -I wbc18_simbad_name.py CACHE_DIR ask passing|controls|0|1|2      python3 -I wbc18_simbad_name.py CACHE_DIR table
       (passing: only the stars that pass everything else; one name at a time, stops after five failures in a row)
"""
import json
import sys
import time
import urllib.parse
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from wbc18_common import B262, HERE, WIN1, curl, read_csv, write_csv  # noqa: E402

URL = "https://vizier.cfa.harvard.edu/viz-bin/nph-sesame/-oI/S?"
DOUBLE = ("** ", "WDS J", "CCDM J")


def names():
    """Star -> SIMBAD names to ask: every DR3 id and every DR2 id of its chain."""
    N = {}
    for r in read_csv(HERE / "WBC18_id_chain.csv"):
        for k, w in (("dr3_source_id", "Gaia DR3 "), ("dr2_source_id", "Gaia DR2 ")):
            if r[k] and w + r[k] not in N.setdefault(r["dr4_source_id"], []):
                N[r["dr4_source_id"]].append(w + r[k])
    return N


def controls():
    return {r["third_sid"]: r["status"] for r in read_csv(B262 / "WBC14_simbad.csv") if r["status"] not in ("NO_ENTRY", "SIMBAD_PENDING")}


def ask(name):
    """('entry', ids) or ('nothing', []) or None if the service did not answer."""
    for k in range(3):
        r = curl([URL + urllib.parse.quote(name)], 30)
        if "#====Done" in r:
            if "=Simbad" in r and "%J" in r:
                ids = [x[2:].strip() for x in r.split("\n") if x.startswith("%I")]
                return "entry", [x.lstrip(".0123456789 ") if x.startswith(".") else x for x in ids]
            if "othing found" in r:
                return "nothing", []
        time.sleep(3 * (k + 1))
    return None


def main():
    cache, mode = Path(sys.argv[1]), sys.argv[2]
    cache.mkdir(parents=True, exist_ok=True)
    N, C = names(), controls()
    stars = [r["third_sid"] for r in read_csv(WIN1 / "win1_candidates_185.csv")]
    if mode == "ask":
        shard = sys.argv[3]
        f = cache / f"names_{shard}.json"
        A = json.loads(f.read_text()) if f.exists() else {}
        A.update({k: v for g in cache.glob("names_*.json") for k, v in json.loads(g.read_text()).items()})
        ok = {r["third_sid"] for r in read_csv(HERE / "WBC18_verdicts.csv") if r["verdict"] in ("NEW", "PASS_SIMBAD_PENDING")}
        fails = 0
        for s in (list(C) if shard == "controls" else [x for x in stars if x in ok] if shard == "passing" else stars[int(shard)::3]):
            for n in N.get(s, ["Gaia DR3 " + s, "Gaia DR2 " + s]):
                if n not in A:
                    r = ask(n)
                    fails = fails + 1 if r is None else 0
                    if fails == 5:
                        sys.exit(f"{shard}: five names in a row without an answer; {len(A)} answered; stopping " + time.strftime("%H:%M"))
                    if r is not None:
                        A[n] = r
                        f.write_text(json.dumps(A))
                    time.sleep(0.2)
                if A.get(n, ("", 0))[0] == "entry":
                    break  # one entry answers the question
        print(shard, len(A), "names answered", time.strftime("%H:%M"))
        return 0
    A = {k: v for f in cache.glob("names_*.json") for k, v in json.loads(f.read_text()).items()}

    def status(s):
        got = [A.get(n) for n in N.get(s, ["Gaia DR3 " + s, "Gaia DR2 " + s])]
        ids = sorted({i for g in got if g and g[0] == "entry" for i in g[1]})
        dbl = [i for i in ids if i.startswith(DOUBLE)]
        return ("DOUBLE_BY_NAME" if dbl else "ENTRY_BY_NAME" if ids else "NO_ENTRY_BY_NAME" if None not in got else "NO_ANSWER"), dbl, ids
    want = lambda x: x.startswith(("TOI-", "TYC", "HD ", "HIP", "BD", "CD-", "CPD", "2MASS", "UCAC", "LP ", "LSPM", "WDJ", "NAME", "V* "))  # noqa: E731
    R = []
    for s in stars:
        k, dbl, ids = status(s)
        R.append(dict(third_sid=s, by_name=k, double_ids="; ".join(dbl), names="; ".join([i for i in ids if want(i)][:4])))
    write_csv(HERE / "WBC18_simbad_by_name.csv", R)
    K = [dict(third_sid=s, by_position_2026_12_18=w, by_name=status(s)[0], double_ids="; ".join(status(s)[1])) for s, w in C.items()]
    write_csv(HERE / "WBC18_simbad_by_name_control.csv", K)
    d = [r for r in K if r["by_position_2026_12_18"].startswith("CATALOGUED")]
    e = [r for r in K if r not in d]
    n = sum(r["by_name"] == "DOUBLE_BY_NAME" for r in d)
    print("PASS" if n >= 5 else "FAIL", f"control: {n} of {len(d)} doubles that WBC14 found by position come back as doubles by name")
    print(f"completeness: {sum(r['by_name'] in ('ENTRY_BY_NAME', 'DOUBLE_BY_NAME') for r in e)} of {len(e)} other entries that WBC14 found by position are found by name;",
          {k: sum(r["by_name"] == k for r in e) for k in sorted({r["by_name"] for r in e})})
    print("185 stars:", {k: sum(r["by_name"] == k for r in R) for k in sorted({r["by_name"] for r in R})}, [(r["third_sid"], r["double_ids"]) for r in R if r["double_ids"]])
    return 0


if __name__ == "__main__":
    sys.exit(main())
