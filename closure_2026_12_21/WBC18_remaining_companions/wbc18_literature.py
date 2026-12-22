#!/usr/bin/env python3
"""WBC18 step 6: is a companion already public under its Gaia id? (WBC14 addendum A, here with the DR2 id as well)

The DR4 id and the nearest DR3 and DR2 ids of every companion, as exact strings, in the Zenodo records search, the OpenAlex
works search and the text of every Skydex finding. Ten ids go into one quoted OR query; a batch with a hit is asked again id by
id. Every batch must be answered. Control: a batch with nine of our ids and one known id must return the known one.
Usage: python3 -I wbc18_literature.py CACHE_DIR SKYDEX_FINDINGS_DIR zenodo|openalex|skydex|table
"""
import json
import math
import re
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from wbc18_common import HERE, WIN1, curl, num, read_csv, write_csv  # noqa: E402

KNOWN = dict(zenodo="4550945633151517952", openalex="4373465352415301632")  # BD+17 3346 C (own record); Gaia BH1


def ids_of():
    best = {}
    for r in read_csv(HERE / "WBC18_id_chain.csv"):
        if r["dr3_source_id"]:
            k = (num(r["d43_mas"]), num(r["d32_mas"]) if r["d32_mas"] else math.inf)
            if r["dr4_source_id"] not in best or k < best[r["dr4_source_id"]][0]:
                best[r["dr4_source_id"]] = (k, r["dr3_source_id"], r["dr2_source_id"])
    out = {}
    for r in read_csv(WIN1 / "win1_candidates_185.csv"):
        s = r["third_sid"]
        out[s] = list(dict.fromkeys(x for x in (s,) + best[s][1:] if x))
    return out


def ask(where, ids):
    """(count, [record labels]) for a quoted OR query, or None."""
    q = " OR ".join(f'"{i}"' for i in ids)
    for a in range(6):
        if where == "zenodo":
            o = curl(["-G", "https://zenodo.org/api/records", "--data-urlencode", "size=10", "--data-urlencode", "q=" + q], 60)
        else:
            o = curl(["-G", "https://api.openalex.org/works", "--data-urlencode", "per-page=10", "--data-urlencode", "search=" + q], 60)
        try:
            j = json.loads(o)
            if where == "zenodo":
                return j["hits"]["total"], [f"{h['doi']} {h['metadata']['title'][:80]}" for h in j["hits"]["hits"]]
            return j["meta"]["count"], [f"{h.get('doi') or h['id']} {(h.get('title') or '')[:80]}" for h in j["results"]]
        except (json.JSONDecodeError, KeyError, TypeError):
            time.sleep(6 * (a + 1))
    return None


def search(cache, where):
    I = ids_of()
    ids = sorted({x for v in I.values() for x in v})
    c = ask(where, ids[:9] + [KNOWN[where]])
    if not c or c[0] < 1:
        sys.exit(f"{where}: known id not found inside a batch; stopping")
    print(where, "control: known id found inside a batch of ten:", c[1][0][:90], flush=True)
    res, bad = {}, 0
    for k in range(0, len(ids), 10):
        b = ids[k:k + 10]
        r = ask(where, b)
        if r is None:
            bad += 1
            res.update({i: None for i in b})
        elif r[0] == 0:
            res.update({i: [0, []] for i in b})
        else:
            for i in b:
                res[i] = ask(where, [i])
                bad += res[i] is None
                time.sleep(1.0)
        time.sleep(1.0)
    (cache / f"{where}.json").write_text(json.dumps(res, indent=0))
    print(where, len(ids), "ids;", bad, "without an answer;", {i: r for i, r in res.items() if r and r[0]})
    return bad


def skydex(cache, folder):
    want = {x: s for s, v in ids_of().items() for x in v}
    tok, hits, n, ctl = re.compile(r"(?<!\d)\d{9,19}(?!\d)"), {}, 0, 0
    for p in sorted(folder.rglob("*")):
        if p.is_file() and p.suffix in (".md", ".csv", ".json"):
            n += 1
            found = set(tok.findall(p.read_text(errors="ignore")))
            ctl += KNOWN["zenodo"] in found
            for i in found & want.keys():
                hits.setdefault(i, []).append(str(p.relative_to(folder)))
    if not ctl:
        sys.exit("skydex: known id (our own entry for BD+17 3346 C) not found; stopping")
    (cache / "skydex.json").write_text(json.dumps(hits, indent=0))
    print("skydex", n, "files read; control: known id found in", ctl, "files;", len(hits), "ids found")
    for i, f in sorted(hits.items()):
        print("  ", i, "->", want[i], f)
    return 0


def main():
    cache, folder, mode = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
    cache.mkdir(parents=True, exist_ok=True)
    if mode == "skydex":
        return skydex(cache, folder)
    if mode in KNOWN:
        return search(cache, mode)
    Z, O, S = (json.loads((cache / f"{k}.json").read_text()) for k in ("zenodo", "openalex", "skydex"))
    rows = []
    for s, v in ids_of().items():
        r = dict(third_sid=s, ids_searched="; ".join(v))
        for k, D in (("zenodo", Z), ("openalex", O)):
            r[k + "_hits"] = "" if any(D[i] is None for i in v) else sum(D[i][0] for i in v)
            r[k + "_works"] = "; ".join(sorted({w for i in v if D[i] for w in D[i][1]}))
        r["skydex_files"] = "; ".join(sorted({f for i in v for f in S.get(i, [])}))
        r["pending"] = "yes" if "" in (r["zenodo_hits"], r["openalex_hits"]) else "no"
        r["already_public"] = "yes" if r["zenodo_hits"] or r["openalex_hits"] or r["skydex_files"] else "no"
        rows.append(r)
    write_csv(HERE / "WBC18_literature.csv", rows)
    print(len(rows), "stars; already public", sum(r["already_public"] == "yes" for r in rows), "; pending", sum(r["pending"] == "yes" for r in rows))
    for r in rows:
        if r["already_public"] == "yes":
            print("  ", {k: v for k, v in r.items() if v not in ("", 0, "no")})
    return 0


if __name__ == "__main__":
    sys.exit(main())
