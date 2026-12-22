#!/usr/bin/env python3
"""WIN2: the literature search of versions 1.0 and 1.1 repeated with the ids it did not have. For every published companion whose DR3 or DR2 id differs from its
DR4 id, the older ids are searched as exact strings in the Zenodo records API and the OpenAlex works API. A known id is asked first; without it the run stops.
  python3 -B win2_literature.py      writes win2_literature.csv and win2_literature.out
"""
import concurrent.futures as cf, csv, json, os, subprocess, sys, time, urllib.parse
HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.join(HERE, "..", "..", "..", "closure_2026_12_18")
CONTROL = "1533758183184133120"   # printed in our own live record
rd = lambda p: list(csv.DictReader(open(p, newline="", encoding="utf-8")))


def get(url):
    for a in range(5):
        r = subprocess.run(["curl", "-s", "-m", "40", "-A", "catalogue-check", url], capture_output=True, text=True).stdout
        try: return json.loads(r)
        except json.JSONDecodeError: time.sleep(4 * (a + 1))
    return None


def ask(s):
    z = get("https://zenodo.org/api/records?size=10&q=" + urllib.parse.quote(f'"{s}"')); time.sleep(0.6); o = get("https://api.openalex.org/works?per-page=10&search=" + urllib.parse.quote(f'"{s}"'))
    zh = None if z is None else [(h.get("doi", ""), h["metadata"]["title"][:80]) for h in z.get("hits", {}).get("hits", [])]
    oh = None if o is None else [(h.get("doi") or h.get("id", ""), (h.get("title") or "")[:80]) for h in o.get("results", [])]
    return s, zh, oh


pub = {r["third_sid"]: "262 list" for r in rd(os.path.join(W, "WBC14_wbc13_verification", "WBC14_new_v1_1.csv"))}; pub.update({r["third_sid"]: "98 list" for r in rd(os.path.join(W, "WBC16_wbc15_verification", "WBC16_new.csv"))})
status = {r["dr4_source_id"]: r["status"] for r in rd(os.path.join(HERE, "win2_status.csv"))}; old = {}
for r in rd(os.path.join(HERE, "win2_id_chain.csv")):
    if r["dr4_source_id"] in pub:
        for k, d in (("dr3_source_id", "d43_mas"), ("dr2_source_id", "d32_mas")):
            if r[k] and r[k] != r["dr4_source_id"] and float(r["d43_mas"]) < 1000 and float(r[d] or 0) < 1000: old[r[k]] = r["dr4_source_id"]
c = ask(CONTROL)
if not c[1]: sys.exit("the control id is not found on Zenodo; stopping")
with cf.ThreadPoolExecutor(3) as ex: res = list(ex.map(ask, sorted(old)))
rows = [dict(older_id=s, dr4_source_id=old[s], list=pub[old[s]], status=status[old[s]], zenodo="LOOKUP FAILED" if z is None else "; ".join(f"{a} {b}" for a, b in z), openalex="LOOKUP FAILED" if o is None else "; ".join(f"{a} {b}" for a, b in o)) for s, z, o in res]
with open(os.path.join(HERE, "win2_literature.csv"), "w", newline="") as f: w = csv.DictWriter(f, list(rows[0])); w.writeheader(); w.writerows(rows)
L = [f"control {CONTROL}: {len(c[1])} Zenodo records", f"{len(rows)} older ids of {len({r['dr4_source_id'] for r in rows})} companions searched; failed look-ups {sum('FAILED' in r['zenodo'] + r['openalex'] for r in rows)}"]
L += [f"{r['older_id']} ({r['list']}, {r['status']}): Zenodo [{r['zenodo']}] OpenAlex [{r['openalex']}]" for r in rows if r["zenodo"] or r["openalex"]] or ["no hit for any older id"]
print("\n".join(L)); open(os.path.join(HERE, "win2_literature.out"), "w").write("\n".join(L) + "\n")
