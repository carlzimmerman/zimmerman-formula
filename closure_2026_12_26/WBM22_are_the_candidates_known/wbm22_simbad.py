"""WBM22 look-up 2: SIMBAD by Gaia number, at one of the two official mirrors (Strasbourg has taken its own server offline). Sends Gaia numbers of the 338 and nothing else, in batches of 40 that each carry a well-known star; one call at a time.
argv: wait (tries both mirrors every ten minutes until one answers, then asks) | numbers (counts only, sends nothing). Star tables stay in _external_data/wbm22. Information only; adopts nothing; no gate word moves."""
from wbm22_numbered import *
M = ("https://simbad.cfa.harvard.edu/simbad/sim-tap/sync", "https://simbad.idia.ac.za/simbad/sim-tap/sync"); KNOWN = "Gaia DR3 4472832130942575872"      # Barnard's star


def tap(url, q, wait=90):
    time.sleep(3); r = subprocess.run(["curl", "-s", "-L", "-m", str(wait), "-A", "star-catalogue-check", url, "--data-urlencode", "request=doQuery", "--data-urlencode", "lang=adql", "--data-urlencode", "format=tsv", "--data-urlencode", "query=" + q], capture_output=True); t = r.stdout.decode("utf-8", "replace")
    if r.returncode or "\t" not in t.split("\n")[0]: return None
    h, *L = [[x.strip().strip('"') for x in l.split("\t")] for l in t.strip().split("\n")]; h = [x.split(".")[-1] for x in h]; return [dict(zip(h, l)) for l in L]


def numbers():
    """star -> every Gaia number it has had: the ones known to us, and those of catalogue rows that stand within 1 arcsec of it. In a table with several columns of numbers the place belongs to the column in which rows of stars with a known number show that number (at least two rows, all in the same column); else the table is left out here."""
    K = known_numbers(); K0 = {i: set(v) for i, v in K.items()}; used = []
    for t, h in json.load(open(OUT / "numbered_hits.json")).items():
        D = json.load(open(N / (t.replace("/", "_") + ".json")))["numbers"]; both = [(i, int(k)) for i, e in h.items() for k, how in e.items() if how.startswith("both")]
        col = [c for c in D if len(D) == 1 or (len(both) > 1 and all(D[c][k] in K0[i] for i, k in both))]
        for i, e in h.items():
            for k, how in e.items():
                if how.startswith("place") and float(how.split()[1]) < 1: [K[i].add(D[c][int(k)]) for c in col if len(D[c][int(k)]) > 15]
        used += [t] if col else []
    return K


if __name__ == "__main__":
    K = numbers(); print("stars", len(K), "with a number other than DR4's", sum(len(v) > 1 for v in K.values()), "numbers", sum(map(len, K.values())), "| stars with a number that is good in DR3 or DR2", len({i for i, v in K.items() if len(v) > 1} | {i for d in ("dr3", "dr2") for i, r in json.load(open(OUT / ("numbers_%s.json" % d))).items() if i in K and isinstance(r, list) and r}), flush=True)
    if sys.argv[1] == "numbers": sys.exit()
    test = "SELECT i.id, b.main_id, b.otype FROM ident AS i JOIN basic AS b ON b.oid=i.oidref WHERE i.id='%s'" % KNOWN; url = None
    for n in range(90):
        for u in M:
            r = tap(u, test, 60)
            if r and r[0].get("main_id"): url = u; print("answers:", u, r[0]["main_id"], time.strftime("%H:%M"), flush=True); break
        if url: break
        time.sleep(600)
    if not url: print("SIMBAD stays OPEN: no mirror answered"); sys.exit()
    ids = ["Gaia %s %s" % (d, x) for v in K.values() for x in sorted(v) for d in ("DR3", "DR2")]; got, bad = [], 0
    for j in range(0, len(ids), 40):
        q = "SELECT i.id, b.main_id, b.otype, b.ra, b.dec, b.pmra, b.pmdec, b.sp_type, d.ids, o.otype AS alltypes FROM ident AS i JOIN basic AS b ON b.oid=i.oidref JOIN ids AS d ON d.oidref=b.oid LEFT JOIN otypes AS o ON o.oidref=b.oid WHERE i.id IN (%s)" % ",".join("'%s'" % x for x in ids[j:j + 40] + [KNOWN])
        for t in range(3):
            r = tap(url, q)
            if r and any(x["id"] == KNOWN for x in r): got += [x for x in r if x["id"] != KNOWN]; break
        else: bad += 1; print("batch", j // 40, "OPEN", flush=True)
    json.dump(dict(url=url, open=bad, rows=got), open(OUT / "simbad.json", "w"), indent=1); print("finished: batches open", bad, "numbers found", len({x["id"] for x in got}), "of", len(ids))
