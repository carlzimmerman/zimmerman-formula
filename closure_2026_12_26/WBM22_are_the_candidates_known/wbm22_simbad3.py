"""WBM22 look-up 3: the names first. wbm22_simbad2.py asked for the types first, which the mirror that answers never gives in that form, and gave up before it came to the names. Same Gaia numbers, same two mirrors, nothing else sent, one call at a time.
argv: test (one well-known star) | names | types. Information only; adopts nothing; no gate word moves."""
from wbm22_simbad2 import *
Q["types"] = "SELECT i.id, a.otypes AS alltypes FROM ident AS i JOIN alltypes AS a ON a.oidref=i.oidref WHERE i.id IN (%s)"
U = [u for u in M if "idia" in u][0]
if __name__ == "__main__":
    if sys.argv[1] == "test":
        t = time.time(); r = tap(U, Q["types"] % ("'%s'" % KNOWN), 40); print("types", len(r or []), str(r)[:200], "%.0f s" % (time.time() - t)); sys.exit()
    k = sys.argv[1]; K = numbers(); P = OUT / "simbad_parts.json"; D = json.load(open(P)); ids = ["Gaia %s %s" % (d, x) for v in K.values() for x in sorted(v) for d in ("DR3", "DR2")]; B = [ids[j:j + 15] for j in range(0, len(ids), 15)]; end = time.time() + float(sys.argv[2]) if len(sys.argv) > 2 else 1e18; miss = 0
    for j in range(len(B)):
        if "%s %d" % (k, j) in D or time.time() > end or miss > 4: continue
        r = tap(U, Q[k] % ",".join("'%s'" % x for x in B[j] + [KNOWN]), 40)
        if r and any(x["id"] == KNOWN for x in r): D["%s %d" % (k, j)] = [x for x in r if x["id"] != KNOWN]; json.dump(D, open(P, "w")); miss = 0
        else: miss += 1
        time.sleep(.5)
    print(k, "answered", sum(x.startswith(k + " ") for x in D), "of", len(B))
