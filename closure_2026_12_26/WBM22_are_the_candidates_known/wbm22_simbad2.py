"""WBM22 look-up 2, patient form: the Harvard mirror of SIMBAD answers now and then and hangs in between, so wbm22_simbad.py lost whole batches. Same numbers, same two mirrors, nothing else sent, one call at a time; batches of 15 with the well-known star, three light questions a batch, open batches are asked again after a pause, and what came is kept.
argv: hours to go on. Output _external_data/wbm22/simbad.json. Information only; adopts nothing; no gate word moves."""
from wbm22_simbad import *
Q = {"basic": "SELECT i.id, b.main_id, b.otype, b.ra, b.dec, b.pmra, b.pmdec, b.sp_type FROM ident AS i JOIN basic AS b ON b.oid=i.oidref WHERE i.id IN (%s)",
     "types": "SELECT i.id, o.otype AS alltypes FROM ident AS i JOIN otypes AS o ON o.oidref=i.oidref WHERE i.id IN (%s)",
     "names": "SELECT i.id, d.ids FROM ident AS i JOIN ids AS d ON d.oidref=i.oidref WHERE i.id IN (%s)"}
if __name__ == "__main__":
    end = time.time() + 3600 * float(sys.argv[1]); K = numbers(); P = OUT / "simbad_parts.json"; D = json.load(open(P)) if P.exists() else {}
    ids = ["Gaia %s %s" % (d, x) for v in K.values() for x in sorted(v) for d in ("DR3", "DR2")]; B = [ids[j:j + 15] for j in range(0, len(ids), 15)]; todo = [(k, j) for k in Q for j in range(len(B)) if "%s %d" % (k, j) not in D]; print("questions open", len(todo), flush=True)
    while todo and time.time() < end:
        done, miss = 0, 0
        for k, j in list(todo):
            r = None
            for u in M[:1] if done else M:
                r = tap(u, Q[k] % ",".join("'%s'" % x for x in B[j] + [KNOWN]), 45)
                if r: break
            if r and any(x["id"] == KNOWN for x in r): D["%s %d" % (k, j)] = [x for x in r if x["id"] != KNOWN]; todo.remove((k, j)); done += 1; miss = 0; json.dump(D, open(P, "w"))
            else: miss += 1
            if miss > 2 or time.time() > end: break
        print(time.strftime("%H:%M"), "came", done, "still open", len(todo), flush=True)
        if todo and time.time() < end: time.sleep(420)
    if todo: print("SIMBAD stays OPEN: questions without an answer", len(todo)); sys.exit()
    R = {}
    for q, L in D.items():
        for x in L: e = R.setdefault(x["id"], {}); [e.setdefault(a, set()).add(b) if a == "alltypes" else e.__setitem__(a, b) for a, b in x.items()]
    json.dump(dict(url=M[0], open=0, rows=[{a: sorted(b) if isinstance(b, set) else b for a, b in e.items()} for e in R.values()]), open(OUT / "simbad.json", "w"), indent=1); print("finished: numbers found", len(R), "of", len(ids))
