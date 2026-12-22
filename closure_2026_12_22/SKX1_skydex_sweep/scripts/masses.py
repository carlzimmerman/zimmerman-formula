"""Recompute orbit and companion mass from Gaia's own table for every page that states a period, a companion mass and a star mass."""
import collections, json, math, re, sys
W = sys.argv[1]; rows = json.load(open(W + "/data/rows.json")); N = json.load(open(W + "/data/nss.json")); ids = json.load(open(W + "/data/gaia_ids.json")); one = lambda x: re.sub(r"\s+", " ", str(x or "")).strip()
fl = lambda x: float(x) if x not in ("", None) else float("nan"); O = collections.defaultdict(list); src = {r["source_id"]: r for r in N["src"]}
for k in ("orb", "orb_supp"):
    for r in N[k]: O[r["source_id"]].append(r)
def a0(r):
    A, B, F, G = (fl(r[k]) for k in ("a_thiele_innes", "b_thiele_innes", "f_thiele_innes", "g_thiele_innes")); u = (A * A + B * B + F * F + G * G) / 2; v = A * G - B * F; w = u * u - v * v
    return math.sqrt(u + math.sqrt(max(w, 0))) if u == u else float("nan")
def m2(f, m1):   # solve m2^3/(m1+m2)^2 = f (dark companion)
    lo, hi = 0.0, 1000.0
    for _ in range(80):
        mid = (lo + hi) / 2; lo, hi = (mid, hi) if mid ** 3 / (m1 + mid) ** 2 < f else (lo, mid)
    return lo
if __name__ == "__main__":
    kd = re.compile(r"dark|compact|black|neutron|white-dwarf-comp|astrometric", re.I); C = collections.Counter(); out = []
    for r in rows:
        if r["where"] != "page" or r["withdrawn"] or not kd.search(one(r["kind"])) or r["slug"] not in ids or len(ids[r["slug"]]) > 3: continue
        t = one(r["short_description"]) + " | " + one(r["claim"]); C["pages"] += 1; P = [float(x.replace(",", "")) for x in re.findall(r"P(?:_?orb)?\s*(?:=|~|≈)\s*([\d,]+\.?\d*)\s*d", t)]; P += [float(x) * 365.25 for x in re.findall(r"(?:P\s*(?:=|~|≈)\s*|every ~?)([\d.]+)\s*(?:yr|years)", t)]; P += [float(x) for x in re.findall(r"every ~?([\d.]+)\s*(?:d\b|days)", t)] + [float(x) for x in re.findall(r"([\d.]+)-d(?:ay)?\b", t)]
        sol = [(i, s) for i in map(str, ids[r["slug"]]) for s in O.get(i, [])]
        if not sol: C["no orbit in Gaia's tables"] += 1; out.append((r["slug"], "no Gaia orbit", P[:2])); continue
        if not P: C["no period found in the text"] += 1; continue
        d, p, i, s = min((abs(p / fl(s["period"]) - 1), p, i, s) for p in P for i, s in sol); C["period agrees within 2%" if d < 0.02 else "period differs"] += 1; pl = fl(src.get(i, {}).get("parallax", "")); a = a0(s); f = (a / pl) ** 3 / (fl(s["period"]) / 365.25) ** 2 if a == a and pl == pl and pl > 0 else float("nan")
        M1 = re.search(r"M_?1\s*(?:=|~|≈)\s*([\d.]+)", t); M2 = re.search(r"M_?2\s*(?:=|~|≈|>=|>)\s*([\d.]+)", t); D2 = re.search(r"dark ~?([\d.]+)\s*M", t); got = float((M2 or D2).group(1).rstrip(".")) if (M2 or D2) else None; m = m2(f, float(M1.group(1).rstrip("."))) if (M1 and f == f) else None
        out.append((r["slug"], s["solution_type"], round(p, 1), round(fl(s["period"]), 1), "f(M)=%.3f" % f if f == f else "", ("M1", M1.group(1)) if M1 else "", "claimed", got, "mine %.2f" % m if m else ""))
    print(dict(C)); [print(o) for o in out]
