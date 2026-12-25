"""OPD1: words by the frozen rules from the stored numbers. -> opd1_words.out"""
import json, os; H = os.path.dirname(os.path.abspath(__file__)); L = {"full": (.56, .63), "far": (.68, .75)}; o = []
def g(p, r, f): q = f"{H}/opd1_{p}_{r}_{f}.json"; return json.load(open(q)) if os.path.exists(q) else {}
for f in ("canonical", "alt"):
    m = {p: g(p, "main", f) for p in L}; A = {p: m[p]["MAIN|M21|crowding held"] for p in L}; F = m["full"]["MAIN|M21|fingerprint"]; a2 = m["full"]["MAIN|A20|crowding held"]; k = {p: (L[p][0] - A[p][0]) / A[p][2] for p in L}
    w1 = "RULED OUT" if min(k.values()) >= 3 else "THERE" if min(A[p][0] / A[p][2] for p in L) >= 3 and F[0] >= 2 * F[2] else "CANNOT TELL"; z = [abs(v[0]) / v[2] for v in (A["full"], A["far"], F)]; w2 = "NONE SEEN" if max(z) < 2 else "SOMETHING FOLLOWS THE PULL" if A["full"][0] >= 3 * A["full"][2] else "CANNOT TELL"
    o.append(f"{f}: claim {w1} ({k['full']:.1f} e below, full; {k['far']:.1f}, far). Any pull: {w2} ({z[0]:.1f}, {z[1]:.1f}, {z[2]:.1f} e from 0); at most {(A['full'][0] + 2 * A['full'][2]) / L['full'][1]:.2f} (full) and {(A['far'][0] + 2 * A['far'][2]) / L['far'][1]:.2f} (far) of the claim. A20: {'RULED OUT' if (.46 - a2[0]) / a2[2] >= 3 else 'CANNOT TELL'} ({(.46 - a2[0]) / a2[2]:.1f} e below)")
    for p in L:
        for r in ("rows", "more"):
            for n, v in g(p, r, f).items():
                if "|M21|crowding held" in n: d = (L[p][0] - v[0]) / v[2]; o.append(f"   {f} {p} {n.split('|')[0]:34s} {v[0]:+.2f} +- {v[2]:.2f}, {d:.1f} e below the claim" + ("   FRAGILE" if n[0] == "*" and d < 2 and v[2] <= .25 else ""))
open(H + "/opd1_words.out", "w").write("\n".join(o) + "\n"); print("\n".join(o))
