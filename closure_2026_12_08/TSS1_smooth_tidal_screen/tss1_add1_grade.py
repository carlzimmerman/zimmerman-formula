"""TSS1 addendum 1 (after the result; information, no word): n 0.6-0.9 over T* 1e-26 to 1e-24, both footings.
Reads tss1_{sun,bins,g2}_add1.json. A point meets all iff bins p >= 0.05, Q2 <= Hees and <= Park, planets <= lines, and the
pooled gamma is in Arm A's band on BOTH the 4 and the 16 populations. SPARC is not a condition here (SGS1: SPARC's own grader
does not bind these T*); the proxy primary margin is printed beside.   python3 -I -B tss1_add1_grade.py"""
import json, os, math
from scipy.stats import chi2 as C2
H = os.path.dirname(os.path.abspath(__file__)); L = lambda n: json.load(open(os.path.join(H, f"tss1_{n}_add1.json")))
S, B, G = L("sun"), L("bins"), L("g2")
BAND = {"canonical": (1.1614, 1.1814), "alt": (1.1917, 1.2267)}; TL = S["T_line"]; out = []; MEET = {}
def P(s): print(s); out.append(s)
for f in ("canonical", "alt"):
    MEET[f] = []
    P(f"== [{f}] band {BAND[f]}")
    for n in (0.6, 0.7, 0.8, 0.9):
        P(f"-- n {n}: Cassini (Hees) edge {S['edge'][f][repr(n)]['T']:.4g}")
        rows = sorted([v for v in B["points"].values() if v["f"] == f and v["n"] == n], key=lambda v: v["T"])
        for v in rows:
            k = f"{f}|{n!r}|{v['T']!r}"; s = S["points"][k]; g = G["points"][k]; p = float(C2.sf(v["chi2"], 7)); wp = max(s["planets"].values())
            i4 = BAND[f][0] <= g["mean"] <= BAND[f][1]; i16 = BAND[f][0] <= g["ext"] <= BAND[f][1]
            ok = p >= 0.05 and s["hees"] <= 1 and s["park"] <= 1 and wp <= 1 and i4 and i16
            if ok: MEET[f].append((n, v["T"]))
            P(f"   T* {v['T']:.4g}{' (edge)' if v['tag'] == 'cassini_edge' else ''}: chi2 {v['chi2']:.2f} p {p:.3f} | Hees {s['hees']:.3f} Park {s['park']:.3f} | planet {wp:.2g} | "
              f"gamma4 {g['mean']:.4f}{'*' if i4 else ' '} gamma16 {g['ext']:.4f}{'*' if i16 else ' '} | proxy SPARC T*/floor {v['T'] / (TL[f] * 9 ** (1 / n)):.3g}{'  <== ALL' if ok else ''}")
both = sorted(set(MEET["canonical"]) & set(MEET["alt"])) if False else None
P(f"\nmeets all, canonical: {[(n, f'{T:.4g}') for n, T in MEET['canonical']]}")
P(f"meets all, alt: {[(n, f'{T:.4g}') for n, T in MEET['alt']]}")
common = sorted({n for n, _ in MEET["canonical"]} & {n for n, _ in MEET["alt"]})
P(f"n meeting all on both footings (each at its own T*): {common}; same (n, T*) on both: {sorted(set(MEET['canonical']) & set(MEET['alt']))}")
open(os.path.join(H, "tss1_add1_grade.out"), "w").write("\n".join(out) + "\n"); json.dump(MEET, open(os.path.join(H, "tss1_add1_grade.json"), "w"), indent=1)
