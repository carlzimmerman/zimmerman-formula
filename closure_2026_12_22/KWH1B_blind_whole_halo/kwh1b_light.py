"""KWH1B light: S_light from CLF5's lenses, errors, company and fit (imported unchanged) with the halos of kwh1b_tables.py. See PLAN.md choice 10, DEPARTURES D1.
python3 -B kwh1b_light.py known | grade | add. known: CLF5's own main-row scores through this path (check c). Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from kwh1b_halos import *; import json
sys.path.insert(0, os.path.join(UP, "CLF5_lone_galaxies_weigh_the_clock")); import clf5_fit as F5; import kwh1b_tables as TB
L = []; BAD = 0; NB, V, NG = F5.NB, F5.V, F5.NG
def P(s=""): print(s, flush=True); L.append(s)
def ck(ok, s):
    global BAD; BAD += not ok; P(("PASS " if ok else "FAIL ") + s)
PAGE = (("WHOLE", 6.3), ("WHOLE", 10.)); ADD = (("HALF", 3.5), ("HALF", 5.), ("HALF", 6.3)); th = dict(WHOLE=.8, HALF=.5)
def put(kind, ft, mu): o, q, inf = TB.load(kind, ft, mu); assert np.isfinite(o).all(); F5._c[(kind, ft, mu)] = o; return q, inf
def table(D, row, keys):
    B = [D.bin(b, 0, row.get("sel"), row.get("src", "0.2"), row.get("scat", .15)) for b in range(NB)]; return B, {k: [F5.model(*k, B[b]["h"]) for b in range(NB)] for k in keys}
def fit(B, row): r = row.get("r", V); return F5.Fit([x["y"] for x in B], [F5.inv(x["C"], x["n"], r) for x in B], r, F5.CP["CO"][row.get("co", 0)], row.get("sA", .15))
mode = sys.argv[1]; D = F5.Data(); c = D.c; ORD = ("ORD", None, None)
ROWS = {"main": {}, "A 1 +- 0.3": dict(sA=.3), "no rings inside 84 kpc": dict(r=V[2:]), "no rings beyond 400 kpc": dict(r=V[:10]), "lone rule 0.6 dex": dict(sel=c["l6"], co=1), "sources behind z + 0.3": dict(src="0.3"), "scatter 0.25 dex": dict(scat=.25)}
if mode == "known":
    P("KWH1B light, known answers: CLF5's halos solved by this program, its rings averaged exactly, main row"); keys = [ORD]
    for ft in FT:
        for k in (("ONE", 1.5), ("ONE", 6.3), ("TERM", 6.3)): put(k[0], ft, k[1]); keys.append((k[0], ft, k[1]))
    B, M = table(D, {}, keys); F = fit(B, {}); o = F(M[ORD]); P(f"     ORDINARY chi-square {o:.2f} (CLF5 48.7)"); J5 = json.load(open(os.path.join(UP, "CLF5_lone_galaxies_weigh_the_clock", "clf5_real.json")))["rows"]["main"]
    for ft in FT:
        a, b, t = (F(M[k]) for k in (("ONE", ft, 1.5), ("ONE", ft, 6.3), ("TERM", ft, 6.3))); s1, s2 = math.sqrt(b - min(o, a)), math.sqrt(t - min(o, t)); w1, w2 = J5[ft]["ONE"][F5.MU1.index(6.3)], J5[ft]["TERM"][0]
        ck(abs(s1 - w1) < .02, f"(c) {ft} ONE 6.3: {s1:.3f}, CLF5 {w1:.3f} (chi-square {b:.2f} and {J5[ft]['chi2'][F5.MU1.index(6.3)]:.2f}; best, at 1.5, {a:.2f} and {J5[ft]['chi2'][F5.MU1.index(1.5)]:.2f})"); ck(abs(s2 - w2) < .02, f"(c) {ft} TERM 6.3: {s2:.3f}, CLF5 {w2:.3f} (chi-square {t:.2f} and {J5[ft]['chi2T'][0]:.2f})")
    P("ALL PASS" if not BAD else f"{BAD} FAIL"); P(END); open(os.path.join(HERE, "kwh1b_light_known.out"), "w").write("\n".join(L) + "\n"); sys.exit(BAD > 0)
assert "ALL PASS" in open(os.path.join(HERE, "kwh1b_light_known.out")).read(); SETS = PAGE if mode == "grade" else PAGE + ADD; Q = {}; out = {}
P("KWH1B light, " + ("the page's own settings, theta 0.8 at 6.3 and 10 per Mpc" if mode == "grade" else "the page's settings and the addition of DEPARTURES D1, theta 0.5 at 3.5, 5 and 6.3 per Mpc") + "; footings apart, never pooled")
for ft in FT:
    for k, mu in SETS: Q[k, ft, mu] = put(k, ft, mu)
MB = 10 ** F5.LB
for k, v in Q.items(): inf = v[1]; near = (F5.LB > 10.2) & (F5.LB < 12.1); P(f"  halos {k[1]} theta {th[k[0]]:g} mu {k[2]:g}: masses with more than one halo at a share {int((inf[:, 2] > 0).sum())}, with a share curve that turns back {int((inf[:, 3] > 0).sum())}, shares asked and not found {int(inf[:, 4].sum())} of {inf.shape[0] * len(XK):,}; found minus asked, largest {inf[:, 6].max():.1e}; largest core alone holds share {inf[near, 0].max():.1f} to {inf[near, 0].min():.1f} for log M_b 10.2 to 12.1")
for nm, row in ROWS.items():
    keys = [ORD] + list(Q); B, M = table(D, row, keys); F = fit(B, row); od = F(M[ORD], True); out[nm] = dict(ORD=od, n=[x["N"] for x in B])
    for ft in FT:
        z = {k: F(M[k], True) for k in Q if k[1] == ft}; pg = [z[("WHOLE", ft, m)]["chi2"] for m in MUS]; allc = [v["chi2"] for v in z.values()]
        for fam, cs in (("page", pg), ("five", allc)):
            if fam == "five" and mode == "grade": continue
            ref = min([od["chi2"]] + cs)
            for k, v in z.items():
                if fam == "page" and k[0] != "WHOLE": continue
                out[nm][f"{ft}|{th[k[0]]:g}|{k[2]:g}|{fam}"] = dict(v, S=math.sqrt(max(v["chi2"] - ref, 0)), ref=ref)
    P(f"  {nm}: ORDINARY {od['chi2']:.1f}; " + "; ".join(f"{k[1]} {th[k[0]]:g}/{k[2]:g} {F(M[k]):.1f}" for k in Q))
h = {b: D.bin(b, 1)["h"][5] for b in range(NB)}
for fam in ("page",) if mode == "grade" else ("page", "five"):
    P(f"\nS_light; it compares with the smaller of ordinary halos and the best of the family: {'the two settings of the page' if fam == 'page' else 'all five settings'}")
    for ft in FT:
        for k, mu in (PAGE if fam == "page" else SETS):
            key = f"{ft}|{th[k]:g}|{mu:g}|{fam}"; s = {nm: out[nm][key]["S"] for nm in ROWS}; w = min(s, key=s.get); P(f"  {ft} theta {th[k]:g} mu {mu:g}: main {s['main']:.2f}; WEAKEST {s[w]:.2f} ({w}); all rows " + ", ".join(f"{v:.2f}" for v in s.values()))
            for nm in dict.fromkeys(("main", w)):
                v = out[nm][key]; i = [int(np.argmin(abs(NG - n))) for n in v["N"]]; X_ = [XK[j] for j in v["X"]]; P(f"      {nm}: chi-square {v['chi2']:.1f}, reference {v['ref']:.1f}, by bin {np.round(v['bin'], 1).tolist()}; N {np.round(v['N'], 2).tolist()}, X {np.round(X_, 1).tolist()}, A {v['A']:.2f}")
                if nm == "main":
                    q = Q[k, ft, mu][0]; g = []
                    for b in range(NB): lm = float((h[b] * F5.LMg).sum() / h[b].sum()) + math.log10(v["N"][b]); j = int(np.argmin(abs(F5.LB - lm))); a = q[j, v["X"][b]]; g.append(f"log M_b {lm:.2f}: core to {a[0]:.0f}, shell {a[1]:.0f} to {a[2]:.0f} kpc, pull at the end of the gap {a[3]:.2f} of the law's" if a[2] > a[0] else f"log M_b {lm:.2f}: core alone to {a[0]:.0f} kpc")
                    P("      the halo of a middling galaxy per bin: " + "; ".join(g))
nm = "kwh1b_light" if mode == "grade" else "kwh1b_light_add"; json.dump(out, open(os.path.join(HERE, nm + ".json"), "w"), indent=0, default=float); P(); P(END); open(os.path.join(HERE, nm + ".out"), "w").write("\n".join(L) + "\n")
