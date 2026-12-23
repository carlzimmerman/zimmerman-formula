"""CKP1 ROOM, the joint table and the words. Reads room_light_real.json, pairs.jsonl, room_clusters.json; no new fit, no replay. python3 -B room_joint.py [early]"""
from room_pairs import *; HERE = ME; LG = []; R1S = (30., 50., 100., 170., 300.); GS = (0., 1., 2., 2.5, 3., 4., 6.); MID = (10.5, 10.85, 11.1, 11.35)
def P(s=""): print(s, flush=True); LG.append(s)
LI = json.load(open(HERE + "/room_light_real.json")); O = stored(); CL = json.load(open(HERE + "/room_clusters.json")); early = "early" in sys.argv; MS = os.path.join(REPO, "_external_data", "ckp1_melt"); sg = lambda y: math.copysign(abs(y) ** .5, y)
def melt(f, k):
    """MELT's replays of a pushing core (its own program), for a check"""
    o = {}
    for n in FRN:
        p = f"{MS}/{f}_{n.replace(' ', '-')}_0.0_1.0_core:{k}.json"
        if os.path.exists(p): o[f, n, "melt", k, 1., 1.] = json.load(open(p))
    return o
def S_(s, part=True): return grade(O, s, part=part)[0][0] if (s[0], "main", s[1], s[2], s[3], 1.) in O else None
# ---- the pairs' own table
P("Lone pairs: errors beyond no slow fall, weakest row; two quick forecast rows (all six in brackets where they were run)"); PT = {}
def full(s): return all((s[0], n, s[1], s[2], s[3], 1.) in O for n in FRN)
for f in FT:
    for kd in ("all", "FIXED", "SCALED"):
        for s in sorted({k[:1] + k[2:5] for k in O if k[0] == f and k[2] == kd and k[4] > 0}, key=lambda s: (s[3], s[2])):
            v = S_(s); PT[s] = grade(O, s)[0][0] if full(s) else v; P(f"  {f} {kd} R1 {s[2]:g} share {s[3]:g}: {v:.2f}" + (f" [{PT[s]:.2f}]" if full(s) else ""))
for f in FT:
    for k, r in (("100-kpc", 100.), ("300-kpc", 300.), ("4-r_M", 0.)):
        m = melt(f, k)
        if len(m) == 4: O.update(m); P(f"  MELT's program, {f}, core {k} pushes in full: {grade(O, (f, 'melt', k, 1.))[0][0]:.2f}")
def curve(f, kd, q=1.):
    a = sorted((s[2], v) for s, v in PT.items() if s[0] == f and s[1] == kd and s[3] == q); return np.array([0.] + [x[0] for x in a]), np.array([0.] + [max(x[1], 0) for x in a])
def Sq(f):
    a = sorted((s[3], v) for s, v in PT.items() if s[0] == f and s[1] == "all"); return np.array([0.] + [x[0] for x in a]), np.array([0.] + [max(x[1], 0) for x in a])
def Nbar(f, k): return float(np.exp(np.interp(10.8, MID, np.log(LI["rows"][f]["main"]["R"][k]["N"]))))
def largest(x, y, lim):
    g = np.linspace(0, x[-1], 2001); v = np.interp(g, x, y) <= lim; return float(g[-1]) if v.all() else float(g[np.argmin(v)])
J = {}
for f in FT:
    L = LI["weak"][f]; q, sq = Sq(f); P(f"\n{f}. All charge pushes, share q " + " ".join(f"{x:g}: {y:.2f}" for x, y in zip(q, sq))); T = {}
    for u in ("FIXED", "SCALED"):
        x, y = curve(f, u)
        if len(x) < 3: continue
        P(f"  {u}: light | N at 10.8 | pairs, law's charge pushes in full | together | all charge pushes | largest share of ALL charge | of the law's charge inside R1 (joint 3)")
        for R in R1S:
            k = min((f"{u}|{R:g}|{g:g}" for g in GS), key=lambda k: L[k]); l = L[k]; n = Nbar(f, k); Re = R * (math.sqrt(n / 1.3) if u == "FIXED" else n / 1.3); s = float(np.interp(Re, x, y)); lim = math.sqrt(max(9 - l * l, 0)); qa = largest(q, sq, lim) if l < 3 else 0.
            h = curve(f, u, .5); sh = float(np.interp(Re, *h)) if len(h[0]) > 2 else None; qb = 0. if l >= 3 else 1. if s <= lim else (largest(np.array([0, .5, 1.]), np.array([0, sh, s]), lim) if sh is not None else largest(np.array([0, 1.]), np.array([0, s]), lim))
            nn = f"{u}|{R:g}|0"; T[u, R] = dict(g=k, light=l, N=n, b=s, Tb=math.hypot(l, s), a=float(sq[-1]), Ta=math.hypot(l, sq[-1]), qa=qa, qb=qb, none=L[nn], sparc=CL[f"sparc|{f}|{u}|{R:g}"], cl=CL[f"{f}|{u}|{R:g}"]["C"], cl3=CL[f"{f}|{u}|{R:g}"]["C3"])
            t = T[u, R]; P(f"    {R:4g} (slope {k.split('|')[2]}): {l:.2f} | {n:.2f} | {s:.2f} | {t['Tb']:.2f} | {t['Ta']:.2f} | {qa:.2f} | {qb:.2f}{'' if sh is not None else ' (straight line)'}; no outer charge: light {L[nn]:.2f}, with (b) {math.hypot(L[nn], s):.2f}; SPARC beyond {100 * t['sparc'][0]:.1f} per cent; clusters, same rule {t['cl']:.2f}, all together {math.sqrt(t['Tb'] ** 2 + t['cl'] ** 2):.2f}")
    if not T: continue
    from scipy.stats import chi2, norm
    w = lambda t: "ROOM LEFT" if t <= 3 else "STRAINED ROOM" if t <= 5 else "NO ROOM"; ok = {k: v for k, v in T.items() if v["sparc"][0] <= .05}; b = min(ok, key=lambda k: ok[k]["Tb"]); c = min(ok, key=lambda k: math.hypot(ok[k]["Tb"], ok[k]["cl"])); t, tc = ok[b], ok[c]; T3 = math.hypot(tc["Tb"], tc["cl"]); eq = float(norm.isf(chi2.sf(T3 ** 2, 2) / 2)); T33 = math.hypot(tc["Tb"], tc["cl3"]); J[f] = dict(best=b, T=t, clusters_best=c, T3=T3, T3eq=eq)
    P(f"  WORD {f} (only R1 that rotation curves allow): (a) all charge pushes in full: {w(t['Ta'])} {min(v['Ta'] for v in ok.values()):.2f}; (b) only the law's charge inside R1 pushes: {w(t['Tb'])} {t['Tb']:.2f} at {b}; (b) with clusters, one rule: {w(T3)} {T3:.2f} at {c} (as a number of errors for two degrees of freedom {eq:.2f}; common cluster error 0.3: {T33:.2f}); ordinary halos by the same count: light {L['ORD']:.2f}, pairs 0, together {L['ORD']:.2f}")
P("\nLight measured from ordinary halos instead of this family's best (after the fact): weakest row, and with (b) in full")
for f in FT:
    x, y = curve(f, "FIXED")
    for R in R1S:
        so = lambda k: min(math.sqrt(max(v["R"][k]["chi2"] - v["ORD"]["chi2"], 0)) for v in LI["rows"][f].values()); k = min((f"FIXED|{R:g}|{g:g}" for g in GS), key=so); s = float(np.interp(R * math.sqrt(Nbar(f, k) / 1.3), x, y)); P(f"  {f} FIXED {R:g}: {so(k):.2f} (slope {k.split('|')[2]}), pairs {s:.2f}, together {math.hypot(so(k), s):.2f}; no outer charge {so(f'FIXED|{R:g}|0'):.2f}")
# ---- another weight, and KTP1's planted sky
WT = (("WGH1, all pairs 0.88", ALPHA, 1.), ("old sky 0.73 +- 0.15", (("w", .73, .15),), 1.), ("only near pairs 0.93 +- 0.22", (("w", .93, .22),), 1.), ("fresh sky 1.20 +- 0.23", (("w", 1.2, .23),), 1.), ("KTP1's planted sky at full push, ring by ring", ALPHA, "k")); KT = {"canonical": np.log([.69, .59, .68, .89]) / np.log([.57, .62, .73, .86]), "alt": np.log([.67, .59, .66, .89]) / np.log([.56, .61, .73, .87])}; J["weights"] = {}
P("\nPairs with another weight of the pairs (errors beyond no slow fall, two quick rows)")
for f in FT:
    for s in [x for x in ((f, "all", 0., 1.), (f, "all", 0., .5), (f, "FIXED", 100., 1.), (f, "FIXED", 140., 1.), (f, "FIXED", 200., 1.), (f, "FIXED", 300., 1.)) if x in PT]: v = [grade(O, s, al, part=True, ring=KT[f] if k else 1.)[0][0] if not isinstance(k, float) else grade(O, s, al, part=True)[0][0] for _, al, k in WT]; J["weights"]["|".join(map(str, s))] = v; P(f"  {f} {s[1]} R1 {s[2]:g} share {s[3]:g}: " + "; ".join(f"{n} {x:.2f}" for (n, _, _), x in zip(WT, v)))
J["pairs"] = {"|".join(map(str, k)): v for k, v in PT.items()}; J["table"] = {f: None for f in FT}; P("Termination line: " + END); tag = "_early" if early else ""; json.dump(J, open(f"{HERE}/room_joint{tag}.json", "w"), indent=0, default=float); open(f"{HERE}/room_joint{tag}.out", "w").write("\n".join(LG) + "\n")
