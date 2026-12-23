"""RGS1: from the fits (rgs1_*_real_*.out) to one word per lane, by each lane's own rules. For the least allowed value 0.55 and for the value with chance errors; the weaker is the lane's word. python3 -B rgs1_words.py -> rgs1_words.out"""
import os, re, sys
H = os.path.dirname(os.path.abspath(__file__)); O = open(H + "/rgs1_words.out", "w"); RK = ["CLOSED", "SEEN", "NOT DECIDED", "NO POWER", "STRAINED", "RULED OUT"]; weak = lambda w: min([x for x in w if x != "CLOSED"] or ["CLOSED"], key=RK.index); VN = ("0.55", "chance errors counted"); U = {"canonical": 3.52, "alt": 3.35}
def P(*a): print(*a); print(*a, file=O)
def read(lane, foot):
    """case -> [(A, E, height, value/E, distance, word) for each value], and fragile flags"""
    f = f"{H}/rgs1_{lane}_real_{foot}.out"; d = {}
    for l in open(f):
        p = l.rstrip("\n").split(" || "); c = p[0].split(" | ")
        if len(c) > 1 and c[1].startswith("CLOSED"): d[c[0]] = dict(w=("CLOSED", "CLOSED"), t="closed: planted bend did not come back"); continue
        if len(p) < 3 or len(c) < 7 or c[0] == "case": continue
        a, b = c[1:7], p[1].split(" | "); w = (a[5], b[5]); x = re.findall(r": ([A-Z ]+) \((-?[0-9.]+)\), ([A-Z ]+) \((-?[0-9.]+)\)", p[2]); fr = [any(y[j] != w[k] for y in x) for k, j in ((0, 0), (1, 2))]
        d[c[0]] = dict(w=w, d=(float(a[4]), float(b[4])), p=(float(a[3]), float(b[3])), A=(float(a[0]), float(b[0])), E=(float(a[1]), float(b[1])), fr=fr, x=x, t=f"A {a[0]} +- {a[1]} (height {a[2]}): {a[4]} errors {w[0]}{' [FRAGILE]' if fr[0] else ''} / {b[4]} errors {w[1]}{' [FRAGILE]' if fr[1] else ''}")
    return d
for foot in ("canonical", "alt"):
    P(f"==== {foot}: distance from 0.55 / from the value with chance errors")
    for ln, t in (("syn14", "SYN14, the paper's halo"), ("syn14x", "SYN14, sizes x 0.8"), ("syn14m", "SYN14, own mass x 2"), ("syn14p", "SYN14, pulls x 0.7"), ("syn14far", "SYN14, no reach limit"), ("syn15", "SYN15, law alone")):
        d = read(ln, foot); P(f"-- {t}")
        if ln in ("syn14", "syn14far", "syn15"):
            for c, r in d.items(): P(f"   {c}: {r['t']}")
        for k in (0, 1):
            op = {c: r for c, r in d.items() if r["w"][k] != "CLOSED"}; c = min(op, key=lambda c: (RK.index(op[c]["w"][k]), op[c]["d"][k])); r = op[c]; P(f"   WORD {foot} {ln}, {VN[k]}: {r['w'][k]}{' [FRAGILE]' if r['fr'][k] else ''} (kindest open case {c}: {r['A'][k]:+.3f} +- {r['E'][k]:.3f}, {r['d'][k]} errors; {len(d)-len(op)} of {len(d)} closed)")
    P("-- SYN14, thinner halos (n 8), kindest over slopes and halo kinds")
    for i, s in enumerate((0.7, 0.5, 0.35, 0.2, 0.1)):
        d = read(f"syn14t{i}", foot); P(f"   share {s} ({sum(v['w'][0] == 'CLOSED' for v in d.values())} of {len(d)} closed): " + "; ".join(f"{VN[k]} {weak([r['w'][k] for r in d.values()])} ({min((r['d'][k] for r in d.values() if 'd' in r), default=float('nan'))} errors)" for k in (0, 1)))
    P("-- SYN15 with a cold halo (AQUAL form), kindest over slopes and halo kinds"); D = {}
    for j in range(3): D.update(read(f"syn15h{j}", foot))
    al = [[], []]
    for n in ("0", "8"):
        for s in ("0.003", "0.01", "0.02", "0.04", "0.08", "0.15", "0.3", "1.0"):
            r = [v for c, v in D.items() if f"share {s} n {n}" in c]; w = [weak([v["w"][k] for v in r]) for k in (0, 1)]; [al[k].append(w[k]) for k in (0, 1)]; P(f"   {'no limit' if n == '0' else 'n 8'} share {s} ({sum(v['w'][0] == 'CLOSED' for v in r)} of {len(r)} closed): " + "; ".join(f"{VN[k]} {w[k]} ({min((v['d'][k] for v in r if 'd' in v), default=float('nan'))} errors)" for k in (0, 1)))
    P(f"   WORD {foot}: 'ruled out with any amount of cold halo' " + "; ".join(f"{VN[k]}: {'STANDS' if all(x == 'RULED OUT' for x in al[k]) else 'FALLS (weakest ' + weak(al[k]) + ')'}" for k in (0, 1)))
    d = read("syn16", foot); P("-- SYN16 A"); [P(f"   {c}: {r['t']}") for c, r in d.items()]
    for cut in ("frozen", "fair"):
        for k in (0, 1): w = [d[f"{r} {cut}"]["w"][k] for r in ("own", "either", "group")]; P(f"   WORD {foot} SYN16 A, {cut} cut, {VN[k]}: {'RULED OUT INSIDE HALOS TOO' if all(x == 'RULED OUT' for x in w) else 'THE EDGE LEAVES ROOM' if all(x in ('NO POWER', 'NOT DECIDED', 'CLOSED') for x in w) else 'MIXED'} ({', '.join(w)})")
    d = read("syn16b", foot); P("-- SYN16 B: words by size of the falling part (inside falls with the full pull / slowly)"); SZ = ("0.1", "0.25", "0.5", "0.75", "1", "1.5", "2", "3", "5")
    for n in ("0", "8"):
        for s in [f"s {x}" for x in SZ] + ["half R_3", "R_3"]: P(f"   {'no limit' if n == '0' else 'n 8'} {s}: full: {d[f'n {n} {s} full']['t']}; slow: {d[f'n {n} {s} slow']['t']}")
        for k in (0, 1): bad = [i for i, x in enumerate(SZ) if "RULED OUT" in [d[f"n {n} s {x} {u}"]["w"][k] for u in ("full", "slow")]]; P(f"   s_free {foot}, {'no limit' if n == '0' else 'n 8'}, {VN[k]}: {'any size on the grid' if not bad else SZ[bad[-1]+1] if bad[-1] + 1 < len(SZ) else 'above 5'}")
    d = read("clf1b", foot); P("-- CLF1 B"); [P(f"   {c}: {r['t']}") for c, r in d.items()]
    for k in (0, 1): w = weak([r["w"][k] for r in d.values()]); P(f"   WORD {foot} CLF1 B, {VN[k]}: {'THE CLOCK FALLS' if w == 'RULED OUT' and all(abs(r['A'][k])/r['E'][k] < 3 for r in d.values()) else w}")
    d = read("clf1c", foot); P("-- CLF1 C (the weaker of two cuts)"); KS = ("1", "1.5", "2", "3", "4", "6", "10"); [P(f"   {c}: {r['t']}") for c, r in d.items()]
    for k in (0, 1):
        w = [weak([d[f"C k {x} cut {q}"]["w"][k] for q in ("i", "ii")]) for x in KS]; j = len(KS)
        while j > 0 and w[j - 1] == "RULED OUT": j -= 1
        P(f"   WORD {foot} CLF1 C, {VN[k]}: k_max {KS[j] if j < len(KS) else 'NO LIMIT'} ({', '.join(f'{x} {y}' for x, y in zip(KS, w))})")
    d = read("clf1d", foot); P("-- CLF1 D (weakest over the reaches)"); LS = ("0", "0.5", "0.7", "0.8", "0.9", "0.95", "1")
    for k in (0, 1): w = [weak([d[f"D lam {x} n {n}"]["w"][k] for n in (0, 8, 10)]) for x in LS]; w0 = [d[f"D lam {x} n 0"]["w"][k] for x in LS]; P(f"   WORD {foot} CLF1 D, {VN[k]}: {', '.join(f'lam {x} {y}' for x, y in zip(LS, w))}; without reach limit alone: {', '.join(f'{x} {y}' for x, y in zip(LS, w0))}")
    d = read("clf2", foot); P("-- CLF2 (the weaker of two cuts)"); MU = ("0", "1", "2", "4", "6.3", "10", "16", "25", "40"); [P(f"   {c}: {r['t']}") for c, r in d.items()]
    for k in (0, 1):
        w = [weak([d[f"mu_K {x} cut {q}"]["w"][k] for q in ("i", "ii")]) for x in MU]; up = [y for x, y in zip(MU, w) if float(x) <= U[foot]]; word = "SILENT" if w[0] in ("NO POWER", "CLOSED") else "ONE STIFFNESS FAILS TODAY" if all(y == "RULED OUT" for y in up) else "STRAINED TODAY" if all(y in ("RULED OUT", "STRAINED") for y in up) else "OPEN"; P(f"   WORD {foot} CLF2, {VN[k]}: {word} (up to {U[foot]}: {', '.join(up)}; all: {', '.join(f'{x} {y}' for x, y in zip(MU, w))})")
