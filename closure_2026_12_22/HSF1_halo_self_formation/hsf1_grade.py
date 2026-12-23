"""HSF1 grading by the frozen words (section 5). python3 -B hsf1_grade.py [collect]. With collect the run lines are first gathered from HSF1_SCRATCH into hsf1_runs.json. Writes hsf1_grade.out"""
import sys, json, glob; sys.dont_write_bytecode = True
from hsf1_lib import *
from hsf1_run import jobs, CASES, HIST
FN = f"{HERE}/hsf1_runs.json"; OUT = []
def P(s=""): OUT.append(s); print(s)
rnd = lambda v: None if v is None else round(v, 4) if isinstance(v, float) else [rnd(x) for x in v] if isinstance(v, list) else v
if "collect" in sys.argv:
    D = {}
    for w in ("vote", "repeat", "H", "M", "fine", "fine11", "fine10", "trust", "brackets"):
        D[w] = []; seen = set()
        for f in sorted(glob.glob(f"{SC}/{w}_[0-9].jsonl")):
            for l in open(f):
                try: d = json.loads(l)
                except ValueError: continue                                       # a line cut off by a crash
                k = json.dumps(d["job"], sort_keys=True)
                if k not in seen: seen.add(k); D[w].append(d)
        miss = [j for j in jobs(w) if json.dumps(j, sort_keys=True) not in seen]; print(w, len(D[w]), "missing", len(miss))
    open(FN, "w").write("{" + ",\n".join(f'"{w}": [\n' + ",\n".join(json.dumps({k: (v if k == "job" else rnd(v)) for k, v in d.items() if k != "cpu"}) for d in D[w]) + "]" for w in D) + "}\n")
D = json.load(open(FN)); RP_ = {json.dumps({k: v for k, v in d["job"].items() if k != "maxit"}, sort_keys=True): d for d in D["repeat"]}; FIRST = {json.dumps(d["job"], sort_keys=True): d for d in D["vote"]}
V = [dict(RP_.get(json.dumps(d["job"], sort_keys=True), d), job=d["job"]) for d in D["vote"]]       # a repeated run stands in for the first one
def cell(rows, f, c, m): return [d for d in rows if d["job"]["foot"] == f and d["job"]["mu"] == c and d["job"]["lgM"] == m]
def word(rows, f, c):
    """word of a stiffness case: the lines of section 5"""
    st = []
    for m in (9, 10, 11):
        z = cell(rows, f, c, m); stop = sum("stopped" in d for d in z)
        if len(z) < 12 or stop > 2: return "NOT EVALUABLE", []
        z = [d for d in z if "stopped" not in d]; A = np.array([d["A"] for d in z]); n = sum(d["forms"] for d in z); med = float(np.median(A)); sp = float((A.max() - A.min()) / (2 * med)) if med > 0 else np.inf; st.append((m, n, med, float(A.min()), float(A.max()), sp))
    if all(s[1] >= 10 and s[5] <= 0.2 and 0.8 <= s[2] <= 1.25 for s in st): return "FORMS BY ITSELF", st
    if sum(s[1] < 6 for s in st) >= 2: return "DOES NOT FORM", st
    return "FORMS BUT AMOUNT DEPENDS ON HISTORY", st
RANK = ["NOT EVALUABLE", "DOES NOT FORM", "FORMS BUT AMOUNT DEPENDS ON HISTORY", "FORMS BY ITSELF"]
if __name__ == "__main__":
    P("HSF1 grade. A = charge inside R_s over the charge of the largest static halo; frozen lines of section 5. Footings apart.")
    for f in A0:
        P(f"\n== {f}"); best = "NOT EVALUABLE"
        for c in CASES:
            w, st = word(V, f, c); best = max(best, w, key=RANK.index); P(f"mu {c:6s} {w}"); [P(f"    1e{s[0]}: {s[1]:2d} of 12 form; A median {s[2]:.3f}, from {s[3]:.3f} to {s[4]:.3f}, half-range over median {s[5]:.2f}") for s in st]
        P(f"WORD {f}: {best}")
    for f in A0:
        for c in CASES:
            P(f"\n-- {f}, mu {c}: gathering time, duration (Gyr), start | held radius kpc, R_s | A | charge/M_b inside 10, 20, 50, 100 kpc | total pull over the law's at 10, 20, 50 kpc | settled after (Gyr) | first meeting (Gyr) | lost per mass as a speed (km/s), share of infall energy")
            for m in (9, 10, 11):
                for d in sorted(cell(V, f, c, m), key=lambda d: HIST.index((d["job"]["tg"], d["job"]["Tg"], d["job"]["start_kind"]))):
                    j = d["job"]
                    if "stopped" in d: P(f"1e{m} {j['tg']} {j['Tg']} {j['start_kind']:4s} stopped at {d['t']:.2f} Gyr"); continue
                    P(f"1e{m} {j['tg']} {j['Tg']} {j['start_kind']:4s} {'FORMS' if d['forms'] else '  no '} {d['held']:6.1f} {d['Rs']:6.1f} | {d['A']:.3f} | " + " ".join(f"{x:.2f}" for x in d["M"][:4]) + " | " + " ".join(f"{x:.2f}" for x in d["pull"]) + f" | {'-' if d['tset'] is None else '%.1f' % d['tset']} | {'-' if d['tcross'] is None else '%.2f' % d['tcross']} | {np.sqrt(2*max(d['loss'],0)):.0f}, {d['share']:.2f}")
    P("\n== Addendum A1: energy lost in collisions, charge now inside R_s: median (range) of the speed sqrt(2 loss) in km/s and of the share of the infall energy")
    for f in A0:
        for c in CASES:
            for m in (9, 10, 11): z = [d for d in cell(V, f, c, m) if "stopped" not in d and d["forms"]]; P(f"{f} {c} 1e{m}: " + (f"{len(z)} formed; " + "; ".join(f"{np.median(x):.2f} ({min(x):.2f} to {max(x):.2f})" for x in ([np.sqrt(2 * d["loss"]) for d in z], [d["share"] for d in z])) if z else "none formed"))
    for w in ("H", "M"):
        if not D[w]: continue
        P(f"\n== reading {w}, no vote, 1e10 Msun")
        for f in A0:
            for c in ("6.3", "STEP"):
                z = [d for d in cell(D[w], f, c, 10)]; g = [d for d in z if "stopped" not in d]; s = {json.dumps([d["job"][k] for k in ("tg", "Tg", "start_kind")]): d for d in cell(V, f, c, 10)}
                P(f"{f} {c}: {sum(d['forms'] for d in g)} of {len(z)} form ({len(z)-len(g)} stopped); A with S in brackets: " + ", ".join(f"{d['job']['tg']}/{d['job']['Tg']}/{d['job']['start_kind']} {d['A']:.2f} ({s[json.dumps([d['job'][k] for k in ('tg', 'Tg', 'start_kind')])].get('A', float('nan')):.2f})" for d in g))
    P("\n== runs repeated with 40 solver rounds (more than 20 per cent unsolved steps or outflow above 300 km/s): first -> repeated")
    for k, d in RP_.items(): o = FIRST[k]; j = o["job"]; P(f"{j['foot']} 1e{j['lgM']} mu {j['mu']} {j['tg']}/{j['Tg']}/{j['start_kind']}{' reading H' if d['job'].get('reading') == 'H' else ' short steps' if 'move' in d['job'] else ''}: A {o['A']:.3f} -> {d['A']:.3f}, held {o['held']:.0f} -> {d['held']:.0f}, forms {o['forms']} -> {d['forms']}, unsolved {o['fail']/o['steps']:.2f} -> {d['fail']/d['steps']:.2f}, outflow {o['vout']:.0f} -> {d['vout']:.0f} km/s")
    P("\n== twice the shells and field cells, STEP at 1e11 Msun and POWER at 1e10 Msun (X = 3), then the same histories with short steps and 100 rounds, or in reading H; no line")
    for d in D["fine11"] + D["fine10"] + D["trust"]: j = {k: d["job"][k] for k in ("lgM", "foot", "mu", "tg", "Tg", "start_kind")}; o = next(x for x in V if x["job"] == j); P(f"{j['foot']} 1e{j['lgM']} mu {j['mu']} {j['tg']}/{j['Tg']}/{j['start_kind']}{' reading H' if d['job'].get('reading') == 'H' else ' short steps' if 'move' in d['job'] else ''}: A {o['A']:.3f} -> {d['A']:.3f}, held {o['held']:.0f} -> {d['held']:.0f}, M/M_b in 10, 20, 50, 100 kpc {np.round(o['M'][:4],2).tolist()} -> {np.round(d['M'][:4],2).tolist()}, forms {o['forms']} -> {d['forms']}, unsolved {d['fail']/d['steps']:.2f}")
    if D["fine"]:
        P("\n== known answer 5: twice the shells, twice the field cells, six voting runs (line: A and the three pulls within 5 per cent)"); bad = 0
        for d in D["fine"]:
            j = {k: d["job"][k] for k in ("lgM", "foot", "mu", "tg", "Tg", "start_kind")}; o = next(x for x in V if x["job"] == j); r = [d["A"] / max(o["A"], 1e-9)] + [a / b for a, b in zip(d["pull"], o["pull"])]; ok = all(abs(x - 1) <= 0.05 for x in r); bad += not ok; P(f"{'PASS' if ok else 'FAIL'} {j['foot']} 1e{j['lgM']} mu {j['mu']} {j['tg']}/{j['Tg']}/{j['start_kind']}: A {o['A']:.3f} -> {d['A']:.3f}; ratios of A and pulls " + " ".join(f"{x:.3f}" for x in r) + f"; forms {o['forms']} -> {d['forms']}")
        P("ALL PASS" if not bad else f"{bad} FAIL")
    if D["brackets"]:
        P("\n== brackets, no vote, 1e10 Msun, STEP, gathering in 0.3 Gyr")
        for d in D["brackets"]:
            j = d["job"]; x = {k: v for k, v in j.items() if k in ("theta", "X", "zi", "body", "rmin", "cfl")}; o = next(q for q in V if all(q["job"][k] == j[k] for k in ("lgM", "foot", "mu", "tg", "Tg", "start_kind"))); P(f"{j['foot']} {x} {j['tg']}/{j['start_kind']}: " + (f"stopped at {d['t']:.2f}" if "stopped" in d else f"A {o['A']:.3f} -> {d['A']:.3f}, held {o['held']:.0f} -> {d['held']:.0f} kpc of {d['Rs']:.0f}, forms {o['forms']} -> {d['forms']}"))
    open(f"{HERE}/hsf1_grade.out", "w").write("\n".join(OUT) + "\n")
