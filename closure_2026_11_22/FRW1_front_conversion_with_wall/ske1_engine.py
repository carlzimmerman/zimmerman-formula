#!/usr/bin/env python3
"""SKE1 mutation engine (FROZEN_CRITERIA.md sections 3-8): enumerates (switch rule W, k, sink F, amplitude A), runs each on
the record's shell infall (ske1_shells.py), grades every cell by G-STOP / G-HOLD / G-LAY / G-HEALTH, keeps a
quality-diversity archive, refines near-misses, confirms survivors at N_sh 500 with MUTATE twins.
Every run is appended to results.jsonl as it lands (resumable; a killed stage restarts where it stopped).
Usage: nice -n 19 python3 -I -B ske1_engine.py {ka1|ka2|ka3|s1|s2|s3|report} [--workers N]
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import ske1_shells as S

REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
RES = os.path.join(HERE, "results.jsonl")
SHA = open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0]  # FRW1 criteria
SWITCHES = ("apo", "peri", "front"); KS = (2, 3)
SINKS = ("F1", "F2", "F3", "F4", "F5", "F6", "F7", "F8", "F9", "F10")
AGRID = (0.1, 0.3, 1.0, 3.0, 10.0)
NS, NC = 500, 1000                     # AMENDMENTS A1: screening/full and confirmation resolution
SCREEN = (("canonical", 9.4), ("canonical", 10.9))
FULL_M = (9.0, 9.4, 10.45, 10.9, 11.2)
KIDS = (9.4, 10.45, 10.7, 10.9)
FORCED = {"1/4": 0.25, "1/2": 0.5, "1": 1.0, "2": 2.0, "4": 4.0, "pi": math.pi, "2pi": 2 * math.pi, "1/(2pi)": 1 / (2 * math.pi)}
WORKERS = 10
for i, x in enumerate(sys.argv):
    if x == "--workers": WORKERS = int(sys.argv[i + 1])

RRG = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]

def cell(fo, lM, k):
    rw = RRG["%s|z0.0|k%d|%s" % (fo, max(k, 2), lM)]      # AMENDMENTS A2: k = 1 graded at the k = 2 aperture
    return dict(x_ta=rw["x_ta"], x_k=rw["x_k"], X_s=rw["X_s"])

def key(c): return "%s|%s|k%d|%s|%s|%.6g|%d|%.6g" % (c["footing"], c["logMb"], c["k"], c["W"], c["F"], c["A"], c["nsh"], c.get("gconst", 0.0))

def load():
    out = {}
    if os.path.exists(RES):
        for line in open(RES):
            line = line.strip()
            if line:
                d = json.loads(line); out[d["key"]] = d
    return out

def job(fo, lM, k, W, F, A, nsh, gconst=0.0):
    c = dict(footing=fo, logMb=lM, k=k, W=W, F=F, A=A, nsh=nsh, gconst=gconst); c.update(cell(fo, lM, k)); return c

def _run(c):
    d = S.run(c); d["key"] = key(c); d["gconst"] = c.get("gconst", 0.0); return d

def execute(jobs, tag):
    have = load(); todo = [j for j in jobs if key(j) not in have]
    print(f"[{tag}] {len(jobs)} runs, {len(jobs) - len(todo)} cached, {len(todo)} to run on {WORKERS} workers", flush=True)
    T0 = time.time()
    if todo:
        todo.sort(key=lambda j: -j["x_ta"] ** 1.5)                   # long runs first
        with Pool(WORKERS) as pool, open(RES, "a") as fh:
            for n, d in enumerate(pool.imap_unordered(_run, todo), 1):
                fh.write(json.dumps(d, default=float) + "\n"); fh.flush()
                if n % 20 == 0 or n == len(todo):
                    print(f"[{tag}] {n}/{len(todo)} done, {time.time() - T0:.0f} s", flush=True)
    have = load(); return [have[key(j)] for j in jobs]

def viol(d):
    f = d["f_osc"]; v = 5.0 if f != f else max(0.0, f / 0.05 - 1)
    m = d["D_k_last_mean"]; v += max(0.0, d["D_k_last_sd"] / (0.05 * m) - 1) if m > 0 else 5.0
    D = d["D_k"]
    if D < 0.794: v += math.log10(0.794 / max(D, 1e-9)) / 0.05
    if D > 1.26: v += math.log10(D / 1.26) / 0.05
    v += max(0.0, d["layout_dex"] / 0.10 - 1)
    if not d["health"]: v += 10.0
    return v

def fam_key(W, k, F): return f"{W}|k{k}|{F}"

# ----------------------------------------------------------------------------- known answers
def ka1():
    stp = json.load(open(os.path.join(REPO, "closure_2026_11_22", "STP1_stopping_term", "stp1_shells_A3_control.json")))["rows"]
    ref = {(o["footing"], o["logMb"], o["k"]): o["D_k"] for o in stp}
    jobs = [job(fo, lM, k, "apo", "F0", 0.0, 500) for fo in ("canonical", "alt") for k in KS for lM in KIDS]
    rows = execute(jobs, "KA1")
    dev = [abs(d["D_k"] - ref[(d["footing"], d["logMb"], d["k"])]) for d in rows]
    ok = max(dev) <= 1e-6
    msg = f"KA1 (apo, F0, N_sh 500, 16 KiDS cells vs STP1 A3 control): max |Delta D_k| = {max(dev):.2e} -> {'PASS' if ok else 'FAIL'}"
    print(msg); return dict(KA1=ok, max_dev=max(dev), line=msg)

def ka2():
    stp = json.load(open(os.path.join(REPO, "closure_2026_11_22", "STP1_stopping_term", "stp1_shells_A3_pc.json")))["rows"]
    ref = {(o["footing"], o["logMb"], o["k"]): o for o in stp}
    jobs = []
    for fo in ("canonical", "alt"):
        for k in KS:
            for lM in KIDS:
                xk = cell(fo, lM, k)["x_k"]; vlaw = math.sqrt((S.Mb(xk) + S.Qlaw(xk)) / xk)
                jobs.append(job(fo, lM, k, "apo", "PC", 1.0, 500, gconst=vlaw / xk))
    rows = execute(jobs, "KA2")
    agree = 0; dD = []
    for d in rows:
        o = ref[(d["footing"], d["logMb"], d["k"])]
        agree += int(d["stops"] == o["stops"] and d["holds"] == o["holds"]); dD.append(abs(d["D_k"] - o["D_k"]))
    ok = agree >= 14 and float(np.median(dD)) <= 0.05
    msg = f"KA2 (STP1 positive control as exponential operator, N_sh 500): words agree {agree}/16, median |Delta D_k| {np.median(dD):.3f} (max {max(dD):.3f}) -> {'PASS' if ok else 'FAIL'}"
    print(msg); return dict(KA2=ok, agree=agree, median=float(np.median(dD)), line=msg)

def ka3():
    with Pool(min(WORKERS, len(SINKS))) as pool:
        rows = pool.starmap(S.kas, [(F, 10.0) for F in SINKS])
    ok = all(r["pass_"] for r in rows)
    lines = [f"  {r['F']}: max |r/r0 - 1| = {r['max_dev']:.2e} ({r['steps']} steps)" for r in rows]
    msg = f"KA3 (held law profile at rest, 20 Tdyn, every sink at A = 10): {'PASS' if ok else 'FAIL'}"
    print(msg); print("\n".join(lines)); return dict(KA3=ok, rows=rows, line=msg)

# ----------------------------------------------------------------------------- stages
def s1_jobs(switches=SWITCHES, ks=KS):
    jobs = []
    for W in switches:
        for k in ks:
            for fo, lM in SCREEN:
                jobs.append(job(fo, lM, k, W, "F0", 0.0, NS))
                for F in SINKS:
                    for A in AGRID: jobs.append(job(fo, lM, k, W, F, A, NS))
    return jobs

def screen_table(rows):
    """(W,k,F) -> {A: dict(forms_both, V, cells)}"""
    T = {}
    for d in rows:
        if d["nsh"] != NS or d["footing"] != "canonical" or d["logMb"] not in (9.4, 10.9) or d["F"] == "PC": continue
        fk = fam_key(d["W"], d["k"], d["F"]); T.setdefault(fk, {}).setdefault(d["A"], []).append(d)
    out = {}
    for fk, byA in T.items():
        out[fk] = {}
        for A, ds in byA.items():
            if len(ds) < 2: continue
            out[fk][A] = dict(forms_both=all(x["forms"] for x in ds), V=sum(viol(x) for x in ds), cells=ds)
    return out

def s2_jobs(tab):
    ref = []; full = set()
    for fk, byA in tab.items():
        W, kk, F = fk.split("|"); k = int(kk[1:])
        if F == "F0":
            for A, e in byA.items():
                if e["forms_both"]: full.add((W, k, F, A))
            continue
        Ab = min(byA, key=lambda A: byA[A]["V"]); eb = byA[Ab]
        if eb["forms_both"] or eb["V"] <= 1.0:
            for f in (3 ** -0.5, 3 ** 0.5):
                for fo, lM in SCREEN: ref.append(job(fo, lM, k, W, F, round(Ab * f, 6), NS))
    return ref, full

def s2(rows_all):
    tab = screen_table(rows_all)
    ref, _ = s2_jobs(tab)
    execute(ref, "S2-refine")
    tab = screen_table(load().values())
    full = set()
    for fk, byA in tab.items():
        W, kk, F = fk.split("|"); k = int(kk[1:])
        for A, e in byA.items():
            if e["forms_both"]: full.add((W, k, F, A))
    jobs = [job(fo, lM, k, W, F, A, NS) for (W, k, F, A) in sorted(full) for fo in ("canonical", "alt") for lM in FULL_M]
    execute(jobs, "S2-full")
    return sorted(full)

def full_words(nsh):
    have = load().values(); T = {}
    for d in have:
        if d["nsh"] != nsh or d["logMb"] not in FULL_M or d["F"] == "PC": continue
        T.setdefault((d["W"], d["k"], d["F"], d["A"]), {})[(d["footing"], d["logMb"])] = d
    words = {}
    for c, cells in T.items():
        wf = {}
        for fo in ("canonical", "alt"):
            cs = [cells.get((fo, m)) for m in FULL_M]
            if any(x is None for x in cs): wf[fo] = None; continue
            n = sum(x["forms"] for x in cs); wf[fo] = ("FORMS" if n == len(cs) else "PARTIAL" if n else "FAILS", n, cs)
        words[c] = wf
    return words

def s3():
    W2 = full_words(NS)
    surv = [c for c, wf in W2.items() if all(wf.get(fo) and wf[fo][0] == "FORMS" for fo in ("canonical", "alt"))]
    jobs = []
    for (W, k, F, A) in surv:
        for fo in ("canonical", "alt"):
            for lM in FULL_M:
                jobs.append(job(fo, lM, k, W, F, A, NC))
                jobs.append(job(fo, lM, k, W, F, -A, NC))            # M1
                jobs.append(job(fo, lM, k, W, "F0", 0.0, NC))        # M2
                jobs.append(job(fo, lM, k, W, F, 100 * A, NC))       # M3 (reported)
    uniq = {key(j): j for j in jobs}
    execute(list(uniq.values()), "S3")
    return surv

# ----------------------------------------------------------------------------- report
def report():
    L = []
    def P(*x):
        s = " ".join(str(y) for y in x); print(s, flush=True); L.append(s)
    kas = {}
    for n in ("ka1", "ka2", "ka3"):
        p = os.path.join(HERE, f"ske1_{n}.json")
        if os.path.exists(p): kas[n] = json.load(open(p))
    P(f"SKE1 mutation engine report. Criteria sha256 {SHA}. Units G = a0 = M_b = 1 (energies in M_b v_f^2). Tag on every word: HARNESS KA-C OPEN.")
    for n, d in kas.items(): P(d["line"])
    allr = list(load().values())
    tab = screen_table(allr)
    P(""); P(f"S1 screening (canonical 9.4 and 10.9, N_sh {NS}; k = 1 rows are AMENDMENT A2, POST HOC). Per family: A values that FORM both cells; best A by V; its D_k / f_osc / layout at 9.4 | 10.9; E_loss per held charge.")
    nfam_form = 0; fams = sorted(tab)
    arch = {}
    for fk in fams:
        byA = tab[fk]; As = sorted(byA)
        formA = [A for A in As if byA[A]["forms_both"]]
        if not fk.endswith("F0") and "|k1|" not in fk and formA: nfam_form += 1
        Ab = min(As, key=lambda A: byA[A]["V"]); e = byA[Ab]; c = sorted(e["cells"], key=lambda x: x["logMb"])
        P(f"  {fk:16s} FORM at A {['%g' % A for A in formA] or '-'} | best A {Ab:g} V {e['V']:.2f} | "
          + " | ".join(f"D {x['D_k']:.3f} fo {x['f_osc']:.3f} lay {x['layout_dex']:.3f} dust {x['dust_inside_xk']:.2f} Eloss/q {x['E_loss_per_held']:.2f}" for x in c))
        for A in As:
            cs = sorted(byA[A]["cells"], key=lambda x: x["logMb"])
            d1 = float(np.mean([math.log10(x["D_k"]) for x in cs])); d2 = math.log10(cs[1]["D_k"]) - math.log10(cs[0]["D_k"])
            b = (round(d1 / 0.05), round(d2 / 0.05))
            if b not in arch or byA[A]["V"] < arch[b][0]: arch[b] = (byA[A]["V"], fk, A, d1, d2)
    low_power = nfam_form > 0.25 * 60
    P(f"families (of 60 non-control) with an A that FORMS both screening cells: {nfam_form} -> {'LOW POWER' if low_power else 'power OK'}")
    P(""); P("Quality-diversity archive (bin = mean log10 D_k, log10 D_k(10.9)/D_k(9.4), 0.05 dex): elite per bin")
    for b in sorted(arch):
        V, fk, A, d1, d2 = arch[b]; P(f"  fill {d1:+.2f} dex, mass tilt {d2:+.2f} dex: {fk} A {A:g} (V {V:.2f})")
    for nsh in (NS, NC):
        Wd = full_words(nsh)
        if not Wd: continue
        P(""); P(f"Full cells (both footings, log M_b {FULL_M}), N_sh {nsh}:")
        for c in sorted(Wd, key=lambda c: (c[0], c[1], c[2], c[3])):
            wf = Wd[c]; parts = []
            for fo in ("canonical", "alt"):
                if wf.get(fo) is None: parts.append(f"{fo} incomplete"); continue
                w_, n, cs = wf[fo]
                parts.append(f"{fo} {w_} {n}/{len(cs)} (D_k " + " ".join(f"{x['D_k']:.2f}" for x in cs) + ", lay " + " ".join(f"{x['layout_dex']:.2f}" for x in cs) + ")")
            P(f"  {c[0]}|k{c[1]}|{c[2]}|A {c[3]:g}: " + "; ".join(parts))
    # engine word
    W5 = full_words(NC); W2 = full_words(NS); found = []
    for c, wf in W5.items():
        W, k, F, A = c
        if F == "F0" or A <= 0 or not all(wf.get(fo) and wf[fo][0] == "FORMS" for fo in ("canonical", "alt")): continue
        m1 = W5.get((W, k, F, -A)); m2 = W5.get((W, k, "F0", 0.0))
        bite1 = m1 is not None and all(m1.get(fo) and m1[fo][0] != "FORMS" for fo in ("canonical", "alt"))
        bite2 = m2 is not None and all(m2.get(fo) and m2[fo][0] != "FORMS" for fo in ("canonical", "alt"))
        if bite1 and bite2:
            grid = sorted(a for (w2, k2, f2, a), wf2 in W2.items() if (w2, k2, f2) == (W, k, F) and a > 0
                          and all(wf2.get(fo) and wf2[fo][0] == "FORMS" for fo in ("canonical", "alt")))
            nat = [n for n, v in FORCED.items() if grid and min(grid) <= v <= max(grid)]
            found.append((c, grid, nat))
    P("")
    if found:
        for c, grid, nat in found:
            P(f"FOUND (CANDIDATE): {c[0]}|k{c[1]}|{c[2]} A {c[3]:g}; FORMING A range (N_sh %d)" % NS + f" {grid}; {'NATURAL: ' + ', '.join(nat) if nat else 'not natural (no forced number in range)'}")
    word = ("FOUND (CANDIDATE)" if found else "NOT FOUND") + (" + LOW POWER" if low_power else "")
    P(f"ENGINE WORD: {word}. HARNESS KA-C OPEN. Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
    open(os.path.join(HERE, "ske1_report.out"), "w").write("\n".join(L) + "\n")
    json.dump(dict(criteria_sha256=SHA, word=word, found=[[list(c), g, n] for c, g, n in found], low_power=low_power,
                   n_families_forming_screen=nfam_form), open(os.path.join(HERE, "ske1_report.json"), "w"), indent=1)

if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd in ("ka1", "ka2", "ka3"):
        res = {"ka1": ka1, "ka2": ka2, "ka3": ka3}[cmd]()
        json.dump(res, open(os.path.join(HERE, f"ske1_{cmd}.json"), "w"), indent=1, default=float)
    elif cmd == "s1": execute(s1_jobs(("frontW",), KS), "FRW1-S1")
    elif cmd == "s1b": execute(s1_jobs(("frontW0",), KS), "FRW1-S1-A2")
    elif cmd == "s1x": execute(s1_jobs(("apo", "peri"), (1,)), "S1x-A2")
    elif cmd == "s1lam": execute(s1_jobs(("apoL", "eqL"), (2,)), "S1lam-A4")
    elif cmd == "s1eq": execute(s1_jobs(("eq",), KS), "S1eq-A3")
    elif cmd == "s2": print("S2 full candidates:", s2(list(load().values())))
    elif cmd == "s3": print("S3 survivors:", s3())
    elif cmd == "report": report()
