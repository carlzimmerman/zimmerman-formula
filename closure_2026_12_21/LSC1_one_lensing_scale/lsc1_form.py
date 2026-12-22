#!/usr/bin/env python3
"""LSC1 parts C and D (FROZEN_CRITERIA.md, commit a272e0bb4e): form B, and every function of the baryons, with every sample on one lensing scale.
    python3 lsc1_form.py C           form B unchanged                      -> lsc1_form_C.out, tmp/form_C.json
    python3 lsc1_form.py D           the solver, HSC shift free with prior  -> lsc1_form_D.out, tmp/form_D.json, sol/, cache/
CFF1's evaluators are exec'd read only. kappa = 1/2, 5.41 and L* FITTED; footings agree on this path; adopts nothing."""
import importlib.util, json, math, os, subprocess, sys
import numpy as np
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from scipy.optimize import linprog
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); CF = os.path.join(os.path.dirname(HERE), "CFF1_any_baryon_function"); D0, SD = 0.0835, 0.029; HSCS = ("HSC", "XXL", "eFEDS 2e+14", "eFEDS 5e+13"); OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
sp = importlib.util.spec_from_file_location("rms", os.path.join(CF, "cff1_rms.py")); R = importlib.util.module_from_spec(sp); sp.loader.exec_module(R); C, S, NK, HS, HH = R.C, R.S, R.NK, R.S.HS, R.S.HH; J0 = C.J
def J(*p):
    f = os.path.join(HERE, *p); return json.load(open(f)) if os.path.basename(f).split("_")[-1].startswith("S") or p[-1].startswith("S") and os.path.exists(f) else J0(*p)
mine = lambda *p: json.load(open(os.path.join(HERE, *p)))
class M4(R.Model3):
    """CFF1's evaluator on calibrated KiDS rows; v = (lambda at 13 nodes, u); HSC-shear levels lowered by D0 + SD u; u itself is one more score"""
    def __init__(s, lay, base="LEG_bin_G0", full=False, zero=False):
        super().__init__(lay); s.zero, s.full = zero, full; q = J0("cache", "L_base.json") if zero else mine("cache", base + ".json"); b = J0("cache", "L_base.json"); g = lambda j, n: np.array([j["cells"]["canonical"][HH[h]][k][n] for h in HS for k in s.keys]); s.nK = len(s.K0); s.Kc = g(q, "Z"); s.rt = g(b, "s") / g(q, "s"); s.corr = np.zeros(len(s.lab)); s.idx = {n: i for i, n in enumerate(s.lab)}; s.se = {}
        for h in HS:
            for lb, lo, hi in (("outer", 1.9, 3.05), ("0.5-1.4", .5, 1.4)):
                w = 0.0
                for a in s.hs[h]: u = (a["R"] >= lo) & (a["R"] <= hi); wi = 1 / a["s"][u] ** 2; dm = (wi * a["d"][u]).sum() / wi.sum(); w += (dm * S.LN10) ** 2 * wi.sum()
                s.se["HSC", f"{lb} h{h}"] = 1 / math.sqrt(w)
            s.se["XXL", f"level h{h}"] = s.pt["XXL", h][3]
        s.keep = np.array([full or n != ("X-COP", "rms / 0.05") for n in s.lab]); s.samp = np.r_[np.array([a for a, _ in s.lab])[s.keep], ["HSC shift"]]; s.labv = [l for l, k in zip(s.lab, s.keep) if k] + [("HSC shift", "prior")]
    def errs(s, lam):
        e = dict(s.se)
        for h in HS:
            for n in ("eFEDS 2e+14", "eFEDS 5e+13"): _, q, B = s.s5[n, h]; e[n, f"level h{h}"] = float(np.interp((B @ lam)[0], s.LG, q))
        return e
    def base(s, lam): r = super().raw(lam); r[: s.nK] = s.Kc + s.rt * (r[: s.nK] - s.K0); return r
    def shift(s, r, lam, dl):
        r = r.copy()
        for k, e in s.errs(lam).items(): r[s.idx[k]] -= dl / e
        return r
    def raw4(s, v): v = np.asarray(v, float); dl = 0.0 if s.zero else D0 + SD * v[NK]; return s.shift(s.base(v[:NK]), v[:NK], dl)
    def score(s, v): return np.r_[(s.raw4(v) + s.corr)[s.keep], v[NK]]
def minimax4(m, cls, starts=8, seed=3, drop=()):
    """CFF1's sequential linear programme with the HSC shift as one more variable"""
    use = ~np.isin(m.samp, list(drop)); lo = 0.0 if cls == "A" else 1.0; best = (9e9, None); rng = np.random.default_rng(seed); n = NK + 1
    for st in range(starts):
        p = np.r_[np.ones(NK) if st == 0 else np.sort(rng.uniform(lo, 2.5, NK))[::-1] if cls == "C" else rng.uniform(0.3, 2.5, NK), 0.0]; tr = .5; Sc = m.score(p)[use]; t = np.abs(Sc).max()
        for it in range(60):
            Jm = np.array([(m.score(p + 1e-4 * np.eye(n)[k])[use] - Sc) / 1e-4 for k in range(n)]).T; o = -np.ones((len(Sc), 1)); A = np.vstack([np.hstack([Jm, o]), np.hstack([-Jm, o])]); b = np.r_[-Sc, Sc]
            if cls == "C": D = np.zeros((NK - 1, n + 1)); i = np.arange(NK - 1); D[i, i] = -1; D[i, i + 1] = 1; A = np.vstack([A, D]); b = np.r_[b, p[: NK - 1] - p[1:NK]]
            r = linprog(np.r_[np.zeros(n), 1.0], A_ub=A, b_ub=b, bounds=[(max(lo - p[k], -tr), min(tr, 5 - p[k])) for k in range(NK)] + [(max(-8 - p[NK], -4 * tr), min(8 - p[NK], 4 * tr)), (0, None)], method="highs")
            if r.status != 0: tr *= .5; continue
            q = p + r.x[:n]; Sq = m.score(q)[use]; tq = np.abs(Sq).max()
            if tq < t - 1e-6: p, Sc, t = q, Sq, tq; tr = min(tr * 1.5, 1.0)
            else: tr *= .4
            if tr < 1e-4: break
        if t < best[0]: best = (float(t), p)
    return best
def show(m, v, x=None):
    x = m.score(v) if x is None else x; o = {}
    for n in dict.fromkeys(m.samp): i = np.where(m.samp == n)[0]; j = i[np.argmax(np.abs(x[i]))]; o[n] = f"{x[j]:+.2f} ({m.labv[j][1]})" if n in ("KiDS", "HSC") else f"{x[j]:+.2f}"
    return "; ".join(f"{k} {w}" for k, w in o.items())
def job(a): lay, cls, full, corr, starts, drop = a; m = M4(lay, full=full); m.corr = np.zeros(len(m.lab)) if corr is None else np.array(corr); return minimax4(m, cls, starts, drop=drop)
def partC():
    P("LSC1 part C: form B unchanged (lambda = 1), measured stars; HSC-shear levels lowered by the published HSC against KiDS offset, KiDS on calibrated redshifts and shear bias"); one = np.ones(NK); base = {g: S.Model("L", g) for g in ("G0", "Gcal", "Gdeep")}; lev = {}
    for g, m in base.items(): m.raw(one); lev[g] = dict(m.lev)
    rm = J0("cache", "L_base.json")["xcop"]["canonical"]["rms"]; A = mine("lsc1_scale.json")["A"]["Legacy, calibrated"]["ALL"]
    def rows(kids, gas="G0", dl=D0, sd=SD, xxl=True):
        c = mine("cache", kids + ".json"); o = {("KiDS", f"{k} h{h}"): (math.log10(max(v["meas"], 1e-3) / v["pred"]), v["s"] / v["meas"] / S.LN10, v["Z"]) for h in HS for k, v in c["cells"]["canonical"][HH[h]].items()}
        for k, (v, e) in lev[gas].items():
            n, q = ("HSC", k[4:]) if k.startswith("HSC") else ("X-COP", "mean") if k == "X-COP" else (k.split(" level")[0].split(" h0")[0], "h0" + k.split(" h0")[1]); mv = (n == "HSC" and not q.startswith("A")) or n.startswith("eFEDS") or (n == "XXL" and xxl); w = v - dl if mv else v; f = math.hypot(e, sd) if mv else e; o[n, q] = (w, f, w / f)
        o["X-COP", "rms"] = (rm, 0.05, rm / 0.05); return o
    fail = lambda o: sorted({n for (n, q), v in o.items() if abs(v[2]) > 2}); V = {"primary": rows("LEG_bin_G0"), "record: no calibration, no shift": rows("ONE", dl=0, sd=0), "part A's own shift": rows("LEG_bin_G0", dl=A[0], sd=A[1]), "0.114 +- 0.029": rows("LEG_bin_G0", dl=.114), "XXL not moved": rows("LEG_bin_G0", xxl=False), "KiDS-1000, calibrated": rows("K1000_bin_G0"), "GDC1 calibrated gas": rows("LEG_bin_Gcal", "Gcal"), "HSC gas -0.092 dex": rows("LEG_bin_G0", "Gdeep"), "mean shift only (R = 1)": rows("LEG_shift_G0"), "n(z) carried with Z_B": rows("LEG_carried_G0"), "HSC shift only, KiDS as in the record": rows("ONE")}
    a, b = V["record: no calibration, no shift"], V["primary"]; P(f"\n{'sample and line':34s} {'record':>22s}   {'one scale':>22s}   (dex, error, score)")
    for k in b:
        if k[0] == "KiDS" and not any(x in k[1] for x in ("M3", "Mall", "IN-all")): continue
        P(f"{k[0] + ' ' + k[1]:34s} {a[k][0]:+.3f} {a[k][1]:.3f} {a[k][2]:+6.2f}   {b[k][0]:+.3f} {b[k][1]:.3f} {b[k][2]:+6.2f}{'  <-- over 2' if abs(b[k][2]) > 2 else ''}")
    P("\nwhat stays over 2:"); F = {k: fail(o) for k, o in V.items()}
    for k, o in V.items(): P(f"  {k:40s} {', '.join(F[k]) or 'nothing'}   (largest {max(o.items(), key=lambda q: abs(q[1][2]))[0]} {max((v[2] for v in o.values()), key=abs):+.2f})")
    sw = [k for k in V if k not in ("primary", "record: no calibration, no shift", "n(z) carried with Z_B", "HSC shift only, KiDS as in the record")]; frag = any(F[k] != F["primary"] for k in sw); W = "ONE SCALE CLOSES" if not F["primary"] else "DOES NOT CLOSE: " + ", ".join(F["primary"]); P(f"\nWORD C: {W}{' [FRAGILE]' if frag else ''}")
    def mean(o, ks): v = np.array([o[k][:2] for k in ks]); w = 1 / v[:, 1] ** 2; return float((w * v[:, 0]).sum() / w.sum()), float(1 / math.sqrt(w.sum()))
    P("\nform B against each kind of lensing, dex (data over form B, h 0.672)"); G = {"pointed (LoCuSS, CCCP, CLASH, SPT)": [(n, "h0.672") for n in ("LoCuSS", "CCCP", "CLASH", "SPT")], "KiDS heavy clusters": [("KiDS", "G-OUT-M3 h0.672")], "HSC eRASS1 stack, outer": [("HSC", "out h0.672")], "HSC groups (eFEDS)": [("eFEDS 2e+14", "h0.672"), ("eFEDS 5e+13", "h0.672")], "HSC on XXL": [("XXL", "h0.672")]}; res = {}
    for g, ks in G.items(): x, y = mean(a, ks), mean(V["primary"], ks); res[g] = [x, y]; P(f"  {g:38s} record {x[0]:+.3f} +- {x[1]:.3f}   one scale {y[0]:+.3f} +- {y[1]:.3f}")
    P("\nNot in the frozen list, reported. The offset does not say which survey is right. If HSC is right and KiDS is low, KiDS rises by the same 0.0835 +- 0.029 dex:")
    rv = {}
    for k, v in b.items():
        if k[0] == "KiDS" and "G-OUT-M3" in k[1]: rv[k] = ((v[0] + D0) / math.hypot(v[1], SD)); P(f"  {' '.join(k):28s} {v[0] + D0:+.3f} +- {math.hypot(v[1], SD):.3f} dex, {rv[k]:+.2f} sigma")
    P("  and the HSC rows go back to the record's values, up to " + f"{max(a[k][2] for k in a if k[0] == 'HSC'):+.2f} sigma")
    from scipy.stats import chi2
    P("\nNot in the frozen list, reported. KiDS outer band in its three independent mass groups (measured stars, catalogue gas), chi-square of form B:"); jt = {}
    for lab, o in (("shear as in the record", a), ("calibrated shear", b)):
        for h in HS: x = [o["KiDS", f"G-OUT-M{i} h{h}"][2] for i in (1, 2, 3)]; q = sum(v * v for v in x); jt[f"{lab} {h}"] = q; P(f"  {lab:24s} h {h}: {x[0]:+.2f} {x[1]:+.2f} {x[2]:+.2f}   chi-square {q:.1f} for 3, p {chi2.sf(q, 3):.3f}")
    P("neighbours' matter, DR6's ceiling (its prediction +1.5 %): G-OUT-M3 would read " + " / ".join(f"{(c['meas'] - 1.0155 * c['pred']) / c['s']:+.2f}" for c in (mine("cache", "LEG_bin_G0.json")["cells"]["canonical"][HH[h]]["G-OUT-M3"] for h in HS)))
    gc = {t: mine("cache", t + ".json")["cells"] for t in ("GATE_ONE_G1", "GATE_LEG_bin_G1", "GATE_LEG_carried_G1", "GATE_LEG_shift_G1", "GATE_K1000_bin_G1", "GATE_LEG_bin_G0", "GATE_ONET_G1", "GATE_LEG_binT_G1", "GATE_LEG_binR_G1", "LEG_bin_G0", "LEG_binT_G0", "LEG_binR_G0")}; m1 = json.load(open(os.path.join(os.path.dirname(HERE), "MIC1_measured_inputs_clusters", "cache_grade", "S0_G1.json")))["cells"]; d = max(abs(gc["GATE_ONE_G1"][f][h][k]["Z"] - m1[f][h][k]["Z"]) for f in m1 for h in m1[f] for k in m1[f][h])
    P(f"\nNot in the frozen list, reported: the gate card's own cluster cell (stars 0.034, A4 gas) on the calibrated stacks; the unchanged copy reproduces MIC1's stored cell to {d:.1e} in Z")
    P("  (per-tile leakage is NOT an admissible correction: lsc1_inject.out shows the fit takes out 5 to 9 % of the clusters' own shear; 'its remainder' removes only what that does not explain)")
    for t, l in (("GATE_ONE_G1", "as the gate stands"), ("GATE_LEG_bin_G1", "calibrated (main)"), ("GATE_LEG_carried_G1", "n(z) carried with Z_B"), ("GATE_LEG_shift_G1", "mean shift only"), ("GATE_K1000_bin_G1", "KiDS-1000, calibrated"), ("GATE_LEG_bin_G0", "calibrated, catalogue gas"), ("GATE_LEG_binT_G1", "calibrated, per-tile leakage"), ("GATE_LEG_binR_G1", "calibrated, its remainder"), ("LEG_bin_G0", "measured stars + cat. gas"), ("LEG_binT_G0", "  same, per-tile leakage"), ("LEG_binR_G0", "  same, its remainder")):
        P(f"  {l:28s} " + "; ".join(f"{f}: " + "/".join(f"{gc[t][f][h]['G-OUT-M3']['Z']:+.3f}" for h in ("h0672", "h0686")) + " over 2: " + (", ".join(sorted({f"{k} {h}" for h in ("h0672", "h0686") for k, v in gc[t][f][h].items() if abs(v["Z"]) > 2})) or "none") for f in ("canonical", "alt")))
    json.dump(dict(word=W, fragile=frag, fails=F, kinds=res, reverse={" ".join(k): v for k, v in rv.items()}, kids3=jt, rows={k: {" ".join(q): v for q, v in o.items()} for k, o in V.items()}), open(os.path.join(HERE, "tmp", "form_C.json"), "w"), indent=1, default=float)
def partD():
    os.makedirs(os.path.join(HERE, "sol"), exist_ok=True); P("LSC1 part D: every rule 'cold share = function of the baryons' on one lensing scale (KiDS calibrated; HSC-shear level shift free, prior 0.0835 +- 0.029 as one more score)"); rng = np.random.default_rng(1); ka = 0.0
    for l in (1, 2):
        a, z = R.Model3(l), M4(l, zero=True, full=True)
        for v in [np.ones(NK)] + [rng.uniform(.3, 2.5, NK) for _ in range(5)]: ka = max(ka, float(np.abs(a.raw(v) - z.raw4(np.r_[v, 0.0])).max()))
    P(f"KA4 CFF1's scores at zero shift: largest difference {ka:.1e}: {'PASS' if ka <= 1e-9 else 'FAIL'}"); q0, q1 = J0("cache", "L_base.json"), mine("cache", "ONE.json"); P(f"    unchanged copy of the KiDS set against CFF1's stored run: {max(abs(q0['cells'][f][h][k]['Z'] - q1['cells'][f][h][k]['Z']) for f in q0['cells'] for h in q0['cells'][f] for k in q0['cells'][f][h]):.1e} in Z")
    todo = [(l, c, f) for f in (False, True) for l in (1, 2) for c in ("C", "A")]; corr = {k: None for k in todo}; O = {}
    for rd in (1, 2, 3):
        with ProcessPoolExecutor(8) as ex: sol = list(ex.map(job, [(l, c, f, corr[l, c, f], 8, ()) for l, c, f in todo]))
        tags = [f"S{rd}{l}{c}{'x' if f else ''}" for l, c, f in todo]; js = [dict(tag=t, lam=list(map(float, v[:NK])), layout=l, set="LEG_bin", gas="G0") for t, (l, c, f), (_, v) in zip(tags, todo, sol)]; jf = os.path.join(HERE, "tmp", f"jobs_D{rd}.json"); json.dump(js, open(jf, "w")); [json.dump(dict(lam=j["lam"], layout=j["layout"], tag=j["tag"]), open(os.path.join(HERE, "sol", j["tag"] + ".json"), "w")) for j in js]
        cmd = [["nice", "-n", "15", sys.executable, os.path.join(HERE, "lsc1_kids.py"), f"{i}/{len(js)}", jf] for i in range(len(js))] + [["nice", "-n", "15", sys.executable, "-I", os.path.join(HERE, "lsc1_tab2.py"), str(j["layout"]), p, str(h), os.path.join(HERE, "sol", j["tag"] + ".json")] for j in js for p in ("HSC",) + C.PTN + ("S5",) for h in HS]
        with ThreadPoolExecutor(8) as ex: r = list(ex.map(lambda c: subprocess.run(c, capture_output=True, text=True), cmd))
        bad = [(" ".join(c[3:]), q.stderr[-400:]) for c, q in zip(cmd, r) if q.returncode]; assert not bad, bad[:2]
        C.J = J; nxt = []
        for t, (l, c, f), (tf, v) in zip(tags, todo, sol):
            m = M4(l, full=f); m.corr = np.zeros(len(m.lab)) if corr[l, c, f] is None else np.array(corr[l, c, f]); Dr, rms = m.direct(t); Dr = m.shift(Dr, v[:NK], D0 + SD * v[NK]); full_ = np.r_[Dr[m.keep], v[NK]]; gap = float(np.abs(full_ - m.score(v)).max()); corr[l, c, f] = list(Dr - m.raw4(v)); k = f"{l}{c}{'x' if f else ''}"; O[k] = dict(fast=tf, direct=float(np.abs(full_).max()), gap=gap, v=list(map(float, v)), delta=D0 + SD * v[NK], rms=rms, round=rd)
            P(f"round {rd} | layout {l} class {c} {'full X-COP line' if f else 'frozen lines   '} | t* fast {tf:.2f}, real graders {O[k]['direct']:.2f}, largest disagreement {gap:.3f} | HSC shift {O[k]['delta']:+.3f} dex, X-COP rms {rms:.3f}\n    lam " + " ".join(f"{x:.2f}" for x in v[:NK]) + "\n    " + show(m, v, full_))
            if gap > .10: nxt.append((l, c, f))
        C.J = J0; todo = nxt
        if not todo: break
    best = min(O[k]["direct"] for k in ("1C", "2C")); W = "A PHYSICAL FUNCTION EXISTS" if best <= 2 else "STILL NONE"; bx = min(O[k]["direct"] for k in ("1Cx", "2Cx")); P(f"\nWORD D: {W} (class C, smallest largest score {best:.2f}; with the full X-COP line {bx:.2f}; class A {min(O[k]['direct'] for k in ('1A', '2A')):.2f}, full line {min(O[k]['direct'] for k in ('1Ax', '2Ax')):.2f})")
    names = ["KiDS", "HSC", "LoCuSS", "CCCP", "CLASH", "XXL", "SPT", "eFEDS 2e+14", "eFEDS 5e+13", "X-COP"]
    with ProcessPoolExecutor(8) as ex: r = list(ex.map(job, [(l, "C", False, None, 3, (n,)) for l in (1, 2) for n in names]))
    for i, l in enumerate((1, 2)): P(f"class C, layout {l}, one sample left out (fast): " + "; ".join(f"{n} {r[i * len(names) + j][0]:.2f}" for j, n in enumerate(names)))
    json.dump(dict(word=W, sol=O), open(os.path.join(HERE, "tmp", "form_D.json"), "w"), indent=1, default=float)
if __name__ == "__main__":
    q = sys.argv[1]; partC() if q == "C" else partD(); open(os.path.join(HERE, f"lsc1_form_{q}.out"), "w").write("\n".join(OUT) + "\n")
