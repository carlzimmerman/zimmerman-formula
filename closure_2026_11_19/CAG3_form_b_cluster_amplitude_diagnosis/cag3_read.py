#!/usr/bin/env python3
"""CAG3 read-out (CANDIDATES_FROZEN.md, AMENDMENTS.md): words per candidate and footing on all keys. Reads cag3_hsc.json and
cache_jobs/ (cag3_kids.py). Writes cag3.out / cag3_results.json. kappa = 1/2 and X FITTED; cold dark energy, never a particle; not theory closed."""
import os, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); CJ = os.path.join(HERE, "cache_jobs"); HH = ("h0672", "h0686"); FSs = ("0.034", "0.0615"); FT = ("canonical", "alt")
L = []
def P(s=""): print(s); L.append(s)
J = lambda n, fs: json.load(open(os.path.join(CJ, f"{n}_{fs}.json")))
H = json.load(open(os.path.join(HERE, "cag3_hsc.json"))); HR = H["res"]
def word(v, Z, s):
    if s > 0.12: return "NO VERDICT (no power)"
    if abs(Z) <= 2: return "PASSES"
    if Z > 2 and v >= 0.12: return "STILL FAILS"
    if Z < -2 and v <= -0.12: return "FAILS LOW"
    return "NO VERDICT (over 2, offset < 0.12 dex)"
wd = lambda x: word(x["v"], x["Z"], x["s"])
xok = lambda x: abs(x["mean"]) <= 0.05 and x["rms"] <= 0.10
B = {fs: J("BASE", fs) for fs in FSs}
def keys_pass(O, ft):
    c = O["cells"][ft]; d = {k: all(abs(c[h][k]["Z"]) <= 2 for h in HH) for k in c["h0672"]}
    d["X-COP"] = xok(O["xcop"][ft]); d["groups"] = abs(O["groups"][ft]["Z"]) <= 2; return d
KA2 = all(abs(B["0.034"]["cells"]["canonical"][h]["G-OUT-M3"]["Z"] - v) <= 0.01 for h, v in zip(HH, (4.408, 4.074))) and all(abs(B["0.0615"]["cells"]["canonical"][h]["G-OUT-M3"]["Z"] - v) <= 0.01 for h, v in zip(HH, (4.130, 3.809)))
KA2 &= abs(B["0.034"]["xcop"]["canonical"]["mean"] - 0.013) <= 0.001 and abs(B["0.0615"]["xcop"]["canonical"]["mean"] - 0.005) <= 0.001
KA1 = H["KA1"] <= 1e-6; KA3 = H["KA3"] <= 1e-12
P("CAG3 read-out: candidates NOT ADOPTED; kappa = 1/2 and X FITTED; cold dark energy, never a particle; not theory closed")
P(f"KA1 (HSC base = ESH1) {'PASS' if KA1 else 'FAIL'}; KA2 (KiDS base = SHP20 / ZN4) {'PASS' if KA2 else 'FAIL'}; KA3 (hook off = record) {'PASS' if KA3 else 'FAIL'}")
for fs in FSs:
    for ft in FT:
        c = B[fs]["cells"][ft]; P(f"BASE {ft} f* {fs}: " + "; ".join(f"{k} " + "/".join(f"{c[h][k]['Z']:+.2f}" for h in HH) for k in c["h0672"]) + f"; X-COP {B[fs]['xcop'][ft]['mean']:+.3f} {B[fs]['xcop'][ft]['rms']:.3f}; groups Z {B[fs]['groups'][ft]['Z']:+.2f}")
RES = {}
for K in ("K1", "K2", "K3", "K4", "K5"):
    P(f"\n=== {K}"); r = RES[K] = {}
    for ft in FT:
        cells = [k for k in HR["BASE"] if k.startswith(ft + "|")]
        Lo = {k: HR[K][k]["0"]["L"] for k in cells}; La = {k: HR[K][k]["0"]["Lanc"] for k in cells}; A = {k: HR[K][k]["0"]["A"] for k in cells}
        dL = {k: HR[K][k]["0"]["L"]["v"] - HR["BASE"][k]["0"]["L"]["v"] for k in cells}
        closes = all(wd(Lo[k]) == "PASSES" and wd(La[k]) == "PASSES" for k in cells)
        partly = all(dL[k] <= -0.05 for k in cells)
        hsc_brk = [f"HSC shape {k.split('|', 1)[1]} {wd(A[k])}" for k in cells if wd(HR['BASE'][k]['0']['A']) == "PASSES" and wd(A[k]) != "PASSES"]
        hsc_brk += [f"HSC level {k.split('|', 1)[1]} FAILS LOW" for k in cells if wd(Lo[k]) == "FAILS LOW" or wd(La[k]) == "FAILS LOW"]
        frag = []
        for k in cells:
            w0 = wd(Lo[k])
            for g in ("+", "-"):
                if wd(HR[K][k][g]["L"]) != w0: frag.append(f"gas{g}0.04 {k.split('|', 1)[1]}: {w0} -> {wd(HR[K][k][g]['L'])}")
            ha = HR[K][k]["0"]["HA"]; wha = word(ha["L"], ha["Z"], ha["sL"])
            if wha != w0: frag.append(f"H-A {k.split('|', 1)[1]}: {wha}")
        brk = []; moved = []; kz = {}
        for fs in FSs:
            O = J(K, fs); kb = keys_pass(B[fs], ft); kc = keys_pass(O, ft)
            brk += [f"{k}@{fs}" for k in kb if kb[k] and not kc[k]]; moved += [f"{k}@{fs}" for k in kb if not kb[k] and kc[k]]
            c = O["cells"][ft]; kz[fs] = {k: [c[h][k]["Z"] for h in HH] for k in c["h0672"]}
            P(f"  {ft} f* {fs} KiDS: " + "; ".join(f"{k} " + "/".join(f"{c[h][k]['Z']:+.2f}" for h in HH) for k in c["h0672"]) + f"; X-COP {O['xcop'][ft]['mean']:+.3f} {O['xcop'][ft]['rms']:.3f}; groups Z {O['groups'][ft]['Z']:+.2f}")
        sparc_same = all(json.dumps(B[fs]["sparc"][ft], default=float) == json.dumps(J(K, fs)["sparc"][ft], default=float) for fs in FSs)
        allbrk = brk + hsc_brk + ([] if sparc_same else ["SPARC changed"])
        if closes and not allbrk: w = "CLOSES"
        elif allbrk: w = "BREAKS " + ", ".join(allbrk)
        elif partly: w = "PARTLY"
        else: w = "STILL FAILS"
        if partly and not closes and not all(dL[k] <= -0.05 for k in cells): w = "NO VERDICT (cells disagree)"
        r[ft] = dict(word=w, hsc_Lout=[round(Lo[k]["v"], 3) for k in cells], hsc_Lanc=[round(La[k]["v"], 3) for k in cells], hsc_A=[round(A[k]["v"], 3) for k in cells],
                     hsc_words=[(wd(Lo[k]), wd(La[k]), wd(A[k])) for k in cells], dL=[round(dL[k], 3) for k in cells], kids_broken=brk, kids_moved_in=moved, hsc_broken=hsc_brk, fragile=frag, sparc_same=sparc_same, kz=kz)
        P(f"  {ft} HSC L_out {r[ft]['hsc_Lout']} L_anc {r[ft]['hsc_Lanc']} A {r[ft]['hsc_A']} (cells f*/h 0.034/0.672, 0.034/0.686, 0.0615/0.672, 0.0615/0.686); dL_out {r[ft]['dL']}")
        P(f"  {ft} KiDS broken {brk or 'none'}; moved in {moved or 'none'}; HSC broken {hsc_brk or 'none'}; SPARC identical {sparc_same}; FRAGILE {frag[:4] or 'no'}")
    st = [s for s in J(K, "0.034")["shp20"]]; me = [s["Mend_over_Mfair"] for s in st if not s.get("xc")]
    cap = 59.5 / 5.271456179571295 if K == "K4" else 1.0
    budget = (max(me) <= cap * (1 + 1e-6) if me else True) if K in ("K3", "K4", "K5") else True   # A3: as frozen
    P(f"  budget: M_cold(r_ta) / (X M_b,tot) median {np.median(me):.3f}, max {max(me):.3f} (limit {cap:.3f}): {'PASS' if budget else 'FAIL'}" + (f"; K2 x_ta past zoom edge {sum(1 for s in st if s.get('past_edge'))} of {sum(1 for s in st if 'past_edge' in s)}" if K in ("K2", "K5") else ""))
    mut = H["MUT"][K]["bites"]
    M = J(K + "MUT", "0.034"); txt = []
    for h in HH:
        z0 = B["0.034"]["cells"]["canonical"][h]["G-OUT-M3"]["Z"]; zc = J(K, "0.034")["cells"]["canonical"][h]["G-OUT-M3"]["Z"]; zm = M["cells"]["canonical"][h]["G-OUT-M3"]["Z"]; txt.append(f"{h} cand {zc - z0:+.2f} mutant {zm - z0:+.2f}")
    P(f"  MUTATE on HSC L_out (frozen test): {'BITES' if mut else 'DOES NOT BITE'}; on KiDS G-OUT-M3 (reported): {'; '.join(txt)}")
    ok = KA1 and KA2 and KA3 and mut and budget
    for ft in FT:
        w = r[ft]["word"]; r[ft]["word"] = (w if ok else f"NO VERDICT (reads {w})") + (" [FRAGILE]" if r[ft]["fragile"] else "")
    r["checks"] = dict(mut=mut, budget=budget)
P("\nSUMMARY")
for K, r in RES.items(): P(f"  {K}: canonical {r['canonical']['word']} | alt {r['alt']['word']}")
json.dump(dict(KA1=KA1, KA2=KA2, KA3=KA3, res=RES), open(os.path.join(HERE, "cag3_results.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "cag3.out"), "w").write("\n".join(L) + "\n")
