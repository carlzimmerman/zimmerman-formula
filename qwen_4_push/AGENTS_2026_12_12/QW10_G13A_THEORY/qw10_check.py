#!/usr/bin/env python3
"""QW10_G13A_THEORY checker: re-derives every claimed number from the stored primitives.
Nothing is compared only to itself: L, sL and Z are rebuilt from each cell's own (R, d, s, p);
the H-Z combination is rebuilt from the three z bins; the factor table, the share sensitivity,
the paths and the word rule are recomputed.

    python3 qw10_check.py                 # the lane's own results file
    python3 qw10_check.py --file F        # one file (a twin or a control)
    python3 qw10_check.py --suite         # results + twins (each must FAIL) + controls (each must PASS)
Exit 0 iff every check passes.  kappa = 1/2 and X FITTED; footings never pooled; adopts nothing.
"""
import os, sys, json, math, hashlib
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
BAR_DEFAULT = 0.055652074

def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()

def stat_from(R, d, s, p):
    R = np.array(R); d = np.array(d); s = np.array(s); p = np.array(p)
    w = 1 / s ** 2; dm = (w * d).sum() / w.sum(); pm = (w * p).sum() / w.sum()
    L = math.log10(dm / pm); sL = math.sqrt(1 / w.sum()) / dm / math.log(10)
    Z = float((w * (d - p)).sum() / math.sqrt(w.sum()))
    return L, sL, Z

def check_file(path, verbose=True):
    """Returns (ok, list of (name, ok, detail))."""
    J = json.load(open(path)); C = J["cells"]; T = {r["variant"]: r for r in J["table"]}
    res = []
    def ck(name, ok, detail=""):
        res.append((name, bool(ok), detail))
        if verbose: print(f"  {name} {'PASS' if ok else 'FAIL'}" + (f": {detail}" if detail else ""))
    # C1 every cell's L, sL, Z rebuilt from its own (R, d, s, p)
    worst = (0.0, "")
    for k, c in C.items():
        L, sL, Z = stat_from(c["out"]["R"], c["out"]["dd"], c["out"]["ss"], c["out"]["pp"])
        for nm, a, b in (("L", L, c["out"]["L"]), ("sL", sL, c["out"]["sL"]), ("Z", Z, c["out"]["Z"])):
            d = abs(a - b)
            if d > worst[0]: worst = (d, f"{k}|{nm} {a!r} vs {b!r}")
    ck("C1 cell L/sL/Z rebuilt from (R,d,s,p)", worst[0] <= 1e-12, f"max |d| {worst[0]:.2e} {worst[1]}")
    # C2 the H-Z combination from the three z bins
    worst = (0.0, "")
    for v in T:
        for h in (0.672, 0.686):
            gs = [C[f"{v}|0.034|{h}|{s}"] for s in ("H_z1", "H_z2", "H_z3")]
            vv = np.array([g["out"]["L"] for g in gs]); ss = np.array([g["out"]["sL"] for g in gs])
            w = 1 / ss ** 2; m = float((w * vv).sum() / w.sum()); sm = float(1 / math.sqrt(w.sum()))
            tgt = T[v]["L672" if h == 0.672 else "L686"]; tgt_s = T[v]["sL672" if h == 0.672 else "sL686"]
            for d, tag in ((abs(m - tgt), "L"), (abs(sm - tgt_s), "sL")):
                if d > worst[0]: worst = (d, f"{v}|{h}|{tag}")
    ck("C2 H-Z combined rebuilt from the three z bins", worst[0] <= 1e-12, f"max |d| {worst[0]:.2e} {worst[1]}")
    # C3 dL column and the closes flags
    L0 = T["BASE"]["L672"]; L0b = T["BASE"]["L686"]
    bar = BAR_DEFAULT
    dw = max(abs(T[v]["dL672"] - (T[v]["L672"] - L0)) for v in T) if "dL672" in T["BASE"] else (
        max(abs(T[v]["dL672"] - (T[v]["L672"] - T[list(T)[0]]["L672"])) for v in T))
    bad = [v for v in T if bool(T[v]["closes"]) != bool(abs(T[v]["L672"]) <= bar and abs(T[v]["L686"]) <= bar)]
    ck("C3 dL column and closes flags", dw <= 1e-12 and not bad, f"max |d dL| {dw:.2e}; wrong closes {bad or 'none'}")
    # C4 the factor table
    fr = J["factors"]; F_req = 10 ** J["L0"]["h0672"]
    best = max(fr["rows"], key=lambda r: r["factor"])
    ok4 = abs(fr["F_req"] - F_req) <= 1e-12 and abs(fr["best_record"]["factor"] - best["factor"]) <= 1e-15
    ok4 &= abs(fr["F_req"] / fr["best_record"]["factor"] - 10 ** (J["L0"]["h0672"] - math.log10(fr["best_record"]["factor"]))) <= 1e-12
    ok4 &= all(abs(r["dex"] - math.log10(r["factor"])) <= 1e-12 for r in fr["rows"])
    xf = [r for r in fr["rows"] if r["what"].startswith("fitted share 5.41")][0]
    ok4 &= abs(xf["factor"] - J["share"]["X_fitted"] / J["share"]["X_chain"]) <= 1e-12
    ck("C4 factor table (F_req = 10^L0, best record-fixed factor, dex column)", ok4,
       f"F_req {fr['F_req']:.6f}, best {fr['best_record']['factor']:.6f}, gap {fr['F_req']/fr['best_record']['factor']:.4f}")
    # C5 share sensitivity and X_req
    P = J["share"]["points"]; Xs = [p["X"] for p in P]; Ls = [p["L"] for p in P]
    s1 = (Ls[1] - Ls[0]) / math.log10(Xs[1] / Xs[0]); s2 = (Ls[2] - Ls[1]) / math.log10(Xs[2] / Xs[1])
    slope = 0.5 * (s1 + s2)
    ok5 = abs(slope - J["share"]["slope_dec"]) <= 1e-12 and abs(s1 - J["share"]["s1"]) <= 1e-12 and abs(s2 - J["share"]["s2"]) <= 1e-12
    ok5 &= abs(s1 - s2) / abs(slope) <= 0.10
    Xreq = Xs[0] * 10 ** ((bar - Ls[0]) / slope); Xreq0 = Xs[0] * 10 ** ((0.0 - Ls[0]) / slope)
    ok5 &= abs(Xreq - J["share"]["X_req_bar"]) <= 1e-9 and abs(Xreq0 - J["share"]["X_req_zero"]) <= 1e-9
    ok5 &= abs(J["share"]["slope_ln"] - slope / math.log(10.0)) <= 1e-12
    sh = J["share"]; Lt = T["V4track541"]
    for a, b in ((sh["X_req_bar_both"], max(Xs[0] * 10 ** ((bar - Ls[0]) / slope), Xs[0] * 10 ** ((bar - T["BASE"]["L686"]) / slope))),
                 (sh["X_req_zero_both"], max(Xs[0] * 10 ** ((0.0 - Ls[0]) / slope), Xs[0] * 10 ** ((0.0 - T["BASE"]["L686"]) / slope))),
                 (sh["X_req_bar_track_both"], max(sh["X_fitted"] * 10 ** ((bar - Lt["L672"]) / slope), sh["X_fitted"] * 10 ** ((bar - Lt["L686"]) / slope))),
                 (sh["X_req_zero_track_both"], max(sh["X_fitted"] * 10 ** ((0.0 - Lt["L672"]) / slope), sh["X_fitted"] * 10 ** ((0.0 - Lt["L686"]) / slope)))):
        ok5 &= abs(a - b) <= 1e-9
    ck("C5 share sensitivity (smooth, <=10 %) and X_req algebra", ok5,
       f"slope {slope:+.5f}/decade, s1-s2 {abs(s1-s2)/abs(slope):.2%}, X_req {Xreq:.4f}")
    # C6 the paths
    pa = J["path"]; acc = pa["start"]
    for st in pa["steps"]:
        ok = abs(st["d"] - (T[st["to"]]["L672"] - T[st["frm"]]["L672"])) <= 1e-12
        acc += st["d"]
        if not ok: break
    ok6 = ok and abs(acc - pa["end"]) <= 1e-12 and abs(pa["sum"] - sum(s["d"] for s in pa["steps"])) <= 1e-12 and abs(pa["end"] - pa["residual"]) <= 1e-12
    ck("C6 decomposition path sums to its endpoint", ok6, f"end {pa['end']:+.6f}, sum {pa['sum']:+.6f}")
    # C7 K0 against ESH1's committed cells
    k0 = J["k0"]; d0 = max(abs(v["d"]) for v in k0.values())
    ok7 = d0 <= 1e-9 and abs(k0["HZ|0.672"]["mine"] - J["L0"]["h0672"]) <= 1e-12
    ck("C7 K0 reproduces ESH1's committed cells and H-Z combined", ok7, f"max |d| {d0:.2e}")
    # C8 K1: the record's G13a cells and dM
    k1 = J["k1"]; ok8 = True; det = []
    for h in ("h0672", "h0686"):
        c = k1[h]
        for lab in ("M3", "Mall"):
            zr = (c[lab]["meas"] - c[lab]["pred"]) / c[lab]["s"]
            ok8 &= abs(zr - c[lab]["Z"]) <= 1e-9 and abs(zr - c[f"Z_recomputed_{lab}"]) <= 1e-9 and abs(zr - c[f"Z_stored_{lab}"]) <= 1e-9
        ok8 &= abs((c["M3"]["ratio"] - c["Mall"]["ratio"]) - c["dM"]) <= 1e-12
        ok8 &= abs(math.log10(c["M3"]["meas"] / c["M3"]["pred"]) - c["M3"]["ratio"]) <= 1e-12
        det.append(f"{h} dM {c['dM']:+.6f}")
    ck("C8 K1: Z recomputed from meas/pred/s and dM from the ratios", ok8, "; ".join(det))
    # C9 the word follows the frozen rule
    qual = [v for v in T if T[v].get("record_fixed") and bool(T[v]["closes"]) and v not in ("BASE",)]
    word = "OFFSET-EXPLAINED" if qual else "OFFSET-IRREDUCIBLE"
    ok9 = word == J["verdict"]["word"] and sorted(qual) == sorted(J["verdict"]["qualifying"])
    ok9 &= abs(J["verdict"]["best_single_L"] - min([T[v]["L672"] for v in T if T[v].get("record_fixed") and v != "BASE"])) <= 1e-12
    ck("C9 the word follows the rule", ok9, f"word {J['verdict']['word']}, qualifying {qual or 'none'}")
    # C10 the variants are one substitution each (criteria K2), the footing check (K4), the tercile trend (K6)
    V = J["variants"]
    one = []
    for v, d in V.items():
        n = len(d["subs"])
        if v in ("BASE",): one.append(n == 0)
        elif v == "V4track541": one.append(n == 2 and sorted(d["subs"]) == sorted(V["V4track"]["subs"] + ["x:5.41"]))
        elif v in ("MAXFAV", "MAXFAVg111"): one.append(n >= 2)          # the joint envelope, never qualifying
        else: one.append(n == 1)
    ok10 = all(one) and J.get("footing_maxrel", 1.0) <= 1e-6
    tr = []
    for h in ("h0672", "h0686"):
        c = J["k1"][h]
        tr.append(abs(c["trend_data"] - math.log10(c["M3"]["meas"] / c["Mall"]["meas"])) <= 1e-12
                  and abs(c["trend_model"] - math.log10(c["M3"]["pred"] / c["Mall"]["pred"])) <= 1e-12
                  and abs(c["trend_residual"] - (c["trend_data"] - c["trend_model"])) <= 1e-12
                  and abs(c["dM"] - c["trend_residual"]) <= 1e-12)
    ok10 &= all(tr)
    ck("C10 variants are one substitution each (V4track541 = the word statement), footing <= 1e-6, tercile trend", ok10,
       f"footing {J.get('footing_maxrel'):.1e}; trends " + ", ".join(f"{h} data {J['k1'][h]['trend_data']:+.4f} model {J['k1'][h]['trend_model']:+.4f}" for h in ("h0672", "h0686")))
    # C11 the pinned record constants and the input hashes
    ok10 = True; det10 = []   # C11
    try:
        import importlib.util
        sp = importlib.util.spec_from_file_location("ocs1_formb", os.path.join(REPO, "closure_2026_11_19", "OCS1_independent_outer_cluster_shear", "ocs1_formb.py"))
        F = importlib.util.module_from_spec(sp); sp.loader.exec_module(F)
        ok10 &= abs(float(F.NS["NAT_RRAT"]) - J["share"]["X_chain"]) <= 1e-12
        det10.append(f"NAT_RRAT {float(F.NS['NAT_RRAT']):.15f}")
    except Exception as e:
        ok10 = False; det10.append(f"import failed: {e}")
    for p_, h_ in J.get("inputs", {}).items():
        fp = os.path.join(REPO, p_)
        if not os.path.exists(fp) or sha(fp) != h_: ok10 = False; det10.append(f"hash mismatch {p_}")
    ck("C11 the chain's share is the record's NAT_RRAT, and every input hash matches", ok10, "; ".join(det10))
    ok = all(r[1] for r in res)
    return ok, res

if __name__ == "__main__":
    if "--suite" in sys.argv:
        base = os.path.join(HERE, "QW10_G13A_THEORY_results.json")
        ok0, _ = check_file(base)
        print(f"\nresults file: {'CHECKER PASS' if ok0 else 'CHECKER FAIL'}")
        allok = ok0
        for d, expect_fail in (("twins", True), ("controls", False)):
            dd = os.path.join(HERE, d)
            files = sorted(f for f in os.listdir(dd) if f.endswith(".json")) if os.path.isdir(dd) else []
            good = 0
            print(f"\n{d}: {len(files)} files (each must {'FAIL' if expect_fail else 'PASS'})")
            for f in files:
                okf, _ = check_file(os.path.join(dd, f), verbose=False)
                behaved = (not okf) if expect_fail else okf
                good += behaved
                print(f"  {f}: {'CHECKER FAIL (caught)' if not okf else 'CHECKER PASS'}{'' if behaved else '   <-- WRONG BEHAVIOUR'}")
            print(f"  {d}: {good}/{len(files)} {'FAIL on content' if expect_fail else 'PASS'}")
            allok &= (good == len(files) and len(files) > 0)
        print(f"\nSUITE {'OK' if allok else 'NOT OK'}")
        sys.exit(0 if allok else 1)
    path = sys.argv[sys.argv.index("--file") + 1] if "--file" in sys.argv else os.path.join(HERE, "QW10_G13A_THEORY_results.json")
    ok, res = check_file(path)
    print(f"\n{os.path.basename(path)}: {'CHECKER PASS' if ok else 'CHECKER FAIL'} ({sum(1 for r in res if r[1])}/{len(res)})")
    sys.exit(0 if ok else 1)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
