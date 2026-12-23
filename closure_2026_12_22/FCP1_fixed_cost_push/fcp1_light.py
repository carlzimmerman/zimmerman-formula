"""FCP1 step 2: light round lone galaxies. CLF5's lenses, errors, company, fit and voting rows, imported unchanged; halos exactly on the law (CLF5's ONE at stiffness 0) with shares from 3 to 1/y0. FROZEN_CRITERIA.md section 4.
python3 -B fcp1_light.py real | mutate -> fcp1_light_*.out, .json. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True; ME = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [os.path.join(os.path.dirname(ME), "CLF5_lone_galaxies_weigh_the_clock")]
import clf5_fit as F5; from clf5_fit import *; LG = []; BAD = 0; Y0 = (.01, .02, .03, .04, .05, .065, .08, .10, .13, .185)
def P(s=""): print(s, flush=True); LG.append(s)
def ck(ok, s):
    global BAD; BAD += not ok; P(("PASS " if ok else "FAIL ") + s)
ROWS = lambda c: {"main": {}, "A 1 +- 0.3": dict(sA=.3), "without rings inside 84 kpc": dict(r=V[2:]), "without rings beyond 400 kpc": dict(r=V[:10]), "lone rule 0.6 dex": dict(sel=c["l6"], co=1), "sources behind z + 0.3": dict(src="0.3"), "scatter 0.25 dex": dict(scat=.25)}
if __name__ == "__main__":
    mode = sys.argv[1]; F5.ONE_ = One(); D = Data(); CO = CP["CO"]; R5 = json.load(open(F5.HERE + "/clf5_real.json"))["rows"]; t = {}; memo = {}; cap = [np.flatnonzero(XF <= 1 / y * 1.0001) for y in Y0]; full = [np.array([np.argmin(abs(np.log(XF * y)))]) for y in Y0]; W1 = {}
    for nm, o in ROWS(D.c).items():
        key = (id(o.get("sel")), o.get("src", "0.2"), o.get("scat", .15))
        if key not in memo: B = [D.bin(b, 0, o.get("sel"), key[1], key[2]) for b in range(NB)]; memo[key] = B, {k: [model(*k, x["h"]) for x in B] for k in (("ORD", None, None), ("ONE", "canonical", 0.), ("ONE", "alt", 0.))}
        B, M = memo[key]; r = o.get("r", V); F = Fit([x["y"] for x in B], [inv(x["C"], x["n"], r) for x in B], r, CO[o.get("co", 0)], o.get("sA", .15)); real = F.y
        for ft in FT:
            m = M["ONE", ft, 0.]
            if mode == "mutate":
                y = min(((v, k) for k, v in json.load(open(ME + "/fcp1_light_real.json"))["light"][ft].items()))[1]; W1[ft] = y; k_ = math.log10(1.3 / .7) / DN; i_ = int(k_); ix = int(np.argmin(abs(XF - 30))); q = M["ONE", FT[1 - FT.index(ft)], 0.]; F.y = [3 * ((1 - k_ + i_) * x[i_][ix] + (k_ - i_) * x[i_ + 1][ix]) for x in q]
            od = F(M["ORD", None, None], True); F.cols = None; un = F(m, True); q = {}
            for y, c, f in zip(Y0, cap, full):
                F.cols = c; a = F(m, True); F.cols = f; z = F(m, True); q[f"{y:g}"] = dict(chi2=a["chi2"], N=a["N"], A=a["A"], X=[float(XF[j]) for j in a["X"]], bin=a["bin"], full=z["chi2"], fullN=z["N"], fullbin=z["bin"])
            F.cols = None; F.y = real; best = min(od["chi2"], min(v["chi2"] for v in q.values())); bf = min(od["chi2"], min(v["full"] for v in q.values()))
            for v in q.values(): v["S"] = math.sqrt(max(v["chi2"] - best, 0)); v["Sf"] = math.sqrt(max(v["full"] - bf, 0))
            t.setdefault(nm, {})[ft] = dict(ORD=od["chi2"], uncapped=un["chi2"], y=q); P(f"{nm}, {ft}: ordinary {od['chi2']:.1f}, uncapped {un['chi2']:.1f}; S " + " ".join(f"{v['S']:.2f}" for v in q.values()) + "; FILLED " + " ".join(f"{v['Sf']:.2f}" for v in q.values()))
            if mode == "real" and nm in R5: c5 = R5[nm][ft]["chi2"][0]; ck(abs(un["chi2"] - c5) < .05, f"(a) {nm}, {ft}: uncapped chi-square {un['chi2']:.2f}, CLF5 {c5:.2f}")
    J = {ft: {f"{y:g}": min(t[n][ft]["y"][f"{y:g}"]["S"] for n in t) for y in Y0} for ft in FT}; JF = {ft: {f"{y:g}": min(t[n][ft]["y"][f"{y:g}"]["Sf"] for n in t) for y in Y0} for ft in FT}; P("\ny0: " + " ".join(f"{y:g}" for y in Y0))
    for ft in FT:
        P(f"{ft}: weakest row " + " ".join(f"{v:.2f}" for v in J[ft].values()) + "; FILLED " + " ".join(f"{v:.2f}" for v in JF[ft].values()))
        for y in Y0: v = t["main"][ft]["y"][f"{y:g}"]; P(f"    y0 {y:g}: chi-square {v['chi2']:.1f} by bin {np.round(v['bin'], 1).tolist()}, N {np.round(v['N'], 2).tolist()}, X {np.round(v['X'], 1).tolist()}, A {v['A']:.2f}; FILLED {v['full']:.1f} by bin {np.round(v['fullbin'], 1).tolist()}, N {np.round(v['fullN'], 2).tolist()}")
    if mode == "mutate":
        Rl = json.load(open(ME + "/fcp1_light_real.json"))["light"]
        for ft in FT: a, b = Rl[ft][W1[ft]], J[ft][W1[ft]]; ck(word(a) != word(b), f"(d) {ft}, y0 {W1[ft]}: real {a:.2f} {word(a)}, planted 3 times too heavy {b:.1f} {word(b)}")
    json.dump(dict(y0=Y0, light=J, filled=JF, rows=t), open(f"{ME}/fcp1_light_{mode}.json", "w"), indent=0); P("ALL PASS" if not BAD else f"{BAD} FAIL"); P("Termination line: FCP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(f"{ME}/fcp1_light_{mode}.out", "w").write("\n".join(LG) + "\n"); sys.exit(1 if mode == "mutate" or BAD else 0)
