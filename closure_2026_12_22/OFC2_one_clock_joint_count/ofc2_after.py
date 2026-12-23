"""OFC2 rows AFTER THE FACT, written after the count was read; no vote. Which single input, moved by one error, moves X most? python3 -B ofc2_after.py -> ofc2_after.out/.json
kappa = 1/2, 5.41 and L* FITTED; footings never pooled. information only; adopts nothing; changes no gate word"""
from ofc2_core import *; import ofc2_core as K; Q = []; RES = {}
def P(s=""): print(s, flush=True); Q.append(s)
CD = load(); Z = np.load(HERE+"/ofc2_model/map.npz"); S_ = json.load(open(os.path.join(UP, "OPR6_heavy_galaxy_halo", "opr6_sparc.json"))); T0 = pairs_table(); H0 = curves_table(); NN = (1.0, 1.25, 1.5, 2.0, 3.0)
def curv(f, key=None, up=0.):
    m = [0.]; T = [0.]
    for k, v in S_[f].items(): A, s = v["out"][key] if key else (v["A"], v["s"]); m.append(float(k)); T.append((1-2*(A+up*s))/s**2)
    return np.array(m), np.array(T)-min(T)
def pairs_at(al): K.AL = al; o = pairs_table(); K.AL = .876; return o
def draws_table(pick):
    o = {}
    for f, (m, S, B) in pairs_counts().items(): w = np.maximum(np.nanmin(S-B, 2), 0); o[f] = (m, w[:, 0] if pick == "published" else np.sqrt(w[:, 1:]).mean(1)**2)
    return o
def onerow(i): return {f: (m, weakest(np.where(np.isfinite((S-B)[:, :, i:i+1]), (S-B)[:, :, i:i+1], np.nan))) for f, (m, S, B) in pairs_counts().items()}
TT = {"pairs weigh one error more (1.003)": pairs_at(1.003), "pairs weigh one error less (0.749)": pairs_at(.749), "published draw of the pairs alone": draws_table("published"), "mean of twelve draws alone": draws_table("mean"), "pairs' main row in place of the weakest": onerow(0), "pairs: DESI redshifts only": onerow(4), "pairs without the subtraction": pairs_table(False)}
best = lambda *t: math.sqrt(min(sum(t)))
P("OFC2 AFTER THE FACT, no vote; X at n = "+", ".join(f"{n:g}" for n in NN))
for f in FT:
    a0 = A0[f]; R = RES[f] = {}; P(f"\n== {f}"); M = {}; Y = {}
    for n in NN:
        N = np.load(f"{HERE}/ofc2_model/null_{f}_{n:g}.npz"); A = np.array([A_grid(CD[k], a0, n)[0][:, 0] for k in NAMES]); D = A-N["off"][0]; Y[n] = (D.mean(0), (N["sd"][0]**2).sum(0)/144, D.std(0, ddof=1)**2/12, A, N["off"][0])
    def row(lab, dm=0., cm=.2, scat=False, H=None, T=None, hs=1.):
        o = {}
        for n in NN: m, e2, r2, _, _ = Y[n]; e = np.sqrt((np.maximum(e2, r2) if scat else e2)+cm**2); o[n] = best(np.maximum((m+dm)/e, 0)**2, read(H or H0[f], Z[f"{f}|{n}|half"])*hs, read((T or T0)[f], Z[f"{f}|{n}|four"]))
        R[lab] = {f"{n:g}": v for n, v in o.items()}; P(f"  {lab:58s} "+" ".join(f"{v:.2f}" for v in o.values())); return o
    row("as counted"); row("clusters: common shift of one error (0.2) in the clock's favour", -.2); row("clusters: the same against it", .2); row("clusters: the scatter between clusters in the error", scat=True); row("clusters: common error 0.4", cm=.4)
    row("clusters: common shift of one 0.3 and error 0.3", -.3, .3); row("curves: A higher by one error at every mu", H=curv(f, None, 1.)); row("curves: A lower by one error at every mu", H=curv(f, None, -1.))
    G1 = {g: best(np.maximum(Y[1.][0]/np.sqrt(Y[1.][1]+.04), 0)**2, read(curv(f, g), mu_of(PG)), read(T0[f], mu_of(PG))) for g in next(iter(S_[f].values()))["out"]}; a, b = min(G1, key=G1.get), max(G1, key=G1.get); R["one galaxy out"] = G1; P(f"  curves: any one galaxy out, n = 1: {G1[a]:.2f} (without {a}) to {G1[b]:.2f} (without {b})"); row(f"curves: without {a}", H=curv(f, a))
    for lab, T in TT.items(): row(lab, T=T)
    row("all three one error in the clock's favour", -.2, H=curv(f, None, 1.), T=TT["pairs weigh one error more (1.003)"])
    row("milder everywhere: common 0.3, both other counts over 1.56", cm=.3, hs=1/1.56, T={f: (T0[f][0], T0[f][1]/1.56)})
    J = [i for i, k in enumerate(NAMES)]; m, e2, _, A, O = Y[1.]; o = [best(np.maximum((A-O)[[i for i in J if i != j]].mean(0)/np.sqrt(e2+.04), 0)**2, read(H0[f], mu_of(PG)), read(T0[f], mu_of(PG))) for j in J]; P(f"  clusters: any one cluster out, n = 1: {min(o):.2f} (without {NAMES[int(np.argmin(o))]}) to {max(o):.2f}"); R["one cluster out"] = dict(zip(NAMES, o))
P("\n"+END); open(HERE+"/ofc2_after.out", "w").write("\n".join(Q)+"\n"); json.dump(RES, open(HERE+"/ofc2_after.json", "w"), indent=1)
