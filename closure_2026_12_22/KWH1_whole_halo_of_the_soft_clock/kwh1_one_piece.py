"""KWH1, after the words, no vote (a question from the session that keeps the closing rows): is it the shell or the softer clock that light likes? The same light fit with halos in ONE PIECE only: (full) the core that reaches the end of its own soft part, share fixed, as CLF5's TERM; (any) the same or any smaller share. S against the same reference as the lane: the smaller of ordinary halos and the whole-halo family's best, row by row.
python3 -B kwh1_one_piece.py -> kwh1_one_piece.out, .json"""
from kwh1_light import *; import kwh1_light as KL
F5.ONE_ = One(); D = Data(); CO = CP["CO"]; R = json.load(open(HERE + "/kwh1_light_real.json")); LG.clear(); o_ = {}; memo = {}; T = {}
for th in TH3:
    X, o, G = tab(th); o, G = o.copy(), G.copy()
    ok = [i for i in range(NM_) if (o[i, :, 3] < 0).any()]; print(f"theta {th:g}: one-piece halos of share 0.3 or more exist up to mu r_M {K.MT[ok[-1]]:.2f}; beyond, the last one is used (kind to one piece); largest share at mu r_M 0.03, 0.08, 0.2: " + ", ".join(f"{o[int(np.argmin(abs(K.MT[:NM_] - q))), :, 6][o[int(np.argmin(abs(K.MT[:NM_] - q))), :, 3] < 0].max():.1f}" for q in (.03, .08, .2)), flush=True)
    for i in range(NM_):
        if i not in ok: o[i], G[i] = o[ok[-1]], G[ok[-1]]
    for i in range(NM_): j = np.flatnonzero(o[i, :, 3] < 0); a = o[i, j[-1]].copy(), G[i, j[-1]].copy(); k = np.flatnonzero(o[i, :, 3] >= 0); o[i, k], G[i, k] = a
    T[th] = X, o, G
KL._t.clear(); KL._t.update(T); KL._b.clear()
for nm, r_ in ROWS(D.c).items():
    key = (id(r_.get("sel")), r_.get("src", "0.2"), r_.get("scat", .15))
    if key not in memo: B = [D.bin(b, 0, r_.get("sel"), key[1], key[2]) for b in range(NB)]; memo[key] = B, {(f, m, th): [wmodel(f, m, th, B[b]["h"]) for b in range(NB)] for f in FT for m, th in GR}
    B, M = memo[key]; r = r_.get("r", V); F = Fit([x["y"] for x in B], [inv(x["C"], x["n"], r) for x in B], r, CO[r_.get("co", 0)], r_.get("sA", .15))
    for f in FT:
        q = R["rows"][nm][f]; best = min(q["ORD"]["chi2"], min(v["chi2"] for v in q["W"].values()))
        for m, th in GR:
            F.cols = None; a = F(M[f, m, th], True); F.cols = np.array([len(T[th][0]) - 1]); c = F(M[f, m, th], True); F.cols = None; o_[f, m, th, nm] = dict(any=a["chi2"], full=c["chi2"], Sany=math.sqrt(max(a["chi2"] - best, 0)), Sfull=math.sqrt(max(c["chi2"] - best, 0)), whole=q["W"][f"{m:g}|{th:g}"]["S"], N=c["N"], Nany=a["N"], Xany=[float(T[th][0][j]) for j in a["X"]])
P("S of light, weakest row (main row). mu: " + " ".join(f"{m:g}" for m in MU7)); out = {}
for f in FT:
    for th in TH3:
        for k, t in (("whole", "whole halo, shell allowed"), ("Sany", "one piece, any share"), ("Sfull", "one piece, full")):
            w = [min(o_[f, m, th, n][k] for n in ROWS(D.c)) for m in MU7]; out[f"{f}|{th:g}|{k}"] = w; P(f"{f} theta {th:g}, {t}: " + " ".join(f"{x:.2f}" for x in w) + "   (" + " ".join(f"{o_[f, m, th, 'main'][k]:.2f}" for m in MU7) + ")")
        P("    main row, full: chi-square " + " ".join(f"{o_[f, m, th, 'main']['full']:.1f}" for m in MU7) + f"; ordinary {R['rows']['main'][f]['ORD']['chi2']:.1f}; N at 3.5 and 5: {np.round(o_[f, 3.5, th, 'main']['N'], 2).tolist()}, {np.round(o_[f, 5., th, 'main']['N'], 2).tolist()}")
P("Free numbers in the light fit: ordinary halos 9 (ordinary matter and halo mass in each of 4 bins, one amount for the surroundings); whole halo 9 (the same, with the share X for the halo mass), plus the choice of mu and theta; one piece, full: 5"); P("Termination line: KWH1; " + K.END)
json.dump(dict(mu=MU7, S=out, fits={"|".join(map(str, k)): v for k, v in o_.items()}), open(HERE + "/kwh1_one_piece.json", "w"), indent=0); open(HERE + "/kwh1_one_piece.out", "w").write("\n".join(LG) + "\n")
