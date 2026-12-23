"""MELT step 3a: light round lone galaxies for a calm core on the law that ends at e, inside ordinary cold outskirts. CLF5's lenses, errors, company and fit and KWH1's seven rows, imported unchanged; the halo is CLF5's "core plus rest" with the edge e put in.
python3 -B melt_light.py real | mutate -> melt_light_real.json, .out (mutate: planted halo three times too heavy; the word at the kindest edge must turn, exit 1). Kindest case: the outskirts do not dive through the core (melt_core.py B)."""
import os, sys; sys.dont_write_bytecode = True; ME = os.path.dirname(os.path.abspath(__file__)); UP2 = os.path.dirname(os.path.dirname(ME)); sys.path[:0] = [os.path.join(UP2, "CLF5_lone_galaxies_weigh_the_clock"), os.path.join(UP2, "KWH1_whole_halo_of_the_soft_clock")]
import clf5_fit as F5; from clf5_fit import *; from kwh1_light import ROWS; LG = []; _r = {}
def P(s=""): print(s, flush=True); LG.append(s)
ED_ = (("1.33 r_M", "r", 1.333), ("4 r_M", "r", 4.), ("50 kpc", "k", 50.), ("100 kpc", "k", 100.), ("170 kpc", "k", 170.), ("300 kpc", "k", 300.))
def rest(ft, ed):
    """clf5_fit.base('REST') with the core's end put in"""
    if (ft, ed) in _r: return _r[ft, ed]
    _, kd, v = next(q for q in ED_ if q[0] == ed); o = np.zeros((len(LB), len(XF), NR))
    for i, l in enumerate(LB):
        M = 10 ** l; r = rM(M, ft); e = v * r if kd == "r" else v; x = -.5 + math.sqrt(.25 + (e / r) ** 2); G = np.full(len(PP), 1 + x); q = PP < e
        if q.any(): G[q] = project(T, ell0(XI), e / r, PP[q] / e)
        Mt = (1 + XF) * M; c = cM(Mt); rs = RV12 * (Mt / 1e12) ** (1 / 3) / c; B = np.where(e < c * rs, np.maximum(Mt - (1 + x) * M, 0) / np.maximum(nf(c) - nf(e / rs), 1e-9), 0.); o[i] = ringav((M * G + B[:, None] * (gN(PP / rs[:, None]) - ball(PP / e, np.minimum(e / rs, 59.)))) / np.pi / PP ** 2 / 1e6)
    _r[ft, ed] = o; return o
def rm(ft, ed, h): b = rest(ft, ed); return np.array([np.einsum("rm,mxr->xr", h, b[k:k + NM]) for k in range(33)])
if __name__ == "__main__":
    mode = sys.argv[1]; D = Data(); CO = CP["CO"]; memo = {}; t = {}; E = [q[0] for q in ED_]; k_ = math.log10(1.3 / .7) / DN; i_ = int(k_)
    for nm, o in ROWS(D.c).items():
        key = (id(o.get("sel")), o.get("src", "0.2"), o.get("scat", .15)); r = o.get("r", V)
        if key not in memo: B = [D.bin(b, 0, o.get("sel"), key[1], key[2]) for b in range(NB)]; memo[key] = B, {"ORD": [model("ORD", None, None, x["h"]) for x in B], **{(f, e): [rm(f, e, x["h"]) for x in B] for f in FT for e in E}}
        B, M = memo[key]; F = Fit([x["y"] for x in B], [inv(x["C"], x["n"], r) for x in B], r, CO[o.get("co", 0)], o.get("sA", .15))
        for f in FT:
            if mode == "mutate": F.y = [3 * ((1 - k_ + i_) * M["ORD"][b][i_, 60] + (k_ - i_) * M["ORD"][b][i_ + 1, 60]) for b in range(NB)]
            od = F(M["ORD"], True); q = {e: F(M[f, e], True) for e in E}; best = min(od["chi2"], min(v["chi2"] for v in q.values()))
            t.setdefault(nm, {})[f] = dict(ORD=dict(chi2=od["chi2"], S=math.sqrt(max(od["chi2"] - best, 0))), W={e: dict(chi2=v["chi2"], N=v["N"], A=v["A"], X=[float(XF[j]) for j in v["X"]], S=math.sqrt(max(v["chi2"] - best, 0))) for e, v in q.items()}); P(f"{nm}, {f}: chi-square ordinary halos {od['chi2']:.1f}; core and outskirts " + ", ".join(f"{e} {q[e]['chi2']:.1f}" for e in E))
    J = {f: {**{e: min(t[n][f]["W"][e]["S"] for n in t) for e in E}, "ordinary": min(t[n][f]["ORD"]["S"] for n in t)} for f in FT}; P()
    for f in FT:
        P(f"{f}, errors in the kindest row: " + ", ".join(f"{e} {v:.2f}" for e, v in J[f].items())); P(f"{f}, errors in the main row: " + ", ".join(f"{e} {t['main'][f]['W'][e]['S']:.2f}" for e in E) + f", ordinary {t['main'][f]['ORD']['S']:.2f}")
        for e in E: v = t["main"][f]["W"][e]; P(f"    {e}: N {np.round(v['N'], 2).tolist()}, whole share {np.round(v['X'], 1).tolist()}, A {v['A']:.2f}")
    bad = 0
    if mode == "mutate":
        R = json.load(open(ME + "/melt_light_real.json"))["S"]
        for f in FT: a, b = R[f]["100 kpc"], t["main"][f]["W"]["100 kpc"]["chi2"]; ok = b - 48.7 > 25; bad += ok; P(f"{f}: planted chi-square at 100 kpc {b:.0f}: {'bites' if ok else 'DOES NOT BITE'}")
    P("Termination line: CKP1 MELT; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); json.dump(dict(S=J, rows=t), open(f"{ME}/melt_light_{mode}.json", "w"), indent=0); open(f"{ME}/melt_light_{mode}.out", "w").write("\n".join(LG) + "\n"); sys.exit(1 if mode == "mutate" and bad == 2 else 0)
