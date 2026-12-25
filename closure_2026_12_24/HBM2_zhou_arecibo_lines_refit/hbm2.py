"""HBM2 (FROZEN_CRITERIA.md). usage: hbm2.py prep | run LABEL...   The model is HBM1's, imported unedited."""
import os, sys, json, math, time, pickle, warnings; warnings.filterwarnings("ignore")
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); P = os.path.join(H, "..", "HBM1_gas_rich_ultra_diffuse_best_measurement"); sys.path.insert(0, P)
import hbm1_lib as L
E = os.path.join(L.REPO, "_external_data"); W = E + "/hbm2"
def rows_C():
    """Zhou's Arecibo rows with their raw spectrum; table columns by the byte ranges in its header"""
    T = {}
    for l in open(os.path.join(L.ZD, "raw/iop/apjae99dct2_mrt.txt")):
        if l.startswith("SMDG"): T[l[:18].strip()] = (int(l[31:42]), float(l[203:211]))
    out = []
    for i, r in enumerate(L.sample_B()):
        if r["survey"] != "ALFALFA": continue
        a, cz = T[r["name"]]; p = f"{W}/{a}.fits.gz"
        if not os.path.exists(p): print("no spectrum", a); continue
        v, f = L.M.read_spec(p); k = np.isfinite(f); v, f = v[k], f[k]; far = np.abs(v - cz) > 300
        if far.sum() < 50: print("noise not measurable", a); continue
        z = f[far] - np.median(f[far]); sd = 1.4826 * np.median(np.abs(z)); r.update(i=i, agc=a, cz=cz, v=v, f=f, rms=float(np.std(z[np.abs(z) < 5 * sd])), dv=float(np.median(np.diff(v))))
        r["snc"] = 1000 * r["S"] / math.sqrt(20) / (r["rms"] * math.sqrt(r["dv"] / 10)); out.append(r)
    return out
def prep():
    C = rows_C(); d = pickle.load(open(E + "/hbm1/samples.pkl", "rb")); SB = d["SB"]; LC = np.array([L.line_like(r["v"], r["f"], r["rms"], r["cz"]) for r in C]); assert np.isfinite(LC.max((1, 2, 3))).all()
    m = np.zeros(SB.n, bool); m[[r["i"] for r in C]] = True; Cw = SB.take(m); S = SB.take(m); S.LL = L.up(np.maximum(LC, -60.)); F = SB.take(SB.fast)
    AF = SB.take(m | SB.fast); AF.LL = AF.LL.copy(); pos = np.cumsum(m | SB.fast) - 1; AF.LL[:, :, pos[m]] = S.LL
    assert np.allclose(S.R, [r["R"] for r in C]) and np.allclose(S.Mb, [r["Mb"] for r in C]); pickle.dump(dict(SA=d["SA"], C=S, Cw=Cw, F=F, CF=AF), open(W + "/samples.pkl", "wb"))
    print("C", S.n, "F", F.n); fl = []
    pr = np.exp(-.5 * ((L.SG - 8.5) / 1.) ** 2)[None, :, None]
    def mid(l): p = (np.exp(l) * pr).sum((1, 2)); c = np.cumsum(p / p.sum()); return np.interp(.5, c, L.LU)
    mv = []
    print("agc  cz  W50 published  W50 ours  S/N(ours, peak)  flux ours/published  2log(V sin i line/width)")
    for r, l in zip(C, LC):
        s = L.M.measure_spec(r["v"], r["f"], r["cz"]); q = 2 * (mid(l) - mid(L.width_like(r["W"], r["eW"], L.W50B))); mv.append(q)
        k = np.abs(r["v"] - r["cz"]) <= max(r["W"], 60) / 2 + 40; r2 = float(r["f"][k].sum() * r["dv"] / 1e3 / r["S"]); fl.append(r2)
        print(f"{r['agc']:7d} {r['cz']:7.0f} {r['W']:5.0f} {s.get('W50', float('nan')):6.1f} {s.get('snr', float('nan')):5.1f} {'' if s.get('ok') else 'weak'} {r2:6.2f} {q:+.3f}")
    print("control 2: middle flux ratio %.3f (0.85 to 1.15)" % np.median(fl)); mv = np.array(mv); print("line against published width, 2 log V sin i: middle %+.3f, mean %+.3f +- %.3f" % (np.median(mv), mv.mean(), mv.std() / len(mv) ** .5))
def fake(n=9):
    """control 1: HBM1's fake-line program on C's own noise"""
    src = open(P + "/hbm1_controls.py").read().split('if sys.argv[1] == "plant":')[0]; g = dict(__name__="c", __file__=P + "/hbm1_controls.py"); sys.argv = ["x", "none"]; exec(src, g); stretch, bilv = g["stretch"], g["bilv"]
    rg = np.random.default_rng(77); C = rows_C(); k = np.exp(-.5 * ((L.SF - 8.5) / 1.) ** 2); k /= k.sum(); T0 = []; LK = []
    for rep in range(n):
        for r in C:
            st = stretch(r, rg)
            if st is None: continue
            c0, kk = st
            if kk.sum() < 100 or np.diff(r["v"][kk]).max() > 8: continue
            sig, rt, a = float(np.clip(rg.normal(8.5, 1), 4, 12)), rg.uniform(.02, .8), float(np.clip(rg.normal(0, .25), -.6, .6)); x = rg.uniform(.9, 1.8); i = int((x - L.LU[0]) / L.DLU); fi = (x - L.LU[i]) / L.DLU; T = 0
            if r["snc"] / math.sqrt(float(np.interp(x, L.LU, L.bil(L.F50A, sig, rt)))) + rg.standard_normal() < 6.5: continue
            for ii, wi in ((i, 1 - fi), (i + 1, fi)): T = T + wi * (bilv(np.moveaxis(L.TA0[ii], 2, 0), sig, rt) + a * bilv(np.moveaxis(L.TA1[ii], 2, 0), sig, rt))
            q = np.abs(r["v"] - r["cz"]) > 300; v = r["v"][q]; y = r["f"][q] + r["S"] * 1e3 * np.interp(v - c0 - rg.normal(0, 8), L.VG, T / T.sum(), left=0, right=0); T0.append(x); LK.append(L.line_like(v, y, r["rms"], c0))
    Q = np.tensordot(k, np.exp(L.up(np.maximum(np.array(LK), -60))), axes=(0, 0)).mean(0); B = np.linspace(-.6, .6, 241); x = np.clip((np.array(T0)[:, None] + B[None] / 2 - L.LU[0]) / L.DLU, 0, len(L.LU) - 1.001); i = x.astype(int); f = x - i; j = np.arange(len(T0))[:, None]
    t = np.log(np.maximum(Q[j, i] * (1 - f) + Q[j, i + 1] * f, 1e-6)).sum(0); p = np.exp(t - t.max()); p /= p.sum(); m = (p * B).sum(); print(f"control 1: {len(T0)} fake lines, common error of 2 log V sin i {m:+.3f} +- {((p*(B-m)**2).sum())**.5:.3f} (line 0.05)")
ROW = dict(base={}, f1=dict(fix=dict(f=1.)), q02=dict(fix=dict(q0=.2)), q05=dict(fix=dict(q0=.5)), nodet=dict(opt=dict(det=False)), sig10=dict(sigp=(10, 1.5)), noadc=dict(opt=dict(adc=False)))
def cal(d, s, c=0.118):
    """FAST widths raised by the shift seen on C (D2)"""
    R = [r for r in L.sample_B() if r["survey"] == "FASHI"]; F = d["F"]; F.LL = L.up(np.maximum(np.array([L.width_like(r["W"] * 10 ** (c / 2), r["eW"] * 10 ** (c / 2), L.W50B) for r in R]), -60.))
    if s == "Fcal": return F
    S = d["CF"]; S.LL = S.LL.copy(); S.LL[:, :, S.fast] = F.LL; return S
def run(labs):
    d = pickle.load(open(W + "/samples.pkl", "rb"))
    for lab in labs:                       # footing:sample:row, sample one of A C AC ACF Cw F ; key footing or a halo
        key, s, row = lab.split(":"); o = ROW[row]; t = time.time(); a = d["SA"] if s[0] == "A" else None; b = {"A": None, "AC": d["C"], "ACF": d["CF"]}.get(s, d.get(s)); fix = dict(o.get("fix", {}))
        if s in ("Fcal", "ACFcal"): b = cal(d, s)
        if s in ("C", "AC", "Cw"): fix["dF"] = 0.
        if s in ("F", "Fcal"): fix["dA"] = 0.
        lp, fr = L.make_lp(a, b, key, fix, o.get("sigp", (7.5, 1.5)), o.get("opt")); big = row == "base"
        c, g = L.sample(lp, fr, nw=48, nstep=4000 if big else 2600, burn=1200 if big else 1000, seed=78); json.dump(dict(lab=lab, post=L.summ(c, fr), diag=g, sd=float(c[:, 0].std())), open(f"{W}/run_{key}_{s}_{row}.json", "w")); print(lab, L.summ(c, fr)["D"], g, f"{time.time()-t:.0f} s", flush=True)
if __name__ == "__main__": {"prep": prep, "fake": fake}.get(sys.argv[1], lambda: run(sys.argv[2:]))()
