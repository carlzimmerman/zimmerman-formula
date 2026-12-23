"""Row P table for OFC2's blind program. Uses MGP1's library and WGH1's scorer formula. Writes ofc2_blind_pairs.json.
MGP1_SCRATCH = folder holding truepairs.npz. One process."""
import os, sys, json, math; sys.dont_write_bytecode = True
H = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(os.path.dirname(H)); REPO = os.path.dirname(UP)
os.environ.setdefault("MGP1_SCRATCH", os.path.join(REPO, "_external_data", "ktp1", "sc")); sys.path.insert(0, os.path.join(UP, "MGP1_many_galaxy_pairs"))
from mgp1_lib import np, truepairs, run, project, widths, FT
z = np.load(os.path.join(REPO, "_external_data", "wgh1", "score.npz")); D, p = z["D"], np.log(z["p"]); MS = (0, .5, .76, .95, 2, 3.5); FR = {"main": {}, "held 3": dict(held=3.), "lag": dict(ton=.5), "back": dict(back=True)}
al, er = [float(x) for x in open(os.path.join(UP, "WGH1_weighed_pairs", "wgh1_score_main.out")).readline().replace(",", "").split()[2:5:2]]
rj = json.load(open(os.path.join(UP, "WGH1_weighed_pairs", "wgh1_real.json")))["all"]; al, er = rj["alpha"], rj["total"]
def fc(f, nm, mu, al=1.):
    T = truepairs(); T = dict(T, M1=T["M1"]*al, M2=T["M2"]*al, Rv1=T["Rv1"]*al**(1/3), Rv2=T["Rv2"]*al**(1/3)); o = dict(FR[nm]); b = o.pop("back", False)
    if b: T = run(T, 3.8, dt=.004, back=True)
    q = run(T, 3.8, mu=mu, foot=f, dt=.004, **o); return np.log([widths(project(q, seed=5 if k == 0 else 4+k))[0][0] for k in range(13)])
def score2(x, e, lp, a, s):
    e2 = e**2+.05**2; y = x-lp; A = ((y/e2).sum()+a/s**2)/((1/e2).sum()+1/s**2); return ((y-A)**2/e2).sum()+((A-a)/s)**2
c = fc("canonical", "main", 3.5); miss = float(np.abs(c-p[0, 0, 6]).max()); print("forward run at 3.5 against WGH1's stored one, largest miss in ln:", miss, flush=True)
if miss > 1e-6: sys.exit("not the same simulated pairs")
a, s = .5*math.log(al), .5*er/al; out = dict(miss=miss, mu=list(MS)+[6.3, 10])
q0 = fc("canonical", "main", None, al)
for i, f in enumerate(FT):
    pub, mean, full = [], [], []
    for mu in out["mu"]:
        if mu in MS: lp = p[i, :, MS.index(mu)+1]-p[i, :, 0]
        else: lp = np.array([fc(f, n, mu)-p[i, r, 0] for r, n in enumerate(FR)])
        q = fc(f, "main", mu, al)-q0; v = np.zeros((13, 9)); w = v.copy()
        for k in range(13):
            for r in range(5): v[k, r] = score2(D[r, k, 0], D[r, k, 1], lp[0, k], a, s); w[k, r] = score2(D[r, k, 0], D[r, k, 1], 0*lp[0, k], a, s)
            for r in range(1, 4): v[k, 4+r] = score2(D[0, k, 0], D[0, k, 1], lp[r, k], a, s); w[k, 4+r] = w[k, 0]
            v[k, 8] = score2(D[0, k, 0], D[0, k, 1], q[k], a, s); w[k, 8] = w[k, 0]
        d = (v-w).min(1); r = np.sqrt(v).min(1); pub.append(float(d[0])); mean.append(float(d[1:].mean())); full.append([float(r[0]), float(r[1:].mean())]); print(f, mu, "count %.2f %.2f; WGH1's own weakest %.3f %.3f; no push main %.2f" % (pub[-1], mean[-1], *full[-1], w[0, 0]**.5), "row", int((v-w)[0].argmin()), flush=True)
    out[f] = dict(pub=pub, mean=mean, weakest=full, P=[max(0, min(x, y)) for x, y in zip(pub, mean)])
json.dump(out, open(os.path.join(H, "ofc2_blind_pairs.json"), "w"), indent=1)
