"""HBM1 controls. usage: hbm1_controls.py plant K0 K1 | sparc | sum.  Prints no D of the real samples."""
import pickle, sys, os, json, time, math, warnings; warnings.filterwarnings("ignore", category=RuntimeWarning)
import numpy as np, hbm1_lib as L
from scipy import special
W = os.path.join(L.REPO, "_external_data", "hbm1")
def stretch(r, rg):
    v, f = r["v"], r["f"]
    for _ in range(400):
        c = rg.uniform(v[0] + 320, v[-1] - 320); k = np.abs(v - c) <= 300
        if abs(c - r["cz"]) < 560 or not np.isfinite(f[k]).all(): continue
        z = f[k] - np.median(f[k])
        if np.abs(z).max() < 5 * r["rms"]: return c, k
    return None
def bilv(T, s, t):
    a, fa = L._w(s, L.SG); b, fb = L._w(t, L.TG)
    return (1 - fa) * ((1 - fb) * T[..., a, b] + fb * T[..., a, b + 1]) + fa * ((1 - fb) * T[..., a + 1, b] + fb * T[..., a + 1, b + 1])
def plant(k, Dt, key="canonical", n_ok=None):
    rg = np.random.default_rng(9000 + k); A, B = L.sample_A(), L.sample_B()
    p = dict(s=min(abs(rg.normal(0, .2)) + .02, .8), f=rg.random(), sig=float(np.clip(rg.normal(7.5, 1.5), 4, 12)), rt=rg.uniform(.02, .8), q0=rg.uniform(.15, .5), gA=rg.uniform(-1, 3), eA=rg.uniform(.02, .2), gB=rg.uniform(-1, 3), eB=rg.uniform(.02, .2), D=Dt)
    q = lambda c: np.sqrt(c * c * (1 - p["q0"] ** 2) + p["q0"] ** 2)
    outA, LLA, outB = [], [], []
    for kind, rows in (("A", A), ("B", B)):
        S = L.Sample(rows, None, kind); lv = 0.5 * (L.lawg(S.Mb, S.R, L.A0[key]) + np.log10(S.R * L.KPC)) - 3
        for j, r in enumerate(rows):
            w = q(L.CI) ** p["g" + kind]; w /= w.sum(); own = r["snc"] / math.sqrt(r["W"]) if kind == "A" else None
            for _ in range(5000):
                co = rg.choice(L.CI, p=w) + rg.uniform(-.5, .5) / L.NCI; ch = co if rg.random() < p["f"] else rg.random()
                V2 = 10 ** (2 * lv[j] + p["D"] + p["s"] * rg.standard_normal()) / (1 - math.exp(-S.xR[j] / p["rt"])) ** 2 - L.KP * p["sig"] ** 2
                u = float(np.clip(math.sqrt(max(V2, 1)) * math.sqrt(1 - ch * ch), L.UG[0], L.UG[-1])); x = math.log10(u)
                W50 = float(np.interp(x, L.LU, L.bil(L.F50A if kind == "A" else L.F50B, p["sig"], p["rt"])))
                if kind == "A": ok = r["snc"] / math.sqrt(W50) + rg.standard_normal() > (6.5 if own >= 6.5 else 4.5)          # code 1 / code 2 sources
                else: ok = rg.random() < special.ndtr((math.log10(r["S"]) - .5 * math.log10(W50) + 1.207 + (.15 if r["survey"] == "FASHI" else .08)) / .052)   # deeper than the fit assumes
                if ok: break
            else: continue
            e0 = 1 - q(co); e = math.hypot(e0 + p["e" + kind] * rg.standard_normal(), p["e" + kind] * rg.standard_normal()); n = dict(r); n["q"] = max(1 - e, .05)
            if kind == "A":
                st = stretch(r, rg)
                if st is None: continue
                c0, kk = st; v = r["v"][kk]; i, fi = min(int((x - L.LU[0]) / L.DLU), len(L.LU) - 2), 0; fi = (x - L.LU[i]) / L.DLU; a = float(np.clip(rg.normal(0, .25), -.6, .6)); T = 0
                for (ii, wi) in ((i, 1 - fi), (i + 1, fi)): T = T + wi * (bilv(np.moveaxis(L.TA0[ii], 2, 0), p["sig"], p["rt"]) + a * bilv(np.moveaxis(L.TA1[ii], 2, 0), p["sig"], p["rt"]))
                T = T / T.sum(); y = r["f"][kk] + r["S"] * 1e3 * np.interp(v - c0 - rg.normal(0, 8), L.VG, T)
                n["W"] = W50 * math.exp(rg.normal(0, .1)); outA.append(n); LLA.append(L.line_like(v, y, r["rms"], c0))
            else:
                n["W"] = max(W50 + max(r["eW"], .05 * W50) * rg.standard_normal(), 8); n["Wmax"] = max(n["W"], 10 ** (2 * (math.log10(r["S"]) + 1.207))); outB.append(n)
    SA = L.Sample(outA, np.array(LLA), "A"); SB = L.Sample(outB, np.array([L.width_like(r["W"], r["eW"], L.W50B) for r in outB]), "B")
    for S in (SA, SB): S.setV(key, L.lawg(S.Mb, S.R, L.A0[key]))
    return p, SA, SB
if sys.argv[1] == "plant":
    for k in range(int(sys.argv[2]), int(sys.argv[3])):
        t = time.time(); Dt = 0.0 if k % 2 == 0 else -0.5; sk = f"{W}/sky_{k:02d}.pkl"
        if not os.path.exists(sk): pickle.dump(plant(k, Dt), open(sk, "wb"))
        p, SA, SB = pickle.load(open(sk, "rb")); res = dict(k=k, truth=p, nA=SA.n, nB=SB.n)
        for lab, a, b in (("joint", SA, SB),):
            lp, fr = L.make_lp(a, b, "canonical"); c, d = L.sample(lp, fr, nw=48, nstep=2200, burn=900, seed=k); res[lab] = L.summ(c, fr); res[lab + "_diag"] = d; res["rank"] = float(np.mean(c[:, 0] < Dt))
        json.dump(res, open(f"{W}/plant_{k:02d}.json", "w")); print(k, Dt, res["joint"]["D"], round(res["rank"], 2), d, f"{time.time()-t:.0f} s", flush=True)
elif sys.argv[1] == "sparc":
    ME = json.load(open(os.path.join(L.R10, "raw10_meas.json"))); DATA = os.path.join(L.REPO, "real_research", "data"); inc = {}
    for l in open(os.path.join(DATA, "SPARC_Lelli2016c.mrt")):
        p = l.split()
        if len(p) >= 19 and p[1].isdigit():
            try: inc[p[0]] = float(p[5])
            except ValueError: pass
    d = []
    for t, m in ME.items():
        if m["kind"] != "sparc" or not m["spec"].get("ok"): continue
        nm = m["name"].replace(" ", ""); rp = os.path.join(DATA, "sparc_data", nm + "_rotmod.dat")
        if nm not in inc or not os.path.exists(rp): print("skip", nm); continue
        v, f = L.M.read_spec(os.path.join(L.R10, "raw", "ned_alfalfa", t + ".fits.gz")); cz = m["spec"]["cen"]; far = (np.abs(v - cz) > 450) & np.isfinite(f); z = f[far] - np.median(f[far]); rms = np.std(z[np.abs(z) < 5 * 1.4826 * np.median(np.abs(z))])
        ll = L.line_like(v, f, rms, cz, half=400.0); pr = np.exp(-.5 * ((L.SG - 7.5) / 1.5) ** 2)[None, :, None]; pu = (np.exp(ll) * pr).sum((1, 2)); pu /= pu.sum(); u = 10 ** np.interp(.5, np.cumsum(pu), L.LU)
        a = np.atleast_2d(np.loadtxt(rp, comments="#")); vs = a[-1, 1] * math.sin(math.radians(inc[nm])); d.append(2 * math.log10(u / vs)); print(f"{nm:10s} V sin i line {u:6.1f}  curve {vs:6.1f}  {d[-1]:+.3f}")
    rg = np.random.default_rng(1); bs = np.percentile([np.median(rg.choice(d, len(d))) for _ in range(4000)], [2.5, 97.5]); print(f"CONTROL 2: n {len(d)} middle {np.median(d):+.3f} [{bs[0]:+.3f}, {bs[1]:+.3f}] line 0.10 -> {'PASS' if abs(np.median(d)) <= .1 else 'FAIL'}")
else:
    import glob
    R = [json.load(open(f)) for f in sorted(glob.glob(W + "/plant_*.json"))]; b = np.array([r["joint"]["D"][2] - r["truth"]["D"] for r in R]); in68 = np.array([r["joint"]["D"][1] <= r["truth"]["D"] <= r["joint"]["D"][3] for r in R]); in95 = np.array([r["joint"]["D"][0] <= r["truth"]["D"] <= r["joint"]["D"][4] for r in R]); hw = np.array([(r["joint"]["D"][3] - r["joint"]["D"][1]) / 2 for r in R])
    for r, x in zip(R, b): print(f"sky {r['k']:2d} true {r['truth']['D']:+.1f} read {r['joint']['D'][2]:+.3f} [{r['joint']['D'][0]:+.3f}, {r['joint']['D'][4]:+.3f}] off {x:+.3f} | f {r['truth']['f']:.2f}->{r['joint']['f'][2]:.2f} s {r['truth']['s']:.2f}->{r['joint']['s'][2]:.2f} sig {r['truth']['sig']:.1f} rt {r['truth']['rt']:.2f} acc {r['joint_diag']['acc']:.2f} drift {r['joint_diag']['drift']:.2f}")
    print(f"CONTROL 1: {len(R)} skies, mean off {b.mean():+.3f} +- {b.std(ddof=1)/len(b)**.5:.3f}, spread {b.std(ddof=1):.3f}, own error {np.median(hw):.3f}; in 68 {in68.mean():.2f}, in 95 {in95.mean():.2f} -> {'PASS' if abs(b.mean())<=.06 and .4<=in68.mean()<=.95 else 'FAIL'}")
