"""CXC4 blind: builds two halos at rest, lets them settle, throws them at each other, reads the scene.
python3 scene.py JOBFILE ; a job is a line of json: ft th mu b mode(soft|plain|twin) starts(list of multiples of free fall) and options mg gas lens res dx hunt"""
import sys, json, subprocess, os, time, numpy as np
from scipy.ndimage import maximum_filter, gaussian_filter, map_coordinates
from halo import halo, A0, G0, H
X = os.path.abspath(H + "/../../_external_data/cxc4b"); MODE = dict(soft=0, plain=1, twin=2)
rng = np.random.default_rng(11)
def lattice(N):
    a = (4/(N/(4*np.pi/3)))**(1/3); k = int(1.2/a) + 2; i = np.arange(-k, k + 1); b = np.stack(np.meshgrid(i, i, i, indexing="ij"), -1).reshape(-1, 3).astype(float)
    p = np.concatenate([b + o for o in ([0, 0, 0], [.5, .5, 0], [.5, 0, .5], [0, .5, .5])])*a + a*np.array([.21, .13, .29]); q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    with np.errstate(all="ignore"): p = p@q.T
    return p[(p**2).sum(1) < 1]
def stretch(p, r, m):
    u = np.sqrt((p**2).sum(1)); rn = np.interp(u**3, np.r_[0, m/m[-1]], np.r_[0, r]); return p*(rn/u)[:, None], rn
def write(fn, gal, gv, mg, parts, hmin):
    with open(fn, "wb") as f:
        np.array([len(parts[0][0]), len(parts[1][0]), len(gal)], "i4").tofile(f); np.array([mg, hmin, 0, 0], "f8").tofile(f)
        for g, v in zip(gal, gv): np.asarray(g, "f8").tofile(f); np.asarray(v, "f8").tofile(f)
        for x, v, m, K, h, tag in parts:
            for a in (*x.T, *v.T, m, K, h, tag): np.asarray(a, "f4").tofile(f)
def read(fn):
    with open(fn, "rb") as f:
        n = np.fromfile(f, "i4", 3); hd = np.fromfile(f, "f8", 4); g = np.fromfile(f, "f8", 6*n[2]).reshape(-1, 6); out = []
        for q in (0, 1): a = np.fromfile(f, "f4", 11*n[q]).reshape(11, n[q]).astype(float); out.append((a[:3].T, a[3:6].T, a[6], a[7], a[8], a[9], a[10]))
        return hd, g[:, :3], g[:, 3:], out, np.fromfile(f, "f4")
def sim(a, b, mode, mu, th, a0, G, n, dx, settle, tmax, log, alpha=1., every=2, side=0):
    with open(log, "w") as f: subprocess.run([H + "/soft_sph_side", a, b, str(mode), *map(str, (mu, th, a0, G, *n, dx, settle, tmax, alpha, every, side))], stdout=f, check=True)
    return json.loads([l for l in open(log) if l.startswith("RESULT")][0][7:])
def settled(j, i):
    M = (3.5, 2.3)[i]*j["lens"]; h = halo(M, (.15, .1)[i], j["mu"], j["th"], A0[j["ft"]], plain=j["mode"] != "soft", mg=j["mg"]/100, gas=j["gas"]); mode = MODE[j["mode"]]
    key = "_".join(str(j[k]) for k in ("mode", "ft", "th", "mu", "mg", "gas", "lens", "res", "dx")) + f"_{i}"; f0 = f"{X}/rest_{key}.in"; f1 = f"{X}/rest_{key}.out"; j.setdefault("halo", []).append({k: float(h[k]) for k in ("R", "Mc", "Mg", "M300")})
    if not os.path.exists(f1):
        nc = int((400000 if mode == 2 else 40000)*j["res"]*(.6, .4)[i]); ng = int(20000*j["res"]*(.6, .4)[i])
        if mode == 2:
            nc //= 2; x = rng.normal(size=(nc, 3)); x /= np.sqrt((x**2).sum(1))[:, None]; rr = np.interp((np.arange(nc) + rng.random(nc))/nc, np.r_[0, h["mc"]/h["mc"][-1]], np.r_[0, h["r"]]); x *= rr[:, None]
            # isotropic bodies whose density is C h^1: speed squared = 2 h beta(1.5, 0.5); h = Phi(R) - Phi(r) = -Xi of the plain clock
            w = rng.normal(size=(nc, 3)); w /= np.sqrt((w**2).sum(1))[:, None]; w *= np.sqrt(2*np.interp(rr, h["r"], -h["Xi"])*rng.beta(1.5, .5, nc))[:, None]; x = np.r_[x, -x]; v = np.r_[w, -w]
        else: x, rr = stretch(lattice(nc), h["r"], h["mc"]); v = 0*x
        m = np.full(len(x), h["Mc"]/len(x)); rho = np.interp(np.sqrt((x**2).sum(1)), h["r"], h["N"]); hs = (3*45*m/(4*np.pi*np.maximum(rho, 1e-3)))**(1/3)
        xg, rg = stretch(lattice(ng), h["rg"], h["gm"]); mg = np.full(len(xg), h["Mg"]/len(xg)); rho = np.interp(rg, h["rg"], h["gs"]); K = np.maximum(np.interp(rg, h["rg"], h["P"])/rho**(5/3), 1e-6)
        write(f0, [[0, 0, 0]], [[0, 0, 0]], j["mg"]/100, [(x, v, m, 0*m, hs, 0*m + i), (xg, 0*xg, mg, K, (3*45*mg/(4*np.pi*rho))**(1/3), 0*mg + i)], .03)
        if mode == 2: os.replace(f0, f1); open(f1, "ab").close()
        else: nn = int(np.ceil(2.4/j["dx"]/16)*16); sim(f0, f1, mode, j["mu"], j["th"], A0[j["ft"]], G0, (nn, nn, nn), j["dx"], 80, 0, f1[:-4] + ".log")
    if mode == 2:
        with open(f1, "rb") as f: n = np.fromfile(f, "i4", 3); np.fromfile(f, "f8", 10); o = []; [o.append((lambda a: (a[:3].T, a[3:6].T, a[6], a[7], a[8], a[9]))(np.fromfile(f, "f4", 10*n[q]).reshape(10, n[q]).astype(float))) for q in (0, 1)]
        return o, h
    _, g, _, o, _ = read(f1); return [(q[0], 0*q[1], *q[2:6]) for q in o], h
PX = .01; NP = 480; EXT = NP*PX/2
def smap(x, w):
    q = (x[:, :2] + EXT)/PX - .5; i = np.floor(q).astype(int); f = q - i; ok = ((i >= 0) & (i < NP - 1)).all(1); i, f, w = i[ok], f[ok], w[ok]; o = np.zeros(NP*NP)
    for a in (0, 1):
        for b in (0, 1): o += np.bincount((i[:, 0] + a)*NP + i[:, 1] + b, w*(f[:, 0] if a else 1 - f[:, 0])*(f[:, 1] if b else 1 - f[:, 1]), NP*NP)
    return o.reshape(NP, NP)
blur = lambda S, k=.05: gaussian_filter(S, k/PX, truncate=4)
def peaks(S):
    k = np.argwhere((S == maximum_filter(S, 3)) & (S > .1*S.max())); k = k[((k > 0) & (k < NP - 1)).all(1)]; out = []
    for i, j in k:
        o = []
        for a, b, c in ((S[i - 1, j], S[i, j], S[i + 1, j]), (S[i, j - 1], S[i, j], S[i, j + 1])): q = a - 2*b + c; o.append(.5*(a - c)/q if q < 0 else 0)
        out.append([(i + .5 + o[0])*PX - EXT, (j + .5 + o[1])*PX - EXT])
    return np.array(out)
PA = np.linspace(0, 2*np.pi, 24, endpoint=False); PR = .1*np.sqrt((np.arange(12) + .5)/12); PQ = np.stack([np.outer(PR, np.cos(PA)).ravel(), np.outer(PR, np.sin(PA)).ravel()])
disc = lambda S, c: float(map_coordinates(S, (PQ + np.asarray(c)[:, None] + EXT)/PX - .5, order=1).mean())*1e14/(PX*1000)**2/1e9
OBS = ((.31, .085), (.18, .078))
def chi(gal, gas, d, s):
    dk = [gal[i] - gas[i] for i in (0, 1)]; cm, u = min((sum(max(0, o - k/u)**2/e**2 for (o, e), k in zip(OBS, dk)), u) for u in (1.83, 3.1)); f = [d[i]/max(s[i], 1e-9) for i in (0, 1)]; cp = sum((q/.195)**2 for q in f)
    w = "SHUT" if cm + cp >= 34.6 and cm >= 11.8 else "WINDOW" if cm + cp < 16.3 and cm < 11.8 else "CANNOT TELL"; return dict(word=w if min(s) >= 100 else "NO SCENE (gas lag)", chi2=cm + cp, mass=cm, peaks=cp, f=f, dS=dk, unit=u)
def grade(fn, mg, side):
    _, g, gv, o, _ = read(fn); (xc, vc, mc, _, _, tc, _), (xg, _, m2, K, _, tg, rho) = o; sw = [0, 2, 1] if side else [0, 1, 2]; g, xc, xg = g[:, sw], xc[:, sw], xg[:, sw];  # side view: the sky is x and z
    g2 = g[:, :2]; S = smap(np.r_[xc, xg, g], np.r_[mc, m2, [mg]*2]); Xr = blur(smap(xg, m2*rho*np.sqrt(K*rho**(2/3)))); out = {}
    px = peaks(Xr); ip = [int(np.argmin(((px - q)**2).sum(1))) for q in g2]; s = [1000*float(np.sqrt(((px[ip[i]] - g2[i])**2).sum())) for i in (0, 1)]; u = (g2[1] - g2[0])/np.linalg.norm(g2[1] - g2[0])
    for k in (.05, 0, .1):
        B = blur(S, k) if k else S; pl = peaks(B if k else blur(S, .02)); d = [1000*float(np.sqrt(((pl - q)**2).sum(1)).min()) for q in g2]; gal = [disc(B, q) for q in g2]
        out[f"map{int(1000*k)}"] = dict(chi(gal, [disc(B, px[i]) for i in ip], d, s), d=d, s=s, gal=gal, npeaks=[len(pl), len(px)], half=[int((((pl - g2[0])@u) < np.linalg.norm(g2[1] - g2[0])/2).sum()), int((((pl - g2[0])@u) >= np.linalg.norm(g2[1] - g2[0])/2).sum())])
        if k == .05: out["fixedgas"] = chi(gal, [disc(B, g2[0] + .209*u), disc(B, g2[1] - .194*u)], d, s); out["middle"] = disc(B, g2.mean(0))
    al = np.r_[xc, xg]; ma = np.r_[mc, m2]; out["m300"] = [float(ma[((al[:, :2] - q)**2).sum(1) < .09].sum()) for q in g2]
    # do the streams share one velocity? spread among 12 neighbours against the spread between the halos
    from scipy.spatial import cKDTree
    ii = rng.choice(len(xc), 3000, replace=False); _, nb = cKDTree(xc).query(xc[ii], 12); dv = vc[nb] - vc[nb].mean(1)[:, None]; out["spread_med"] = 1000*float(np.median(np.sqrt((dv**2).sum(2).mean(1)))); mix = tc[nb].mean(1); out["mixed_share"] = float(((mix > .2) & (mix < .8)).mean()); return out
def job(j):
    for k, v in dict(ft="canonical", th=.5, mode="soft", mg=1.5, gas=.17, lens=1., res=1., dx=.032, alpha=1., side=1, out="runs_side").items(): j.setdefault(k, v)
    j.pop("halo", None); pr, hs = zip(*[settled(j, i) for i in (0, 1)]); Mt = [h["Mc"] + h["Mg"] + j["mg"]/100 for h in hs]; f2 = Mt[1]/sum(Mt); f1 = 1 - f2; b = j["b"]/1000; vff = np.sqrt(2*G0*sum(Mt)/np.hypot(2, b))
    off = [np.array([-2*f2, -b*f2, 0]), np.array([2*f1, b*f1, 0])]; got = []
    def go(q):
        v = q*vff; vo = [np.array([v*f2, 0, 0]), np.array([-v*f1, 0, 0])]; key = "_".join(str(j[k]) for k in ("mode", "ft", "th", "mu", "b", "mg", "gas", "lens", "res", "dx", "alpha")) + ("_side" if j["side"] else "_above") + f"_x{q:.3f}"; a = f"{X}/{key}.in"; o = f"{X}/{key}.out"
        P = [tuple(np.concatenate([pr[i][s][k] + (off[i] if k == 0 else vo[i] if k == 1 else 0) for i in (0, 1)]) for k in range(6)) for s in (0, 1)]; write(a, off, vo, j["mg"]/100, P, .03*j["dx"]/.032)
        n = (int(np.ceil(5.1/j["dx"]/16)*16), int(np.ceil(2.5/j["dx"]/16)*16), int(np.ceil(2.4/j["dx"]/16)*16)); r = sim(a, o, MODE[j["mode"]], j["mu"], j["th"], A0[j["ft"]], G0, n, j["dx"], 0, 3., f"{X}/{key}.log", j["alpha"], side=j["side"]); os.remove(a)
        r.update({k: v for k, v in j.items() if k not in ("starts", "hunt")}, x=q, v0=1000*v, dp_share=r["dp"]/(Mt[1]*v*f1)); y = 1000*r["rate"] if r["scene"] else 0; r["speed"] = y; r["counts"] = bool(2565 <= y <= 4977)
        if r["scene"]: r["read"] = grade(o, j["mg"]/100, j["side"])
        if os.path.exists(o) and j.get("drop"): os.remove(o)
        with open(H + "/" + j.get("out", "runs") + ".jsonl", "a") as f: f.write(json.dumps(r) + "\n")
        w = r.get("read", {}).get("map50", {}); print(time.strftime("%H:%M:%S"), key, "speed %.0f" % y, w.get("word"), "chi2 %.1f = %.1f + %.1f" % (w["chi2"], w["mass"], w["peaks"]) if w else "", "dS", np.round(w.get("dS", []), 2), "closest %.0f kpc at %.0f km/s" % (1000*r["smin"], 1000*r["vpass"]), "half", w.get("half"), "gas lag", np.round(w.get("s", [])), "dp %.4f res %.3f wall %.0f" % (r["dp_share"], r["maxres"], r["wall"]), flush=True); got.append((q, y)); return y
    for q in j.get("starts", []): go(q)
    for want in j.get("hunt", []):   # secant and halving to 5 per cent
        for _ in range(6):
            if any(abs(y/want - 1) <= .05 for _, y in got): break
            lo = max([q for q, y in got if y < want] or [0.]); up = [(q, y) for q, y in got if y >= want]; hi = min([q for q, _ in up] or [9.]); ylo = dict(got).get(lo, 0)
            if hi == 9.: q = lo*1.25 if ylo == 0 else lo + min(max((want - ylo)/1500, .1), 1.)
            elif lo == 0.: q = hi*.8
            else: yh = dict(got)[hi]; q = lo + (hi - lo)*(min(max((want - ylo)/(yh - ylo), .15), .85) if ylo > 0 else .5)
            go(round(q, 3))
if __name__ == "__main__":
    for l in open(sys.argv[1]):
        if l.strip() and l[0] != "#":
            try: job(json.loads(l))
            except Exception: import traceback; traceback.print_exc()
