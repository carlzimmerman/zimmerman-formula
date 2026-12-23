"""CLF5 steps 5 and 6: models per bin, the fit, controls 2 and 3, forecast, and (stage 2) the real scores and words. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
python3 -B clf5_fit.py checks | mocks | dry | real | mutate. The first three never use the lenses' tangential sums. `real` stops unless checks and mocks have passed."""
from clf5_lib import *; from scipy.stats import chi2
LG = []; BAD = 0
def P(s=""): print(s, flush=True); LG.append(s)
def ck(ok, s):
    global BAD; BAD += not ok; P(("PASS " if ok else "FAIL ") + s)
DN = math.log10(3 / .7) / 32; NG = .7 * 10 ** (DN * np.arange(33)); XF = np.unique(np.r_[np.geomspace(3, 150, 80), 59.5]); YF = np.geomspace(1, 3000, 96); LM0 = 9.6; NM = 139; LMg = LM0 + DN * np.arange(NM); LB = LMg[0] + math.log10(.7) + DN * np.arange(NM + 32); IX = int(np.searchsorted(XF, 59.5)); AG = np.linspace(.2, 1.8, 65)
KN = 9; NODE = np.array([ED[r] + (ED[r + 1] - ED[r]) * (np.arange(KN) + .5) / KN for r in range(NR)]); PP = NODE.ravel(); ringav = lambda y: (y.reshape(y.shape[:-1] + (NR, KN)) * NODE).sum(-1) / NODE.sum(1)
Hz = np.load(OUTD + "/halos.npz"); CP = np.load(OUTD + "/company.npz"); RV12 = float(CP["RV12"]); _c = {}
def base(kind, ft=None, mu=None):
    """ring averages for one galaxy of ordinary mass 10^LB, on the grid of shares: [mass, share, ring]; ORDINARY: per star mass 10^LMg, halo only [mass, Y, ring]"""
    k = (kind, ft, mu)
    if k in _c: return _c[k]
    if kind == "ORD": o = np.array([ringav(np.array([nfw(y * 10 ** l, PP, RV12) for y in YF])) for l in LMg])
    elif kind == "ONE": g = np.array([ringav(ONE_.get(10 ** l, ft, mu, PP)[0][0]) for l in LB]); lx, lf = np.log(XG), np.log(XF); j = np.clip(np.searchsorted(lx, lf) - 1, 0, len(lx) - 2); w = ((lf - lx[j]) / (lx[j + 1] - lx[j]))[None, :, None]; o = (1 - w) * g[:, j] + w * g[:, j + 1]
    else:
        o = np.zeros((len(LB), len(XF) if kind == "REST" else 1, NR))
        for i, l in enumerate(LB):
            M = 10 ** l; r = rM(M, ft); m2 = (mu / 1e3 * r) ** 2; x = np.interp(math.log(m2), np.log(Hz["MT"]), Hz["TX"]); e = r * math.sqrt(x * (x + 1)); G = np.full(len(PP), 1 + x); q = PP < e
            if q.any(): G[q] = project(T, ell0(XI), e / r, PP[q] / e)
            if kind == "TERM": o[i, 0] = ringav((M * G / np.pi / PP ** 2 / 1e6)[None])[0]; continue
            Mt = (1 + XF) * M; c = cM(Mt); rs = RV12 * (Mt / 1e12) ** (1 / 3) / c; 
            B = np.where(e < c * rs, np.maximum(Mt - (1 + x) * M, 0) / np.maximum(nf(c) - nf(e / rs), 1e-9), 0.); v = M * G + B[:, None] * (gN(PP / rs[:, None]) - ball(PP / e, e / rs))
            o[i] = ringav(v / np.pi / PP ** 2 / 1e6)
    _c[k] = o; return o
EB = np.geomspace(1e-2, 60, 160); _b = []
def ball(q, e):
    """gball(q e, e) for radii q (in edges) and several e, from a table"""
    if not _b: _b.append(np.array([gball(QG * x, x) / nf(x) for x in EB]))
    f = np.log(e / EB[0]) / np.log(EB[1] / EB[0]); k = f.astype(int); w = (f - k)[:, None]; t = (1 - w) * _b[0][k] + w * _b[0][k + 1]; return nf(e)[:, None] * np.where(q < 1, np.array([np.interp(q, QG, y) for y in t]), 1.)
def spread(h, s):
    """histogram [ring, star mass] with a Gaussian scatter of s dex"""
    if s == 0: return h
    d = DN * np.arange(-int(3.5 * s / DN), int(3.5 * s / DN) + 1); g = np.exp(-.5 * (d / s) ** 2); g /= g.sum(); return np.array([np.convolve(x, g, "same") for x in h])
def model(kind, ft, mu, h):
    """[N, share, ring] for a bin with weights h [ring, star mass]"""
    if kind == "ORD": H = np.einsum("rm,mxr->xr", h, base("ORD")); st = (h * 10 ** LMg).sum(1) / ((NODE ** 2 * NODE).sum(1) / NODE.sum(1)) / np.pi / 1e6; st = (h * 10 ** LMg).sum(1) * ringav((1 / np.pi / PP ** 2 / 1e6)[None])[0]; return NG[:, None, None] * st + H[None]
    b = base(kind, ft, mu); return np.array([np.einsum("rm,mxr->xr", h, b[k:k + NM]) for k in range(33)])
class Data:
    def __init__(s):
        z = np.load(OUTD + "/lenses.npz"); s.c = {k: z[k] for k in z.files}; q = np.load(OUTD + "/sums.npz"); s.q = {k: q[k] for k in q.files}; cal = np.load(os.path.join(EXT, "lvm1", "light.npz")); s.GR, s.cal = cal["GR"], {"0.2": cal["cal"], "0.3": cal["cal3"]}; s.NP = int(s.q["pt"].max()) + 1
    def bin(s, b, comp, sel=None, src="0.2", scat=.15, boost=False):
        """signal, jackknife covariance, mass weights of one bin. comp 0 tangential, 1 cross, 'random' = one half of the random points as lenses against the other, 'plant'"""
        c, q = s.c, s.q; k = (c["b"] == b) & (True if sel is None else sel); O, R = q["O" + src][k], q["R" + src][:, k]; pt = q["pt"][k]; f = float(np.interp(np.median(c["z"][k]), s.GR, s.cal[src])); lo = lambda a: (lambda p: np.r_[p.sum(0)[None], p.sum(0)[None] - p])(np.array([np.bincount(pt, a[:, r], s.NP) for r in range(NR)]).T); used = np.r_[True, np.bincount(pt, minlength=s.NP) > 0]; cc = 0 if comp in ("random", "plant") else comp
        if comp == "random": v = f * (lo(R[0][:, 0]) / lo(R[0][:, 2]) - lo(R[1][:, 0]) / lo(R[1][:, 2]))
        elif comp == "plant": v = lo(q["pl"][k]) / lo(O[:, 2])
        else: Rs = R.sum(0); W = lo(O[:, 2]); v = f * (lo(O[:, cc]) / (lo(Rs[:, 2]) / float(q["NRAN"]) if boost else W) - lo(Rs[:, cc]) / lo(Rs[:, 2]))
        v = v[used]; n = len(v) - 1; d = v[1:] - v[1:].mean(0); C = (n - 1) / n * d.T @ d; i = np.clip(((c["lm"][k] - LM0) / DN + .5).astype(int), 0, NM - 1); h = np.array([np.bincount(i, O[:, 2, r], NM) for r in range(NR)]); return dict(y=v[0], C=C, n=n, N=int(k.sum()), h=spread(h / h.sum(1)[:, None], scat), f=f, loo=v[1:])
def inv(C, n, r): return np.linalg.inv(C[np.ix_(r, r)]) * (n - len(r) - 2) / (n - 1)
class Fit:
    """least chi-square over N, share and A for a set of bins: per bin y, inverse covariance W, rings"""
    def __init__(s, y, W, rings, comp, sA=.15, cols=None, rows=None, bins=range(NB)): s.y, s.W, s.r, s.K, s.sA, s.cols, s.rows, s.bins = y, W, rings, comp, sA, cols, rows, bins
    def __call__(s, mods, full=False):
        t = ((AG - 1) / s.sA) ** 2; B = []
        for b in s.bins:
            m = mods[b][:, :, s.r]; m = m if s.rows is None else m[s.rows]; m = m if s.cols is None or m.shape[1] == 1 else m[:, s.cols]; sh = m.shape[:2]; d = s.y[b][s.r] - m.reshape(-1, len(s.r)); Wd = d @ s.W[b]; q0 = (Wd * d).sum(1); k = s.K[b][s.r]; q1 = Wd @ k; q2 = k @ s.W[b] @ k; c = q0[:, None] - 2 * AG * q1[:, None] + AG ** 2 * q2; t = t + c.min(0); B.append((c, sh))
        a = int(t.argmin())
        if not full: return float(t[a])
        o = dict(chi2=float(t[a]), A=float(AG[a]), N=[], X=[], bin=[])
        for c, sh in B: i, j = np.unravel_index(int(c[:, a].argmin()), sh); o["N"].append(float((NG if s.rows is None else NG[s.rows])[i])); o["X"].append(int(j)); o["bin"].append(float(c[:, a].min()))
        return o
KEYS = [("ORD", None, None)] + [("ONE", f, m) for f in FT for m in MU1] + [("TERM", f, m) for f in FT for m in MUT] + [("REST", f, m) for f in FT for m in MUT]
def models(D, sel=None, src="0.2", scat=.15, keys=KEYS): h = [D.bin(b, 1, sel, src, scat)["h"] for b in range(NB)]; return {k: [model(*k, h[b]) for b in range(NB)] for k in keys}
def scores(F, M, ft, kind="ONE"):
    """S_light per mu: chi-square over the smaller of the family's best and ORDINARY"""
    ms = MU1 if kind == "ONE" else MUT; o = F(M["ORD", None, None]); c = np.array([F(M[kind, ft, m]) for m in ms]); return np.sqrt(np.maximum(c - min(o, c.min()), 0)), c, o
word = lambda s: "RULED OUT" if s >= 5 else "STRAINED" if s >= 3 else "ALLOWED"; V = list(range(NV)); OWN = (1.05e12, 2.16e12, 4.58e12, 1.35e13)                          # simulated own halos of the four bins (clf5_lenses.out), the ORDINARY truth of the mocks
if __name__ == "__main__":
    mode = sys.argv[1]; OUT_ = "planted_heavy" if mode == "mutate" else mode; ONE_ = One(); D = Data(); CO = CP["CO"]
    if mode == "checks":
        B = [D.bin(b, 1) for b in range(NB)]; tot = 0
        for b, x in enumerate(B): q = float(x["y"][V] @ inv(x["C"], x["n"], V) @ x["y"][V]); tot += q; P(f"cross shear, bin {BE[b]}-{BE[b+1]} ({x['N']:,} lenses): chi-square {q:.1f} for {NV}, p {chi2.sf(q, NV):.2f}; error by ring " + " ".join(f"{e:.1f}" for e in np.sqrt(np.diag(x["C"]))) + " Msun/pc^2")
        ck(chi2.sf(tot, 4 * NV) > .01, f"cross shear, all bins: chi-square {tot:.1f} for {4 * NV}, p {chi2.sf(tot, 4 * NV):.2f}")
        M = models(D, keys=[("ORD", None, None)]); tm = [M["ORD", None, None][b][13, int(np.argmin(abs(YF - OWN[b] / 10 ** (BE[b] / 2 + BE[b + 1] / 2))))] for b in range(NB)]; Rn = [D.bin(b, "random") for b in range(NB)]; a = e = q = 0
        for b, x in enumerate(Rn): W = inv(x["C"], x["n"], V); a += tm[b][V] @ W @ x["y"][V]; e += tm[b][V] @ W @ tm[b][V]; q += x["y"][V] @ W @ x["y"][V]
        ck(abs(a / e) * e ** .5 < 2.5, f"random points in place of lenses: {a / e:+.4f} +- {e ** -.5:.4f} of an ordinary halo's signal ({a / e ** .5:+.1f} errors); chi-square {q:.1f} for {4 * NV}, p {chi2.sf(q, 4 * NV):.2f}")
        w = []
        for b in range(NB): x = D.bin(b, "plant", scat=0); t = model("ONE", "canonical", 2.6, x["h"])[:, IX]; k = math.log10(1.3 / .7) / DN; i = int(k); t = (1 - k + i) * t[i] + (k - i) * t[i + 1]; r = x["y"] / t; w.append(r); P(f"plant, bin {BE[b]}-{BE[b+1]}: back over model by ring " + " ".join(f"{v:.3f}" for v in r))
        w = np.array(w); ck(np.abs(w[:, V] - 1).max() < .03, f"planted source by source: every voting ring within 3 per cent (largest {np.abs(w[:, V] - 1).max():.3f}), mean {w[:, V].mean():.4f}")
        hi = -9
        for b in range(NB):
            k = D.c["b"] == b; pt = D.q["pt"][k]; O, R = D.q["O0.2"][k][:, 2], D.q["R0.2"][:, k].sum(0)[:, 2] / D.q["NRAN"]; g = lambda s: O[s].sum(0) / R[s].sum(0); j = np.array([g(pt != t) for t in range(D.NP) if (pt == t).any()]); er = np.sqrt((len(j) - 1) / len(j) * ((j - j.mean(0)) ** 2).sum(0)); v = g(slice(None)); hi = max(hi, ((v - 1) / er)[:3].max()); P(f"counts round lenses over random points, bin {BE[b]}-{BE[b+1]}: " + " ".join(f"{x:.2f}" for x in v) + "; error " + " ".join(f"{x:.2f}" for x in er))
        ck(hi < 3, f"no excess of sources inside 100 kpc: highest {hi:+.1f} errors, line 3; so no correction for false sources")
        Z = []; ids = [set(np.unique(D.q["pt"][D.c["b"] == b])) for b in range(NB)]; com = sorted(set.intersection(*ids)); L_ = [B[b]["loo"][[sorted(ids[b]).index(i) for i in com]] for b in range(NB)]; Cx = np.corrcoef(np.hstack([l[:, V] for l in L_]).T); off = np.array([Cx[i, j] for i in range(44) for j in range(44) if i // 11 != j // 11]); P(f"correlation between bins, cross shear: mean {off.mean():+.3f}, spread {off.std():.3f}; pure noise from {len(com)} patches gives {len(com) ** -.5:.3f}")
        k = np.corrcoef(L_[1][:, V].T); P("correlation between neighbouring rings, bin 10.7-11.0: " + " ".join(f"{k[i, i+1]:+.2f}" for i in range(10))); P(f"calibration factor per bin: {[round(x['f'], 3) for x in B]}")
        P("ALL PASS" if not BAD else f"{BAD} FAIL")
    if mode == "mocks":
        M = models(D); B = [D.bin(b, 1) for b in range(NB)]; rng = np.random.default_rng(8); K = CO[0]; k13 = math.log10(1.3 / .7) / DN; i0 = int(k13); at = lambda m, j: (1 - k13 + i0) * m[i0, j] + (k13 - i0) * m[i0 + 1, j]; out = {}
        iy = [int(np.argmin(abs(np.log(YF * (B[b]["h"][5] * 10 ** LMg).sum() / OWN[b])))) for b in range(NB)]; LC = [np.linalg.cholesky(x["C"]) for x in B]; import time; t0 = time.time()
        for ft in FT:
            for tn, tk, ix in [(f"ONE({m:g})", ("ONE", ft, m), [IX] * 4) for m in (0., 2.6, 3.5)] + [("ORDINARY", ("ORD", None, None), iy)]:
                tr = [at(M[tk][b], ix[b]) + K[b] for b in range(NB)]; F = Fit(tr, [inv(x["C"], x["n"], V) for x in B], V, K); S0 = scores(F, M, ft)[0]; T0_ = scores(F, M, ft, "TERM")[0]; R0_ = scores(F, M, ft, "REST")[0]; S = []; St = []; Go = []
                for _ in range(100):
                    y, W = [], []
                    for b, x in enumerate(B): n = x["n"]; y.append(tr[b] + LC[b] @ rng.normal(size=NR)); g = rng.normal(size=(n - 1, NR)) @ LC[b].T; W.append(inv(g.T @ g / (n - 1), n, V))
                    F = Fit(y, W, V, K); s, c, o = scores(F, M, ft); S.append(s); St.append(scores(F, M, ft, "TERM")[0]); Go.append((o, c.min()))
                S, St = np.array(S), np.array(St); out[f"{ft}|{tn}"] = dict(asimov=S0.tolist(), median=np.median(S, 0).tolist(), lo=np.percentile(S, 16, 0).tolist(), hi=np.percentile(S, 84, 0).tolist(), term=np.median(St, 0).tolist()); P(f"\n{ft}, truth {tn}, 100 skies ({time.time() - t0:.0f} s); best ORDINARY chi-square {np.mean([g[0] for g in Go]):.1f} for 44 rings less at most 9")
                P("  mu           " + " ".join(f"{m:5g}" for m in MU1)); P("  no noise     " + " ".join(f"{v:5.1f}" for v in S0)); P("  median       " + " ".join(f"{v:5.1f}" for v in np.median(S, 0))); P("  16 per cent  " + " ".join(f"{v:5.1f}" for v in np.percentile(S, 16, 0))); P("  84 per cent  " + " ".join(f"{v:5.1f}" for v in np.percentile(S, 84, 0))); P("  allowed, of 100 " + " ".join(f"{int((v < 3).sum()):4d}" for v in S.T)); P(f"  TERM at 6.3, 10, 16: no noise {np.round(T0_, 1).tolist()}, median {np.round(np.median(St, 0), 1).tolist()}; TERM + REST, no noise {np.round(R0_, 1).tolist()}")
                if tk[0] == "ONE": n = int((S[:, MU1.index(tk[2])] < 3).sum()); ck(n >= 95, f"{ft} {tn}: the truth is ALLOWED by light in {n} of 100")
                else: n = sum(o - min(o, c) < 9 for o, c in Go); ck(n >= 95, f"{ft} ORDINARY: the truth is ALLOWED by light in {n} of 100")
        json.dump(out, open(HERE + "/clf5_mocks.json", "w"), indent=0); P("ALL PASS" if not BAD else f"{BAD} FAIL")
    if mode in ("real", "mutate", "dry"):
        for f in ("clf5_checks", "clf5_mocks"): assert "ALL PASS" in open(f"{HERE}/{f}.out").read(), f + " has not passed"
        PR = json.load(open(HERE + "/clf5_pairs.json")); J = {}; pg = {ft: sorted((float(k.split("|")[1]), v["S"]) for k, v in PR["ONE"].items() if k.startswith(ft + "|")) for ft in FT}; Sp = {ft: np.interp(MU1, *zip(*pg[ft])) for ft in FT}; SpT = {ft: np.array([PR["TERM"][f"{ft}|{m:g}"]["S"] for m in MUT]) for ft in FT}; c = D.c
        ROWS = {"main": {}, "A 1 +- 0.3": dict(sA=.3), "without rings inside 84 kpc": dict(r=V[2:]), "without rings beyond 400 kpc": dict(r=V[:10]), "lone rule 0.6 dex": dict(sel=c["l6"], co=1), "sources behind z + 0.3": dict(src="0.3"), "scatter 0.25 dex": dict(scat=.25)}; NVOTE = len(ROWS)
        ROWS.update({"red": dict(sel=c["red"]), "blue": dict(sel=~c["red"]), "old sky": dict(sel=~c["fresh"]), "fresh sky": dict(sel=c["fresh"]), "N held to 1 to 1.5": dict(rows=np.flatnonzero((NG > .99) & (NG < 1.51))), "X held at 59.5": dict(cols=[IX]), **{f"bin {BE[b]}-{BE[b+1]} alone": dict(bins=[b]) for b in range(NB)}}); ROWS = dict(list(ROWS.items())[:NVOTE]) if mode == "mutate" else ROWS; out = {}; memo = {}
        for nm, o in ROWS.items():
            key = (id(o.get("sel")), o.get("src", "0.2"), o.get("scat", .15))
            if key not in memo: memo[key] = ([D.bin(b, 1 if mode == "dry" else 0, o.get("sel"), key[1], key[2]) for b in range(NB)], models(D, o.get("sel"), key[1], key[2]))
            B, M = memo[key]; r = o.get("r", V); y = [x["y"] for x in B]
            if mode == "dry":                                           # the whole of stage 2 on ordinary halos plus the cross shear as noise: no tangential sum is used
                k_ = math.log10(1.3 / .7) / DN; i_ = int(k_); jy = [int(np.argmin(abs(np.log(YF * (B[b]["h"][5] * 10 ** LMg).sum() / OWN[b])))) for b in range(NB)]; y = [v + (1 - k_ + i_) * M["ORD", None, None][b][i_, jy[b]] + (k_ - i_) * M["ORD", None, None][b][i_ + 1, jy[b]] for b, v in enumerate(y)]
            if nm == "main": ymain = y
            F = Fit(y, [inv(x["C"], x["n"], r) for x in B], r, CO[o.get("co", 0)], o.get("sA", .15), rows=o.get("rows"), bins=o.get("bins", range(NB))); FX = Fit(y, F.W, r, F.K, F.sA, cols=o.get("cols"), rows=o.get("rows"), bins=F.bins); q = out[nm] = {"n": [x["N"] for x in B]}
            for ft in FT:
                if mode == "mutate":                                    # D11: 3 times the light bending of ONE(10) with the other footing's halos, N 1.3, X 59.5
                    k_ = math.log10(1.3 / .7) / DN; i_ = int(k_); pm = [M["ONE", FT[1 - FT.index(ft)], 10.][b][:, IX] for b in range(NB)]; F.y = FX.y = y = [3 * ((1 - k_ + i_) * x[i_] + (k_ - i_) * x[i_ + 1]) for x in pm]
                od = F(M["ORD", None, None], True); ca = np.array([FX(M["ONE", ft, m]) for m in MU1]); ct, cr = (np.array([F(M[k, ft, m]) for m in MUT]) for k in ("TERM", "REST")); g = lambda v: np.sqrt(np.maximum(v - min(od["chi2"], v.min()), 0)); q[ft] = dict(ONE=g(ca).tolist(), TERM=g(ct).tolist(), REST=g(cr).tolist(), chi2=ca.tolist(), chi2T=ct.tolist(), chi2R=cr.tolist(), ORD=od)
                P(f"{nm}, {ft}: ONE " + " ".join(f"{v:.2f}" for v in q[ft]["ONE"]) + "; TERM " + " ".join(f"{v:.2f}" for v in q[ft]["TERM"]) + "; TERM + REST " + " ".join(f"{v:.2f}" for v in q[ft]["REST"]) + f"; chi-square ORDINARY {od['chi2']:.1f}, best ONE {ca.min():.1f} at mu {MU1[int(ca.argmin())]:g}, for {len(r) * len(F.bins)} rings")
            if nm == "main":
                P("Signal, Msun/pc^2, by ring; error; ORDINARY; best ONE, canonical"); im = int(np.argmin(q["canonical"]["chi2"])); fo = F(M["ONE", "canonical", MU1[im]], True); od = q["canonical"]["ORD"]
                for b in range(NB):
                    t = lambda d, m: m[int(np.argmin(abs(NG - d["N"][b]))), d["X"][b]] + d["A"] * CO[0][b]; P(f"  bin {BE[b]}-{BE[b+1]}: " + " ".join(f"{v:6.1f}" for v in y[b])); P("              +-  " + " ".join(f"{v:6.1f}" for v in np.sqrt(np.diag(B[b]["C"])))); P("        ORDINARY  " + " ".join(f"{v:6.1f}" for v in t(od, M["ORD", None, None][b]))); P(f"       ONE({MU1[im]:g})  " + " ".join(f"{v:6.1f}" for v in t(fo, M["ONE", "canonical", MU1[im]][b])))
                P(f"ORDINARY: N {np.round(od['N'], 2).tolist()}, halo over star mass {np.round(YF[od['X']], 1).tolist()}, A {od['A']:.2f}, chi-square by bin {np.round(od['bin'], 1).tolist()}")
                for ft in FT:
                    for m in MU1:
                        d = F(M["ONE", ft, m], True); P(f"  ONE {ft} mu {m:g}: chi-square {d['chi2']:.1f} by bin {np.round(d['bin'], 1).tolist()}, N {np.round(d['N'], 2).tolist()}, X {np.round(XF[d['X']], 1).tolist()}, A {d['A']:.2f}" + ("; AT A BOUND" if min(d["N"]) < .71 or max(d["N"]) > 2.99 or min(d["X"]) == 0 or max(d["X"]) == len(XF) - 1 else ""))
                    for m in MUT: d = F(M["TERM", ft, m], True); e = F(M["REST", ft, m], True); P(f"  TERM {ft} mu {m:g}: chi-square {d['chi2']:.1f}, N {np.round(d['N'], 2).tolist()}; TERM + REST {e['chi2']:.1f}, N {np.round(e['N'], 2).tolist()}, X {np.round(XF[e['X']], 1).tolist()}")
                if mode != "mutate":                                    # the full matrix over all rings and bins, at the parameters found bin by bin
                    ids = [sorted(np.unique(D.q["pt"][c["b"] == b])) for b in range(NB)]; com = sorted(set.intersection(*map(set, ids))); lo = np.hstack([B[b]["loo"][[ids[b].index(i) for i in com]][:, V] for b in range(NB)]); n_ = len(com); C44 = (n_ - 1) / n_ * (lo - lo.mean(0)).T @ (lo - lo.mean(0)); W44 = np.linalg.inv(C44) * (n_ - 46) / (n_ - 1); full = lambda k: (lambda d: (lambda r_: float(r_ @ W44 @ r_))(np.concatenate([(y[b] - M[k][b][int(np.argmin(abs(NG - d["N"][b]))), d["X"][b]] - d["A"] * CO[0][b])[V] for b in range(NB)])))(F(M[k], True)); P(f"full 44 by 44 matrix, same parameters (no vote): ORDINARY {full(('ORD', None, None)):.1f}; ONE canonical " + ", ".join(f"{m:g}: {full(('ONE', 'canonical', m)):.1f}" for m in MU1) + "; alt " + ", ".join(f"{m:g}: {full(('ONE', 'alt', m)):.1f}" for m in MU1))
        vote = list(ROWS)[:NVOTE]; P()
        def cross(m, s, lim):
            """ranges of mu with the joint score below lim, straight lines between grid values"""
            g = np.linspace(0, 10, 10001); v = np.interp(g, m, s) < lim; e = np.flatnonzero(np.diff(np.r_[0, v.astype(int), 0])); return [(round(float(g[a]), 2), round(float(g[b - 1]), 2)) for a, b in zip(e[::2], e[1::2])]
        for ft in FT:
            Lm = np.array([out[n][ft]["ONE"] for n in vote]); l = Lm.min(0); w = [vote[i] for i in Lm.argmin(0)]; S = np.hypot(l, Sp[ft]); al, st = cross(MU1, S, 3), cross(MU1, S, 5); wd = f"WINDOW {al}" if al else f"ONLY STRAINED LEFT {st}" if st else "NOTHING LEFT"; P(f"{ft}: mu | light main | light weakest row | pairs | joint")
            for i, m in enumerate(MU1): P(f"  {m:5g} | {Lm[0, i]:5.2f} | {l[i]:5.2f} {w[i]} | {Sp[ft][i]:.2f} | {S[i]:.2f} {word(S[i])}")
            Lt = np.array([out[n][ft]["TERM"] for n in vote]); t = Lt.min(0); Sj = np.hypot(t, SpT[ft]); P(f"{ft} WORD, one stiffness: {wd}"); P(f"{ft} TERM: " + "; ".join(f"mu {m:g}: light {a:.2f}, pairs {b:.2f}, joint {c_:.2f} {word(c_)}" for m, a, b, c_ in zip(MUT, t, SpT[ft], Sj)) + (" -> TERM IS TOO LIGHT" if t.min() >= 5 else "")); Lr = np.array([out[n][ft]["REST"] for n in vote]); P(f"{ft} TERM + REST, light only: main {np.round(Lr[0], 2).tolist()}, weakest {np.round(Lr.min(0), 2).tolist()}"); J[ft] = dict(word=wd, light=l.tolist(), pairs=Sp[ft].tolist(), joint=S.tolist(), term=Sj.tolist(), term_light=t.tolist())
        if mode == "mutate": R_ = json.load(open(HERE + "/clf5_real.json"))["words"]; [ck(J[ft]["word"] != R_[ft]["word"], f"{ft}: planted word {J[ft]['word']}; real word {R_[ft]['word']}") for ft in FT]
        if mode != "mutate":                                            # ADDENDUM_A1: the term with its history, no vote
            PH = json.load(open(HERE + "/clf5_pairs_history.json")); B, M = memo[(id(None), "0.2", .15)]; F = Fit(ymain, [inv(x["C"], x["n"], V) for x in B], V, CO[0]); zb = [float(c["z"][c["b"] == b].mean()) for b in range(NB)]; P(f"\nThe term with its history (ADDENDUM_A1, no vote; main row only), mean redshift per bin {np.round(zb, 3).tolist()}"); o = F(M["ORD", None, None]); out["history"] = {}
            for ft in FT:
                for p_, kd in ((1.5, "P1.5"), (2., "P2")):
                    for m in (6.3, 8., 10.):
                        r = {}
                        for k in ("TERM", "REST"): v = F([model(k, ft, m * (1 + zb[b]) ** p_, B[b]["h"]) for b in range(NB)]); ref = min([o, v] + [F(M[k, ft, t]) for t in MUT]); r[k] = math.sqrt(max(v - ref, 0))
                        sp = PH[kd][f"{ft}|{m:g}"]["S"]; j = math.hypot(r["TERM"], sp); out["history"][f"{ft}|{kd}|{m:g}"] = dict(r, pairs=sp); P(f"  {ft} mu_0 {m:g}, power {p_:g} (at the lenses {m * (1 + zb[0]) ** p_:.1f} to {m * (1 + zb[3]) ** p_:.1f}): TERM light {r['TERM']:.2f}, pairs {sp:.2f}, joint {j:.2f} {word(j)}; TERM + REST light {r['REST']:.2f} {word(r['REST'])}")
        json.dump(dict(words=J, rows=out), open(f"{HERE}/clf5_{OUT_}.json", "w"), indent=0, default=float)
    open(f"{HERE}/clf5_{OUT_}.out", "w").write("\n".join(LG) + "\n"); sys.exit(BAD > 0)
