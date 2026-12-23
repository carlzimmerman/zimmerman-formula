"""SAC1 second program: libraries of star histories; slopes of hidden star mass on the marks at one colour.
No crowding is used here."""
import json, glob
import numpy as np, pandas as pd
from astropy.io import fits
from s2_common import EXT, OUT, MARKS
N = 40000; Z0 = 0.018
# four-corner shapes standing in for the DECam g, r, z and WISE 3.4 micron curves (no curves on disk)
FILT = dict(g=(3950, 4250, 5300, 5500), r=(5600, 5800, 7000, 7200), z=(8450, 8700, 9600, 10050), w=(27500, 29500, 37500, 39000))
LEFF = dict(g=4770/(1+Z0), r=6400/(1+Z0), z=9200/(1+Z0), w=33700/(1+Z0), b=3900, d=4050)
KINDS = ["main", "smooth", "bursty", "steps", "lowdust", "grown"]

def base():
    """per model: filter fluxes, break sides, spectrum near H-delta, mass left"""
    mt = {}
    for l in open(f"{EXT}/lam9_emiles_bi_basti/out_mass_BI_BASTI"):
        p = l.split()
        if len(p) > 6 and p[0] == "BI" and abs(float(p[1])-1.3) < .01: mt[(float(p[2]), float(p[3]))] = float(p[5])
    rows = []
    for f in glob.glob(f"{EXT}/sac1/ssp/*.fits"):
        s = f.split("/")[-1]; z = s.split("Z")[1].split("T")[0]; t = s.split("T")[1].split("_")[0]
        rows.append(((-1 if z[0] == "m" else 1)*float(z[1:]), float(t), f))
    Zs = sorted({r[0] for r in rows}); Ts = sorted({r[1] for r in rows})
    lam = 1680.2 + .9*np.arange(53689)
    fw = {k: np.interp(lam*(1+Z0), v, [0, 1, 1, 0], left=0, right=0) for k, v in FILT.items()}
    hs = (lam > 4036) & (lam < 4167)
    B = {k: np.zeros((len(Zs), len(Ts))) for k in list(FILT)+["b", "d", "m"]}; H = np.zeros((len(Zs), len(Ts), hs.sum()))
    b1, b2 = (lam >= 3850) & (lam <= 3950), (lam >= 4000) & (lam <= 4100)
    for z, t, f in rows:
        F = fits.getdata(f).astype(float); i, j = Zs.index(z), Ts.index(t)
        for k, w in fw.items(): B[k][i, j] = (F*w*lam).sum()/(w/lam).sum()       # goes as f_nu
        B["b"][i, j] = (F*lam**2)[b1].mean(); B["d"][i, j] = (F*lam**2)[b2].mean(); H[i, j] = F[hs]
        key = min(mt, key=lambda q: abs(q[0]-z)+abs(q[1]-t)); assert abs(key[0]-z) < .02 and abs(key[1]-t) < .01
        B["m"][i, j] = mt[key]
    return np.array(Zs), np.array(Ts), B, H, lam[hs]

def hdelta(S, lam):
    m = lambda a, b: S[:, (lam >= a) & (lam <= b)].mean(1)
    c1, c2 = m(4041.6, 4081.5), m(4128.5, 4161.0); x1, x2 = 4061.55, 4144.75
    q = (lam >= 4083.5) & (lam <= 4122.25); C = c1[:, None] + (c2-c1)[:, None]*(lam[q]-x1)/(x2-x1)
    return (1-S[:, q]/C).sum(1)*.9

def histories(kind, rng, T):
    """share of the mass formed, per age of the models (ages under 30 Myr go to the 30 Myr model)"""
    e = np.r_[0, np.sqrt(T[1:]*T[:-1]), 14.0]
    form = rng.uniform(4, 13.7, N); tau = 10**rng.uniform(-.3, 1.6, N)
    burst = np.zeros(N); cut = np.zeros(N)
    if kind == "steps":
        ed = np.array([0, .03, .1, .3, 1, 3, 6, 13.7]); s = np.exp(rng.standard_t(3, (N, 7))*.8).clip(1e-3, 1e3)
        cum = np.zeros((N, len(e)))
        for i in range(7): cum += s[:, [i]]*np.clip(e[None]-ed[i], 0, ed[i+1]-ed[i])
        w = np.diff(cum, axis=1); return w/w.sum(1, keepdims=True), burst, cut
    G = lambda v: 1-(1+v)*np.exp(-v)     # delayed exponential, mass made by then
    w = np.diff(-G(np.clip(form[:, None]-e[None], 0, None)/tau[:, None]), axis=1).clip(0, None)
    w /= w.sum(1, keepdims=True)
    if kind != "smooth":
        pb, pc = (.5, .3) if kind == "bursty" else (.25, .2)
        u = rng.random(N); isb = u < pb; isc = (u >= pb) & (u < pb+pc)
        ab = 10**rng.uniform(-1.5, .5, N); fb = 10**rng.uniform(-3, -.5, N); k = np.argmin(np.abs(np.log(T[None]/ab[:, None])), 1)
        w[isb] *= (1-fb[isb])[:, None]; w[np.where(isb)[0], k[isb]] += fb[isb]; burst[isb] = fb[isb]
        f = 10**rng.uniform(-2, .3, N); tc = 10**rng.uniform(-1.3, .3, N)
        w[isc] *= np.where(T[None] < tc[:, None], f[:, None], 1.)[isc]; cut[isc] = np.log10(f[isc])
        w /= w.sum(1, keepdims=True)
    return w, burst, cut

def make(kind, seed, Zs, T, B, H, lam, dmet=0., ddust=0.):
    rng = np.random.default_rng(seed); w, burst, cut = histories(kind, rng, T)
    met = rng.uniform(-.96, .40, N)
    tv = np.abs(rng.normal(0, .7, N)); n = rng.uniform(.6, 1.1, N); extra = rng.uniform(0, 1.5, N)
    if kind == "lowdust": tv = tv*.35; n = rng.uniform(1.1, 1.5, N); extra = extra*.4
    met = met+dmet; tv0 = tv; tv = tv+ddust       # a push on one trait, all else kept (for the planted errors)
    old = -.5*(T/13.) if kind == "grown" else 0*T       # old stars up to 0.5 dex poorer in metals than new
    P = {k: np.zeros(N) for k in B}; S = np.zeros((N, H.shape[2]))
    young = T <= .031; tz = np.clip(met[:, None]+old[None], Zs[0], Zs[-1])
    i = np.clip(np.searchsorted(Zs, tz)-1, 0, len(Zs)-2); f = (tz-Zs[i])/(Zs[i+1]-Zs[i])
    birth = lambda l: np.exp(-extra*tv0*(l/5500.)**-1.)
    for a in range(len(Zs)):
        W = w*(np.where(i == a, 1-f, 0)+np.where(i == a-1, f, 0)); Wo, Wy = W*~young, W*young
        for k in B:
            if k == "m": P[k] += W@B[k][a]; continue
            P[k] += np.exp(-tv*(LEFF[k]/5500.)**-n)*(Wo@B[k][a]+birth(LEFF[k])*(Wy@B[k][a]))
        S += Wo@H[a]+birth(4100.)[:, None]*(Wy@H[a])
    mag = lambda k: -2.5*np.log10(P[k])
    return dict(gr=mag("g")-mag("r"), rz=mag("r")-mag("z"), rw=mag("r")-mag("w"), dn=P["d"]/P["b"], hd=hdelta(S, lam),
                ml=np.log10(P["m"]/P["r"]), met=met, dust=tv, age=np.log10((w*T).sum(1)), burst=burst, cut=cut)

def wls(A, y, w):
    q = np.sqrt(w)
    with np.errstate(all="ignore"): return np.linalg.lstsq(A*q[:, None], y*q, rcond=None)[0]

def rake(v, target, edges, w):
    b = np.clip(np.digitize(v, edges)-1, 0, len(edges)-2); have = np.bincount(b, w, len(edges)-1)
    want = np.histogram(np.clip(target, edges[0], edges[-1]), edges)[0].astype(float)
    r = np.where(have > 0, want/want.sum()/np.maximum(have/have.sum(), 1e-12), 0); return w*np.clip(r, .2, 5)[b]

def slopes(L, d, seed, use=MARKS, push={}):
    """weight the library to the discs' own colour and marks left over (with the discs' errors), then fit"""
    rng = np.random.default_rng(seed); j = rng.integers(0, len(d), N)
    err = dict(dn=d.dne.values[j], hd=d.hde.values[j], rz=np.full(N, .03), rw=np.full(N, .06))
    gr = L["gr"]+rng.normal(0, .02, N); lo, hi = np.percentile(d.gr, [.5, 99.5]); ok = (gr > lo) & (gr < hi)
    noisy = {m: L[m]+rng.normal(0, 1, N)*err[m] for m in MARKS}
    c = gr-d.gr.mean(); A = np.c_[np.ones(N), c, c**2, c**3]
    w = ok.astype(float); eg = np.percentile(d.gr, np.linspace(.5, 99.5, 21)); eg[0] -= 1e-9; eg[-1] += 1e-9
    tg = d.gr.values[(d.gr > lo) & (d.gr < hi)]; added = {m: 0. for m in MARKS}
    # First try (s2_library_first_try.out) forced the weights to reach the discs' wider Dn4000: 270 to 570 models ruled.
    # Now: spread the library cannot reach is added first, as scatter without news of star mass (a fibre sees the
    # middle only, W1 has warm dust), and the weights only trim. Changed before any crowding was used.
    for it in range(20): w = rake(gr, tg, eg, w); w[~ok] = 0
    spread = {}
    for m in MARKS:
        r = noisy[m]-A@wls(A, noisy[m], w); have = np.sqrt((w*r*r).sum()/w.sum()); want = d["l_"+m].std()
        spread[m] = [float(have), float(want)]
        if want > have: added[m] = float(np.sqrt(want**2-have**2)); noisy[m] = noisy[m]+rng.normal(0, added[m], N)
    for it in range(30):
        w = rake(gr, tg, eg, w); w[~ok] = 0
        for m in MARKS:
            r = noisy[m]-A@wls(A, noisy[m], w); t = d["l_"+m].values
            w = rake(r, t, np.r_[-99, np.linspace(-2, 2, 13), 99]*t.std(), w); w[~ok] = 0
        w = np.minimum(w, 20*w[ok].mean())        # no single model may rule
    w = w/w.sum()
    lib = {m: noisy[m]-A@wls(A, noisy[m], w) for m in MARKS}
    cub = wls(A, L["ml"], w); y = L["ml"]-A@cub
    X = np.stack([lib[m] for m in use], 1); b = wls(X, y, w); tot = (w*y**2).sum(); share = 1-(w*(y-X@b)**2).sum()/tot
    age1 = wls(X[:, :1], y, w); sage = 1-(w*(y-X[:, :1]@age1)**2).sum()/tot; tr = {}
    for t in ["met", "dust", "age", "burst", "cut"]:
        q = L[t]-A@wls(A, L[t], w); v = (w*q*q).sum()
        if v < 1e-12: continue
        dy = (w*q*y).sum()/v; dm = [(w*q*(L[m]-A@wls(A, L[m], w))).sum()/v for m in use]
        tr[t] = dict(mass_per_spread=float(dy*np.sqrt(v)), marks_per_dex=[float(x/dy) for x in dm], found=float(np.dot(b, dm)/dy))
    # one trait pushed, all else kept: each disc also moves in colour, so what counts is the move off the relation
    pushed = {}; cc = L["gr"]-d.gr.mean(); D1 = np.c_[0*cc, 1+0*cc, 2*cc, 3*cc**2]
    for t, Q in push.items():
        off = lambda q: float((w*(Q[q]-L[q]-(D1@wls(A, L[q], w))*(Q["gr"]-L["gr"]))).sum())
        dy = off("ml"); dm = [off(m)/dy for m in use]
        pushed[t] = dict(mass=dy, colour=float((w*(Q["gr"]-L["gr"])).sum()), marks_per_dex=dm, found=float(np.dot(b, dm)))
    return dict(pushed=pushed, use=list(use), slope=b.tolist(), cubic=cub.tolist(), gr0=float(d.gr.mean()), hidden=float(np.sqrt(tot)), share=float(share),
                share_age_only=float(sage), age_slope=float(age1[0]), eff=float(1/(w**2).sum()), spread=spread, added=added, traits=tr)

if __name__ == "__main__":
    d = pd.read_pickle(f"{OUT}/discs.pkl"); bs = base(); out = {}
    for i, kind in enumerate(KINDS):
        L = make(kind, 100+i, *bs); push = dict(met=make(kind, 100+i, *bs, dmet=.1), dust=make(kind, 100+i, *bs, ddust=.1)); out[kind] = slopes(L, d, 200+i, push=push); o = out[kind]
        if kind == "main": out["main_noW1"] = slopes(L, d, 200+i, ["dn", "hd", "rz"]); print("main without WISE: share", round(out["main_noW1"]["share"], 2))
        print(f"{kind:8s} hidden {o['hidden']:.3f} share {o['share']:.2f} age only {o['share_age_only']:.3f} (slope {o['age_slope']:+.2f}) models that count {o['eff']:.0f}")
        print("   slopes dn hd rz rw", np.round(o["slope"], 4), " spread library/discs", {m: np.round(v, 3).tolist() for m, v in o["spread"].items()})
        print("   (mass per spread, found share) by cause", {t: (round(v['mass_per_spread'], 3), round(v['found'], 2)) for t, v in o["traits"].items()})
        print('   pushed by 0.1 (mass off the relation, colour, found share):', {t: (round(v['mass'], 4), round(v['colour'], 3), round(v['found'], 2)) for t, v in o['pushed'].items()}, ' marks per dex', {t: np.round(v['marks_per_dex'], 2).tolist() for t, v in o['pushed'].items()})
        c = np.array([.3, .5, .7])-o["gr0"]; print("   colour slope less 0.755 at g-r .3 .5 .7:", np.round(o["cubic"][1]+2*o["cubic"][2]*c+3*o["cubic"][3]*c**2-.755, 2), flush=True)
    json.dump(out, open(f"{OUT}/slopes.json", "w"), indent=1)
