#!/usr/bin/env python3
"""SLC1: cluster galaxies' bending of light, measured against the "way down" rule, the older rule and an ordinary halo cut by the tide. Prints every number of RESULT.md's table.
Reads points.json (measured points, from slc1_points.py) and rule.json (the stored runs as lensing would see them, from slc1_rule.py). Numbers out of papers' tables stand in TAB below, with the place.
python3 -I slc1.py [way|feet|lbl3]     way: the runs of the frozen page; feet: WDS1's repaired runs (rule_feet.json); lbl3: a scaling to the second program's masses (rule_lbl3.json, from slc1_scale.py), no vote
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math, os, sys, warnings
import numpy as np
warnings.filterwarnings("ignore", message=".*matmul.*")   # false alarms of this numpy on this machine
HERE = os.path.dirname(os.path.abspath(__file__)); PT = json.load(open(os.path.join(HERE, "points.json"))); RUNS = sys.argv[1] if len(sys.argv) > 1 else "way"; RU = json.load(open(os.path.join(HERE, "rule.json" if RUNS == "way" else f"rule_{RUNS}.json")))
G, A0, h = 4.30197e-6, 3490.54, .7; lg = np.log10; LN = math.log(10)
RG = np.array(RU["R"]); RUN = RU["runs"]
# ---------- round bodies
LB = np.linspace(-2, np.log10(2e4), 6001); RB = 10**(.5*(LB[1:]+LB[:-1])); DEL = .07
def Qs(X): return 1-np.sqrt(np.maximum(1-np.minimum(np.atleast_1d(X)[:, None]/RB, 1)**2, 0))
def ds_of(M, R):
    """DS in Msun/pc^2 at R (kpc) of a round body with mass M(<r)"""
    m = np.diff(M(10**LB)); m[0] += M(10**LB[:1])[0]; R = np.atleast_1d(R).astype(float)
    with np.errstate(all="ignore"): return ((Qs(R)@m)/(np.pi*R**2)-(Qs(R*np.exp(DEL))@m-Qs(R*np.exp(-DEL))@m)/(np.pi*R**2*(np.exp(2*DEL)-np.exp(-2*DEL))))/1e6
mu = lambda x: np.log1p(x)-x/(1+x)
def rhom(z, Om=.315): return Om*277.536*h*h*(1+z)**3                       # Msun/kpc^3
def rhoc(z, Om=.315): return 277.536*h*h*(Om*(1+z)**3+1-Om)
def nfw(M, c, z, kind="m", rt=None):
    """M(<r) of an NFW halo of mass M within 200 times the mean (m) or critical (c) density; with rt: density times 1/(1+(r/rt)^2)"""
    r2 = (3*M/(800*np.pi*(rhom(z) if kind == "m" else rhoc(z))))**(1/3); rs = r2/c; k = M/mu(c)
    if rt is None: return (lambda r: k*mu(r/rs)), r2, rs
    g = np.geomspace(1e-3, 3e4, 4000)                                         # dM/dr = k (r/rs) / (rs (1+r/rs)^2)
    d = k*(g/rs)/(rs*(1+g/rs)**2)/(1+(g/rt)**2); I = np.r_[0, np.cumsum(.5*(d[1:]+d[:-1])*np.diff(g))]
    return (lambda r: np.interp(r, g, I)), r2, rs
def c_macc(M, z): return 1.12*10**(1.020-.109*(lg(M*h)-12))/(1+z)            # Maccio et al. 2007, virial, turned to 200 times the mean; M in Msun
def c_duf(M, z): return 10.14*(M*h/2e12)**-.081*(1+z)**-1.01                  # Duffy et al. 2008, 200 times the mean
point = lambda M: (lambda r: np.full_like(np.asarray(r, float), M))
# ---------- the cluster of the runs
RSC, MCL = 320., 5e14; mcl = lambda r: MCL*mu(r/RSC)/mu(5.)
def tide(M, R):
    """cut radius: m(<rt)/rt^3 = (3 - dlnM/dlnR) Mcl(<R)/R^3"""
    s = (R/RSC)**2/(1+R/RSC)**2/mu(R/RSC); k = (3-s)*mcl(R)/R**3; r = np.geomspace(.5, 2000, 3000); q = M(r)/r**3; return float(np.interp(-np.log(k), -np.log(q), r))
def share_out(R1, R2, lim=1000., end=3000.):
    """share of the galaxies seen between R1 and R2 that are farther than lim from the middle in space"""
    r = np.geomspace(max(R1, 20)*1.0001, end, 6000); p = np.sqrt(np.maximum(1-(R1/r)**2, 0))-np.sqrt(np.maximum(1-(R2/r)**2, 0)); w = r*r/(r/RSC*(1+r/RSC)**2)*p*r; return float(w[r > lim].sum()/w.sum())
def w_proj(r, R1, R2): return math.sqrt(max(1-(R1/r)**2, 0))-math.sqrt(max(1-(R2/r)**2, 0))
LONE = {g: np.mean(RUN[f"alone {g}"], axis=0) for g in ("3e10", "1e11")}; DEEP = {"round500": None, "o1000_150": 150.}
def runs(kind):
    for k, v in RUN.items():
        p = k.split()
        if p[0] == kind: yield p[1], p[2], p[3], int(p[4][1:]), v
def ordinary(Mh, c, z, kind, Ms, r, rin, R=RG):
    """DS(cut)/DS(whole) of an ordinary halo with its stars, cut at the tide's radius at rin"""
    M, r2, rs = nfw(Mh, c, z, kind); rt = tide(M, rin); T = nfw(Mh, c, z, kind, rt)[0]; s = Ms/(np.pi*R**2)/1e6; return (ds_of(T, R)+s)/(ds_of(M, R)+s), rt
TMIN = 1
_memo = {}
def ratio(kind, Ms, R1, R2, fint=.15, orb=None, out=True, hal=None, now=False):
    """DS(in the cluster)/DS(alone) on RG for galaxies of star mass Ms seen between R1 and R2 (kpc). kind: way, older, ordinary"""
    fo = share_out(R1, R2) if out else 0.; res = {}
    for g in ("3e10", "1e11"):
        S = np.zeros(len(RG)); W = 0.; per = {}
        for gg, o, d, t, v in runs("way" if kind == "ordinary" else kind):
            if gg != g or (orb and o != orb) or t < TMIN: continue
            per.setdefault(o, []).append((d, t, v))
        for o, L in per.items():
            s, w = np.zeros(len(RG)), 0.
            for d, t, v in L:
                a = w_proj(v["r"], R1, R2)
                if a <= 0: continue
                if kind == "ordinary":
                    rin = v["r"] if now else min([v["r"]]+[q["r"] for dd, tt, q in L if dd == d and tt <= t]+([DEEP[o]] if DEEP[o] else [])); key = (hal, round(rin, 1), Ms)
                    if key not in _memo: _memo[key] = ordinary(*hal, Ms, v["r"], rin)[0]
                    y = _memo[key]
                else: y = (np.array(v["ds"])-np.array(v["smooth"]))/LONE[g]
                s += a*y; w += a
            n = len(L)
            S += s/n; W += w/n                                                # each orbit counts by the time it spends in the bin
        res[g] = S/W if W > 0 else np.full(len(RG), np.nan)
    u = min(max((lg(Ms)-lg(3e10))/(lg(1e11)-lg(3e10)), 0), 1); y = res["3e10"]*(1-u)+res["1e11"]*u
    if np.isnan(y).any(): y = np.ones(len(RG)); fo = 1.
    k = (1-fo)*(1-fint); return k*y+(1-k)
def lone(Ms):
    u = (lg(Ms)-lg(3e10))/(lg(1e11)-lg(3e10)); return 10**(lg(np.maximum(LONE["3e10"], 1e-3))*(1-u)+lg(np.maximum(LONE["1e11"], 1e-3))*u)
at = lambda y, x: np.interp(np.log(x), np.log(RG), y)
# ---------- the cluster's own part round a galaxy off its middle
def host(M, c, z, R, Rs, off=0., kind="m"):
    """DS at R round places at distance Rs (list) from the middle of an NFW cluster; off: Rayleigh width of a misplaced middle"""
    _, r2, rs = nfw(M, c, z, kind); k = M/mu(c)/(2*np.pi*rs*rs)
    def sig(X):
        x = np.maximum(X/rs, 1e-4); o = np.empty_like(x); a = x < 1; b = x > 1; e = ~(a | b); o[e] = 1/3
        o[a] = (1-np.arccosh(1/x[a])/np.sqrt(1-x[a]**2))/(x[a]**2-1); o[b] = (1-np.arccos(1/x[b])/np.sqrt(x[b]**2-1))/(x[b]**2-1); return k*o
    th = (np.arange(48)+.5)*np.pi/48; rng = np.random.default_rng(1); P = np.asarray(Rs, float)
    if off: P = np.repeat(P, 12); o = rng.rayleigh(off, len(P)); f = rng.uniform(0, 2*np.pi, len(P)); P = np.sqrt(P*P+o*o-2*P*o*np.cos(f))
    def ring(X): return sig(np.sqrt(X*X+P[:, None]**2+2*X*P[:, None]*np.cos(th)[None, :])).mean()
    X = np.geomspace(1, np.max(R)*1.001, 160); s = np.array([ring(x) for x in X]); I = np.r_[0, np.cumsum(np.pi*.5*(s[1:]+s[:-1])*np.diff(X**2))]+np.pi*s[0]
    return (np.interp(R, X, I)/(np.pi*np.asarray(R)**2)-np.interp(R, X, s))/1e6
# ---------- A and B: from the points
ZA = .25; KP = 1e3/h/(1+ZA); DP = h*(1+ZA)**2                                # comoving Mpc/h to kpc, comoving h Msun/pc^2 to Msun/pc^2
def conv(v): a = np.array(v); return a[:, 0]*KP, a[:, 1]*DP, a[:, 2]*DP
_nf = {}
def fit_field(R, D, E, z=ZA, fac=1., stars=0.):
    """NFW halo (concentration from the relation, times fac) and a point mass; with one point only the point mass is that of the stars"""
    best = None
    for L in np.arange(10.6, 13.9, .01):
        k = (round(L, 2), z, fac, tuple(np.round(R, 2)))
        if k not in _nf: _nf[k] = ds_of(nfw(10**L, fac*c_macc(10**L, z), z)[0], R)
        y = _nf[k]; s = 1e10/(np.pi*R**2)/1e6; b = max(np.sum((D-y)*s/E**2)/np.sum(s*s/E**2), 0.) if len(R) > 1 else stars/1e10; x = np.sum(((D-y-b*s)/E)**2)
        if best is None or x < best[0]: best = (x, L, b*1e10)
    return best
TAB = {  # papers' tables. A, table 3 (upper half) and B, table 4: log10 of cluster mass, mass of the galaxy's halo with its errors, field halo (A) or fitted baryons (B), all in Msun/h
 "A": {"0.1-0.3": (14.31, 11.73, .31, .71, 12.23), "0.3-0.5": (14.33, 12.11, .10, .14, 12.24), "0.5-0.7": (14.36, 12.00, .12, .17, 12.11), "0.7-0.9": (14.39, 12.07, .09, .11, 12.14)},
 "B": {"9.2-9.8": (14.36, 14.36, 10.12, 10.08), "9.8-10.1": (14.35, 14.36, 10.46, 10.32), "10.1-11.0": (14.32, 14.37, 11.03, 11.03)}}   # B: cluster mass near, far; fitted baryons near, far
MSA = 10**10.48/h                                                            # A's star mass: table 3, last column, 10^10.48 Msun/h in the first bin; 10.46 to 10.51 in the others
def win(name, Rm): return (12., 60.) if name == "30" else (60., min(200., .5*Rm))
def factor(R, D, E, H, C, lo, hi):
    k = (R >= lo) & (R < hi); w = 1/E[k]**2; n = np.sum(w*C[k]**2); return np.sum(w*(D-H)[k]*C[k])/n, 1/math.sqrt(n), k, w
def model(k, w, C, R, y): r = np.interp(np.log(R[k]), np.log(RG), y); return np.sum(w*r*C[k]**2)/np.sum(w*C[k]**2)
def variants(kind, Ms, R1, R2, hal=None):
    """mean, and the changes that make up the rule's own error"""
    a = ratio(kind, Ms, R1, R2, hal=hal); o = [ratio(kind, Ms, R1, R2, orb=x, hal=hal) for x in DEEP]; f = [ratio(kind, Ms, R1, R2, fint=x, hal=hal) for x in (0., .30)]; p = [(o[0], o[1]), (f[0], f[1])]
    if kind == "ordinary": p.append((a, ratio(kind, Ms, R1, R2, hal=hal, now=True)))
    return a, p
def word(q, e): return "cannot tell" if not e <= .3 else ("agrees" if abs(q) <= 2*e else ("TOO MUCH" if q > 0 else "TOO LITTLE"))
KIND = ("way", "older", "ordinary"); NAME = {"way": "the rule", "older": "older rule", "ordinary": "ordinary halo", "stars": "stars only"}
VOTE = {k: {w: {} for w in ("30", "100")} for k in KIND+("stars",)}
ROWS = []
def vote(survey, w, kind, f, s, m, com, r=0., V=None): (VOTE if V is None else V)[kind][w].setdefault(survey, []).append((f, s, m, com, r))
def comb(L):
    """bins of one survey: mean of measured/model by the errors. c (log10), the model's own error, and r, the relative error of a far bin that several near bins share (already inside s), are common to the bins and are not made smaller.
    Gives q, e, the mean of the logs beside, and the model's part of e"""
    f, s, m, c, r = [np.array([z[i] for z in L], float) for i in range(5)]; x = f/m; s = s/m; i2 = np.maximum(s**2-(x*r)**2, 0); w = 1/(s**2+(c*LN*np.abs(x))**2); X = np.sum(w*x)/w.sum(); S = math.sqrt(np.sum(w**2*i2)+np.sum(w*np.abs(x)*r)**2)/w.sum(); C = float(np.sum(w*c)/w.sum())
    if X <= 0: return float("nan"), float("inf"), float("nan"), C
    ok = x > 0; l = lg(x[ok]); el = np.hypot(s[ok]/x[ok]/LN, c[ok]); return float(lg(X)), float(math.hypot(S/X/LN, C)), float(np.sum(l/el**2)/np.sum(1/el**2)), C
def meanlog(L):
    """the other way to put bins together: mean of the logs (what departure 1 did not choose)"""
    a = [(lg(f/m), math.hypot(s/f/LN, c), c) for f, s, m, c, r in L if f > 0]; w = np.array([1/z[1]**2 for z in a]); i = np.array([z[1]**2-z[2]**2 for z in a]); C = np.sum(w*[z[2] for z in a])/w.sum(); q = float(np.sum(w*[z[0] for z in a])/w.sum()); return q, float(math.hypot(math.sqrt(np.sum(w*w*i))/w.sum(), C)), q, float(C)
def together(D):
    """all surveys as one: the model's own error is common to them"""
    a = [v for v in D.values() if v[1] < 1e3]; u = np.array([1/max(e*e-c*c, 1e-6) for q, e, l, c in a]); q = np.array([v[0] for v in a]); return float(np.sum(u*q)/u.sum()), float(math.sqrt(1/u.sum()+(np.sum(u*[v[3] for v in a])/u.sum())**2))
def final(D):
    """D: survey -> (q, e). The lines of section 4"""
    T = {k: v for k, v in D.items() if v[1] <= .3}; up = [k for k, v in T.items() if v[0] > 2*v[1]]; dn = [k for k, v in T.items() if v[0] < -2*v[1]]
    if up and dn: return "CANNOT TELL (contradiction)"
    if up: return "TAKES TOO MUCH"+("" if len(T) > 1 else " (one survey only)")
    if dn: return "TAKES TOO LITTLE"+("" if len(T) > 1 else " (one survey only)")
    return "AGREES" if len(T) >= 2 else "CANNOT TELL (%d survey can tell)" % len(T)
def show(tag, f, s, mods, extra=""):
    """one line: measured factor with error, and for each model the factor, q, e and the word"""
    el = s/abs(f)/LN; line = f"  {tag}: measured {f:.2f} +- {s:.2f} (log {lg(f) if f > 0 else float('nan'):+.2f} +- {el:.2f})"
    for k, (m, c) in mods.items(): q = lg(f/m) if f > 0 else float("nan"); e = math.hypot(el, c); line += f" | {NAME[k]} {m:.2f} (log {lg(m):+.2f} +- {c:.2f}) q {q:+.2f} e {e:.2f} {word(q, e)}"
    print(line+extra); ROWS.append((tag, f, s, {k: v for k, v in mods.items()}))
def spread(kind, Ms, near, far, pick, hal=(None, None)):
    """model's near/far (far None: near over alone) through pick(near curve, far curve) and its own error"""
    a, pa = variants(kind, Ms[0], *near, hal=hal[0]); b, pb = variants(kind, Ms[1], *far, hal=hal[1]) if far else (np.ones(len(RG)), [(np.ones(len(RG)),)*2]*len(pa))
    return pick(a, b), math.sqrt(sum(((lg(pick(x[0], y[0]))-lg(pick(x[1], y[1])))/2)**2 for x, y in zip(pa, pb)))
def shan(Ms):
    """field galaxies' halo mass (Msun) from their star mass, Shan et al. 2017 as quoted in Wang et al. 2024, 0.2 < z < 0.4"""
    x = Ms/10**10.98; return 10**(12.52+.47*lg(x)+x**.55/(1+x**-1.43)-.5)
def k2():
    for g, Ms, a in (("3e10", 3e10, 3/1.8153), ("1e11", 1e11, 5/1.8153)):
        D0, eps = .0740741, .003; E1 = D0/(1-D0)
        def Mlaw(r):
            gs = np.maximum(G*Ms*(r/(r+a))**2/(r*r*A0), 1e-12); lo, hi = np.zeros_like(gs), np.full_like(gs, 1e4)
            for _ in range(80):
                m = .5*(lo+hi); f = m-np.maximum(D0, m/(1+m))-eps*m; lo, hi = np.where(f < gs, m, lo), np.where(f < gs, hi, m)
            re = math.sqrt(G*Ms/((E1-D0-eps*E1)*A0)); return np.where(r < re, (np.maximum(D0, lo/(1+lo))+eps*lo)*A0*r*r/G, (D0+eps*E1)*A0*re*re/G)+Ms*(r/(r+a))**2
        k = ds_of(Mlaw, np.array([30., 100.])); s = [at(np.array(RUN[f"alone {g}"][0]), x) for x in (30., 100.)]; print(f"K2 {g}: lone galaxy, DS at 30 and 100 kpc: law {k[0]:.1f} {k[1]:.1f}, snapshot after 1 billion years {s[0]:.1f} {s[1]:.1f}: {100*(s[0]/k[0]-1):+.1f} and {100*(s[1]/k[1]-1):+.1f} per cent (line 5); mean of the five moments, which the ratios use, "+" and ".join(f"{100*(float(at(LONE[g], x))/q-1):+.1f}" for x, q in zip((30., 100.), k))+" per cent")
def parts_A():
    print("\nA. Kumar, More, Rana 2022, HSC year 1, figure 8 and table 3: galaxies in clusters over field galaxies, from the points"); K1 = []; fld = {}
    for b, t in TAB["A"].items():
        R, D, E = conv(PT["A"][b+" field"]); x, L, Mb = fit_field(R, D, E); K1.append(L+lg(h)-t[4]); fld[b] = (L, Mb); print(f"  K1 {b}: field halo fitted here {L+lg(h):.2f}, paper {t[4]:.2f} (log10 Msun/h), points' mass {Mb:.1e} Msun, chi2 {x:.1f} for 8: {'holds' if abs(K1[-1]) <= .10 else 'MISSES'}")
    okA = max(map(abs, K1)) <= .10; Lm = np.mean([v[0] for v in fld.values()]); Mbm = np.mean([v[1] for v in fld.values()]); M0 = 10**Lm; l = lone(MSA)
    allf = [conv(PT["A"][b+" field"]) for b in TAB["A"]]; Rf, Df, Ef = [np.concatenate([a[i] for a in allf]) for i in range(3)]; k3 = {}
    for w in ("30", "100"):
        f, s, k, ww = factor(Rf, Df, Ef, 0*Df, np.interp(np.log(Rf), np.log(RG), l), *win(w, 1e9)); k3[w] = lg(1/f); more = factor(Rf, Df, Ef, 0*Df, np.interp(np.log(Rf), np.log(RG), lone(MSA*10**.2)), *win(w, 1e9))[0]
        print(f"  K3 window {w}: the rule's lone galaxy of {MSA:.1e} Msun over A's field galaxies, log10 {lg(1/f):+.3f} +- {s/f/LN:.3f} (line 0.15); with star mass 0.2 dex higher {lg(1/more):+.3f}: {'holds' if abs(lg(1/f)) <= .15 else 'MISSES'}")
    Cm = ds_of(nfw(M0, c_macc(M0, ZA), ZA)[0], np.array([20., 30, 50, 100, 150, 200]))+Mbm/(np.pi*np.array([20., 30, 50, 100, 150, 200])**2)/1e6; print("  DS (Msun/pc^2) at 20, 30, 50, 100, 150, 200 kpc, A's field fit / the rule's lone galaxy:", " ".join(f"{a:.1f}/{b:.1f}" for a, b in zip(Cm, [at(l, x) for x in (20, 30, 50, 100, 150, 200)])))
    for b, t in TAB["A"].items():
        r1, r2 = [float(z)*KP for z in b.split("-")]; Rm = .5*(r1+r2); R, D, E = conv(PT["A"][b+" cluster"]); Mc = 10**t[0]/h; cc = c_macc(Mc, ZA); Rs = np.linspace(r1, r2, 12); H0 = host(Mc, cc, ZA, R, Rs); H1 = .75*H0+.25*host(Mc, cc, ZA, R, Rs, 200.); H = .5*(H0+H1)
        L, Mb = fld[b]; M = 10**L; cv = lambda q: ds_of(nfw(M, c_macc(M, ZA), ZA)[0], q)+Mb/(np.pi*q**2)/1e6; C = cv(R); rf, df, ef = conv(PT["A"][b+" field"]); Cf = cv(rf); hal = (M, c_macc(M, ZA), ZA, "m")
        print(f"  {b} Mpc/h = {r1:.0f} to {r2:.0f} kpc from the middle; share beyond 1000 kpc {share_out(r1, r2):.2f}")
        for w in ("30", "100"):
            lo, hi = win(w, Rm); f, s, k, ww = factor(R, D, E, H, C, lo, hi); dH = abs(factor(R, D, E, H0, C, lo, hi)[0]-factor(R, D, E, H1, C, lo, hi)[0])/2; kf = (rf >= lo) & (rf < hi); sa = 1/math.sqrt(np.sum((Cf[kf]/ef[kf])**2)) if kf.any() else .1; s1 = math.sqrt(s*s+dH*dH+(f*sa)**2)
            mods = {kn: spread(kn, (MSA, 0), (r1, r2), None, lambda a, _: model(k, ww, C, R, a), hal=(hal, None)) for kn in KIND}; m0 = np.sum(ww*(MSA/(np.pi*R**2)/1e6*C)[k])/np.sum(ww*C[k]**2)
            own = lone(MSA)*ratio("way", MSA, r1, r2); ab, sb, _, _ = factor(R, D, E, H, np.interp(np.log(R), np.log(RG), own), lo, hi)
            show(f"A {b} window {w} ({lo:.0f} to {hi:.0f} kpc, {k.sum()} points)", f, s1, mods, f" | stars only {m0:.2f}, {(f-m0)/s1:+.1f} errors | no loss {(f-1)/s1:+.1f} errors | not as a ratio: measured over the rule's own galaxy {ab:.2f} +- {sb:.2f}")
            if Rm < 600 and okA:
                for kn, (m, c) in mods.items(): vote("HSC", w, kn, f, s1, m, c)
                vote("HSC", w, "stars", f, s1, m0, 0.)
    return fld, k3
def parts_B(fld):
    print("\nB. Kumar, More 2024, HSC year 3, figure 3 and table 4: near (0.1 to 0.35 Mpc/h) over far (0.35 to 0.6), from the points"); N, F = (.1*KP, .35*KP), (.35*KP, .6*KP); print(f"  near {N[0]:.0f} to {N[1]:.0f} kpc, far {F[0]:.0f} to {F[1]:.0f} kpc; share beyond 1000 kpc {share_out(*N):.2f}, {share_out(*F):.2f}")
    for b, (cn, cf, bn, bf) in TAB["B"].items():
        Ms = .5*(10**bn+10**bf)/h; Rn, Dn, En = conv(PT["B"][f"near {b} cluster"]); Rf, Df, Ef = conv(PT["B"][f"far {b} cluster"]); HN = []; HF = []
        for (r1, r2), Mc, R, O in ((N, cn, Rn, HN), (F, cf, Rf, HF)): Mc = 10**Mc/h; a = host(Mc, c_macc(Mc, ZA), ZA, R, np.linspace(r1, r2, 12)); O += [a, .75*a+.25*host(Mc, c_macc(Mc, ZA), ZA, R, np.linspace(r1, r2, 12), 200.)]
        kk = Rf < .25*(F[0]+F[1]); fits = [fit_field(Rf[kk], (Df-H)[kk], Ef[kk]) for H in (HF[0], HF[1], .5*(HF[0]+HF[1]))]; cv = lambda ft, q: ds_of(nfw(10**ft[1], c_macc(10**ft[1], ZA), ZA)[0], q)+ft[2]/(np.pi*q**2)/1e6; C = cv(fits[2], Rn); Cf = cv(fits[2], Rf); hal = (shan(Ms), c_macc(shan(Ms), ZA), ZA, "m")
        for w in ("30", "100"):
            lo, hi = win(w, .5*(N[0]+N[1])); f, s, k, ww = factor(Rn, Dn, En, .5*(HN[0]+HN[1]), C, lo, hi); dH = abs(factor(Rn, Dn, En, HN[0], cv(fits[0], Rn), lo, hi)[0]-factor(Rn, Dn, En, HN[1], cv(fits[1], Rn), lo, hi)[0])/2; kf = (Rf >= lo) & (Rf < hi); sa = 1/math.sqrt(np.sum((Cf[kf]/Ef[kf])**2)); s1 = math.sqrt(s*s+dH*dH+(f*sa)**2)
            mods = {kn: spread(kn, (Ms, Ms), N, F, lambda a, q: model(k, ww, C, Rn, a/q), hal=(hal, hal)) for kn in KIND}
            show(f"B light {b}, stars {Ms:.1e}, window {w} ({lo:.0f} to {hi:.0f} kpc, {k.sum()} points; far halo {fits[2][1]:.2f})", f, s1, mods)
            for kn, (m, c) in mods.items(): vote("HSC", w, kn, f, s1, m, c)
def enh(Me, rs, z, fac=1.):
    """NFW (200 times the mean) whose mass inside rs is Me, concentration from the relation times fac"""
    L = np.linspace(9.5, 15, 1101); m = np.array([nfw(10**l, fac*c_macc(10**l, z), z)[0](rs) for l in L]); M = 10**np.interp(lg(Me), lg(m), L); return nfw(M, fac*c_macc(M, z), z)[0]
def tnfw(Ms, rs, rt):
    """Li et al. 2016: NFW times (rt^2/(r^2+rt^2))^2, mass Ms inside rt"""
    g = np.geomspace(1e-2, 2e4, 4000); d = g/rs/(1+g/rs)**2*(rt**2/(g**2+rt**2))**2; I = np.r_[0, np.cumsum(.5*(d[1:]+d[:-1])*np.diff(g))]; k = Ms/np.interp(rt, g, I); return lambda r: k*np.interp(r, g, I)
def at100(M, Ms, R=100.): return float(ds_of(M, R)[0]+Ms/(np.pi*R*R)/1e6)
def table_pair(tag, survey, prof, near, far, zs, com=0., votes=True, R=100., shared=False, V=None):
    """near, far: (log10 mass in Msun, up, down, star mass, R1, R2 in kpc). prof(mass, which) -> M(<r)"""
    y = [];
    for i, p in enumerate((near, far)): v = [at100(prof(10**(p[0]+d), i), p[3], R)/p[3]**.5 for d in (0, p[1], -p[2])]; y.append((v[0], abs(v[1]-v[2])/2))
    f = y[0][0]/y[1][0]; s = f*math.hypot(y[0][1]/y[0][0], y[1][1]/y[1][0]); hal = tuple((shan(p[3]), c_macc(shan(p[3]), z), z, "m") for p, z in zip((near, far), zs)); mods = {kn: spread(kn, (near[3], far[3]), near[4:6], far[4:6], lambda a, q: float(at(a, R)/at(q, R)), hal=hal) for kn in KIND}
    if votes and R > 60: T2[tag] = (f, math.hypot(s, f*LN*com), mods, {k: lg(f/m)/math.hypot(s/f/LN, c, com) for k, (m, c) in mods.items()})
    mods = {k: (m, math.hypot(c, com)) for k, (m, c) in mods.items()}; show(f"{tag}, at {R:.0f} kpc; near {near[4]:.0f} to {near[5]:.0f}, far {far[4]:.0f} to {far[5]:.0f} kpc; DS {y[0][0]*near[3]**.5:.1f} over {y[1][0]*far[3]**.5:.1f}", f, s, mods, "" if votes else "  (beside, no vote)")
    if votes:
        for kn, (m, c) in mods.items(): vote(survey, "100" if R > 60 else "30", kn, f, s, m, c, y[1][1]/y[1][0] if shared else 0., V)
    return f, s
C30 = []; T2 = {}; LI = []
def parts_tables():
    print("\nC. Wang et al. 2024, DECaLS, table 1: mass inside r_sub; near over far at 100 kpc, star mass taken out as its root. Model error: concentration times and over 1.4, and r_sub as rounded")
    rk = lambda a, z: a*1e3/h/(1+z); far = (12.72-lg(h), .17, .20, 10**10.83/h, rk(1., .26), rk(2., .26))
    def C(tag, n, rs, z, fr, rfar, zf, votes):
        # the table does not say whether r_sub is comoving: DS is worked out both ways, the mean is used and half the difference is an error
        y = lambda fac, d=0., q=(0, 1): float(np.mean([lg(at100(enh(10**n[0], (rs+d)*1e3/h/(1+z)**i, z, fac), n[3])/at100(enh(10**fr[0], rfar*1e3/h/(1+zf)**i, zf, fac), fr[3])) for i in q])); two = abs(y(1., 0., (0,))-y(1., 0., (1,)))/2
        com = math.hypot((y(1.4)-y(1/1.4))/2, (y(1., .005)-y(1., -.005))/2, two); PC = lambda M, i: (lambda r, a=enh(M, (rs, rfar)[i]*1e3/h, (z, zf)[i]), b=enh(M, (rs, rfar)[i]*1e3/h/(1+(z, zf)[i]), (z, zf)[i]): .5*(a(r)+b(r)))
        table_pair(f"C {tag} (model error {com:.2f})", "DECaLS", PC, n, fr, (z, zf), com, votes, shared=True)
        if votes: C30.append((f"C {tag}", "DECaLS", PC, n, fr, (z, zf), com))
        if votes: CHECKS.append((f"C {tag}", ("C", tag.split(" ")[0], z, "comoving", 14.33-lg(h), n[4], n[5]), PC(10**n[0], 0), n[3]))
        if votes and not any(c[0] == "C 1.0-2.0" for c in CHECKS): CHECKS.append(("C 1.0-2.0", ("C", "1.0-2.0", zf, "comoving", 14.33-lg(h), fr[4], fr[5]), PC(10**fr[0], 1), fr[3]))
    C("0.1-0.25", (11.38-lg(h), .09, .11, 10**10.69/h, rk(.1, .33), rk(.25, .33)), .05, .33, far, .47, .26, True); C("0.25-0.47", (11.94-lg(h), .07, .07, 10**10.71/h, rk(.25, .33), rk(.47, .33)), .14, .33, far, .47, .26, True)
    for t, ms, a, b, c in (("heavy", (11.18, 11.18, 11.18), (12.02, .14, .15, .09), (12.30, .16, .17, .18), (12.60, .18, .19, .27)), ("light", (10.58, 10.59, 10.63), (11.25, .12, .15, .05), (11.88, .08, .08, .13), (12.16, .11, .12, .24))):
        fr = (c[0]-lg(h), c[1], c[2], 10**ms[2]/h, rk(.47, .32), rk(.7, .32)); C(t+" 0.1-0.25 over 0.47-0.7", (a[0]-lg(h), a[1], a[2], 10**ms[0]/h, rk(.1, .34), rk(.25, .34)), a[3], .34, fr, c[3], .32, False); C(t+" 0.25-0.47 over 0.47-0.7", (b[0]-lg(h), b[1], b[2], 10**ms[1]/h, rk(.25, .34), rk(.47, .34)), b[3], .34, fr, c[3], .32, False)
    print("\nD. UNIONS 2026, table 1; the second cluster model (table B1) and the distances read as comoving give the model error"); zz = (.348, .229); PD = lambda M, i: nfw(M, c_duf(M, zz[i]), zz[i])[0]
    y = lambda a, b: at100(PD(10**a, 0), 10**10.86)/at100(PD(10**b, 1), 10**10.94); com = abs(lg(y(12.02, 12.58)/y(11.54, 12.38)))/2; print(f"  near over far in DS: first model {y(12.02, 12.58):.2f}, second {y(11.54, 12.38):.2f}; half the difference {com:.2f} dex")
    for n, i, m, s, a, b in (("0.1-0.3", 0, 12.02, 10.86, 143., 430.), ("0.6-0.9", 1, 12.58, 10.94, 860., 1230.)): CHECKS.append((f"D {n}", ("D", n+" cluster", zz[i], "kpc", 14.35-lg(h), a, b), PD(10**m, i), 10**s))
    table_pair("D 0.1-0.3 Mpc/h", "UNIONS", PD, (12.02, .12, .14, 10**10.86, 143., 430.), (12.58, .11, .12, 10**10.94, 860., 1230.), zz, com)
    print("\nE. CFHT surveys: Li et al. 2016, table 2 (cut NFW; its two lengths are not given, taken over the paper's allowed range: model error), Niemiec et al. 2017, table 1")
    z2 = (.33, .24); k = 1e3/h; grid = [(a*k, b*k) for a in (.015, .03, .05) for b in (.10, .175, .30)]; mid = (.03*k, .175*k); q = [[lg(at100(tnfw(10**m, *g), 10**s)) for g in grid] for m, s in ((11.37-lg(h), 10.68-lg(h)), (12.64-lg(h), 10.78-lg(h)))]; com = math.hypot(*[(max(v)-min(v))/2 for v in q]); print(f"  Li: the two lengths move DS at 100 kpc by +-{(max(q[0])-min(q[0]))/2:.2f} (near) and +-{(max(q[1])-min(q[1]))/2:.2f} (far) dex")
    for n, z, m, s, a, b in (("0.1-0.3", .33, 11.37, 10.68, .1, .3), ("0.6-0.9", .24, 12.64, 10.78, .6, .9)): CHECKS.append((f"E Li {n}", ("L", n, z, "physical", 14.23-lg(h), a*k, b*k), tnfw(10**m/h, *mid), 10**s/h))
    table_pair("E Li 0.1-0.3 over 0.6-0.9 Mpc/h", "CFHT", lambda M, i: tnfw(M, *mid), (11.37-lg(h), .35, .35, 10**10.68/h, .1*k, .3*k), (12.64-lg(h), .12, .11, 10**10.78/h, .6*k, .9*k), z2, com)
    LI.append(("E Li, last row of its table", "CFHT", lambda M, i: tnfw(M, *mid), (11.37-lg(h), .35, .35, 10**10.68/h, .1*k, .3*k), (12.49-lg(h), .13, .13, 10**10.78/h, .6*k, .9*k), z2, com))
    def PN(M, i): z = .36; c = 4.67*(M*h/1e14)**-.11/(1+z); r2 = nfw(M, c, z, "c")[1]; return nfw(M, c, z, "c", 2*r2)[0]
    for ms, a, b, v in ((10.73, (11.76, .23, .75), (12.54, .16, .48), True), (11.17, (12.44, .19, .64), (12.95, .13, .48), True), (10.31, (11.55, .26, 1.05), (11.18, .63, 1.26), False)):
        for n, m, a0, b0, mc in (("near", a[0], .1, .55, 14.19), ("far", b[0], .55, 1., 14.31)): CHECKS.append((f"E Niemiec {n} {ms}", ("N", f"{n} {ms}", .36, "comoving", mc-lg(h), a0*k, b0*k), PN(10**m/h, 0), 10**ms))
        table_pair(f"E Niemiec stars {10**ms:.1e}", "CFHT", PN, (a[0]-lg(h), a[1], a[2], 10**ms, .1*k, .55*k), (b[0]-lg(h), b[1], b[2], 10**ms, .55*k, 1.*k), (.36, .36), 0., v)
    print("\nF, H, beside, no vote: published masses, near over far, log10, not turned into DS"); print(f"  F Sifon et al. 2018, table 3: mass over star mass at 0.23 Mpc over that at 0.90 Mpc {10.49-9.97-(11.55-10.07):+.2f} (+{math.hypot(.35, .21):.2f} -{math.hypot(.47, .21):.2f}); over that at 1.55 Mpc {10.49-9.97-(11.46-10.24):+.2f}; star masses about 1e10, below the runs"); print(f"  H Natarajan et al. 2009: bright early types inside 0.6 Mpc over outskirts {lg(6.3/37):+.2f} (+-0.2), over 0.6 to 2.9 Mpc {lg(6.3/13):+.2f} (+-0.25); one cluster")
VP = {k: {w: {} for w in ("30", "100")} for k in KIND+("stars",)}
def check_tables():
    """do the DS worked out from the tables meet the papers' own points? (R in kpc, DS in Msun/pc^2, the cluster's part taken off the points)"""
    print("\nCHECK (after the fact): DS worked out from the tables against the papers' own measured points near 100 kpc, the cluster's own part taken off")
    for tag, a, M, Ms in CHECKS:
        R, D, E, H0, H1 = setp(*a, cut=False); H = .5*(H0+H1); k = (R > 60) & (R < 200); k = k if k.any() else (R > 50) & (R < 250); m = ds_of(M, R[k])+Ms/(np.pi*R[k]**2)/1e6; d = (D-H)[k]; c = np.sum(((d-m)/E[k])**2); w = 1/E[k]**2; print(f"  {tag}: "+", ".join(f"at {x:.0f} kpc table {b:.1f}, measured {y:.1f} +- {e:.1f}" for x, b, y, e in zip(R[k], m, d, E[k]))+f" | measured over table {np.sum(w*d*m)/np.sum(w*m*m):.2f} +- {1/math.sqrt(np.sum(w*m*m)):.2f}, chi2 {c:.1f} for {k.sum()}")
CHECKS = []
def setp(key, name, z, com, Mc, r1, r2, cut=True):
    """points of one bin in kpc and Msun/pc^2, with the cluster's own part (two ways of its middle)"""
    a = np.array(PT[key][name]); fR, fD = (1e3/h/(1+z), h*(1+z)**2) if com == "comoving" else (1e3/h, h) if com == "physical" else (1e3, 1.) if com == "kpc" else (1e3/(1+z), (1+z)**2)
    R, D, E = a[:, 0]*fR, a[:, 1]*fD, a[:, 2]*fD; k = R < (.5*(r1+r2) if cut else 1e9); R, D, E = R[k], D[k], E[k]; Mc = 10**Mc; H0 = host(Mc, c_macc(Mc, z), z, R, np.linspace(r1, r2, 12)); H1 = .75*H0+.25*host(Mc, c_macc(Mc, z), z, R, np.linspace(r1, r2, 12), 200.); return R, D, E, H0, H1
FAR = 300.; JF = {}
def points_pair(tag, survey, near, far, votes=True, shared=False):
    """near and far: (key, name, z, units, log10 cluster mass, R1, R2, star mass). The same formula as for A and B; the far curve is fitted to the far points inside 300 kpc (A's field points end at 294 kpc)"""
    more = far if isinstance(far, list) else [far]; far = more[-1]; Mf = far[7]; zf = far[2]; Rn, Dn, En, N0, N1 = setp(*near[:7]); P = []
    for b in more: q = setp(*b[:7]); kk = q[0] < FAR; P.append([q[0][kk]]+[z[kk]*(Mf/b[7])**.5 for z in q[1:]])
    Rf, Df, Ef, F0, F1 = [np.concatenate([p[i] for p in P]) for i in range(5)]; r1, r2, Ms = near[5:8]; q1, q2 = more[0][5], far[6]; hal = tuple((shan(m), c_macc(shan(m), z), z, "m") for m, z in ((Ms, near[2]), (Mf, zf)))
    def cv(H, fac=1.): x, L, b = fit_field(Rf, Df-H, Ef, zf, fac, Mf); c = lambda q: (ds_of(nfw(10**L, fac*c_macc(10**L, zf), zf)[0], q)+b/(np.pi*q**2)/1e6)*(Ms/Mf)**.5; return c, L, x, b
    c0, L0, x0, b0 = cv(.5*(F0+F1)); ca, cb = cv(F0)[0], cv(F1)[0]; cu, cd = cv(.5*(F0+F1), 1.5)[0], cv(.5*(F0+F1), 1/1.5)[0]; sa = 1/math.sqrt(np.sum((c0(Rf)*(Mf/Ms)**.5/Ef)**2)); res = {}
    for w in ("30", "100"):
        lo, hi = win(w, .5*(r1+r2)); k = (Rn >= lo) & (Rn < hi)
        if not k.any(): continue
        C = c0(Rn); f, s, k, ww = factor(Rn, Dn, En, .5*(N0+N1), C, lo, hi); dH = abs(factor(Rn, Dn, En, N0, ca(Rn), lo, hi)[0]-factor(Rn, Dn, En, N1, cb(Rn), lo, hi)[0])/2; dc = abs(factor(Rn, Dn, En, .5*(N0+N1), cu(Rn), lo, hi)[0]-factor(Rn, Dn, En, .5*(N0+N1), cd(Rn), lo, hi)[0])/2; s1 = math.sqrt(s*s+dH**2+dc**2+(f*sa)**2)
        mods = {kn: spread(kn, (Ms, Mf), (r1, r2), (q1, q2), lambda a, q: model(k, ww, C, Rn, a/q), hal=hal) for kn in KIND}; show(f"{tag}, window {w} ({lo:.0f} to {hi:.0f} kpc, {k.sum()} points; far halo {L0:.2f} and a point of {b0:.1e} Msun, chi2 {x0:.1f} for {len(Rf)} points, far level +-{100*sa:.0f} per cent)", f, s1, mods, "" if votes else "  (beside)")
        if votes:
            for kn, (m, c) in mods.items(): vote(survey, w, kn, f, s1, m, c, sa if shared else 0., VP)
        m0 = np.sum(ww*(Ms/(np.pi*Rn**2)/1e6*C)[k])/np.sum(ww*C[k]**2); mods["stars"] = (m0, 0.)
        if votes: vote(survey, w, "stars", f, s1, m0, 0., sa if shared else 0., VP)
        res[w] = (f, s1, mods)
    return res
def parts_points():
    print("\nP. AFTER THE FACT (see DEPARTURES.md): C, D and E once more, straight from the measured points, by the formula used for A and B")
    for kn in KIND+("stars",):
        for w in ("30", "100"): VP[kn][w].clear(); VP[kn][w]["HSC"] = list(VOTE[kn][w].get("HSC", []))
    rk = lambda a, z: a*1e3/h/(1+z); k = 1e3/h; c = lambda n, z, a, b, m: ("C", n, z, "comoving", 14.33-lg(h), rk(a, z), rk(b, z), 10**m/h); far = c("1.0-2.0", .26, 1., 2., 10.83)
    points_pair("C 0.1-0.25", "DECaLS", c("0.1-0.25", .33, .1, .25, 10.69), far, shared=True); points_pair("C 0.25-0.47", "DECaLS", c("0.25-0.47", .33, .25, .47, 10.71), far, shared=True)
    for n, z, a, b, m in (("0.47-0.7", .31, .47, .7, 10.77), ("0.7-0.8", .28, .7, .8, 10.79), ("0.8-1.0", .26, .8, 1., 10.81)): points_pair(f"C 0.1-0.25 over {n}", "", c("0.1-0.25", .33, .1, .25, 10.69), c(n, z, a, b, m), False); points_pair(f"C 0.25-0.47 over {n}", "", c("0.25-0.47", .33, .25, .47, 10.71), c(n, z, a, b, m), False)
    fars = [c("0.7-0.8", .28, .7, .8, 10.79), c("0.8-1.0", .26, .8, 1., 10.81), far]; JF["near"] = points_pair("C 0.1-0.25 over all three far bins, 0.7-2.0", "", c("0.1-0.25", .33, .1, .25, 10.69), fars, False); JF["mid"] = points_pair("C 0.25-0.47 over all three far bins, 0.7-2.0", "", c("0.25-0.47", .33, .25, .47, 10.71), fars, False)
    for t, m in (("heavy", (11.18, 11.18, 11.18)), ("light", (10.58, 10.59, 10.63))): fr = c(f"0.47-0.7 {t}", .32, .47, .7, m[2]); points_pair(f"C {t} 0.1-0.25 over 0.47-0.7", "", c(f"0.1-0.25 {t}", .34, .1, .25, m[0]), fr, False); points_pair(f"C {t} 0.25-0.47 over 0.47-0.7", "", c(f"0.25-0.47 {t}", .34, .25, .47, m[1]), fr, False)
    def both(n, z, a, b, m):
        """UNIONS: lengths as at the galaxy and lengths comoving; the mean, half the difference an error"""
        two = [points_pair(f"D {n}, {t}", "UNIONS", ("D", n+" cluster", z, u, 14.35-lg(h), a, b, 10**m), ("D", "0.6-0.9 cluster", .229, u, 14.35-lg(h), 860., 1230., 10**10.94), False) for u, t in (("kpc", "lengths as at the galaxy"), ("ckpc", "lengths comoving"))]; (fa, sa, ma), (fb, sb, mb) = two[0]["100"], two[1]["100"]; f, s = .5*(fa+fb), math.hypot(.5*(sa+sb), .5*(fa-fb)); mods = {k: (.5*(ma[k][0]+mb[k][0]), .5*(ma[k][1]+mb[k][1])) for k in ma}
        show(f"D {n}, mean of both readings, window 100 (60 to {min(200, .25*(a+b)):.0f} kpc)", f, s, {k: mods[k] for k in KIND}); return f, s, mods
    JF["near D"] = both("0.1-0.3", .348, 143., 430., 10.86); JF["mid D"] = both("0.3-0.6", .312, 430., 860., 10.92)
    for kn, (m, cc) in JF["near D"][2].items(): vote("UNIONS", "100", kn, *JF["near D"][:2], m, cc, 0., VP)
    lf = ("L", "0.6-0.9", .24, "physical", 14.23-lg(h), .6*k, .9*k, 10**10.78/h); JF["mid L"] = points_pair("E Li 0.3-0.6 over 0.6-0.9", "", ("L", "0.3-0.6", .29, "physical", 14.23-lg(h), .3*k, .6*k, 10**10.72/h), lf, False)["100"]
    JF["near L"] = points_pair("E Li 0.1-0.3 over 0.6-0.9", "CFHT", ("L", "0.1-0.3", .33, "physical", 14.23-lg(h), .1*k, .3*k, 10**10.68/h), lf)["100"]
    for m, a, b in ((10.73, 14.17, 14.29), (11.17, 14.20, 14.34)): points_pair(f"E Niemiec stars {10**m:.1e}", "CFHT", ("N", f"near {m}", .36, "comoving", a-lg(h), .1*k, .55*k, 10**m), ("N", f"far {m}", .36, "comoving", b-lg(h), .55*k, 1.*k, 10**m))
def parts_G(farB):
    """mass in a circle of 30 kpc round cluster members from strong lensing with star speeds. No vote, K3 misses"""
    print("\nG. Bergamini et al. 2019, tables 2 and 3, equation for M(R); star masses from light by Grillo et al. 2015 (log M* = 18.541 - 0.416 F160W, Salpeter stars, MACS J0416). Mass in a circle of 30 kpc; no vote because K3 misses")
    E = lambda z: np.sqrt(.3*(1+z)**3+.7)
    def dl(z): q = np.linspace(0, z, 2000); return 2.99792e5/70*np.trapz(1/E(q), q)*(1+z)
    CL = (("MACS J0416", .396, 17.02, 262.0, 9.4, 5.68, .75, .27, .66), ("MACS J1206", .439, 17.19, 272.6, 12.6, 4.10, .70, .28, .64), ("Abell S1063", .348, 16.18, 299.4, 14.2, 6.83, 1.5, .27, .66))
    allf = [conv(PT["A"][b+" field"]) for b in TAB["A"]]; Rf, Df, Ef = [np.concatenate([a[i] for a in allf]) for i in range(3)]; offs = {}
    for d in (0., .25):                                                       # field galaxies over the rule's own, window 30, star masses as given and 0.25 dex higher
        f, s, _, _ = factor(Rf, Df, Ef, 0*Df, np.interp(np.log(Rf), np.log(RG), lone(MSA*10**d)), *win("30", 1e9)); R, Dx, Ex, Hx, Mb, a = farB; f2, s2, _, _ = factor(R, Dx, Ex, Hx, np.interp(np.log(R), np.log(RG), lone(Mb*10**d)*ratio("way", Mb*10**d, a[5], a[6])), *win("30", 1e9)); offs[d] = {"3e10": (float(lg(f)), s/f/LN), "1e11": (float(lg(f2)), s2/f2/LN)}
    for g, Ms in (("3e10", 3e10), ("1e11", 1e11)):
        out = []
        for d in (.25, 0.):
            v = []
            for n, z, mr, sg, es, rc, er, al, be in CL:
                m = (18.541-lg(Ms)-d)/.416+5*lg(dl(z)/dl(.396)); k = dl(z)/(1+z)**2*1e3/206265; f = 10**(.4*(mr-m)); s0 = 1.5*(sg*f**al)**2; r = rc*k*f**be; M2 = lambda s0, r: math.pi*s0/G*(30+r-math.hypot(30, r)); v.append((M2(s0, r), M2(s0, r)*math.hypot(2*es/sg, (M2(s0, r*1.01)/M2(s0, r)-1)*100*er/rc), r))
            out.append(v)
        A = [np.mean([q[0] for q in v]) for v in out]; S = np.std([q[0] for q in out[0]]); l30 = RU[f"m30 {g}"]; w = []; md = {}
        for kn in ("way", "older"):
            z = [(w_proj(v["r"], 0, 300), v["m30"]-v["s30"]) for gg, o, dd, t, v in runs(kn) if gg == g]; md[kn] = sum(a*b for a, b in z)/sum(a for a, b in z)
        H = shan(Ms); c = c_macc(H, .4); z = []
        for gg, o, dd, t, v in runs("way"):
            if gg != g: continue
            rin = min([v["r"]]+([DEEP[o]] if DEEP[o] else [])); rt = tide(nfw(H, c, .4)[0], rin); T = nfw(H, c, .4, "m", rt)[0]; U30 = float(Qs(30.)[0]@np.diff(nfw(H, c, .4)[0](10**LB)))+Ms; z.append((w_proj(v["r"], 0, 300), float(Qs(30.)[0]@np.diff(T(10**LB)))+Ms, rt))
        md["ordinary"] = sum(a[0]*a[1] for a in z)/sum(a[0] for a in z); rt = np.median([a[2] for a in z])
        print(f"  stars {Ms:.0e}: measured {A[0]:.2e} Msun (three clusters {', '.join(f'{q[0]:.2e}' for q in out[0])}; cut radius {', '.join(f'{q[2]:.0f}' for q in out[0])} kpc), with Salpeter stars {A[1]:.2e} | the rule in the cluster {md['way']:.2e} (log measured/rule {lg(A[0]/md['way']):+.2f}, {lg(A[1]/md['way']):+.2f} with Salpeter stars), alone {l30:.2e} ({lg(A[0]/l30):+.2f}) | older rule {md['older']:.2e} ({lg(A[0]/md['older']):+.2f}) | ordinary halo of {H:.1e}, cut at {rt:.0f} kpc {md['ordinary']:.2e} ({lg(A[0]/md['ordinary']):+.2f})")
        print(f"    as a ratio, galaxies in the core over field galaxies, log10, the rule's lone galaxy as the yardstick in both (beside): "+"; ".join(f"star masses {n}: {lg(A[i]/l30)-offs[d][g][0]:+.2f} +- {math.hypot(S/A[0]/LN, offs[d][g][1], .1):.2f} (field galaxies {offs[d][g][0]:+.2f})" for i, d, n in ((0, 0., "after Chabrier"), (1, .25, "after Salpeter")))+f" | the rule {lg(md['way']/l30):+.2f}, older rule {lg(md['older']/l30):+.2f}, ordinary halo {lg(md['ordinary']/U30):+.2f}; error with 0.1 dex for star masses between two papers")
def told300():
    print("\nAt 300 kpc, no vote: DS(cluster)/DS(alone) for stars of 4.3e10 Msun, galaxies seen at 114 to 343 kpc and 343 to 571 kpc from the middle; and the cluster's own part against the galaxy's in A"); hal = (1.7e12/.7, c_macc(1.7e12/.7, ZA), ZA, "m")
    for r1, r2 in ((114, 343), (343, 571)):
        y = {k: ratio(k, MSA, r1, r2, hal=hal) for k in KIND}; Mc = 10**14.32/h; H = host(Mc, c_macc(Mc, ZA), ZA, np.array([100., 300.]), np.linspace(r1, r2, 12)); print(f"  {r1} to {r2} kpc:", "; ".join(f"{NAME[k]} "+" ".join(f"{float(at(v, x)):.2f}" for x in (20, 30, 50, 100, 150, 200, 300)) for k, v in y.items()), f"(at 20 30 50 100 150 200 300 kpc); cluster's own DS at 100 and 300 kpc {H[0]:+.1f} {H[1]:+.1f}, lone galaxy's {float(at(lone(MSA), 100)):.1f} {float(at(lone(MSA), 300)):.1f} Msun/pc^2")
def by_place(rows, JF):
    print("\nBY PLACE (after the fact, beside), window 100: galaxies close to the middle and at middle distance. HSC over field; DECaLS over its three far bins together; UNIONS and Li et al. (CFHT) over their far bin")
    for n, a, tx in (("near", "A 0.1-0.3 window 100", "close to the middle (114 to 343, 107 to 269, 143 to 430, 143 to 429 kpc)"), ("mid", "A 0.3-0.5 window 100", "middle distance (343 to 571, 269 to 505, 430 to 860, 429 to 857 kpc)")):
        r = next(q for q in rows if q[0].startswith(a)); L = [(r[1], r[2], r[3]), JF[n]["100"], JF[n+" D"], JF[n+" L"]]; u = np.array([1/z[1]**2 for z in L]); F = np.sum(u*[z[0] for z in L])/u.sum(); S = u.sum()**-.5; x2 = np.sum(u*(np.array([z[0] for z in L])-F)**2); s = f"  {tx}: "+", ".join(f"{q} {z[0]:.2f} +- {z[1]:.2f}" for q, z in zip(("HSC", "DECaLS", "UNIONS", "CFHT"), L))+f"; mean {F:.2f} +- {S:.2f} (chi2 {x2:.1f} for 3)"
        for k in KIND: m = np.sum(u*[z[2][k][0] for z in L])/u.sum(); cc = np.sum(u*[z[2][k][1] for z in L])/u.sum(); s += f" | {NAME[k]} {m:.2f} +- {m*LN*cc:.2f}, {(F-m)/math.hypot(S, m*LN*cc):+.1f} errors"
        print(s)
def inside():
    print("\nONLY THE GALAXIES THAT THE RUNS COVER (stars 4.3e10 Msun): the factors above have a share of galaxies in them that are counted as lone, because they are far outside or not in the cluster"); hal = (1.7e12/h, c_macc(1.7e12/h, ZA), ZA, "m")
    for r1, r2 in ((114, 343), (343, 571)): y = {k: ratio(k, MSA, r1, r2, 0., None, False, hal) for k in KIND}; print(f"  {r1} to {r2} kpc: share counted as lone {1-(1-share_out(r1, r2))*.85:.2f}; factor at 30 and 100 kpc without them: "+"; ".join(f"{NAME[k]} {float(at(v, 30.)):.2f} {float(at(v, 100.)):.2f}" for k, v in y.items()))
PICK = [("A 0.1-0.3", "Kumar 2022, HSC", "4e10", "114 to 343, over field"), ("A 0.3-0.5", "Kumar 2022, HSC", "4e10", "343 to 571, over field"), ("A 0.5-0.7", "Kumar 2022, HSC", "4e10", "571 to 800, over field (no vote)"), ("A 0.7-0.9", "Kumar 2022, HSC", "4e10", "800 to 1029, over field (no vote)"),
        ("B light 9.2-9.8", "Kumar 2024, HSC", "2e10", "114 to 400, over 400 to 686"), ("B light 9.8-10.1", "Kumar 2024, HSC", "4e10", "114 to 400, over 400 to 686"), ("B light 10.1-11.0", "Kumar 2024, HSC", "1.5e11", "114 to 400, over 400 to 686"),
        ("C 0.1-0.25,", "Wang 2024, DECaLS", "7e10", "107 to 269, over 1134 to 2268"), ("C 0.25-0.47,", "Wang 2024, DECaLS", "7e10", "269 to 505, over 1134 to 2268"), ("D 0.1-0.3, mean", "UNIONS 2026", "7e10", "143 to 430, over 860 to 1230"), ("E Li 0.1-0.3 over 0.6-0.9,", "Li 2016, CFHT", "7e10", "143 to 429, over 857 to 1286"), ("E Niemiec stars 5.4e+10,", "Niemiec 2017, CFHT", "5e10", "143 to 786, over 786 to 1429"), ("E Niemiec stars 1.5e+11,", "Niemiec 2017, CFHT", "1.5e11", "143 to 786, over 786 to 1429")]
LET = [("C 0.1-0.25 (", "Wang 2024, DECaLS", "7e10", "107 to 269, over 1134 to 2268"), ("C 0.25-0.47 (", "Wang 2024, DECaLS", "7e10", "269 to 505, over 1134 to 2268"), ("D 0.1-0.3 Mpc/h", "UNIONS 2026", "7e10", "143 to 430, over 860 to 1230"), ("E Li 0.1-0.3 over 0.6-0.9 Mpc/h", "Li 2016, CFHT", "7e10", "143 to 429, over 857 to 1286"), ("E Niemiec stars 5.4e+10", "Niemiec 2017, CFHT", "5e10", "143 to 786, over 786 to 1429"), ("E Niemiec stars 1.5e+11", "Niemiec 2017, CFHT", "1.5e11", "143 to 786, over 786 to 1429")]
def table(rows):
    """the table of RESULT.md, ready to paste. Errors apart: (measured less model) over all errors in squares, straight, not in logs"""
    print("\nTABLE\n| paper | stars, Msun | galaxies at, kpc from the middle | R, kpc | measured | the rule | older rule | ordinary halo | errors apart: rule, older, ordinary |\n|---|---|---|---|---|---|---|---|---|")
    def line(p, r, w): f, s, m = r; print(f"| {p[1]} | {p[2]} | {p[3]} | {w} | {f:.2f} +- {s:.2f} | "+" | ".join(f"{m[k][0]:.2f} +- {m[k][0]*LN*m[k][1]:.2f}" for k in KIND)+" | "+", ".join(f"{(f-m[k][0])/math.hypot(s, m[k][0]*LN*m[k][1]):+.1f}" for k in KIND)+" |")
    for w in ("30", "100"):
        for p in PICK:
            r = [q for q in rows if q[0].startswith(p[0]) and f"window {w}" in q[0]]
            if r: line(p, r[0][1:], r[0][0].split("(")[1].split(" kpc")[0])
    print("\nTABLE 2, out of the papers' tables of fitted masses (the letter of the frozen page), DS at 100 kpc; here errors apart is q over e, in logs, as frozen\n| paper | stars, Msun | galaxies at, kpc from the middle | R, kpc | measured | the rule | older rule | ordinary halo | errors apart: rule, older, ordinary |\n|---|---|---|---|---|---|---|---|---|")
    for p in LET: f, s, m, qe = next(v for k, v in T2.items() if k.startswith(p[0])); print(f"| {p[1]} | {p[2]} | {p[3]} | 100 | {f:.2f} +- {s:.2f} | "+" | ".join(f"{m[k][0]:.2f} +- {m[k][0]*LN*m[k][1]:.2f}" for k in KIND)+" | "+", ".join(f"{qe[k]:+.1f}" for k in KIND)+" |")
def words(VOTE, title, quiet=False, logs=False):
    if not quiet: print(f"\nWORDS, {title}. q = log10 measured less model, by survey and window (mean of measured/model; in brackets the mean of the logs)")
    out = {}
    for k in KIND+("stars",):
        W = {}
        for w in ("30", "100"):
            D = {n: comb(L) for n, L in VOTE[k][w].items() if L}
            if logs: D = {n: meanlog(VOTE[k][w][n]) for n in D}
            W[w] = final(D)
            if not quiet: a = together(D); print(f"  {NAME[k]:13s} window {w:3s}: "+", ".join(f"{n} {q:+.3f} +- {e:.3f} ({l:+.2f}) {word(q, e)}" for n, (q, e, l, c) in D.items())+f" -> {W[w]} | all surveys together {a[0]:+.2f} +- {a[1]:.2f}")
        out[k] = W
    for k in KIND:
        a = list(out[k].values()); r = next((v for v in a if v.startswith("TAKES")), None) or next((v for v in a if v.startswith("CANNOT")), "AGREES"); out[k]["both"] = r
        if not quiet: print(f"  {NAME[k]}: both windows together: {r}")
    return out
def factors(VOTE, title):
    """the measured factors themselves, and the models' with the same weights"""
    print(f"\nFACTORS, {title}: galaxies in clusters over lone ones (A), or near the middle over far from it (B to E), mean by the errors")
    for w in ("30", "100"):
        M = []
        for n in VOTE["way"][w]:
            f, s, _, _, r = [np.array([z[i] for z in VOTE["way"][w][n]], float) for i in range(5)]; u = 1/s**2; F = np.sum(u*f)/u.sum(); S = math.sqrt(np.sum(u**2*np.maximum(s**2-(f*r)**2, 0))+np.sum(u*np.abs(f)*r)**2)/u.sum(); mo = {k: (np.sum(u*[z[2] for z in VOTE[k][w][n]])/u.sum(), LN*np.sum(u*[z[2]*z[3] for z in VOTE[k][w][n]])/u.sum()) for k in KIND}; M.append((n, F, S, mo))
        v = np.array([1/m[2]**2 for m in M]); F = np.sum(v*[m[1] for m in M])/v.sum(); S = v.sum()**-.5; M.append(("all", F, S, {k: tuple(np.sum(v*[m[3][k][i] for m in M])/v.sum() for i in (0, 1)) for k in KIND}))
        for n, F, S, mo in M: print(f"  window {w:3s} {n:7s}: measured {F:.2f} +- {S:.2f}; "+"; ".join(f"{NAME[k]} {mo[k][0]:.2f} +- {mo[k][1]:.2f}" for k in KIND)+(f" | no loss at all is {(1-F)/S:.1f} errors off; a mean factor below {F-2*S:.2f} would be refused" if n == "all" else ""))
def what_if(fld):
    """how far the words hang on single choices"""
    import contextlib, io
    global TMIN, FAR
    print("\nWHAT IF (after the fact)")
    def say(t, V, logs=False): o = words(V, "", True, logs); print(f"  {t}: "+"; ".join(f"{NAME[k]} {' / '.join(o[k][w] for w in ('30', '100'))}, together {o[k]['both']}" for k in KIND))
    sub = lambda V, f: {k: {w: {n: f(n, w, list(L)) for n, L in V[k][w].items()} for w in V[k]} for k in V}
    say("letter, mean of the logs in place of the mean of the ratios (departure 1)", VOTE, True); print("    CFHT then, rule / older rule / ordinary halo: "+" / ".join("%+.2f +- %.2f" % meanlog(VOTE[k]["100"]["CFHT"])[:2] for k in KIND)); say("points, mean of the logs", VP, True)
    V = json.loads(json.dumps(VOTE)); W = {k: {w: {} for w in ("30", "100")} for k in KIND+("stars",)}
    with contextlib.redirect_stdout(io.StringIO()): fl, sl = table_pair(*LI[0], V=W)
    for k in KIND: V[k]["100"]["CFHT"] = W[k]["100"]["CFHT"]+V[k]["100"]["CFHT"][1:]
    say("letter, with the last row of Li et al.'s table for its far bin (the authors left out the far bin's innermost point, 0.074 Mpc/h, as an outlier, and give a second fit with it)", V); print(f"    Li then {fl:.2f} +- {sl:.2f}; CFHT, rule / older rule / ordinary halo: "+" / ".join("%+.3f +- %.3f" % comb(V[k]["100"]["CFHT"])[:2] for k in KIND))
    say("letter, without the one bin of Li et al.", sub(VOTE, lambda n, w, L: L[1:] if n == "CFHT" else L)); say("letter, HSC year 1 alone for HSC", sub(VOTE, lambda n, w, L: L[:2] if n == "HSC" else L)); say("letter, HSC year 3 alone for HSC", sub(VOTE, lambda n, w, L: L[2:] if n == "HSC" else L))
    say("points, HSC year 1 alone for HSC", sub(VP, lambda n, w, L: L[:2] if n == "HSC" else L)); say("points, HSC year 3 alone for HSC", sub(VP, lambda n, w, L: L[2:] if n == "HSC" else L))
    keep = json.loads(json.dumps([VOTE, VP])); V30 = json.loads(json.dumps(VOTE))
    with contextlib.redirect_stdout(io.StringIO()):
        for a in C30: table_pair(*a, R=30., shared=True, V=V30)
    say("letter, with DECaLS at 30 kpc too, out of its table", V30)
    sav = PT["L"]["0.6-0.9"]; PT["L"]["0.6-0.9"] = sav[1:]; s0 = io.StringIO()
    with contextlib.redirect_stdout(s0): parts_points()
    words(VP, "POINTS, the far bin of Li et al. without its innermost point, as its authors do"); print("\n".join(z for z in s0.getvalue().split("\n") if z.startswith("  E Li"))); PT["L"]["0.6-0.9"] = sav
    for tm, far, tx in ((1, 1e9, "far curve from all far points inside half the distance to the middle (first choice)"), (3, 300., "only galaxies that fell in 3 to 5 billion years ago")):
        TMIN, FAR = tm, far
        for V in (VOTE, VP):
            for k in V:
                for w in V[k]: V[k][w].clear()
        n0 = len(ROWS)
        with contextlib.redirect_stdout(io.StringIO()): parts_A(); parts_B(fld); parts_points()
        words(VP, "POINTS, "+tx)
        if tm > 1: by_place(ROWS[n0:], dict(JF))
        TMIN, FAR = 1, 300.
    for V, K in zip((VOTE, VP), keep):
        for k in V:
            for w in V[k]: V[k][w].clear(); V[k][w].update(K[k][w])
def absolute():
    """K3 once more in the other surveys: galaxies far from the middle against the rule's own galaxy there, not as a ratio"""
    print("\nNOT AS A RATIO (beside): measured DS of the far bins over the rule's own galaxy there (lone galaxy times the rule's factor), by the star masses of each paper")
    rk = lambda a, z: a*1e3/h/(1+z); k = 1e3/h; L = [(f"B far {b}", ("B", f"far {b} cluster", ZA, "comoving", c[1]-lg(h), .35*KP, .6*KP), .5*(10**c[2]+10**c[3])/h) for b, c in TAB["B"].items()]
    L += [(f"C {n}", ("C", n, z, "comoving", 14.33-lg(h), rk(a, z), rk(b, z)), 10**m/h) for n, z, a, b, m in (("0.7-0.8", .28, .7, .8, 10.79), ("0.8-1.0", .26, .8, 1., 10.81), ("1.0-2.0", .26, 1., 2., 10.83))]+[("D 0.6-0.9", ("D", "0.6-0.9 cluster", .229, "kpc", 14.35-lg(h), 860., 1230.), 10**10.94), ("E Li 0.6-0.9", ("L", "0.6-0.9", .24, "physical", 14.23-lg(h), .6*k, .9*k), 10**10.78/h)]
    L += [(f"E Niemiec far {m}", ("N", f"far {m}", .36, "comoving", 14.31-lg(h), .55*k, k), 10**m) for m in (10.73, 11.17)]; tot = {"30": [], "100": []}
    for tag, a, Ms in L:
        R, D, E, H0, H1 = setp(*a); own = np.interp(np.log(R), np.log(RG), lone(Ms)*ratio("way", Ms, a[5], a[6])); s = f"  {tag}, stars {Ms:.1e}:"
        if tag == "B far 10.1-11.0": keep = (R, D, E, .5*(H0+H1), Ms, a)
        for w in ("30", "100"):
            lo, hi = win(w, .5*(a[5]+a[6]))
            if ((R >= lo) & (R < hi)).any(): f, e, _, _ = factor(R, D, E, .5*(H0+H1), own, lo, hi); tot[w].append((f, e)); s += f" window {w} {f:.2f} +- {e:.2f};"
        print(s)
    for w, v in tot.items(): u = np.array([1/e**2 for f, e in v]); print(f"  all, window {w}: {np.sum(u*[f for f, e in v])/u.sum():.2f} +- {u.sum()**-.5:.2f}")
    return keep
def settle():
    print("\nWHAT WOULD SETTLE IT: DS over the lone galaxy at 30, 50, 100, 150 kpc for galaxies sorted by orbit and time since the fall, the rule / the older rule / ordinary halo of 2.4e12 Msun cut at the tide")
    hal = (1.7e12/h, c_macc(1.7e12/h, ZA), ZA, "m"); X = (30., 50., 100., 150.); old = {}
    for o, r0 in (("round500", 470.), ("o1000_150", 150.)):
        for ts, n in (((1,), "1 billion years"), ((3, 4, 5), "3 to 5 billion years")):
            y = {k: np.mean([(np.array(v["ds"])-np.array(v["smooth"]))/LONE[g] for g, oo, d, t, v in runs(k) if oo == o and t in ts], axis=0) for k in ("way", "older")}; old[o, ts[0]] = [float(at(y[k], 100.)) for k in ("way", "older")]; z, rt = ordinary(*hal, MSA, 0, r0); print(f"  {o}, {n} after the fall: "+" / ".join(" ".join(f"{float(at(q, x)):.2f}" for x in X) for q in (y["way"], y["older"], z))+f" (cut at {rt:.0f} kpc)")
    print("  old members over new ones at 100 kpc, no field galaxies and no star mass needed: "+"; ".join(f"{o}: the rule {old[o, 3][0]/old[o, 1][0]:.2f}, older rule {old[o, 3][1]/old[o, 1][1]:.2f}, a cut at the tide that came with the first passage 1.00" for o in DEEP)+". Simulated ordinary halos lose about half of their mass in 5 billion years (EAGLE, Sifon and Han 2024)")
    F = {w: {k: float(np.sum([z[2]/z[1]**2 for L in VP[k][w].values() for z in L])/np.sum([1/z[1]**2 for L in VP[k][w].values() for z in L])) for k in KIND} for w in ("30", "100")}; print("  the plain mean over all members, ordinary halo over the rule: "+"; ".join(f"window {w}: {lg(F[w]['ordinary']/F[w]['way']):+.3f} dex, so an error of {lg(F[w]['ordinary']/F[w]['way'])/3:.3f} dex would be needed for 3 errors" for w in F))
def main():
    print(f"SLC1. Alt, set P, runs of the rule: {dict(way='_way, as on the frozen page', feet='_feet, repaired', lbl3='_way with its masses on spheres scaled to those of the second program (LBL3), a scaling, no vote')[RUNS]}. Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
    print("Measured and model numbers are factors: galaxy in a cluster over galaxy alone (A), or near the middle over far from it (B to E). q = log10(measured) - log10(model), e = all errors in squares; can tell if e <= 0.3; agrees if |q| <= 2e. TOO MUCH: the model takes too much away. Window 30: 12 to 60 kpc; 100: 60 to 200 kpc, not beyond half the distance to the middle")
    k2(); fld, k3 = parts_A(); parts_B(fld); parts_tables(); words(VOTE, "BY THE LETTER OF THE FROZEN PAGE"); check_tables(); parts_points(); words(VP, "ALL FROM MEASURED POINTS, after the fact"); factors(VP, "all from measured points"); rows = list(ROWS); jf = dict(JF); what_if(fld); farB = absolute(); parts_G(farB); told300(); inside(); by_place(rows, jf); settle(); table(rows)
    print("\nInformation only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
if __name__ == "__main__": main()
