"""OFC1, blind second program, from FROZEN_CRITERIA.md alone.
Law: G M_source/r^2 = g^2/(a0+g).  Clock: 4 pi G rho_c = mu^2 psi, psi(s) = int_s^R g.
Then G M_c(r) = mu^2 I(r;R), I = int_0^r psi s^2 ds = (r^3/3) V(R) - J(r), with V(s) = int_0^s g, J = int_0^r s^2 V ds.
Any function: dP = -rho g dr with P = P(rho) gives g/|d ln rho/dr| = dP/drho = c2(rho), one function for all."""
import os, sys, json, csv
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
np.seterr(all="ignore")   # this machine's matrix library raises false flags; results are checked to be finite below
from astropy.io import fits
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "..", "..", "real_research", "data")
SAB = "--sabotage" in sys.argv; CHECKS = "--checks" in sys.argv
OUT = os.path.join(HERE, "ofc1_blind" + ("_SABOTAGE" if SAB else "_CHECKS" if CHECKS else ""))
# units from SI
Gsi, Msun, Mpc = 6.6743e-11, 1.98841e30, 3.0856776e22
G = Gsi*Msun/Mpc/1e6                 # Mpc (km/s)^2 / Msun
AU = Mpc/1e6                         # (km/s)^2/Mpc per m/s^2
FOOT = {"canonical": 9.3603e-11*AU, "alt": 1.1312e-10*AU}
ND = 1000
LG = np.linspace(np.log(0.030), np.log(3.6), 480); RG = np.exp(LG)
lines = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); lines.append(s)

def lint(r, m):      # log-log interpolation with end slopes
    x, y = np.log(r), np.log(m)
    out = np.interp(LG, x, y)
    k = max(1, len(x)//15)
    s1 = (y[-1]-y[-1-k])/(x[-1]-x[-1-k]); s0 = (y[k]-y[0])/(x[k]-x[0])
    out = np.where(LG > x[-1], y[-1]+s1*(LG-x[-1]), out)
    return np.where(LG < x[0], y[0]+s0*(LG-x[0]), out)

R5 = json.load(open(os.path.join(DATA, "xcop", "xcop_r500_ettori2019.json")))
NAMES = ["A85","A644","A1644","A1795","A2029","A2142","A2255","A2319","A3158","A3266","RXC1825","ZW1215"]
def load():
    C = {}
    for n in NAMES:
        d = os.path.join(DATA, "xcop", n, n)
        h = fits.getdata(d+"_hydro_mass.fits", 1); f = fits.getdata(d+"_fgas_profile.fits", 1)
        q = R5[n]; r = np.array(h["RADIUS"], float)/1e3
        c = dict(R500=q["R500"], R200=q["R200"], M500=q["M500"]*1e14, M200=q["M200"]*1e14)
        for k in ("FORW", "NFW"):
            m = np.array(h["M_"+k], float); e = np.array(h["EM_"+k], float)
            y = lint(r, m); y = np.where(RG > r[-1], np.log(m[-1])+LG-np.log(r[-1]), y)
            c[k] = y; c["e"+k] = np.interp(LG, np.log(r), np.abs(e/m))
        rg = np.array(f["RADIUS"], float)*q["R500"]; mg = np.array(f["MGAS"], float)
        c["gas"] = lint(rg, mg)
        c["egas"] = np.interp(LG, np.log(rg), np.abs(np.array(f["MGAS_HI"], float)-np.array(f["MGAS_LO"], float))/2/mg)
        p = d+"_mstar.fits"; c["meas"] = os.path.exists(p)
        if c["meas"]:
            s = fits.getdata(p, 2); c["star"] = lint(np.array(s["RADIUS"], float)/1e3, np.array(s["MSTAR"], float))
        C[n] = c
    top = np.max([C[n]["star"] for n in NAMES if C[n]["meas"]], axis=0)
    for n in NAMES:
        if not C[n]["meas"]: C[n]["star"] = top
    return C

K = np.exp(-0.5*(LG[:, None]-LG[None, :])**2)
w, v = np.linalg.eigh(K); keep = w > 1e-8*w.max(); ROOT = v[:, keep]*np.sqrt(w[keep])
def gp(rng, n): return rng.standard_normal((n, ROOT.shape[1]))@ROOT.T
def draws(c, rng, key="FORW", nd=ND):
    """row 0 is the data themselves"""
    a, b = gp(rng, nd), gp(rng, nd); s = rng.standard_normal((nd, 1))*0.3
    z = lambda y, d: np.vstack([y, y+d])
    return z(c[key], c["e"+key]*a), z(c["gas"], c["egas"]*b), z(c["star"], s*np.ones_like(LG))

def cum(f, first):   # integral along r on the log grid, starting value given at 30 kpc
    h = f*RG; d = LG[1]-LG[0]
    # fourth-order-corrected trapezium
    t = np.gradient(h, d, axis=-1)
    inc = d*(h[..., 1:]+h[..., :-1])/2 - d*d*(t[..., 1:]-t[..., :-1])/12
    return np.concatenate([first, first+np.cumsum(inc, axis=-1)], axis=-1)
def fields(lm, lg, ls, a0):
    assert np.isfinite(lm).all() and np.isfinite(lg).all() and np.isfinite(ls).all()
    g = G*np.exp(lm)/RG**2
    src = RG**2*g*g/(G*(a0+g)); cold = src-np.exp(lg)-np.exp(ls)
    bad = cold <= 0.01*src; cold = np.where(bad, 0.01*src, cold)
    r0 = RG[0]; g0 = g[..., :1]
    V = cum(g, g0*r0); J = cum(RG**2*V, g0*r0**4/4)
    return g, src, cold, bad, V, J
def at(y, r): # interpolation in ln r along last axis (y smooth)
    x = (np.log(r)-LG[0])/(LG[1]-LG[0]); i = min(int(x), len(LG)-2); t = x-i
    return y[..., i]*(1-t)+y[..., i+1]*t
def Dfun(F, a0, rc, Rmax, Rmin=0.3):
    g, src, cold, bad, V, J = F
    lc = at(np.log(cold), rc); Jc = at(J, rc)
    k = (RG >= Rmin*0.9999) & (RG <= Rmax*1.0001)
    Ic = rc**3/3*V[..., k]-Jc[..., None]; IR = RG[k]**3/3*V[..., k]-J[..., k]
    D = lc[..., None]-np.log(Ic)-np.log(cold[..., k])+np.log(IR)
    return D, RG[k], np.sqrt(G*cold[..., k]/IR)
def lower(lm, rc):
    t = np.clip((LG-np.log(rc))/np.log(3), 0, 1); return lm+np.log(0.8+0.2*t)

def p1(C, a0, seed=1, rc=0.1, key="FORW", star2=False, low=False, only=None, rf=1.0, common=0.2, edge500=False):
    res = {}
    for i, n in enumerate(NAMES):
        if only and n not in only: continue
        c = C[n]; lm, lg, ls = draws(c, np.random.default_rng([seed, i]), key)
        if star2: ls = ls+np.log(2)
        if low: lm = lower(lm, rc)
        F = fields(lm, lg, ls, a0); D, R, mu = Dfun(F, a0, rc, c["R200"]*rf, c["R500"] if edge500 else 0.3)
        m = np.maximum(D, 0).min(-1); j = np.argmin(np.maximum(D[0], 0))
        res[n] = dict(D=m[0], e=m[1:].std(), R=R[j], mu=mu[0, j], lo=D[0].min(), hi=D[0].max(),
                      floor=int(at(F[3].astype(float), rc)[1:].astype(bool).sum()), coldcore=float(at(F[2], rc)[0]))
    d = np.array([x["D"] for x in res.values()]); e = np.array([x["e"] for x in res.values()]); N = len(d)
    em = np.hypot(max(np.sqrt((e**2).sum())/N, d.std(ddof=1)/np.sqrt(N)), common)
    n2 = int((d > 2*np.hypot(e, common)).sum()); n2o = int((d > 2*e).sum()); s = d.mean()/em
    need = int(np.ceil(0.75*N))
    word = "SHUT" if s >= 5 and n2 >= need else "WINDOW" if s < 3 else "CANNOT TELL"
    return dict(mean=d.mean(), err=em, sig=s, n2=n2, n2own=n2o, N=N, word=word, cl=res)

def c2(lm, lg, ls, a0, rho, order=4):
    """ln of g/|d ln rho_c/dr| at cold density rho; nan when no answer. Also the radius."""
    k = RG <= 1.5; x = LG[k]-np.log(0.2); X = np.vander(x, order+1); pin = np.linalg.pinv(X)
    g = G*np.exp(lm)/RG**2; src = np.log(RG**2*g*g/(G*(a0+g)))
    def dens(y):
        co = y[..., k]@pin.T; f = co@X.T
        dX = np.vander(x, order+1)[:, 1:]*np.arange(order, 0, -1); s = co[..., :-1]@dX.T
        ddX = np.vander(x, order+1)[:, 2:]*(np.arange(order, 1, -1)*np.arange(order-1, 0, -1)); t = co[..., :-2]@ddX.T
        r = np.exp(f)*s/(4*np.pi*RG[k]**3); return r, np.exp(f)*(s*s+t-3*s)/(4*np.pi*RG[k]**3)
    assert np.isfinite(pin).all() and np.isfinite(src).all() and np.isfinite(lg).all() and np.isfinite(ls).all()
    a, da = dens(src); b, db = dens(lg); s, ds = dens(ls)
    q, dq = a-b-s, da-db-ds
    out = np.full(q.shape[0], np.nan); rad = out.copy(); lr = LG[k]; gl = np.log(g[:, k])
    for i in range(q.shape[0]):
        j = np.where((q[i, :-1] >= rho) & (q[i, 1:] < rho))[0]
        if not len(j): continue
        j = j[-1]; t = (q[i, j]-rho)/(q[i, j]-q[i, j+1])
        sl = (dq[i, j]*(1-t)+dq[i, j+1]*t)/rho
        if sl >= 0: continue
        L = lr[j]+t*(lr[1]-lr[0]); out[i] = gl[i, j]*(1-t)+gl[i, j+1]*t+L-np.log(-sl); rad[i] = np.exp(L)
    return out, rad
def beta(x, y, w=None):
    w = np.ones_like(x) if w is None else w
    xm = (w*x).sum()/w.sum(); return (w*(x-xm)*y).sum(-1)/(w*(x-xm)**2).sum()
def p2(C, a0, rho=1e15, seed=2, key="FORW", star2=False, low=False, only=None, order=4, mass="M500", weight=False, nd=ND):
    v = []; x = []; dr = []; rr = []; nm = []; ok = []
    for i, n in enumerate(NAMES):
        if only and n not in only: continue
        c = C[n]; lm, lg, ls = draws(c, np.random.default_rng([seed, i]), key, nd)
        if star2: ls = ls+np.log(2)
        if low: lm = lower(lm, 0.1)
        y, r = c2(lm, lg, ls, a0, rho, order); good = np.isfinite(y[1:])
        if not np.isfinite(y[0]) or good.sum() < nd/2: continue
        e = y[1:][good]; v.append(y[0]); x.append(np.log(c[mass])); dr.append(e-np.median(e)); rr.append(r[0]); nm.append(n); ok.append(int(good.sum()))
    v, x = np.array(v), np.array(x); N = len(v)
    if N < 4: return dict(beta=np.nan, err=np.nan, sig=np.nan, N=N, word="CANNOT TELL", cl={})
    sd = np.array([e.std() for e in dr]); W = 1/sd**2 if weight else None
    rng = np.random.default_rng([seed, 99]); fake = np.array([[rng.choice(e) for e in dr] for _ in range(1000)])
    b = beta(x, v, W); err = beta(x, fake, W).std()
    res = v-v.mean()-b*(x-x.mean()); es = np.sqrt((res**2).sum()/(N-2)/((x-x.mean())**2).sum())
    s = abs(b)/err; word = "SHUT" if s >= 5 else "WINDOW" if s < 3 else "CANNOT TELL"
    return dict(beta=b, err=err, sig=s, errscatter=es, N=N, word=word,
                cl={n: dict(c2=float(np.exp(a)), e=float(d), r=float(q), ok=o) for n, a, d, q, o in zip(nm, v, sd, rr, ok)})

# ---------- planted clusters
def lawg(gn, a0): return gn/2+np.sqrt(gn*gn/4+gn*a0)
def standing(c, a0, mu, psi0):
    """returns ln M_dyn on grid and the edge"""
    fb = lambda r: np.exp(np.interp(np.log(r), LG, np.logaddexp(c["gas"], c["star"]))) if r > RG[0] else np.exp(np.logaddexp(c["gas"], c["star"])[0])*(r/RG[0])**2
    def rhs(r, y):
        gn = G*(y[1]+fb(r))/r**2
        return [-lawg(gn, a0), mu*mu*y[0]*r*r/G if y[0] > 0 else 0.]
    ev = lambda r, y: y[0]; ev.terminal = True; ev.direction = -1
    r0 = 1e-4; s = solve_ivp(rhs, (r0, 8), [psi0, mu**2*psi0*r0**3/3/G], events=ev, dense_output=True, rtol=1e-9, atol=[1e-3, 1], max_step=0.02)
    Re = s.t[-1]; Mc = np.array([s.sol(min(r, Re))[1] for r in RG]); Mb = np.exp(np.logaddexp(c["gas"], c["star"]))
    return np.log(lawg(G*(Mc+Mb)/RG**2, a0)*RG**2/G), Re
def standing_edge(c, a0, mu, R):
    f = lambda q: standing(c, a0, mu, np.exp(q))[1]-R
    qs = np.linspace(np.log(3e5), np.log(1e8), 14); v = [f(q) for q in qs]
    for i in range(13):
        if v[i]*v[i+1] < 0:
            q = brentq(f, qs[i], qs[i+1], xtol=1e-4); return standing(c, a0, mu, np.exp(q))
    i = int(np.argmin(np.abs(v))); return standing(c, a0, mu, np.exp(qs[i]))
RHOC = 1.36e11*1.06   # Msun/Mpc^3 near z = 0.06
def nfw(M200, conc, RD=RHOC):
    R200 = (M200/(800*np.pi/3*RD))**(1/3); m = lambda x: np.log(1+x)-x/(1+x)
    return M200*m(RG/R200*conc)/m(conc), R200
def plant(c, M, a0): # cold mass M plus real gas and stars -> measured mass
    return np.log(lawg(G*(M+np.exp(c["gas"])+np.exp(c["star"]))/RG**2, a0)*RG**2/G)
def Mover(lm):
    y = np.exp(lm)/(4*np.pi/3*RG**3); r = np.exp(np.interp(-np.log(500*RHOC), -np.log(y), LG)); return 500*RHOC*4*np.pi/3*r**3
def polyt(c, a0, A, gam, rho0):
    lb = np.logaddexp(c["gas"], c["star"]); b0 = np.exp(lb[0])
    fb = lambda r: np.exp(np.interp(np.log(r), LG, lb)) if r > RG[0] else b0*(r/RG[0])**2
    def rhs(L, y):
        r = np.exp(L); rho = np.exp(y[0]); return [-lawg(G*(y[1]+fb(r))/r**2, a0)*r/(A*(rho/1e15)**gam), 4*np.pi*rho*r**3]
    ev = lambda L, y: y[0]-np.log(1e9); ev.terminal = True      # edge: density a millionth of the one used
    s = solve_ivp(rhs, (np.log(1e-3), LG[-1]+1e-9), [np.log(rho0), 4*np.pi/3*rho0*1e-9], t_eval=LG, events=ev, method="LSODA", rtol=1e-8, atol=[1e-8, 1])
    m = s.y[1]; return np.concatenate([m, np.full(len(LG)-len(m), m[-1])])   # past the edge of the halo: constant mass
def checks(C):
    ok = True; rep = {}
    P("Units: G = %.5e Mpc (km/s)^2/Msun; 1e-10 m/s^2 = %.4e (km/s)^2/Mpc" % (G, 1e-10*AU))
    for f, a0 in FOOT.items():
        P("== checks,", f)
        for n in ("A1795", "A2142", "A3158"):
            for q in (1e6, 4e6, 1.2e7):
                lm, Re = standing(C[n], a0, 3.2, q)
                F = fields(lm[None], C[n]["gas"][None], C[n]["star"][None], a0)
                if not 0.3 < Re < 3.4: P("(a)", n, "psi0 %.1e edge %.2f outside range, skipped" % (q, Re)); continue
                D, R, mu = Dfun(F, a0, 0.1, 3.5); De = np.interp(Re, R, D[0]); m = np.maximum(D[0], 0).min()
                good = abs(De) < 0.02 and m < 0.02; ok &= good
                P("(a) %s psi0 %.1e edge %.2f Mpc: D at the true edge %+.4f, kindest D %.4f, mu back %.3f %s" % (n, q, Re, De, m, np.interp(Re, R, mu[0]), "ok" if good else "FAIL"))
        for n in ("A1795", "A2142"):
            M, R2 = nfw(1e15, 4); F = fields(plant(C[n], M, a0)[None], C[n]["gas"][None], C[n]["star"][None], a0)
            D = Dfun(F, a0, 0.1, R2)[0][0]; good = D.min() > 0; ok &= good
            P("(b) NFW 1e15 c 4 with the ordinary matter of %s: kindest D %.3f %s" % (n, np.maximum(D, 0).min(), "ok" if good else "FAIL"))
        for lab in ("one function", "NFW, for power only"):
            Cf = {}; rng = np.random.default_rng(5)
            for i, n in enumerate(NAMES):
                c = dict(C[n]); 
                if lab[0] == "o": M = polyt(c, a0, 1.0e6, 0.15, 10**(15.5+1.0*i/11))
                else: M, _ = nfw(c["M200"]*0.8, 4)
                c["FORW"] = plant(c, M, a0); c["M500"] = Mover(c["FORW"]); Cf[n] = c
            z = p2(Cf, a0, nd=300)
            nb = []
            for t in range(20):
                Cn = {}
                for n in NAMES:
                    c = dict(Cf[n]); c["FORW"] = c["FORW"]+c["eFORW"]*gp(rng, 1)[0]; Cn[n] = c
                nb.append(p2(Cn, a0, nd=60, seed=7+t)["beta"])
            ms = [Cf[n]["M500"]/1e14 for n in NAMES]
            P("(c) %s: M500 %.1f to %.1f e14; beta without noise %+.3f, null error %.3f, N %d; 20 noisy skies: mean %+.3f, spread %.3f" % (lab, min(ms), max(ms), z["beta"], z["err"], z["N"], np.mean(nb), np.std(nb)))
            if lab[0] == "o":
                good = abs(z["beta"]) < 2*z["err"] and abs(np.mean(nb)) < 2*z["err"]; ok &= good; P("    ", "ok" if good else "FAIL")
    return ok

# ---------- CLASH
MERG = ("MACS0416", "MACS0647", "MACS0717", "MACS1149")
def clash(a0, merg=False, seed=3, law=True):
    T = {}
    for l in open(os.path.join(DATA, "clash_rar_tian2020_fig2.tsv")):
        q = l.split("\t")
        if len(q) == 7 and q[0].strip().isdigit(): T.setdefault(q[1].strip(), []).append([float(z) for z in q[2:]])
    out = {}; slope = 0
    for i, (n, t) in enumerate(sorted(T.items())):
        if n in MERG and not merg: continue
        t = np.array(sorted(t)); r = t[:, 0]/1e3
        if not np.any(np.abs(r-0.1) < 1e-6): continue
        rng = np.random.default_rng([seed, i]); z = lambda y, e: np.vstack([y, y+e*rng.standard_normal((ND, len(y)))])
        lgt = z(t[:, 2], t[:, 4])*np.log(10)+np.log(AU); lgb = z(t[:, 1], t[:, 3])*np.log(10)+np.log(AU)
        L = np.log(r); rl = r[-1]
        lgg = np.array([np.interp(LG, L, y) for y in lgt]); 
        lgg = np.where(LG > L[-1], lgt[:, -1:]+L[-1]-LG, lgg); g = np.exp(lgg)
        r0 = RG[0]; # inside 30 kpc: held at the innermost point's value or interpolated value at 30 kpc
        V = cum(g, g[:, :1]*r0); J = cum(RG**2*V, g[:, :1]*r0**4/4)
        gt, gb = np.exp(lgt), np.exp(lgb); a = a0 if law else 0.
        Mc = r**2/G*(gt**2/(a+gt)-gb); Mc = np.maximum(Mc, 0.01*r**2/G*gt)
        ic = int(np.argmin(np.abs(r-0.1))); k = (RG >= rl) & (RG <= 2.0)
        D = np.log(Mc[:, ic:ic+1]/Mc[:, -1:])-np.log(1e-3/3*V[:, k]-at(J, 0.1)[:, None])+np.log(rl**3/3*V[:, k]-at(J, rl)[:, None])
        m = np.maximum(D, 0).min(-1); out[n] = dict(D=m[0], e=m[1:].std(), rl=rl)
        # slope of the cold density between shells
        dM = np.diff(Mc[0]); rm = np.sqrt(r[1:]*r[:-1]); rho = dM/(4*np.pi/3*np.diff(r**3))
        if np.all(rho > 0) and np.all(np.diff(rho) < 0) and rho.max() > 1e15 > rho.min(): slope += 1
    d = np.array([x["D"] for x in out.values()]); e = np.array([x["e"] for x in out.values()]); N = len(d)
    es = max(np.sqrt((e**2).sum())/N, d.std(ddof=1)/np.sqrt(N))
    return dict(mean=d.mean(), err0=es, err=np.hypot(es, .2), N=N, n2=int((d > 2*e).sum()), slope=slope, cl=out)

def main():
    C = load(); J = {}
    if CHECKS:
        ok = checks(C); P("ALL CHECKS PASS" if ok else "A CHECK FAILED"); return 0 if ok else 2, J
    if SAB:
        for f, a0 in FOOT.items():
            Cf = {}
            for n in NAMES:
                c = dict(C[n]); c["FORW"], Re = standing_edge(c, a0, 3.2, 0.8*c["R200"]); c["Re"] = Re; Cf[n] = c
            z = p1(Cf, a0); P("SABOTAGE", f, "mean D %.3f +- %.3f word %s; edges %.2f to %.2f" % (z["mean"], z["err"], z["word"], min(c["Re"] for c in Cf.values()), max(c["Re"] for c in Cf.values())))
        P("planted data, not a result"); return 1, J
    for f, a0 in FOOT.items():
        P("\n================", f, "================")
        a = p1(C, a0); b = p2(C, a0)
        lane = "WINDOW" if a["word"] == "WINDOW" else "SHUT" if a["word"] == b["word"] == "SHUT" else "CANNOT TELL"
        P("P1 %s: mean D %.3f +- %.3f (%.1f errors); above 2 errors: %d of %d with the common 0.2, %d without" % (a["word"], a["mean"], a["err"], a["sig"], a["n2"], a["N"], a["n2own"]))
        for n, x in a["cl"].items(): P("  %-8s D %.3f +- %.3f  kindest R %.2f  mu there %.2f  raw D range %+.2f to %+.2f  floored draws %d" % (n, x["D"], x["e"], x["R"], x["mu"], x["lo"], x["hi"], x["floor"]))
        P("P2 %s: beta %+.3f +- %.3f (%.1f errors), N %d; error from the scatter %.3f (%.1f errors)" % (b["word"], b["beta"], b["err"], b["sig"], b["N"], b["errscatter"], abs(b["beta"])/b["errscatter"]))
        for n, x in b["cl"].items(): P("  %-8s root of c2 %.0f km/s  err ln c2 %.3f  r %.3f Mpc  good draws %d" % (n, x["c2"]**.5, x["e"], x["r"], x["ok"]))
        P("LANE", lane)
        cl = clash(a0); cm = clash(a0, True)
        P("CLASH: N %d mean D %.3f +- %.3f with the common 0.2 (%.1f), +- %.3f without (%.1f); %d above 2 own errors; clusters with a usable density slope %d" % (cl["N"], cl["mean"], cl["err"], cl["mean"]/cl["err"], cl["err0"], cl["mean"]/cl["err0"], cl["n2"], cl["slope"]))
        P("   " + "  ".join("%s %.2f+-%.2f" % (n, x["D"], x["e"]) for n, x in cl["cl"].items()))
        P("CLASH with mergers: N %d mean %.3f +- %.3f (%.1f)" % (cm["N"], cm["mean"], cm["err"], cm["mean"]/cm["err"]))
        meas = [n for n in NAMES if C[n]["meas"]]; no = [n for n in NAMES if n != "A2319"]
        rows = {}
        def row(lab, x=None, y=None):
            x1 = p1(C, a0, **x) if x is not None else a; y1 = p2(C, a0, **y) if y is not None else b
            l = "WINDOW" if x1["word"] == "WINDOW" else "SHUT" if x1["word"] == y1["word"] == "SHUT" else "CANNOT TELL"
            ch = (x1["word"] != a["word"])*"P1 " + (y1["word"] != b["word"])*"P2 " + (l != lane)*"LANE"
            P("row %-24s D %.3f +- %.3f (%.1f) %d/%d %-11s | beta %+.3f +- %.3f (%.1f) N %d %-11s | %-11s %s" % (lab, x1["mean"], x1["err"], x1["sig"], x1["n2"], x1["N"], x1["word"], y1["beta"], y1["err"], y1["sig"], y1["N"], y1["word"], l, "CHANGES: "+ch if ch else ""))
            rows[lab] = dict(P1=x1["word"], D=x1["mean"], eD=x1["err"], P2=y1["word"], beta=y1["beta"], eb=y1["err"], lane=l, change=ch)
        for r in (0.05, 0.15, 0.2): row("core %d kpc" % round(r*1e3), dict(rc=r))
        row("stars twice", dict(star2=True), dict(star2=True)); row("core mass -20%", dict(low=True), dict(low=True))
        row("without A2319", dict(only=no), dict(only=no)); row("measured stars only", dict(only=meas), dict(only=meas))
        row("NFW column", dict(key="NFW"), dict(key="NFW")); row("R to 1.5 R200", dict(rf=1.5)); row("common 0.3", dict(common=0.3))
        row("P2 at 5e14", None, dict(rho=5e14)); row("P2 at 2e15", None, dict(rho=2e15))
        cf = cl["mean"]/cl["err"] < 3; P("row CLASH below 3 errors:", cf, "(with common 0.2);", cl["mean"]/cl["err0"] < 3, "(without)")
        P("-- extra rows, not on the page")
        ex = rows; rows = {}
        row("edge at least R500", dict(edge500=True))
        row("P2 order 3", None, dict(order=3)); row("P2 order 5", None, dict(order=5)); row("P2 M200", None, dict(mass="M200")); row("P2 weighted", None, dict(weight=True))
        n1 = p1(C, 1e-6); n2 = p2(C, 1e-6)
        P("no extra pull of the law: mean D %.3f +- %.3f, beta %+.3f +- %.3f" % (n1["mean"], n1["err"], n2["beta"], n2["err"]))
        fr = [k for k, x in ex.items() if x["change"]] + (["CLASH"] if cf else [])
        P("FRAGILE" if fr else "NOT FRAGILE", "; rows:", ", ".join(k+" ["+ex[k]["change"].strip()+"]" if k in ex else k for k in fr) or "none")
        J[f] = dict(P1=a, P2=b, lane=lane, CLASH=cl, CLASH_mergers=cm, rows=ex, extra=rows, fragile=fr, nolaw=dict(P1=n1, P2=n2))
    return 0, J
if __name__ == "__main__":
    rcode, J = main()
    P("\nOFC1 blind program; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
    open(OUT+".out", "w").write("\n".join(lines)+"\n")
    if J:
        J["end"] = "information only; adopts nothing; changes no gate word"
        json.dump(J, open(OUT+".json", "w"), indent=1, default=float)
    sys.exit(rcode)
