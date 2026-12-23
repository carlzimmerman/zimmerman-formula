"""OFC2 blind second program, from FROZEN_CRITERIA.md. python3 ofc2_blind.py --checks | (real) | --sabotage
Clock: rho_c = 1e15 (depth/P)^n Msun/Mpc^3 where depth > 0. Units Mpc, km/s, Msun."""
import os, sys, json
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(os.path.dirname(HERE)); sys.path.insert(0, os.path.join(UP, "OFC1_clock_in_clusters", "blind"))
FT_ = next((x[7:] for x in sys.argv if x.startswith("--foot=")), "")
MODE = "SABOTAGE" if "--sabotage" in sys.argv else "CHECKS" if "--checks" in sys.argv else ""
import ofc1_blind as B
from ofc1_blind import np, G, LG, RG, FOOT, NAMES, load, draws, at
NN = (.5, .75, 1., 1.25, 1.5, 2., 3.); K0 = 4*np.pi*1e15; PG = np.exp(np.arange(np.log(2e5), np.log(1e8), .04)); LP = np.log(PG)
PC = np.exp(np.linspace(np.log(2e5), np.log(1e8), 10)); mu_of = lambda P: np.sqrt(G*K0/P); ND = 300; MISS = {}
SI = np.arange(0, len(LG), 3); lines = []
def P_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); lines.append(s)
def pw(x, n):
    """x to the power n by roots and products (all n here are multiples of 1/4)"""
    if np.ndim(n): return x**n
    k = int(round(4*n)); o = 1.; a, b = divmod(k, 4)
    for _ in range(a): o = o*x
    if b: q = np.sqrt(x); o = o*q if b == 2 else o*np.sqrt(q)*(q if b == 3 else 1.)
    return o
law = lambda gn, a0: gn/2+np.sqrt(gn*gn/4+gn*a0)

# ---- clusters: A and ln P at every R of a coarse grid
def table(F, n, rc, R2, refs, sub=None):
    g, src, cold, bad, V, J = F; idx = np.arange(0, len(LG), 3); idx = idx[(RG[idx] >= .149) & (RG[idx] <= R2*1.02)]
    if sub: k = (RG[idx] >= sub[0]) & (RG[idx] <= sub[1]); idx = idx[k] if k.sum() > 3 else idx[-4:] if sub[0] > RG[idx[-1]]/1.5 else idx[:4]
    dl = LG[1]-LG[0]; ic = int(round((np.log(rc)-LG[0])/dl)); lc = np.log(cold); Vm = V[:, SI]; s3 = RG[SI]**3; h = dl*3
    lcR = lc[:, idx]; KR, KC = np.empty((len(V), len(idx))), np.empty((len(V), len(idx)))
    v0 = V[:, :1]
    def integ(psi, up):    # integral of psi^n s^2 ds from 0 to the grid point up
        m = SI <= up; f = pw(np.maximum(psi, 0), n)*s3; w = np.where(m, h, 0.); last = m.sum()-1; w[0] = h/2; w[last] = h/2; rest = (up-SI[last])*dl
        return f@w, rest
    for j, i in enumerate(idx):
        psi = V[:, i:i+1]-Vm
        inner = ((V[:, i]-.75*v0[:, 0])**n)*RG[0]**3/3
        for up, K in ((i, KR), (ic, KC)):
            q, rest = integ(psi, up); 
            if rest > 0:
                l = SI[SI <= up][-1]; fa = np.maximum(V[:, i]-V[:, l], 0)**n*RG[l]**3; fb = np.maximum(V[:, i]-V[:, up], 0)**n*RG[up]**3; q = q+rest*(fa+fb)/2
            K[:, j] = q+inner
    D = lc[:, ic:ic+1]-np.log(KC)-lcR+np.log(KR); lP = (np.log(K0)+np.log(KR)-lcR)/n; R = RG[idx]
    A = [(D, np.where(R < q, at(lc, q)[:, None]-lcR, 0.)) for q in refs]     # D and E kept apart: their larger has a kink at the edge
    return R, lP, A
def pickP(lP, A, lp):
    """A at the R where the clock's constant is the asked one"""
    d = lP-lp; a, b = d[:, :-1], d[:, 1:]; hit = a*b <= 0; t = np.where(hit, a/np.where(a == b, 1, a-b), 0)
    D, E = A; mid = lambda y: y[:, :-1]*(1-t)+y[:, 1:]*t; top = lambda x, y: np.maximum(np.maximum(x, y), 0)
    v = np.where(hit, top(mid(D), mid(E)), np.inf).min(1); j = np.abs(d).argmin(1); i = np.arange(len(D))
    return np.where(np.isfinite(v), v, top(D[i, j], E[i, j])), hit.any(1)

# ---- planted standing halos, all clusters at once
def plant(C, a0, n, P, passes=3):
    P = np.broadcast_to(np.asarray(P, float), (len(NAMES),)); lb = np.array([np.logaddexp(C[m]["gas"], C[m]["star"]) for m in NAMES]); r0 = 2e-3; ns = 60
    pre = np.linspace(np.log(r0), LG[0], ns+1)[:-1]; half = lambda x: np.array([np.interp(x, LG, y) for y in lb])+np.where(x < LG[0], 2*(x-LG[0]), 0)
    X = np.concatenate([pre, LG]); tgt = np.log(np.array([at(B.fields(C[m]["FORW"][None], C[m]["gas"][None], C[m]["star"][None], a0)[2], C[m]["R500"])[0] for m in NAMES])); R5 = np.array([C[m]["R500"] for m in NAMES])
    lo, hi = np.full(len(NAMES), np.log(1e4)), np.full(len(NAMES), np.log(1e9)); BX = [np.exp(half(x)) for x in X]; BH = [np.exp(half((x+y)/2)) for x, y in zip(X[:-1], X[1:])]
    for p in range(passes+1):
        q = np.linspace(lo, hi, 40, axis=1) if p < passes else ((lo+hi)/2)[:, None]; psi = np.exp(q); M = K0*(psi/P[:, None])**n*r0**3/3; PS, MS = [psi], [M]
        def f(x, y, m, b): r = np.exp(x); return -law(G*(m+b[:, None])/r**2, a0)*r, K0*pw(np.maximum(y, 0)/P[:, None], n)*r**3
        for i in range(len(X)-1):
            h = X[i+1]-X[i]; a = f(X[i], psi, M, BX[i]); b = f(X[i]+h/2, psi+h/2*a[0], M+h/2*a[1], BH[i]); c = f(X[i]+h/2, psi+h/2*b[0], M+h/2*b[1], BH[i]); d = f(X[i+1], psi+h*c[0], M+h*c[1], BX[i+1])
            psi = psi+h/6*(a[0]+2*b[0]+2*c[0]+d[0]); M = M+h/6*(a[1]+2*b[1]+2*c[1]+d[1])
            if i+1 >= ns: PS.append(psi); MS.append(M)
        PS, MS = np.array(PS[1:]), np.array(MS[1:])   # at LG
        if p < passes:
            for c in range(len(NAMES)):
                y = np.array([np.interp(np.log(R5[c]), LG, np.log(MS[:, c, k])) for k in range(40)]); y = np.maximum.accumulate(y); k = int(np.clip(np.searchsorted(y, tgt[c]), 1, 39)); lo[c], hi[c] = q[c, k-1], q[c, k]
    out = {}
    for c, m in enumerate(NAMES):
        z = PS[:, c, 0]; k = np.argmax(z <= 0) if (z <= 0).any() else len(z)-1; Re = np.exp(np.interp(0, [-z[k-1], -z[k]], [LG[k-1], LG[k]])) if z[k] <= 0 and k > 0 else RG[-1]
        lm = np.log(law(G*(MS[:, c, 0]+np.exp(lb[c]))/RG**2, a0)*RG**2/G); out[m] = dict(C[m], FORW=lm, Re=Re, miss=abs(np.interp(np.log(R5[c]), LG, np.log(MS[:, c, 0]))-tgt[c]))
    return out
def nulls(C, a0, n, rc=.1):
    """for each coarse P: A of planted halos, [P][ref][cluster, sky]"""
    o = []
    for P in PC:
        Z = plant(C, a0, n, P); v = []; MISS.setdefault((a0, n), []).append((sum(Z[m]["miss"] > .02 for m in NAMES), float(np.median([Z[m]["Re"] for m in NAMES]))))
        for i, m in enumerate(NAMES):
            c = Z[m]; F = B.fields(*draws(c, np.random.default_rng([31, i]), "FORW", ND), a0); R, lP, A = table(F, n, rc, c["R200"], (c["R500"], c["R200"]), (c["Re"]/2.5, c["Re"]*2.5)); v.append([pickP(lP, a, np.log(P))[0][1:] for a in A])
        o.append(np.array(v).transpose(1, 0, 2))
    return np.array(o)
def rowC(C, a0, n, N, ref=0, only=None, common=.2, seed=None):
    """C at every P of the scan; seed: one noisy sky instead of the data"""
    ns = [i for i, m in enumerate(NAMES) if not only or m in only]; val = []; hit = []
    for i in ns:
        c = C[NAMES[i]]; F = B.fields(*(x[1:] if seed is not None else x[:1] for x in draws(c, np.random.default_rng([41, i, seed or 0]), "FORW", 1)), a0); R, lP, A = table(F, n, .1, c["R200"], (c["R500"], c["R200"]))
        q = [pickP(lP, A[ref], x) for x in LP]; val.append([x[0][0] for x in q]); hit.append([x[1][0] for x in q])
    fake = N[:, ref][:, ns].mean(1); off, sc = np.interp(LP, np.log(PC), fake.mean(1)), np.interp(LP, np.log(PC), fake.std(1)); m = np.mean(val, 0)
    return np.maximum((m-off)/np.hypot(sc, common), 0)**2, dict(mean=m, off=off, sc=sc, val=np.array(val), hit=np.array(hit))

# ---- galaxies: bisection on the central depth for all P at once
R3 = lambda M: .0527*(M/1e10)**(1/3)
def halo(M, a0, n, P, src=True, start=.01, want=None):
    """src True: ordinary point mass inside, clock adds charge inside R_3 (CLF2 section 2). False: rule 6's charge alone, clock screens everywhere (control 2). Returns ln r, H or F, on the final solution"""
    P = np.asarray(P, float); R = R3(M); Q = lambda r: law(G*M/r**2, a0)*r*r-G*M; h1 = .01; n1 = int(round(-np.log(start)/h1)); X = np.concatenate([np.linspace(np.log(start*R), np.log(R), n1+1), np.log(R)+np.arange(1, 501)*.02]); L0 = np.log(start*R)
    dQ = lambda x: (Q(np.exp(x+1e-4))-Q(np.exp(x-1e-4)))/2e-4; hof = lambda y: a0*y/(1-y); k = lambda y: G*K0*(np.maximum(y, 0)/P)**n
    fin = lambda x, y, F: (-law(np.maximum(F, 1e-9)*np.exp(-2*x), a0)*np.exp(x), k(y)*np.exp(3*x)) if src else (-hof(np.clip(F*np.exp(-2*x)/a0, 0, .999))*np.exp(x), dQ(x)-k(y)*np.exp(3*x))
    fout = lambda x, y, F: (-hof(np.clip(F*np.exp(-2*x)/a0, 0, .999))*np.exp(x), -k(y)*np.exp(3*x))
    def go(u, keep=False):
        y = u.copy(); F = np.full(P.shape, G*M if src else Q(start*R)); st = np.zeros(P.shape); T = [F.copy()]
        for i in range(len(X)-1):
            f = fin if i < n1 else fout; h = X[i+1]-X[i]; x = X[i]; a = f(x, y, F); b = f(x+h/2, y+h/2*a[0], F+h/2*a[1]); c = f(x+h/2, y+h/2*b[0], F+h/2*b[1]); d = f(x+h, y+h*c[0], F+h*c[1])
            y2, F2 = y+h/6*(a[0]+2*b[0]+2*c[0]+d[0]), F+h/6*(a[1]+2*b[1]+2*c[1]+d[1]); al = st == 0; y, F = np.where(al, y2, y), np.where(al, F2, F)
            st = np.where(al & (y <= 0), -1, st); st = np.where((st == 0) & (F <= 0), 1, st)
            if i+1 == n1 and src:
                g = law(F/R**2, a0); FR = F.copy(); F = np.where(st == 0, R*R*a0*g/(a0+g), F)
            if keep: T.append(F.copy())
            elif (st != 0).all(): break
        st = np.where(st == 0, np.sign(y-F*np.exp(-x)), st); return (np.array(T), FR if src else None) if keep else st
    # several solutions can exist when n > 1: walk up in depth and take the first, the lightest halo. None: no standing halo
    US = np.exp(np.linspace(np.log(3e2), np.log(3e8), 140)); S = np.array([go(np.full(P.shape, u)) for u in US]); up = (S[:-1] < 0) & (S[1:] >= 0); has = up.any(0); j = up.argmax(0); a, b = US[j], US[j+1]
    for _ in range(34): c = np.sqrt(a*b); s = go(c); a, b = np.where(s < 0, c, a), np.where(s < 0, b, c)
    T, FR = go(np.sqrt(a*b), True); T[:, ~has] = np.nan; return X, T, n1
MG = np.exp(np.linspace(np.log(.3), np.log(16), 44)); GP = np.exp(np.linspace(np.log(1.5e5), np.log(1.3e8), 44)); NG = 44; DS = np.array([.075, .15, .275, .425])
def pull(M, a0, n, P, frac, sol=None):
    X, T, n1 = sol or halo(M, a0, n, P); x = np.log(frac*R3(M)); i = min(int(np.searchsorted(X, x+1e-9))-1, n1-1); t = (x-X[i])/(X[i+1]-X[i]); FF = T[i]
    if i+1 < n1: FF = T[i]*(1-t)+T[i+1]*t
    elif t > .5: # at R_3 itself: turn the outside flux back into the pull
        y = T[n1]/R3(M)**2/a0; return a0*y/(1-y)/law(G*M/R3(M)**2, a0)-1
    return law(FF*np.exp(-2*x), a0)/law(G*M*np.exp(-2*x), a0)-1
def left(a0, n, P, M=1e11):
    X, T, n1 = halo(M, a0, n, P, src=False); R = R3(M); o = []
    for d in DS:
        q = min(d, R); o.append(np.array([np.interp(np.log(d), X, T[:, j]) for j in range(T.shape[1])])/(law(G*M/q**2, a0)*q*q-G*M))
    return np.array(o)
def maps(a0):
    """mu for rows H and P against ln P, per n: match at R/2, at R, all four distances, the outer two"""
    p1 = G*K0/MG**2; nn = np.concatenate([np.full(NG, n) for n in NN]); pp = np.concatenate([p1 if n == 1 else GP for n in NN]); sol = halo(1e11, a0, nn, pp)
    U = np.array([pull(1e11, a0, nn, pp, x, sol) for x in (.5, 1.)]).reshape(2, len(NN), NG); W = left(a0, nn, pp).reshape(4, len(NN), NG); b, l = U[:, 2], W[:, 2]; o = {}
    for n in NN:
        if n == 1: o[n] = [mu_of(PG)]*4; continue
        u = U[:, NN.index(n)]; w = W[:, NN.index(n)]; r = []
        for x, y in zip(u, b): r.append(np.where(np.isfinite(x), np.interp(np.log(np.maximum(np.nan_to_num(x), 1e-12)), np.log(y), np.log(MG)), np.log(MG[-1])))   # no standing halo: the stiffest
        for s in (slice(None), slice(2, 4)): r.append(np.interp(-w[s].mean(0), -l[s].mean(0), np.log(MG)))
        o[n] = [np.exp(np.interp(LP, np.log(GP), x)) for x in r]
    return o
def tables(f):
    d = json.load(open(os.path.join(UP, "OPR6_heavy_galaxy_halo", "opr6_grade.json")))[f]; t = np.array(d["T"])-np.array(d["chi2"]); g = np.array(d["grid"]); h = np.maximum(t-t.min(), 0)
    q = json.load(open(os.path.join(HERE, "ofc2_blind_pairs.json"))); m, p = np.array(q["mu"]), np.array(q[f]["P"]); return (lambda x: np.interp(x, g, h)), (lambda x: np.interp(x, m, p))
word = lambda X: "SHUT" if X >= 5 else "WINDOW" if X < 3 else "CANNOT TELL"
fam = lambda X: "SHUT" if min(X.values()) >= 5 else "WINDOW" if min(X.values()) < 3 else "CANNOT TELL"
def count(Cn, Hn, Pn, use=(1, 1, 1)):
    t = use[0]*Cn+use[1]*Hn+use[2]*Pn; j = int(t.argmin()); return dict(X=float(np.sqrt(t[j])), P=float(PG[j]), mu=float(mu_of(PG[j])), C=float(Cn[j]), H=float(Hn[j]), Pr=float(Pn[j]), end=j in (0, len(PG)-1))

def checks(C):
    ok = True
    def ck(b, s):
        nonlocal ok; ok &= bool(b); P_("PASS" if b else "FAIL", s)
    for f, a0 in FOOT.items():
        P_("== checks", f); u = {"canonical": 3.52, "alt": 3.35}[f]; v = pull(1e10, a0, 1., np.array([G*K0/u**2, G*K0/1e-3**2]), 1.); ck(abs(v[0]-.1) < .004 and abs(v[1]) < 1e-3, "extra pull at R_3 of 1e10 Msun at mu %.2f: %.4f (0.10 asked); at mu 0.001: %.1e" % (u, *v))
        v = pull(1e11, a0, 1., np.array([G*K0/m**2 for m in (2.28, 2.58, 3.8, 3.1)]), 1.); P_("     info, 1e11 Msun at 2.28, 2.58, 3.80, 3.10:", np.round(v, 3))
        ms = np.array([1, 2, 3.5, 5, 6.3, 10.]); l = left(a0, 1., G*K0/ms**2); y = np.array([(1+ms*d)*np.exp(-ms*d) for d in DS]); ck(np.abs(l-y).max() < .1, "push left over against (1 + mu d) exp(-mu d): largest gap %.3f; averages %s against %s" % (np.abs(l-y).max(), np.round(l.mean(0), 3), np.round(y.mean(0), 3)))
        for n in (.5, 1., 3.):
            P = {.5: 4e5, 1.: G*K0/16, 3.: 6e6}[n]; Z = plant(C, a0, n, P); w = []; e = []
            for m in NAMES:
                c = Z[m]; F = B.fields(c["FORW"][None], c["gas"][None], c["star"][None], a0); R, lP, A = table(F, n, .1, 3.4, (c["R500"],)); w.append(pickP(lP, A[0], np.log(P))[0][0]); e.append(c["Re"])
            ck(max(w) < .03, "planted halos n %.2f P %.1e: edges %.2f to %.2f Mpc, largest A at the asked P %.4f, mass missed by %.4f" % (n, P, min(e), max(e), max(w), max(Z[m]["miss"] for m in NAMES)))
        N = nulls(C, a0, 1.); Z = plant(C, a0, 1., G*K0/16); h, p = tables(f); mu = mu_of(PG); H, Q = np.maximum(h(mu)-h(4.), 0), np.maximum(p(mu)-p(4.), 0)
        x = [count(rowC(Z, a0, 1., N, seed=s)[0], H, Q)["X"] for s in range(1, 21)]; ck(max(x) < 3, "made-up world with mu 4: X(1) over 20 skies, mean %.2f, largest %.2f -> %s" % (np.mean(x), max(x), word(max(x))))
    P_("ALL CHECKS PASS" if ok else "A CHECK FAILED"); return 0 if ok else 2

def main():
    C = load(); J = {}
    if MODE == "CHECKS": return checks(C), J
    if MODE == "SABOTAGE":
        for f, a0 in FOOT.items():
            N = nulls(C, a0, 1.); h, p = tables(f); mu = mu_of(PG); r = count(rowC(C, a0, 1., N)[0], h(mu), p(mu)); s = count(rowC(plant(C, a0, 1., G*K0/9), a0, 1., N)[0], h(mu), p(mu)); P_("SABOTAGE", f, ": X(1) %.2f becomes %.2f (C %.2f), word %s, %s" % (r["X"], s["X"], s["C"], word(s["X"]), "lower by at least 1" if r["X"]-s["X"] >= 1 else "NOT LOWER BY 1"))
        P_("planted data, not a result"); return 1, J
    P_("Remarks: R runs in steps of 3 per cent, not the 4 of CHOICES.md, and D and E are read off separately (changed after the planted checks, before this count). Table P (ofc2_blind_pairs) was made before the planted checks, not after them.")
    P_("After a first run was seen: canonical numbers were read, one row (n = 2, pull matched at R_3) looked wrong, and the galaxy solver was found to take runaway solutions for n > 1. It now takes the lightest halo; where none stands, the stiffest mu counts. The machine then restarted. Everything here is from the mended program. n = 1 cannot be touched by this.")
    noA = [m for m in NAMES if m != "A2319"]; low = {m: dict(C[m], FORW=B.lower(C[m]["FORW"], .1)) for m in NAMES}
    from scipy.stats import chi2, norm
    for f, a0 in FOOT.items():
        if FT_ and f != FT_: continue
        P_("\n================", f, "================"); h, p = tables(f); mp = maps(a0); R = {}; det = {}; mu = mu_of(PG)
        P_("tables at mu 2, 2.5, 3, 3.5, 4, 5, 6.3, 8, 10: H", np.round(h(np.array([2, 2.5, 3, 3.5, 4, 5, 6.3, 8, 10])), 2), " P", np.round(p(np.array([2, 2.5, 3, 3.5, 4, 5, 6.3, 8, 10])), 2))
        for n in NN:
            N = nulls(C, a0, n); m = mp[n]; H, Q = h(m[0]), p(m[2]); c, d = rowC(C, a0, n, N); v = {"main": (c, H, Q), "common 0.3": (rowC(C, a0, n, N, common=.3)[0], H, Q), "core mass -20%": (rowC(low, a0, n, N)[0], H, Q), "without A2319": (rowC(C, a0, n, N, only=noA)[0], H, Q), "R200 in A": (rowC(C, a0, n, N, ref=1)[0], H, Q), "pairs / 1.56": (c, H, Q/1.56), "curves / 1.56": (c, H/1.56, Q), "pull matched at R_3": (c, h(m[1]), Q), "push matched 200 to 500": (c, H, p(m[3]))}
            for k, x in v.items(): R.setdefault(k, {})[n] = count(*x)
            for k, w in (("without clusters", (0, 1, 1)), ("without curves", (1, 0, 1)), ("without pairs", (1, 1, 0))): R.setdefault(k, {})[n] = count(c, H, Q, w)
            r = R["main"][n]; j = int(np.argmin(abs(PG-r["P"]))); P_("n %.2f: X %.2f at P %.2e (mu if n = 1: %.2f)%s  C %.2f H %.2f P %.2f | A mean %.3f offset %.3f scatter %.3f, clusters with an R for this P %d of 12 | mu for H %.2f, for P %.2f" % (n, r["X"], r["P"], r["mu"], " AT THE END OF THE SCAN" if r["end"] else "", r["C"], r["H"], r["Pr"], d["mean"][j], d["off"][j], d["sc"][j], d["hit"][:, j].sum(), m[0][j], m[2][j]))
            P_("        planted clusters whose mass could not be met (of 12), and median edge, along P:", " ".join("%d/%.2f" % q for q in MISS[a0, n]))
            er_ = {k: float(norm.isf(chi2.sf(r["X"]**2, k)/2)) for k in (2, 3)}; r["chi2_2"], r["chi2_3"] = er_[2], er_[3]; P_("        the same sum %.1f as chi-square: 2 degrees of freedom %.2f errors, 3 degrees %.2f errors" % (r["X"]**2, er_[2], er_[3]))
            det[n] = dict(P=PG.tolist(), C=c.tolist(), H=H.tolist(), Pr=Q.tolist(), muH=m[0].tolist(), muP=m[2].tolist())
            if n == 1:
                P_("   n = 1, mu: C H P root of the sum"); [P_("   %5.2f: %6.2f %6.2f %6.2f  %.2f" % (x, *[np.interp(-x, -mu, y) for y in (c, H, Q)], np.interp(-x, -mu, c+H+Q)**.5)) for x in (2, 2.5, 3, 3.5, 4, 4.5, 5, 5.5, 6, 7, 8, 10)]
        X = {k: {n: q["X"] for n, q in v.items()} for k, v in R.items()}; w1, wf = word(X["main"][1.]), fam(X["main"]); bad1, badf = [], []
        for k in X:
            left_ = k in ("without clusters", "without curves", "without pairs"); a, b = word(X[k][1.]), fam(X[k])
            if not left_ and k != "main": bad1 += [k]*(a != w1); badf += [k]*(b != wf)
            P_("%-26s" % k, " ".join("%.2f" % X[k][n] for n in NN), "| n = 1:", a, "(mu %.2f)" % R[k][1.]["mu"], "| family:", b, "" if not left_ else "  (no word)")
        kn = min(X["main"], key=X["main"].get); P_("WORD", f, "n = 1:", w1, "FRAGILE: "+", ".join(bad1) if bad1 else "not fragile"); P_("WORD", f, "family:", wf, "kindest n %.2f, P %.2e, X %.2f;" % (kn, R["main"][kn]["P"], X["main"][kn]), "FRAGILE: "+", ".join(badf) if badf else "not fragile")
        for q in (2, 3): v = {n: R["main"][n]["chi2_%d" % q] for n in NN}; P_("beside the word, chi-square with %d degrees:" % q, " ".join("%.2f" % v[n] for n in NN), "| n = 1 would read", word(v[1.]), "| family", fam(v))
        J[f] = dict(count={k: {str(n): q for n, q in v.items()} for k, v in R.items()}, n1=w1, family=wf, fragile_n1=bad1, fragile_family=badf, curves={str(n): q for n, q in det.items()})
    return 0, J
if __name__ == "__main__":
    rc, J = main(); out = os.path.join(HERE, "ofc2_blind"+("_"+MODE if MODE else "")+("_"+FT_ if FT_ else ""))
    P_("\nOFC2 blind program; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
    open(out+".out", "w").write("\n".join(lines)+"\n")
    if J: J["end"] = "information only; adopts nothing; changes no gate word"; json.dump(J, open(out+".json", "w"), indent=1, default=float)
    sys.exit(rc)
