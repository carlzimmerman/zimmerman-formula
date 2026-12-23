"""Step 5, AFTER THE FACT: attempts to break it. Canonical footing unless said; the other footing differs by 1 to 2 per cent."""
from s_lib import *
from s_rows import wise
d, z = load(); t = big(); st = d.set.values; D = d.D.values; y0 = z["y"]; C = split(d, z["cube"]); sel = lambda v: split(d, v); Y = sel(y0)
A = {s: np.ones(len(Y[s]), bool) for s in SETS}; u = unit(d.ra.values, d.dec.values); foot = "canonical"; O = build(d, foot)
def row(n, o=O, y=Y, i=A, sets=SETS, nb=300):
    r = measure({s: o[s] for s in sets}, {s: np.nan_to_num(y[s]) for s in sets}, i, C, nb=nb, ns=200); print(show(n, r), flush=True); return r
def ext(*cols):   # extra terms, middle taken out
    M = np.column_stack(cols); return lambda g, s: [c - c.mean() for c in M[g.index.values].T]
main = row("main")
print("-- where along the line of sight (counts moved by so many Mpc; same discs, D 45 to 92)")
mid = (D > 45) & (D < 92)
for off in (-40, -30, -20, -15, -10, -5, 0, 5, 10, 15, 20, 30, 40): row(f"   moved {off:+d}", y=sel(crowdedness(crowd(d, t, D+off), D+off, st, mid)), i=sel(mid), nb=60)
okb = z["okn"] & z["okf"]; yn, yf = np.nan_to_num(z["yn"]), np.nan_to_num(z["yf"])
dd = d[okb].reset_index(drop=True); st2 = dd.set.values
def sub(extra=None, y=y0, dfr=None, lab=""):
    dfr = dd if dfr is None else dfr; P = build(dfr, foot, extra); c = {s: z["cube"][okb][st2 == s] for s in SETS}; yy = {s: y[okb][st2 == s] for s in SETS}
    print(show(lab, measure(P, yy, {s: np.ones(len(yy[s]), bool) for s in SETS}, c, nb=200, ns=100)), flush=True)
sub(lab="   discs with both placebos"); M = np.column_stack([yn[okb], yf[okb]]); sub(lambda g, s: [c - c.mean() for c in M[g.index.values].T], lab="   both placebo counts as terms")
print("-- distances"); Dc = cmb(d.ra.values, d.dec.values, d.cz.values)/70; f = np.log10(D/Dc)
for s in SETS: i = st == s; print(f"   {s} log D / (cz/70): mean {f[i].mean():+.3f} spread {f[i].std():.3f}; slope on y {np.polyfit(y0[i], f[i], 1)[0]:+.4f}")
row("log D/(cz/70) as a term", build(d, foot, ext(f)))
in2 = (Dc > 13) & (Dc < 132); yc = np.where(in2, crowdedness(crowd(d, t, Dc), Dc, st, in2), 0)
row("counts at the disc's own cz/70, masses as listed", y=sel(yc), i=sel(in2))
OD = build(d, foot, lms=d.lms.values+2*np.log10(Dc/D), lmhi=d.lmhi.values+2*np.log10(Dc/D), D=Dc); row("everything at cz/70", OD, y=sel(yc), i=sel(in2))
# pull of the crowd along the line of sight, from the same big galaxies (within 40 Mpc, softened at 5), scaled to 200 km/s
Pt = unit(t.ra.values, t.dec.values)*t.D.values[:, None]; Pd = u*D[:, None]; vr = np.zeros(len(d)); wt = 1/np.maximum(np.polyval(np.polyfit(np.arange(10, 135, 5)+2.5, np.log(np.histogram(t.D, np.arange(10, 140, 5))[0]/(np.arange(10, 135, 5)+2.5)**2), 2), t.D.values), -50)
dens = np.exp(np.polyval(np.polyfit(np.arange(10, 135, 5)+2.5, np.log(np.histogram(t.D, np.arange(10, 140, 5))[0]/(np.arange(10, 135, 5)+2.5)**2), 2), t.D.values)); wt = 1/dens
for i, j in enumerate(cKDTree(Pt).query_ball_point(Pd, 40)):
    v = Pt[j] - Pd[i]; r2 = (v*v).sum(1) + 25; vr[i] = (wt[j]*(v @ u[i])/r2**1.5).sum()
for s in SETS: i = st == s; vr[i] -= np.polyval(np.polyfit(D[i], vr[i], 2), D[i])
vr *= 200/vr.std(); row("line-of-sight pull of the crowd as a term", build(d, foot, ext(vr/200)))
print("-- made-up discs with NO effect of crowds, distances then moved by motions (6 draws, joined q; also with -25 / +25 counts)")
rng = np.random.default_rng(5); wj = np.array([main["w"][s] for s in SETS]); e0 = {}
sig = 150 + 450*np.clip((y0 - .1)/.7, 0, 1)
for nm in ("nothing moved", "random 300 km/s", "random 150 (alone) to 600 (crowded)", "infall 200 km/s added", "infall 200 taken out twice", "random 150-600 + infall"):
    Q = []
    for _ in range(6):
        dv = {"no": 0*D}.get(nm[:2], rng.normal(size=len(D))*(300 if "300" in nm else sig)*("random" in nm)) + vr*(("infall" in nm)*(1 if "twice" not in nm else -1))
        Do = np.maximum(D + dv/70, 15); sh = 2*np.log10(Do/D); P1 = physics(d, A0[foot], lms=d.lms.values+sh, lmhi=d.lmhi.values+sh); P0 = physics(d, A0[foot]); q3 = []
        c3 = [crowdedness(crowd(d, t, np.clip(Do+o, 5, 145)), Do, st) for o in (0, -25, 25)]
        for s in SETS:
            i = np.where(st == s)[0]; o = O[s]; g = o.g; od = np.argsort(g, kind="stable"); v = np.empty(len(i)); v[od] = o.z[np.lexsort((rng.random(len(i)), g))]
            law0, law1 = (-P0["e"][i]), (-P1["e"][i])      # same width, new masses: the miss moves with the law
            e = o.fit + o.sp*v - (law1 - law0); mb = np.clip(P1["mb"][i], 9, 11.499)
            n = One(e, P1["S"][i], mb, P1["x"][i], d.inc.values[i], Do[i], d.dec.values[i]); q3.append([n.slope(c[i]) for c in c3])
        Q.append(wj @ np.array(q3))
    Q = np.array(Q); print(f"   {nm:38s} q {Q[:,0].mean():+.3f} +- {Q[:,0].std()/6**.5:.3f}   nearer {Q[:,1].mean():+.3f}   farther {Q[:,2].mean():+.3f}", flush=True)
def atD(Dn, extra=None): sh = 2*np.log10(Dn/D); return build(d, foot, extra, lms=d.lms.values+sh, lmhi=d.lmhi.values+sh)
row("all distances 5 per cent shorter per unit y (to see the size)", atD(D*10**(np.log10(.95)*y0)))
bare = lambda more: (lambda g, s: size_terms(g, s) + (ext(*more)(g, s) if more else []))
row("size, line shape and log D/(cz/70) as terms", build(d, foot, bare([f]))); row("   the same, LONE", build(d, foot, bare([f])), i=sel(z["lone"]))
row("size, line shape, log D/(cz/70), colour, WISE", build(d, foot, bare([f, d.gr, d.gr**2, np.clip(wise(d)[0]-d.lms.values, -.5, .5)])))
print("-- star masses off with place"); lw, ok = wise(d); w = wise(d)[0] - d.lms.values
print("   WISE minus colour mass, slope on y (terms and groups free):", {s: round(float((lambda c, N, g, v: (lambda t: t @ demean(v, g)/(t @ t))(c - N @ solve(N, c)))(*(lambda h, o, i: (demean(Y[s], o.g), demean(o.T, o.g), o.g, np.clip(w[i], -.5, .5)))(0, O[s], st == s))), 3) for s in SETS})
row("colour as terms", build(d, foot, ext(d.gr, d.gr**2))); row("colour, WISE minus colour mass as terms", build(d, foot, ext(d.gr, d.gr**2, np.clip(w, -.5, .5))))
P = physics(d, A0[foot]); h = physics(d, A0[foot], lms=d.lms.values+.1)["e"]-P["e"]
row("star masses 0.10 dex heavier per unit y (to see the size)", build(d, foot, lms=d.lms.values+.1*y0))
row("star masses 0.10 dex lighter per unit y", build(d, foot, lms=d.lms.values-.1*y0))
print("-- dust"); row("dust of our own galaxy as a term", build(d, foot, ext(d.ebv))); row("tilt below 80", i=sel(d.inc < 80), sets=["one", "cf4"]); row("tilt below 65", i=sel(d.inc < 65), sets=["one", "cf4"]); row("tilt 80 and up", i=sel(d.inc >= 80), sets=["edge", "cf4"])
print("-- second galaxy in the beam, wrong partners")
allt = big(False); X = np.concatenate([unit(allt.ra.values, allt.dec.values), u]); cz = np.concatenate([allt.cz.values, d.cz.values]); nb = np.zeros(len(d), bool)
for i, j in enumerate(cKDTree(X).query_ball_point(u, np.radians(6/60))):
    j = np.array(j); own = (X[j] @ u[i] > np.cos(np.radians(1/60))) & (abs(cz[j]-d.cz.values[i]) < 300); nb[i] = np.any(~own & (abs(cz[j]-d.cz.values[i]) < 1000))
print("   discs with a listed neighbour within 6 arcmin and 1,000 km/s:", nb.sum()); row("those out", i=sel(~nb)); row("radio place within 15 arcsec of the light", i=sel(d.off < 15))
print("-- one big cluster"); full = {s: O[s].slope(Y[s]) for s in SETS}; J = []
for c in np.unique(z["cube"]): J.append((sum(main["w"][s]*O[s].slope(Y[s], C[s] != c) for s in SETS), c))
J.sort(); g = lambda a: f"{a[0]:+.3f} (cube at {np.degrees(np.arctan2(*(Pd[z['cube']==a[1]].mean(0)[[1,0]])))%360:.0f}, D {D[z['cube']==a[1]].mean():.0f}, {np.sum(z['cube']==a[1])} discs)"
print("   one 40 Mpc cube out, extremes:", g(J[0]), g(J[1]), "...", g(J[-2]), g(J[-1]))
for nm, ra, de, v in (("Coma + A1367", 185, 24, 6900), ("Virgo", 187.7, 12.4, 1100), ("Perseus-Pisces", 25, 34, 5000), ("Hercules", 241, 17, 11000)):
    cc = unit(ra, de)*cmb(ra, de, v)/70; row(f"{nm}: 30 Mpc round it out", i=sel(np.linalg.norm(Pd-cc, axis=1) > 30), nb=100)
print("-- what kind of disc lives in crowds")
row("light shape (sersic, colour) and size, line shape", build(d, foot, lambda g, s: size_terms(g, s) + ext(d.sersic.clip(.5, 6), d.gr, d.gr**2)(g, s)))
row("slope in log mb allowed to move with y (y x mb)", build(d, foot, ext(y0*(P["mb"]-10)))); row("y x gas share as a term", build(d, foot, ext(y0*P["x"])))
lo = P["mb"] < 9.9; row("lighter discs (mb below 9.9)", i=sel(lo)); row("heavier discs", i=sel(~lo))
