"""UNL4: a body short of cold charge, at rest (FROZEN_CRITERIA.md). Units kpc, Msun, km/s.

    python3 -B unl4.py ka           known answers 1 to 3 (no galaxy is read)
    python3 -B unl4.py run          every galaxy, both footings, all rows -> _external_data/unl4/rows.json   (UNL4_PROCS processes, default 6)
    python3 -B unl4.py grade        -> unl4.out, unl4.json, unl4_SAB_ten_times_the_charge.out
"""
import os, sys, json, math, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); sys.path.insert(0, ROOT + "/closure_2027_01_01/UNL1_bodies_below_the_threshold")
import warnings; warnings.filterwarnings("ignore")
import numpy as np
W = ROOT + "/_external_data/" + os.environ.get("UNL4_WORK", "unl4"); os.makedirs(W, exist_ok=True); OUT = HERE if W.endswith("/unl4") else W
G = 4.300917e-6; KPC = 3.0856776e19; MSUN = 1.98892e30; FTS = ("alt", "canonical"); A0 = {f: a * KPC / 1e6 for f, a in dict(canonical=9.3603e-11, alt=1.1312e-10).items()}
D0 = 0.08 / 1.08; EPS = 0.003; RATIO = 5.41; HUB = 0.0674; RHOC = 3 * HUB ** 2 / (8 * math.pi * G); OM = 0.315      # H0 in km/s/kpc
MEAS = dict(alt=(-.352, -.510, -.187), canonical=(-.314, -.472, -.149)); SECOND = dict(alt=-.341, canonical=-.307); NS = int(os.environ.get("UNL4_N", "40000"))
CURVE = (1.02, 1.1, 1.2, 1.5, 2., 3., 4.)

# ---------------------------------------------------------------- the law
def law_E(n):
    """push E at rest for an ordinary pull n (both over a0), on the law's branch: E - E/(1+E) - eps E = n"""
    n = np.asarray(n, float); b = EPS + n; return (b + np.sqrt(b * b + 4 * (1 - EPS) * n)) / (2 * (1 - EPS))
E0 = D0 / (1 - D0); N0 = E0 - (D0 + EPS * E0); FULL = (D0 + EPS * E0) / N0      # the let-go point, and the law's full amount over the ordinary mass (a point)

# ---------------------------------------------------------------- a halo of cold charge before it lights
def m_nfw(x): return np.log1p(x) - x / (1 + x)
class Halo:
    """NFW of concentration c inside the edge r200, Kazantzidis' tail beyond (falls off within 0.1 r200); total charge q. Ordinary matter: Hernquist of
    half-mass radius rh (0: a point) and mass Mb. Grids in radius; the potential psi (positive) of charge and ordinary matter together."""
    def __init__(s, q, c, r200, Mb, rh, ng=700):
        s.q, s.c, s.r200, s.Mb, s.rs = q, c, r200, Mb, r200 / c; s.ab = rh / (1 + math.sqrt(2)); rd = .1 * r200; ep = -(1 + 3 * c) / (1 + c) + r200 / rd
        r = np.geomspace(1e-4 * s.rs, 8 * r200, ng); y = r / s.rs; rho = 1 / (y * (1 + y) ** 2); out = r > r200
        rho[out] = 1 / (c * (1 + c) ** 2) * (r[out] / r200) ** ep * np.exp(-(r[out] - r200) / rd)
        dm = 4 * math.pi * r ** 3 * rho; lr = np.log(r); M = np.concatenate([[0.], np.cumsum(.5 * (dm[1:] + dm[:-1]) * np.diff(lr))]) + 2 * math.pi * rho[0] * r[0] ** 3   # inside r[0]: rho ~ 1/r
        s.rhos = q / M[-1]; s.r, s.rho, s.Mc = r, rho * s.rhos, M * s.rhos; s.Mb_r = s.mb(r); Mt = s.Mc + s.Mb_r
        ig = G * Mt / r; s.psi = np.concatenate([np.cumsum((.5 * (ig[1:] + ig[:-1]) * np.diff(lr))[::-1])[::-1], [0.]]) + G * Mt[-1] / r[-1]
        s.Dmid = 2 * math.pi * G * s.rhos * s.rs      # the charge's own pull at the middle, in (km/s)^2/kpc
    def mb(s, r): return s.Mb * (r / (r + s.ab)) ** 2 if s.ab > 0 else s.Mb + 0 * np.asarray(r, float)
    def mc(s, r): return np.interp(np.log(r), np.log(s.r), s.Mc)
    def psi_of(s, r): return np.interp(np.log(r), np.log(s.r), s.psi)

def eddington(psi, rho, lr, nu=160):
    """f(E) for a round body of density rho in the potential psi (arrays along log radius lr, psi falling): Eddington's formula. The energies are psi at the
    grid's own radii (fine where f is steep), the inner integral has its points crowded where the integrand peaks, the outer derivative is taken in logs.
    Returns E (rising) and f."""
    p, d, l = psi[::-1], rho[::-1], lr[::-1]; lp, ld = np.log(p), np.log(np.maximum(d, 1e-300)); g = np.maximum(d / p * np.gradient(ld, lp), 1e-300); lg = np.log(g)
    x, w = np.polynomial.legendre.leggauss(nu); t = .5 * (x + 1); u = t ** 3; wu = 1.5 * w * t * t; E = p[2:-2]      # u in (0, 1), times sqrt(E)
    P = E[:, None] * (1 - u[None, :] ** 2); gi = np.exp(np.interp(np.log(P), lp, lg, left=-700.)); I = np.maximum(2 * np.sqrt(E) * (gi * wu[None, :]).sum(1), 1e-300)
    f = I * np.gradient(np.log(I), l[2:-2]) / np.gradient(E, l[2:-2]) / (math.sqrt(8) * math.pi ** 2); return E, np.maximum(f, 0.)

def draw(h, n, seed, nx=96):
    """n bits of charge from the halo's own distribution: radius, speed, the cosine between them. Returns r, E (binding energy), L"""
    rg = np.random.default_rng(seed); E, f = eddington(h.psi, h.rho, np.log(h.r)); lf = np.log(np.maximum(f, 1e-300)); lE = np.log(E)
    r = np.exp(np.interp(rg.random(n) * h.q, h.Mc, np.log(h.r))); ps = h.psi_of(r); x = (np.arange(nx) + .5) / nx
    e = ps[:, None] * (1 - x[None, :] ** 2); pv = x[None, :] ** 2 * np.exp(np.interp(np.log(e), lE, lf, left=-700., right=lf[-1])); cdf = np.cumsum(pv, 1); cdf /= cdf[:, -1:]
    uu = rg.random(n); j = (cdf < uu[:, None]).sum(1); lo = np.where(j > 0, cdf[np.arange(n), np.maximum(j - 1, 0)], 0.); hi = cdf[np.arange(n), np.minimum(j, nx - 1)]
    xs = (j + np.clip((uu - lo) / np.maximum(hi - lo, 1e-300), 0, 1)) / nx; v = xs * np.sqrt(2 * ps); mu = rg.uniform(-1, 1, n); return r, ps - .5 * v * v, r * v * np.sqrt(1 - mu * mu)

def nearest(h, r, E, L, it=60):
    """the nearest point to the middle on each bit's path: inner root of 2 (psi(x) - E) x^2 = L^2"""
    lo = np.full(len(r), h.r[0]); hi = r.copy(); fn = lambda x: 2 * (h.psi_of(x) - E) * x * x - L * L; below = fn(lo) >= 0
    for _ in range(it):
        mid = np.sqrt(lo * hi); neg = fn(mid) < 0; lo = np.where(neg, mid, lo); hi = np.where(neg, hi, mid)
    return np.where(below, h.r[0], np.sqrt(lo * hi))

# ---------------------------------------------------------------- one body
def edge(Mtot, dens): return (3 * Mtot / (4 * math.pi * 200 * dens)) ** (1 / 3.)
def c_top(q, r200, Mb, a0, d0=D0):
    """largest concentration at which the charge's own pull stays below d0 a0 everywhere (it is largest at the middle)"""
    lo, hi = .05, 400.
    for _ in range(50):
        c = math.sqrt(lo * hi); lo, hi = (c, hi) if Halo(q, c, r200, Mb, 0., ng=260).Dmid < d0 * a0 else (lo, c)
    return math.sqrt(lo * hi)
def q_law(r, Mbr, a0):
    n = G * Mbr / (a0 * r * r); return (law_E(n) - n) * a0 * r * r / G
def body(Mb, R, a0, k=1., rh_over_R=.55, dens=RHOC, cfac=1.02, d0=D0, seed=1, n=None):
    """the partly settled state of one galaxy. Returns P for rows (a) and (b), and what goes with them"""
    n = n or NS; q = RATIO * Mb / k; r200 = edge(q + Mb, dens); ct = c_top(q, r200, Mb, a0, d0) if d0 > 1e-4 else 1.; c = cfac * ct; h = Halo(q, c, r200, Mb, rh_over_R * R)
    r, E, L = draw(h, n, seed); rp = nearest(h, r, E, L); r1max = math.sqrt(G * q / (a0 * d0)); o = dict(c_top=ct, c=c, r200=r200, r1max=r1max)
    srt = np.sort(rp); Fa = lambda x: np.searchsorted(srt, x) / n; rr = np.geomspace(.05 * h.rs, 3 * max(r1max, r200), 500); grow = Fa(rr[0]) > (rr[0] / r1max) ** 2; o["grow"] = bool(grow); o["lead"] = float(Fa(rr[0]) / (h.mc(rr[0]) / q))
    if grow:
        stop = Fa(rr) <= (rr / r1max) ** 2; ra = float(rr[np.argmax(stop)]) if stop.any() else float(rr[-1]); F = float(Fa(ra))
        for _ in range(200):      # polish: r = r1max sqrt(F(r))
            ra2 = r1max * math.sqrt(max(float(Fa(ra)), 1e-12)); done = abs(ra2 - ra) < 1e-5 * ra; ra = ra2
            if done: break
        F = float(Fa(ra))
    else: ra, F = 0., 0.
    # row (b): the paths drawn in as the middle grows heavier: nearest point times the mass inside it is kept
    act = rp * (h.mc(rp) + h.mb(rp)); Fb = F
    for _ in range(400):
        rb = r1max * math.sqrt(max(Fb, 1e-12)); new = float((act < rb * (q * Fb + h.mb(rb))).mean()) if Fb > 0 else 0.
        if abs(new - Fb) < 1e-6: break
        Fb = max(new, Fb)
    rb = r1max * math.sqrt(Fb) if Fb > 0 else 0.
    nR = G * h.mb(R) / (a0 * R * R); gl = a0 * law_E(nR); xs = np.geomspace(1e-3 * R, 1e3 * R, 4000); ql = q_law(xs, h.mb(xs), a0)
    for tag, Fs, rs_, settled in (("a", F, ra, rp < ra), ("b", Fb, rb, act < rb * (q * Fb + h.mb(rb)) if Fb > 0 else np.zeros(n, bool))):
        qs = q * Fs; rfull = float(np.interp(qs, ql, xs)) if qs > 0 else 0.; un = ~settled; m = q / n
        if tag == "a": qu = m * float((un & (r < R)).sum())
        else:          # the unsettled charge drawn in too: shells keep their order, radius times mass inside kept
            ru = np.sort(r[un]); inv = ru * (h.mc(ru) + h.mb(ru)); j = np.arange(len(ru)) * m; lo, hi = np.full(len(ru), 1e-3 * h.r[0]), ru.copy()
            for _ in range(50):
                mid = np.sqrt(lo * hi); big = mid * (qs + h.mb(mid) + j) > inv; hi = np.where(big, mid, hi); lo = np.where(big, lo, mid)
            qu = m * float((np.sqrt(lo * hi) < R).sum())
        qin = min(qs, float(q_law(R, h.mb(R), a0))) if R < rfull else qs; qin_tot = qin + (qu if R >= rfull else 0.)
        P = 0. if R < rfull else math.log10((G * (h.mb(R) + qin_tot) / (R * R)) / gl)
        o.update({"P_" + tag: P, "F_" + tag: Fs, "rstar_" + tag: rs_, "rfull_" + tag: rfull, "qin_" + tag: qin_tot / Mb})
    hu = Halo(q, ct, r200, Mb, rh_over_R * R); o["P_unlit"] = math.log10((G * (h.mb(R) + float(hu.mc(R))) / (R * R)) / gl)      # the same body just before it lights: shown only
    o["P_all"] = math.log10((G * (h.mb(R) + q) / (R * R)) / gl); o["rfull_all"] = float(np.interp(q, ql, xs)); return o

ROWS = dict(main={}, point=dict(rh_over_R=0.), k084=dict(k=.84), mean=dict(dens=RHOC * OM), c12=dict(cfac=1.2), k0414=dict(k=.414), k03=dict(k=.3), sab=dict(k=.1), ka5=dict(rh_over_R=0., d0=1e-6))
for cf in CURVE:
    if cf not in (1.02, 1.2): ROWS["c%g" % cf] = dict(cfac=cf)
def galaxies():
    import unl1 as U; sys.argv = ["x"]; S = U.hbm4.load(); out = []
    for nm in ("A", "C"):
        b = U.body(S[nm], U.A0["alt"]); out += [(nm, float(m), float(r)) for m, r in zip(b["Mb"], b["R"])]
    return out
def one(a):
    i, ft, Mb, R = a; return i, ft, {row: body(Mb, R, A0[ft], seed=1000 + i, **kw) for row, kw in ROWS.items()}
def run():
    import multiprocessing as mp; gal = galaxies(); jobs = [(i, ft, m, r) for i, (nm, m, r) in enumerate(gal) for ft in FTS]; res = {ft: [None] * len(gal) for ft in FTS}; t0 = time.time()
    with mp.Pool(int(os.environ.get("UNL4_PROCS", "6"))) as pool:
        for k, (i, ft, o) in enumerate(pool.imap_unordered(one, jobs, chunksize=2)):
            res[ft][i] = o
            if k % 40 == 0: print("%d of %d, %.0f s" % (k + 1, len(jobs), time.time() - t0), flush=True)
    json.dump(dict(gal=gal, res=res, n=NS, seconds=time.time() - t0), open(W + "/rows.json", "w")); print("done, %.0f s" % (time.time() - t0), flush=True)

# ---------------------------------------------------------------- known answers 1 to 3
def ka():
    out = {}
    # 1: a Hernquist body alone (G = M = a = 1), against Hernquist's own distribution
    r = np.geomspace(1e-5, 1e5, 1400); rho = 1 / (2 * math.pi * r * (1 + r) ** 3); psi = 1 / (1 + r); E, f = eddington(psi, rho, np.log(r)); q = np.sqrt(E)
    fa = (3 * np.arcsin(q) + q * np.sqrt(1 - q * q) * (1 - 2 * q * q) * (8 * q ** 4 - 8 * q * q - 3)) / (8 * math.sqrt(2) * math.pi ** 3 * (1 - q * q) ** 2.5)
    k = (E > 1 / (1 + 198.5)) & (E < 1 / (1 + .1112)); out["K1"] = float(np.abs(f[k] / fa[k] - 1).max())      # psi at the radii that hold 1 and 99 per cent of the mass
    # 2, 3: a halo like the 143's middle (charge 5.41 x 1.4e9 Msun, c = 6, ordinary matter round)
    Mb, R = 1.4e9, 8.2; qq = RATIO * Mb; r200 = edge(qq + Mb, RHOC); h = Halo(qq, 6., r200, Mb, .55 * R); dr = [draw(h, 400000, 7 + j) for j in range(10)]; rr, EE, LL = (np.concatenate([d[i] for d in dr]) for i in range(3)); v2 = 2 * (h.psi_of(rr) - EE)      # four million bits: the inner bins' own noise is then under 0.01
    Mt = h.Mc + h.Mb_r; lr = np.log(h.r); ig = h.rho * G * Mt / h.r; tail = np.concatenate([np.cumsum((.5 * (ig[1:] + ig[:-1]) * np.diff(lr))[::-1])[::-1], [0.]]); sig2 = tail / h.rho
    bins = np.geomspace(.1 * h.rs, 10 * h.rs, 13); worst = 0.
    for a, b in zip(bins[:-1], bins[1:]):
        m = (rr >= a) & (rr < b); dev = float(np.mean(v2[m] / 3 / np.interp(np.log(rr[m]), lr, sig2)) - 1); out.setdefault("K2_bins", []).append((round(math.sqrt(a * b) / h.rs, 3), int(m.sum()), round(dev, 4))); worst = max(worst, abs(dev))
    out["K2"] = float(worst); rp = nearest(h, rr, EE, LL); xs = np.geomspace(.02 * h.rs, 3 * r200, 200); F = np.array([(rp < x).mean() for x in xs]); inside = np.array([(rr < x).mean() for x in xs])
    out["K3_least"] = float((F - inside).min()); out["K3_far"] = float((rp < 3 * r200).mean()); out["share_inside_rs"] = float((rr < h.rs).mean()); out["share_paths_inside_rs"] = float((rp < h.rs).mean()); out["FULL"] = FULL; return out

# ---------------------------------------------------------------- the grade
def word_of(a, b, ft):
    mid, lo, hi = MEAS[ft]; x, y = min(a, b), max(a, b); return "A GAP AT REST" if x > hi else "BELOW THE RANGE" if y < lo else "NO GAP: A BODY THAT HAS JUST LIT SITS WHERE THE GALAXIES ARE"
def grade():
    L = []; SAB = []
    def P(*a, to=L):
        s = " ".join(str(x) for x in a); print(s, flush=True); to.append(s)
    if not os.path.exists(W + "/rows.json"): print("NOT COMPLETE: no rows"); return
    Rw = json.load(open(W + "/rows.json")); gal = Rw["gal"]; K = ka(); ok = True; out = dict(ka=K)
    P("UNL4: a body that kept its ordinary matter is short of cold charge. The partly settled state at rest for the 143; %d bits of charge drawn for each galaxy." % Rw["n"]); P(); P("Known answers:")
    k1 = K["K1"] < .02; k2 = K["K2"] < .03; k3 = K["K3_least"] >= 0 and K["K3_far"] > .999; ok &= k1 and k2 and k3
    P("  K1 Eddington's formula gives Hernquist's own distribution back: off by at most %.4f (line 0.02): %s" % (K["K1"], "holds" if k1 else "DOES NOT HOLD"))
    P("  K2 the speeds drawn against the balance of pressure and pull, 0.1 to 10 scale radii: off by at most %.4f (line 0.03): %s" % (K["K2"], "holds" if k2 else "DOES NOT HOLD"))
    P("  K3 share on paths that come inside r less share inside r, least %.4f (line 0); share on paths inside three times the edge %.5f (line 0.999): %s   [at one scale radius: %.3f inside, %.3f on paths that come inside]" % (K["K3_least"], K["K3_far"], "holds" if k3 else "DOES NOT HOLD", K["share_inside_rs"], K["share_paths_inside_rs"]))
    k4 = abs(FULL - 13.07) < .01; worst4 = 0.
    for i, (nm, Mb, R) in enumerate(gal[::12]):
        o = body(Mb, R, A0["alt"], k=RATIO / FULL, rh_over_R=0., d0=1e-6, seed=5, n=4000); worst4 = max(worst4, abs(o["P_a"]), abs(o["rfull_a"] / math.sqrt(G * Mb / (A0["alt"] * N0)) - 1))
    k4 = k4 and worst4 < 1e-3; ok &= k4      # also: the charge fills the law exactly out to the let-go radius of a point
    P("  K4 the law's full amount over the ordinary mass (a point): %.3f (13.07); a body with that much, all settled: |P| at most %.1e (line 0.001): %s" % (FULL, worst4, "holds" if k4 else "DOES NOT HOLD"))
    for ft in FTS:
        q = [(o["ka5"]["P_a"], o["ka5"]["P_all"]) for o, g in zip(Rw["res"][ft], gal) if o["ka5"]["rfull_a"] < g[2]]; w5 = max(abs(a - b) for a, b in q) if q else 9.; k5 = w5 < 1e-3 and len(q) > 20; ok &= k5
        P("  K5 %-9s threshold 1e-6, all charge settles: P against log10 of (1 + 5.41) ordinary pulls over the law's, %d galaxies with r_full inside R: off by at most %.1e (line 0.001): %s" % (ft, len(q), w5, "holds" if k5 else "DOES NOT HOLD"))
    if not ok: P(); P("WORD: NOT EVALUABLE, a known answer does not hold"); open(OUT + "/unl4.out", "w").write("\n".join(L) + "\n"); return
    for ft in FTS:
        mid, lo, hi = MEAS[ft]; res = Rw["res"][ft]; mean = lambda row, key: float(np.mean([o[row][key] for o in res])); med = lambda row, key: float(np.median([o[row][key] for o in res]))
        a, b = mean("main", "P_a"), mean("main", "P_b"); w = word_of(a, b, ft); frag = []; P(); P("%s   measured, as one group: %+.3f, range %+.3f to %+.3f; UNL2's second group %+.3f" % (ft, mid, lo, hi, SECOND[ft]))
        P("  a body that has just lit (c = 1.02 c_top, k = 1, ordinary matter round): mean P  row (a) %+.3f   row (b) %+.3f" % (a, b))
        for tag, row in (("the ordinary matter as a point", "point"), ("k = 0.84", "k084"), ("the edge at 200 times the mean matter density", "mean"), ("c = 1.2 c_top", "c12")):
            ww = word_of(mean(row, "P_a"), mean(row, "P_b"), ft); P("    row, %-46s (a) %+.3f  (b) %+.3f   %s" % (tag + ":", mean(row, "P_a"), mean(row, "P_b"), ww))
            if ww != w: frag.append(tag)
        full = w + (", FRAGILE (" + "; ".join(frag) + ")" if frag else ""); P("  WORD: %s" % full); P("  shown, no vote:")
        P("    1. mean P against c over c_top:"); cv = []
        for cf in CURVE:
            row = "main" if cf == 1.02 else "c12" if cf == 1.2 else "c%g" % cf; cv.append((cf, mean(row, "P_a"), mean(row, "P_b"), mean(row, "F_a"), mean(row, "F_b"), med(row, "c")))
            P("         c/c_top %-5g (middle c %5.1f)   row (a) %+.3f   row (b) %+.3f   share settled (a) %.2f  (b) %.2f" % (cf, cv[-1][5], cv[-1][1], cv[-1][2], cv[-1][3], cv[-1][4]))
        for tag, lvl in (("the measured middle", mid), ("the range's upper end", hi)):
            for nm, col in (("a", 1), ("b", 2)):
                y = [c[col] for c in cv]; x = [c[0] for c in cv]; s = "above it already at 1.02" if y[0] > lvl else "not reached up to 4" if max(y) < lvl else "at c/c_top %.2f" % float(np.interp(lvl, y, x)) if all(np.diff(y) >= 0) else "the curve is not rising throughout; see the rows"
                P("         row (%s) passes %s: %s" % (nm, tag, s))
        P("    2. main row, middle of the 143: c_top %.1f; share settled (a) %.2f (b) %.2f; r* over R (a) %.2f (b) %.2f; r_full over R (a) %.2f (b) %.2f; cold mass inside R over ordinary (a) %.2f (b) %.2f; the lit zone grows from the middle in %d of %d (share on paths inside 0.05 scale radii over share inside: %.1f)"
          % (med("main", "c_top"), med("main", "F_a"), med("main", "F_b"), np.median([o["main"]["rstar_a"] / g[2] for o, g in zip(res, gal)]), np.median([o["main"]["rstar_b"] / g[2] for o, g in zip(res, gal)]), np.median([o["main"]["rfull_a"] / g[2] for o, g in zip(res, gal)]), np.median([o["main"]["rfull_b"] / g[2] for o, g in zip(res, gal)]), med("main", "qin_a"), med("main", "qin_b"), sum(o["main"]["grow"] for o in res), len(res), med("main", "lead")))
        P("    2b. spread of P over the 143, main row: (a) 16 to 84 per cent %+.3f to %+.3f; (b) %+.3f to %+.3f; all charge settled: mean %+.3f" % (*np.percentile([o["main"]["P_a"] for o in res], [16, 84]), *np.percentile([o["main"]["P_b"] for o in res], [16, 84]), mean("main", "P_all")))
        P("    2c. the same bodies just before they light (c = c_top, nothing settled): mean P %+.3f; so at rest, with this amount, nothing lies between %+.3f and %+.3f" % (mean("main", "P_unlit"), mean("main", "P_unlit"), min(a, b)))
        P("    3. against UNL2's second group (%+.3f): row (a) %+.3f, row (b) %+.3f from it" % (SECOND[ft], a - SECOND[ft], b - SECOND[ft]))
        P("    5. with more charge: k = 0.414: (a) %+.3f (b) %+.3f;  k = 0.3: (a) %+.3f (b) %+.3f" % (mean("k0414", "P_a"), mean("k0414", "P_b"), mean("k03", "P_a"), mean("k03", "P_b")))
        sa, sb = mean("sab", "P_a"), mean("sab", "P_b"); sw = word_of(sa, sb, ft); bites = sw != w and min(sa, sb) >= -.10
        P("sabotage, %s: ten times the charge (k = 0.1): mean P (a) %+.3f (b) %+.3f; the word becomes %s (it was %s): %s" % (ft, sa, sb, sw, w, "BITES" if bites else "DOES NOT BITE"), to=SAB)
        out[ft] = dict(word=full, a=a, b=b, curve=cv, fragile=frag, sab=(sa, sb))
    P(); P("    seconds: %.0f" % Rw["seconds"]); open(OUT + "/unl4.out", "w").write("\n".join(L) + "\n"); open(OUT + "/unl4_SAB_ten_times_the_charge.out", "w").write("\n".join(SAB) + "\n"); json.dump(out, open(OUT + "/unl4.json", "w"), indent=1)

if __name__ == "__main__":
    a = sys.argv[1]
    if a == "ka": print(json.dumps(ka(), indent=1))
    elif a == "run": run()
    else: grade()
