"""WFI3: Simba as a second yardstick for WFI2 / A4. stages: check (random colours), real. kappa = 1/2, 5.41 and L* are FITTED. Simulation catalogues are read only."""
import json, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(HERE), "WFI2_same_average_company"))
import wfi2_lib as L, wfi2_a4 as A
import h5py, numpy as np
from scipy.spatial import cKDTree
from scipy.stats import chi2 as CH
SM, NB, NR = L.SM, L.NB, L.NR; OUT = []; TAG = "_fixed" if "fixed" in sys.argv else ""
def say(t): print(t, flush=True); OUT.append(t)
def scales(lm, Vs):
    _, _, z, l, _, fl, _, _ = L.cat(); ms = (fl == 0) | (fl == -1); a = np.sort(lm)[::-1]; out = {}
    for s in SM: V = (L.dist(L.ZR[s][1]) ** 3 - L.dist(L.ZR[s][0]) ** 3) * L.AREA / 41253 * 4 * np.pi / 3; m = (z > L.ZR[s][0]) & (z < L.ZR[s][1]); t = np.arange(L.LC[s] - .1, 11.76, .05); n = np.array([np.sqrt((m & (l > x)).sum() * (m & ms & (l > x)).sum() / L.MEAS) for x in t]) / V * Vs; out[s] = (np.interp(n, np.arange(1, len(a) + 1), a), t)
    return out
def parts(X, V, box, H, lm, extra, lmin):
    """X proper kpc, V km/s, box proper kpc, H km/s per proper kpc; three lines of sight; pairs with true depth below 2000 kpc"""
    host = np.flatnonzero(lm >= lmin); keep = np.flatnonzero(lm >= 9.0); T = cKDTree(X[keep] % box * (1 - 1e-12), boxsize=box); I, J = [], []
    for a in range(0, len(host), 4000): nbr = T.query_ball_point(X[host[a:a + 4000]] % box * (1 - 1e-12), 2240., workers=6); n = [len(x) for x in nbr]; I.append(np.repeat(np.arange(a, a + len(n)), n)); J.append(keep[np.concatenate([np.array(x, int) for x in nbr])])
    I, J = np.concatenate(I), np.concatenate(J); k = J != host[I]; I, J = I[k], J[k]; d = X[J] - X[host[I]]; d -= box * np.round(d / box); v = V[J] - V[host[I]]; r3 = np.sqrt((d ** 2).sum(1)); out = []
    for ax in range(3): o = [0, 1, 2]; o.remove(ax); R = np.hypot(d[:, o[0]], d[:, o[1]]); dv = v[:, ax] + H * d[:, ax]; k = (R < 1000) & (np.abs(dv) < 1500) & (np.abs(d[:, ax]) < 2000); out.append(dict(lms=lm[host], I=I[k], R=R[k], dv=dv[k], r3=r3[k], lmjs=lm[J[k]], gid=host, cell=(np.floor(X[host] % box / box * 3).astype(int) * [9, 3, 1]).sum(1), **{a_: b[host] for a_, b in extra.items()}))
    return out
def um():
    g = L.simcat(); h, a, Om = .678, .842842, .307; lm = np.log10(g['obs_sm'].astype(float)); f = 1e3 * a / h; H = 100 * np.sqrt(Om / a ** 3 + 1 - Om) * h / 1e3
    return parts(g['pos'][:, :3].astype(float) * f, g['pos'][:, 3:].astype(float), 250 * f, H, lm, dict(Mv=(g['m'] / h).astype(float), Rv=(g['r'] * a / h).astype(float), Vm=g['v'].astype(float), cen=g['upid'] == -1, ss=np.log10(np.maximum(g['obs_sfr'], 1e-6)).astype(float) - lm, rk=g['rank1'].astype(float)), 10.35), scales(lm, (250 / h) ** 3)
def simba():
    h = h5py.File(os.path.join(L.REPO, "_external_data", "simba_m100n1024_s50_caesar", "m100n1024_140.hdf5"), "r"); g = h["galaxy_data"]; at = h["simulation_attributes"].attrs; a = at["scale_factor"]; lm = np.log10(g["dicts/masses.stellar"][:]); p = g["parent_halo_index"][:]; hd = h["halo_data"]; q = lambda n: hd["dicts/virial_quantities." + n][:][p]; col = g["dicts/absmag.sdss_g"][:] - g["dicts/absmag.sdss_r"][:]
    return parts(g["pos"][:] * a, g["vel"][:], 147058.82 * a, 68 * at["E_z"] / 1e3, lm, dict(Mv=np.maximum(q("m200c"), 1e9), Rv=np.maximum(q("r200c"), 1.), Vm=np.maximum(q("circular_velocity"), 1.), cen=g["central"][:].astype(bool), ss=-col, sf=np.log10(np.maximum(g["sfr"][:], 1e-5)) - lm - 1e-3 * col, rk=np.zeros(len(lm))), 10.0), scales(lm, 147.05882 ** 3)
def nolight(S, fix=True):
    """Simba galaxies without any light in the catalogue (g = r = 100, so g - r = 0) are not blue: put them last (DEPARTURES 6)"""
    n = [int((x["ss"] == 0).sum()) for x in S[0]]; print("hosts without light:", n[0], "of", len(S[0][0]["ss"]), "; counted as red" if fix else "; ranked bluest, as in the first run")
    if fix:
        for x in S[0]: x["sf"] = np.where(x["ss"] == 0, -99., x["sf"]); x["ss"] = np.where(x["ss"] == 0, -9., x["ss"])
    return S
def top(v, P, sh):
    b = np.zeros(P["N"], bool)
    for i in range(NR): k = np.flatnonzero(P["ir"] == i); b[k[v[k] > np.quantile(v[k], 1 - sh[i])]] = True if len(k) else False
    return b
def stats(C, PS, lab, mult=None):
    """18 numbers and company ratios; lab(part, prepared, share) -> blue"""
    v, q = [], []
    for s in SM: r = A.meas(PS[s], [lab(x, P, SH[s]) for x, P in zip(C[0], PS[s])], [np.ones(P["N"]) if mult is None else mult[x["cell"][P["host"]]] for x, P in zip(C[0], PS[s])]); v.append(r[0]); q.append(r[1])
    return A.order(v), np.concatenate(q)
def redraw(C, PS, lab, n): return np.array([stats(C, PS, lab, np.bincount(np.random.default_rng([4, i]).integers(0, 27, 27), minlength=27).astype(float))[0] for i in range(n)])
def rnd(d): return lambda x, P, sh: np.random.default_rng([d, 5]).random(400000 if x["gid"].max() < 400000 else x["gid"].max() + 1)[x["gid"][P["host"]]] < sh[P["ir"]]
def cv(B): B = B[np.isfinite(B).all(1)]; return np.cov(B.T)
if __name__ == "__main__":
    os.chdir(HERE); st = sys.argv[1]; t0 = time.time(); np.seterr(all="ignore"); U, S = L.cached("w3um", um), nolight(L.cached("w3simba", simba), "fixed" in sys.argv); T = L.cached("data", L.data); w = L.cached("a4w", A.weights)["w"]; SKY = {s: A.prep(T, s, {}, None, w) for s in SM}; SH = {s: np.array([SKY[s]["blue"][SKY[s]["ir"] == i].mean() for i in range(NR)]) for s in SM}; pr = lambda C: {s: [A.prep(x, s, {}, C[1], np.full(len(x["I"]), L.MEAS), x["rk"]) for x in C[0]] for s in SM}; PU, PS = pr(U), pr(S)
    if st == "check":
        a = np.mean([stats(U, PU, rnd(d))[0] for d in range(6)], 0); b = np.array([stats(S, PS, rnd(100 + d))[0] for d in range(20)]); C = cv(redraw(S, PS, rnd(7), 200)) + cv(b) / 20 - 0; m = np.nanmean(b, 0) - a; c = float(m @ np.linalg.solve(C, m)); g = CH.sf(c, 18) > .01; say("random colours, Simba less UniverseMachine: speeds " + " ".join(f"{x:+.3f}" for x in m[:9]) + " | places " + " ".join(f"{x:+.3f}" for x in m[9:])); say(f"check 1: chi-square {c:.1f} for 18, chance {CH.sf(c, 18):.3f}: {'PASS' if g else 'FAIL'}"); json.dump(dict(ok=bool(g)), open("wfi3_check.json", "w"))
    else:
        assert json.load(open("wfi3_check.json"))["ok"]; Z = os.path.join(L.CACHE, "wfi3_sky.npz")
        A.SKY = {("main", s): SKY[s] for s in SM}; R = [A.j_sky((("main", s), [-1]))[0] for s in SM]; B = [A.j_sky((("main", s), list(range(200)))) for s in SM]; sky, qs = A.order([r[0] for r in R]), np.concatenate([r[1] for r in R]); Cs = cv(np.array([A.order([B[j][i][0] for j in range(3)]) for i in range(200)])); blk = np.tile(np.repeat(range(3), 3), 2); Cs[blk[:, None] != blk] = 0
        fam = [stats(U, PU, lambda x, P, sh, m=m, d=d: A.colours(P, m, 0., 0., 100 * d + int(10 * m), sh)) for m in np.linspace(0, .97, 6) for d in range(2)]; ul = np.array([np.polyval(np.polyfit([f[1][i % 9] for f in fam], [f[0][i] for f in fam], 2), qs[i % 9]) for i in range(18)])
        F = json.load(open(os.path.join(os.path.dirname(HERE), "WFI2_same_average_company", "wfi2_a4_real.json"))); full = np.load(os.path.join(L.CACHE, "wfi3_full.npy")) if os.path.exists(os.path.join(L.CACHE, "wfi3_full.npy")) else None
        if full is None:
            A.init(["main"]); full = A.order([A.ev(A.j_fam((("main", s), 0., 0., -1)), qs[3 * j:3 * j + 3]) for j, s in enumerate(SM)]); np.save(os.path.join(L.CACHE, "wfi3_full.npy"), full)
        cor = full - ul; f3 = lambda v: " ".join(f"{x:+.3f}" for x in v[:9]) + " | places " + " ".join(f"{x:+.3f}" for x in v[9:]); say("sky: speeds " + f3(sky)); say("UniverseMachine, light halos, full: " + f3(full)); say("   full less trimmed: " + f3(cor)); d = full - sky; J = {}
        for nm, lab in (("g - r (main)", lambda x, P, sh: top(P["ss"], P, sh)), ("star formation", lambda x, P, sh: top(x["sf"][P["host"]], P, sh))):
            v, q = stats(S, PS, lab); Cm = cv(redraw(S, PS, lab, 300)); say(f"Simba, {nm}: " + f3(v + cor)); say("   errors " + " ".join(f"{x:.3f}" for x in np.sqrt(np.diag(Cm)))); say("   ln company blue / red: Simba " + " ".join(f"{x:+.2f}" for x in q) + " | sky " + " ".join(f"{x:+.2f}" for x in qs)); C = Cm + Cs
            for lb, u in (("all 18", slice(None)), ("speeds only", slice(0, 9)), ("places only", slice(9, 18))):
                Ci = np.linalg.inv(C[u][:, u]); y = (v + cor - sky)[u]; e = (d[u] @ Ci @ d[u]) ** -.5; x = d[u] @ Ci @ y * e * e; c0, c1 = float(y @ Ci @ y), float((y - d[u]) @ Ci @ (y - d[u])); say(f"   {lb}: x {x:+.2f} +- {e:.2f}; chi-square against the sky {c0:.1f}, against UniverseMachine {c1:.1f}"); J[nm + ", " + lb] = [x, e, c0, c1]
            x, e = J[nm + ", all 18"][:2]; lo, hi = x - 2 * e, x + 2 * e; wd = "NOT EVALUABLE (error above .45)" if e > .45 else "SIMBA DOES AS THE FIRST SIMULATION DID" if lo > 0 and hi > 1 else "SIMBA FITS THE SKY" if hi < 1 and lo < 0 else "BETWEEN" if lo > 0 else "CANNOT TELL"; say(f"   word: {wd}"); J[nm] = wd
        v, q = stats(U, PU, lambda x, P, sh: top(P["ss"], P, sh)); say("UniverseMachine's own colours, trimmed: " + f3(v + cor) + "; ln company " + " ".join(f"{x:+.2f}" for x in q))
        for nm, C, P_ in (("UniverseMachine own colours", U, PU), ("Simba g - r", S, PS)):     # halo mass per companion, true space, centrals only, near cut
            t = []
            for s in SM:
                x, P = C[0][0], P_[s][0]; b = top(P["ss"], P, SH[s]); lmj = L.remap(x["lmjs"], C[1][s]); n3 = np.bincount(x["I"][(lmj > L.LC[s]) & (x["r3"] < x["Rv"][x["I"]])], minlength=len(x["lms"]))[P["host"]]; M_ = x["Mv"][P["host"]]
                for i in range(NB): k = (P["ib"] == i) & P["cen"]; r = lambda z: (M_[z].mean(), n3[z].mean()); (mb, nb_), (mr, nr_) = r(k & b), r(k & ~b); t.append(f"{mb / mr:.2f}/{nb_ / max(nr_, 1e-9):.2f}")
            say(f"{nm}, centrals: blue over red, mean halo mass / companions inside R200: " + "  ".join(t))
        json.dump(J, open(f"wfi3{TAG}.json", "w"), indent=0)
    say(f"{time.time() - t0:.0f} s"); open(f"wfi3_{st}{TAG}.out", "w").write("\n".join(OUT) + "\n")
