"""WGH2 common parts (FROZEN_CRITERIA.md, 8bd0979ad8): WGH1's pairs, rings and model on DECADE's sky, WFI7's reading of the DECADE shapes. Nothing here prints a signal.
Set by itself: MGP1_SCRATCH, WGH1_TREE (WGH1's own), WFI7_STORE (read only: sign.txt, H). Big files: _external_data/wgh2. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, glob, time, math, json, ctypes, subprocess; sys.dont_write_bytecode = True; T0 = time.time()
HD = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HD); X = os.path.join(os.path.dirname(UP), "_external_data"); ST = os.path.join(X, "wgh2"); os.makedirs(ST, exist_ok=True)
os.environ.setdefault("MGP1_SCRATCH", X + "/ktp1/sc"); os.environ.setdefault("WGH1_TREE", X + "/kwh1/tree/closure_2026_12_22/MGP1_many_galaxy_pairs"); os.environ["WFI7_STORE"] = X + "/wfi7"
sys.path[:0] = [UP + "/WGH1_weighed_pairs", UP + "/WFI7_equal_mass_by_light"]
import wgh1_core as W1; from wgh1_core import np, cKDTree, R1, RG, C, lone, weights, GRP, RC, NR_; import wfi7_shear as SH; SH.ED = W1.ED; SH.NR = len(RC); import wfi7_new as N; from scipy.stats import chi2
MO = np.load(X + "/wgh1/model.npz"); G3 = [g[0] for g in GRP]; NP, NRAND = 20, 200; LG = []; BAD = []; ZM = N.ZM; END = "WGH2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
def P(s=""): print(s, flush=True); LG.append(s)
def ck(ok, s):
    BAD.append(not ok); P(("PASS " if ok else "FAIL ") + s)
def verdict(): P("ALL PASS" if not sum(BAD) else f"{sum(BAD)} FAIL")
def done(nm): P(END); open(f"{HD}/wgh2_{nm}.out", "w").write("\n".join(LG) + "\n")
def loop():
    """WFI7's loop, compiled into this lane's store"""
    p = ST + "/loop.so"; subprocess.run(["cc", "-O3", "-shared", "-fPIC", "-o", p, UP + "/WFI7_equal_mass_by_light/wfi7_loop.c", "-lm"], check=True); return ctypes.CDLL(p)
def sources():
    """the frozen blocks, WFI7's response, bias and sign: ra, dec, e1, e2, weight, the bin's mean redshift"""
    sg = float(open(X + "/wfi7/sign.txt").read()); v = [np.load(os.path.join(N.RAW, q)) for q in open(HD + "/blocks.txt").read().split()]; b = np.concatenate([q[:, 5] for q in v]).astype(int) - 1; x = np.empty((6, len(b)))
    for i in range(5): x[i] = np.concatenate([q[:, i] / N.SC[i] for q in v])
    x[0] = N.con(x[0]); r = np.where(x[0] < 285, N.RESP["n"][b], N.RESP["s"][b]) * (1 + N.MB[b]); x[2] /= r; x[3] *= sg / r; x[4] *= r * r; x[5] = ZM[b]; return x
def findpairs(on, keep):
    """WGH1's wgh1_pairs.py with another sky: on = both members on usable sky; keep(rows a, rows b) = a last cut"""
    from astropy.io import fits; c = R1.catalogue(); D = fits.open(X + "/desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits", memmap=True)[1].data; ra, de = np.array(D["RA"], float), np.array(D["DEC"], float); ok = on(ra, de); un = np.flatnonzero(~c["meas"]); TU = cKDTree(c["u"][un]); out = {}
    for nm, z0, z1, _ in GRP:
        g = np.flatnonzero(c["meas"] & (c["z"] > z0 - .01) & (c["z"] < z1 + .01) & (c["lm"] > 10.2)); u, z, lm, DA, ap = (c[k][g] for k in ("u", "z", "lm", "DA", "ap")); cand = (z > z0) & (z < z1) & (lm >= 10.6) & (lm < 11.4) & ok[g]; h = np.flatnonzero(cand); nb = cKDTree(u).query_ball_point(u[h], 1. / DA[h], workers=3); n = np.array([len(q) for q in nb]); I = np.repeat(h, n); J = np.concatenate([np.array(q, int) for q in nb]); k = I != J; I, J = I[k], J[k]; dv = C * (z[J] - z[I]) / (1 + z[I]); R = np.sqrt(((u[J] - u[I]) ** 2).sum(1)) * DA[I] * 1e3; mb = np.full(len(g), 99.)
        for t, q in zip(h, TU.query_ball_point(u[h], .3 / DA[h], workers=3)): mb[t] = c["ap"][un[q]].min() if len(q) else 99.
        k = np.abs(dv) < 1500; a, b, r, v = lone(I[k], J[k], R[k], dv[k], lm, cand, .4, 1000., lambda a, b: min(mb[a], mb[b]) <= max(ap[a], ap[b])); e = keep(dict(ra=ra, de=de), g[a], g[b]); a, b, r, v = a[e], b[e], r[e], v[e]; q = c["q"][g]
        out.update({f"{nm}_{k}": y for k, y in dict(ra=np.c_[ra[g[a]], ra[g[b]]], de=np.c_[de[g[a]], de[g[b]]], z=(z[a] + z[b]) / 2, R=r, dv=v, l1=lm[a], l2=lm[b], red=(q[a] == 1).astype(int) + (q[b] == 1)).items()})
    return out
def template(D):
    """WGH1's simulated signal per recipe and ring, weighted to these pairs"""
    S = dict(R=MO["R"], l1=MO["l1"], l2=MO["l2"]); w = weights(S, D); return np.array([np.average(t, axis=0, weights=w) for t in MO["T"]])
def table(T):
    """a ring signal as WFI7's loop wants it: ln R of the first radius, step, values"""
    lr = np.linspace(np.log(50), np.log(1050), 90); y = np.exp(np.interp(lr, np.log(RC), np.log(T))); lo = lr < np.log(RC[0]); y[lo] = T[0] * np.exp((lr[lo] - np.log(RC[0])) * np.log(T[1] / T[0]) / np.log(RC[1] / RC[0])); return lr[0], lr[1] - lr[0], y
