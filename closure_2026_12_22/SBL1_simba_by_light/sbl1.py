"""SBL1 main program: does Simba give the light bent round lone galaxies? Rules: FROZEN_CRITERIA.md; every choice left open there: DEPARTURES.md.
python3 -W ignore -B sbl1.py prep | checks | mutate | count | rows      (WFI7_STORE and WFI7_CAT as WFI7 used them)
Lone rule, neighbours, kernel and ring means are WFI7's own functions, imported unedited; only the box they work in is Simba's.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "cold" means cold dark energy, never a particle."""
import os, sys, json, math; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(HERE), "WFI7_equal_mass_by_light"))
import wfi7_sim as W, wfi7_lib as L, numpy as np
from scipy.stats import chi2; from scipy.integrate import quad
CA = os.path.join(HERE, "cache"); os.makedirs(CA, exist_ok=True); NC, IN, NR, EB, RM, ring = L.NC, L.IN, L.NR, L.EB, L.RM, L.ring; TZ = L.TZ
HS, OMS, ZS = .68, .3, .19202866820626086; AS = 1 / (1 + ZS); ES = math.sqrt(OMS * (1 + ZS) ** 3 + 1 - OMS); RHOC = 2.77536627e2 * HS ** 2 * ES ** 2        # Msun per proper kpc^3
xv = OMS * (1 + ZS) ** 3 / ES ** 2 - 1; DV = 18 * math.pi ** 2 + 82 * xv - 39 * xv ** 2                                                              # virial overdensity, Bryan and Norman 1998, as in UniverseMachine's halos
def box():
    """WFI7's functions read these four numbers of their module: Simba's box in comoving Mpc/h, z, km/s per comoving Mpc/h; every length and mass goes from 1/h units to H0 = 70 as there"""
    W.BOX, W.SA, W.OM = 100., AS, OMS; W.KP = 1e3 * AS / .7; W.VH = 100 * ES * AS
class Pass:                       # light() asks the kernel for a concentration from a speed; here the column already holds the concentration
    def __init__(s, k): s.k = k
    def conc(s, M, Rv, c): return np.clip(c, 2.5, 44.9)
    def __call__(s, *a, **k): return s.k(*a, **k)
# ------------------------------------------------------------------ halos
CG = np.geomspace(2.5, 45, 70); XG = np.geomspace(1e-4, 400, 6000)
def mtab():
    """mass inside x scale radii of WFI7's halo profile (NFW times (t^2/(t^2+x^2))^2, t = 2.6 c), one row per concentration"""
    o = []
    for c in CG: t = 2.6 * c; q = XG ** 2 / (1 + XG) ** 2 * (t * t / (t * t + XG ** 2)) ** 2; o.append(np.r_[0, np.cumsum(.5 * (q[1:] + q[:-1]) * np.diff(np.log(XG)))] + .5 * XG[0] ** 2)
    return np.array(o)
def dm14(M200):
    """concentration for 200 times critical, Dutton and Maccio 2014 (Planck), z of the box; M200 in Msun"""
    b = -.101 + .026 * ZS; a = .520 + .385 * math.exp(-.617 * ZS ** 1.21); return 10 ** (a + b * np.log10(np.maximum(M200, 1e8) * HS / 1e12))
def shape(M2, M5, M25, ms, c200=None):
    """virial mass (all matter), virial radius (proper kpc) and concentration (virial over scale radius) of WFI7's profile plus a point ms, through M200c exactly, scale radius by least squares on ln M500c and ln M2500c (c200 None) or r200/c200"""
    T = mtab(); lx = np.log(XG); n = len(M2); r = lambda M, d: (3 * np.maximum(M, 1.) / (4 * math.pi * d * RHOC)) ** (1 / 3); r2, r5, r25 = r(M2, 200), r(M5, 500), r(M25, 2500); h = lambda M: np.maximum(M - ms, .05 * M); cost, MV, RV = (np.empty((len(CG), n)) for _ in range(3))
    for i, c in enumerate(CG):
        m = lambda x: np.interp(np.log(x), lx, T[i]); Rv = 1.28 * r2
        for _ in range(25): rs = Rv / c; A = h(M2) / m(r2 / rs); Mt = A * m(np.full(n, c)) + ms; Rv = .5 * Rv + .5 * r(Mt, DV)
        rs = Rv / c; MV[i], RV[i] = Mt, Rv
        cost[i] = np.where(M5 > 0, np.log(A * m(r5 / rs) / h(M5)) ** 2, 0) + np.where(M25 > 0, np.log(A * m(r25 / rs) / h(M25)) ** 2, 0) if c200 is None else np.log(r2 / rs / c200) ** 2
    j = np.clip(cost.argmin(0), 1, len(CG) - 2); k = np.arange(n); y0, y1, y2 = cost[j - 1, k], cost[j, k], cost[j + 1, k]; d = np.clip(.5 * (y0 - y2) / np.maximum(y0 - 2 * y1 + y2, 1e-30), -1, 1); u = lambda a: a[j, k] + np.where(d > 0, d * (a[j + 1, k] - a[j, k]), d * (a[j, k] - a[j - 1, k])); return u(MV), u(RV), np.exp(u(np.repeat(np.log(CG)[:, None], n, 1))), np.sqrt(cost.min(0) / 2)
def prep():
    import h5py; f = h5py.File(os.path.join(L.EXT, "simba_m100n1024_s50_caesar", "m100n1024_140.hdf5"), "r"); at = f["simulation_attributes"].attrs; assert abs(at["scale_factor"] - AS) < 1e-6 and at["hubble_constant"] == HS and at["omega_matter"] == OMS and abs(at["critical_density"] / RHOC - 1) < 1e-3, (at["critical_density"], RHOC)
    g, h = f["galaxy_data"], f["halo_data"]; u = lambda d, w: (d[:].astype(float) if d.attrs["unit"] == w else 1 / 0); q = lambda k: u(h["dicts/virial_quantities." + k], "Msun"); cen = g["central"][:].astype(bool); par = g["parent_halo_index"][:].astype(int); ms = u(g["dicts/masses.stellar"], "Msun"); M2, M5, M25 = q("m200c"), q("m500c"), q("m2500c"); tot = u(h["dicts/masses.total"], "Msun"); r2 = u(h["dicts/virial_quantities.r200c"], "kpccm")
    big = M2 > 1e12; print("m200c against r200c, median", np.median(M2[big] / (4 * math.pi / 3 * 200 * RHOC * (r2[big] * AS) ** 3))); sc = np.zeros(len(M2)); sc[par[cen]] = ms[cen]
    print("central galaxies per halo at most", np.bincount(par[cen]).max(), "; centrals above 10^10.4 in halos without M200", ((M2[par] <= 0) & cen & (ms > 10 ** 10.4)).sum(), "; without M500 or M2500", (((M5[par] <= 0) | (M25[par] <= 0)) & cen & (ms > 10 ** 10.4)).sum())
    k = np.flatnonzero(M2 * HS > 5e9); a = [np.zeros(len(k)) for _ in range(4)]; H = M2[k] > 3e11
    for s, c2 in ((H, None), (~H, 1)):
        z = shape(M2[k][s], M5[k][s], M25[k][s], sc[k][s], None if c2 is None else dm14(M2[k][s]))
        for x, y in zip(a, z): x[s] = y
    p = shape(M2[k], M5[k], M25[k], sc[k], dm14(M2[k])); ix = np.full(len(M2), -1); ix[k] = np.arange(len(k)); col = g["dicts/absmag.sdss_g"][:].astype(float) - g["dicts/absmag.sdss_r"][:]
    np.savez(os.path.join(CA, "simba.npz"), pos=u(g["pos"], "kpccm") * HS / 1e3, vel=u(g["vel"], "km/s"), ms=ms, cen=cen, hid=ix[par], ssfr=np.log10(np.maximum(g["sfr"][:].astype(float), 1e-6)) - np.log10(ms), gr=col, hpos=u(h["minpotpos"], "kpccm")[k] * HS / 1e3, M=a[0], R=a[1], c=a[2], bad=a[3], Mp=p[0], Rp=p[1], cp=p[2], M200=M2[k], tot=tot[k])
    c = H & (sc[k] > 10 ** 10.4); print(f"halos kept {len(k):,}, fitted {H.sum():,}; overdensity {DV:.1f}; virial over M200 {np.median(a[0][c] / M2[k][c]):.3f}; concentration (virial) of centrals above 10^10.4: 16, 50, 84 per cent {np.percentile(a[2][c], [16, 50, 84]).round(2)}, by relation {np.percentile(p[2][c], [16, 50, 84]).round(2)}; misfit of ln M500, ln M2500, median {np.median(a[3][c]):.3f}; at the edges {np.mean((a[2][c] < 2.6) | (a[2][c] > 43)):.3f}; FoF mass over virial {np.median(tot[k][c] / a[0][c]):.3f}")
# ------------------------------------------------------------------ the sky, from WFI7's files
NM = ("kids", "new"); hb = lambda lm, i: np.clip(((lm - EB[i]) / .05 + 1e-6).astype(int), 0, 39)
def sky():
    """WFI7's printed rings (Y measured, e error, T UniverseMachine), its errors of a, and the star-mass histograms of its lenses, weighted by source weights as there"""
    J = {n: json.load(open(os.path.join(HERE, "..", "WFI7_equal_mass_by_light", f"wfi7_{n}_real.json"))) for n in NM}; p = os.path.join(CA, "hist.npz")
    if not os.path.exists(p):
        o = {}
        for n in NM:
            Z = np.load(os.path.join(L.STORE, f"lens_{n}.npz")); w = np.load(os.path.join(L.STORE, f"sums_{n}.npz"))["O2"][:, 2, :IN].sum(1)
            for i in range(NC):
                for s, q in (("all", 1), ("strict", Z["strict"]), ("red", Z["red"]), ("blue", ~Z["red"])): k = (Z["kl"] == i) & (np.asarray(q) == 1); o[f"{n}{i}{s}"] = np.bincount(hb(Z["lm"][k], i), w[k], 40)
        np.savez(p, **o)
    return J, dict(np.load(p))
def wts(b, mult, hs): hm = np.bincount(b, mult, 40); return mult * np.where(hm > 0, hs / np.maximum(hm, 1e-9), 0.)[b], hs[hm == 0].sum() / hs.sum()
def amp(Y, T, e, rg): w = np.zeros(NR); w[rg] = 1 / np.asarray(e)[rg] ** 2; return float((w * Y * T).sum() / (w * T * T).sum())
class UM:
    """WFI7's own simulated hosts"""
    def __init__(s):
        F = np.load(os.path.join(L.STORE, "sim_2720.npz")); s.C = []
        for i in range(NC): g = lambda k, a=0: np.concatenate([F[f"{i}{x}_{k}"] for x in range(3)], a).astype(float); s.C.append(dict(T=g("B", 1).sum(0), mult=g("mult"), strict=g("strict"), M=g("M"), b=hb(g("lm"), i), sat=g("sat")))
    def T(s, i, hs, k="mult"): v = wts(s.C[i]["b"], s.C[i][k], hs)[0]; return ring((v[:, None] * s.C[i]["T"]).sum(0) / v.sum()), float(np.log10(np.average(s.C[i]["M"], weights=v)))
# ------------------------------------------------------------------ Simba's lone galaxies and their light
def scale_N(lms):
    c = L.cat(); return W.scales(c, np.sort(lms)[::-1], L.AREA)
class Simba:
    def __init__(s, read="S", iso=L.ISO, halo="own", blur=0., nb=1, shift=0., shuffle=None, seed=7):
        box(); Z = np.load(os.path.join(CA, "simba.npz")); K = Pass(W.kernel(2.6)); lms = np.log10(Z["ms"]); cen, hid, pos, vel = Z["cen"], Z["hid"], Z["pos"], Z["vel"]; M, R, c = (Z[k].copy() for k in (("Mp", "Rp", "cp") if halo == "relation" else ("M", "R", "c")))
        if halo == "fof": q = np.maximum(Z["tot"], 1.); R = R * (q / M) ** (1 / 3); M = q
        if shuffle is not None: h = hid[cen & (lms > 10)]; q = np.random.default_rng(shuffle).permutation(h); M[h], R[h], c[h] = M[q], R[q], c[q]
        k = M * HS > 1e10; ix = np.where(k, np.cumsum(k) - 1, -1); H = np.c_[Z["hpos"], M * HS, R * HS / AS, c][k]; hd = ix[hid]                     # WFI7's columns: comoving Mpc/h, Msun/h, comoving kpc/h; the last one is the concentration
        m, r, cc = (H[np.maximum(hd, 0), j].copy() for j in (3, 4, 5)); S = np.flatnonzero(~cen & (lms > 10)); C = np.flatnonzero(cen & (hd >= 0) & (lms > 10)); C = C[np.argsort(lms[C])]; t = C[np.clip(np.searchsorted(lms[C], lms[S]), 0, len(C) - 1)]; f = SUB; msub = np.minimum(f * m[t], .5 * m[S]); r[S] = r[t] * (msub / m[t]) ** (1 / 3); cc[S] = cc[t]; m[S] = msub; g = dict(pos=np.c_[pos, vel], m=m, r=r, v=cc)
        rng = np.random.default_rng(seed); s.C = []; sc = scale_N(lms) if read == "N" else None; s.sc = sc
        for i in range(NC):
            o = []
            for b in range(nb):
                lm = (lms if sc is None else W.remap(lms, sc[i])) + shift + (blur * rng.standard_normal(len(lms)) if blur else 0.)
                for ax in range(3):
                    D = [W.loners(pos, vel, lm, i, ax, rng.random(len(lm)) < L.MEAS, iso) for _ in range(W.NDR)]; h = np.unique(np.concatenate(D)); h = h[hd[h] >= 0]; T = np.stack(W.light(K, g, H, h, ax, 10 ** lm[h], ~cen[h], hd[h])); o.append(dict(T=T.sum(0), own=T[0], id=h, mult=sum(np.isin(h, d).astype(float) for d in D), b=hb(lm[h], i), sat=~cen[h], M=m[h] / .7, room=((np.clip((pos[h] / 50).astype(int), 0, 1)) @ np.array([4, 2, 1])), ss=Z["ssfr"][h], gr=Z["gr"][h], lm=lm[h], c=cc[h], n=np.mean([len(d) for d in D]), all=int(((lm >= EB[i]) & (lm < EB[i + 1])).sum())))
            s.C.append({k_: np.concatenate([x[k_] for x in o]) if np.ndim(o[0][k_]) else np.mean([x[k_] for x in o]) for k_ in o[0]})
    def T(s, i, hs, on=1.): x = s.C[i]; v, lost = wts(x["b"], x["mult"] * on, hs); return ring((v[:, None] * x["T"]).sum(0) / v.sum()), float(np.log10(np.average(x["M"], weights=v))), lost, v
SUB = .3
def um_sub():
    """present mass of UniverseMachine's satellites over that of centrals at equal star mass, 10^10.6 to 10^11.7: what a satellite's own halo keeps"""
    g, h = W.base(); x = np.log10(g["obs_sm"]); c = g["upid"] == -1; b = np.arange(10.6, 11.71, .1); o = [np.median(g["m"][~c & (x >= a) & (x < a + .1)]) / np.median(g["m"][c & (x >= a) & (x < a + .1)]) for a in b[:-1]]; return o
# ------------------------------------------------------------------ measure and word
def measure(Q, J, hist, sel="all", row=None, rg=slice(0, IN), skies=NM, um=None):
    """a per class joined over the skies, own errors, box covariance. row: WFI7's row whose own errors (and, for the stricter lone rule, amplitudes) are used"""
    A, S, o = np.zeros((9, NC)), np.zeros(NC), {}
    for i in range(NC):
        q = []
        for n in skies:
            d, h = J[n]["rings"][f"{i}all"], hist[f"{n}{i}{sel}"]; Y, e, U = (np.array(d[k]) for k in "YeT"); a0, s0 = J[n][row or "all"]["a"][i]
            if sel == "strict": U = um.T(i, h, "strict")[0]; Y = a0 * U                # the rings of this row are not printed: amplitude against UniverseMachine, carried over
            t = [Q.T(i, h, 1. if j < 0 else (Q.C[i]["room"] != j).astype(float)) for j in range(-1, 8)]; a = np.array([amp(Y, x[0], e, rg) for x in t]); q.append((a, s0 * amp(U, t[0][0], e, rg), t[0]))
        w = np.array([1 / x[1] ** 2 for x in q]); A[:, i] = sum(x[0] * y for x, y in zip(q, w)) / w.sum(); S[i] = w.sum() ** -.5; o[i] = dict(each=[(float(x[0][0]), float(x[1])) for x in q], logM=float(np.log10(sum(10 ** x[2][1] * y for x, y in zip(q, w)) / w.sum())), lost=max(x[2][2] for x in q), T=[x[2][0].tolist() for x in q])
    D = A[1:] - A[1:].mean(0); B = 7 / 8 * D.T @ D; return word(A[0], S, B), o
def word(a, own, B):
    C = np.diag(np.asarray(own) ** 2 + .05 ** 2) + .04 ** 2 + B; x = float((a - 1) @ np.linalg.solve(C, a - 1)); p = float(chi2.sf(x, 3)); f = float(np.mean(a)); e = float(math.sqrt(C.sum()) / 3); Cd = np.diag(np.diag(B)) + C - B; xd = float((a - 1) @ np.linalg.solve(Cd, a - 1))
    w = "SIMBA BENDS TOO MUCH" if p < .01 and f + 3 * e < 1 else "SIMBA BENDS TOO LITTLE" if p < .01 and f - 3 * e > 1 else "SIMBA HOLDS IN LIGHT" if p > .05 and abs(f - 1) < 2 * e else "CANNOT TELL"; return dict(a=np.asarray(a).tolist(), own=np.asarray(own).tolist(), box=np.sqrt(np.diag(B)).tolist(), err=np.sqrt(np.diag(C)).tolist(), f=f, ef=e, chi2=x, p=p, chi2_box_apart=xd, word=w)
OUT = []
def P(t=""): print(t, flush=True); OUT.append(t)
fm = lambda v, d=2: " ".join(f"{x:.{d}f}" for x in v)
def show(lab, r): P(f"{lab:46s} a " + " ".join(f"{a:.3f}+-{e:.3f}" for a, e in zip(r["a"], r["err"])) + f" (own {fm(r['own'], 3)}; box {fm(r['box'], 3)}); f {r['f']:.3f} +- {r['ef']:.3f}; chi-square {r['chi2']:.1f} for 3, chance {r['p']:.2g} (box errors taken apart {r['chi2_box_apart']:.1f}): {r['word']}")
def rise(Q, hist): t = [Q.T(i, hist[f"kids{i}all"])[0][:IN] for i in range(NC)]; return [float((t[i + 1] * t[i]).sum() / (t[i] ** 2).sum()) for i in range(2)]
# ------------------------------------------------------------------ closed form of the profile, for control 2
def bmo(x, t):
    """surface density and mass inside the cylinder of NFW times (t^2/(t^2+x^2))^2 for 4 pi rho_s r_s^3 = 1, r_s = 1 (Baltz, Marshall and Oguri 2009, n = 2)"""
    F = np.where(x > 1, np.arccos(np.minimum(1 / x, 1)), np.arccosh(np.maximum(1 / x, 1))) / np.sqrt(np.abs(x * x - 1)); q = t * t + x * x; Lg = np.log(x / (np.sqrt(q) + t)); k = t ** 4 / (t * t + 1) ** 3
    S = k / (4 * math.pi) * (2 * (t * t + 1) / (x * x - 1) * (1 - F) + 8 * F + (t ** 4 - 1) / (t * t * q) - math.pi * (4 * q + t * t + 1) / q ** 1.5 + (t * t * (t ** 4 - 1) + q * (3 * t ** 4 - 6 * t * t - 1)) / (t ** 3 * q ** 1.5) * Lg)
    M = k / 2 * (2 * (t * t + 1 + 4 * (x * x - 1)) * F + (math.pi * (3 * t * t - 1) + 2 * t * (t * t - 3) * math.log(t)) / t + (-t ** 3 * math.pi * (4 * q - t * t - 1) + (-t * t * (t ** 4 - 1) + q * (3 * t ** 4 - 6 * t * t - 1)) * Lg) / (t ** 3 * np.sqrt(q))); return S, M
def cyl(x, t):
    rho = lambda r: (t * t / (t * t + r * r)) ** 2 / (r * (1 + r) ** 2) / (4 * math.pi); S = 2 * quad(lambda u: rho(x * math.cosh(u)) * x * math.cosh(u), 0, 14, epsabs=0, epsrel=1e-9)[0]; M = quad(lambda r: 4 * math.pi * r * r * rho(r), 0, x, epsrel=1e-9)[0] + quad(lambda u: 4 * math.pi * (x * math.cosh(u)) ** 2 * rho(x * math.cosh(u)) * (1 - math.tanh(u)) * x * math.sinh(u), 0, 14, epsabs=0, epsrel=1e-9)[0]; return S, M
if __name__ == "__main__":
    mode = sys.argv[1]; np.seterr(all="ignore"); bad = 0
    def ck(ok, t):
        global bad; bad += not ok; P(("PASS " if ok else "FAIL ") + t)
    if mode == "prep": prep(); print("satellite over central halo mass in UniverseMachine, by 0.1 dex from 10.6:", fm(um_sub())); sys.exit()
    J, hist = sky()
    if mode == "checks":
        U = UM(); w = []
        for n in NM: a = [amp(*(np.array(J[n]["rings"][f"{i}all"][k]) for k in "YTe"), slice(0, IN)) for i in range(NC)]; b = [x[0] for x in J[n]["all"]["a"]]; w += [abs(x - y) for x, y in zip(a, b)]; P(f"  {n}: a from the printed rings {fm(a, 4)}; WFI7 {fm(b, 4)}")
        ck(max(w) < .01, f"1. WFI7's a_c come back, largest difference {max(w):.5f}"); d = max(np.abs(U.T(i, hist[f'{n}{i}all'])[0] / np.array(J[n]["rings"][f"{i}all"]["T"]) - 1).max() for n in NM for i in range(NC)); ck(d < .001, f"1b. UniverseMachine's rings made again with this program's weights: largest difference {d:.2e}")
        x = np.geomspace(.05, 80, 9); y = max(max(abs(a / b - 1) for a, b in zip(bmo(np.array([z]), 26.)[0].tolist() + bmo(np.array([z]), 26.)[1].tolist(), cyl(z, 26.))) for z in x); P(f"  closed form of the profile against direct integration: largest difference {y:.1e}"); box(); K = Pass(W.kernel(2.6)); w = []
        for lM, c in ((12.0, 9.), (12.5, 7.3), (13.2, 5.6), (14.2, 4.2)):
            M7 = 10 ** lM; Rp = (3 * M7 * .7 / HS / (4 * math.pi * DV * RHOC)) ** (1 / 3) * HS / .7; g = dict(pos=np.array([[50., 50, 50, 0, 0, 0]]), m=np.array([M7 * .7]), r=np.array([Rp * .7 / AS]), v=np.array([c])); h = np.array([[50., 50, 50, M7 * .7, Rp * .7 / AS, c]]); ms = 10 ** 10.9; got = ring(np.stack(W.light(K, g, h, np.array([0]), 2, np.array([ms]), np.array([False]), np.array([0]))).sum(0))[0]
            rs, t = Rp / c, 2.6 * c; m3 = quad(lambda r: r * (t * t / (t * t + r * r)) ** 2 / (1 + r) ** 2, 0, c)[0]; f = lambda R: ((M7 - ms) / m3 * (bmo(R / rs, t)[1] / (math.pi * R * R) - bmo(R / rs, t)[0] / rs ** 2) + ms / math.pi / R ** 2) / 1e6; ex = []
            for a, b in zip(L.ED[:-1], L.ED[1:]): R = np.linspace(a, b, 401) + 1e-7; ex.append(TZ(f(R) * R, R) / TZ(R, R))
            w.append(np.abs(got / np.array(ex) - 1).max()); P(f"  log mass {lM}, concentration {c}: program over closed form, 11 rings " + fm(got / np.array(ex), 4))
        ck(max(w) < .01, f"2. one halo of known mass and concentration: largest difference {max(w):.4f}")
        # a halo of known shape through the step that turns M200c, M500c, M2500c into mass and concentration
        T = mtab(); e = []
        for lM, i in ((12.0, 40), (12.7, 28), (13.5, 20), (14.5, 12)):
            Mv = 10 ** lM; c = CG[i]; ms = 10 ** 10.8; Rv = (3 * Mv / (4 * math.pi * DV * RHOC)) ** (1 / 3); rs = Rv / c; m = lambda r: (Mv - ms) * np.interp(np.log(r / rs), np.log(XG), T[i]) / np.interp(np.log(c), np.log(XG), T[i]) + ms; r = np.geomspace(.03 * Rv, Rv * 1.1, 20000); M3 = [np.interp(d, (m(r) / (4 * math.pi / 3 * r ** 3 * RHOC))[::-1], m(r)[::-1]) for d in (200, 500, 2500)]; z = shape(*(np.array([v]) for v in M3), np.array([ms])); e += [abs(z[0][0] / Mv - 1), abs(z[2][0] / c - 1)]; P(f"  halo {lM}, c {c:.2f}: comes back as {np.log10(z[0][0]):.3f}, {z[2][0]:.2f}")
        ck(max(e) < .02, f"2b. mass and concentration from three overdensities: largest difference {max(e):.4f}")
        Z = np.load(os.path.join(CA, "simba.npz")); lm = np.log10(Z["ms"]); V = (100 / HS) ** 3; b = np.arange(10., 11.9, .25); lf = lambda m: np.log(10) * np.exp(-10 ** (m - 10.66)) * (3.96e-3 * 10 ** (.65 * (m - 10.66)) + .79e-3 * 10 ** (-.47 * (m - 10.66))); P("3. galaxies per Mpc^3 and dex, log star mass " + fm(b[:-1] + .125, 3)); P("   Simba                                  " + " ".join(f"{((lm >= a) & (lm < a + .25)).sum() / V / .25:.2e}" for a in b[:-1])); P("   GAMA, Baldry et al. 2012 (from memory) " + " ".join(f"{lf(a + .125):.2e}" for a in b[:-1]))
        k = Z["cen"] & (abs(lm - 11) < .1); Mh = Z["M200"][Z["hid"][k]]; z1 = ZS * AS; p = (11.59 + 1.195 * z1, .0351 - .0247 * z1, 1.376 - .826 * z1, .608 + .329 * z1); G = np.linspace(11, 15, 4001); mo = np.log10(2 * p[1] * 10 ** G / (10 ** (-(G - p[0]) * p[2]) + 10 ** ((G - p[0]) * p[3]))); P(f"   centrals at log star mass 10.9 to 11.1: {k.sum()}; log of mean M200c {np.log10(Mh.mean()):.2f}, median {np.log10(np.median(Mh)):.2f}, spread {np.log10(Mh).std():.2f} dex; published: halo in which the mean central has 10^11 (Moster et al. 2013, from memory) {np.interp(11, mo, G):.2f}; the median halo of a 10^11 galaxy lies lower")
        Q = Simba(); q = rise(Q, hist); ck(min(q) > 1.25, f"4. rise of the signal from class to class: factors above 1.25"); P("ALL PASS" if not bad else f"{bad} FAIL")
        P("lone galaxies of Simba, reading S (no signal printed here): " + "; ".join(f"class {i}: {np.unique(x['id']).size} different galaxies ({x['n']:.0f} per draw and line of sight, of {x['all']:.0f} in the class), satellites {np.average(x['sat'], weights=x['mult']):.3f}" for i, x in enumerate(Q.C)))
    if mode == "mutate":
        q = np.mean([rise(Simba(shuffle=100 + s), hist) for s in range(5)], 0); ck(min(q) > 1.25, f"4. MUTATE, halo masses shuffled among centrals above 10^10 (mean of 5 shuffles): rise light to middle, middle to heavy {fm(q)}; must fail"); P("ALL PASS" if not bad else f"{bad} FAIL")
    U = UM() if mode in ("count", "rows") else None
    if mode == "count":
        assert "ALL PASS" in open(os.path.join(HERE, "sbl1_checks.out")).read() and "1 FAIL" in open(os.path.join(HERE, "sbl1_mutate.out")).read(); R = {}
        r = word(np.array([1 / sum(1 / J[n]["all"]["a"][i][1] ** 2 for n in NM) * sum(J[n]["all"]["a"][i][0] / J[n]["all"]["a"][i][1] ** 2 for n in NM) for i in range(NC)]), [sum(1 / J[n]["all"]["a"][i][1] ** 2 for n in NM) ** -.5 for i in range(NC)], np.zeros((3, 3))); r["word"] = "(no word)"; show("UniverseMachine through this program", r); R["UM"] = r
        for lab in "SN":
            Q = Simba(lab); r, o = measure(Q, J, hist); show(f"Simba, reading {lab}", r); R[lab] = dict(r, per_class=o); P(f"   KiDS | DECADE by class: " + "; ".join(" | ".join(f"{a:.3f}+-{e:.3f}" for a, e in o[i]["each"]) for i in range(NC)))
            if lab == "N": P("   DESI star masses 10.6, 10.9, 11.2, 11.7 are Simba's " + " | ".join(fm(np.interp(EB, q[1], q[0]), 3) for q in Q.sc))
            for i, x in enumerate(Q.C):
                lu = U.T(i, hist[f"kids{i}all"])[1]; T, lM, lost, v = Q.T(i, hist[f"kids{i}all"]); g = np.bincount(x["id"], v); d = J["kids"]["rings"][f"{i}all"]; P(f"   class {i}: {np.unique(x['id']).size} different galaxies ({x['n']:.0f} per draw and line of sight of {x['all']:.0f}); effective number {g.sum() ** 2 / (g ** 2).sum():.0f}; sky weight in empty bins {lost:.3f}; satellites {np.average(x['sat'], weights=v):.3f}; log mean halo mass (virial, H0 70) Simba {lM:.2f}, UniverseMachine {lu:.2f}; median Simba {np.median(np.log10(x['M'][~x['sat']])):.2f}; concentration {np.median(x['c']):.1f}; rings, KiDS weights"); P("      Simba  " + fm(T, 1)); P("      UM     " + fm(d["T"], 1)); P("      KiDS   " + fm(d["Y"], 1)); P("      DECADE " + fm(J["new"]["rings"][f"{i}all"]["Y"], 1)); R[lab].setdefault("n", []).append(int(np.unique(x["id"]).size)); R[lab].setdefault("logM", []).append([lM, lu])
            # colours, information only: bluest by star formation per star mass, at the sky's share in the class
            t = []
            for i, x in enumerate(Q.C):
                sh = hist[f"kids{i}blue"].sum() / hist[f"kids{i}all"].sum(); u = np.unique(x["id"], return_index=True)[1]; b = x["ss"] >= np.quantile(x["ss"][u], 1 - sh); y = []
                for col, on in (("red", ~b), ("blue", b)): d = [J[n]["rings"][f"{i}{col}"] for n in NM]; tt = [Q.T(i, hist[f"{n}{i}{col}"], on.astype(float))[0] for n in NM]; a = [amp(np.array(z["Y"]), q, z["e"], slice(0, IN)) for z, q in zip(d, tt)]; e = [float((q[:IN] ** 2 / np.array(z["e"])[:IN] ** 2).sum() ** -.5) for z, q in zip(d, tt)]; w = np.array(e) ** -2.; y.append(f"{col} {(w * a).sum() / w.sum():.2f}+-{w.sum() ** -.5:.2f} (halo {Q.T(i, hist[f'kids{i}{col}'], on.astype(float))[1]:.2f})")
                t.append(", ".join(y))
            P("   colours, no vote: " + "; ".join(t)); P()
        json.dump(R, open(os.path.join(HERE, "sbl1_count.json"), "w"), indent=0)
    if mode == "rows":
        R = {}; Q = Simba(); M = measure(Q, J, hist)[0]; show("S as counted", M); q = measure(Q, J, hist, um=U); a_ = [np.mean([0])]
        cv = [amp(J[n]["all"]["a"][i][0] * np.array(J[n]["rings"][f"{i}all"]["T"]), Q.T(i, hist[f"{n}{i}all"])[0], J[n]["rings"][f"{i}all"]["e"], slice(0, IN)) for n in NM for i in range(NC)]; di = [x for n in range(2) for x in [q[1][i]["each"][n][0] for i in range(NC)]]; P("the step r6 needs (amplitude against UniverseMachine carried over), tried on the main case: " + fm(cv, 3) + " against " + fm(di, 3))
        rw = [("r1 KiDS alone", lambda: measure(Q, J, hist, skies=("kids",))), ("r2 DECADE alone", lambda: measure(Q, J, hist, skies=("new",))), ("r3 no ring inside 95 kpc", lambda: measure(Q, J, hist, row="without 60 to 95 kpc", rg=slice(2, IN))), ("r4 concentration by Dutton and Maccio 2014", lambda: measure(Simba(halo="relation"), J, hist)), ("r5 all matter bound to the halo", lambda: measure(Simba(halo="fof"), J, hist)), ("r6 lone by 0.5 dex", lambda: measure(Simba(iso=.5), J, hist, sel="strict", row="lone by 0.5 dex", um=U)), ("r7 star masses blurred by 0.1 dex", lambda: measure(Simba(blur=.1, nb=4), J, hist)), ("r8 all rings to 1 Mpc", lambda: measure(Q, J, hist, row="all rings to 1 Mpc", rg=slice(0, NR))), ("r9 star masses +0.1 dex", lambda: measure(Simba(shift=.1), J, hist)), ("r10 star masses -0.1 dex", lambda: measure(Simba(shift=-.1), J, hist))]; ch = []
        for lab, f in rw: r = f()[0]; R[lab] = r; show(lab, r); ch += [lab] if r["word"] != M["word"] else []
        n = json.load(open(os.path.join(HERE, "sbl1_count.json")))["N"]; ch += ["N"] if n["word"] != M["word"] else []; P(f"changes of word among N and the ten rows: {len(ch)}" + (" -> FRAGILE: " + "; ".join(ch) if ch else "")); json.dump(R, open(os.path.join(HERE, "sbl1_rows.json"), "w"), indent=0)
    open(os.path.join(HERE, f"sbl1_{mode}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if bad else 0)
