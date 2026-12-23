"""PRH1 step 2: the same hosts and companions in two simulated universes, and the light their halos would bend.
um = UniverseMachine on Bolshoi-Planck (z 0.19), tng = TNG300-1 (z 0.20, a simulation with gas). Star masses put on the sky's scale by equal numbers per volume, plus noise of <s> dex. Lengths and masses in units of h = 0.7, as on the sky.
Light: every halo is a cloud of points drawn from an NFW profile out to <ext> times R200c (the middle values below); counted in rings round the hosts through the whole box, plus the host's own stars.
python3 -B prh1_box.py um|tng [noise dex, 0.12] [ext, 1.6] [seed] -> _external_data/prh1/box_<name>_<noise>_<ext>.npz. Prints counts only."""
import os, sys, time, ctypes, subprocess; from prh1_hosts import *
DT = np.dtype([('id', 'i8'), ('descid', 'i8'), ('upid', 'i8'), ('flags', 'i4'), ('updist', 'f4'), ('pos', 'f4', 6), ('vmp', 'f4'), ('lvmp', 'f4'), ('mp', 'f4'), ('m', 'f4'), ('v', 'f4'), ('r', 'f4'), ('rank1', 'f4'), ('rank2', 'f4'), ('ra', 'f4'), ('rarank', 'f4'), ('A_UV', 'f4'), ('sm', 'f4'), ('icl', 'f4'), ('sfr', 'f4'), ('obs_sm', 'f4'), ('obs_sfr', 'f4'), ('obs_uv', 'f4'), ('empty', 'f4')])
RL = np.r_[0., np.geomspace(50, 50 * 2 ** 5.5, 45)]                                    # kpc: a disc and 44 fine rings, four to each of the 11 rings of the sky
SRC = r"""
#include <math.h>
void count(long n, const double*hx, const double*hy, const float*px, const float*py, const long*ST, long nc, double L, const double*E2, long nk, float*O){
 double c=L/nc, Rm=sqrt(E2[nk]); long s=(long)ceil(Rm/c);
 for(long g=0; g<n; g++){ long i0=(long)(hx[g]/c), j0=(long)(hy[g]/c);
  for(long a=-s;a<=s;a++) for(long b=-s;b<=s;b++){ long i=((i0+a)%nc+nc)%nc, j=((j0+b)%nc+nc)%nc, k=i*nc+j;
   for(long q=ST[k]; q<ST[k+1]; q++){ double dx=px[q]-hx[g], dy=py[q]-hy[g]; if(dx>L/2)dx-=L; if(dx<-L/2)dx+=L; if(dy>L/2)dy-=L; if(dy<-L/2)dy+=L; double r2=dx*dx+dy*dy; if(r2>=E2[nk]) continue;
    long lo=0,hi=nk; while(hi-lo>1){ long m=(lo+hi)/2; if(r2>=E2[m]) lo=m; else hi=m; } O[g*nk+lo]+=1; } } } }
"""
def clib():
    c = os.path.join(W, f"count_{os.getpid()}.c"); s = c[:-2] + ".so"; open(c, "w").write(SRC); subprocess.run(["cc", "-O3", "-shared", "-fPIC", "-o", s, c, "-lm"], check=True); l = ctypes.CDLL(s); os.remove(c); os.remove(s); return l
def skynumber():
    """number of galaxies per volume (h = 0.7) above a star mass, all targets of the catalogue"""
    p = os.path.join(W, "number.npz")
    if not os.path.exists(p):
        from astropy.io import fits; D = fits.open(os.path.join(X, "mss1", "shadow", "repo", "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data; z, lm = np.array(D["Z"], float), np.array(D["LOGMSTAR"], float); V = lambda a, b: 4 * np.pi / 3 * (DC(b) ** 3 - DC(a) ** 3) * 2680 / 41252.96; g = np.arange(9.5, 12.6, .02); lo, hi = .05, np.where(g < 10., .09, np.where(g < 10.4, .14, np.where(g < 10.9, .20, .30))); np.savez(p, g=g, n=np.array([((lm > a) & (z > lo) & (z < h)).sum() / V(lo, h) for a, h in zip(g, hi)]))
    d = np.load(p); n = np.minimum.accumulate(d["n"]); k = n > 0; return d["g"][k], n[k]
def scale(ms, V, noise, rng):
    g, n = skynumber(); y = np.log10(np.maximum(ms, 1)) + noise * rng.normal(size=len(ms)); o = np.argsort(-y); out = np.empty(len(ms)); r = (np.arange(len(ms)) + .5) / V; out[o] = np.interp(np.log(r), np.log(n[::-1]), g[::-1], right=9.4); return out
def cvir(M, z=.2, vir=True): a, b = (.967, -.092) if vir else (.520 + .385 * np.exp(-.617 * z ** 1.21), -.101 + .026 * z); return 10 ** (a + b * np.log10(M / 1e12 * .7))   # Dutton and Maccio 2014, eqs. 7 to 11, M in Msun of h 0.7
def core(d, g, X1, W1, ms, cen, h, om, a1, a2=1 / 1.1804, L=205000.):
    """TNG lists as a centre's velocity the mean of its whole halo; here a centre moves as its core does between outputs 84 and 85 (TNG1, amendment A1); satellites keep the listed velocity"""
    e = np.load(os.path.join(X, "tng1", "TNG300-1_85.npy")); e = e[e["Subhalo_Flag"]]; X2 = np.stack([e["Subhalo_Pos_" + q].astype(float) for q in "xyz"], 1); m2 = np.log10(e["Subhalo_MassInRadType_stars"].astype(float)); aa = np.linspace(a1, a2, 2001); y = 1 / (aa * aa * 100 * h * np.sqrt(om / aa ** 3 + 1 - om)); T = float((.5 * (y[1:] + y[:-1]) * np.diff(aa)).sum()) * 1e3 * h; c = np.flatnonzero(cen & (ms > 1e10)); go = (X1[c] + W1[c] * T) % L; r, j = cKDTree(X2 % L, boxsize=L).query(go, k=12, distance_upper_bound=150 * h); ok = np.isfinite(r); jj = np.where(ok, j, 0); ok &= np.abs(m2[jj] - np.log10(ms[c] * h / 1e10)[:, None]) < .3; k = ok.any(1); t = jj[np.arange(len(c)), ok.argmax(1)]; D = X2[t] - X1[c]; D -= L * np.round(D / L); v = W1.copy(); v[c[k]] = (D / T)[k]; P(f"centres followed to the next output {k.mean():.4f}; core against halo, one direction {np.sqrt(((v[c[k]] - W1[c[k]]) ** 2).mean()):.0f} km/s (above 11: {np.sqrt(((v[c[k & (ms[c] > 1e11)]] - W1[c[k & (ms[c] > 1e11)]]) ** 2).mean()):.0f})"); return v
def load(nm):
    """galaxies: position (Mpc, h 0.7, physical), velocity, star mass, lost flag; halos: position, M200c, R200c (kpc)"""
    if nm == "um":
        d = np.memmap(os.path.join(X, "universemachine_dr1_bolshoip", "sfr_catalog_0.842842.bin"), DT, "r"); h, om, L, a = .678, .307, 250., .842842; G, Hh = [], []
        for i in range(0, len(d), 4000000): q = np.array(d[i:i + 4000000]); k = (q["obs_sm"] > 1.5e9) & ((q["flags"] & 16) == 0); G.append(np.c_[q["pos"][k], q["obs_sm"][k], (q["flags"][k] & 8) > 0, q["upid"][k] < 0]); k = (q["upid"] < 0) & (q["m"] > 2e11); Hh.append(np.c_[q["pos"][k, :3], q["m"][k] / h, q["r"][k]])
        G, Hh = np.concatenate(G).astype(float), np.concatenate(Hh).astype(float); f = a / h * (h / .7); pos, vel, ms = G[:, :3] * f, G[:, 3:6], G[:, 6]; hp, M, R = Hh[:, :3] * f, Hh[:, 3] * h / .7, Hh[:, 4] / 1e3 * f; c = cvir(M); lost = G[:, 7].astype(int); cen = G[:, 8] > 0
    else:
        d = np.load(os.path.join(X, "tng1", "TNG300-1_84.npy")); d = d[d["Subhalo_Flag"]]; h, om, L, a = .6774, .3089, 205., 1 / 1.1973; f = a / .7; g = lambda s: d[s].astype(float); pos = np.stack([g("Subhalo_Pos_" + q) for q in "xyz"], 1) / 1e3 * f; vel = np.stack([g("Subhalo_Vel_" + q) for q in "xyz"], 1); ms = g("Subhalo_MassInRadType_stars") * 1e10 / h; cen = d["Subhalo_id"] == d["Group_FirstSub"]; lost = np.zeros(len(ms), int); vel = core(d, g, pos / f * 1e3, vel, ms, cen, h, om, a); hp, M, R = pos[cen], g("Group_M_Crit200")[cen] * 1e10 / .7, g("Group_R_Crit200")[cen] / 1e3 * f; k = M > 1e11; hp, M, R = hp[k], M[k], R[k]; c = cvir(M, vir=False)
    H = 100 * h * np.sqrt(om / a ** 3 + 1 - om); return pos, vel, ms, lost, cen, hp, M, R * 1e3, c, L * f, H * (.7 / h), om          # Hubble rate per Mpc of h 0.7
def cloud(hp, M, R, c, ext, mp, rng):
    n = rng.poisson(M * 1. * (np.log1p(ext * c) - ext * c / (1 + ext * c)) / (np.log1p(c) - c / (1 + c)) / mp); i = np.repeat(np.arange(len(M)), n); x = np.geomspace(1e-3, 60, 4000); m = np.log1p(x) - x / (1 + x); u = rng.random(len(i)) * np.interp(ext * c, x, m)[i]; r = np.interp(u, m, x) * (R / c)[i] / 1e3; mu = rng.uniform(-1, 1, len(i)); ph = rng.random(len(i)) * 2 * np.pi; s = np.sqrt(1 - mu * mu); return np.stack([hp[i, 0] + r * s * np.cos(ph), hp[i, 1] + r * s * np.sin(ph), hp[i, 2] + r * mu], 1)
def main(nm, noise=.12, ext=1.6, seed=1):
    from concurrent.futures import ThreadPoolExecutor
    rng = np.random.default_rng(seed); pos, vel, ms, lost, cen, hp, M, R, c, L, Hz, om = load(nm); pos %= L; hp %= L; lm = scale(ms, (L * (1.1865 if nm == "um" else 1.1973)) ** 3, noise, rng); c = c * 10 ** (.11 * rng.normal(size=len(c))); k = lm > 9.5; pos, vel, lm, lost, cen = pos[k], vel[k], lm[k], lost[k], cen[k]; P(f"{nm}: box {L:.1f} Mpc physical, H {Hz:.1f}; galaxies above 9.5 {len(lm):,}, centres {cen.mean():.2f}, flags {dict(zip(*np.unique(lost, return_counts=True)))}; halos {len(M):,}; {time.time() - T0:.0f} s")
    mp = 4e10 if nm == "um" else 2.5e10; pt = cloud(hp, M, R, c, ext * (.78 if nm == "um" else 1.), mp, rng) % L                                  # um lists virial radii, 1.28 times R200c
    P(f'largest halo {np.log10(M.max()):.2f}, radius {R.max():.0f} kpc'); P(f"points {len(pt):,}; share of all matter {len(pt) * mp / (2.775e11 * .49 * om * (1.1865 if nm == 'um' else 1.1973) ** 3 * L ** 3):.2f} (roughly); {time.time() - T0:.0f} s"); lib = clib(); nc = int(L / .35); E2 = (RL / 1e3) ** 2; out = {}; vp = lambda a: a.ctypes.data_as(ctypes.c_void_p)
    for ax in range(3):
        i1, i2 = [(1, 2), (2, 0), (0, 1)][ax]; p2 = np.ascontiguousarray(pos[:, [i1, i2]]); s = (pos[:, ax] + vel[:, ax] / Hz) % L; heavy = np.flatnonzero(lm > EB[0] - DM - .01); h = np.flatnonzero(lm >= EB[0]); T = cKDTree(p2, boxsize=L); TH = cKDTree(p2[heavy], boxsize=L); w = lambda d: d - L * np.round(d / L)
        a, j = flat(TH.query_ball_point(p2[h], RX, workers=2)); g = heavy[j]; dv = w(s[g] - s[h[a]]) * Hz; bad = np.bincount(a[(g != h[a]) & (np.abs(dv) < VX) & (lm[g] > lm[h[a]] - DM)], minlength=len(h)) > 0; h = h[~bad]; I, Rr, V, J = [], [], [], []
        for q in range(0, len(h), 4000): b = h[q:q + 4000]; a, j = flat(T.query_ball_point(p2[b], RO, workers=2)); dv = w(s[j] - s[b[a]]) * Hz; k = (j != b[a]) & (np.abs(dv) < VO); a, j, dv = a[k], j[k], dv[k]; r = np.sqrt((w(p2[j] - p2[b[a]]) ** 2).sum(1)) * 1e3; k = r > RI * 1e3; I.append(a[k] + q); J.append(j[k]); Rr.append(r[k]); V.append(dv[k])
        I, Rr, V, J = map(np.concatenate, (I, Rr, V, J)); x, y = pt[:, i1], pt[:, i2]; key = np.minimum((x / L * nc).astype(int), nc - 1) * nc + np.minimum((y / L * nc).astype(int), nc - 1); o = np.argsort(key, kind="stable"); ST = np.searchsorted(key[o], np.arange(nc * nc + 1)).astype(np.int64); fx, fy = np.ascontiguousarray(x[o], "f4"), np.ascontiguousarray(y[o], "f4"); O = np.zeros((len(h), len(RL) - 1), "f4"); hx, hy = p2[h, 0].copy(), p2[h, 1].copy(); ct = np.linspace(0, len(h), 17).astype(int)
        f = lambda q: lib.count(ctypes.c_long(int(ct[q + 1] - ct[q])), vp(hx[ct[q]:]), vp(hy[ct[q]:]), vp(fx), vp(fy), vp(ST), ctypes.c_long(nc), ctypes.c_double(L), vp(E2), ctypes.c_long(len(RL) - 1), vp(O[ct[q]:]))
        with ThreadPoolExecutor(4) as e: list(e.map(f, range(16)))
        cell = (np.minimum(p2[h] / L * 4, 3).astype(int) @ [4, 1]); out.update({f"lm{ax}": lm[h], f"cen{ax}": cen[h], f"O{ax}": O * mp, f"pt{ax}": cell, f"I{ax}": I, f"R{ax}": Rr.astype("f4"), f"V{ax}": V.astype("f4"), f"lc{ax}": lm[J].astype("f4"), f"lost{ax}": lost[J], f"h{ax}": h}); P(f"axis {ax}: hosts {len(h):,}, true centres {cen[h].mean():.3f}, pairs {len(I):,}; {time.time() - T0:.0f} s")
        cl = np.digitize(lm[h], EB) - 1; Rc = np.array([280, 380, 560, 880, 1300.])
        if ax == 0: P("   true companions per host, by class and shell limit: " + " | ".join(" ".join(f"{(((k := (cl[I] == a) & (Rr < Rc[a]) & (lm[J] > l)) & (np.abs(V) < 1500)).sum() - (k & (np.abs(V) > 2500)).sum()) / max((cl == a).sum(), 1):.2f}" for l in LIM) for a in range(5)))
    np.savez(os.path.join(W, f"box_{nm}_{noise}_{ext}.npz"), L=L, **out)
if __name__ == "__main__": main(sys.argv[1], *(float(v) for v in sys.argv[2:4]), *(int(v) for v in sys.argv[4:5]))
