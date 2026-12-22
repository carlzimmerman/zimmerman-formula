"""SYN14, after the word (post hoc, information only): could a mix-up fake the null? python3 -B syn14_extra.py <foot>
1 row order and disc directions against outside tables; 2 does w1 repeat between bands; 3 a fit that does not know the sign; 4 lighter and heavier halos."""
import sys; foot = sys.argv[1]; sys.argv = ["x", "mock0", foot]
import os; HERE = os.path.dirname(os.path.abspath(__file__)); src = open(HERE + "/syn14_fit.py").read().split('if mode == "mock":')[0].replace("syn14_fit_{mode}_{foot}.out", "syn14_extra_{foot}.out"); exec(compile(src, "fit", "exec"))
from astropy.io import fits; from scipy.spatial import cKDTree; from scipy.stats import spearmanr
c = fits.open(ED + "/catalogue/catalogue/warp_match.fits")[1].data[N["warp_match_row"][I]]; phi = np.asarray(c["SERSIC_PHI"], float) % 180; V = lambda a, d: np.stack([np.cos(np.radians(d)) * np.cos(np.radians(a)), np.cos(np.radians(d)) * np.sin(np.radians(a)), np.sin(np.radians(d))], -1); d180 = lambda a, b: np.abs((a - b + 90) % 180 - 90)
sep = np.linalg.norm(V(S["ra"][own], S["dec"][own]) - V(H[I, 0], H[I, 1]), axis=1) * 206265; P(f"1. disc in my list against the paper's halo table, same row: separation median {np.median(sep):.2f}, 99 per cent {np.percentile(sep,99):.1f} arcsec; direction against its own column {np.median(d180(phi,H[I,5])):.2f} deg median")
import glob
sg_ = [f for f in glob.glob(os.path.join(HERE, *[".."] * 3, "_external_data", "**", "SGA*.fits*"), recursive=True)] + glob.glob(os.path.join(HERE, *[".."] * 3, "**", "SGA-2020*.fits"), recursive=False)
if sg_:
    q = fits.open(sg_[0])[1].data; j = {n.upper(): n for n in q.names}; dd, k = cKDTree(V(np.asarray(q[j["RA"]], float), np.asarray(q[j["DEC"]], float))).query(V(H[I, 0], H[I, 1])); ok = dd * 206265 < 5; pa = np.asarray(q[j["PA"]], float)[k]; P(f"   direction against SGA-2020 (another survey's fit), {ok.sum()} discs: median difference {np.median(d180(phi,pa)[ok]):.2f} deg, within 5 deg {np.mean(d180(phi,pa)[ok]<5):.3f}; mirrored it would be {np.median(d180(180-phi,pa)[ok]):.0f} deg")
wi, ei = data("i"); k = held & np.isfinite(wi) & N["ok_i"][I]; core = k & (np.abs(w) < 4e-3) & (np.abs(wi) < 4e-3); sl = np.polyfit(w[core], wi[core], 1)[0]; P(f"2. w1 in r against i: rank correlation {spearmanr(w[k],wi[k])[0]:.2f}, slope {sl:.2f}; w1 r (16, 50, 84) {np.percentile(w[held],[16,50,84])}; difference of the bands (16, 84) {np.percentile((wi-w)[k],[16,84])}; stated error, median {np.median(e[held]):.1e}")
kk = held & np.isfinite(w) & np.isfinite(e); ww, e2, bn = w[kk], e[kk] ** 2, bins[kk]
def blind(F, s, y):
    """each disc may have either sign: free A >= 0, noise refitted at each A"""
    F, s2 = F[kk], s[kk] ** 2; f = lambda p, A: -np.logaddexp(like(np.concatenate([[A], p]), y, e2, F, s2, bn), like(np.concatenate([[A], p]), y, e2, -F, s2, bn)).sum(); p = np.array([0, -2.8, math.log(4e-3)] + [math.log(1.3e-3)] * 4); U = np.array([0, .1, .2, .3, .4, .55, .8, 1.]); L = []
    for A in U: q = minimize(f, p, args=(A,), method="L-BFGS-B", bounds=LO[1:]); p = q.x; L.append(q.fun)
    L = np.array(L); return U, 2 * (L - L.min())
P("3. sign-blind fit: -2 ln L above its best, at A = 0, 0.1, 0.2, 0.3, 0.4, 0.55, 0.8, 1; second line: the same with A = 1 of random sign put in")
for n in (8, 10):
    for g, md in GEO:
        F, s, D = fc("main", n, g, md); U, L = blind(F, s, ww); y = (w + rng.choice([-1, 1], len(w)) * D[np.arange(len(w)), rng.integers(0, D.shape[1], len(w))])[kk]; L2 = blind(F, s, y)[1]; P(f"   n {n:2d} slope {g} {md:5s}: " + " ".join(f"{x:7.1f}" for x in L) + "   | put in: " + " ".join(f"{x:7.1f}" for x in L2))
P("4. halo mass (cold) times a factor, same shape rule (r_s and R200 as the cube root), n 8, slope 0.5; 'held' judged anew")
src = open(HERE + "/syn14_bend.py").read().split('if __name__ == "__main__":')[0].replace('open(os.path.join(HERE, "syn14_bend.out"), "w")', 'open(os.devnull, "w")'); B_ = {"__name__": "b", "__file__": HERE + "/syn14_bend.py"}; exec(compile(src, "bend", "exec"), B_); med = np.median(np.linalg.norm(dA("main", 8), axis=2), 1)
for x_ in (0.03, 0.1, 0.3, 1.0, 3.0):
    for md in ("rigid", "live"):
        cb = x_ ** (1 / 3); vb = np.array([B_["bend"](GM_ * Mb[i] / (Rd[i] * 1e-3) ** 2 / A0_[foot], Mb[i], Rd[i], M200[i] * x_, R200[i] * cb, rs[i] * cb, 0.5, md)[0] for i in range(len(I))]) * Bn["ob"] if (GM_ := B_["GM"]) and (A0_ := B_["A0"]) else None
        tp = np.array([np.max(np.interp(x * a, x * a, m) / np.interp(R, x * a, m) * Mh / ((x * a) ** 2 + (1.7 * d) ** 2)) for a, R, Mh, d in zip(rs * cb, R200 * cb, M200 * x_, Rd)]) * G_ * 1e6 / 3.0857e19 * (1 + Mb / (M200 * x_)); h_ = med < 0.5 * tp; a = dA("main", 8)[:, :, 0] * vb[:, None]; A, er, ef, _, _ = fit(w, e, a.mean(1), a.std(1), h_, 300, rng); E = max(er, ef); P(f"   halo x {x_:4.2f} (cold inside 3 R_e over baryons, median {np.median(np.interp(3*Re_, 1, 1)) if False else float(np.median([np.interp(2.82*d/(a_*cb), x, m)/np.interp(R/a_, x, m)*Mh*x_/b for a_,R,Mh,d,b in zip(rs,R200,M200,Rd,Mb)])):.2f}) {md:5s}: held {h_.sum()}, A = {A:+.4f} +- {E:.4f}, (0.55 - A)/error {(0.55-A)/E:.1f}")
P(f"[{time.time()-t0:.0f} s]")
