"""WFI12: galaxies 3 to 12 Mpc from lone ones, DESI against the box, for the box's halo masses and for lighter or heavier ones. python3 -W ignore -B wfi12.py checks | real  (WFI10_STORE, WFI4_DESI: outside git)
kappa = 1/2, 5.41 and L* are FITTED; adopts nothing; "cold" means cold dark energy, never a particle."""
import os, sys; HERE_ = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(HERE_), "WFI10_one_halo_for_all"))
from wfi10_box import *; from scipy.stats import chi2
ZH = dict(near=(.04, .07), mid=(.07, .13), far=(.13, .18)); LT = dict(near=9.5, mid=10., far=10.3); RR = np.array([1.5, 3., 6., 12.]); VW = ((0, 1500), (0, 1000)); VB = (3000, 6000); DL = np.array([-.33, -.23, -.47]); LAB = ("light", "middle", "heavy")
def sky():
    """per host: class, patch, red, shell, counts [window, ring], expected background over signal volume"""
    o = OS["desi"]; shells(o); S = skycat("desi", o); T, _ = skypairs("desi", o); zt = max(z[1] for z in ZR.values()); H = np.flatnonzero((S["z"] > .02) & (S["z"] < zt) & (S["lm"] >= MC[0]) & (S["lm"] < MC[-1])); assert len(H) == T["n"] and np.array_equal(S["lm"][H], T["lm"]); u = U(S["ra"], S["dec"]); chi = dc(S["z"]); out = []
    for si, s in enumerate(SM):
        P = _all_ok(T, o); k = np.flatnonzero(P & (T["z"] > ZH[s][0]) & (T["z"] < ZH[s][1])); tr = np.flatnonzero((S["lm"] > LT[s]) & (S["z"] > ZH[s][0] - .025) & (S["z"] < ZH[s][1] + .028)); tree = cKDTree(u[tr]); N = np.zeros((len(k), 3, 3)); zs = S["z"][tr]
        for a in range(0, len(k), 400):
            b = k[a:a + 400]; hh = H[b]; x = tree.query_ball_point(u[hh], RR[-1] / chi[hh], workers=2); n = np.array([len(y) for y in x]); i = np.repeat(np.arange(len(b)), n); j = np.concatenate([np.array(y, int) for y in x]); th = np.sqrt(((u[tr[j]] - u[hh[i]]) ** 2).sum(1)); R = th * chi[hh[i]]; dv = np.abs(C * (zs[j] - S["z"][hh[i]]) / (1 + S["z"][hh[i]])); r = np.searchsorted(RR, R, "right") - 1; g = (r >= 0) & (r < 3)
            for w, (lo, hi) in enumerate(VW + (VB,)): m = g & (dv >= max(lo, 1e-9)) & (dv < hi); N[a:a + len(b), w] = np.bincount(i[m] * 3 + r[m], minlength=len(b) * 3).reshape(len(b), 3)
        z = T["z"][k]; vol = lambda lo, hi: sum(np.abs(dc(z + sg * hi / C * (1 + z)) ** 3 - dc(z + sg * lo / C * (1 + z)) ** 3) for sg in (-1, 1)); E = np.stack([vol(*w) / vol(*VB) for w in VW], 1); out.append(dict(c=T["lm"][k], ib=np.searchsorted(MC, T["lm"][k], "right") - 1, blk=T["blk"][k], red=T["red"][k], N=N, E=E))
    return out
def _all_ok(T, o):
    """lone hosts whatever the shell: the lone rule needs no companion limit"""
    near = np.zeros(T["n"], bool); near[T["I"][(T["lmj"] - T["lm"][T["I"]] > -o["iso"]) & (np.abs(T["dv"]) < o["W"])]] = True; return ~near & ~T["miss"]
def box(z):
    """one draw: per shell and line of sight the lone hosts, their x, room and counts"""
    draw, den, shuffle = z; o = OB["desi"]; shells(o); keep = []; rm = L.remap; L.remap = lambda a, b: keep.append(rm(a, b)) or keep[-1]; B, _ = simpairs(den, o, draw); L.remap = rm; lmall = keep[-1]; g = simcat()[lmall > min(LC.values()) - .15]; lm = lmall[lmall > min(LC.values()) - .15]; r = np.random.default_rng(1000 + draw); PS = [[prep(T, s, o, see(T, s, o, r)) for T in B] for s in SM]; out = []; sc = 1 / .70; BX = 250. * sc; VH = 70. * np.sqrt(OM / AS ** 3 + 1 - OM) * AS      # km/s per comoving Mpc (H0 70)
    P0, V0 = g["pos"][:, :3].astype(float) * sc, g["pos"][:, 3:].astype(float)
    for si, s in enumerate(SM):
        tr = np.flatnonzero(lm > LT[s]); tr = tr[r.random(len(tr)) < .8]; rows = []
        for ax, (T, P) in enumerate(zip(B, PS[si])):
            q = [0, 1, 2]; q.remove(ax); pos = (P0[:, ax] + V0[:, ax] / VH) % BX; ok = np.flatnonzero(P["ok"]); h = T["idh"][ok]; X = P0[h][:, q] % BX; sh = pos[h]
            if shuffle: X = r.random(X.shape) * BX; sh = r.random(len(sh)) * BX
            tree = cKDTree(np.minimum(P0[tr][:, q] % BX, BX * (1 - 1e-9)), boxsize=BX); N = np.zeros((len(h), 3, 3)); st = pos[tr]
            for a in range(0, len(h), 400):
                x = tree.query_ball_point(X[a:a + 400], RR[-1], workers=2); n = np.array([len(y) for y in x]); i = np.repeat(np.arange(len(n)), n); j = np.concatenate([np.array(y, int) for y in x]); d = P0[tr[j]][:, q] % BX - X[a:a + 400][i]; d -= BX * np.round(d / BX); R = np.sqrt((d ** 2).sum(1)); e = st[j] - sh[a:a + 400][i]; e -= BX * np.round(e / BX); dv = np.abs(e) * VH; t = np.searchsorted(RR, R, "right") - 1; u = (t >= 0) & (t < 3) & (tr[j] != h[a:a + 400][i])
                for w, (lo, hi) in enumerate(VW + (VB,)): m = u & (dv >= lo) & (dv < hi); N[a:a + len(n), w] = np.bincount(i[m] * 3 + t[m], minlength=len(n) * 3).reshape(len(n), 3)
            rows.append(dict(lm=T["lm"][ok], Mv=T["Mv"][ok], cen=T["cen"][ok], ib=P["ib"][ok], blk=T["blk"][ok], N=N.astype("f4"), ax=np.full(len(ok), ax)))
        R_ = {k: np.concatenate([a[k] for a in rows]) for k in rows[0]}; R_["x"], R_["j"], R_["y"] = tilt(R_["lm"], R_["Mv"], R_["cen"]); out.append(R_)
    return out
def wtab(N, E, ib, blk, NK, w=None, win=0):
    """w by class and ring, all and with each patch left out"""
    w = np.ones(len(ib)) if w is None else w; A = np.zeros((NK, 3, 3)); Bk = np.zeros((NK, 3, 3))
    for r in range(3): A[:, :, r] = np.bincount(blk * 3 + ib, w * N[:, win, r], NK * 3).reshape(NK, 3); Bk[:, :, r] = np.bincount(blk * 3 + ib, w * N[:, 2, r] * E, NK * 3).reshape(NK, 3)
    a, b = A.sum(0), Bk.sum(0); return a / b - 1, (a - A) / (b - Bk) - 1
def boxw(Bs, k, win=0, ax=None):
    """box at tilt k: w [shell, class, ring], left-out versions, D by class"""
    W, J, D = [], [], []
    for si in range(3):
        a, b, d = [], [], []
        for R in (q[si] for q in Bs):
            m = np.ones(len(R["ib"]), bool) if ax is None else R["ax"] == ax; w = np.exp(-k * R["x"]); n0 = np.bincount(R["j"], minlength=22); w *= (n0 / np.maximum(np.bincount(R["j"], w, 22), 1e-9))[R["j"]]; E = np.full(m.sum(), (VW[win][1] - VW[win][0]) / (VB[1] - VB[0])); p, q = wtab(R["N"][m], E, R["ib"][m], R["blk"][m], 27, w[m], win); a.append(p); b.append(q); c = R["cen"] & m; d.append([np.average(R["y"][c & (R["ib"] == i)], weights=w[c & (R["ib"] == i)]) - R["y"][c & (R["ib"] == i)].mean() for i in range(3)])
        W.append(np.mean(a, 0)); J.append(np.mean(b, 0)); D.append(np.mean(d, 0))
    return np.array(W), np.array(J).transpose(1, 0, 2, 3), np.mean(D, 0)
jv = lambda j: (len(j) - 1) / len(j) * ((j - j.mean(0)) ** 2).sum(0)
class Fit:
    def __init__(s, Sw, Sj, Bs, win=0, rings=(1, 2), sh=(0, 1, 2), half=1.):
        T = [boxw(Bs, k, win) for k in K]; k0 = list(K).index(0.); s.D = np.array([t[2] for t in T]); lw = np.log(np.maximum(np.array([t[0] for t in T]), 1e-3)); ls, lj, lb = np.log(np.maximum(Sw, 1e-3)), np.log(np.maximum(Sj, 1e-3)), np.log(np.maximum(T[k0][1], 1e-3)); v = jv(lj) + jv(lb); m = np.zeros((3, 1, 3)); m[np.ix_(sh, [0], rings)] = 1; g = m / v; g /= g.sum((0, 2), keepdims=True)
        s.W = ((ls - lw) * g).sum((1, 3)); s.e = np.sqrt(jv((lj * g).sum((1, 3))) + jv((lb * g).sum((1, 3)))); s.Ci = np.linalg.inv(np.diag(s.e ** 2 + .03 ** 2) + (half * .05) ** 2)
    def at(s, D): return np.array([np.interp(D[i], s.D[::-1, i], s.W[::-1, i]) for i in range(3)])
    def chi(s, D): r = s.at(D); return float(r @ s.Ci @ r)
    def ask(s):
        t = np.sqrt(s.e ** 2 + .03 ** 2 + .05 ** 2); f = lambda v, i: np.interp(v, s.W[:, i], s.D[:, i]) if s.W[-1, i] > s.W[0, i] else np.interp(v, s.W[::-1, i], s.D[::-1, i]); return np.array([[f(0, i), abs(f(t[i], i) - f(-t[i], i)) / 2] for i in range(3)])
def word(a, b): pa, pb = chi2.sf(a, 3), chi2.sf(b, 3); return "FAR NEIGHBOURS SIDE WITH THE SIMULATION" if pa > .05 and b - a >= 9 else "FAR NEIGHBOURS SIDE WITH LIGHT" if pb > .05 and a - b >= 9 else "NEITHER" if pa < .01 and pb < .01 else "CANNOT TELL"
def tell(P_, t, F): a, b = F.chi(np.zeros(3)), F.chi(DL); q = F.ask(); P_(f"{t}: ln w sky over box as it is " + " ".join(f"{x:+.3f}+-{e:.3f}" for x, e in zip(F.at(np.zeros(3)), F.e)) + "; at light's halo " + " ".join(f"{x:+.3f}" for x in F.at(DL)) + f"; chi-square for 3: as it is {a:.1f}, light's {b:.1f}; halo shift asked for (dex) " + " ".join(f"{x:+.2f}+-{e:.2f}" for x, e in q) + f"; {word(a, b)}"); return word(a, b)
if __name__ == "__main__":
    mode = sys.argv[1]; OUT = []; np.seterr(all="ignore"); t0 = time.time(); st = os.environ["WFI10_STORE"]; fn = os.path.join(st, "far_box.pkl")
    def P_(s): print(s, flush=True); OUT.append(s)
    if not os.path.exists(fn):
        den = skypairs("desi", OS["desi"])[1]
        with mp.get_context("spawn").Pool(2) as p: R = p.map(box, [(1, den, False), (2, den, False), (3, den, False), (1, den, True)], 1)
        pickle.dump(R, open(fn, "wb"), 4)
    B1, B2, B3, Bx = pickle.load(open(fn, "rb")); Bs = [B1, B2]
    if mode == "checks":
        z0, zl = boxw(Bs, 0.)[0], None; P_("w in the box, by shell; light, middle, heavy; rings 1.5-3, 3-6, 6-12 Mpc: " + " | ".join(" / ".join(" ".join(f"{x:.2f}" for x in c) for c in s) for s in z0)); T = [boxw(Bs, k) for k in K]; k0 = list(K).index(0.)
        for i in range(3): P_(f"   {LAB[i]}: D " + " ".join(f"{t[2][i]:+.2f}" for t in T) + " | w at 3 to 12 Mpc over the untouched " + " ".join(f"{(t[0][:, i, 1:] / T[k0][0][:, i, 1:]).mean():.2f}" for t in T))
        for ax in range(3): W, J, _ = boxw([B3], 0., ax=ax); F = Fit(W, J, Bs); tell(P_, f"(b) line of sight {ax} of draw 3 taken as the sky", F)
        W, J, _ = boxw([B3], 0.); tab = [boxw([B3], k) for k in K]; Dg = np.array([t[2] for t in tab]); g = lambda A: np.stack([np.apply_along_axis(lambda y: np.interp(DL[i], Dg[::-1, i], y[::-1]), 0, np.array(A)[..., i, :]) for i in range(3)], -2); F = Fit(g([t[0] for t in tab]), g([t[1] for t in tab]), Bs); tell(P_, "(c) planted, light's halo", F)
        W, J, _ = boxw([Bx], 0.); e = np.sqrt(jv(J)); P_("(d) hosts at random places, w over its error: " + " ".join(f"{x:+.1f}" for x in (W / e).ravel()))
    else:
        S = sky(); P_("hosts by shell and class " + " | ".join(" ".join(str(x) for x in np.bincount(s["ib"], minlength=3)) for s in S)); f = lambda win=0, sel=None: [np.array(a) for a in zip(*[wtab(s["N"][m], s["E"][m, win], s["ib"][m], s["blk"][m], 40, None, win) for s in S for m in [np.ones(len(s["ib"]), bool) if sel is None else s["red"] == sel]])]
        W, J = f(); J = J.transpose(1, 0, 2, 3); P_("w on the sky, by shell; light, middle, heavy; rings: " + " | ".join(" / ".join(" ".join(f"{x:.2f}" for x in c) for c in s) for s in W)); P_("w in the box: " + " | ".join(" / ".join(" ".join(f"{x:.2f}" for x in c) for c in s) for s in boxw(Bs, 0.)[0])); w0 = tell(P_, "as graded", Fit(W, J, Bs)); ch = []
        for n, F in (("ring 3 to 6 only", Fit(W, J, Bs, rings=(1,))), ("ring 6 to 12 only", Fit(W, J, Bs, rings=(2,))), ("without the near shell", Fit(W, J, Bs, sh=(1, 2))), ("without the middle shell", Fit(W, J, Bs, sh=(0, 2))), ("without the far shell", Fit(W, J, Bs, sh=(0, 1))), ("common error halved", Fit(W, J, Bs, half=.5)), ("within 1000 km/s", Fit(*(lambda a, b: (a, b.transpose(1, 0, 2, 3)))(*f(1)), Bs, win=1))): ch += [n] if tell(P_, n, F) != w0 else []
        for col in (True, False): a, b = f(0, col); tell(P_, f"shown only: {'red' if col else 'blue'} hosts against all box hosts", Fit(a, b.transpose(1, 0, 2, 3), Bs))
        tell(P_, "shown only: ring 1.5 to 3", Fit(W, J, Bs, rings=(0,))); P_(f"word: {w0}{' [FRAGILE: ' + ', '.join(ch) + ']' if ch else ', no row changes it'}")
    print(f"{time.time() - t0:.0f} s"); open(os.path.join(HERE_, f"wfi12_{mode}.out"), "w").write("\n".join(OUT) + "\n")
