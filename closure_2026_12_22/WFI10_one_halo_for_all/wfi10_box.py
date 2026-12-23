"""WFI10 step 1: speeds and numbers of companions in the box when lone hosts of one star mass are given lighter or heavier halos (weights exp(-k x)) and a share q of the orphans is kept. Everything else is WFI4's program, read only.
python3 -W ignore -B wfi10_box.py <desi|fresh> <noise> <draw> [law] -> STORE/box_<...>.npz; python3 ... sky <desi|fresh>. WFI10_STORE, WFI4_DESI: folders outside git.
kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing; "cold" means cold dark energy, never a particle."""
import os, sys; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(HERE), "WFI4_equal_mass_fresh_sky"))
from wfi4_run import *
STORE = os.environ["WFI10_STORE"]; K = np.round(np.arange(-1., 3.01, .4), 1); K = np.sort(np.r_[K, 0.]); Q = np.linspace(0, 1, 5); NL = (1.15, 2., 3., 5., 7., 10., 15.); n1 = len(L.edges(1000)) - 1
CUT = dict(all=(30, 300, 1500), slow=(30, 300, 1000), inner=(30, 150, 1500), outer=(150, 300, 1500))
OLD = (dict(near=(.02, .09), mid=(.09, .15), far=(.15, .20)), dict(near=9.5, mid=10., far=10.3))                    # WFI2's shells
OS = dict(desi=dict(BASE, col=0., shells=OLD), fresh=BASE); OB = dict(desi=dict(OS["desi"], got=1., meas=.80, drop=True, verr=15.), fresh=BASE)      # 15 km/s: amendment A2
def orphans():
    """flag 8 for WFI4's list of simulated galaxies, same order"""
    p = os.path.join(STORE, "orph.npy")
    if not os.path.exists(p):
        d = np.memmap(os.path.join(REPO, "_external_data", "universemachine_dr1_bolshoip", "sfr_catalog_0.842842.bin"), L.DT, "r"); o = []
        for i in range(0, len(d), 2000000): x = d[i:i + 2000000]; o.append((x["flags"][(x["obs_sm"] > 10 ** 9.1) & ((x["flags"] & 16) == 0)] & 8) > 0)
        np.save(p, np.concatenate(o))
    return np.load(p)
def lnfit(h, W): return np.log(L.fith(h[:n1] if W == 1000 else h, float(W))[0]) if h.sum() > 20 else np.nan
def tilt(lm, Mv, cen, wt=None, lo=MC[0], nbin=22):
    """x: log halo mass less the centrals' median at that star mass (0.05 dex), over half their 16 to 84 per cent range, held within 2.5; satellites 0 (amendment A2); and the bin"""
    j = np.clip(((lm - lo) / .05 + 1e-6).astype(int), 0, nbin - 1); y = np.log10(Mv); x = np.zeros(len(y))
    for i in range(nbin):
        u = np.flatnonzero((j == i) & cen)
        if len(u) > 5: a, m, b = np.quantile(y[u], (.16, .5, .84)); x[u] = np.clip((y[u] - m) / max((b - a) / 2, .05), -2.5, 2.5)
    return x, j, y
def boxtable(nm, noise, draw, law):
    o = dict(OB[nm], noise=noise); den, _ = places(nm) if nm == "fresh" else (skypairs("desi", OS["desi"])[1], None); shells(o); keep = []; rm = L.remap; L.remap = lambda a, b: keep.append(rm(a, b)) or keep[-1]; B, _ = simpairs(den, o, draw); L.remap = rm; orph = orphans()[keep[-1] > min(LC.values()) - .15]; r = np.random.default_rng(1000 + draw)
    PS = [[prep(T, s, o, see(T, s, o, r)) for T in B] for s in SM]; Y = np.full((len(CUT), len(K), len(Q), 9), np.nan); NN = np.zeros((len(K), len(Q), 9)); DM = np.zeros((len(K), 9)); ES = np.zeros((len(K), 9)); LW = np.full((2, len(NL), len(Q), 9), np.nan); share = np.zeros(9)
    JK = np.full((27, 9), np.nan)
    for si, s in enumerate(SM):
        ok = [P["ok"] for P in PS[si]]; lm, Mv, ce = (np.concatenate([T[k][u] for T, u in zip(B, ok)]) for k in ("lm", "Mv", "cen")); x, j, y = tilt(lm, Mv, ce); ib = np.concatenate([P["ib"][u] for P, u in zip(PS[si], ok)]); lost = o["got"]; n0 = np.maximum(np.bincount(j, minlength=22), 1)
        Ko, Kn, pb, po, ph, pR, pk, off = [], [], [], [], [], [], [], 0
        for T, P, u in zip(B, PS[si], ok):          # split every host's net company into orphans and the rest, as prep counts it
            idx = np.cumsum(u) - 1; oj = orph[T["J"]]; Po = net(T, s, o, P, oj); Ko.append(Po[u]); Kn.append((P["K"] - Po)[u]); pb.append(P["b"]); po.append(oj[P["k"]]); ph.append(idx[P["I"]] + off); pR.append(T["R"][P["k"]]); pk.append(P["blk"][P["I"]]); off += u.sum()
        Ko, Kn, pb, po, ph, pR, pk = map(np.concatenate, (Ko, Kn, pb, po, ph, pR, pk)); pc = ib[ph]
        for ki, k in enumerate(K):
            w = np.exp(-k * x); w *= (n0 / np.maximum(np.bincount(j, w, 22), 1e-9))[j]
            for c in range(3): m = (ib == c) & ce; DM[ki, 3 * si + c] = np.average(y[m], weights=w[m]) - y[m].mean(); ES[ki, 3 * si + c] = w[m].sum() ** 2 / (w[m] ** 2).sum() / m.sum()
            for qi, q in enumerate(Q):
                pw = w[ph] * np.where(po, q, 1.); NN[ki, qi, 3 * si:3 * si + 3] = np.bincount(ib, w * (Kn + q * Ko), 3) / np.bincount(ib, w, 3)
                for ci, (a, b, W) in enumerate(CUT.values()):
                    u = (pR > a) & (pR < b); H = np.bincount(pc[u] * nb + pb[u], pw[u], 3 * nb).reshape(3, nb); Y[ci, ki, qi, 3 * si:3 * si + 3] = [lnfit(h, W) for h in H]
                if k == 0 and q == 1: H = np.bincount((pk * 3 + pc) * nb + pb, pw, 81 * nb).reshape(27, 3, nb); JK[:, 3 * si:3 * si + 3] = [[lnfit((H.sum(0) - H[t])[c], 1500) for c in range(3)] for t in range(27)]
        share[3 * si:3 * si + 3] = np.bincount(ib, Ko, 3) / np.bincount(ib, Ko + Kn, 3)
        if law:
            for fi, ft in enumerate(L.FT):
                for ni, N in enumerate(NL):
                    v = [lawbin(T, P, ft, N, o) for T, P in zip(B, PS[si])]; lb, lw = (np.concatenate([z[t] for z in v]) for t in (0, 1))
                    for qi, q in enumerate(Q): H = np.bincount(pc * nb + lb, lw * np.where(po, q, 1.), 3 * nb).reshape(3, nb); LW[fi, ni, qi, 3 * si:3 * si + 3] = [lnfit(h, 1500) for h in H]
    np.savez(os.path.join(STORE, f"box_{nm}_{noise}_{draw}.npz"), Y=Y, N=NN, D=DM, ess=ES, law=LW, orph=share, j=JK)
def net(T, smp, o, P, oj):
    """prep's net company of each host, orphans only (same limits, same ring taken off)"""
    lim = P["lim"] & oj; far = lim & (T["R"] > 700); return np.bincount(T["I"][lim & (T["R"] > 30) & (T["R"] < 500) & P["wide"]], minlength=T["n"]) - np.bincount(T["I"][far], minlength=T["n"]) * (500 ** 2 - 900) / (1000 ** 2 - 700 ** 2)
_prep = prep
def prep(T, smp, o, seen=None):
    """WFI4's prep, keeping its list of admitted partners"""
    P = _prep(T, smp, o, seen); th, okp = (T["th"], np.ones(len(T["I"]), bool)) if seen is None else (seen[1], seen[3]); P["wide"] = th > o["col"]
    P["lim"] = okp & (T["lmj"] > LC[smp] + o["dlc"]) & (T["lmj"] <= T["lm"][T["I"]] - o["iso"]) & (np.abs(T["dv"] - o["shift"]) < o["W"]); return P
def skytable(nm):
    o = OS[nm]; T, _ = skypairs(nm, o); out = {}
    for ci, (cn, (a, b, W)) in enumerate(CUT.items()):
        y, jj, net_, nh = [], [], [], []
        for s in SM:
            P = prep(T, s, o); R = T["R"][P["k"]]; u = (R > a) & (R < b); H = np.bincount((P["blk"][P["I"][u]] * 3 + P["ib"][P["I"][u]]) * nb + P["b"][u], minlength=40 * 3 * nb).reshape(40, 3, nb).astype(float); t = H.sum(0); y += [lnfit(h, W) for h in t]; jj.append([[lnfit(t[c] - H[q, c], W) for c in range(3)] for q in range(40)])
            c = P["blk"][P["ok"]] * 3 + P["ib"][P["ok"]]; net_.append(np.bincount(c, P["K"][P["ok"]], 120).reshape(40, 3)); nh.append(np.bincount(c, minlength=120).reshape(40, 3))
        out[f"y_{cn}"] = np.array(y); out[f"j_{cn}"] = np.concatenate(jj, 1); out["net"] = np.concatenate(net_, 1); out["hosts"] = np.concatenate(nh, 1)
    np.savez(os.path.join(STORE, f"sky_{nm}.npz"), **out)
if __name__ == "__main__":
    a = sys.argv[1:]; t0 = time.time(); np.seterr(all="ignore")
    if a[0] == "sky": skytable(a[1])
    else: boxtable(a[0], float(a[1]), int(a[2]), len(a) > 3)
    print(*a, f"{time.time() - t0:.0f} s", flush=True)
