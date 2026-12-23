"""WFI10, post hoc: the same speeds with every host counted once, as light counts them (weights: one over the host's own companions at 30 to 300 kpc), sky against the box, for lighter and heavier halos; and the law. No word.
python3 -W ignore -B wfi10_hosts.py <desi|fresh> -> wfi10_hosts_<...>.out. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing; "cold" means cold dark energy, never a particle."""
from wfi10_box import *; import json; HERE = os.path.dirname(os.path.abspath(__file__)); QS = (0., 1.); NN_ = (1.15, 1.6, 2., 3., 4., 5.5, 7., 10.)
once = lambda I, w, n: w / np.maximum(np.bincount(I, w, n), 1e-9)[I]
def skyh(nm):
    o = OS[nm]; T, den = skypairs(nm, o); y, j = {}, {}
    for how in ("pairs", "hosts"):
        a, b = [], []
        for s in SM:
            P = prep(T, s, o); I = P["I"]; w = np.ones(len(I)) if how == "pairs" else once(I, np.ones(len(I)), T["n"])
            H = np.bincount((P["blk"][I] * 3 + P["ib"][I]) * nb + P["b"], w, 120 * nb).reshape(40, 3, nb); t = H.sum(0); a += [lnfit(h * 50, 1500) for h in t]; b.append([[lnfit((t[c] - H[q, c]) * 50, 1500) for c in range(3)] for q in range(40)])
        y[how], j[how] = np.array(a), np.concatenate(b, 1)
    return y, j, den
def boxh(z):
    nm, den, draw = z; np.seterr(all="ignore"); o = OB[nm]; shells(o); keep = []; rm = L.remap; L.remap = lambda a, b: keep.append(rm(a, b)) or keep[-1]; B, _ = simpairs(den, o, draw); L.remap = rm; orph = orphans()[keep[-1] > min(LC.values()) - .15]; r = np.random.default_rng(1000 + draw); PS = [[prep(T, s, o, see(T, s, o, r)) for T in B] for s in SM]
    Y = np.zeros((2, len(K), 2, 9)); LW = np.zeros((2, 2, len(NN_), 2, 9))
    for si, s in enumerate(SM):
        ok = [P["ok"] for P in PS[si]]; lm, Mv, ce = (np.concatenate([T[k][u] for T, u in zip(B, ok)]) for k in ("lm", "Mv", "cen")); x, j, _ = tilt(lm, Mv, ce); n0 = np.maximum(np.bincount(j, minlength=22), 1); ib = np.concatenate([P["ib"][u] for P, u in zip(PS[si], ok)]); off = 0; pb, po, ph = [], [], []
        for T, P, u in zip(B, PS[si], ok): idx = np.cumsum(u) - 1; pb.append(P["b"]); po.append(orph[T["J"]][P["k"]]); ph.append(idx[P["I"]] + off); off += u.sum()
        pb, po, ph = map(np.concatenate, (pb, po, ph)); pc = ib[ph]
        for qi, q in enumerate(QS):
            base = np.where(po, q, 1.); each = [base, np.where(base > 0, once(ph, base, off), 0)]
            for hi, e in enumerate(each):
                for ki, k in enumerate(K): w = np.exp(-k * x); w *= (n0 / np.maximum(np.bincount(j, w, 22), 1e-9))[j]; Y[hi, ki, qi, 3 * si:3 * si + 3] = [lnfit(h * 50, 1500) for h in np.bincount(pc * nb + pb, w[ph] * e, 3 * nb).reshape(3, nb)]
                for fi, ft in enumerate(L.FT):
                    for ni, N in enumerate(NN_): v = [lawbin(T, P, ft, N, o) for T, P in zip(B, PS[si])]; lb, lw = (np.concatenate([a[t] for a in v]) for t in (0, 1)); LW[hi, fi, ni, qi, 3 * si:3 * si + 3] = [lnfit(h * 50, 1500) for h in np.bincount(pc * nb + lb, lw * e, 3 * nb).reshape(3, nb)]
    return Y, LW
if __name__ == "__main__":
    nm = sys.argv[1]; out = []; say = lambda s: (print(s, flush=True), out.append(s)); y, j, den = skyh(nm); f = lambda x, d=2: " ".join(f"{v:.{d}f}" for v in np.atleast_1d(x))
    with mp.get_context("spawn").Pool(2) as p: R = p.map(boxh, [(nm, den, d) for d in (1, 2)], 1)
    Y, LW = (np.mean([r[i] for r in R], 0) for i in (0, 1)); D = np.mean([np.load(os.path.join(STORE, f"box_{nm}_0.0_{d}.npz"))["D"] for d in (1, 2)], 0).reshape(len(K), 3, 3).mean(1); k0 = list(K).index(0.); say(f"[{nm}] post hoc; km/s by shell and class, companions counted once: " + f(np.exp(y["pairs"]), 0) + " | hosts counted once: " + f(np.exp(y["hosts"]), 0)); res = {}
    for hi, how in enumerate(("pairs", "hosts")):
        v = jv(j[how]).reshape(3, 3); w = 1 / v; w /= w.sum(0); e = 2 * np.sqrt((w ** 2 * v).sum(0)); g = lambda A: 2 * ((y[how] - A).reshape(A.shape[:-1] + (3, 3)) * w).sum(-2)
        for qi, q in enumerate(QS):
            P = g(Y[hi, :, qi]); m = P[k0]; n = "all" if q else "no"; dd = [np.interp(0, P[::-1, i][::-1] if P[0, i] < P[-1, i] else P[:, i][::-1], D[:, i] if P[0, i] < P[-1, i] else D[::-1, i]) for i in range(3)]; mm = m.mean(); say(f"{how} counted once, {n} orphans: pull on the sky over halos, light middle heavy {f(np.exp(m))} (+- {f(np.exp(m) * e)}), mean {np.exp(mm):.2f} +- {np.exp(mm) * np.sqrt((e ** 2).sum()) / 3:.2f}; pull over that of halos shifted as light asks (-0.33 -0.23 -0.47): " + f(np.exp([np.interp(d, D[::-1, i], P[::-1, i]) for i, d in enumerate((-.33, -.23, -.47))])))
            for fi, ft in enumerate(L.FT): t = g(LW[hi, fi, :, qi]); say(f"     law on {ft}: star masses needed " + f([np.exp(np.interp(0, -t[:, i], np.log(NN_))) for i in range(3)], 1) + "; sky over law at 1.15 star masses " + f(np.exp(t[0])))
    open(os.path.join(HERE, f"wfi10_hosts_{nm}.out"), "w").write("\n".join(out) + "\n")
