"""(copied from WBM13's second program, now for the close lists)
Second program: a store of hidden stars for every star of the wide lists. Population, Gaia's checks and light from the record (WBM11's helper: primary, wobble, mass; RC1's numbers). No speed is read.
Two heaps for each star: S = hidden stars that redden it by more than 0.03 mag (drawn often, given their small weight), Q = the others. Kept: false motion (mas/yr, two parts), true mass, reddening, weight.
python3 -B hidden.py LIST POP(C|HI|LO) HEAPS(S|Q|SQ)   -> store_LIST_POP_HEAP.npz"""
from base import *
import wbm11_slip as W
RC1, SC = W.RC1, W.SC; QF = np.linspace(.1, 1, 181)


def redness(MG, q):
    """reddening of the light of both, seen as one star"""
    m1g = W.primary(MG, q); mg2 = RC1.mg_of_mass_ext(q * W.mass(m1g)); f = np.isfinite(mg2); c1, c2 = LINE(m1g), LINE(np.where(f, mg2, 16)); l = np.where(f, 10 ** (-.4 * (np.where(f, mg2, 99) - m1g)), 0); r = l * 10 ** (.4 * .55 * (c2 - c1)); b = r * 10 ** (-.4 * (c2 - c1)); return c1 - 2.5 * np.log10((1 + b) / (1 + r)) - LINE(MG), m1g, mg2, l


LINE = W.track()
if __name__ == "__main__":
    l, pn, heaps = sys.argv[1:4]; p = pairs(l); pop = RC1.pop_of(pn); MG, G, d, sep = p["MG"].ravel(), p["G"].ravel(), np.r_[p["d"], p["d"]], np.r_[p["sep"], p["sep"]] * 1e3; n = len(MG); ang = p["sep"] * 1e3 / p["d"]; rng = np.random.default_rng([1313, ALL6.index(l), "C HI LO".split().index(pn)]); core = np.minimum(p["R"].ravel(), 1.05); core = core[np.isfinite(core)]
    g1 = pop["gq"] + 1; cdf = (QF ** g1 - .1 ** g1) / (1 - .1 ** g1)
    # which mass ratios redden by more than 0.03, on a grid in brightness
    MGR = np.linspace(.5, 14, 271); RED = np.array([redness(np.full(len(QF), m), QF)[0] for m in MGR]); on = RED > .03; mid = (on[:, 1:] & on[:, :-1]); dc = np.diff(cdf)
    ig = np.clip(np.rint((MG - .5) / .05).astype(int), 0, 270); share = (mid * dc).sum(1)[ig]; fr = RC1.frac(W.mass(MG), pop["sf"])
    for h in heaps:
        K = 56 if h == "S" else 28; w = np.where(mid if h == "S" else ~mid, dc, 0); c = np.cumsum(w, 1); tot = c[:, -1:]; c = c / np.maximum(tot, 1e-9); st, ix, wt = [], [], (share if h == "S" else 1 - share) * fr / K
        for a in range(0, n, 2000):
            i = np.repeat(np.arange(a, min(a + 2000, n)), K); i = i[(wt[i] > 0) & (np.r_[ang, ang][i] >= 4)]; u = rng.random(len(i)); cc = c[ig[i]]; j = np.minimum((cc < u[:, None]).sum(1), len(dc) - 1); q = QF[j] + rng.random(len(i)) * (QF[1] - QF[0]); m = len(i); Mv = W.mass(MG[i]); P = 10 ** rng.normal(pop["muP"], pop["sdP"], m); ue = rng.random(m); e = .9 * ue if pop["ecc"] == "u09" else .5 * ue if pop["ecc"] == "u05" else .95 * np.sqrt(ue); e = np.where(P < RC1.P_CIRC_D, 0, e); Y = P / 365.25; ax = (Y ** 2 * Mv * (1 + q)) ** (1 / 3)
            k = ax < RC1.STAB * sep[i]; i, q, e, Y, ax = i[k], q[k], e[k], Y[k], ax[k]; m = len(i); C = dict(e=e, ci=rng.uniform(-1, 1, m), Om=rng.uniform(0, 2 * np.pi, m), om=rng.uniform(0, 2 * np.pi, m), M0=rng.uniform(0, 2 * np.pi, m), Pyr=Y)
            var, mu, rho = W.wobble(C, rng); red, m1g, mg2, lt = redness(MG[i], q); am = ax * 1e3 / d[i]; rho = rho * am / 1e3; res = rho >= RC1.RHO_RES; m1g = np.where(res, MG[i], m1g); m1 = W.mass(m1g); f = np.where(res, 0, lt / (1 + lt)) - q / (1 + q); G2 = mg2 + 5 * np.log10(d[i] / 10)
            ru = np.sqrt(rng.choice(core, m) ** 2 + var * (am * f) ** 2 / SC.sig_eff(G[i]) ** 2); ok = (ru <= 1.4) & ~((rho >= RC1.RHO_IPD) & ~res & (G2 - G[i] < RC1.DG_IPD)) & ~(res & (G2 < 20.7)); k = ok; st.append(np.column_stack([mu * (am * f)[:, None], m1 * (1 + q), np.where(res, 0, red)])[k].astype(np.float32)); ix.append(i[k])
        st, ix = np.concatenate(st), np.concatenate(ix); np.savez(os.path.join(TMP, "store_%s_%s_%s.npz" % (l, pn, h)), st=st, ix=ix, wt=wt)
        s = np.bincount(ix, minlength=n) * wt; print(l, pn, h, "stars", n, "kept draws for each", round(len(ix) / n, 1), " share of stars that hide one and pass, by brightness:", [round(float(s[(MG >= a) & (MG < a + 1)].mean()), 3) for a in range(4, 11)], flush=True)
