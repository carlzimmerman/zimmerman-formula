#!/usr/bin/env python3
"""WBM16, beside part 4: does H lean because a gone star's chance to bend is taken without looking at the speed of its pair? (ADDENDUM_A.md)
The rules give every gone star the share of its teachers that bends. But a fast pair is fast because of its hidden star, so on the same list a star of a fast pair bends more often than one of a slow pair.
"Speed told": chance that a gone pair does NOT bend, given its speed class = (1 - p) x (share of kept pairs without a bend in that class) / (share of gone pairs of that kind in that class).
python3 -B wbm16_speed.py test       made-up stars, true H known, four recipes of the lists
python3 -B wbm16_speed.py foretell   the real pairs, lists and speeds (all read before), teachers' shares guessed
python3 -B wbm16_speed.py read       after DONE and after wbm16_count.py read: H by the rules and with the speed told; part 2 with the other recipe's chance per star
Changes no program of the reading; adopts nothing."""
import sys
MODE = sys.argv[1]; sys.argv = ["x", "none"]
from wbm16_count import *


def counted(T, R, p=None, told=False, wt=None, wp=None, wg=None):
    """H for one R. p: share that bends by kind (4) and half (2); told: with the speed of the pair"""
    pb = bent(T["pD"], T["pF"], LINE, False).any(1); v, gv, sc = T["v"], T["gv"], T["sc"]; wp = np.ones(len(v)) if wp is None else wp; wg = np.ones(len(gv)) if wg is None else wg; p = teach(T, LINE, False, wt) if p is None else p; b = 1 - (1 - before(T, p)).prod(1)
    if told:
        k = grp(T["gk"]); kind = np.where((k == 1).any(1), 1, np.where((k == 2).any(1), 2, np.where((k == 3).any(1), 3, 0))); un = wp * ~pb; b = b.copy()
        for c in (lambda x: x > 1.2, lambda x: x < .8):
            f0 = un[c(v)].sum() / un.sum()
            for i in range(4):
                m = kind == i; F = (wg * c(gv))[m].sum() / max(wg[m].sum(), 1e-9); q = m & c(gv)
                if F > 0: b[q] = np.clip(1 - (1 - b[q]) * f0 / F, 0, 1)
    f, s, gf, gs = v > 1.2, v < .8, gv > 1.2, gv < .8; nf = wp[f].sum() + sc * wg[gf].sum(); bf = (wp * pb)[f].sum() + sc * (wg * b)[gf].sum(); ps = ((wp * pb)[s].sum() + sc * (wg * b)[gs].sum()) / (wp[s].sum() + sc * wg[gs].sum()); return (bf - ps * nf) * R / (nf - NEWT * (wp.sum() + sc * wg.sum()) / 7105)


def draws(T, R, told, seed=3, nb=1000):
    g = np.random.default_rng(seed); w = lambda n: np.bincount(g.integers(0, n, n), minlength=n).astype(float); return np.std([counted(T, R, told=told, wt=w(len(T["tD"])), wp=w(len(T["v"])), wg=w(len(T["gv"]))) for _ in range(nb)])


# ---------- known answers. Lists: share of straight stars (D below 13.8) that come on the acceleration list, and on the smaller lists; share of short orbits listed
LISTS = {"only bending stars on the acceleration list (as in DEPARTURES)": (0., 0.), "one star in sixteen of the acceleration list straight": (.0006, 0.), "one in five straight": (.0022, 0.), "one in twenty, and half the fast pairs' share on smaller lists": (.0006, 1.)}
TAKE = np.array([.05, .35, .7, .8, .9, .95])


def made_lists(C, s, a, small, g):
    D, h, P, v = C["D"][s], C["has"][s], C["P"][s], C["s"][s, 0]; k = np.zeros(D.shape, int); r = g.random
    if small: x = np.where(((D > LINE).any(1) & (v > 1.2))[:, None], .12, .003); k[r(D.shape) < x / 2] = 5
    sh = h & (P < 3); k[sh & (r(D.shape) < .2)] = 4; k[sh & (r(D.shape) < .35)] = 3; k[h & (P >= 2) & (D > LINE) & (r(D.shape) < TAKE[step(D)])] = 1; k[(D <= LINE) & (r(D.shape) < a)] = 1; return k


def test():
    SK = skies(O2); C = SK["C"]; n = len(C["D"]); fast = lambda s: C["s"][s, 0] > 1.2; R = made(SK)[0]["C"]; hi = np.zeros(C["D"].shape[1:]) + 14; print("made-up skies of the record's mix: %d; R = %.2f; true H = 1 by construction" % (n, R))
    for lab, (a, small) in LISTS.items():
        g = np.random.default_rng(71); K = [made_lists(C, s, a, small, g) for s in range(n)]; r = []
        for s in range(n):
            u = [(s + i) % n for i in range(1, 7)]; tk, tD = np.concatenate([K[i].ravel() for i in u]), np.concatenate([C["D"][i].ravel() for i in u]); m = (tk > 0) & (tk < 5); o = (K[s] > 0).any(1); f = (s + 7) % n; D = C["D"][s]; T = dict(fD=C["D"][f].ravel(), fF=np.zeros(D.size), fG=hi.ravel(), fk=K[f].ravel(), fw=np.ones(D.size), tD=tD[m], tF=np.zeros(m.sum()), tG=np.full(m.sum(), 14.), tk=tk[m], pD=D[~o], pF=np.zeros((int((~o).sum()), 2)), v=C["s"][s, 0][~o], gk=K[s][o], gG=hi[o], gv=C["s"][s, 0][o], sc=1.); tr = dict(T, pD=D, pF=np.zeros(D.shape), v=C["s"][s, 0], gk=np.zeros((0, 2), int), gG=np.zeros((0, 2)), gv=np.zeros(0)); r.append((counted(tr, R), counted(T, R), counted(T, R, told=True), o.sum(), fast(s)[o].sum(), (tD[tk == 1] > LINE)[np.isin(tk, 1)[tk == 1]].mean(), abs(part4(T, SK, None, nb=2)["H"] - counted(T, R)) if s < 2 else 0.))
        r = np.array(r); e = r[:, :3].std(0, ddof=1) / np.sqrt(n); print("%-66s pairs gone %.0f (fast %.0f), acceleration list bends %.2f\n      H with every star's own bend %.3f; BY THE RULES %.3f +- %.3f; SPEED TOLD %.3f +- %.3f   (rules' sum equals wbm16_count.py's to %.0e)" % (lab, r[:, 3].mean(), r[:, 4].mean(), r[:, 5].mean(), r[:, 0].mean(), r[:, 1].mean(), (r[:, 1] - r[:, 0]).std(ddof=1) / np.sqrt(n), r[:, 2].mean(), (r[:, 2] - r[:, 0]).std(ddof=1) / np.sqrt(n), r[:, 6].max()), flush=True)


def foretell():
    """kept pairs: WBM15's bends, read; gone pairs: lists and speeds, read; the teachers' shares are guesses, no new position is opened"""
    f, p, W = np.load(os.path.join(O15, "found.npz")), np.load(os.path.join(O15, "plan.npz")), np.load(os.path.join(EXT, "wbm16/who.npz")); at = p["at"]; have = (at >= 0).all(1); a = at[have]; kp = np.array([np.nanmedian(f["D1"][f["used"] & (f["bin"] == i)]) / MED for i in range(10)]); Z = np.load(os.path.join(EXT, "wbm_shared/pairs.npz")); z = lambda n: Z["U_main|" + n]; v = z("v_perp_kms") / (29.7847 * np.sqrt((z("M1_msun") + z("M2_msun")) / (z("sep_kAU") * 1e3))); T = dict(pD=f["D1"][a] / kp[f["bin"][a]], pF=f["low"][a], v=v[have], gk=W["gk"], gG=np.full(W["gk"].shape, 14.), gv=W["gv"], sc=FSC); R = made(skies(O2))[0]["C"]
    print("kept pairs %d, fast %d; gone pairs %d, fast %d; R of the old skies %.2f" % (len(v[have]), (v[have] > 1.2).sum(), len(W["gv"]), (W["gv"] > 1.2).sum(), R)); print("guessed share that bends: acceleration, orbit in positions, speeds or eclipses, neither     H by the rules     speed told")
    for q in ((1., .2, .05), (.95, .4, .1), (.85, .4, .1), (.85, .2, .05), (.75, .5, .2), (.9, .6, .2)): P = np.array([(.008,) * 2] + [(x, x) for x in q]); print("   %.2f %.2f %.2f 0.008     %.2f     %.2f" % (*q, counted(T, R, P), counted(T, R, P, told=True)))
    P = np.array([(x, x) for x in (.008, .9, .4, .1)]); g = np.random.default_rng(5); w = lambda n: np.bincount(g.integers(0, n, n), minlength=n).astype(float); d = np.array([[counted(T, R, P, told=t, wp=a, wg=b) for t in (False, True)] for a, b in ((w(len(T["v"])), w(len(T["gv"]))) for _ in range(1000))]).std(0); print("error from drawing the pairs again: by the rules %.2f, speed told %.2f (without the skies' error and the four mixes)" % tuple(d))


def read():
    T = tables()[0]; R = made(skies(O))[0]["C"]; print("PART 4, beside it (ADDENDUM_A). H by the rules %.2f +- %.2f, with the speed told %.2f +- %.2f (counting errors only)" % (counted(T, R), draws(T, R, False), counted(T, R, told=True), draws(T, R, True)))
    if not os.path.exists(os.path.join(O, "half_main.npz")): return
    C = load(os.path.join(O, "half_main.npz"))                  # part 2 with the chance per star by MATCHED's steps (the rules take TURNS', which read high on made-up stars)
    for lab, w, r in (("TURNS' steps, the rules", "Tw", "T"), ("MATCHED's steps", "Mw", "M")):
        sh = np.array([.9, .7, .5, .3, .2, .1])
        for _ in range(8): j = judge(C, sh); pc = np.histogram(C[w][:, 1], ED)[0] / C["nt"] / C["n"] * j["c"] / j[r]; p2 = part2(T, pc); sh = unlisted(p2)
        print("PART 2, chance per star by %s: %.5f; by chance %s; of the true ones on the acceleration list %s, on orbits %s, on neither %s" % (lab, pc.sum(), p2["chance"], *(np.round(p2[k], 2).tolist() for k in ("share_acc", "share_orbit", "share_none"))))


if __name__ == "__main__": {"test": test, "foretell": foretell, "read": read}[MODE]()
