#!/usr/bin/env python3
"""WBM16 part 1: how often does noise alone bend a path? Each star's visits go to two halves; a bend made by noise in one half is not there in the other.
python3 -B wbm16_half.py known MODEL SEED NPROC   known answer: made-up noise (white: chance 0.0010 a star; rough: 0.0035) and planted hidden stars, on the visits of WBM15's stars
python3 -B wbm16_half.py wbm15 NPROC              WBM15's own stars (read already; shown, no vote)
python3 -B wbm16_half.py field ROW NPROC          after DONE: field stars on neither list; ROW: main, clean (two-peaked and blended visits out), ten (blocks of 10 days)
Cases are kept from D = 9.2 up in _external_data/wbm16/half_*.npz; `judge` turns them into c, the two recipes and the word."""
import json, sys, time
from wbm16_lib import *
import multiprocessing as mp
LOW = 9.2; NT, NPL = (6, 8) if DRY else (50, 40)
SHARE = np.array([.95, .65, .3, .2, .1, .05])                  # test runs only: share of bending stars on no list, step by step (after wbm16_plan.out)
step = lambda D: np.clip(np.searchsorted(ED, D, side="right") - 1, 0, 5)


def engine():
    """the star-maker of WBM15's second program (s2_sky.py: draw, wobble), as it is"""
    import importlib
    if os.path.join(W15, "second_program") not in sys.path: sys.path.insert(0, os.path.join(W15, "second_program"))
    old, sys.argv = sys.argv, ["s2_sky.py", "C", "0", "0"]; E = importlib.import_module("s2_sky"); sys.argv = old; return E


def aim(E, S, G, dist, b, x):
    """point it at single stars: their visits, brightness, distance; misfit unit and link with RUWE by brightness as measured in WBM15"""
    if not hasattr(E, "OWN"): E.OWN = dict(G=E.G, unit=E.S["S2med"], SL=E.SL)
    o = np.argsort(E.OWN["G"]); g = E.OWN["G"][o]; k = np.ones(201) / 201; sm = lambda v: np.convolve(np.pad(v, 100, mode="edge"), k, "valid"); unit = np.exp(np.interp(G, g, sm(np.log(E.OWN["unit"][o])))); link = np.interp(G, g, sm(E.OWN["SL"][o]))
    E.A = dict(t=S["t"], s=S["s"], c=S["c"], ok=S["ok"], n=S["nccd"]); E.X = design(S); E.G, E.b, E.dist, E.sep = G, b, dist, np.full(len(G), 1e9); E.MG = G - 5 * np.log10(dist / 10); E.IV = S["ok"] / (S["e"] ** 2 + x[:, None] ** 2); E.Nc = (S["nccd"] * S["ok"]).sum(1); E.SL = link; E.S = dict(S2med=unit); E.n, E.m = S["ok"].shape; return E


def hidden(E, seed, pop="C"):
    """paths of the light centre for all stars, zero where no star is hidden or our own cuts would have dropped the star"""
    g = np.random.default_rng([16, 7, seed]); o = E.draw(np.arange(len(E.G)), g, E.R.pop_of(pop), False); W = o["W"]; W[o["bad"]] = 0; return W, o["has"] & ~o["bad"]


def measure(S, w, b, steps=0, by=None):
    """whole stars and halves, each over its own middle in the ten bins (or over the middles `by` of another run, for a few stars only)"""
    o = pieces(S, lambda s, q: whole(s, w[q][:, :s["ok"].shape[1]], steps=steps)); h = pieces(S, lambda s, q: dict(zip("DG", halves(s, w[q][:, :s["ok"].shape[1]], o["x"][q], o["nu"][q])))); k, kh = (middle(o["D"], b), np.array([np.nanmedian(h["D"][b == i]) / MED for i in range(10)])) if by is None else by; return dict(D=o["D"] / k[b], k=k, kh=kh, DH=h["D"] / kh[b][:, None], g=h["G"], x=o["x"])


def cases(r, extra=()):
    """star, D of the half, z, and whole-star D"""
    i, h = np.nonzero(r["DH"] > LOW); a, c = r["g"][i, h], r["g"][i, 1 - h]; z = (a * c).sum(1) / (a * a).sum(1); return np.stack([i, r["DH"][i, h], z, r["D"][i], *[e[i] for e in extra]], 1)


J = {}
def signs(g, S): return np.take_along_axis(g.choice([-1., 1.], S["ok"].shape), S["blk"], 1)


def job(a):
    kind, seed = a; S, b, left = J["S"], J["b"], J["left"]; g = np.random.default_rng([16, seed])
    if kind == "P":                                            # the same noise without and with the hidden star; only stars that got one are fitted
        W, has = hidden(J["E"], seed, J["pop"]); q = np.flatnonzero(has); s = cut(S, q); m = s["t"].shape[1]; w = left[q][:, :m] * signs(g, s) * J["lift"][b[q]][:, None]; n = measure(s, w, b[q], by=J["by"]); p = measure(s, w + W[q][:, :m], b[q], by=J["by"]); out = []
        for r in (n, p): c = cases(r); c[:, 3] = p["D"][c[:, 0].astype(int)]; c[:, 0] = q[c[:, 0].astype(int)]; out.append(c)
        return kind, out[0], out[1], None
    w = left * signs(g, S)
    if kind == "M": z = np.einsum("nij,nj->ni", J["LB"], g.standard_normal((len(b), 2))) * J["more"][b][:, None]; w = np.where(S["ok"], w + S["t"] ** 2 / 2 * (z[:, :1] * S["s"] + z[:, 1:] * S["c"]), 0)
    r = measure(S, w, b); i = np.flatnonzero(r["D"] > LOW); return kind, cases(r), (r["k"], r["kh"]), np.stack([i, r["D"][i]], 1)


def collect(S, w, G, dist, np_, seed=0, pop="C", nt=NT, npl=NPL):
    """the real (or given) positions, then the two recipes and the planted stars made from their own left-overs"""
    b = np.searchsorted(edges(G), G); o = pieces(S, lambda s, q: whole(s, w[q][:, :s["ok"].shape[1]], full=True)); real = measure(S, w, b, steps=22); J.update(S=S, b=b, left=o["left"], pop=pop, LB=np.linalg.cholesky(o["C"]), E=aim(engine(), S, G, dist, b, o["x"]))
    with mp.get_context("fork").Pool(np_) as p: R = p.map(job, [("T", 1000 * seed + i) for i in range(nt)], chunksize=1)
    kT, khT = np.mean([r[2] for r in R], 0); J["more"] = np.sqrt(np.maximum(real["k"] - kT, 0)); J["lift"] = np.sqrt(real["kh"] / khT); J["by"] = (kT * real["kh"] / khT, real["kh"])      # under the planted bends the noise is as loud as in the real halves: turned left-overs are too quiet (the 9 numbers took some of it out)
    with mp.get_context("fork").Pool(np_) as p: R += p.map(job, [("P", 1000 * seed + 500 + i) for i in range(npl)] + [("M", 1000 * seed + 250 + i) for i in range(nt)], chunksize=1)
    kM = np.mean([r[2][0] for r in R if r[0] == "M"], 0); pick = lambda k, j: np.concatenate([np.c_[r[j], np.full(len(r[j]), n)] for n, r in enumerate([r for r in R if r[0] == k])]); i = np.flatnonzero(real["D"] > LOW)
    return dict(real=cases(real), whole=np.stack([i, real["D"][i]], 1), T=pick("T", 1), Tw=pick("T", 3), M=pick("M", 1), Mw=pick("M", 3), P0=pick("P", 1), P1=pick("P", 2), k=real["k"], kT=kT, kM=kM, n=len(G), G=G, nt=nt, npl=npl)


def judge(C, share, line=LINE, use=None):
    """c = sum over cases of (1 - z / k of its step); the recipes through the same sum"""
    ed = np.r_[line, ED[ED > line]]; st = lambda D: np.searchsorted(ed, D, side="right") - 1; n = len(ed) - 1; u = np.ones(C["n"], bool) if use is None else use; cut = lambda c: c[(c[:, 1] > line) & u[c[:, 0].astype(int)]]; wt = lambda c: np.where(c[:, 3] > LINE, share[step(c[:, 3])], 1.); N, P, R = cut(C["P0"]), cut(C["P1"]), cut(C["real"]); s = lambda c, v: np.bincount(st(c[:, 1]), v, n)
    up, dn = s(P, wt(P) * P[:, 2]), s(P, wt(P)) - s(N, wt(N)); k = up / np.maximum(dn, 1e-9); thin = dn < 5; k[thin] = np.clip(up[1:].sum() / max(dn[1:].sum(), 1e-9), .3, 1.1); val = lambda c: 1 - c[:, 2] / k[st(c[:, 1])]; y = val(R); c = y.sum(); e = np.hypot(np.sqrt((y ** 2).sum()), (R[:, 2] / k[st(R[:, 1])] ** 2 * (1 - k[st(R[:, 1])]) / 2).sum())
    o = dict(cases=len(R), by_step=s(R, np.ones(len(R))).astype(int).tolist(), z=(s(R, R[:, 2]) / np.maximum(s(R, np.ones(len(R))), 1)).round(3).tolist(), k=k.round(3).tolist(), c=float(c), err=float(e), stars=int(u.sum()))
    for a in "TM": t = cut(C[a]); o[a] = float(val(t).sum() / C["nt"]); o[a + "_cases"] = len(t) / C["nt"]; o[a + "_step"] = (s(t, np.ones(len(t))) / C["nt"]).round(2).tolist(); o[a + "_off"] = float((o[a] - c) / e)
    m, t = abs(o["M_off"]), abs(o["T_off"]); o["word"] = "MATCHED HOLDS" if m <= 2 and t >= 3 else "TURNS HOLD" if t <= 2 and m >= 3 else "NEITHER" if m >= 3 and t >= 3 else "CANNOT TELL"; return o


def chance(C, j, line_steps=ED):
    """chance per star for part 2: TURNS step by step, times c over what TURNS says on the halves"""
    return np.histogram(C["Tw"][:, 1], line_steps)[0] / C["nt"] / C["n"] * j["c"] / j["T"]


def show(lab, j): print("%s: half-stars over the line %d %s; the other half shows %s of the bend, a real one %s\n   by chance c = %.1f +- %.1f (%.5f per half-star); TURNS %.1f (%+.1f errors), MATCHED %.1f (%+.1f errors); plain numbers of half-stars %.1f and %.1f   %s" % (lab, j["cases"], j["by_step"], j["z"], j["k"], j["c"], j["err"], j["c"] / 2 / j["stars"], j["T"], j["T_off"], j["M"], j["M_off"], j["T_cases"], j["M_cases"], j["word"]))


def pairs15():
    """WBM15's own stars, those of its pairs only (field stars and controls that lie in its tables stay out)"""
    G, F, P = load(os.path.join(O15, "geometry.npz")), load(os.path.join(O15, "found.npz")), load(os.path.join(O15, "plan.npz")); W = np.load(os.path.join(O, "who.npz")); at = P["at"]; q = np.unique(at[(at >= 0).all(1)]); q = q[F["used"][q] & np.isfinite(F["D1"][q]) & ~np.isin(F["sid"][q], np.r_[W["field"], W["ctrl"]])]
    Z = np.load(os.path.join(EXT, "wbm11/stars.npz")); d = np.full(len(F["sid"]), np.nan)
    for j, n in enumerate("12"): h = at[:, j] >= 0; d[at[h, j]] = 1e3 / Z["U|parallax" + n][h]
    return G, F, q, F["mag"][q], d[q]


def field16(positions=True):
    """field stars on neither kind of list, 20 visits or more"""
    need_open(); W, G = load(os.path.join(O, "who.npz")), load(os.path.join(O, "geometry.npz")); f = W["field"][W["fk"] == 0]; at = np.minimum(np.searchsorted(G["sid"], f), len(G["sid"]) - 1); at = np.sort(at[(G["sid"][at] == f) & (np.diff(G["off"])[at] >= 20)]); C = catalogue(G["sid"][at]); return G, (load(os.path.join(O, "positions.npz"))["w"] if positions else None), at, C["phot_g_mean_mag"], 1e3 / C["parallax"]


def made_up(S, model, g):
    """noise with no star hidden. white: the stated errors. rough: visits of one block share a part, more in some stars than in others"""
    n = len(S["t"]); e = np.hypot(S["e"], .02) * g.standard_normal(S["ok"].shape)
    if model == "rough": a = np.exp(ROUGH * g.standard_normal(n)) * .6; e = e + np.take_along_axis(g.standard_normal(S["ok"].shape), S["blk"], 1) * a[:, None] * np.median(np.where(S["ok"], S["e"], np.nan)[:, :20], 1, keepdims=True)
    return np.where(S["ok"], e, 0.)


ROUGH, NKN = .62, int(os.environ.get("NKN", 5))


if __name__ == "__main__":
    t0 = time.time(); np_ = int(sys.argv[-1])
    if sys.argv[1] == "known":
        model, seed = sys.argv[2], int(sys.argv[3]); G, F, q, mag, dist = field16(False) if "field" in sys.argv else pairs15(); S = pad(G, None, q); g = np.random.default_rng([1600, seed]); b = np.searchsorted(edges(mag), mag); w = made_up(S, model, g); E = aim(engine(), S, mag, dist, b, np.full(len(q), .02)); W, has = hidden(E, 900000 + seed); has &= g.random(len(q)) < .5; W[~has] = 0; n, p = measure(S, w, b), measure(S, w + W, b); keep = (p["D"] <= LINE) | (g.random(len(q)) < SHARE[step(p["D"])]); keep |= ~has
        print("== %s noise, seed %d: %.4f of the stars bend by noise alone; hidden stars in %d, %d taken out as if on a list" % (model, seed, (n["D"] > LINE).mean(), has.sum(), (~keep).sum())); true = (n["DH"][keep] * (n["kh"] / p["kh"])[b[keep]][:, None] > LINE).sum(); S = {k: v[keep] for k, v in S.items()}; C = collect(S, (w + W)[keep], mag[keep], dist[keep], np_, seed, nt=NKN, npl=40); j = judge(C, SHARE); show("made-up stars %d" % keep.sum(), j); print("   true: %d by chance; off by %+.1f errors   %s   (%.0f s)" % (true, (j["c"] - true) / j["err"], "PASS" if abs(j["c"] - true) <= 2 * j["err"] else "FAIL", time.time() - t0))
    elif sys.argv[1] == "wbm15":
        G, F, q, mag, dist = pairs15(); S = pad(G, load(os.path.join(O15, "positions.npz"))["w"], q); C = collect(S, S["w"], mag, dist, np_, 15); np.savez(os.path.join(O, "half_wbm15.npz"), **C); print("noise factors, real %s\n   TURNS %s\n   MATCHED %s" % (C["k"].round(2), C["kT"].round(2), C["kM"].round(2))); show("WBM15's stars %d" % len(q), judge(C, SHARE)); print("   (%.0f s)" % (time.time() - t0))
    elif sys.argv[1] == "field":
        row = sys.argv[2]; G, w, q, mag, dist = field16(); S = pad(G, w, q, drop=(G["two"] | G["blend"]) if row == "clean" else None)
        if row == "clean": u = S["ok"].sum(1) >= 30; q, mag, dist = q[u], mag[u], dist[u]; S = {k: v[u] for k, v in S.items()}
        if row == "ten": S["blk"] = blocks(S["t"], S["ok"], 10 / 365.25)
        C = collect(S, S["w"], mag, dist, np_, 40 + len(row)); np.savez(os.path.join(O, "half_%s.npz" % row), sid=G["sid"][q], **C); print("part 1, row %s: %d stars on neither list measured; nothing is told before the lists are weighed (wbm16_count.py read)   (%.0f s)" % (row, len(q), time.time() - t0))
