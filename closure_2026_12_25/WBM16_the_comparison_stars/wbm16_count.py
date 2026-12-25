#!/usr/bin/env python3
"""WBM16: gates, and parts 2 to 4 (rules: FROZEN_CRITERIA.md).
python3 -B wbm16_count.py find             after DONE: the finder on field, controls and late pairs -> _external_data/wbm16/found.npz; prints numbers of stars only
python3 -B wbm16_count.py gates            after DONE: G1 to G3
python3 -B wbm16_count.py read             after DONE, after part 1 and the new skies: parts 2, 3, 4, rows, shown items -> wbm16_count.json
python3 -B wbm16_count.py fake SEED CASE   made-up stars with known answers. CASE: same (q = 1, H = 1), poor (the field hides fewer), extra (150 fast pairs that hide nothing)
Kinds of lists: 0 none, 1 acceleration, 2 and 3 orbits seen in positions, 4 orbits from speeds or eclipses, 5 smaller lists."""
import glob, json, sys
from wbm16_lib import *
from wbm16_half import judge, chance, show, step
GHALF, FSC, NEWT, MIX = 15.1, 7105 / 7416, 30.1, ("C", "slow30", "LO", "HI"); LAB = ["on neither", "acceleration", "orbit in positions", "speeds or eclipses"]; grp = lambda k: np.array([0, 1, 2, 2, 3, 0])[k]
SPANS = ((3, 10), (10, 30), (30, 100), (100, 150), (150, 200))


# ---------- the skies
def skies(where):
    S = {}
    for k in ("none",) + MIX: f = [np.load(x) for x in sorted(glob.glob(os.path.join(where, "sky_%s_[0-9]*.npz" % k)))]; S[k] = {n: np.concatenate([x[n] for x in f]) for n in ("s", "has", "P", "D", "ruwe", "firm")}
    return S


def bent(D, firm, line, only_firm): return (D > line) & ((firm > FIRM) if only_firm else True)


def made(S, line=LINE, only_firm=False):
    """R: fast pairs made by hidden stars per bending fast pair, for each mix; r: the same for one hidden star with an orbit of each span"""
    n0 = (S["none"]["s"][:, 0] > 1.2).sum(1).mean(); R = {}
    for k in MIX: s = S[k]["s"][:, 0]; b = bent(S[k]["D"], S[k]["firm"], line, only_firm).any(2); f = s > 1.2; ps = b[s < .8].mean(); R[k] = (f.sum(1).mean() - n0) / ((f & b).sum(1).mean() - ps * f.sum(1).mean())
    c = lambda n, i: np.concatenate([(S[k][n][:, 0] if n == "s" else S[k][n]) for k in ("C", "HI", "LO")]); s, D, fi, h, P = (c(n, 0) for n in ("s", "D", "firm", "has", "P")); b = bent(D, fi, line, only_firm).any(2); one, P = h.sum(2) == 1, P.max(2); base = (S["none"]["s"][:, 0] > 1.2).mean(); r = {}
    for lo, hi in SPANS: m = one & (P > lo) & (P <= hi); f = (s > 1.2) & m; r["%d-%d" % (lo, hi)] = float((f.sum() - base * m.sum()) / max((f & b).sum(), 1))
    return R, r, n0


# ---------- parts 2 to 4 on one set of tables T: field (fD, fF, fG, fk, fw), teachers (tD, tF, tG, tk), pairs (pD, pF, pG, v), gone pairs (gk, gG, gv), sc
def teach(T, line, firm, wt=None, wf=None):
    """chance to bend by kind of list and half of brightness; kind 0 from the field stars on no list"""
    p = np.zeros((4, 2)); wt = np.ones(len(T["tD"])) if wt is None else wt; wf = np.ones(len(T["fD"])) if wf is None else wf; b, a = bent(T["tD"], T["tF"], line, firm), bent(T["fD"], T["fF"], line, firm); k, h = grp(T["tk"]), (T["tG"] > GHALF).astype(int); u, fh = T["fk"] == 0, (T["fG"] > GHALF).astype(int); w0 = T["fw"] * wf
    for j in (0, 1):
        p[0, j] = (w0 * a)[u & (fh == j)].sum() / max(w0[u & (fh == j)].sum(), 1e-9)
        for i in (1, 2, 3): m = (k == i) & (h == j); n = wt[m].sum(); p[i, j] = (wt * b)[m].sum() / n if n > 0 else (wt * b)[k == i].sum() / max(wt[k == i].sum(), 1e-9)
    return p


def before(T, p): return p[grp(T["gk"]), (T["gG"] > GHALF).astype(int)]      # per star of the gone pairs


def part3(T, line=LINE, firm=False, weights=True, half=None, small=True, seed=1, nb=1500):
    """q and its error; half: 0 brighter, 1 fainter stars only"""
    pb, fb = bent(T["pD"], T["pF"], line, firm), bent(T["fD"], T["fF"], line, firm); hs = lambda G: np.ones(G.shape, bool) if half is None else (G > GHALF) == half; pu, fu, gu = hs(T["pG"]), hs(T["fG"]), hs(T["gG"]) & (True if small else T["gk"] != 5); fw = T["fw"] if weights else (T["fw"] > 0).astype(float); g = np.random.default_rng(seed)
    def q(wp, wg, wf, wt):
        B = before(T, teach(T, line, firm, wt, wf)); a = ((pb * pu).sum(1) * wp).sum() + T["sc"] * ((B * gu).sum(1) * wg).sum(); n = (pu.sum(1) * wp).sum() + T["sc"] * (gu.sum(1) * wg).sum(); f = (fw * wf * fb * fu).sum() / (fw * wf * fu).sum(); return a / n / f, a / n * 1e3, f * 1e3
    o = lambda n: np.ones(n); N = [len(T["pD"]), len(T["gk"]), len(T["fD"]), len(T["tD"])]; x = q(*map(o, N)); r = np.array([q(*(np.bincount(g.integers(0, n, n), minlength=n).astype(float) for n in N)) for _ in range(nb)]); r = r[np.isfinite(r[:, 0])]; e = r.std(0)
    w = "MORE" if x[0] - 3 * e[0] > 1 else "FEWER" if x[0] + 3 * e[0] < 1 else "ALIKE" if abs(x[0] - 1) <= 2 * e[0] and e[0] <= .2 else "CANNOT TELL"; return dict(q=float(x[0]), err=float(e[0]), pairs=float(x[1]), pairs_err=float(e[1]), field=float(x[2]), field_err=float(e[2]), word=w)


def part4(T, SK, old=None, line=LINE, firm=False, twin=1., tea=None, seed=2, nb=1500):
    """H and U. twin: slow share multiplied by this (four twins instead of all slow pairs)"""
    R, r, n0 = made(SK, line, firm); pb = bent(T["pD"], T["pF"], line, firm).any(1); fast, slow = T["v"] > 1.2, T["v"] < .8; gf, gs = T["gv"] > 1.2, T["gv"] < .8; sc = T["sc"]; g = np.random.default_rng(seed); U = T if tea is None else dict(T, **tea)
    def B(wp, wg, wt):
        b = before(T, teach(U, line, firm, wt)); b = 1 - (1 - b).prod(1); nf = (wp * fast).sum() + sc * (wg * gf).sum(); bf = (wp * fast * pb).sum() + sc * (wg * gf * b).sum(); ps = ((wp * slow * pb).sum() + sc * (wg * gs * b).sum()) / ((wp * slow).sum() + sc * (wg * gs).sum()) * twin; tot = wp.sum() + sc * wg.sum(); ex = nf - NEWT * tot / 7105; return bf - ps * nf, ex, nf, bf, ps
    o = lambda n: np.ones(n); N = [len(pb), len(gf), len(U["tD"])]; x = B(*map(o, N)); boot = np.array([(lambda y: y[0] / y[1])(B(*(np.bincount(g.integers(0, n, n), minlength=n).astype(float) for n in N))) for _ in range(nb)]); H = {k: x[0] * R[k] / x[1] for k in MIX}; h = H["C"]; e = [boot.std() * R["C"], (max(H.values()) - min(H.values())) / 2, abs(R["C"] - made(old, line, firm)[0]["C"]) / 2 * x[0] / x[1] if old is not None else 0.]; rm = max(r.values())
    return dict(H=float(h), err=float(np.sqrt(np.sum(np.square(e)))), err_parts=[float(v) for v in e], H_by_mix={k: float(v) for k, v in H.items()}, R={k: float(v) for k, v in R.items()}, r=r, U=float(x[0] * rm / x[1]), U_err=float(boot.std() * rm), B=float(x[0]), excess=float(x[1]), fast=float(x[2]), bending_fast=float(x[3]), slow_share=float(x[4]), newton=float(n0))


def part2(T, pc):
    """numbers by step, chance off (pc: chance per star on no list, by step); weights not used"""
    st = step(T["fD"]); b = T["fD"] > LINE; k = grp(T["fk"]); n = np.array([np.bincount(st[b & (k == i)], minlength=6) for i in range(4)]).astype(float); ch = np.array([pc * (k == i).sum() for i in range(4)]); real = np.maximum(n - ch, 0); tot = np.maximum((n - ch).sum(0), 1e-9); return dict(seen=n.astype(int).tolist(), chance=ch.sum(0).round(2).tolist(), share_acc=(real[1] / tot).tolist(), share_orbit=((real[2] + real[3]) / tot).tolist(), share_none=(np.maximum(n[0] - ch[0], 0) / tot).tolist(), true=tot.tolist(), lists_bend=[[float(b[k == i].mean()), float(np.sqrt(max(b[k == i].mean() * (1 - b[k == i].mean()), 1e-4) / max((k == i).sum(), 1))), int((k == i).sum())] for i in (1, 2, 3)])


def unlisted(p2): s = np.clip(np.array(p2["share_none"]), .02, 1.); t = np.array(p2["true"]); return np.where(t > 1.5, s, s[t > 1.5][-1] if (t > 1.5).any() else 1.)


def amount(T, SK, pc):
    """stars with D above 30, chance off, against each mix"""
    w = T["fw"]; b = T["fD"] > 30; a = (w * b).sum() / w.sum(); e = np.sqrt((w ** 2 * b).sum()) / w.sum(); a -= pc[2:].sum(); n = (SK["none"]["D"] > 30).mean(); return {k: (float(a / ((SK[k]["D"] > 30).mean() - n)), float(e / ((SK[k]["D"] > 30).mean() - n))) for k in MIX}


def tell(T, SK, old, pc, rows=True, twin=1.):
    J = {}; p2 = J["part2"] = part2(T, pc); print("PART 2. Field stars that bend, by step of D (13.8, 20, 30, 50, 100, 200 up)"); [print("   %-22s %s" % (l, a)) for l, a in zip(LAB, p2["seen"])]; print("   by chance              %s\n   of the true ones: on the acceleration list %s; on a list of orbits %s; on neither %s" % (p2["chance"], *(np.round(p2[k], 2).tolist() for k in ("share_acc", "share_orbit", "share_none")))); print("   share of each list that bends: " + "; ".join("%s %.3f +- %.3f of %d" % (LAB[i + 1], *a) for i, a in enumerate(p2["lists_bend"])))
    p = teach(T, LINE, False); print("   teachers: share that bends, bright / faint half: " + "; ".join("%s %.3f / %.3f" % (LAB[i], *p[i]) for i in range(4)))
    a = J["part3"] = part3(T); print("PART 3. bending stars per thousand: pairs before the lists %.1f +- %.1f, field %.1f +- %.1f; q = %.2f +- %.2f   %s" % (a["pairs"], a["pairs_err"], a["field"], a["field_err"], a["q"], a["err"], a["word"]))
    h = J["part4"] = part4(T, SK, old); print("PART 4. fast pairs %.0f, bending %.1f; slow ones bend %.4f; B = %.1f of an excess of %.1f; H = %.2f +- %.2f (counting %.2f, mixes %.2f, skies %.2f) %s; U = %.2f +- %.2f, r %s" % (h["fast"], h["bending_fast"], h["slow_share"], h["B"], h["excess"], h["H"], h["err"], *h["err_parts"], {k: round(v, 2) for k, v in h["H_by_mix"].items()}, h["U"], h["U_err"], {k: round(v, 1) for k, v in h["r"].items()})); m = J["amount"] = amount(T, SK, pc); print("   stars with D above 30 over each mix: " + ", ".join("%s %.2f +- %.2f" % (k, *v) for k, v in m.items()))
    if rows:
        J["rows3"], frag = {}, []
        for lab, k in (("firm bends", dict(firm=True)), ("line 20", dict(line=20.)), ("D above 30", dict(line=30.)), ("field without weights", dict(weights=False)), ("brighter half", dict(half=0)), ("fainter half", dict(half=1)), ("gone stars on smaller lists left out", dict(small=False)), ("two-peaked and blended visits left out", None)):
            if k is None and "fDc" not in T: continue
            c = part3(T, **k) if k is not None else part3(dict(T, fD=T["fDc"], tD=T["tDc"], pD=T["pDc"])); J["rows3"][lab] = c; frag += [lab] if c["word"] != a["word"] else []; print("   row 3  %-40s q = %.2f +- %.2f  %s" % (lab, c["q"], c["err"], c["word"]))
        J["fragile3"] = frag; print("   rows that change part 3's word:", frag or "none"); J["rows4"] = {}
        for lab, k in (("line 20", dict(line=20.)), ("firm bends", dict(firm=True)), ("the old skies", None), ("four twins instead of all slow pairs", dict(twin=twin)), ("only the gone stars really fetched as teachers", "own")):
            if k is None and old is None or k == "own" and "own" not in T: continue
            c = part4(T, old) if k is None else part4(T, SK, old, tea=T["own"]) if k == "own" else part4(T, SK, old, **k); J["rows4"][lab] = c; print("   row 4  %-46s H = %.2f +- %.2f, U = %.2f" % (lab, c["H"], c["err"], c["U"]))
    return J


# ---------- made-up stars with known answers
def fake(seed, case):
    g = np.random.default_rng([1604, seed]); SK = skies(O2); V = np.load(os.path.join(O2, "visits_padded.npz")); Z = np.load(os.path.join(EXT, "wbm11/stars.npz")); G = np.stack([Z["U|phot_g_mean_mag" + n][V["pair"]] for n in "12"], 1); C = SK["C"]; o = g.permutation(40); TAKE = np.array([.05, .35, .7, .8, .9, .95])
    def listed(D, has, P): k = np.zeros(D.shape, int); s = has & (P < 3); k[s & (g.random(D.shape) < .2)] = 4; k[s & (g.random(D.shape) < .35)] = 3; k[has & (P >= 2) & (D > LINE) & (g.random(D.shape) < TAKE[step(D)])] = 1; return k
    def stars(sky, n, thin=0.):
        D, F, h, P, g_ = (np.concatenate([C[a][s].ravel() if a != "G" else G.ravel() for s in sky]) for a in ("D", "firm", "has", "P", "G")); q = g.permutation(len(D))[:n]; D, F, h, P, g_ = (x[q] for x in (D, F, h, P, g_)); no = h & (g.random(n) < thin); s = o[-1]; d0, f0 = SK["none"]["D"][s % 24].ravel()[q % 14210], SK["none"]["firm"][s % 24].ravel()[q % 14210]; D, F, h = np.where(no, d0, D), np.where(no, f0, F), h & ~no; return D, np.nan_to_num(F), g_, listed(D, h, P)
    fD, fF, fG, fk = stars(o[:2], 20000, .4 if case == "poor" else 0.); tD, tF, tG, tk = stars(o[2:12], 140000); m = (tk > 0) & (g.random(len(tk)) < .3); s = o[12]; pk = listed(C["D"][s], C["has"][s], C["P"][s]); v = C["s"][s, 0].copy()
    if case == "extra": v[g.permutation(np.flatnonzero(v < 1.2))[:150]] = 1.5
    out = (pk > 0).any(1); T = dict(fD=fD, fF=fF, fG=fG, fk=fk, fw=np.ones(20000), tD=np.r_[tD[m], fD[fk > 0]], tF=np.r_[tF[m], fF[fk > 0]], tG=np.r_[tG[m], fG[fk > 0]], tk=np.r_[tk[m], fk[fk > 0]], pD=C["D"][s][~out], pF=np.nan_to_num(C["firm"][s][~out]), pG=G[~out], v=v[~out], gk=pk[out], gG=G[out], gv=v[out], sc=1.); n0 = NEWT; ex = (v > 1.2).sum() - n0; hid = ((C["s"][s, 0] > 1.2) & (v > 1.2)).sum() - n0; allC = (C["D"] > LINE).mean(); bC, hC = C["D"] > LINE, C["has"]; fr = allC if case != "poor" else allC - .4 * hC.mean() * (bC[hC].mean() - (SK["none"]["D"] > LINE).mean())
    print("== made-up stars, seed %d, case %s: pairs %d, of these taken out by the lists %d; field stars on a list %d; teachers %d" % (seed, case, len(v), out.sum(), (fk > 0).sum(), len(T["tD"]))); pc = np.histogram(SK["none"]["D"], ED)[0] / SK["none"]["D"].size; J = tell(T, SK, SK, pc, rows="rows" in sys.argv); qt, ht = allC / fr, hid / ex; h, a = J["part4"], J["part3"]; e = np.hypot(h["err"], 1 / np.sqrt(max(hid, 1)) * ht * 0); print("   TRUE q %.2f: off by %+.1f errors   TRUE H %.2f: off by %+.1f errors   %s" % (qt, (a["q"] - qt) / a["err"], ht, (h["H"] - ht) / e, "PASS" if abs(a["q"] - qt) < 2.5 * a["err"] and abs(h["H"] - ht) < 2.5 * e else "LOOK"))


# ---------- the real stars
def find():
    """the finder on every new star (steps as in WBM15); with two-peaked and blended visits left out, once more"""
    need_open(); G, P = load(os.path.join(O, "geometry.npz")), load(os.path.join(O, "positions.npz")); n = np.diff(G["off"]); at = np.flatnonzero(n >= 20); S = pad(G, P["w"], at); r = pieces(S, lambda s, q: (lambda o: dict(D=o["D"], D2=o["D2"], x=o["x"], nu=o["nu"], p5=o["p5"], low=smallest(s, s["w"], o["x"], o["nu"], o["D"])))(whole(s, full=True))); Dc = again(G, P["w"], at); r["mu"] = r.pop("p5")
    np.savez(os.path.join(O, "found.npz"), sid=G["sid"][at], Dc=Dc, **r); print("stars measured %d of %d (the rest have fewer than 20 visits)" % (len(at), len(n)))


def again(G, w, at):
    S = pad(G, w, at, drop=G["two"] | G["blend"]); u = S["ok"].sum(1) >= 20; D = np.full(len(at), np.nan); S = {k: v[u] for k, v in S.items()}; D[u] = pieces(S, lambda s, q: whole(s))["D"]; return D


def tables():
    """all that parts 2 to 4 need, each star's D over the noise factor of its brightness"""
    need_open(); W, F = load(os.path.join(O, "who.npz")), load(os.path.join(O, "found.npz")); g = catalogue(F["sid"])["phot_g_mean_mag"]; look = lambda ids: (lambda i: np.where(F["sid"][i] == ids, i, -1))(np.minimum(np.searchsorted(F["sid"], ids), len(F["sid"]) - 1)); fa, ca = look(W["field"]), look(W["ctrl"]); un = fa[(W["fk"] == 0) & (fa >= 0)]; ed = edges(g[un]); b = np.searchsorted(ed, g); only = np.zeros(len(b), bool); only[un] = True; k, kc = (middle(np.where(only, F[n], np.nan), b) for n in ("D", "Dc")); D, low, Dc = F["D"] / k[b], F["low"] / k[b], np.nan_to_num(F["Dc"] / kc[b])
    m = fa >= 0; t = (ca >= 0) & W["teach"]; fl = m & (W["fk"] > 0); i = np.r_[ca[t], fa[fl]]; T = dict(fD=D[fa[m]], fF=low[fa[m]], fDc=Dc[fa[m]], fG=g[fa[m]], fk=W["fk"][m], fw=W["fw"][m], tD=D[i], tF=low[i], tDc=Dc[i], tG=g[i], tk=np.r_[W["ck"][t], W["fk"][fl]], gk=W["gk"], gG=catalogue(W["gid"].ravel())["phot_g_mean_mag"].reshape(-1, 2), gv=W["gv"], sc=FSC)
    j = np.flatnonzero((ca >= 0) & np.isin(W["ctrl"], W["gid"])); kd = dict(zip(W["gid"].ravel().tolist(), W["gk"].ravel().tolist())); T["own"] = dict(tD=D[ca[j]], tF=low[ca[j]], tG=g[ca[j]], tk=np.array([kd[int(s)] for s in W["ctrl"][j]], int))
    f, p = load(os.path.join(O15, "found.npz")), load(os.path.join(O15, "plan.npz")); at = p["at"]; have = (at >= 0).all(1); a = at[have]; kp = np.array([np.nanmedian(f["D1"][f["used"] & (f["bin"] == i)]) / MED for i in range(10)]); Z = np.load(os.path.join(EXT, "wbm_shared/pairs.npz")); z = lambda n: Z["U_main|" + n]; v = z("v_perp_kms") / (29.7847 * np.sqrt((z("M1_msun") + z("M2_msun")) / (z("sep_kAU") * 1e3))); G5 = load(os.path.join(O15, "geometry.npz")); q = np.unique(a); dc = np.full(len(f["sid"]), np.nan); dc[q] = again(G5, load(os.path.join(O15, "positions.npz"))["w"], q); kq = np.array([np.nanmedian(dc[f["bin"] == i]) / MED for i in range(10)])
    T.update(pD=f["D1"][a] / kp[f["bin"][a]], pF=f["low"][a] / kp[f["bin"][a]], pDc=np.nan_to_num(dc / kq[f["bin"]])[a], pG=f["mag"][a], v=v[have]); ids = np.stack([z("source_id1"), z("source_id2")], 1)[~have]; e15 = np.array([f["mag"][f["used"] & (f["bin"] == i)].max() for i in range(9)]); L = []
    for (s, u), vv in zip(ids, v[~have]):                      # late pairs: brightness bins and noise factors of WBM15
        d = []
        for x in (s, u): i, l = np.searchsorted(F["sid"], x), np.searchsorted(f["sid"], x); d.append(F["D"][i] / kp[np.searchsorted(e15, g[i])] if i < len(F["sid"]) and F["sid"][i] == x else f["D1"][l] / kp[f["bin"][l]] if l < len(f["sid"]) and f["sid"][l] == x else np.nan)
        L.append((vv, *d))
    return T, np.array(L), F, W, dict(k=k, ed=ed, fa=fa, ca=ca, g=g)


def gates():
    T, L, F, W, X = tables(); m = X["fa"] >= 0; i = X["fa"][m]; c = catalogue(F["sid"][i], ("pmra", "pmra_error", "pmdec", "pmdec_error")); d = np.stack([np.abs(F["mu"][i, 2] - c["pmra"]) / c["pmra_error"], np.abs(F["mu"][i, 3] - c["pmdec"]) / c["pmdec_error"]], 1); g1 = np.nanmedian(d, 0); print("G1 middle difference from Gaia's own motion, field, in its errors: %s   %s" % (g1.round(3), "PASS" if g1.max() < .5 else "FAIL")); print("G2 noise factors, bright to faint: %s   %s" % (X["k"].round(2), "PASS" if X["k"].min() >= .8 and X["k"].max() <= 3 else "FAIL"))
    t = (X["ca"] >= 0) & W["teach"] & (W["ck"] == 1); j = X["ca"][t]; b = np.searchsorted(X["ed"], X["g"][j]); s = (F["D"][j] / X["k"][b] > LINE); print("G3 controls with an acceleration that bend: %.3f of %d   %s" % (s.mean(), len(s), "PASS" if s.mean() >= .7 else "FAIL"))
    if os.path.exists(os.path.join(O, "field2.npz")) and glob.glob(os.path.join(O, "sky_C_*.npz")):
        A = load(os.path.join(O, "field2.npz")); S = skies(O)["C"]; o = []
        for lo, hi in ((30, 50), (50, 100)): f = (A["D"] > lo) & (A["D"] <= hi); s = (S["D"] > lo) & (S["D"] <= hi); o.append((np.median(A["ruwe"][f]), np.median(S["ruwe"][s]), f.sum()))
        print("G4 middle RUWE, field against new skies: D 30 to 50 %.3f / %.3f (%d stars), 50 to 100 %.3f / %.3f (%d stars)   %s" % (*o[0], *o[1], "PASS" if all(abs(x[0] - x[1]) <= .05 for x in o) else "FAIL: the skies do not fit the stars"))


def read():
    T, L, F, W, X = tables(); H = {r: load(os.path.join(O, "half_%s.npz" % r)) for r in ("main", "clean", "ten")}; C = H["main"]; sh = np.array([.9, .7, .5, .3, .2, .1])
    for _ in range(8): j = judge(C, sh); pc = chance(C, j); p2 = part2(T, pc); sh = unlisted(p2)                # the lists' shares and the chance need each other: a few rounds
    print("PART 1. share of true bending stars on neither list, by step: %s" % sh.round(2)); show("field stars on neither list, %d" % C["n"], j); J = dict(part1=j, chance=pc.tolist(), rows1={}); frag = []; mag = C["G"]
    for lab, c, kw in (("brighter half", C, dict(use=mag <= GHALF)), ("fainter half", C, dict(use=mag > GHALF)), ("two-peaked and blended visits left out", H["clean"], {}), ("blocks of 10 days", H["ten"], {}), ("line 9.2", C, dict(line=9.2))): r = judge(c, sh, **kw); J["rows1"][lab] = r; frag += [lab] if r["word"] != j["word"] else []; print("   row 1  %-40s c = %.1f +- %.1f, TURNS %.1f, MATCHED %.1f  %s" % (lab, r["c"], r["err"], r["T"], r["M"], r["word"]))
    J["fragile1"] = frag; print("   rows that change part 1's word:", frag or "none"); old = skies(O2); SK = skies(O); q = json.load(open(os.path.join(W15, "wbm15_count.json"))); slow = (T["pD"] > LINE).any(1)[T["v"] < .8].mean(); J.update(tell(T, SK, old, pc, twin=q["B"]["bends"]["twins"] / slow))
    f15 = os.path.join(EXT, "wbm16/half_wbm15.npz")
    if os.path.exists(f15): c15 = load(f15); print("SHOWN, no vote."); show("WBM15's own stars, %d, thinned like the field" % c15["n"], judge(c15, sh))
    print("SHOWN, no vote. Late pairs %d, measured %d, fast %d: bending %d (fast ones %d)" % (len(L), np.isfinite(L[:, 1:]).all(1).sum(), (L[:, 0] > 1.2).sum(), (np.nanmax(np.c_[L[:, 1:], np.zeros(len(L))], 1) > LINE).sum(), ((np.nanmax(np.c_[L[:, 1:], np.zeros(len(L))], 1) > LINE) & (L[:, 0] > 1.2)).sum())); pr = T["pD"]; n = np.histogram(pr, ED)[0][:2].sum(); ch = 14210 * pc[:2].sum(); mk = (np.histogram(SK["C"]["D"], ED)[0] / len(SK["C"]["D"]) - np.histogram(SK["none"]["D"], ED)[0] / len(SK["none"]["D"])); t = (mk * sh)[:2].sum(); print("   WBM15's part A again: stars of our pairs with D of 13.8 to 30: %d, by chance %.1f, the mix less the lists' share would give %.1f: %.2f +- %.2f of it" % (n, ch, t, (n - ch) / t, np.hypot(np.sqrt(n), ch * j["err"] / max(j["c"], 1)) / t)); json.dump(J, open(os.path.join(O if DRY else HERE, "wbm16_count.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    if sys.argv[1] == "fake": fake(int(sys.argv[2]), sys.argv[3])
    else: {"find": find, "gates": gates, "read": read}[sys.argv[1]]()
