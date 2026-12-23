"""KTP1 blind: section 7 with this program's P. Data: MGP1's D (5 rows, 13 draws) and WGH1's weight 0.876 +- 0.127. Score = WGH1's formula, written out again here. S per footing and mu_K: main row, weakest voting row (published draw; mean of the 12 other draws; the lower counts, as WGH1)."""
from ptab import *
Z = np.load(REPO + "/_external_data/wgh1/score.npz"); DD, OLD = Z["D"], Z["p"]; DR = ["main", "z < 0.10", "third 0.6 dex", "|dv| < 1500", "DESI only"]
def score(x, e, lp, al=.876, er=.127, r=slice(None)): e2 = e[r] ** 2 + .05 ** 2; y = x[r] - lp[r]; a, s = .5 * np.log(al), .5 * er / al; A = ((y / e2).sum() + a / s ** 2) / ((1 / e2).sum() + 1 / s ** 2); return np.sqrt(((y - A) ** 2 / e2).sum() + ((A - a) / s) ** 2)
word = lambda s: "RULED OUT" if s >= 5 else "STRAINED" if s >= 3 else "ALLOWED"
KS = ("_k1",) + tuple(f"_k1_n{q}" for q in range(2, 7))                                          # amendments A1, A2: kicked worlds over kicked twins, averaged over the throws there are
def raw(row, foot, mu, k, key):
    foot = "canonical" if row == "R1" and mu in ("0", "2") else foot                             # held m = 3: no a0 in it, the same world for both footings
    c = f"{OUT}/s_{row}_{foot}_{mu}".replace(".", "p") + f"{k}.npz"
    if not os.path.exists(c): return None
    z = np.load(c); return z[key] if key in z.files else None
def speeds(row, foot, mu, ks=KS, key="s"):
    """one row per throw: ring speeds, mean over the mock sky's seeds"""
    return np.array([x.mean(0) for x in (raw(row, foot, mu, k, key) for k in ks) if x is not None])
def match(a, b, ks, key):
    """speeds of world a and twin b, throw by throw, over the mock-sky seeds that both have"""
    s, t = [], []
    for k in ks:
        x, y = raw(*a, k, key), raw(*b, k, key); m = min(len(x), len(y)) if x is not None and y is not None else None
        if x is not None: s.append(x[:m].mean(0))
        if y is not None: t.append(y[:m].mean(0))
    return np.array(s), np.array(t)
SC = np.full(4, np.nan)                                                      # scatter of ln s from throw to throw, per ring, pooled over all worlds with two or more throws
def pooled():
    q, n = np.zeros(4), 0
    for row in ("main", "R1", "R2", "R3", "R4", "R5"):
        for f in M1.FT:
            for mu in ("none", "0", "0.76", "0.95", "2"):
                x = speeds(row, f, mu)
                if len(x) > 1: x = np.log(x); q += ((x - x.mean(0)) ** 2).sum(0); n += len(x) - 1
    return np.sqrt(q / max(n, 1)), n
def P(row, foot, mu, ks=KS, key="s"):
    b = row if row in ("R3", "R4", "R5", "R6", "X45") else "main"; s, t = match((row, foot, mu), (b, "canonical", "none"), ks, key)
    if not len(s) or not len(t): return None
    p = s.mean(0) / t.mean(0); return p, p * SC * np.sqrt(1 / len(s) + 1 / len(t)), len(s), len(t), s, t
def line(rows, al=.876, er=.127, r=slice(None)):
    """rows: list of (name, data row, ln P)"""
    v = np.array([[score(DD[d, k, 0], DD[d, k, 1], lp, al, er, r) for _, d, lp in rows] for k in range(DD.shape[1])]); w = v.min(1); return dict(main=v[0, 0], mainm=v[1:, 0].mean(), pub=w[0], row=rows[v[0].argmin()][0], mean=w[1:].mean(), sd=w[1:].std(), least=min(w[0], w[1:].mean()), each={n[0]: round(float(x), 2) for n, x in zip(rows, v[0])})
if __name__ == "__main__":
    SC, nf = pooled(); print(f"scatter of the speeds from throw to throw, per ring: {np.round(SC, 3).tolist()} ({nf} degrees of freedom)"); none = [(n, i, np.zeros(4)) for i, n in enumerate(DR)]; q = line(none[:1]); print(f"no slow fall, main row: published draw {q['main']:.2f}, others {q['mean']:.2f}")
    chk = line([("old main", 0, np.log(OLD[0, 0, 1, 0] / OLD[0, 0, 0, 0]))]); print(f"(own score with the replay's p, canonical mu_K 0, main row, published draw: {chk['main']:.2f})")
    for f in M1.FT:
        ok = []
        for mu in ("0", {"canonical": "0.95", "alt": "0.76"}[f], "2", "3.5", "6.3"):
            m = P("main", f, mu)
            if m is None: continue
            rows = [(n, i, np.log(m[0])) for i, n in enumerate(DR)]; txt = f"{f} mu_K {mu}: P main {np.round(m[0], 3).tolist()} +- {np.round(m[1], 3).tolist()} ({m[2]} throws / {m[3]})"; use = [m]
            for R in ("R1", "R2", "R3", "R4", "R5", "10 km/s"):                        # the last: amendment A1, point 4
                x = P(R, f, mu) if R[0] == "R" else P("main", f, mu, ks=("_k10", "_k10_n2"))
                if x is not None: rows.append((R, 0, np.log(x[0]))); use.append(x); txt += f"\n    {R} {np.round(x[0], 3).tolist()} +- {np.round(x[1], 3).tolist()} ({x[2]} / {x[3]})"
            L = line(rows); print(txt); print(f"    S main row {L['main']:.2f} (other draws {L['mainm']:.2f}); weakest {L['pub']:.2f} ({L['row']}), other draws {L['mean']:.2f} +- {L['sd']:.2f} -> {word(L['least'])}; each {L['each']}")
            rg = np.random.default_rng(5); dr = []
            for _ in range(200): u = [np.log(x[0]) + rg.normal(size=4) * x[1] / x[0] for x in use]; dr.append(line([(n, d, u[max(0, i - len(DR) + 1)]) for i, (n, d, _q) in enumerate(rows)])["least"])
            t = line(rows, r=slice(0, 3)); u0 = P("main", f, mu, ks=("",)); o, n_ = line(rows, .73, .15), line(rows, 1.20, .23); print(f"    beside: 200 draws of the scatter between throws: weakest {np.mean(dr):.2f} +- {np.std(dr):.2f}, below 5 in {np.mean(np.array(dr) < 5):.2f}; without widest ring weakest {t['pub']:.2f} / {t['mean']:.2f}; old sky's weight {o['pub']:.2f} / {o['mean']:.2f}; fresh sky's {n_['pub']:.2f} / {n_['mean']:.2f}", flush=True); ok.append((float(mu), L["least"]))
            if u0 is not None: r0 = [(n, i, np.log(u0[0])) for i, n in enumerate(DR)]; print(f"    unkicked over exact return: P {np.round(u0[0], 3).tolist()}, weakest of the data rows {line(r0)['least']:.2f}")
            e0 = raw("main", "canonical", "none", "", "s"); ex = np.mean([x.mean(0) / e0[:len(x)].mean(0) for x in (raw("main", f, mu, k, "s") for k in KS) if x is not None], 0); print(f"    kicked over exact return: P {np.round(ex, 3).tolist()}, weakest of the data rows {line([(n, i, np.log(ex)) for i, n in enumerate(DR)])['least']:.2f}")
            for key, nm in (("sc", "pairs of two centrals"), ("st", "pairs with a satellite")):
                x = P("main", f, mu, key=key)
                if x is not None: print(f"    {nm}: P {np.round(x[0], 3).tolist()} ({x[2]} / {x[3]} throws)")
        g = [m for m, s in ok if s >= 5]; bad = [m for m, s in ok if s < 5]; print(f"{f}: 5 or more at {g}, below 5 at {bad}\n")
