"""TID1: whole made-up skies at the real clusters' places, with their numbers of stars and their errors. No real motion is opened. python3 -B -W ignore tid1_mock.py <kind> <seed> [tag of the asked widths]
kinds: tide (Newton and the tide), more (the same plus 0.15 km/s of anything else), law, halfway (round heaps halfway in log between Newton-with-tide and law), dropped (law clusters whose stars faster than 1.2 widths were left off the lists)"""
import sys; from tid1_flow import *
kind, seed = sys.argv[1], int(sys.argv[2]); tag = sys.argv[3] if len(sys.argv) > 3 else "fore"; g = np.random.default_rng(4000 + seed); c, m = flowload(); use, U = pick(c, m); ml, mu = faint(c, m, use); ml, mu = dict(zip(c.id, ml)), dict(zip(c.id, mu)); T = asked(tag); U = U[(U.NJ <= 250) & (U.age > 8) & U.id.isin(T.index)].reset_index(drop=True); T = T.loc[U.id]; G = dict(tuple(use.groupby("id"))); L = Library("", tmin=80.); kern, sh = doubles(**OTHER); tables(doubles(**FIT)[0]); P, keep = [], []
for i, r in enumerate(U.itertuples()):
    q = G[r.id]; V = bulk(r.l, r.b, r.distance_50, r.pl, r.pb, np.nan_to_num(r.radial_velocity)); dm = 10 ** g.normal(0, .1); rr = r._replace(M=r.M * dm, RJ=r.RJ * dm ** (1 / 3))        # true mass not the listed one
    wl = spread(rr.M, rr.R, A0["canonical"])[0] * 10 ** g.normal(0, .05); w0 = 10 ** T.s.values[i] * dm ** (1 / 3) * 10 ** g.normal(0, .05); h = dict(tide=None, more=None, law=wl, dropped=wl, halfway=np.sqrt(wl * w0))[kind]
    a = copy(L, rr, q, V, g, mu[r.id], min(ml[r.id], .8), kern, sh, heap=h, more=.15 if kind == "more" else 0.)
    vx, vl, ex, el, _ = across(*a)
    if kind == "dropped": k = np.hypot(vx, vl) < 1.2 * wl; vx, ex = vx[k], ex[k]
    ok = (abs(vx) < WIN).sum() >= 12; keep.append(ok); P.append(widths([(vx, ex)])[0] if ok else None)
keep = np.array(keep); o = []
for lab, u in (("fresh", ~U.seen.values), ("seen", U.seen.values)):
    I = np.flatnonzero(u & keep); t = Test([P[i] for i in I], U.iloc[I], T.s.values[I]); s, _ = t.slopes(); v = t.rivals(); b0 = v["Newton and tide (none)"][0]; o.append(f"{lab} {len(I)}: B {t.B()[0]:+.3f} (A on Newton alone {t.B(base='N')[0]:+.3f}) slopes mass {s[0]:+.2f} size {s[1]:+.2f} | lnL less Newton-and-tide: " + ", ".join(f"{k} {x[0] - b0:+.1f}" + ("" if np.isnan(x[1]) else f" [{x[1]:+.2f}]") for k, x in v.items() if x[0] != b0))
print(f"{kind} seed {seed} | " + " || ".join(o), flush=True)
