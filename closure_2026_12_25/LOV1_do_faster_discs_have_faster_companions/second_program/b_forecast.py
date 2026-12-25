"""What each world would read, box by box: b for the page's setting and for the counted rows a box can follow. Writes forecast_<footing>_<box>.json. Uses the real hosts' masses, distances and leftover errors only."""
import sys, json, time; from b_boxes import *
ft, name, nd = sys.argv[1], sys.argv[2], int(sys.argv[3]); HERE = os.path.dirname(os.path.abspath(__file__)); L = leftovers(ft); T, P, o = sky(L); B0 = base(name, L); O = {}; t0 = time.time()
ROWS = dict(main={}, plain=dict(sharp=False), lone300=dict(iso=300.), lone1000=dict(iso=1000.), drop03=dict(drop=.3), win600=dict(W=600.), win1000=dict(W=1000.), near200=dict(R=(30., 200.)), far100=dict(R=(100., 300.)), cut5=dict(cut=5.), small05=dict(smax=.05), nogas=dict(gas=False), third03=dict(third=.03), floorsame=dict(floor="same"), floorfine=dict(floor="fine"))
for es in (.12, .08, .16):
    for k in range(nd):
        w = World(name, L, T, P, ft, es=es, seed=100 + k, base=B0)
        for world in ("halos", "law"):
            rng = np.random.default_rng(500 + k); d, sr, sd = w.leftover(world, rng); st = rng.bit_generator.state
            for r, kw in (ROWS.items() if es == .12 else [("main", {})]):
                if r not in ("main",) and k >= max(2, nd // 2): continue
                rng.bit_generator.state = st; q = w.read(world, d, sr, rng=rng, **kw); O.setdefault("%s|%s|%.2f" % (world, r, es), []).append(q["b"])
            if es == .12: O.setdefault(world + "|clipped", []).append(float((sd > sr)[(w.mbo > 9.5) & (w.mbo < 11.3) & w.z["host"]].mean())); O.setdefault(world + "|n", []).append([q["n"], q["hosts"]]); rng2 = np.random.default_rng(500 + k); d, sr, sd = w.leftover(world, rng2, squeeze=True); O.setdefault(world + "|squeeze|0.12", []).append(w.read(world, d, sr, rng=rng2)["b"])
json.dump(O, open(os.path.join(HERE, "forecast_%s_%s.json" % (ft, name)), "w")); print(name, ft, round(time.time() - t0), "s", {k: np.round(np.mean(v, 0), 3).tolist() for k, v in O.items()})
