"""The reading. Locked: runs only when checks 1 to 3 have passed on this footing and the forecasts are on disk.
stage 'sabotage': check 4, prints the change only. stage 'main': the answer. stage 'rows a b': counted rows a to b."""
import sys, json, glob; from b_core import *
HERE = os.path.dirname(os.path.abspath(__file__)); ft, stage = sys.argv[1], sys.argv[2]; txt = open(os.path.join(HERE, "checks_%s.out" % ft)).read(); assert txt.count("PASS") == 4 and "FAIL" not in txt, "checks not passed"; assert os.path.exists(os.path.join(HERE, "FORECASTS.out")), "no forecasts yet"
def go(name, lo=None, sky_kw={}, third=THIRD, gas=True, floor="full", sharp=True, n=60, crowd=False, sab=0., pick=None, seed=1, points=False):
    L = leftovers(ft, **(lo or {})); T, P, o = sky(L, **sky_kw)
    if pick is not None: k = pick(T)[P["h"]]; P = {a: b[k] for a, b in P.items()}
    X = design(T, P, third=third, gas=gas, floor=floor); h = P["h"]; s0 = width(T["mb"][h], P["R"], ft); z = zscore(T["d"], T["s"], sharp); w = None if not crowd else 1 / np.sqrt(np.bincount(h, minlength=len(z))[h])
    r = fit(P["dv"], s0, z[h], X, T["d"][h], o["W"], w=w, full=True)
    if sab: dv = P["dv"] * 10 ** (sab * z[h]); k = np.abs(dv) < o["W"]; q = fit(dv[k], s0[k], z[h][k], {a: (b[k] if isinstance(b, np.ndarray) else b) for a, b in X.items()}, T["d"][h][k], o["W"]); return q - r["b"]
    if crowd: rng = np.random.default_rng(seed); S = []; act = np.unique(h); H_ = []; C_ = []
    if crowd:
        for _ in range(n):
            q = np.arange(len(z)); q[act] = act[deal(T["mb"][act], rng)]; S.append(fit(P["dv"], s0, z[q][h], X, T["d"][q][h], o["W"], w=w)); H_.append(fit(P["dv"], s0, z[h], X, T["d"][h], o["W"], w=w * (rng.multinomial(len(z), np.full(len(z), 1 / len(z)))[h] + 1e-9)))
        S, H_, C_ = np.array(S), np.array(H_), np.array(H_)
    else: S, H_, C_ = errors(T, P, ft, o["W"], X, sharp, n, seed)
    e = [float(a.std(ddof=1)) for a in (S, H_, C_)]; return dict(name=name, b=float(r["b"]), err=max(e), shuffle=e[0], hosts=e[1], cubes=e[2], own=float(r["eb"]), nc=len(h), nh=len(np.unique(h)), nl=len(z), gas=float(r["c"]), lev=np.round(r["lev"], 3).tolist())
ROWS = [("plain", dict(sharp=False)), ("lone300", dict(sky_kw=dict(iso=300.))), ("lone1000", dict(sky_kw=dict(iso=1000.))), ("drop03", dict(sky_kw=dict(drop=.3))), ("win600", dict(sky_kw=dict(W=600.))), ("win1000", dict(sky_kw=dict(W=1000.))), ("near200", dict(sky_kw=dict(R=(30., 200.)))), ("far100", dict(sky_kw=dict(R=(100., 300.)))), ("beam4", dict(sky_kw=dict(beam=240.))), ("beam5", dict(sky_kw=dict(beam=300.))), ("clear3", dict(sky_kw=dict(clear=True))), ("half", dict(lo=dict(how="W50"))), ("cut5", dict(lo=dict(cut=5.))), ("tilt55", dict(sky_kw=dict(tilt=55.))), ("small05", dict(sky_kw=dict(smax=.05))), ("nogas", dict(gas=False)), ("third03", dict(third=.03)), ("floorsame", dict(floor="same")), ("floorfine", dict(floor="fine")), ("crowdless", dict(crowd=True)),
        ("x_cgs1mass", dict(sky_kw=dict(mass="cgs1"))), ("x_light", dict(pick=lambda T: T["mb"] < 10.4)), ("x_heavy", dict(pick=lambda T: T["mb"] >= 10.4)), ("x_fashi", dict(pick=lambda T: np.isin(T["tag"], ("one", "edge", "oldF")))), ("x_alfalfa", dict(pick=lambda T: T["tag"] == "oldA")), ("x_edge_on", dict(pick=lambda T: T["tag"] == "edge")), ("x_no_edge_on", dict(pick=lambda T: T["tag"] != "edge"))]
if stage == "sabotage": c = go("sab", sab=.4); print("4. real speeds times 10^(0.4 z): b moves by %+.3f (%s) -> %s" % (c, ft, "PASS" if .25 <= c <= .45 else "FAIL"))
elif stage == "main": r = go("main", n=200); json.dump(r, open(os.path.join(HERE, "read_%s_main.json" % ft), "w")); print(ft, r)
else:
    a, b = int(sys.argv[3]), int(sys.argv[4]); o = []
    for nme, kw in ROWS[a:b]: o.append(go(nme, **kw)); r = o[-1]; print(ft, "%-12s b %+.3f +- %.3f (shuffle %.3f hosts %.3f cubes %.3f) companions %d hosts %d lone %d" % (nme, r["b"], r["err"], r["shuffle"], r["hosts"], r["cubes"], r["nc"], r["nh"], r["nl"]), flush=True)
    json.dump(o, open(os.path.join(HERE, "read_%s_rows_%02d.json" % (ft, a)), "w"))
