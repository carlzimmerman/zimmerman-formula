"""Step 5: the real companion speeds. Run only after b4_mocks.txt shows the fit returns planted N within 5 per cent with honest errors.
usage: b6_real.py footing nboot row [row ...]   -> CACHE/real_<footing>_<row>.npz"""
from b_fit import *
import time
FT, NBT = sys.argv[1], int(sys.argv[2]); d = dict(np.load(os.path.join(CACHE, "b1.npz"))); mod = Model(A0[FT])
MZ = np.array([.02, .06, .10, .16]); MR = np.array([15, 30, 50, 75, 130, 200, 300, 500.]); MS = np.array([[.714, .700, .764, .795, .806, .809, .814], [.652, .654, .707, .745, .783, .798, .809], [.676, .636, .644, .699, .735, .781, .803]])   # measured share, b2_counts.txt
def compl(z, R):
    x = np.log(R); m = np.log(np.sqrt(MR[1:] * MR[:-1])); zc = np.array([.045, .08, .13]); q = np.array([np.interp(x, m, a) for a in MS]); w = np.clip(np.interp(z, zc, [0, 1, 2]), 0, 1.999999); i = w.astype(int); f = w - i; k = np.arange(len(x)); return (1 - f) * q[i, k] + f * q[np.minimum(i + 1, 2), k]
def floorshape(d, bins):
    """shape of the floor in dv from neighbours at 500 to 1000 kpc of the same hosts, symmetric, 200 km/s cells"""
    i = d["PI"]; o = []
    for b in range(NB):
        h = np.zeros(len(d["lm"]), bool); h[bins[b]["h"]] = True; k = h[i] & (d["PR"] > 500) & (d["PR"] < 1000) & (np.abs(d["PD"]) < WIN) & (d["pap"] >= d["ap"][i] + 1); c = np.histogram(np.abs(d["PD"][k]), np.arange(0, WIN + 1, 200.))[0] + 1.; c = c / c.sum() / 400.; v = np.abs(d["PD"][bins[b]["k"]]); o.append(c[np.clip((v / 200).astype(int), 0, len(c) - 1)])
    return o
def row(r):
    kw, s, q = {}, {}, {}
    if r == "no_central_speed": s = dict(need_v=False)
    elif r == "pairs_weighted": q = dict(pairw=True)
    elif r == "lone_starmass": s = dict(lone="lone_m")
    elif r == "lone_starmass_no_v": s = dict(lone="lone_m", need_v=False)
    elif r == "lone_starmass_pairs": s = dict(lone="lone_m"); q = dict(pairw=True)
    elif r == "R200": s = dict(rr=(30., 200.))
    elif r == "R75": s = dict(rr=(75., 300.))
    elif r == "z_low": s = dict(zr=(.02, .10))
    elif r == "z_high": s = dict(zr=(.10, .16))
    elif r == "win1000": s = dict(win=1000.); q = dict(win=1000.)
    elif r == "abs_mag": s = dict(lone="loneabs", absmag=True)
    D = dict(d)
    if r == "wisconsin_masses": D["lm"] = d["wm"]          # both bin and star mass on the other single scale
    if r == "original_masses": D["lm"] = d["lm0"]
    if r == "flag0": D["lm"] = np.where(d["f0"], d["lm"], np.nan)
    B = sample(D, **s); o = dict(lnN=[], dN=[], f=[], g=[], nh=[], np=[], sig=[], dsig=[], lm=[], gd=[])
    U = floorshape(d, B) if r == "floor_shape" else None
    for b in range(NB):
        t = B[b]; dv = d["PD"][t["k"]]; hs, inv = np.unique(t["h"], return_inverse=True); rng = np.random.default_rng([b, 5]); k = dict(q)
        if r == "profile_completed": k["cR"] = 1 / compl(d["z"][t["h"]], t["R"])
        if r == "redshift_errors": k["err2"] = np.where(d["f0"][t["h"]], 10., 25.) ** 2 + np.where(d["pf0"][t["k"]], 10., 25.) ** 2
        if r == "floor_shape": k["U"] = U[b]
        if r == "one_slope": k["slopes"] = (2.1, 2.1)
        if r in ("R200", "R75"): k["slopes"] = tuple(np.load(os.path.join(CACHE, f"real_{FT}_main.npz"))["g"][b])     # number profile of the full range: the emptied rings would otherwise steer the slopes (first try did, wrong)
        x = fit(dv, t["R"], t["lm"], inv, mod, full=True, **k); o["lnN"].append(x["lnN"]); o["f"].append(x["f"]); o["g"].append(x["g"]); o["nh"].append(x["nh"]); o["np"].append(x["np"]); o["sig"].append(x["sig"]); o["lm"].append(t["lm"][np.unique(t["h"], return_index=True)[1]].mean())
        bb = boot(dv, t["R"], t["lm"], inv, mod, NBT, rng, full=True, **k); o["dN"].append([y["lnN"] for y in bb]); o["dsig"].append([y["sig"] for y in bb]); o["gd"].append([y["g"] for y in bb])
    o["dN"] = np.array(o["dN"]).T; o["dsig"] = np.array(o["dsig"]).T; return o
if __name__ == "__main__":
    for r in sys.argv[3:]:
        t = time.time(); o = row(r); np.savez(os.path.join(CACHE, f"real_{FT}_{r}.npz"), **{k: np.array(v) for k, v in o.items()}); print(f"{FT} {r}: N " + " ".join(f"{np.exp(a):.2f}({e:.2f})" for a, e in zip(o["lnN"], np.exp(o["lnN"]) * o["dN"].std(0))) + f"  [{time.time()-t:.0f} s]", flush=True)
