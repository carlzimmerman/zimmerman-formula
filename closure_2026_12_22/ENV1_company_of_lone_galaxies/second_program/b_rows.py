"""ENV1 blind: one measurement, sky catalogue against box, with every choice as an option. Used unchanged for mocks (b_controls.py) and for DESI (b_real.py)."""
from b_lib import *
BOX = load_box()
def ready(c):
    footprint(c); limits(c); patches(c); r = np.where(c["me"] & (c["z"] > .03))[0]; r = np.random.default_rng(6).permutation(r)[:600000]; c["ran"] = r[inside(c, c["u"][r], np.full(len(r), .07))]; c["edge"] = c["near"][inside(c, c["u"][c["near"]], np.full(len(c["near"]), .07))]
    c["pnorth"] = np.bincount(patch_of(c, c["u"][::7]), c["north"][::7], c["pc"].n) > .5 * np.bincount(patch_of(c, c["u"][::7]), minlength=c["pc"].n); return c
def chance(floor):
    """(edges, chance) that an unmeasured true neighbour carries the lens's redshift in the catalogue; read off the mocks (b_controls.py clause)"""
    f = np.load(os.path.join(HERE, "b_clause.npy")); return f[0, 0], f[0 if floor < 10.2 else 1, 1][:-1]
def sprinkle(c, n, seed=12, edge=True):
    """n places thrown evenly over the sky inside the survey, no galaxy needed there"""
    rng = np.random.default_rng(seed); u = rng.normal(size=(30 * n, 3)); u /= np.linalg.norm(u, axis=1)[:, None]; u = u[c["tree"].query_ball_point(u, chord(np.radians(5 / 60)), return_length=True) >= 5]; return (u[inside(c, u, np.full(len(u), .07))] if edge else u)[:n]
def halve(c, seed=4):
    """control 2: every second galaxy thrown evenly over the survey, so half of any excess is gone (not to places of other galaxies: those crowd round the random places); lenses are still chosen in the full catalogue"""
    rng = np.random.default_rng(seed); n = len(c["z"]); s = rng.random(n) < .5; d = dict(c); d["u"] = c["u"].copy(); t = sprinkle(c, 400000, 13, edge=False); d["u"][s] = t[rng.integers(0, len(t), s.sum())]; return d
def measure(c, floor, dv=1000., rule=True, only0=False, epoch="lens", thin=True, dm=0., axes=(0, 1, 2), vel=True, wrong_h=False, allowed=False, nbr=None, places=None, K=10, cache=None, clause=True, own_h=False):
    """cache: dict that keeps the sky sums and the number matching between rows that share them"""
    cache = {} if cache is None else cache
    k0 = ("num", floor, own_h)
    if k0 not in cache: cache[k0] = match(BOX["ms"], number(c, floor), HB if own_h else HG)
    lm = cache[k0]; tab = table(lm, BOX["mh"]); ks = ("sky", floor, dv, rule, only0, allowed, nbr is not None, places is not None, K, own_h)
    if ks not in cache:
        o = sky_run(c, floor, tab, dv=dv, rule=rule, only0=only0, K=K, allowed=allowed, nbr=nbr, places=places); o["share"] = share_theta(c, o["L"]); cache[ks] = o
    sky = cache[ks]
    if not thin: sky = {**sky, **{k: sky[k] / sky["share"][1][-NR:] for k in ("DN", "DW", "RN", "RW")}}
    zb = sky["zm"] if epoch == "lens" else np.full(NB, 1 / AB - 1)
    box = box_run(BOX, lm + dm, floor, tab, zb, sky["sub"], share=sky["share"] if thin else None, dv=dv, rule=rule, axes=axes, vel=vel, wrong_h=wrong_h, allowed=allowed, own_h=own_h, clause=chance(floor) if clause and thin and rule else None)
    return sky, box
def scores(sky, box, key="W", keep=None):
    S, M = boots(sky, box, key, keep=keep); return dict(A_in=ratio(S, M, INR), A_out=ratio(S, M, OUTR), S=S, M=M)
def line(tag, q):
    i, o = q["A_in"], q["A_out"]; return f"{tag:<46s} A_in {i['A']:6.3f} +- {i['err']:.3f} {word(i['A'], i['err']):<12s}  A_out {o['A']:6.3f} +- {o['err']:.3f} {word(o['A'], o['err'])}"
def detail(sky, box, q):
    L = [f"   lenses {sky['n'].tolist()}, mean z {np.round(sky['zm'], 3).tolist()}, survey share of the rings {np.round(sky['cov'][1], 3).tolist()}, share measured (0.03-0.1-0.2-0.3-0.5-0.7-1-1.4-2-3-4-5) {np.round(sky['share'][1], 3).tolist()}",
         f"   box: kept by the rule {np.round(box['frac'].mean(0), 3).tolist()}, satellites among them {np.round(box['sat'].mean(0), 3).tolist()}"]
    for r, s in (("in", "A_in"), ("out", "A_out")): L.append(f"   {s} by lens bin " + " ".join(f"{a:.2f}+-{e:.2f}" for a, e in zip(q[s]["per"], q[s]["pere"])) + "; joining weights " + " ".join(f"{w:.2f}" for w in q[s]["w"]) + "; excess sky " + " ".join(f"{x:.3g}" for x in q[s]["s"]) + ", box " + " ".join(f"{x:.3g}" for x in q[s]["m"]))
    a = [ratio(q["S"], q["M"], slice(r, r + 1)) for r in range(NR)]; L.append("   ring by ring " + "; ".join(f"{RE[r]:g}-{RE[r + 1]:g}: {a[r]['A']:.2f}+-{a[r]['err']:.2f}" for r in range(NR))); return "\n".join(L)
