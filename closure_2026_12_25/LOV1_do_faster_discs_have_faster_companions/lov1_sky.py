"""LOV1: made-up skies. Four simulated boxes (Simba, TNG100, TNG300, EAGLE) with their own galaxies, companions, strangers and falling-in; on each, two worlds: its own ordinary halos, and the law on ordinary matter alone. Read by the same program as the real sky.
python3 -B -W ignore lov1_sky.py BOX FOOTING main|rows0|rows1 -> sky/*.json, .out. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from lov1_lib import *; import time
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_24", "CSL1_companion_speed_level")); import csl1_lib as CS; import cgs1_simba as SB, h5py
BOX = dict(Simba=((0, 1, 2), 1.), TNG100=((0, 1, 2), 1.), TNG300=((0,), .6), EAGLE=((0, 1, 2), 1.)); r0, r3 = int(np.argmin(abs(RR - 150))), int(np.argmin(abs(RR - 30))); KS = kernel(); SPS = np.concatenate([q["sp"][abs(q["e"]) < 3] for q in discs()])
def own_speed(name):
    """log turning speed of each galaxy in its own halo: all matter within 30 kpc (Simba) or the peak of its own curve (TNG, EAGLE)"""
    if name == "Simba": f = h5py.File(os.path.join(E_, "simba_m100n1024_s50_caesar", "m100n1024_140.hdf5"), "r")["galaxy_data"]["dicts"]; return .5 * L10(np.maximum(G * sum(f["masses.%s_30kpc" % k][:].astype(float) for k in ("dm", "gas", "stellar")) / 30, 1))
    f = dict(TNG300="TNG300-1_99", TNG100="TNG100-1_99", EAGLE="RefL0100N1504_26")[name]; d = np.load(os.path.join(E_, "tng1", f + ".npy")); d = d if name == "EAGLE" else d[d["Subhalo_Flag"]]; return L10(np.maximum(d["Subhalo_Vmax"].astype(float), 1))
def leftover(lv, mb, x, k):
    m = mb - 10.4; A = np.c_[np.ones(len(m)), m, m ** 2, m ** 3, x, x ** 2, x * m]; w = k.copy()
    for _ in range(5): r = lv - A @ np.linalg.lstsq(A[w], lv[w], rcond=None)[0]; s = 1.4826 * np.median(abs(r[w] - np.median(r[w]))); w = k & (abs(r) < 3 * s)
    return r, s
MS = np.arange(9., 11.6, .4); RS = np.array([30., 80., 150., 220., 300.1])
class Box:
    def __init__(s, name, ft="canonical", iso=500., small=.5, limit=8.8):
        s.name, s.ft = name, ft; ax, th = BOX[name]; V = s.V = CS.view(CS.sim(name), ax, limit=limit, iso=iso, small=small, thin=th); law = v2("law", V["ms"], V["mg"], ft=ft); s.lv = own_speed(name)[V["u"]]; s.ratio = np.sqrt(law[:, r0] / V["real"][:, r0]); s.lawv = .5 * L10(law[:, r3])
        T = s.T = Real(ft); s.tm = np.digitize(T.mb, MS); s.need = np.histogram2d(T.mb[T.inv], T.R, (np.r_[MS, 12.], RS))[0]
    def sky(s, world, seed, es=.12, eg=.06, W=800., tot=1., rmin=0., rmax=1e9, spmax=9., mb=(9., 11.5), near=600.):
        """world: 'own' halos or 'law'. Errors in stars and gas move the listed mass; the rest of each disc's leftover is noise, drawn so that its whole scatter is that of a real host of like mass. Pairs are weighted to the real sample's mix of mass and distance from the host"""
        V, T = s.V, s.T; rg = np.random.default_rng(seed + 100); n = len(V["u"]); ms, mg = V["ms"] + es * rg.normal(size=n), V["mg"] + eg * rg.normal(size=n); m = L10(10 ** ms + 10 ** mg); x = mg - ms; k = (m > 9.2) & (m < 11.5); lv = s.lv if world == "own" else s.lawv; c = np.polyfit(m[k], x[k], 3); x = x - np.polyval(c, m); sp = np.zeros(n); g = np.digitize(m, MS)
        for q in np.unique(g): f = T.sp[abs(s.tm - q) <= (0 if (s.tm == q).sum() > 30 else 9)]; sp[g == q] = rg.choice(f, (g == q).sum())
        sp = sp * tot; _, own = leftover(lv, m, x, k); d, seen = leftover(lv + np.sqrt(np.maximum(sp ** 2 - own ** 2, 0)) * rg.normal(size=n), m, x, k); i = V["i"]; dv = V["dv"] * (1. if world == "own" else np.where(V["r3"] < near, s.ratio[i], 1.)); dv = dv + EV * rg.normal(size=len(dv)); q = (abs(dv) < W) & k[i] & (abs(d) < 3 * np.maximum(sp, own))[i] & (V["R"] > rmin) & (V["R"] < rmax) & (sp[i] < spmax) & (m[i] > mb[0]) & (m[i] < mb[1])
        i, R = i[q], V["R"][q]; e = (np.r_[MS, 12.], RS); have = np.histogram2d(m[i], R, e)[0]; w = np.where(have > 0, s.need / np.maximum(have, 1), 0)[np.clip(np.digitize(m[i], e[0]) - 1, 0, len(e[0]) - 2), np.clip(np.digitize(R, RS) - 1, 0, 3)]; w = np.minimum(w / np.average(w), 8.); return dict(dv=dv[q], R=R, ms=ms[i], mg=mg[i], x=x[i], d=d[i], sp=sp[i], W=W, K=KS, w=w + 1e-6, ft=s.ft, h=i), own, seen
    def slope(s, world, n=6, rd={}, **o):
        B = []
        for q in range(n): a, own, seen = s.sky(world, q, **o); B.append(read(**a, **rd))
        return float(np.mean(B)), float(np.std(B)), own, seen, len(a["dv"])
if __name__ == "__main__":
    name, ft, part = sys.argv[1:4]; O, LG, t = {}, [], time.time(); out = os.path.join(HERE, "sky", "%s_%s_%s" % (name, ft, part)); os.makedirs(os.path.dirname(out), exist_ok=True); boxes = {}
    def go(key, lab, world, n=4, box={}, sky={}, rd={}):
        k = json.dumps(box, sort_keys=True)
        if k not in boxes: boxes.clear(); boxes[k] = Box(name, ft, **box)
        r = boxes[k].slope(world, n, rd, **sky); O["%s|%s|%s" % (key, lab, world)] = r; LG.append("%-30s %-14s %-4s slope %+.3f (sky to sky %.3f) | own leftover %.3f, seen %.3f, companions %d" % (key, lab, world, *r)); print(LG[-1], flush=True)
    for w in ("own", "law"):
        if part == "main":
            for lab, sk in {"main": {}, "stars 0.08": dict(es=.08), "stars 0.16": dict(es=.16), "gas 0.12": dict(eg=.12)}.items(): go("main", lab, w, 20 if lab == "main" else 12, sky=sk)
        else:
            L_ = [(k, r) for k, r in {**ROWS, **SHOWN}.items() if k != "main" and (r["box"] or r["sky"] or r["read"])]
            for k, r in [q for j, q in enumerate(sorted(L_, key=lambda q: json.dumps(q[1]["box"]))) if j % 2 == int(part[-1])]: go(k, "main", w, 6, r["box"], r["sky"], r["read"])
    json.dump(O, open(out + ".json", "w"), indent=0); LG.append(END_); open(out + ".out", "w").write("\n".join(LG) + "\n"); print("%.0f s" % (time.time() - t))
