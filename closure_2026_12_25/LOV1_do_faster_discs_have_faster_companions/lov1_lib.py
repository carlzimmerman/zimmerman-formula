"""LOV1: at equal ordinary mass, do discs that turn faster than the law's forecast also have faster companions?
Hosts, neighbours and the reading of companions' speeds: CGS1. Turning speeds and what is left of them after the law, ordinary mass, gas share, tilt and distance: RFS1's five sets of radio discs.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math, json, pickle; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", ".."); sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_24", "CGS1_companions_by_gas_share"))
from cgs1_lib import *; from cgs1 import fitx; HERE = os.path.dirname(os.path.abspath(__file__)); X_ = os.path.join(ROOT, "_external_data", "lov1"); os.makedirs(X_, exist_ok=True)
END_ = "LOV1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
SP0 = .045                          # a middling scatter of the leftovers, dex: only sets the unit of the sharpened leftover
def discs(ft="canonical", how="W20", lo=20, hi=300):
    """leftover speeds of the five sets; kept on disk because the loader is slow"""
    p = os.path.join(X_, "discs_%s_%s.pkl" % (ft, how))
    if not os.path.exists(p):
        import subprocess; subprocess.run([sys.executable, "-B", "-W", "ignore", os.path.join(HERE, "lov1_discs.py"), ft, how, str(lo), str(hi), p], check=True)
    return pickle.load(open(p, "rb"))
def read(dv, R, ms, mg, x, d, sp, W, K, w=None, sharp=True, third=.02, ft="canonical", full=False, zc=None, gas=True, floor="lean3", h=None, share=0.):
    """slope b of the companions' log speed on the host's leftover log speed. Levels by 0.2 dex of ordinary mass and one slope with gas share stand beside it; the floor of strangers is free by three rings, three steps of mass and third of the leftover.
    sharp: a leftover with a small error counts for more, d (SP0 / sp)^2; b keeps its meaning only through the made-up skies, read the same way"""
    if share: n = np.bincount(np.unique(h, return_inverse=True)[1])[np.unique(h, return_inverse=True)[1]]; w = (np.ones(len(dv)) if w is None else w) * n ** -share
    mb = L10(10 ** ms + 10 ** mg); s0 = sigma(v2("law", ms, mg, ft=ft), np.arange(len(dv)), R, K); m = np.digitize(mb, MB); st = np.eye(m.max() + 1)[m]; st = st[:, st.any(0)]; z = d * (SP0 / sp) ** 2 if sharp else d
    q3 = np.digitize(d if zc is None else zc, (-third, third)); ring, mc = np.digitize(R, RINGS), np.clip(((mb - 9.) / .5).astype(int), 0, 4)
    ce = ring * 100 + mc * 10 + q3 if floor == "full" else np.digitize(R, (150., 220.)) * 100 + np.digitize(mb, (10.1, 10.6)) * 10 + (q3 if floor == "lean3" else 0); th = fitx(dv, s0, np.c_[st, x - x.mean(), z] if gas else np.c_[st, z], ce, W, w); return th if full else th[-1]
def inside(H, arcmin=3., dv=1000.):
    """hosts with another galaxy of known redshift inside the radio beam, outside the host's own light"""
    N = neighbours(); h = xyz(H["ra"], H["dec"]); r = cKDTree(N["u"]).query_ball_point(h, arcmin * 60 / 206265, workers=4); n = np.array([len(q) for q in r]); i = np.repeat(np.arange(len(h)), n); j = np.concatenate([np.array(q, int) for q in r]); th = np.sqrt(((N["u"][j] - h[i]) ** 2).sum(1)) * 206265; k = (abs(N["cz"][j] - H["cz"][i]) < dv) & (th > np.maximum(1.2 * H["r26"][i], 25)); o = np.zeros(len(h), bool); o[i[k]] = True; return o
class Real:
    """lone hosts that have both companions and a leftover turning speed"""
    def __init__(s, ft="canonical", how="W20", iso=500., W=800., Rr=(30., 300.), cut=3., arcsec=20., clean=False, tilt=0., spmax=9., mb=(9., 11.5), **o):
        Q = discs(ft, how); cat = lambda f: np.concatenate([np.asarray(f(q)) for q in Q]); u, e, sp, cz, inc = cat(lambda q: q["u"]), cat(lambda q: q["e"]), cat(lambda q: q["sp"]), cat(lambda q: q["cz"]), cat(lambda q: q["inc"]); H, P, _ = sample(**{**dict(iso=iso, mb=mb, cz=(1300., 21000.), W=W, R=Rr), **o})
        r, j = cKDTree(u).query(xyz(H["ra"], H["dec"])); ok = (r < arcsec / 206265) & (abs(cz[j] - H["cz"]) < 300) & (abs(e[j]) < cut) & (inc[j] > tilt) & (sp[j] < spmax); ok &= ~inside(H) if clean else True; q = ok[P["i"]]; i = P["i"][q]; s.R, s.dv, s.W, s.ft = P["R"][q], P["dv"][q], W, ft; s.hs, s.inv = np.unique(i, return_inverse=True); h = s.hs; s.d, s.sp, s.inc = (e * sp)[j[h]], sp[j[h]], inc[j[h]]; s.ms, s.mg, s.x, s.mb, s.cz = H["ms"][h], H["mg"][h], H["x"][h], H["mb"][h], H["cz"][h]; s.pos = xyz(H["ra"], H["dec"])[h] * (s.cz / 70)[:, None]; s.all = int((ok & H["lone"]).sum()); s.K = kernel(); s.src, s.lm = P["src"][q], P["lm"][q]
    def shuffle(s, rg):
        """leftovers (with their errors) dealt out again among hosts of like ordinary mass"""
        m = np.digitize(s.mb, MB); k = np.arange(len(m))
        for g in np.unique(m): q = np.flatnonzero(m == g); k[q] = q[rg.permutation(len(q))]
        return k
    def b(s, perm=None, w=None, d=None, dv=None, sub=None, **o):
        d_ = s.d if d is None else d; p = np.arange(len(d_)) if perm is None else perm; i = s.inv; k = slice(None) if sub is None else sub
        return read((s.dv if dv is None else dv)[k], s.R[k], s.ms[i][k], s.mg[i][k], s.x[i][k], d_[p][i][k], s.sp[p][i][k], s.W, s.K, None if w is None else w[k], ft=s.ft, h=i[k], **o)
MAIN = dict(real={}, box={}, sky={}, read={})
def row(real={}, box={}, sky={}, read={}): return dict(real=real, box=box, sky=sky, read=read)
ROWS = {"main": MAIN,
 "plain leftover": row(read=dict(sharp=False)), "lone out to 300 kpc": row(real=dict(iso=300.), box=dict(iso=300.)), "lone out to 1 Mpc": row(real=dict(iso=1000.), box=dict(iso=1000.)), "lone cut 0.3 dex below": row(real=dict(small=.3), box=dict(small=.3)),
 "window 600 km/s": row(real=dict(W=600.), sky=dict(W=600.)), "window 1000 km/s": row(real=dict(W=1000.), sky=dict(W=1000.)), "companions 30 to 200 kpc": row(real=dict(Rr=(30., 200.)), sky=dict(rmax=200.)), "companions 100 to 300 kpc": row(real=dict(Rr=(100., 300.)), sky=dict(rmin=100.)),
 "beam 4 arcmin": row(real=dict(beam=240.)), "beam 5 arcmin": row(real=dict(beam=300.)), "no neighbour inside 3 arcmin": row(real=dict(clean=True)), "line width at half height": row(real=dict(how="W50")), "leftovers out to 5 errors": row(real=dict(cut=5.)), "tilt above 55 degrees": row(real=dict(tilt=55.)), "leftover error below 0.05": row(real=dict(spmax=.05), sky=dict(spmax=.05)),
 "no gas share beside it": row(read=dict(gas=False)), "thirds cut at 0.03": row(read=dict(third=.03)), "floor the same for all thirds": row(read=dict(floor="lean")), "floor by ring and finer mass": row(read=dict(floor="full")), "crowded hosts count less": row(read=dict(share=.5))}
SHOWN = {"ordinary mass below 10.4": row(real=dict(mb=(9., 10.4)), sky=dict(mb=(9., 10.4))), "ordinary mass above 10.4": row(real=dict(mb=(10.4, 11.5)), sky=dict(mb=(10.4, 11.5))), "FASHI hosts": row(real=dict(src=0)), "ALFALFA hosts": row(real=dict(src=1))}
def word(b, e, F):
    """F: {'halos': (forecast, error), 'law': (forecast, error)}"""
    z = {k: (b - v[0]) / math.hypot(e, v[1]) for k, v in F.items()}; H, L = abs(z["halos"]) <= 2, abs(z["law"]) <= 2; w = "THE DISC KNOWS ITS HALO" if H and not L else "THE DISC DOES NOT KNOW IT" if L and not H else "CANNOT TELL" if H and L else "NEITHER"; o = z["law"] if w[9:14] == "KNOWS" else z["halos"] if w[9:13] == "DOES" else 0; return w + (", strict" if abs(o) > 3 else ""), z
