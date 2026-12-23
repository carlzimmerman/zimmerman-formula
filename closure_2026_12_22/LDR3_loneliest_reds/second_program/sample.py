"""The samples of the criteria page. pick(name) returns hosts and pairs WITHOUT speeds; the caller must ask for them by name (speeds())."""
from lib import *
_c = {}
# final look: DR = "" as the catalogue gives them; "1" DESI star masses raised by 0.055 dex per 0.05 in redshift (zero at 0.1); "2" C's masses as well (they were put on DESI's scale)
DR = os.environ.get("LDR3_DRIFT", "")
def fsv(sv): return sv + "dr" if DR and (sv != "sdss" or DR == "2") else sv
# extra samples of the attack: O = C's recipe on SDSS hosts inside DESI's sky; W, M = sample A with SDSS (Wisconsin) star masses put on DESI's scale, or the mean of the two masses
SV = dict(A="desi", B="desi", C="sdss", O="old", W="desiw", M="desim")
def raw(sv):
    if sv not in _c:
        h = dict(np.load(os.path.join(CACHE, "hosts_%s.npz" % fsv(sv)))); n = dict(np.load(os.path.join(CACHE, "nb_%s.npz" % fsv(sv)))); n["win"] = np.load(os.path.join(CACHE, "dv_%s.npz" % fsv(sv)))["win"]; _c[sv] = (h, n)
    return _c[sv]
def pick(name, iso=1.0, limit="p95", rr=(30., 300.), zr=None, extra=None, unm=False, window=True, comp=None, catlabel=False):
    """name A, B, C. comp: companions at least so many dex lighter (default: the same as iso)"""
    if name in "DE": return pickD(iso, limit, rr, extra, window, name=name)
    sv = SV[name]; h, n = raw(sv); z, m = h["z"], h["lm"]; comp = iso if comp is None else comp; zr = zr or (.02, .16)
    lone = (h["mx"] < -iso) & (z > zr[0]) & (z < zr[1]) & (h[limit] < m - iso) & (m >= (10.6 if name in "CO" else 10.3)) & (m < 11.8)
    if unm: lone &= h["un"] > 2.5*iso*.8
    if catlabel: lone &= h["redcat"]
    hasv = np.isfinite(h["vd"]) & (h["vd"] > 60) & (h["vd"] < 450)
    grp = lone.copy()                                         # companions go to the nearest lone red host of the same survey
    lone &= h["f0"] & ~np.isfinite(h["vd"]) if name == "B" else hasv
    if extra is not None: lone &= extra(h)
    i = n["I"]; k = np.flatnonzero(grp[i] & (n["lmj"] < m[i] - comp) & (n["R"] < 1000) & (n["freshj"]))
    w = k[n["win"][k]]; o = w[np.lexsort((n["R"][w], n["J"][w]))]; first = np.r_[True, n["J"][o][1:] != n["J"][o][:-1]]; own = np.sort(o[first])
    s = own if window else k; s = s[lone[i[s]] & (n["R"][s] >= rr[0]) & (n["R"][s] < rr[1])]
    return dict(name=name, sv=sv, hosts=np.flatnonzero(lone), k=s, h=i[s], R=n["R"][s], m=m[i[s]], z=z[i[s]], mj=n["lmj"][s], redj=n["redj"][s], vd=h["vd"][i[s]], da=h["da"][i[s]])
def region(name, ra, de):
    """D: the box its strip spans. E: everywhere but the two pieces of sky where the strip has data"""
    if name == "D" or os.environ.get("LDR3_TEST"): b = np.load(os.path.join(CACHE, "nb_strip.npz"))["box"]; return (ra > b[0]) & (ra < b[1]) & (de > b[2]) & (de < b[3])
    return ~((de > -4) & (de < 3) & (((ra > 128.5) & (ra < 141.5)) | ((ra > 155) & (ra < 237.5))))
def pickD(iso=1.0, limit="p90", rr=(30., 300.), extra=None, window=True, part=None, name="D"):
    """sample D: new DESI redshifts round the loneliest hosts of A and B on the strip (s12_new.py finds them)"""
    h = raw("desi")[0]
    sv = "strip" if name == "D" else name
    if sv not in _c:
        n = dict(np.load(os.path.join(CACHE, "nb_%s.npz" % fsv(sv)))); _c[sv] = (h, n)
    n = _c[sv][1]; a = np.zeros(len(h["z"]), bool); b = a.copy(); a[pick("A", iso, limit)["hosts"]] = True; b[pick("B", iso, limit)["hosts"]] = True
    lone = (a | b) & region(name, h["ra"], h["de"])
    if D_PART: lone &= a if D_PART == "A" else b
    if extra is not None: lone &= extra(h)
    i = n["I"]; k = np.flatnonzero(lone[i] & n["win"]); o = k[np.lexsort((n["R"][k], n["J"][k]))]; first = np.r_[True, n["J"][o][1:] != n["J"][o][:-1]]; s = np.sort(o[first]) if window else np.flatnonzero(lone[i]); s = s[(n["R"][s] >= rr[0]) & (n["R"][s] < rr[1])]
    fw = 1. if name == "D" else farweight(h["z"][i[s]])
    return dict(name=name, sv=sv, fw=fw, hosts=np.flatnonzero(lone), k=s, h=i[s], R=n["R"][s], m=h["lm"][i[s]], z=h["z"][i[s]], mj=np.zeros(len(s)), redj=np.zeros(len(s), bool), vd=h["vd"][i[s]], da=h["da"][i[s]])
D_PART = None
ZLIM = (.012, .175)                       # E's file holds these redshifts only
def farweight(z):
    """share of the 3000 to 8000 km/s windows, both sides, that E's file can hold for a host at z; returns full width over held width"""
    lo, hi = C*(z - ZLIM[0])/(1 + z), C*(ZLIM[1] - z)/(1 + z); w = np.clip(lo, 3000, 8000) - 3000 + np.clip(hi, 3000, 8000) - 3000; return 10000./np.maximum(w, 1.)
def speeds(s): return np.load(os.path.join(CACHE, "dv_%s.npz" % fsv(s["sv"])))["V"][s["k"]]
if __name__ == "__main__":
    P = Log("s3_counts")
    for nm in "BCA":
        for lim in ("p50", "p90", "p95"):
            for un in ((False, True) if nm != "C" else (False,)):
                for cp in (1.0, .5):
                    s = pick(nm, limit=lim, unm=un, comp=cp); P("%s limit %s, unmeasured checked %-5s, companions %.1f dex lighter: hosts %d, with pairs %d, pairs %d" % (nm, lim, un, cp, len(s["hosts"]), len(np.unique(s["h"])), len(s["R"])))
        s = pick(nm); hu = np.unique(s["h"]); hh = raw(s["sv"])[0]; e = np.r_[10.3, 10.6, 10.9, 11.1, 11.3, 11.5, 11.8]; P(nm, "main: hosts with pairs by mass", np.histogram(hh["lm"][hu], e)[0], "pairs", np.histogram(s["m"], e)[0], "median z", " ".join("%.3f" % np.median(hh["z"][hu][(hh["lm"][hu] >= a) & (hh["lm"][hu] < b)]) if ((hh["lm"][hu] >= a) & (hh["lm"][hu] < b)).any() else "-" for a, b in zip(e[:-1], e[1:])))
