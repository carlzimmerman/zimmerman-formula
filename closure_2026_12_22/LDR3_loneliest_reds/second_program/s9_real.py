"""Step 9: the real speeds. One row = one choice, put to the real samples and to the simulated ones alike.
usage: s9_real.py row nboot [samples, default BCA]"""
from real import *
from prof import fitbreak, WIDE
from numpy.random import default_rng as RNG
# what each row changes: rr ring limits; pw each pair once; pr profile; ex cut on hosts; v window; pc cut on pairs (function of the sample)
ROWS = dict(main={}, paironce=dict(pw=True), r30_200=dict(rr=(30., 200.)), r75_300=dict(rr=(75., 300.)), gas0=dict(gas=0.), iso07=dict(iso=.7),
            onepower=dict(prof="onepower"), bymass=dict(prof="bymass"), noerr=dict(e2=0.), p95=dict(limit="p95"), p50=dict(limit="p50"), unmeas=dict(unm=True), zlow=dict(half="low"), zhigh=dict(half="high"),
            betaplus=dict(beta=.25), betaminus=dict(beta=-.25), W21=dict(one=2.1), Wdesi=dict(tag="desi"), Wt2=dict(tag="t2"), v1000=dict(vmax=1000.), wide55=dict(sep=60.), pure95=dict(pure=.95), pure99=dict(pure=.99), pureloose=dict(pure=.3),
            redcomp=dict(comp_red=True), bluecomp=dict(comp_red=False), catlabel=dict(catlabel=True), clight=dict(dm=(-9., -1.6)), cheavy=dict(dm=(-1.6, 0.)), likeC=dict(likeC=True), likeC07=dict(likeC=True, iso=.7), no103=dict(mmin=10.6), err10=dict(e2=100.), err35=dict(e2=1225.), hostsA=dict(part="A"), hostsB=dict(part="B"), gas45=dict(gas=.45))
MEDZ = {}


def sample_row(nm, ft, o):
    import sample
    sample.D_PART = o.get("part")
    if nm in "DE":
        o = {k: v for k, v in o.items() if k not in ("dm", "likeC", "unm", "pure")}
    kw = {k: o[k] for k in ("rr", "iso", "limit", "unm", "catlabel") if k in o}
    if nm == "C":
        kw.pop("unm", None)
    if "half" in o:                                   # nearer or farther half at the same star mass: z against a running median in mass
        h0 = raw("sdss" if nm == "C" else "desi")[0]
        x = pick(nm, limit="p90")
        hu = np.unique(x["h"])
        c = np.polyfit(h0["lm"][hu] - 11, h0["z"][hu], 2)
        kw["extra"] = (lambda h: h["z"] < np.polyval(c, h["lm"] - 11)) if o["half"] == "low" else (lambda h: h["z"] >= np.polyval(c, h["lm"] - 11))
    if "pure" in o and nm == "C":
        kw["extra"] = (lambda h: h["pr"] > o["pure"])
    pr = o.get("prof", "break")
    s = ready(nm, ft, prof="bymass" if pr == "bymass" else "one" if pr == "onepower" else "break", tag=o.get("tag", "main"), gas=o.get("gas", .9), one=o.get("one"), beta=o.get("beta", 0.), **kw)
    x = speeds(s)
    k = np.ones(len(x), bool)
    if "sep" in o:
        k &= np.degrees(s["R"]/1e3/s["da"])*3600 > o["sep"]
    if "comp_red" in o:
        k &= s["redj"] == o["comp_red"]
    if "vmax" in o:
        k &= np.abs(x) < o["vmax"]
    if "mmin" in o:
        k &= s["m"] >= o["mmin"]
    if "dm" in o:
        k &= (s["mj"] - s["m"] > o["dm"][0]) & (s["mj"] - s["m"] <= o["dm"][1])
    if "likeC" in o:                                  # DESI samples seen as shallow as SDSS: hosts and companions above SDSS's limit
        qd = np.load(os.path.join(CACHE, "depth.npz"))
        k &= (s["m"] > 10.6) & (np.interp(s["z"], qd["zc"], qd["sdss"][:, 1] + .08) < s["m"] - o.get("iso", 1.)) & (s["mj"] > np.interp(s["z"], qd["zc"], qd["sdss"][:, 0] + .08))
    for q in ("R", "m", "z", "H", "TT", "h", "c", "mj"):
        s[q] = s[q][k]
    s["hid"] = tie(s["h"])
    if "e2" in o:
        s["e2"] = o["e2"]
    return s, x[k]


def real(nm, ft, o, nb, seed=1, full=True):
    s, x = sample_row(nm, ft, o)
    n = s["hid"].max() + 1
    cnt = np.bincount(s["hid"]).astype(float)
    pw = cnt[s["hid"]] if o.get("pw") else None
    kw = dict(pw=pw, vmax=o.get("vmax", V))
    r = run(s, x, full=True, **kw)
    rng = RNG([seed, ord(nm)])
    bt = np.array([run(s, x, mult=np.bincount(rng.integers(0, n, n), minlength=n).astype(float), start=r["p"], **kw) for _ in range(nb)]) if nb else np.zeros((2, 2))
    t = []
    if full:
        for lo, hi in ((10.3, 10.6), (10.6, 10.9), (10.9, 11.1), (11.1, 11.3), (11.3, 11.5), (11.5, 11.8)):
            k = (s["m"] >= lo) & (s["m"] < hi)
            if k.sum() > 25:
                hid = tie(s["hid"][k])
                a = (x[k], s["m"][k], s["H"][k], hid, s["TT"][k], cells(s["R"][k], s["m"][k], (0., 1.)) - 4, s["e2"])
                kk = dict(pw=None if pw is None else pw[k], line=False, nc=8, vmax=kw["vmax"])
                y = fit(*a, **kk)[0]
                m = hid.max() + 1
                e = np.std([fit(*a, mult=np.bincount(rng.integers(0, m, m), minlength=m).astype(float), start=(y,), **kk)[0] for _ in range(min(nb, 40))]) if nb else 0
                yy = fit(*a, full=True, **kk)
                t.append((lo, np.exp(y), np.exp(y)*e, yy["sig"], int(m), int(k.sum())))
    return dict(p=r["p"], bt=bt, f=r["f"], sig=r["sig"], n=n, np=len(x), bins=np.array(t))


def sim(nm, ft, o, var):
    """the simulated line under the same row"""
    if "iso" in o:
        var = dict(n0="iso7", n1="iso7n1")[var]
    fn = os.path.join(CACHE, "sim_%s%s.npz" % (nm if nm in "DE" else "", var))
    if not os.path.exists(fn):
        return np.array([np.nan, np.nan])
    S = np.load(fn)
    p = S["pairs_" + nm]
    e, rat = S["e_" + nm], S["rat_" + nm]
    wt = lambda m: rat[np.clip(np.digitize(m, e) - 1, 0, len(rat) - 1)]
    vm = o.get("vmax", 2000.)
    near = np.abs(p[:, 2]) < 2000
    far = (np.abs(p[:, 2]) > 3000) & (np.abs(p[:, 2]) < 8000)
    w = wt(p[:, 3])
    a = np.histogram(p[near, 1], WIDE, weights=w[near])[0] - .4*np.histogram(p[far, 1], WIDE, weights=w[far])[0]
    er = np.sqrt(np.histogram(p[near, 1], WIDE, weights=w[near]**2)[0] + .16*np.histogram(p[far, 1], WIDE, weights=w[far]**2)[0])
    q = fitbreak(a, np.hypot(er, .03*a))[0]
    if o.get("prof") == "onepower":
        y = a[:10]
        b = powfit(y, np.hypot(er, .03*a)[:10], WIDE[:11])[0]
        q = (b + 1,)
    lo, hi = o.get("rr", (30., 300.))
    k = (np.abs(p[:, 2]) < vm) & (p[:, 1] >= lo) & (p[:, 1] < hi)
    if "sep" in o:
        k &= np.degrees(p[:, 1]/1e3/dang(p[:, 5]))*3600 > o["sep"]
    if "mmin" in o:
        k &= p[:, 3] >= o["mmin"]
    if "half" in o:
        c = np.polyfit(p[:, 3] - 11, p[:, 5], 2)
        d = p[:, 5] < np.polyval(c, p[:, 3] - 11)
        k &= d if o["half"] == "low" else ~d
    if "dm" in o:
        k &= (p[:, 4] - p[:, 3] > o["dm"][0]) & (p[:, 4] - p[:, 3] <= o["dm"][1])
    p = p[k]
    m = p[:, 3]
    hid = tie(p[:, 0].astype(int))
    H = held("B", None, m, ft, o.get("tag", "main"), o.get("gas", .9), one=o.get("one"), iso=o.get("iso", 1.))
    TT = rows(table(q, A0[ft], o.get("beta", 0.)), p[:, 1])
    ww = wt(m)*(np.bincount(hid)[hid] if o.get("pw") else 1.)
    return fit(p[:, 2], m, H, hid, TT, cells(p[:, 1], m, CUT[nm]), pw=ww, vmax=vm)


if __name__ == "__main__":
    row, nb = sys.argv[1], int(sys.argv[2])
    names = sys.argv[3] if len(sys.argv) > 3 else "BCA"
    TAG = "drift%s%s" % (DR, "w" if os.environ.get("LDR3_WAGAIN") else "") if DR else row     # star masses raised with redshift: rows of their own
    P = Log("s9_%s_%s" % (TAG, names))
    o = ROWS[row]
    out = {}
    for ft in FEET:
        for nm in names:
            r = real(nm, ft, o, nb, full=row in ("main", "zlow", "zhigh", "paironce", "iso07", "likeC", "likeC07", "no103", "hostsA", "hostsB"))
            e = r["bt"].std(0)
            P("%-9s %s %-9s: level %.3f (a %+.3f +- %.3f), slope b %+.3f +- %.3f; companions' speed %.0f km/s; %d hosts, %d pairs; floor" % (row, nm, ft, np.exp(r["p"][0]), r["p"][0], e[0], r["p"][1], e[1], r["sig"], r["n"], r["np"]), np.round(r["f"].reshape(3, 4), 2).tolist())
            if len(r["bins"]):
                P("      need/held by star mass:", "; ".join("%.1f: %.2f +- %.2f (%.0f km/s, %d hosts, %d pairs)" % tuple(b) for b in r["bins"]))
                out["%s_%s_bins" % (nm, ft)] = r["bins"]
            for k in ("p", "bt"):
                out["%s_%s_%s" % (nm, ft, k)] = r[k]
            if nm in "BCDE" and "likeC" not in o:
                for var in ("n0", "n1", "n2"):
                    if "iso" in o and var == "n2":
                        continue
                    q = sim(nm, ft, o, var)
                    out["%s_%s_%s" % (nm, ft, var)] = q
                    P("      simulated %s: level %.3f, slope %+.3f" % (var, np.exp(q[0]), q[1]))
    np.savez(os.path.join(CACHE, "row_%s_%s.npz" % (TAG, names)), **out)
