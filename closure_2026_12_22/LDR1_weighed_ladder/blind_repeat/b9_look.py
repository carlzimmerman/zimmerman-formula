"""Step 8 (after the main fit): survey area, and what the two lone rules and the two weightings do in the top bins"""
from b_fit import *
out = []
def P(s): print(s, flush=True); out.append(s)
c = read_desi(); ap = c["APP_MAG_R"]
for st in (.25, .5, 1.):
    s = np.sin(np.radians(c["DEC"])); ny = int(360 / st / np.pi); iy = ((s + 1) / 2 * ny).astype(int); ix = (c["RA"] / st).astype(int); cell = 41252.96 / (ny * 360 / st); u, k = np.unique(iy * 10000 + ix, return_counts=True); P(f"cells of {st} deg: filled {len(u)*cell:.0f} sq deg, median count {np.median(k)/cell:.0f} per sq deg, area by counts over the median {np.minimum(k/np.median(k),1).sum()*cell:.0f}")
P("counts per sq deg for 2814 sq deg: r < 16 %.1f, r < 17.6 %.1f, r < 19.5 %.0f" % tuple((ap < x).sum() / 2814 for x in (16, 17.6, 19.5)))
d = dict(np.load(os.path.join(CACHE, "b1.npz"))); mod = Model(A0["canonical"]); A = sample(d); M = sample(d, lone="lone_m")
for b in range(NB):
    a, m = A[b], M[b]; ha, na = np.unique(a["h"], return_counts=True); hm = np.unique(m["h"]); both = np.isin(ha, hm); strict = np.isin(a["h"], np.flatnonzero(d["lone_m"])); r = []
    for q in (strict, ~strict):
        if len(np.unique(a["h"][q])) < 25: r.append("too few"); continue
        x = fit(d["PD"][a["k"][q]], a["R"][q], a["lm"][q], np.unique(a["h"][q], return_inverse=True)[1], mod, full=True); e = np.std([y["lnN"] for y in boot(d["PD"][a["k"][q]], a["R"][q], a["lm"][q], np.unique(a["h"][q], return_inverse=True)[1], mod, 40, np.random.default_rng(1))]); r.append(f"N {np.exp(x['lnN']):.2f} +- {np.exp(x['lnN'])*e:.2f} ({x['nh']} hosts, {x['np']} pairs)")
    P(f"bin {b}: lone by magnitude {len(ha)} hosts with a pair, of them also lone by star mass {both.mean():.2f}; pairs per host mean {na.mean():.1f}, most {na.max()}, share of pairs in hosts with 8 or more {na[na>=8].sum()/na.sum():.2f} | magnitude-lone and star-mass-lone: {r[0]} | magnitude-lone only: {r[1]}")
open(os.path.join(CACHE, "b9_look.txt"), "w").write("\n".join(out) + "\n")
