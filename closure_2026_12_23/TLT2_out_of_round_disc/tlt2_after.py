"""TLT2, AFTER THE FACT (written after tlt2.out was read; NO VOTE): how well can the motions of AGC 114905 give its tilt?
The frozen error of 5 degrees came from the spread of the team's own fits (30 to 37). Here it is computed from the data's
beam, noise and speed curve (arXiv:2112.00017: beam 7.88 x 6.36 arcsec, noise 4.1e19 per cm2, five rings 6 arcsec apart;
speeds, errors and line widths read from the vector figure vcvdisp_fixed.pdf). Two readings of the noise per beam:
  NOISE  the data's own noise only: line width / (signal over noise)   (the most the data can do)
  TEAM   what the team's printed errors of the five speeds imply
  python3 -W ignore -B tlt2_after.py -> tlt2_after.out / .json
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math, sys, numpy as np, tlt2 as T
D = math.pi / 180; rng = np.random.default_rng(2112); LG = []; bad = 0
def P(s=""): print(s, flush=True); LG.append(s)
def ok(c, s):
    global bad; bad += not c; P(("PASS " if c else "FAIL ") + s)
X = lambda x: (x - 59.904) / 36.0261818; Y = lambda y: (y - 51.84) / 8.964          # the figure's own axes: kpc, km/s
R = np.array([X(x) for x in (99.388695, 178.394112, 257.363503, 336.332893, 415.33831)]); V = np.array([Y(y) for y in (125.61372, 192.30588, 252.176436, 248.447412, 253.3059)])
EV = np.array([(b - a) / 2 / 8.964 for a, b in ((95.13612, 161.46972), (155.55348, 220.99068), (217.216836, 289.825236), (205.420212, 287.889012), (207.5895, 300.8151))]); SG = np.array([Y(y) for y in (120.81798, 105.480576, 98.40798, 97.932888, 86.26176)])
RA = np.array([3., 9, 15, 21, 27]); AB = 1.1331 * 7.88 * 6.36; h = math.sqrt(AB); kpc = R[4] / 27
def beams(i0=32., rmax=30.):
    g = np.arange(-6, 7) * h; x, y = (a.ravel() for a in np.meshgrid(g, g)); r = np.hypot(x, y / math.cos(i0 * D)); k = r < rmax; return x[k], y[k]
x0, y0 = beams()
def hats(r): return np.array([np.interp(r, RA, np.eye(5)[k]) for k in range(5)]) * np.minimum(r / RA[0], 1)      # speed falls to 0 at the centre
def design(i, a):
    """the round ring model on the beams, one column per ring speed, times sin i"""
    c, s = math.cos(a * D), math.sin(a * D); x, y = x0 * c + y0 * s, (-x0 * s + y0 * c) / math.cos(i * D); r = np.hypot(x, y); return (hats(r) * x / np.maximum(r, 1e-9) * math.sin(i * D)).T
def truth(i, e, p):
    """speeds on the beams of a disc 1 : 1-e at tilt i, long axis p degrees from the node line; amplitude as observed (sin i V = sin 32 V_team)"""
    x, y = x0, y0 / math.cos(i * D); r, t = np.hypot(x, y), np.arctan2(y, x); u = 2 * (t - p * D); return math.sin(32 * D) * (V @ hats(r)) * (-e * np.sin(u) * np.sin(t) + (1 - e * np.cos(u)) * np.cos(t))
r0 = np.hypot(x0, y0 / math.cos(32 * D)); rk = r0 * kpc; NH = 3.2 * np.exp(-rk / 1.1) * (1 + rk / 16.5) ** 18 / 1.33 * 1.249e20 / math.cos(32 * D); SN = NH / 4.1e19; W = np.hypot(np.interp(r0, RA, SG), 3.4 / 2.355)
nb = 2 * math.pi * RA * 6 * math.cos(32 * D) / AB; NOI = dict(NOISE=W / SN, TEAM=np.interp(r0, RA, EV * math.sin(32 * D) * np.sqrt(nb / 2)))
IG = np.arange(4., 76, 2); AG = np.arange(-24., 25, 6)
def free(v, s, back=False):
    """tilt left free, axis and five speeds free: best tilt for each row of v"""
    best = np.full(len(v), 1e99); ib = np.zeros(len(v))
    for i in IG:
        for a in AG: A = design(i, a) / s[:, None]; Q, _ = np.linalg.qr(A); z = v / s; c = (z ** 2).sum(1) - ((z @ Q) ** 2).sum(1); k = c < best; best[k] = c[k]; ib[k] = i
    return ib
U = lambda i: -np.log(np.cos(np.asarray(i) * D))
P("speeds read off the figure (km/s): " + ", ".join("%.1f +- %.1f at %.1f kpc" % (a, b, c) for a, b, c in zip(V, EV, R)) + "; line widths " + ", ".join("%.1f" % s for s in SG)); ok(abs(V[2:].mean() - 22.5) < 1 and abs(R[1] - R[0] - 2.19) < .05, "the figure read back: flat part %.1f km/s (the text prints about 23 after a small correction), rings %.2f kpc apart (6 arcsec at 76 Mpc is 2.21)" % (V[2:].mean(), R[1] - R[0]))
P("%d independent beams inside the last ring; signal over noise %.0f to %.0f" % (len(x0), SN.min(), SN.max())); OUT = {}
for n, s in NOI.items():
    v = truth(32, 0, 0)
    if n == "NOISE": ok(abs(free(v[None], s)[0] - 32) <= 2 and abs(free(truth(16, 0, 0)[None], s)[0] - 16) <= 2, "round discs at 32 and 16 degrees without noise come back within one step of 2")
    J = [(design(33, 0) @ V - design(31, 0) @ V) / 2, (design(32, 1) @ V - design(32, -1) @ V) / 2] + list(design(32, 0).T); J = np.array(J) / s; F = np.linalg.inv(J @ J.T); si = math.sqrt(F[0, 0]); row = dict(noise=[float(s.min()), float(np.median(s)), float(s.max())], fisher=si, su=float(math.tan(32 * D) * si * D))
    for nm, (i, e, p) in dict(round32=(32, 0, 0), long15=(15, .125, 0), long19=(19, .105, 0)).items(): f = free(truth(i, e, p) + rng.normal(size=(400, len(s))) * s, s); row[nm] = [float(np.median(f)), float(np.percentile(f, 16)), float(np.percentile(f, 84)), float((f >= 30).mean())]
    OUT[n] = row; P("  %-5s error per beam %.1f to %.1f km/s (middle %.1f): the tilt from the motions is good to +- %.0f degrees at 32; fits of 400 mocks: round at 32 -> %.0f (%.0f to %.0f), %.0f per cent at 30 or more; out of round at 15 -> %.0f (%.0f to %.0f), %.0f per cent at 30 or more; out of round at 19 -> %.0f (%.0f to %.0f), %.0f per cent" % (n, row["noise"][0], row["noise"][2], row["noise"][1], si, *row["round32"][:3], 100 * row["round32"][3], *row["long15"][:3], 100 * row["long15"][3], *row["long19"][:3], 100 * row["long19"][3]))
# the lane's own likelihood with this error in place of 5 degrees; the third harmonic, -ln cos i, has a steady error
g0 = T.g
def post(src, su, **k):
    T.g = lambda x, m, s: g0(U(x), U(33.5), su) if m == 33.5 else g0(x, m, s)
    try: return T.post(src, n=1500000, keep=80000, **k)
    finally: T.g = g0
P("\nAGC 114905 with this error of the motions' tilt (after the fact, NO VOTE)")
for n, su in (("frozen 5 degrees, steady form", math.tan(33.5 * D) * 5 * D), ("NOISE", OUT["NOISE"]["su"]), ("TEAM", OUT["TEAM"]["su"])):
    for s in ("GAS", "STARS", "RONG", "KADO"): o = post(s, su); OUT[n + "|" + s] = o; P("  %-30s %-5s tilt %.1f (%.1f to %.1f) | " % (n, s, o["tilt"][2], o["tilt"][1], o["tilt"][3]) + " | ".join("%s chance %.2g, %.2f errors: %s" % (f, o[f]["p"], o[f]["z"], T.word(o[f]["z"])) for f in T.OFF) + " | 15 degrees or less %.2g, 10.4 or less %.2g" % (o["p15"], o["p104"]))
P("\n%s\nTLT2 after the fact; no vote; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled" % ("ALL PASS" if not bad else "%d FAIL" % bad)); open("tlt2_after.out", "w").write("\n".join(LG) + "\n"); json.dump(OUT, open("tlt2_after.json", "w"), indent=0); sys.exit(bad > 0)
