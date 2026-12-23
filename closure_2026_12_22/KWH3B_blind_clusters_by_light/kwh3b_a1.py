"""KWH3B, amendment A1 of KWH3 (after the fact, no vote): count 1, gas clusters read to 600 kpc only; count 2, lensing clusters with R2500, R1000, R500 added (Umetsu and others 2016).
  python3 -B kwh3b_a1.py -> kwh3b_a1.out, .json
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import re, sys; from kwh3b import *; import kwh3b as K
sys.path.insert(0, UP + "/OFC1_clock_in_clusters"); import ofc1_core as O
K.MU = MUA = (5., 6.3, 7., 8., 10.); SRC = os.path.dirname(UP) + "/_external_data/hl3/umetsu16/src/"; X = np.ascontiguousarray(O.X); IX = lambda q: int(np.argmin(abs(np.log(X / q)))); GSEED = 20261222; X2 = X[::2].copy(); IX2 = lambda q: int(np.argmin(abs(np.log(X2 / q)))); CC = None
def grid(extra=()):
    """the main program's radii, with this cluster's R500 on the grid too"""
    k = sorted({*KN, *extra}); K.RR = np.ascontiguousarray(np.concatenate([np.geomspace(a, b, max(1, int(round(math.log(b / a) / .02))) + 1)[:-1] for a, b in zip(k[:-1], k[1:])] + [[k[-1]]])); K.NR = len(K.RR); K.I30, K.I100 = K.at(30.), K.at(100.); K.EDG = np.unique(np.append(np.arange(K.at(150.), K.at(2000.) + 1, 2), K.at(2000.))).astype(np.int32)
def rows(p):
    o = {}
    for l in open(SRC + p):
        if not l.lstrip().startswith("~~"): continue
        c = l.split("&"); n = c[0].replace("~", "").strip().replace("Abell ", "A").replace("MACSJ", "MACS"); o[re.match(r"(A\d+|MACS\d{4}|MS\d{4}|RXJ\d{4})", n)[1]] = [[float(x) for x in re.findall(r"\d+\.?\d*", q)] for q in c[1:]]
    return o
def longer(n, low=1.):
    """the table's row with the new radii that lie at least 5 per cent beyond its last one"""
    r, lb, lt, eb, et = table()[n]; z = rows("table1.tex")[n][0][0]; M = rows("table3.tex")[n]; rho = 3 * (.07 ** 2 * (.3 * (1 + z) ** 3 + .7)) / (8 * math.pi * O.G); a = [r, lb, lt, eb, et]; ad = []
    for D_, (m, e) in zip((2500, 1000, 500), M[:3]):
        R = (3 * m * 1e14 / (4 * math.pi * D_ * rho)) ** (1 / 3)
        if R >= 1.05 * r[-1]: g = math.log10(low * O.G * m * 1e14 / R ** 2 / O.UNIT); ad.append([R, g + lb[-1] - lt[-1], g, .05, e / m / math.log(10)])
    return [np.concatenate(v) for v in zip(a, np.array(ad).T)], len(ad)
def lens(j):
    n, i, f, th, mu, low, link = j; (r, lb, lt, eb, et), k = longer(n, low); a0 = A0[f]; grid((r[-1],)); im = K.at(r[-1]); u, b = fields(r, lb, lt, a0); p, e, q = K.plant(b[0], u[0, im], im, mu, th); tp = np.log10(np.interp(np.log(r), np.log(K.RR), p) * a0); a = Acl(r, u, b, mu, th)[0]; z = np.random.default_rng([SEED, i]).standard_normal((2, ND, len(r)))
    if link: z[1][:, -k:] = z[1][:, -1:]; z[0][:, -k:] = z[0][:, -1:]            # the new masses come from one fit: one common draw
    s = Acl(r, *fields(r, lb + z[0] * eb, tp + z[1] * et, a0), mu, th); cl = Acl(r, np.ascontiguousarray(p[None]), b, mu, th)[0]
    return dict(kind="lens%g%d" % (low, link), name=n, foot=f, th=th, mu=mu, A=a[0], edge=a[1], found=a[2], D=a[3], E=a[4], off=s[:, 0].mean(), sd=s[:, 0].std(), pedge=e, pmass=q, ok=bool(abs(q - 1) < .01 and e >= 150), clean=cl[0], rm=r[-1])
def gasone(j):
    n, i, f, th, mu, out, far = j; global CC; CC = CC or O.load(); c = CC[n]; a0 = O.A0[f]; Rm = c["R500"] if out == "R500" else out; e = np.arange(IX2(150.), int(np.searchsorted(X2, c["R200"])), dtype=np.int32)
    def A(M, dr=(1., 1., 1.)): g = O.G * np.atleast_2d(M * dr[0]) / X ** 2; g[:, :O.I30] = g[:, O.I30][:, None]; b = np.atleast_2d(c["gas"] * dr[1] + c["star"] * dr[2]) * O.G / a0; b = np.broadcast_to(b, g.shape); return stat(X2, np.ascontiguousarray(g[:, ::2] / a0), np.ascontiguousarray(b[:, ::2]), mu, th, IX2(100.), IX2(Rm), far, e)
    K.RR, K.NR, K.I30 = X, len(X), O.I30; im = IX(Rm); b = (c["gas"] + c["star"]) * O.G / a0; p, ed, q = K.plant(b, O.G * c["M"][im] / X[im] ** 2 / a0, im, mu, th); M = p * a0 * X ** 2 / O.G; a = A(c["M"])[0]; s = [A(M, O.draws(c, np.random.default_rng([GSEED, i, k]), ND, mo))[:, 0] for k, mo in enumerate(("smooth", "common"))]
    return dict(kind="gas%s%d" % (out, far), name=n, foot=f, th=th, mu=mu, A=a[0], edge=a[1], found=a[2], D=a[3], E=a[4], off=max(x.mean() for x in s), sd=max(x.std() for x in s), pedge=ed, pmass=q, ok=bool(abs(q - 1) < .01 and 150 < ed < c["R200"]), clean=A(M)[0, 0], rm=Rm)
def go(j): return gasone(j[1:]) if j[0] == "g" else lens(j[1:])
if __name__ == "__main__":
    N = [(n, i) for i, n in enumerate(sorted(table())) if n not in MERG]; J = [("l", n, i, f, t, m, *w) for w in ((1., 0), (.8, 0), (1., 1)) for f in FT for t in TH for m in MUA for n, i in N] + [("g", n, i, f, t, m, *w) for w in (("R500", 0), (600, 0), (600, 1)) for f in FT for t in TH for m in MUA for i, n in enumerate(O.NAMES)]
    keep = os.path.join(os.environ.get("KWH3B_TMP", tempfile.gettempdir()), "kwh3b_a1_%s.json" % hashlib.sha256((repr(J) + tag).encode()).hexdigest()[:12])      # parts kept, so that printing can be repeated
    if os.path.exists(keep): Z = json.load(open(keep))
    else:
        with Pool(4) as p: Z = p.map(go, J, chunksize=6)
        json.dump(Z, open(keep, "w"), default=float)
    S = {}; [S.setdefault((z["kind"], z["foot"], z["th"], z["mu"]), []).append(z) for z in Z]; R = dict(clusters=Z); P("KWH3B, amendment A1 of KWH3: after the fact, no vote")
    w = [abs(count(S["gasR5000", f, t, m])["C"] - gas(f, t, m)[0]) for f in FT for t in TH for m in MUA]; ck(max(w) < .05, "gas clusters to R500 through this program: KWH1's C comes back, largest difference %.3f in %d" % (max(w), len(w)))
    q = [z["clean"] for z in Z if z["ok"]]; ck(max(q) < .05, "planted halos without errors: largest A %.4f in %d; not usable %d" % (max(q), len(q), len(Z) - len(q)))
    P("new radii: " + "; ".join("%s %s" % (n, ", ".join("%.0f" % x for x in longer(n)[0][0][-longer(n)[1]:])) for n, i in N))
    for f in FT:
        P("\n===== %s =====\ntheta, per Mpc | gas to R500: C, mean A less offset | count 1, gas to 600 kpc: C, less offset (edges beyond 600 compared at 600, as light: C) | lensing table alone: C | count 2: C, C at 0.3, mean A, offset, less offset, mean D, mean E, middle edge, usable | count 2 less gas" % f); old = json.load(open(H + "/kwh3b_run.json"))[f]["light"]; T = {}
        c2, c23, c8, cl = ({(f, t, m): count(S[k, f, t, m], e) for t in TH for m in MUA} for k, e in (("lens10", .2), ("lens10", .3), ("lens0.80", .2), ("lens11", .2)))
        for t in TH:
            for m in MUA: g = gas(f, t, m); a, b, x = count(S["gas6000", f, t, m]), count(S["gas6001", f, t, m]), c2[f, t, m]; T["%g|%g" % (m, t)] = dict(gas=g, count1=a, count1_likelight=b, count2=x, count2_C3=c23[f, t, m]["C"], count2_linked=cl[f, t, m], count2_low=c8[f, t, m]); P("  %3g %4g | %.2f, %.2f | %.2f, %.2f (%.2f) | %.2f | %.2f, %.2f, %.2f, %.2f, %.2f, %.2f, %.2f, %.0f kpc, %d of 16 | %+.2f" % (t, m, g[0], g[2], a["C"], a["diff"], b["C"], old["%g|%g" % (t, m)]["C"], x["C"], c23[f, t, m]["C"], x["A"], x["off"], x["diff"], x["D"], x["E"], x["edge"], x["nok"], x["diff"] - g[2]))
        W = {2: sumup(f, c2, 2)[0], 3: sumup(f, c2, 3)[0]}; RW = {"common error 0.3 in both": sumup(f, c23, 3, g3=True)[0], "new masses 20 per cent lower": sumup(f, c8, 3)[0], "no vote, not on the page: one common draw for the new radii": sumup(f, cl, 3)[0]}; W2 = {"common error 0.3": sumup(f, c23, 2, g3=True)[0], "new masses 20 per cent lower": sumup(f, c8, 2)[0]}
        line = lambda n, z: P("  %s: %.2f plain errors at theta %g, %g per Mpc (gas %.2f, lensing %.2f); %s" % (n, z["plain"], z["th"], z["mu"], z["gas"], z["lens"], word(z["plain"])))
        line("(ii) light alone, gas not counted", W[2]); line("(iii) both", W[3]); [line("row of (iii), " + n, z) for n, z in RW.items()]; [line("row of (ii), " + n, z) for n, z in W2.items()]; dd = {t: c2[f, t, 8.]["diff"] - gas(f, t, 8.)[2] for t in TH}; P("  count 2 less gas at 8 per Mpc: " + "; ".join("theta %g %+.3f, %s" % (t, v, "within 0.28" if abs(v) < .28 else "NOT within 0.28") for t, v in dd.items()))
        R[f] = dict(settings=T, sums=W, rows3=RW, rows2=W2, diff8=dd)
    P("ALL PASS" if not BAD and not K.BAD else "FAIL"); P(END.replace("KWH3B;", "KWH3B amendment A1;")); open(H + "/kwh3b_a1.out", "w").write("\n".join(L) + "\n"); json.dump(R, open(H + "/kwh3b_a1.json", "w"), indent=0, default=float); sys.exit(K.BAD > 0)
