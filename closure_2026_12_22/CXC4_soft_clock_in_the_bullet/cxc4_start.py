"""CXC4, amendment A6: how fast must the two halves start? And the stiffest settings at wide passes. No vote.
  python3 -W ignore -B cxc4_start.py pairs | run NPROC | stop | read
pairs: how fast pairs of clusters approach each other in the simulated sky on disk (UniverseMachine DR1 on Bolshoi-Planck, redshift 0.19).
run: theta 0.5, 8 per Mpc at 450 and 600 kpc, 10 per Mpc at 600 kpc, 2,700 km/s, from above and from the side.
stop: 8 per Mpc, 300 kpc off, started at given speeds.
read: the start speed of every reading of the night, what a fall gives at most in form B, and what is missing.
Collision, search, views and misfit are cxc4_wide.py's and cxc4.py's, unchanged. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, glob, math
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
END = "CXC4 A6; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
SPREAD, FAR = 1., 10.                      # 1,000 km/s; 10 Mpc
REPO = os.path.dirname(os.path.dirname(HERE)); BIG = REPO + "/_external_data/cxc4"; LG = []


def out(x=""):
    print(x, flush=True); LG.append(x)


def save(n):
    out(END); open(HERE + "/" + n, "w").write("\n".join(LG) + "\n")


def spec():
    b0 = dict(kind="soft", m=.015, dx=1., fgas=.17, ml=1., vote=False, th=.5, v=2700)
    return {"soft_mu%g_%s_b%d_v2700_%s" % (mu, f, 1000 * b, w): dict(b0, mu=mu, foot=f, b=b, view=w)
            for mu, bs, ws in ((8., (.6, .45), ("above", "side")), (10., (.6,), ("above",))) for b in bs for w in ws for f in ("canonical", "alt")}


def fall(M, Mb, a0, d):
    """relative speed (1000 km/s) at distance d after a fall from rest at FAR. All matter pulls as Newton has it; the law's extra pull of the ordinary matter, taken as one point, comes on top: an upper bound. Masses 1e14, Mpc"""
    G = .430091; r = np.geomspace(d, FAR, 4001); gn = G * Mb / r ** 2; ex = np.sqrt(gn ** 2 / 4 + gn * a0) - gn / 2      # all in 1e14 Msun, Mpc, 1000 km/s; a0 2.888 and 3.491
    return math.sqrt(2 * G * M * (1 / d - 1 / FAR) + 2 * np.trapz(ex, r))


def go(a):
    import cxc4_wide as V
    V.Q.BIG = V.W; return V.go(a)


def pairs():
    from scipy.spatial import cKDTree
    DT = np.dtype([('id', 'i8'), ('descid', 'i8'), ('upid', 'i8'), ('flags', 'i4'), ('updist', 'f4'), ('pos', 'f4', 6), ('vmp', 'f4'), ('lvmp', 'f4'), ('mp', 'f4'), ('m', 'f4'), ('rest', 'f4', 14)])
    d = np.memmap(REPO + "/_external_data/universemachine_dr1_bolshoip/sfr_catalog_0.842842.bin", DT, "r"); g = []
    for i in range(0, len(d), 2000000):
        x = d[i:i + 2000000]; g.append(np.array(x[(x["m"] > 2e13) & (x["upid"] == -1)]))
    g = np.concatenate(g); a, h, L = .842842, .6777, 250.; H = 100 * h * math.sqrt(.3089 / a ** 3 + .6911)
    P, V, M = g["pos"][:, :3].astype(float), g["pos"][:, 3:].astype(float), g["m"].astype(float)
    pr = cKDTree(P % L, boxsize=L).query_pairs(12 / a * h, output_type="ndarray"); D = P[pr[:, 1]] - P[pr[:, 0]]; D -= L * np.round(D / L); D *= a / h
    r = np.sqrt((D ** 2).sum(1)); v = ((V[pr[:, 1]] - V[pr[:, 0]]) * D).sum(1) / r; M1, M2 = np.maximum(M[pr[:, 0]], M[pr[:, 1]]), np.minimum(M[pr[:, 0]], M[pr[:, 1]])
    out("pairs of clusters in the simulated sky, heavier one above 1e14, lighter one above 2e13 Msun")
    for lo, hi in ((1.5, 2.5), (2.5, 4.), (4., 6.), (8., 12.)):
        k = (M1 > 1e14) & (M2 > 2e13) & (r > lo) & (r < hi); u = -(v + H * r)[k]
        out("  %4.1f to %4.1f Mpc apart: %3d pairs, approach %+5.0f km/s on average, scatter %3.0f, fastest %4.0f" % (lo, hi, k.sum(), u.mean(), u.std(), u.max()))
    save("cxc4_start_pairs.out")


def stop(V, Q):
    os.nice(3); s = dict(kind="soft", m=.015, dx=1., fgas=.17, ml=1., vote=False, th=.5, v=2700, mu=8., foot="canonical", b=.3)
    out("theta 0.5, 8 per Mpc, canonical, 300 kpc off; the galaxies must get 721 kpc apart")
    for v0 in (3.13, 4.):
        (a, b), R = Q.pair(s); M = sum(x["Mc"] + x["Mg"] for x in (a, b)); r = V.one0(s, v0 / math.sqrt(2 * Q.G * M / math.hypot(2., .3)))
        out("  started 2 Mpc apart at %4.0f km/s: " % (1000 * v0) + ("721 kpc apart at %.0f km/s" % (1000 * r["v"]) if r["S"] else "they stop %.0f kpc apart and fall back" % (1000 * r["top"])) + ", closest passage %.0f kpc at %.0f km/s" % (1000 * r["near"], 1000 * r["vp"]))
    save("cxc4_start_stop.out")


def read(V, Q):
    R, C = [], {}
    for q in glob.glob(BIG + "/cases/*.json") + glob.glob(BIG + "/wide/cases/*.json"):
        o = json.load(open(q)); s = o["set"]
        if s["dx"] != 1 or s["m"] != .015 and s["kind"] != "twin" or s["fgas"] != .17 or s["ml"] != 1: continue
        k = (s["kind"], s.get("mu"), s.get("th"), s.get("foot"), s.get("R"))
        if k not in C:
            (a, b), _ = Q.pair(s); C[k] = sum(x["Mc"] + x["Mg"] for x in (a, b)), sum(x["Mg"] for x in (a, b))
        for r in o["reads"]:
            z = r["score"]["main"]
            if z: M, Mb = C[k]; d = math.hypot(2., s["b"]); R.append((k, s.get("view", "above"), 1000 * s["b"], r["near"], r["vf"] * math.sqrt(2 * Q.G * M / d), M, Mb, d, z["c"], z["word"], r["v"], "first program"))
    for fn in ("runs.jsonl", "runs_side.jsonl"):
        f = os.path.dirname(HERE) + "/CXC4B_blind_soft_clock/" + fn
        for r in ([json.loads(l) for l in open(f)] if os.path.exists(f) else []):
            if not r.get("scene") or not r["counts"] or (r["gas"], r["lens"], r["res"], r["dx"], r["mg"]) != (.17, 1., 1., .032, 1.5): continue
            m = r["read"]["map50"]; k = ("soft", float(r["mu"]), r["th"], r["ft"], None) if r["mode"] == "soft" else ("local", None, None, None, {8.77: .35, 6.09: .5}.get(r["mu"]))
            if m["word"] in ("SHUT", "CANNOT TELL", "WINDOW") and k in C: R.append((k, "side" if r.get("side") else "above", r["b"], 1000 * r["smin"], r["v0"] / 1000, *C[k], math.hypot(2., r["b"] / 1000), m["chi2"], m["word"], r["speed"], "blind program"))
    rows = []
    for k, w, b, near, v0, M, Mb, d, c, wd, v, who in R:
        u = max(fall(M, 2 * Mb, x, d) for x in ([Q.A0[k[3]]] if k[3] else Q.A0.values())); m = math.sqrt(max(v0 ** 2 - u ** 2, 0))
        rows.append(dict(kind=k[0], mu=k[1], th=k[2], foot=k[3], R=k[4], view=w, b=b, near=near, v0=1000 * v0, fall=1000 * u, missing=1000 * m, c=c, word=wd, v=v, who=who, with_start=c + (m / SPREAD) ** 2))
    json.dump(rows, open(HERE + "/cxc4_start.json", "w"), indent=0)
    out("start speeds when the halves are 2 Mpc apart. fall: the most that a fall from rest at %g Mpc gives (Newton for all matter, the law's extra pull for twice the gas). missing: the speed towards each other they must have had at %g Mpc already. With the start: misfit + (missing / %g km/s)^2, five numbers, SHUT from 37.1 (5 errors)" % (FAR, FAR, 1000 * SPREAD))
    key = lambda z: (z["kind"], z["foot"] or "", z["th"] or 0, z["mu"] or 0, z["R"] or 0)
    t = lambda z: "misfit %5.1f %s | started at %4.0f, fall %4.0f, missing %4.0f km/s | with the start %5.1f | %s, %3.0f kpc off, passes at %3.0f, %4.0f km/s, %s" % (z["c"], z["word"].ljust(11), z["v0"], z["fall"], z["missing"], z["with_start"], z["view"], z["b"], z["near"], z["v"], z["who"])
    for k in sorted({key(z) for z in rows}):
        g = [z for z in rows if key(z) == k]; u = [z for z in g if z["b"] <= 300]
        lab = "soft clock, %s, theta %g, %g per Mpc" % (k[1], k[2], k[3]) if k[0] == "soft" else "form B's own clock, %g Mpc" % k[4] if k[0] == "local" else "crossing streams (the control), %g Mpc" % k[4]
        out(lab + ", %d readings" % len(g))
        out("   slowest start:    " + t(min(g, key=lambda z: z["v0"])))
        out("   least misfit:     " + t(min(g, key=lambda z: z["c"])))
        out("   least with start: " + t(min(g, key=lambda z: z["with_start"])))
        if u and len(u) < len(g): out("   the same up to 300 kpc off: " + t(min(u, key=lambda z: z["with_start"])))
    save("cxc4_start.out")


if __name__ == "__main__":
    A = sys.argv[1:]
    if A[0] == "pairs": pairs(); sys.exit()
    import cxc4_wide as V
    Q = V.Q
    if A[0] == "run":
        Q.BIG = V.W; have = Q.load(); todo = [(k, s) for k, s in spec().items() if k not in have]
        from multiprocessing import Pool
        with Pool(int(A[1]), maxtasksperchild=1) as p:
            for i, x in enumerate(p.imap_unordered(go, todo, chunksize=1)): print("%d/%d %s" % (i + 1, len(todo), x), flush=True)
    if A[0] == "stop": stop(V, Q)
    if A[0] == "read": read(V, Q)
