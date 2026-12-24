"""OBY1, question 1 (FROZEN_CRITERIA.md section 2): do the satellites hold if their charge meets only the host's loose charge? SDR1's program, orbits and law, read only; FWT1's body.
  python3 -B oby1_hold.py run <set,set> [workers] [foot,foot] -> oby1_runs_<foot>_<set>.jsonl      python3 -B oby1_hold.py grade -> oby1_hold.out / .json
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, json, time, math; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); SDR = os.path.join(HERE, "..", "SDR1_satellites_under_the_drag"); sys.path.insert(0, SDR)
import tempfile; os.environ["SDR1_BIN"] = os.path.join(tempfile.gettempdir(), "oby1_sim")
import numpy as np, sdr1_orbits as o, sdr1_body as b
from concurrent.futures import ProcessPoolExecutor, as_completed
FT = ("canonical", "alt"); BODY, GIFT = b.body, b.gift; NOW = 13.8; RUNS = os.path.join(HERE, "..", "..", "_external_data", "jly1", "clock", "%s_%d.npz")
SETS = dict(main={}, all_loose=dict(host="all"), none_loose=dict(host="none"), a_gift=dict(gift=1), b_wide=dict(h=10.), c_heavy=dict(Mb=8e10), d_seed=dict(seed=2), e_twice=dict(times=2.), f_slow15=dict(slow=15.), g_largest=dict(how="max"), h_eight=dict(T=8., N=1000), i_whole=dict(K=5e4, q=.0015), j_whole_gift=dict(K=5e4, q=.0015, gift=1), k_whole_all=dict(K=5e4, q=.0015, host="all"), l_none_gift=dict(host="none", gift=1), m_none_seed=dict(host="none", seed=2))
NAME = dict(a_gift="(a) the measured weight as a gift", b_wide="(b) charge out to 10 half-light radii", c_heavy="(c) Galaxy of 8e10 Msun", d_seed="(d) another seed", e_twice="(e) twice the loose charge", f_slow15="(f) loose: faster than 15 km/s", g_largest="(g) the largest of the four runs", h_eight="(h) inside for 8 billion years")
E_ = np.geomspace(5, 600, 25); VOL = 4 * math.pi / 3 * np.diff(E_ ** 3); MID = np.sqrt(E_[1:] * E_[:-1]); TT = np.arange(.25, NOW + .01, .25)
def loose(f, slow=30., how="mean", _c={}):
    """density of the host's loose charge, Msun/kpc^3, by time (Gyr) and radius, from JLY1's stored runs of GWP14's program"""
    if (f, slow, how) in _c: return _c[f, slow, how]
    A = []
    for k in range(4):
        d = np.load(RUNS % (f, k)); t, R, m = d["t"], d["R"], d["m"]; sp = np.hypot(d["v"], d["vt"]); h = np.array([np.histogram(R[i][sp[i] > slow], E_, weights=m[sp[i] > slow])[0] / VOL for i in range(len(t))]); A.append(np.array([np.interp(TT, t, h[:, j]) for j in range(len(VOL))]).T)
    _c[f, slow, how] = np.max(A, 0) if how == "max" else np.mean(A, 0); return _c[f, slow, how]
def dens(A, r, age):
    """at radius r, age billion years ago"""
    x = np.interp(np.log(r), np.log(MID), np.arange(len(MID))); y = np.interp(NOW - age, TT, np.arange(len(TT))); i, j = np.minimum(x.astype(int), len(MID) - 2), np.minimum(y.astype(int), len(TT) - 2); u, v = x - i, y - j
    return np.where(r > E_[-1], 0, (1 - v) * ((1 - u) * A[j, i] + u * A[j, i + 1]) + v * ((1 - u) * A[j + 1, i] + u * A[j + 1, i + 1]))
def path(z, H, rho, T=None):
    """SDR1's latest arrival with the drag of the loose charge only; T: on the orbit without drag for so long. A satellite that never was outside is run for its whole 10 billion years"""
    W = lambda P: 500. * o.CM * 200 * o.TZ(rho(np.linalg.norm(P[:, 1:4], axis=1), P[:, 0] * o.TU), P[:, 0]); B = []
    if T: P = o.follow(z["X"], z["V"], H, 0., T=T); B = [(W(P), 0., P, "eight")]
    else:
        for k in (0., 75.):
            P = o.arrival(o.follow(z["X"], z["V"], H, k), H)
            if isinstance(P, str): return None
            if P is not None: B.append((W(P), k, P, "dragged" if k else "free"))
        if not B: P = o.follow(z["X"], z["V"], H, 0.); B = [(W(P), 0., P, "never outside")]
    m, k, P, kind = min(B, key=lambda q: q[0]); P = P[::-1]; x, v = P[:, 1:4], P[:, 4:7]; r = np.linalg.norm(x, axis=1); d = rho(r, P[:, 0] * o.TU)
    return np.c_[P[0, 0] - P[:, 0], d, v, -.5 * k * o.CM * 200 * d[:, None] * v, np.interp(r, H.r, H.gc)[:, None] * x / r[:, None]], m, P[0, 0] * o.TU, kind, float(r.min())
def one(a):
    f, s, i = a; z = o.satellites()[i]; k = SETS[s]; H = o.Host(f, k.get("Mb", 6.6e10)); t0 = time.time(); w = k.get("host", "loose")
    if w == "loose": A = loose(f, k.get("slow", 30.), k.get("how", "mean")) * k.get("times", 1.); rho = lambda r, age: dens(A, r, age); H.rho = np.mean([rho(H.r, q) for q in np.arange(0, 6.01, .25)], 0)
    elif w == "all": r0, d0 = H.r, H.rho.copy(); rho = lambda r, age: np.interp(r, r0, d0, right=0.)
    else: rho = lambda r, age: 0. * r; H.rho = 0. * H.rho
    q = path(z, H, rho, k.get("T"))
    if q is None: return a, dict(name=z["name"], kind="not touched", broken=False)
    tab, m, T, kind, near = q
    if k.get("gift"): b.gift, b.body = GIFT, BODY
    else: b.gift = lambda *x: o.A0[f]; b.body = lambda Ms, a_, a0s, h, X=12.5: BODY(Ms, a_, a0s, k.get("h", 3.), X)
    r = b.run(z["Ms"], z["Rh"], z["sig"], tab, f, N=k.get("N", 2000), seed=k.get("seed", 1), K=k.get("K", 500.), q=k.get("q", .15)); r.update(name=z["name"], kind=kind, met=m, gyr=T, near=near, broken=bool(b.broken(r, r["start"])), sec=time.time() - t0)
    return a, {x: float("%.5g" % y) if isinstance(y, float) else y for x, y in r.items()}
def pth(f, s): return os.path.join(HERE, "oby1_runs_%s_%s.jsonl" % (f, s))
def load(f, s): return {json.loads(l)["name"]: json.loads(l) for l in open(pth(f, s))} if os.path.exists(pth(f, s)) else {}
def word(q, n, early=None):
    c = sum(x["broken"] for x in q.values())
    if c >= 5 and c >= n / 4: return "BREAK"
    return "STRAIN" if c >= 2 or (early is not None and sum(x["broken"] for x in early.values()) >= n / 2) else "ALLOW"
def tide(z, f):
    """on paper: radius where the satellite's own pull at rest equals the Galaxy's tide at the nearest point of its orbit without drag"""
    H = o.Host(f); r, Mc, g, *_ = BODY(z["Ms"], z["Rh"], o.A0[f], 300.); P = o.follow(z["X"], z["V"], H, 0.); p = np.linalg.norm(P[:, 1:4], axis=1).min(); M = H.g * H.r ** 2 / o.G; sl = np.interp(p, H.r, np.gradient(np.log(M), np.log(H.r))); t = (3 - sl) * np.interp(p, H.r, H.g) / p; return p, float(np.interp(0, np.log(t * r / g), r))
if __name__ == "__main__":
    Z = o.satellites(); names = [z["name"] for z in Z]
    if sys.argv[1] == "run":
        if not os.path.exists(b.BIN): b.build()
        J = [(f, s, i) for s in sys.argv[2].split(",") for f in (sys.argv[4].split(",") if len(sys.argv) > 4 else FT) for i, n in enumerate(names) if n not in load(f, s)]; t = time.time()
        with ProcessPoolExecutor(int(sys.argv[3]) if len(sys.argv) > 3 else 6) as ex:
            for g in as_completed([ex.submit(one, j) for j in J]):
                (f, s, i), r = g.result()
                with open(pth(f, s), "a") as w: w.write(json.dumps(r) + "\n")
        print("done %d runs in %.0f s" % (len(J), time.time() - t)); sys.exit()
    L, OUT = [], {}
    def P(s=""): print(s, flush=True); L.append(s)
    P("OBY1, question 1: the satellites' charge meets the host's loose charge only")
    for f in FT:
        A = loose(f); late = TT > NOW - 6; P("\n  %s: loose charge of the host over the last 6 billion years, Msun/kpc^3: %s" % (f, ", ".join("%.0f kpc %.1e" % (MID[j], A[late].mean(0)[j]) for j in range(4, 22, 3))))
        c, n_, m, h = load(f, "all_loose"), load(f, "none_loose"), load(f, "main"), load(f, "h_eight"); old = json.load(open(os.path.join(HERE, "..", "FWT1_threshold_weighs_faint_satellites", "fwt1_hold.json")))[f]["broken"]; nc = sum(x["broken"] for x in c.values()); n0 = sum(x["broken"] for x in n_.values()); ok = len(c) == len(Z) == len(n_) and abs(nc - old) <= 2 and word(c, len(Z)) != "ALLOW" and n0 == 0
        P("    %s  known answers: all of the host's charge met, broken %d (FWT1: %d), %s; none of it loose, broken %d" % ("PASS" if ok else "FAIL", nc, old, word(c, len(Z)), n0)); done = len(m) == len(Z) == len(h); v = word(m, len(Z), h); fr = []
        P("    broken %d of %d: %s; %s" % (sum(x["broken"] for x in m.values()), len(m), v, ", ".join(n for n in names if m.get(n, {}).get("broken")) or "none"))
        for s, nm in NAME.items():
            q = load(f, s)
            if len(q) < len(Z): P("    row %-40s %d of %d run" % (nm, len(q), len(Z))); done = False; continue
            w = word(q, len(Z)); t = s != "h_eight" and w != ("ALLOW" if v == "STRAIN" and sum(x["broken"] for x in m.values()) < 2 else v); fr += [nm] * t; P("    row %-40s broken %2d: %s%s; %s" % (nm, sum(x["broken"] for x in q.values()), w, "  <- TURNS" if t else "", ", ".join(n for n in names if q[n]["broken"]) or "none"))
        for s, nm in (("i_whole", "rule 4 here too: the body takes each knock as a whole (a hundred times as many touches, a hundredth of the kick)"), ("j_whole_gift", "the same with the measured weight"), ("k_whole_all", "the same, but two bodies do touch (rule 3 off)")):
            q = load(f, s)
            if q: P("    after the fact, no vote: %s: broken %d of %d run: %s; %s; own charge left, middle %.2f, lowest %.2f" % (nm, sum(x["broken"] for x in q.values()), len(q), word(q, len(Z)), ", ".join(n for n in names if q.get(n, {}).get("broken")) or "none", np.median([x["own"] for x in q.values() if "own" in x]), min(x["own"] for x in q.values() if "own" in x)))
        for z in Z:
            n = z["name"]; x = m.get(n, {}); y = h.get(n, {}); p, rt = tide(z, f)
            if "size" in x: P("      %-17s touches %.2f in %.1f Gyr (all charge: %.1f), size %.2f, spread %.2f of its start, own charge left %.2f%s | 8 Gyr: touches %.1f, size %.2f, spread %.2f, own %.2f%s | holds against the tide at %.0f kpc out to %.1f half-light radii" % (n, x["met"], x["gyr"], c.get(n, {}).get("met", float("nan")), x["size"], x["sig"] / x["start"], x["own"], " BROKEN" if x["broken"] else "", y.get("met", float("nan")), y.get("size", float("nan")), y.get("sig", float("nan")) / y.get("start", 1.), y.get("own", float("nan")), " BROKEN" if y.get("broken") else "", p, rt / z["Rh"]))
            else: P("      %-17s %s" % (n, x.get("kind", "not run")))
        P("  WORD Q1 %s: %s%s%s" % (f, v if ok else "NOT EVALUABLE", ", FRAGILE (%s)" % "; ".join(fr) if fr else "", "" if done else "  (ROWS MISSING)")); OUT[f] = dict(word=v if ok else "NOT EVALUABLE", broken=sum(x["broken"] for x in m.values()), fragile=fr)
    P("\nOBY1; information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled"); open(HERE + "/oby1_hold.out", "w").write("\n".join(L) + "\n"); json.dump(OUT, open(HERE + "/oby1_hold.json", "w"), indent=0)
