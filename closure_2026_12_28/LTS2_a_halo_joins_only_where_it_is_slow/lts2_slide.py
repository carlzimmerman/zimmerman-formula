"""LTS2, beside the page: which force takes the halo off the stars? S1's set-up again (set P, 3e10, round orbit, own halo, LTS1's law), with the pulls on the inner halo less those on the stars written down every 0.01 billion years.
python3 -W ignore -B lts2_slide.py run NAME DRAW LOOSE N T | read NAME ... | lump      LOOSE 0: the cluster's loose charge does not push (LTS1's Q5)"""
import sys, os, json, time; sys.dont_write_bytecode = True; import numpy as np; ME = os.path.dirname(os.path.abspath(__file__)); BOX = os.path.dirname(os.path.dirname(ME)) + "/_external_data/lts2"; EV = 20
def run(nm, draw, loose, N, T):
    import lts2; s = lts2.source(False); a = "if meets and (k + 1) % EV == 0: meet()"; assert s.count(a) == 1; S = dict(k=0, rows=[], I=None, kick=np.zeros(3), core=np.zeros(3), X=None)
    def kick(dv, st):
        if S["I"] is not None: i = S["I"][st[S["I"]] == 1]; S["kick"] += dv[i].mean(0) if len(i) else 0.
    n = {"__name__": "lts2", "__file__": ME + "/lts2.py", "KICK": kick}; exec(compile(s.replace(a, "if meets and (k + 1) % EV == 0: v_ = v.copy(); meet(); KICK(v - v_, st)"), "lts2 watched", "exec"), n); F, TU = n["Law"].force, n["TU"]
    def force(q, x, m, kd, form="Q", town=None, Xc=None, energy=False):
        o = F(q, x, m, kd, form, town, Xc, energy)
        if town is None: return o
        if S["k"] == 0: S["NS"] = int((kd == 0).sum())
        if S["k"] % EV == 0:
            NS = S["NS"]; own = np.flatnonzero(kd == 1); c = S["core"]
            for _i in range(30):
                z = ((x[own] - c) ** 2).sum(1) < 25.; e = x[own][z].mean(0) if z.any() else c; f = np.abs(e - c).max(); c = e
                if f < 1e-3: break
            S["core"] = c; I = own[((x[own] - c) ** 2).sum(1) < 25.]; J = np.flatnonzero((x[:NS] ** 2).sum(1) < 100.); D = lambda a: a[I].mean(0) - a[J].mean(0); m0 = np.where((kd == 0) & (np.arange(len(m)) >= NS), 0., m); f1 = F(q, x, m, kd, form); f0 = F(q, x, m0, kd, form); er = Xc / np.linalg.norm(Xc)
            if S["X"] is not None and len(I): w = Xc - S["X"]; w = w - er * (w @ er); w /= np.linalg.norm(w); B = np.array([er, w, np.cross(er, w)]); S["rows"].append(dict(t=S["k"] * .0005, R=float(np.linalg.norm(Xc)), n=len(I), d=(B @ c).tolist(), own=(B @ D(f0)).tolist(), broken=(B @ (D(f1) - D(f0))).tolist(), loose=(B @ (D(o) - D(f1))).tolist(), tide=(B @ D(town.cl.pull(x + Xc))).tolist(), touch=(B @ S["kick"] / (EV * .0005 / TU)).tolist()))
            S["X"] = Xc.copy(); S["I"] = I; S["kick"] = np.zeros(3)
        S["k"] += 1; return o
    n["Law"].force = force; t = time.time(); n["one"]("P", "3e10", "round500", N, tag="_F_" + nm, draw=draw, over=0, town={} if loose else dict(loosepush=False), T=T); json.dump(S["rows"], open("%s/F_%s.json" % (BOX, nm), "w")); print("%.0f s" % (time.time() - t))
def read(names, t0=None, t1=None):
    for nm in names:
        r = json.load(open("%s/F_%s.json" % (BOX, nm))); t = np.array([e["t"] for e in r]); d = np.array([e["d"] for e in r]); g = np.linalg.norm(d, axis=1); print("%s: the inner halo's middle from the stars', largest %.1f kpc at %.2f. Columns: time, place in the cluster, shift (out, along, up) in kpc; then pulls on the inner halo less the stars, outward and along the orbit, km2/s2/kpc: own galaxy, its broken charge, the cluster's loose charge, tide, touches" % (nm, g.max(), t[g.argmax()]))
        a, b = (t0, t1) if t0 else (max(0, t[g.argmax()] - .45), t[g.argmax()] + .1); k = [i for i in range(len(t)) if a <= t[i] <= b]
        for i in range(k[0], k[-1], 4): z = r[i:i + 4]; M = lambda q: np.mean([e[q] for e in z], 0); print("  %.2f %4.0f | %6.1f %6.1f %6.1f | %s" % (z[0]["t"], z[0]["R"], *M("d"), " | ".join("%7.0f %7.0f" % tuple(M(q)[:2]) for q in ("own", "broken", "loose", "tide", "touch"))))
def lump():
    T = [2., 2.6, 3., 3.4, 3.5, 3.6, 3.7, 3.8, 3.9, 4., 4.1, 4.3, 5.]; print("own settled charge between 30 and 100 kpc of the stars, over its start | the same inside 4 kpc, at", *T, "billion years")
    for t in ("K2b", "S1m3", "S1m5", "S1o3", "S1o5", "S1m4", "S1m6", "S1o4", "S1o6"):
        o = json.load(open("%s/P_3e10_round500_80000_%s.json" % (BOX, t)))["out"]; e = {round(q["t"], 1): q["g"] for q in o}; s = e[0.]; q = [e[k][0] / s[0] for k in T]; print("  %-4s %s | %s | %s" % (t, "slides" if min(q) < .5 or t == "K2b" else "stays ", " ".join("%.2f" % ((e[k][3] - e[k][2]) / (s[3] - s[2])) for k in T), " ".join("%.2f" % v for v in q)))
    for nm in ("slides", "stays"): r = json.load(open("%s/F_%s.json" % (BOX, nm))); print("  watched run that %s: charges within 5 kpc of the inner halo's own middle: %s; that middle at most %.1f kpc from the stars'" % (nm, " ".join("%.2f:%d" % (e["t"], e["n"]) for e in r if 3.4 < e["t"] < 4.15 and round(e["t"] * 100) % 10 == 0), max(np.linalg.norm(e["d"]) for e in r)))
if __name__ == "__main__":
    A = sys.argv
    if A[1] == "run": run(A[2], int(A[3]), int(A[4]), int(A[5]), float(A[6]))
    elif A[1] == "lump": lump()
    else: read(A[2:])
