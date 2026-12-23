"""HSF1B voting runs: one file per run outside git; finished runs are skipped. python3 -B hsf1b_run.py run k n | list | conv k n | convshow"""
from hsf1b_lib import *
OUT = os.path.join(EXT, "runs"); CO = os.path.join(EXT, "conv"); FI = os.path.join(EXT, "fine"); [os.makedirs(q, exist_ok=True) for q in (OUT, CO, FI)]; FINE = dict(n1=360, fine=100.0)
def jobs(): return [(f, M, mu, i) for M in (1e10, 1e11, 1e9) for i in range(12) for mu in MUS for f in A0]
name = lambda f, M, mu, i: f"{f}_{M:.0e}_{mu}_{i:02d}"
def one(path, f, M, mu, i, **kw):
    c = time.process_time(); Re, Qe = edge(M, f, TODAY[mu]); s, t = history(f, M, mu, HIST[i], **kw); rr = np.geomspace(2.0, Re, 40); track = []; te = T0 - 0.5 / TU
    for tt in np.append(np.arange(0.5, te * TU, 0.5) / TU, te): s.go(t, tt); t = tt; a = sample(s, rr, t); track.append((t * TU, a[4][-1] / Qe, *np.interp([10, 20, 50], rr, a[4] / Qe)))
    S = [sample(s, rr, t)]
    for tt in np.linspace(te, T0, 26)[1:]: s.go(t, tt); t = tt; S.append(sample(s, rr, t))
    g3 = [float(np.log10(np.interp(r, s.R, G * (s.q + s.mb(t)) / s.R ** 2) / (A0[f] * law(G * M * (r / (r + s.p.ah)) ** 2 / r ** 2 / A0[f])))) for r in (10, 20, 50)]; k = s.R < Re; b = s.b
    np.savez(path + ".tmp.npz", rr=rr, S=np.array(S), track=np.array(track), Re=Re, Qe=Qe, g3=g3, first=s.first[0] * TU, loss=np.sum(s.lost[k]) / max(np.sum(b[k]), 1e-9), vin2=np.sum(b[k] * s.vin[k] ** 2) / 2 / max(np.sum(b[k]), 1e-9), R=s.R, v=s.v, m=s.m, u=s.u, x=s.x, steps=s.steps, newton=s.nit / s.steps, bad=s.bad, cpu=time.process_time() - c); os.replace(path + ".tmp.npz", path + ".npz")
def verdict(z):
    """held radius, FORMS, A"""
    m = z["S"].mean(0); held = (m[0] > 1) & (m[1] < 0.1) & (np.abs(m[2] - 1) < 0.1); n = len(held) if held.all() else int(np.argmin(held)); rh = z["rr"][n - 1] if n else 0.0; return rh, rh >= z["Re"] / 4, m[4][-1] / float(z["Qe"])
def meanlog(z, f, M, fr):
    """mean pull of the last 0.5 Gyr over the law's, dex, at shares fr of R_s"""
    m = z["S"].mean(0); rr = z["rr"]; gb = G * M * (rr / (rr + ah(M))) ** 2 / rr ** 2; return np.interp(np.log(np.array(fr) * float(z["Re"])), np.log(rr), np.log10(m[3] / (A0[f] * law(gb / A0[f]))))
def need(z, f, M):
    """charge the law's halo holds inside R_s/4, and what this run holds there, over Q_s"""
    rr = z["rr"]; gb = G * M * (rr / (rr + ah(M))) ** 2 / rr ** 2; r4 = float(z["Re"]) / 4; return np.interp(r4, rr, (A0[f] * law(gb / A0[f]) - gb) * rr ** 2 / G) / float(z["Qe"]), np.interp(r4, rr, z["S"].mean(0)[4]) / float(z["Qe"])
V = {"base": {}, "twice the shells": dict(n1=480, n2=200), "half the step": dict(cdt=0.1, dtmax=1.0), "cap 0.001": dict(eps=0.001), "cap 0.01": dict(eps=0.01), "320 grid cells": dict(ng=320)}
CJ = [("canonical", 1e10, "6.3", 1), ("alt", 1e10, "10", 5), ("canonical", 1e11, "4", 4), ("alt", 1e11, "STEP", 2), ("canonical", 1e9, "10", 8), ("alt", 1e9, "POWER", 11)]
if __name__ == "__main__":
    a = sys.argv; J = jobs()
    if a[1] == "list": print(len(J), "runs,", sum(os.path.exists(os.path.join(OUT, name(*j) + ".npz")) for j in J), "done")
    if a[1] == "run":
        for j in J[int(a[2])::int(a[3])]:
            p = os.path.join(OUT, name(*j))
            if os.path.exists(p + ".npz"): continue
            try: one(p, *j); print(name(*j), "done", time.strftime("%H:%M:%S"), flush=True)
            except RuntimeError as x: print(name(*j), "STOPPED", x, flush=True)
    if a[1] == "fine":
        for j in [j for j in J if j[2] in ("STEP", "POWER")][int(a[2])::int(a[3])][::-1 if "back" in a else 1]:
            p = os.path.join(FI, name(*j))
            if os.path.exists(p + ".npz"): continue
            try: one(p, *j, **FINE); print(name(*j), "done", time.strftime("%H:%M:%S"), flush=True)
            except RuntimeError as x: print(name(*j), "STOPPED", x, flush=True)
    if a[1] == "spread":
        SP = os.path.join(EXT, "spread"); os.makedirs(SP, exist_ok=True)
        for j in [j for j in J if j[2] in ("STEP", "POWER") and HIST[j[3]][3] == 3.0 or (j[2], j[3], j[1]) == ("POWER", 1, 1e10)][int(a[2])::int(a[3])]:
            p = os.path.join(SP, name(*j))
            if not os.path.exists(p + ".npz"): one(p, *j, spread=1, **FINE); print(name(*j), "done", time.strftime("%H:%M:%S"), flush=True)
    if a[1] == "conv":
        for j, v in [(j, v) for v in V for j in CJ][int(a[2])::int(a[3])]:
            p = os.path.join(CO, name(*j) + "_" + v.replace(" ", "-"))
            if not os.path.exists(p + ".npz"): one(p, *j, **V[v]); print(p.split("/")[-1], time.strftime("%H:%M:%S"), flush=True)
    if a[1] == "convshow":
        L = []; ok = True; pm = 0; k4 = (0.1, 0.25, 0.5, 1.0)
        for j in CJ:
            z0 = None
            for v in V:
                z = np.load(os.path.join(CO, name(*j) + "_" + v.replace(" ", "-") + ".npz")); rh, F_, A = verdict(z); g3 = z["g3"]; ml = meanlog(z, *j[:2], k4)
                if z0 is None: z0 = (A, g3, F_, ml); L.append(f"{name(*j)} base: A {A:.3f}, forms {F_}, held to {rh:.1f} kpc; pull over law's (dex) at 10, 20, 50 kpc at the last moment {np.round(g3, 2)}; mean of the last 0.5 Gyr at 0.1, 0.25, 0.5, 1 R_s {np.round(ml, 2)}; failed solves {int(z['bad'])}"); continue
                da, dg, dm = abs(A - z0[0]), np.max(np.abs(10 ** (g3 - z0[1]) - 1)), np.abs(ml - z0[3]); good = F_ == z0[2] and da < 0.05; ok &= good; pm += dg >= 0.05
                L.append(f"   {'PASS' if good else 'FAILED'} {v}: A {A:.3f}, forms {F_}; pull at the last moment moves by up to {100*dg:.0f} per cent ({'ok' if dg < .05 else 'MISSED'}); mean pull by {dm[0]:.2f} dex at 0.1 R_s, {dm[1:].max():.2f} further out; failed solves {int(z['bad'])}")
        L.append(f"what the words use (FORMS, A within 0.05): {'ALL PASS' if ok else 'SOMETHING FAILED'}; the frozen line on the pulls at one moment is MISSED in {pm} of 30 (D9)"); print("\n".join(L)); open(os.path.join(HERE, "hsf1b_check_5.out"), "w").write("\n".join(L) + "\n")
