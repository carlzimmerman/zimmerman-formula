"""HSF1 known answers and sabotage, FROZEN_CRITERIA.md section 6. python3 -B hsf1_check.py <1|2|3|4|5|6|all>. Writes hsf1_check_<n>.out"""
import sys; sys.dont_write_bytecode = True
from hsf1_lib import *
which = sys.argv[1]; OUT = []; bad = 0; sys.path.insert(0, f"{HERE}/../CLF3_soft_where_held")
def P(s): OUT.append(s); print(s, flush=True)
def ck(ok, s):
    global bad; bad += not ok; P(("PASS " if ok else "FAIL ") + s)
def par(foot, mu, lgM=10, expand=0, reading="S", key=1, theta=0.8, mutf=1.0, Mb=None, OLx=None, Omx=None, rb=None, cfl=0.3, rmin=1.0, eps=1e-4, dtmax=0.02, XR=1, xR=1e3, tg=1.5, Tg=0.3):
    return Par(a0=A0[foot], theta=theta, mu0=mu, mue=1, zs=2, zw=.5, npow=0, muk=0, H0=H0, OL=OL if OLx is None else OLx, Om=Om if Omx is None else Omx, rhob0=rb0 if rb is None else rb, Mb=10.0 ** lgM if Mb is None else Mb, ah=HALF[lgM] / (1 + np.sqrt(2)), XR=XR, xR=xR, share=SHARE, tg=tg / TU, Tg=Tg / TU, rmin=rmin, reading=dict(S=0, M=2)[reading], expand=expand, cfl=cfl, eps=eps, key=key, mutf=mutf, dtmax=dtmax, gap=1e-4, drag=0, move=0.1, maxit=15)
def own(M, reading): return 0.5 * (np.append(M[1:], M[-1]) - np.append(0, M[:-1])) if reading == "S" else np.diff(np.append(0, M))
# the charge that belongs inside the wall (1 kpc) rests on it as 25 thin shells; as one lump it spoils the energy sum by 3 per cent
def halo_start(lgM, foot, mu, stretch=1.0, n=200, k=25):
    Rs, Qs = static(lgM, foot, mu); r = np.geomspace(1.05, Rs, n); M = qlaw(lgM, r, foot); r = np.append(1.0 + 0.05 * np.arange(k) / max(k, 1), r * stretch); M = np.append(M[0] * (np.arange(k) + 0.5) / max(k, 1), M); r = np.append(r, 5000.0); M = np.append(M, M[-1]); rf = np.geomspace(1.0, 5000, 301); Mf = np.interp(rf ** 3, r ** 3, M); Mf[0] = 0; s, u, S, X = hold(rf, Mf, foot, mu); return Rs, Qs, r, M, X
def still(lgM, foot, mu, key=1, mutf=1.0, reading="S", gyr=5.0):
    Rs, Qs, r, M, X = halo_start(lgM, foot, mu, k=0 if reading == "M" else 25)
    if reading == "M": m = np.diff(np.append(0, M)); Mm = np.cumsum(m) - 0.5 * m; r[:-1] = np.interp(Mm[:-1], np.append(0, M[:-1]), np.append(1.0, r[:-1]))   # shells carry half their own charge inside themselves
    R = go(par(foot, mu, lgM, key=key, mutf=mutf, reading=reading, cfl=0.1 if reading == "M" else 0.3), r, 0 * r, M, own(M, reading), 300, 0.0, np.linspace(0, gyr / TU, 26), X0=X); o = R["out"][: R["n"]]
    if len(o) < 26: return Rs, 9.0, 9.0
    e = o[:, -2, 0]; j = o[..., 0] > 2; j[:, -1] = False; w = np.abs(o[..., 1]) / np.sqrt(o[..., 5] * A0[foot] * o[..., 0]); return Rs, float(np.max(np.abs(e / e[0] - 1))), float(np.max(np.where(j, w, 0)))
if which in ("1", "all"):
    import clf3_term as T
    fam = T.family(0.8)
    for f in A0:
        for mu in (4, 6.3, 10):
            for lg in (9, 10, 11): m = G * 10.0 ** lg / A0[f] * (mu * 1e-3) ** 2; R3 = T.halo(m, 0.8, fam)[0] / mu * 1e3; Rp = static(lg, f, mu * 1e-3, size=0.02)[0]; Rs, Qs = static(lg, f, mu * 1e-3); ck(abs(Rp / R3 - 1) < 0.012, f"static edge {f} mu {mu} 1e{lg}: small body {Rp:.2f} kpc, CLF3's point body {R3:.2f}; with the body used here R_s {Rs:.2f} kpc, Q_s {Qs/10**lg:.2f} M_b")
    for f in A0:
        for lg in (9, 10, 11): Rs, e, w = still(lg, f, 6.3e-3); ck(e < 0.02 and w < 0.02, f"1 static halo, reading S, {f} 1e{lg}, 5 Gyr: edge moves by {e:.1e}, largest speed over circular beyond 2 kpc {w:.1e}")
    Rs, e, w = still(10, "canonical", 6.3e-3, reading="M"); P(f"     same, reading M: edge {e:.1e}, speed {w:.1e}")
if which in ("2", "all"):                                                         # plain dust in a flat universe without Lambda; no ordinary matter
    q = dict(OLx=1e-7, Omx=1.0); rho = 3 * H0 ** 2 / (8 * np.pi * G); ti = float(np.arcsinh((1 / 21) ** 1.5 * np.sqrt(1e-7)) / (1.5 * np.sqrt(1e-7) * H0)); a = 1 / 21; H = H0 * a ** -1.5; box = lambda reading, rmin: par(cfl=0.1 if reading == "M" else 0.3, foot="canonical", mu=100.0, expand=1, key=0, Mb=1.0, rb=0.0, xR=1e-3, rmin=rmin, reading=reading, **q); xR = 1000.0      # no ordinary matter; mu 1e5 per Mpc
    d = 0.12; x = np.geomspace(30, 20000, 500); dd = d * np.minimum(1, (xR / x) ** 3); r = a * x * (1 - dd / 3); v = H * a * x * (1 - 2 * dd / 3); r[-1] = a * x[-1]; v[-1] = H * r[-1]; M = 4 * np.pi / 3 * rho * x ** 3
    E = v[0] ** 2 / 2 - G * M[0] / r[0]; A = G * M[0] / (-2 * E); th0 = np.arccos(1 - r[0] / A); w = np.sqrt(G * M[0] / A ** 3); t0 = ti - (th0 - np.sin(th0)) / w; tc = t0 + 2 * np.pi / w; tt = np.linspace(ti + 1e-9, t0 + 0.97 * 2 * np.pi / w, 60); tg = np.linspace(1e-3, 2 * np.pi, 400001)
    R = go(box("S", 0.3), r, v, M, own(M, "S"), 400, ti, tt); o = R["out"]; i = int(np.searchsorted(x, 0.8 * xR)); th = np.interp(tt, t0 + (tg - np.sin(tg)) / w, tg); s = r[i] / r[0]; e = np.max(np.abs(o[:, i, 0] - A * (1 - np.cos(th)) * s)) / (2 * A * s); ck(R["n"] == 60 and e < 0.005, f"2 dust ball against the cycloid to 0.97 of the collapse time: largest difference {e:.1e} of the turnaround radius; turnaround {(t0+np.pi/w)*TU:.2f} Gyr, collapse {tc*TU:.2f} Gyr")
    M = np.geomspace(1e9, 3e14, 1200); M0 = 1e10; Tt = 0.25 / TU * np.maximum(1, M / M0) ** 1.5; A = (G * M * (Tt / np.pi) ** 2) ** (1 / 3); th = np.array([np.interp(ti * np.pi / T, tg - np.sin(tg), tg) for T in Tt]); r = A * (1 - np.cos(th)); v = np.sqrt(G * M / A) * np.sin(th) / (1 - np.cos(th))      # every shell on the cycloid that starts at the big bang and turns round at Tt, so t^(8/9) is exact before crossing
    tt = np.geomspace(2.0 / TU, 13.0 / TU, 25); R = go(box("M", 1.0), r, v, M, own(M, "M"), 400, ti, tt); ta = []; mt = []; n = R["n"]
    for k in range(n): o = R["out"][k]; j = np.where(o[:, 1] < 0)[0][-1]; w = o[j, 1] / (o[j, 1] - o[j + 1, 1]); ta.append(o[j, 0] + w * (o[j + 1, 0] - o[j, 0])); mt.append(o[j, 2])
    pw = np.polyfit(np.log(tt[:n]), np.log(ta), 1)[0]; pm = np.polyfit(np.log(tt[:n]), np.log(mt), 1)[0]; od = mt[-1] / (4 * np.pi / 3 * ta[-1] ** 3) * 6 * np.pi * G * tt[n - 1] ** 2
    ck(n == 25 and abs(pw - 8 / 9) < 0.02, f"2 secondary infall, reading M: turnaround radius grows as t^{pw:.4f} (8/9 = 0.8889), its mass as t^{pm:.4f} (2/3); mean density inside it {od:.2f} of the universe's (textbook 5.55)")
if which in ("3", "all"):
    Rb = 100.0
    for name, mu, N, tend in (("short waves, held together by the term", 0.01, 2e4, 3.0), ("shorter still", 0.004, 2e4, 3.0), ("long waves, own gravity wins", 0.1, 2e4, 2.0)):
        k = 4.493409457909 / Rb; KN = 4 * np.pi * G * N; w2 = KN * (0.8 * k * k - mu * mu) / (0.2 * k * k + mu * mu); w = np.sqrt(abs(w2)); r0 = np.linspace(0.6, Rb, 300); j1 = np.sin(k * r0) / (k * r0) ** 2 - np.cos(k * r0) / (k * r0); amp = 1e-3 * Rb; r = r0 + amp * j1 / j1.max(); r[-1] = Rb; M = 4 * np.pi / 3 * N * r0 ** 3
        p = par("canonical", mu, expand=2, Mb=1e-6, rb=N / SHARE, eps=0.0, dtmax=0.02 / w); X0 = np.full(400, KN / A0["canonical"] / mu ** 2); tt = np.linspace(0, tend / w, 61); R = go(p, r, 0 * r, M, own(M, "S"), 400, 0.0, tt, X0=X0); i = 130; y = (R["out"][:, i, 0] - r0[i]) / (r[i] - r0[i])
        f = (lambda q: np.cos(q * tt)) if w2 > 0 else (lambda q: np.cosh(q * tt)); g = np.linspace(0.7 * w, 1.3 * w, 6001); q = g[np.argmin([np.sum((f(z) - y) ** 2) for z in g])]; ck(abs(q / w - 1) < 0.02 and R["n"] == 61, f"3 {name}: k {k:.4f}, mu {mu} per kpc, omega^2/(4 pi G N) = {w2/KN:+.3f}; rate measured over formula {q/w:.4f}")
if which in ("4", "all"):
    for f in A0:
        Rs, Qs, r, M, X = halo_start(10, f, 6.3e-3, stretch=1.0); r = np.maximum.accumulate(np.where((np.arange(len(r)) < 25) | (r > 4999), r, 1.25 * r)); R = go(par(f, 6.3e-3, 10), r, 0 * r, M, own(M, "S"), 1200, 0.0, np.linspace(0, 6 / TU, 121), X0=None); d = R["diag"]; E = d[:, 1] + d[:, 2] + d[:, 3] + d[:, 4]; ex = np.max(d[:, 1]) + d[-1, 4]; ck(np.max(np.abs(E - E[0])) < 0.02 * ex and R["n"] == 121, f"4 energy, halo started 25 per cent too large, {f}, 6 Gyr: largest drift {np.max(np.abs(E-E[0]))/ex:.4f} of the energy exchanged; lost in collisions {d[-1,4]/ex:.3f} of it; edge ends at {R['out'][-1,-2,0]/Rs:.3f} of the static edge")
    Rs, Qs, r, M, X = halo_start(10, "canonical", 6.3e-3, k=0); r = np.where(r > 4999, r, 1.25 * r); R = go(par("canonical", 6.3e-3, 10, reading="M", cfl=0.1), r, 0 * r, M, own(M, "M"), 1200, 0.0, np.linspace(0, 6 / TU, 121)); d = R["diag"]; E = d[:, 1] + d[:, 2] + d[:, 3]; P(f"     reading M (no vote), the same start: nothing is lost, so the sum of motion and field must stay; it drifts by {np.max(np.abs(E-E[0]))/np.max(d[:,1]):.3f} of the largest motion energy; charge inside R_s at the end {np.mean([np.interp(Rs, np.sort(o[:,0]), np.sort(o[:,2])) for o in R['out'][-20:]])/Qs:.3f} Q_s")
if which in ("6", "all"):
    Rs, e, w = still(10, "canonical", 6.3e-3, mutf=0.9); ck(not (e < 0.02 and w < 0.02), f"6 MUTATE, clock's push 10 per cent weaker: check 1 must fail; edge {e:.2f}, speed {w:.2f}")
    Rs, e, w = still(10, "canonical", 6.3e-3, key=0); ck(not (e < 0.02 and w < 0.02), f"6 MUTATE, key left out of the hold equation: check 1 must fail; edge {e:.2f}, speed {w:.2f}")
P("ALL PASS" if not bad else f"{bad} FAIL"); open(f"{HERE}/hsf1_check_{which}.out", "w").write("\n".join(OUT) + "\n"); sys.exit(bad > 0)
