"""CLF6 controls 1 to 4 and 6 (FROZEN_CRITERIA.md section 7). nice -n 10 python3 -B clf6_controls.py [MUTATE]"""
from clf6_lib import *
MUT = "MUTATE" in sys.argv; L = []; bad = 0
def P(s): L.append(s); print(s, flush=True)
def ck(ok, s):
    global bad; bad += not ok; P(("PASS " if ok else "FAIL ") + s)
def held(foot, mu, M, kind, R, N=3000, sign=1, theta=0.8):
    """charge of the law put in as N shells at rest out to R. Round a point body the push near the centre is tens of a0 and hangs on 1 - flux, so the grid is finer there, starts at 0.8 kpc, and the charge inside it stays put"""
    s = Sys(foot, theta=theta, mode=2, n=1200, rin=0.8, uc=1e6 if sign > 0 else 100.0, body=0, sign=sign, setj=0, etat=1.0, dt0=0.1) if kind == 0 else Sys(foot, theta=theta, mode=2, body=kind, sign=sign, setj=0, etat=1.0); h = hdisc(M); s.tables(1.0, 20.0, lambda t: mu, lambda t: M, lambda t: h); rr = np.geomspace(1e-3, R, 40000); ql = rr ** 2 * s.p.a0 / G * law(G * M * body(kind, rr / h) / rr ** 2 / s.p.a0) - M * body(kind, rr / h); f = (np.arange(N) + 0.5) / N * ql[-1]
    if kind == 0: e = np.geomspace(0.8 * math.exp(3 * s.p.dx), R, N); qe = np.interp(e, rr, ql); q = np.concatenate([[0], qe]); m = np.diff(q); r = np.concatenate([[0.08], np.interp(0.5 * (qe[1:] + qe[:-1]), ql, rr)])
    else: m = np.full(N, ql[-1] / N); r = np.interp(f, ql, rr)
    s.shells(r, np.zeros(N), m); s.M = M; s.h = h; return s, ql[-1]
def drift(s, R, gyr=3.0, n=60, r0=1.0, r1=0.98):
    s.go(1.0, 1.0 + 1e-9); k = (s.rf > r0) & (s.rf < r1 * R); s.p00 = s.pull.copy(); p0 = s.pull[k].copy(); w = 0; t = 1.0; e0 = s.energy(1.0); lost = None
    for i in range(n):
        s.go(t, t + gyr / TU / n); t += gyr / TU / n; d = float(np.max(np.abs(s.pull[k] / p0 - 1))); w = max(w, d)
        if lost is None and d > 0.1: lost = (i + 1) * gyr / n
    e = s.energy(t); return w, float(np.max(np.abs(s.v))), lost, (e.sum() - e0.sum()) / abs(e0[1])
M = 2e10; mu = 6.3
if MUT:
    for foot in A0:
        R, r = edges(foot, 0.8, mu, [M])[0]; s, q = held(foot, mu, M, 0, R, sign=-1); w, v, lost, _ = drift(s, R); ck(w > 0.1, f"6 MUTATE {foot}: the push turned into a pull: the pull changes by up to {w:.3g} (line of control 1: 0.01), lost after {lost} Gyr, fastest shell {v:.0f} km/s")
else:
    P("--- control 2: edges and charges, found with this field solver: largest radius out to which the law's charge keeps u above u1(S) everywhere inside, against CLF3's table")
    for foot in A0:
        for mu_ in (6.3, 10.0):
            Ms = (3e9, 2e10, 1e11); tab = edges(foot, 0.8, mu_, Ms)
            for M_, (R, q) in zip(Ms, tab):
                s = Sys(foot, mode=2, n=1500, rin=0.05, rout=4000, uc=1e6, body=0); ql = lambda r: r * r * s.p.a0 / G * law(G * M_ / r ** 2 / s.p.a0) - M_
                def ok(Rt):
                    k = s.rf < Rt; Q = np.where(k, ql(s.rf), ql(Rt)); mk = np.diff(np.concatenate([[0], Q])); s.X[:] = 0; s.static_field(mk, mu_); Sf = 0.5 * mu_ / 1e3 * (s.X[:-1] + s.X[1:]); u1 = np.array([u1_of(float(z)) for z in Sf]); kk = k[:-1] & (s.rf[:-1] > 1e-3 * Rt); return np.min(s.uf[:-1][kk] / u1[kk]) >= 1 - 1e-3
                lo, hi = 0.5 * R, 1.6 * R
                for _ in range(22): c = math.sqrt(lo * hi); lo, hi = (c, hi) if ok(c) else (lo, c)
                qn = ql(lo) / M_; ck(abs(lo / R - 1) < 0.02 and abs(qn / q - 1) < 0.02, f"2 {foot} mu {mu_:g} M_b {M_:.0e}: edge {lo:.2f} against {R:.2f} kpc ({lo/R-1:+.4f}), charge/ordinary {qn:.3f} against {q:.3f} ({qn/q-1:+.4f})")
    P("--- control 1: a static halo of CLF3 as 3000 shells at rest, 3 Gyr, largest change of the pull between 1 kpc and 0.98 of the edge")
    for foot in A0:
        R, r = edges(foot, 0.8, mu, [M])[0]
        for kind in (0, 1): s, q = held(foot, mu, M, kind, R); t = time.time(); w, v, lost, de = drift(s, R) if kind == 0 else drift(s, R, r0=2 * hdisc(M), r1=0.9); i1 = np.searchsorted(s.rf, 1.0); ck(w < 0.01, f"1 {foot} {'point body' if kind == 0 else f'exponential body, 2 h to 0.9 of the edge (at 1 kpc the pull changes by {s.pull[i1]/s.p00[i1]-1:+.2f}, D16)'}: edge {R:.1f} kpc, charge {q/M:.2f} M_b: pull moves by at most {w:.2e}; fastest shell ends within {v:.2f} km/s; energy {de:+.1e} of the self-gravity ({time.time()-t:.0f} s)")
    P("--- control 3: no clock, radial, flat universe, point seed (Bertschinger 1985)")
    B = np.loadtxt(os.path.join(EXT, "bert.txt"))
    for N, dtm in ((4000, 1.0), (16000, 1.0)):
        ti = 0.05; af = 200.0; tf = ti * af ** 1.5; seed = 1e8; Mt = 0.6 / 1.0624 * seed * af; Mx = 1.3 * Mt; s = Sys("canonical", mode=0, n=1600, rin=1.0, rout=5000, body=0, dt0=dtm, etat=6e-4, setj=0); s.tables(ti, tf, lambda t: 1.0, lambda t: seed, lambda t: 1.0); q = Mx * (np.arange(N) + 0.5) / N; r = (4.5 * G * q * ti * ti) ** (1 / 3); s.shells(r, 2 / (3 * ti) * r, np.full(N, Mx / N)); e = np.geomspace(0.01, 0.2, 14); H = []; F = []; t = ti
        for x in np.geomspace(0.5, 1, 21): s.go(t, tf * x); t = tf * x; first = s.turn == 0; rta = float(np.min(s.r[first])); k = np.sum(~first); H.append(np.histogram(s.r / rta, e)[0] / k); F.append([np.sum(s.r < y * rta) / k for y in (0.03, 0.1, 0.2)])
        mta = float(s.m[~first].sum()); fit = lambda h: np.polyfit(np.log(np.sqrt(e[1:] * e[:-1])), np.log(np.maximum(h, 1e-9) / np.diff(e ** 3)), 1)[0]; sl = fit(np.mean(H, 0)); F = np.mean(F, 0); P(f"     3 {N} shells: slope {sl:.3f} (last moment {fit(H[-1]):.3f}) between 0.01 and 0.2 of the turnaround radius; the line as frozen, -2.25 +- 0.1, is {'met' if abs(sl + 2.25) < 0.1 else 'MISSED'} (D20)")
        good = abs(sl - B[3]) < 0.1 and np.max(np.abs(F / B[:3] - 1)) < 0.05 and abs(mta / Mt - 1) < 0.05; txt = f"3 {N} shells against the exact similarity solution: slope {sl:.3f} against {B[3]:.3f}; share of the mass inside 0.03, 0.1, 0.2: {np.round(F, 4).tolist()} against {np.round(B[:3], 4).tolist()}; mass turned round over exact {mta/Mt:.3f}"
        if N < 16000: P('     reported, not graded: ' + txt)
        else: ck(good, txt)
    P("--- control 4: energy over 3 Gyr with the stiffness and the ordinary matter frozen, streams crossing: the state is that of the 2e10 Msun test run at z 0.5")
    for foot in A0:
        for model in ("term", "one", "none"):
            s = setup(M, foot, mu, model); tz = float(t_of_z(0.5)); s.go(s.ti, tz); m5 = 2.6 * 1.5 ** 2 if model == "one" else mu * 1.5 ** 1.5; s.tables(1.0, 30.0, lambda t: m5, lambda t: M * math.exp(-0.375), lambda t: s.h); s.p.setj = 0; s.go(tz, tz + 1e-9); e0 = s.energy(tz); w = 0; t = tz
            for i in range(30): s.go(t, t + 0.1 / TU); t += 0.1 / TU; e = s.energy(t); w = max(w, abs(e.sum() - e0.sum()) / e[0])
            ck(w < 0.01, f"4 {foot} {model}: largest change of the energy {w:.2e} of the kinetic energy; parts over motion (motion, self-gravity, ordinary, clock) {np.array2string(e / e[0], precision=3)}")
P("ALL PASS" if not bad else f"{bad} FAIL"); open(os.path.join(HERE, "clf6_controls" + ("_SABOTAGE" if MUT else "") + ".out"), "w").write("\n".join(L) + "\n"); sys.exit(int(bad > 0))
