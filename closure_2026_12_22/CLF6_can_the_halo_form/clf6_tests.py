"""CLF6 control 5 and the checks beside it, all on ONE cell: M_b 2e10 Msun, canonical, theta 0.8, mu_0 6.3 (1+z)^1.5. No graded grid here.
nice -n 10 python3 -B clf6_tests.py <variant> writes one json outside git; clf6_tests.py report prints the table."""
from clf6_lib import *
M, FT, MU = 2e10, "canonical", 6.3; ED = edges(FT, 0.8, MU, [M])[0][0]; RAD = radii(M, ED)
V = {"base": {}, "half step, twice the shells": dict(shells=20000, dt0=0.2, etat=0.0015), "half step": dict(dt0=0.2, etat=0.0015), "twice the shells": dict(shells=20000), "a quarter of the shells": dict(shells=2500), "softening half (600 grid points)": dict(n=600, dt0=0.2), "softening double (150 grid points)": dict(n=150), "inner radius 0.05 kpc": dict(rin=0.05, n=319), "inner radius 0.3 kpc": dict(rin=0.3, n=270), "outer radius 10 Mpc": dict(rout=10000.0, n=326), "outer radius 2 Mpc": dict(rout=2000.0, n=280), "cap 30": dict(uc=30.0), "cap 300": dict(uc=300.0), "start z 50": dict(zi=50.0), "start z 20": dict(zi=20.0), "cosmological constant in the shell": dict(lam=True), "disc-like ordinary matter": dict(body=2)}
NAMES = [("term", k) for k in V] + [("none", k) for k in ("base", "half step, twice the shells", "softening half (600 grid points)", "start z 50", "start z 20")] + [("one", k) for k in ("base", "half step, twice the shells")]
tag = lambda i: os.path.join(EXT, f"test_{i:02d}.json")
def one(i):
    model, name = NAMES[i]; c = time.process_time(); w = time.time(); s = setup(M, FT, MU, model, **V[name]); D_, sw = run(s, RAD, snaps=(8, 6, 5, 4, 3, 2, 1, 0.5) if name == "base" else ()); z2, _ = growth(s); o = dict(model=model, name=name, D=D_.tolist(), swing=sw.tolist(), cpu=time.process_time() - c, wall=time.time() - w, steps=s.steps, newton=s.nit / s.steps, uf=float(np.max(s.uf)), z2=z2.tolist(), q=(s.q_at(RAD) / M).tolist())
    x = np.sort(s.r); q = np.arange(1, s.N + 1) * s.m[0]; rc = 3 * H0 ** 2 / (8 * math.pi * G); k = q / (4 / 3 * math.pi * x ** 3) > 200 * rc; r200 = float(x[k][-1]); b = np.geomspace(0.02, 1, 16) * r200; h, _ = np.histogram(s.r, b); rh = h * s.m[0] / (4 / 3 * math.pi * np.diff(b ** 3)); c_ = np.sqrt(b[1:] * b[:-1]); g = np.geomspace(1, 60, 600); e = [np.std(np.log(np.maximum(rh, 1e-9)) + np.log(cc * c_ / r200) + 2 * np.log(1 + cc * c_ / r200)) for cc in g]; o.update(r200=r200, m200=float(q[k][-1]), conc=float(g[int(np.argmin(e))]), nfw=float(min(e)), inner=float(np.polyfit(np.log(c_[:4]), np.log(np.maximum(rh[:4], 1e-9)), 1)[0]), inner_r=[float(b[0]), float(b[4])])
    if name == "base": np.savez(os.path.join(EXT, f"test_snap_{model}.npz"), rf=s.rf, R=RAD, r=s.r, v=s.v, j=s.j, X=s.X, uf=s.uf, pull=s.mean, share=s.share, turn=s.turn, t1=s.t1, t2=s.t2, z=[k[0] for k in s.keep], sr=[k[1] for k in s.keep], sv=[k[2] for k in s.keep], su=[k[3] for k in s.keep], sp=[k[4] for k in s.keep])
    json.dump(o, open(tag(i), "w"))
def report():
    L = []; P = lambda s: (L.append(s), print(s)); Z = {NAMES[i]: json.load(open(tag(i))) for i in range(len(NAMES)) if os.path.exists(tag(i))}; bad = 0; f = lambda q: " ".join(f"{x:+.3f}" for x in q)
    P(f"One cell: M_b 2e10, canonical, mu_0 6.3, power 1.5, theta 0.8. Eight radii, kpc: " + " ".join(f"{r:.1f}" for r in RAD) + f" (edge {ED:.1f})")
    for (mo, nm), o in Z.items():
        b = Z[mo, "base"]; d = np.array(o["D"]) - np.array(b["D"]); P(f"{mo:4s} {nm:36s} D {f(o['D'])}  swing {max(o['swing']):.3f}  largest move of D {np.max(np.abs(d)):.3f}   {o['steps']} steps, {o['newton']:.1f} Newton, cpu {o['cpu']:.0f} s, wall {o['wall']:.0f} s")
        if "half step, twice" in nm: ok = np.max(np.abs(d)) < 0.03; bad += not ok; P(("PASS " if ok else "FAIL ") + f"5 {mo}: half the step and twice the shells move D by {np.max(np.abs(d)):.3f} (line 0.03)")
    for mo in ("none", "term", "one"):
        o = Z[mo, "base"]; P(f"{mo}: r200 {o['r200']:.0f} kpc, charge in it {o['m200']/M:.1f} M_b, concentration of the best NFW profile {o['conc']:.1f} (scatter {o['nfw']:.2f} in ln), slope of the density between {o['inner_r'][0]:.1f} and {o['inner_r'][1]:.1f} kpc {o['inner']:.2f}; charge inside the eight radii, M_b: " + " ".join(f"{x:.2f}" for x in o["q"]))
    P("growth without a clock: share turned twice " + " ".join(f"{a:5.3f}" for a in KF[::2]) + "\n     z wanted                            " + " ".join(f"{-math.log(a)/0.75:5.2f}" for a in KF[::2]))
    for nm in ("start z 20", "base", "start z 50"): P(f"     z found, {nm if nm != 'base' else 'start z 30':12s}              " + " ".join(f"{b:5.2f}" for b in Z["none", nm]["z2"][::2]) + "     (-1: not yet)")
    P(f"law's own charge inside the eight radii, M_b: " + " ".join(f"{x:.2f}" for x in (RAD ** 2 * A0[FT] * law(G * M * body(1, RAD / hdisc(M)) / RAD ** 2 / A0[FT]) / G / M - body(1, RAD / hdisc(M))))); P("ALL PASS" if not bad else f"{bad} FAIL"); open(os.path.join(HERE, "clf6_tests.out"), "w").write("\n".join(L) + "\n")
if __name__ == "__main__":
    if sys.argv[1] == "report": report()
    else:
        for a in sys.argv[1:]: one(int(a)); print(NAMES[int(a)], "done", flush=True)
