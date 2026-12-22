"""SYN14, post hoc, after the join session's note: a THIN halo (paper's size and shape, density times a share) against a SMALL one (syn14_extra.py part 4: mass times a factor at normal density). SYN14R_OUT=<folder with stiff.npz from repeat/stiff.py> python3 -B syn14_thin.py <foot>
Both live halos; n 8; 'held' judged anew; every line also with the strongest 1 per cent of forecasts out. Information only; footings never pooled."""
import sys, os; HERE = os.path.dirname(os.path.abspath(__file__)); foot = sys.argv[1]; L = open(HERE + f"/syn14_thin_{foot}.out", "w")
def P(*a): print(*a, flush=True); print(*a, file=L, flush=True)
def load(name, cut, env): src = open(f"{HERE}/{name}.py").read().split(cut)[0].replace(f'open(os.path.join(HERE, "{name}.out"), "w")', 'open(os.devnull, "w")').replace('open(os.path.join(HERE, f"syn14_fit_{mode}_{foot}.out"), "w")', 'open(os.devnull, "w")').replace("print(*a, flush=True); print(*a, file=O, flush=True)", "pass"); exec(compile(src, name, "exec"), env); return env
sys.argv = ["x", "mock0", foot]; g = load("syn14_fit", 'if mode == "mock":', {"__name__": "f", "__file__": HERE + "/syn14_fit.py"}); b = load("syn14_bend", 'if __name__ == "__main__":', {"__name__": "b", "__file__": HERE + "/syn14_bend.py"}); np = g["np"]
sys.path.insert(0, HERE + "/repeat"); import live as L2; Q2 = dict(np.load(os.environ["SYN14R_OUT"] + "/stiff.npz")); PR = L2.project(1.)[0]; M0 = L2.M200.copy()
w, e = g["data"]("r"); D = g["dA"]("main", 8); med = np.median(np.linalg.norm(D, axis=2), 1); Rd, Mb, M200, R200, rs, x, m = (g[k] for k in ("Rd", "Mb", "M200", "R200", "rs", "x", "m")); n = len(w); rng = np.random.default_rng(21); samesize = np.abs(L2.Rd * 1e3 / Rd - 1) < 1e-3
P(f"{foot}: cold mass here is the paper's halo times the share. Discs whose size differs between the programs: {np.sum(~samesize)} (left out of the second halo's lines)")
for g_ in (0.5, 1.0):
    for s in (1.0, 0.7, 0.5, 0.35, 0.2, 0.1):
        # largest pull a round halo of slope 0.5 gives; the baryon term changes with the share
        top = np.array([np.max(np.interp(x * a, x * a, m) / np.interp(R, x * a, m) * Mh * s / ((x * a) ** 2 + (1.7 * d) ** 2)) for a, R, Mh, d in zip(rs, R200, M200, Rd)]) * g["G_"] * 1e6 / 3.0857e19 * (1 + Mb / (M200 * s)); h = med < 0.5 * top
        v = {md: np.array([b["bend"](b["GM"] * Mb[i] / (Rd[i] * 1e-3) ** 2 / b["A0"][foot], Mb[i], Rd[i], M200[i] * s, R200[i], rs[i], g_, md)[0] for i in range(n)]) for md in ("rigid", "live")}
        L2.M200[:] = M0 * s; o = np.array([L2.bends(i, g_, foot, Q2, PR, False)[:2] for i in range(n)]); L2.M200[:] = M0; t2 = o[:, 1] / o[:, 0]
        for nm, u, k0 in (("rigid", v["rigid"], h), ("live 1", v["live"], h), ("live 2", v["rigid"] * t2, h & samesize)):
            a = D[:, :, 0] * (u * g["Bn"]["ob"])[:, None]; k0 = k0 & np.isfinite(u); F = np.abs(a.mean(1)); z = []
            for k in (k0, k0 & (F < np.percentile(F[k0], 99))): A, er, ef, _, _ = g["fit"](w, e, np.nan_to_num(a.mean(1)), np.nan_to_num(a.std(1)), k, 400, rng); E = max(er, ef); z.append((A, E, (0.55 - A) / E))
            P(f"   slope {g_} share {s:4.2f} {nm:6s}: held {k0.sum():4d}; A = {z[0][0]:+.3f} +- {z[0][1]:.3f}; 0.55/error {0.55/z[0][1]:4.1f}; (0.55 - A)/error {z[0][2]:4.1f}, strongest 1 per cent out {z[1][2]:4.1f} (0.55/error {0.55/z[1][1]:4.1f})")
