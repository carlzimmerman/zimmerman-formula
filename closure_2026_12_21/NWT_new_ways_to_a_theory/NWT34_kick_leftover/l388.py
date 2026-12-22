"""NWT34 C6: L388's box, nothing fitted.  Trigger at the linear overdensity of a spherical lump of overdensity 5/(1.5 Om(a)); smallest lump =
that density in a 0.5 Mpc/h comoving sphere; delay rate 10 H; softening 0.35 Mpc/h comoving; retention inside 1 Mpc/h."""
import sys, json
from lib34 import *
CAL = json.load(open(os.path.join(HERE, "cal34.json"))); REPO = os.path.abspath(os.path.join(HERE, "../../.."))
MUT = os.environ.get("NWT34_MUTATE", "0") == "1"; VK = [575., 600., 625., 650.]
th = np.linspace(1e-3, 2 * math.pi - 1e-2, 20000); DEL = 4.5 * (th - np.sin(th)) ** 2 / (1 - np.cos(th)) ** 3 - 1; DLIN = 0.15 * (6 * (th - np.sin(th))) ** (2 / 3)
ag = np.logspace(math.log10(1 / 40), 0, 2000); Oma = OM / ag ** 3 / (OM / ag ** 3 + OL); DT = 5 / (1.5 * Oma); NEED = np.interp(DT, DEL, DLIN) * D0 / D(ag)
MMA = 4 * math.pi / 3 * (500. / HUB) ** 3 * RHOM * (1 + DT); REP = int(os.environ.get('NWT34_REPAIR', '2')); EC = (350. if REP == 0 else 500.) / HUB
def kick(L, vk, seed=0, rule="E"):
    rng = np.random.default_rng([66, L.rng_seed, seed]); N = L.N; u = rng.random((8, N)); mm = np.full(N, 1e12)
    for _ in range(8):
        T = np.clip(Sv(mm) - Sv(L.Mt), 0, None); tau = T * np.sin(.5 * math.pi * u[0]) ** 2; top = L.d0 + np.sqrt(-2 * tau * np.log(u[1])); i = len(ag) - np.searchsorted(NEED[::-1], top); ok = i < len(ag); a = ag[np.minimum(i, len(ag) - 1)]; mm = np.interp(a, ag, MMA)
    m = np.maximum(M_of_S(Sv(L.Mt) + tau), mm); ok &= ~((L.Mt < mm) & (T <= 0)); z = 1 / a - 1; t = t_of_a(a); t = t - np.log(u[5]) / (10 * H0 * E(z)); Mm = np.interp(t, L.t, L.M2); small = m < 0.5 * Mm
    small |= (Mm < mm) & (m < L.Mt * 0.5)
    ve = np.sqrt(G * m / np.hypot(r200(m, z), EC * a)); vs = vout(vk, m, z, rule, "edge", 2 * u[2] - 1, vlump=ve)
    return dict(vk=vk, tk=np.where(ok, t, 1e30), vsub=vs, mode=np.where(small, 2, 1).astype(np.int32), mu=2 * u[3] - 1, cph=np.cos(2 * math.pi * u[4]))
def one(M0, seeds=tuple(range(5, 21)), N=5000, rule="E"):
    c = CAL[min(CAL, key=lambda k: abs(math.log(float(k) / M0)))]; R = 1000. / HUB; ms = []; out = []
    for sd in seeds:
        L = Lump(M0, seed=sd, N=N, k0=c["k0"], p=c["p"], q=c["q"], epsc=EC, galaxy=False)
        if REP == 2: L.live(); L.ref = L.run(table=True); L.R2, L.M2 = L.track(L.ref["tab"], 1.); ref = L.cum(L.ref["M"][0], R); ms.append(ref * (1 + QB) * HUB)
        else: L.prepare(); ref = L.cum(L.ref["M"][0], R); ms.append((ref + L.cum(L.MbO[0], R)) * HUB)
        row = []
        for v in VK:
            k = kick(L, v / 3 if MUT else v, rule=rule)
            if REP == 2: k["mode"][L.ncold:] = 0
            r = L.run(**k); row.append(L.cum(r["M"][0], R) / ref)
        out.append(row)
    return np.mean(ms), np.mean(out, 0), np.std(out, 0)
if __name__ == "__main__":
    d = json.load(open(os.path.join(REPO, "real_research/dark_sector_2026/L388_linear_gate_pooled_results.json")))["numbers"]; mh = np.concatenate([d["halos"][s]["M_lt_1Mpc_h"] for s in d["halos"]]); B = [(6e13, 1e14), (1e14, 1.5e14), (1.5e14, 2.5e14), (2.5e14, 1e17)]
    med = [float(np.median(mh[(mh >= a) & (mh < b)])) for a, b in B]; rec = np.array([[list(d["retention_by_mass"][f"v{int(v)}"].values())[i][0] for i in range(4)] for v in VK]); rule = sys.argv[1] if len(sys.argv) > 1 else "E"
    from multiprocessing import Pool
    with Pool(int(os.environ.get("NP34", "2"))) as pool: P = pool.starmap(one, [(m, tuple(range(5, 21)), 5000, rule) for m in (1.3e14, 1.6e14, 2e14, 2.4e14, 3e14, 4e14, 5.5e14, 7e14, 9e14)], chunksize=1); lm = np.log([p[0] for p in P])
    for p in P: print("M(<1 Mpc/h) %.2e Msun/h kept" % p[0], np.round(p[1], 3), "error of the mean", np.round(p[2] / 4, 3))
    mod = np.array([[np.interp(math.log(x), lm, [p[1][j] for p in P]) for x in med] for j in range(4)]); ok = np.abs(mod - rec) <= 0.10
    print("bin medians", ["%.2e" % x for x in med])
    for j, v in enumerate(VK): print(f"v_k {v:g}: lane", np.round(mod[j], 2), "L388", np.round(rec[j], 2), "diff", np.round(mod[j] - rec[j], 3))
    print(f"C6 {'MUTATE ' if MUT else ''}rule {rule} repairs {REP}: {ok.sum()} of 16 within 0.10, worst {np.abs(mod-rec).max():.4f} -> {'PASS' if ok.all() else 'FAIL'}")
    json.dump(dict(median_mass=med, lane=mod.tolist(), L388=rec.tolist(), passed=bool(ok.all())), open(os.path.join(HERE, "cache", f"l388_{rule}{'_MUTATE' if MUT else ''}_rep{REP}.json"), "w")); sys.exit(int(not ok.all()))
