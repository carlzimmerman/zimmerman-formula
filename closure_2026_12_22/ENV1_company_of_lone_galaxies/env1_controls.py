#!/usr/bin/env python3
"""ENV1 controls (section 7), before any real lone galaxy's company is read. made N: one sky made from the box (seeds 1 to 4 teach how lent redshifts enter LIP1's clause, seeds 11 to 18 are the tests); join: controls 1 to 3; join MUTATE: control 5, must fail.
nice -n 10 python3 -B env1_controls.py made N | join [MUTATE]. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import pickle, warnings
from env1_lib import *
warnings.filterwarnings("ignore", message="Mean of empty slice"); np.seterr(invalid="ignore", divide="ignore")
TEACH, TEST, FL = (1, 2, 3, 4), tuple(range(11, 19)), ("10.0", "10.4"); MUT = "MUTATE" in sys.argv; put = lambda o, n: pickle.dump(o, open(os.path.join(CA, n), "wb")); get = lambda n: pickle.load(open(os.path.join(CA, n), "rb"))
def lent_table(f): return lentab([get(f"made_{s}.pkl")["lent"][f] for s in TEACH])
def with_places(d, c, n, rng):
    """the same catalogue with n random places in it that carry redshifts and masses of the candidates c and are nobody's neighbour"""
    R = randoms(Z["mask"], n, rng); k = rng.choice(c, n); e = dict(ra=np.r_[d["ra"], R[:, 0]], de=np.r_[d["de"], R[:, 1]], z=np.r_[d["z"], d["z"][k]], lm=np.r_[d["lm"], d["lm"][k]], ms=np.r_[d["ms"], np.zeros(n, bool)]); return e, np.arange(len(d["z"]), len(d["z"]) + n)
def made(s):
    d = mocksky(s); np.savez(os.path.join(CA, f"mock_{s}.npz"), **{k: d[k] for k in ("ra", "de", "z", "lm", "ms", "r")}); o = dict(ct=share(unit(d["ra"], d["de"]), d["ms"], np.random.default_rng(3)), n=len(d["z"]), nreal=d["nreal"], ms=d["ms"].mean())
    if s in TEACH: o["lent"] = {f: lentz(d, skycat(d, f)[1]) for f in ("10.0", "10.4", "9.6")}
    else:
        for f in FL:
            S = Sky(d, f, seed=s); A = Sky(d, f, rule=False, allow=False, seed=s, nr=2); e, L = with_places(d, S.cand, 40000, np.random.default_rng([5, s])); o[f] = dict(S=S, lit=Sky(d, f, allow=False, seed=s), A=A, R=Sky(e, f, lenses=L, allow=False, seed=s), cz=d["z"][S.cand], cl=d["lm"][S.cand])
    put(o, f"made_{s}.pkl")
def half(s):
    """control 2: half of the neighbours of sky s, half of an independent one: every excess is halved"""
    d, e = (dict(np.load(os.path.join(CA, f"mock_{x}.npz"))) for x in (s, TEST[(TEST.index(s) + 1) % len(TEST)])); r = np.random.default_rng([7, s]); a, b = r.random(len(d["z"])) < .5, r.random(len(e["z"])) < .5; nb = {k: np.r_[d[k][a], e[k][b]] for k in ("ra", "de", "z", "lm", "ms")}; put({f: Sky(d, f, nb=nb, seed=s) for f in FL}, f"half_{s}.pkl")
def rand(s, t=0):
    """control 3 again, five times as many random places, new draws (DEPARTURES 18); t 1, 2, 3: three more draws (DEPARTURES 19)"""
    d = dict(np.load(os.path.join(CA, f"mock_{s}.npz"))); o = {}
    for f in FL: e, L = with_places(d, skycat(d, f)[1], 200000, np.random.default_rng([55, s] if t == 0 else [55, s, t])); o[f] = Sky(e, f, lenses=L, allow=False, seed=500 + s + 100 * t, nr=3)
    put(o, f"rand_{s}{f'_{t}' if t else ''}.pkl")
def join():
    out = []; P = lambda t="": (print(t, flush=True), out.append(str(t))); t0 = time.time(); bad, part = [], []; M = {s: get(f"made_{s}.pkl") for s in TEST}; P(f"ENV1 controls{' MUTATE (Mpc/h read as Mpc)' if MUT else ''}, on {len(TEST)} skies made from the box and on random places. Main count: neighbours weighted by mean halo mass, 1000 km/s. A_in 0.3 to 1 Mpc, A_out 1 to 3 Mpc")
    P("made skies: share of measured redshifts by separation " + " ".join(f"{x:.3f}" for x in np.mean([M[s]["ct"] for s in TEST], 0)) + " | real " + " ".join(f"{x:.3f}" for x in Z["ct"])); RNG = (("A_in", IN_), ("A_out", OUT_))
    for f in FL:
        cz, cl = (np.concatenate([M[s][f][k] for s in TEST]) for k in ("cz", "cl")); D = [Side(f, a, Fmock(), sc=Z["SC10.0"]) for a in range(3)]; B = [Box(x, cz, cl, lent=lent_table(f)) for x in D]; BL = [Box(x, cz, cl, lent=lent_table(f), allow=False) for x in D]; BA = [Box(x, cz, cl, rule=False, allow=False) for x in D]
        P(f"\nfloor {f}. lone lenses per made sky {np.mean([M[s][f]['S'].n for s in TEST], 0).astype(int).tolist()}, in the box {sum(b.n.sum(1) for b in B).astype(int).tolist()}; turned down by the rule {np.mean([M[s][f]['S'].info['veto'] for s in TEST]):.3f}, box {np.mean([b.info['veto'] for b in B]):.3f}; by the clause {np.mean([M[s][f]['S'].info['clause'] for s in TEST]):.3f}, box {np.mean([b.info['clause'] for b in B]):.3f}; satellites among the box's lone lenses {np.round(np.mean([b.sat for b in B], 0), 3).tolist()}")
        for tag, key, bx in (("lone, main", "S", B), ("lone, forbidden neighbours counted in the random part", "lit", BL), ("all galaxies", "A", BA), ("control 2, half the excess", "half", B)):
            if key == "half" and MUT: continue
            Eb, Db = boxE(bx), boxdraws(bx); H = {s: get(f"half_{s}.pkl")[f] for s in TEST} if key == "half" else {s: M[s][f][key] for s in TEST}
            for w, wn in enumerate(("weighted", "plain")):
                for rn, r in RNG:
                    x = [ratio(H[s].E(), Eb, H[s].draws(), Db, r, w) for s in TEST]; a = np.array([y[0] for y in x]); m, e = np.nanmean(a), np.nanstd(a, ddof=1) / np.sqrt(np.isfinite(a).sum()); pb_ = np.nanmean([y[2] for y in x], 0); aim = .5 if key == "half" else 1.; t = ""
                    if key in ("S", "half") and w == 0: ok = abs(m - aim) <= .05; t = "PASS" if ok else "FAIL"; bad += [] if ok else [(f, key, rn)]
                    P(f"   {tag}, {wn}, {rn}: {m:.3f} +- {e:.3f} (one sky scatters by {np.nanstd(a, ddof=1):.3f}, its own error says {np.nanmean([y[1] for y in x]):.3f}); by lens mass {np.round(pb_, 2).tolist()} {t}")
        if MUT: continue
        Eb = boxE(B)
        for rn, r in RNG:
            for tg, HH in (("first draw, 40,000 places a sky", [M[s][f]["R"] for s in TEST]), ("second draw, 200,000", [get(f"rand_{s}.pkl")[f] for s in TEST]), *((f"draw {t + 2}, 200,000", [get(f"rand_{s}_{t}.pkl")[f] for s in TEST]) for t in (1, 2, 3))):
                z = np.array([H.E()[0][:, r].sum(1) for H in HH]); m = z.mean(0); e = z.std(0, ddof=1) / np.sqrt(len(TEST)); j = z @ (1 / e ** 2) / (1 / e ** 2).sum(); mj, ej = j.mean(), j.std(ddof=1) / np.sqrt(len(TEST)); ok = abs(mj) < 2 * ej; bad += [] if ok else [(f, "random " + tg, rn)]; P(f"   control 3, random places in made skies, {tg}, {rn}: joined {mj:+.3f} +- {ej:.3f} {'PASS' if ok else 'FAIL'}; by lens mass {np.round(m, 3).tolist()} +- {np.round(e, 3).tolist()}{'' if (np.abs(m) < 2 * e).all() else ' (one bin beyond 2 errors)'} (lone lenses in the box {np.round(Eb[0][:, r].sum(1), 2).tolist()})"); part.append(z)
            z = np.mean(part[-4:], 0); q = z.mean(0) / Eb[0][:, r].sum(1); P(f"   control 3, the four large draws together, {rn}: {np.round(z.mean(0), 3).tolist()} +- {np.round(z.std(0, ddof=1) / np.sqrt(len(TEST)), 3).tolist()}, share of the lone lenses' excess {np.round(q, 3).tolist()}")
        d = real(); e, L = with_places(d, skycat(d, f)[1], 200000, np.random.default_rng(99)); S = Sky(e, f, lenses=L, allow=False, nr=3)
        for rn, r in RNG: x = S.E()[0][:, r].sum(1); y = S.draws()[:, 0][:, :, r].sum(2).std(0); ok = (np.abs(x) < 2 * y).all(); bad += [] if ok else [(f, "random real", rn)]; P(f"   control 3, random places in the real sky, {rn}: excess {np.round(x, 3).tolist()} +- {np.round(y, 3).tolist()} {'PASS' if ok else 'FAIL'}")
        P("   share of each ring inside the footprint, made sky / box: " + " ".join(f"{x:.3f}/{y:.3f}" for x, y in zip((M[11][f]["S"].DR.sum(2) / M[11][f]["S"].nR.sum(1)[None, :, None] / M[11][f]["S"].X)[1, 1], B[0].cov[1])))
    P(f"\nfailed: {bad}   [{time.time() - t0:.0f} s]"); open(os.path.join(HERE, f"env1_controls_A1{'_MUTATE' if MUT else ''}.out"), "w").write("\n".join(out) + "\n"); sys.exit(1 if bad else 0)
if __name__ == "__main__": {"made": lambda: made(int(sys.argv[2])), "half": lambda: half(int(sys.argv[2])), "rand": lambda: rand(int(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 0), "join": join}[sys.argv[1]]()
