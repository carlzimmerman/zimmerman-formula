"""CKP1 ROOM, controls of the light. (1) Halos WITHOUT the law, given about the same freedom: ordinary halos with one concentration factor for all, and bare galaxies in a power law from 5 kpc with one slope for all.
(2) Made-up skies with ordinary halos as truth and the measured noise: how much better does the free family fit by chance? python3 -B room_control.py rivals | twin | mocks SEED -> room_control_*.out, .json"""
from room_light import *; import room_light as RL; from clf5_lib import nf, gN; HERE = RL.HERE
if __name__ == "__main__":
    mode = sys.argv[1]; D = Data(); CO = CP["CO"]; c = D.c
    if mode == "rivals":
        CF = (.35, .5, .7, 1., 1.4, 2.); GP = (1.5, 1.75, 2., 2.25, 2.5); star = rav((1 / np.pi / PF ** 2 / 1e6)[None])[0]
        def nfwc(f): return np.array([rav(np.array([(lambda M, cc: M / nf(cc) * gN(PF / (RV12 * (M / 1e12) ** (1 / 3) / cc)) / np.pi / PF ** 2 / 1e6)(y * 10 ** l, float(cM(y * 10 ** l)) * f) for y in YF])) for l in LMg])
        NC = {f: nfwc(f) for f in CF}; PL = {g: np.array([rav((outer(5., rend(10 ** l), g) * 10 ** l / np.pi / PF ** 2 / 1e6)[None])[0] for l in LB]) for g in GP}
        EX = {k: v for k, v in ({**ROWS(c), **{k: EXTRA(c)[k] for k in ("old sky", "fresh sky", "red", "blue")}}).items()}; J = {}; Q = json.load(open(HERE + "/room_light_real.json"))["rows"]
        for nm, o in EX.items():
            B = [D.bin(b, 0, o.get("sel"), o.get("src", "0.2"), o.get("scat", .15)) for b in range(NB)]; r = o.get("r", V); F = Fit([x["y"] for x in B], [inv(x["C"], x["n"], r) for x in B], r, CO[o.get("co", 0)], o.get("sA", .15)); m = {}
            for f in CF: m[f"NFW, concentration times {f:g}"] = [NG[:, None, None] * ((x["h"] * 10 ** LMg).sum(1) * star) + np.einsum("rm,mxr->xr", x["h"], NC[f])[None] for x in B]
            for g in GP: m[f"power law {g:g} from 5 kpc"] = [NG[:, None, None] * ((x["h"] * 10 ** LMg).sum(1) * star) + YG[None, :, None] * np.array([(x["h"].T * PL[g][k:k + NM]).sum(0) for k in range(33)])[:, None] for x in B]
            d = {k: F(v, True) for k, v in m.items()}; J[nm] = {k: v["chi2"] for k, v in d.items()}; a = min((k for k in d if k[0] == "N"), key=lambda k: d[k]["chi2"]); b = min((k for k in d if k[0] == "p"), key=lambda k: d[k]["chi2"]); w = {f: min((v["chi2"], k) for k, v in Q[f][nm]["R"].items()) if nm in Q[f] else None for f in FT}
            P(f"{nm}: {a}: {d[a]['chi2']:.1f} by bin {np.round(d[a]['bin'], 1).tolist()} (times 1: {d['NFW, concentration times 1']['chi2']:.1f}); {b}: {d[b]['chi2']:.1f} by bin {np.round(d[b]['bin'], 1).tolist()}; best law core {w}")
        json.dump(J, open(HERE + "/room_control_rivals.json", "w"), indent=0)
    elif mode == "twin":                                          # the same free halo with an ordinary (NFW) core in place of the law's: equal number of free numbers
        YC = np.geomspace(4, 200, 33); GT = (0., 2., 2.5, 3.); star = rav((1 / np.pi / PF ** 2 / 1e6)[None])[0]; lb13 = LMg + math.log10(1.3); K_ = 1 / np.pi / PF ** 2 / 1e6; EX = {k: v for k, v in ({**ROWS(c), **{k: EXTRA(c)[k] for k in ("old sky", "fresh sky", "red", "blue")}}).items() if k in ("main", "without rings beyond 400 kpc", "old sky", "fresh sky", "red", "blue")}; core, out = {}, {}
        for R in R1S:
            z = np.zeros((len(LMg), 33, NR))
            for i, l in enumerate(LMg): Mh = YC * 10 ** l; cc = cM(Mh); rs = RV12 * (Mh / 1e12) ** (1 / 3) / cc; z[i] = rav(((Mh / nf(cc))[:, None] * ball(PF / R, np.clip(R / rs, .0101, 59))) * K_)
            core[R] = z
            for g in GT[1:]: out[R, g] = np.array([rav((outer(R, rend(10 ** l), g) * 10 ** l * K_)[None])[0] for l in lb13])
        for nm, o in EX.items():
            B = [D.bin(b, 0, o.get("sel"), o.get("src", "0.2"), o.get("scat", .15)) for b in range(NB)]; r = o.get("r", V); F = Fit([x["y"] for x in B], [inv(x["C"], x["n"], r) for x in B], r, CO[0], .15); d = {}
            for R in R1S:
                for g in GT: y = YG if g else YG[:1]; m = [(1.3 * (x["h"] * 10 ** LMg).sum(1) * star)[None, None] + np.einsum("rm,mxr->xr", x["h"], core[R])[:, None] + (y[None, :, None] * (x["h"].T * out[R, g]).sum(0) if g else 0.) for x in B]; d[f"{R:g}|{g:g}"] = F(m, True)
            k = min(d, key=lambda k: d[k]["chi2"]); v = d[k]; P(f"{nm}: ordinary core to R1 with free outer charge, best {v['chi2']:.1f} at R1|slope {k}, halo over star mass {[round(float(YC[int(np.argmin(abs(NG - n)))]), 1) for n in v['N']]}, outer {[round(float(YG[j]), 1) for j in v['X']]}; by R1 " + ", ".join(f"{R:g}: {min(d[q]['chi2'] for q in d if q.startswith(f'{R:g}|')):.1f}" for R in R1S))
    else:
        sd = int(sys.argv[2]); rng = np.random.default_rng(sd); B = [D.bin(b, 1) for b in range(NB)]; ft = "canonical"; S_ = [(R, u, g) for u in RULES for R in R1S for g in (0., 2., 2.5, 3.)]; M = {s: [rmodel(ft, *s, B[b]["h"]) for b in range(NB)] for s in S_}; MO = [model("ORD", None, None, B[b]["h"]) for b in range(NB)]; i0 = int(round(math.log10(1.3 / .7) / DN)); iy = [int(np.argmin(abs(np.log(YF * (B[b]["h"][5] * 10 ** LMg).sum() / OWN[b])))) for b in range(NB)]; tr = [MO[b][i0, iy[b]] + CO[0][b] for b in range(NB)]; LC = [np.linalg.cholesky(x["C"]) for x in B]; out = []
        for _ in range(40):
            y, W = [], []
            for b, x in enumerate(B): n = x["n"]; y.append(tr[b] + LC[b] @ rng.normal(size=NR)); g = rng.normal(size=(n - 1, NR)) @ LC[b].T; W.append(inv(g.T @ g / (n - 1), n, V))
            F = Fit(y, W, V, CO[0]); o = F(MO); v = {s: F(M[s]) for s in S_}; k = min(v, key=v.get); out.append((o, v[k], v[100., "FIXED", 2.], nm_(k)))
        d = np.array([a[0] - a[1] for a in out]); e = np.array([a[0] - a[2] for a in out]); P(f"40 skies with ordinary halos as truth, seed {sd}: chi-square of ordinary {np.mean([a[0] for a in out]):.1f}; ordinary less best free: middle {np.median(d):.1f}, 90 per cent below {np.percentile(d, 90):.1f}, largest {d.max():.1f}; ordinary less FIXED 100 slope 2: middle {np.median(e):.1f}, largest {e.max():.1f}; above 9 in {(d > 9).sum()}, above 20.9 (the real sky) in {(d > 20.9).sum()}")
        json.dump(out, open(f"{HERE}/room_control_mocks_{sd}.json", "w"))
    P("Termination line: " + END); open(f"{HERE}/room_control_{mode}{'' if mode != 'mocks' else '_' + sys.argv[2]}.out", "w").write("\n".join(LG) + "\n")
