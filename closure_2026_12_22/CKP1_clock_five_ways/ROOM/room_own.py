"""CKP1 ROOM, the second way to count: the pairs weigh only what the halos fitted to lone galaxies' light hold (main row, N and Y by star mass). Push: none, or the law's charge inside R1 at full strength. Control: ordinary halos of the mass light asks for, no push.
The model's speeds are taken as they are; the error of the weight, 0.127, is kept (KWH1's test 2). Two forecast rows. python3 -B room_own.py -> room_own.out, .json"""
from room_pairs import *; import room_pairs as RP; from clf5_lib import cM, nf; MID = np.array([10.5, 10.85, 11.1, 11.35]); RV = float(np.load(OUTD + "/company.npz")["RV12"]); LI = json.load(open(HERE + "/room_light_real.json")); el = lambda x: .5 + np.sqrt(.25 + x * x)
def halo(f, k, l):
    """ordinary mass, mass inside d (function), law's charge inside R1, held share"""
    q = LI["rows"][f]["main"]; q = q["ORD"] if k == "ORD" else q["R"][k]; N = np.exp(np.interp(l, MID, np.log(q["N"]))); Y = np.interp(l, MID, q["Y"]); m = 10 ** l; b = N * m
    if k == "ORD": Mh = Y * m; c = cM(Mh); rs = RV * (Mh / 1e12) ** (1 / 3) / c; return b, lambda d: b + Mh * nf(np.minimum(d, 6 * c * rs) / rs) / nf(c), 0 * b, m6(b, f)
    u, R, g = k.split("|"); g = float(g); R1 = float(R) * (np.sqrt(b / MP) if u == "SCALED" else np.ones_like(b)); rm, E = rM(b, f), 1000. * (b / MP) ** (1 / 3); e = 3 - g; F = (lambda z: np.log(z / R1)) if abs(e) < 1e-9 else (lambda z: z ** e - R1 ** e); H = el(R1 / rm) - 1
    return b, lambda d: b * el(np.minimum(d, R1) / rm) + b * Y * np.where(d > R1, F(np.clip(d, R1, E)) / F(E), 0.), b * H, H
def run(T, t, f, k, push, ton=0., dt=.004, eps=5.):
    (b1, M1, L1, H1), (b2, M2, L2, H2) = halo(f, k, T["l1"]), halo(f, k, T["l2"]); r, v = T["r"].copy(), T["v"].copy(); n = int(round(t / dt)); h = t / n * GYR
    def acc(r, i):
        d = np.sqrt((r * r).sum(1)); m1, m2 = M1(d), M2(d); p = m1 + m2
        if push and i * t / n >= ton - 1e-9: Q1, Q2 = np.minimum(m1 - b1, L1), np.minimum(m2 - b2, L2); h1, h2 = np.minimum(H1, d * np.sqrt(A0K[f] / (G * np.maximum(Q2, 1e6)))), np.minimum(H2, d * np.sqrt(A0K[f] / (G * np.maximum(Q1, 1e6)))); p = p - push * (Q1 * h2 / (1 + h2) + Q2 * h1 / (1 + h1))
        return r * (-G * p / (d * d + eps * eps) / d + ML.OL * ML.H0 ** 2)[:, None]
    a = acc(r, 0)
    for i in range(n): v += .5 * h * a; r += h * v; a = acc(r, i + 1); v += .5 * h * a
    return dict(T, r=r, v=v)
if __name__ == "__main__":
    LG = []; J = {}; T = ML.truepairs(); o0 = np.zeros(4); al, er = .876, .127; a, e = .5 * math.log(al), .5 * er / al; KS = sys.argv[1].split(",")
    p = HERE + "/room_own.json"; J = json.load(open(p)) if os.path.exists(p) else {}
    for k in KS:
        for f in FT:
            for push in ((0.,) if k == "ORD" else tuple(map(float, sys.argv[2].split(","))) if len(sys.argv) > 2 else (0., 1.)):
                key = f"{f};{k};{push:g}"
                if key in J: continue
                w = {}
                for n, ton in (("main", 0.), ("lag 0.5 Gyr", .5)):
                    if n != "main" and not push: continue
                    z = run(T, T8, f, k, push, ton); w[n] = [ML.widths(ML.project(z, seed=5 if s == 0 else 4 + s))[0][0].tolist() for s in range(5)]
                X = []
                for s in range(5):
                    lp = {n: np.log(v[s]) - P0[FT.index(f), FRN.index(n), 0, s] for n, v in w.items()}; N = [WS.score(DD[r, s, 0], DD[r, s, 1], o0, a, e) for r in range(len(DRN))]; X.append(pick({**{n: (WS.score(DD[r, s, 0], DD[r, s, 1], lp["main"], 0., e), N[r]) for r, n in enumerate(DRN)}, **{n: (WS.score(DD[0, s, 0], DD[0, s, 1], v, 0., e), N[0]) for n, v in lp.items() if n != "main"}}))
                c = [X[0][2], float(np.mean([x[2] for x in X[1:]]))]; sg = lambda y: math.copysign(abs(y) ** .5, y); d = np.array([75., 150., 275., 425.]); b, M, L, H = halo(f, k, np.full(4, 10.8)); z = np.mean([np.log(w["main"][s]) - P0[FT.index(f), 0, 0, s] for s in range(5)], 0); J[key] = dict(S=sg(min(c)), both=[sg(x) for x in c], speed=np.exp(z).tolist(), weight=(M(d) / np.maximum(menc(np.interp(10.8, np.sort(T["l1"]), np.sort(T["M1"])), np.interp(10.8, np.sort(T["l1"]), np.sort(T["Rv1"])), d), b)).tolist()); json.dump(J, open(p, "w"), indent=0)
    for k, v in J.items(): LG.append(f"{k}: score beyond no slow fall {v['S']:.2f} (published draw {v['both'][0]:.2f}, others {v['both'][1]:.2f}); speeds over the simulated ones by ring " + " ".join(f"{x:.2f}" for x in v["speed"]) + "; weight at 75, 150, 275, 425 kpc over the simulated halo's (log star mass 10.8) " + " ".join(f"{x:.2f}" for x in v["weight"]))
    print("\n".join(LG)); open(HERE + "/room_own.out", "w").write("\n".join(LG) + "\nTermination line: " + END + "\n")
