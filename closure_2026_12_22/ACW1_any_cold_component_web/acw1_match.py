#!/usr/bin/env python3
"""ACW1, step 4 (DEPARTURES 11, not in the frozen criteria): the cold component laid out to please the shear data themselves.
The graded readings weigh the bands in three fixed ways. Any single band can be hidden, so another trade between bands could suit the data better. Here the shear fit says which band hurts how much, the cold best for exactly that is found in every box and at every redshift, the fit is made again, and so on. The map kept is a mix of the old map and the new one (a mix of allowed colds is allowed), and a step only counts where the fit gets better.
At the end: a bound on how much lower any cold at all could bring chi^2 with the fit's other settings held (acw1_least.py's certificate with the fit's own slopes).
Extra kindness: the cold may hold bands anywhere above its least power, at levels fitted to the data (3 scales x 3 redshifts, and one level beyond z 1.5). Newton's web without a law gets the same freedom, so d = chi^2 with the law minus chi^2 without it, like for like.
    ACW1_OUT=<folder> python3 -B acw1_match.py <canonical|alt> [w=1.0] [steps=8] [free]    -> acw1_match_<foot>[_w..][_free][_web..].out, .json ; w = strength of the extra pull; web = whose ordinary matter (off, or canonicale0 = grown with the law on and no pull from the cold); seeds=1 one set of random numbers; smooth = ordinary matter smeared over 1 Mpc, law solved again; mock = data without noise (best fit of Newton's web in their place)
Information only; no word of the frozen criteria; footings never pooled; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math, json, time
sys.dont_write_bytecode = True
foot = sys.argv[1]; opt = lambda n, d: next((q[len(n) + 1:] for q in sys.argv if q.startswith(n + "=")), d); W = float(opt("w", "1.0")); STEPS = int(opt("steps", "8")); WEB = opt("web", "off"); SM = "smooth" in sys.argv; MOCK = "mock" in sys.argv; SEEDS = tuple(int(x) for x in opt("seeds", "12")); FREE = "free" in sys.argv; HERE = os.path.dirname(os.path.abspath(__file__)); D = os.environ["ACW1_OUT"]
import numpy as np, torch, warnings
from scipy.optimize import least_squares
warnings.filterwarnings("ignore"); np.seterr(all="ignore")
T1 = os.path.join(HERE, "../TTG1_three_theory_gates"); s_ = open(os.path.join(T1, "ttg1_shear.py")).read(); g = {"__name__": "sh", "__file__": os.path.join(T1, "ttg1_shear.py")}; old = sys.argv; sys.argv = ["x"]; exec(compile(s_[:s_.index("def mine(")], "ttg1_shear", "exec"), g); G = g["g"]; on, KK, Z = g["on"], g["KK"], g["Z"]
src = open(os.path.join(HERE, "acw1_least.py")).read(); src = src[:src.index("def bins():")]; LB = {}
for L in (250, 50): LB[L] = {"__name__": "l", "__file__": os.path.join(HERE, "acw1_least.py")}; sys.argv = ["x", "off", str(L), "128", "256", "1"]; exec(compile(src, "acw1_least", "exec"), LB[L])
sys.argv = old; OUT = []; t0 = time.time()
def P(s=""): print(s, flush=True); OUT.append(str(s))
KG = np.geomspace(0.02, 6.0, 40); lKG = np.log(KG); ZR = (0.25, 0.5, 1.0); AK = ("0.800", "0.667", "0.500"); zs = np.array([0.0, 0.25, 0.5, 1.0, 1.5, 5.0]); GI = np.clip(np.interp(np.log(KK), lKG, np.arange(40)), 0, 38.999); GJ = np.clip(np.interp(Z, zs, np.arange(6)), 0, 4.999); KN = np.log([0.15, 0.7, 3.0]); BOX = [(L, s) for L in (250, 50) for s in SEEDS]; REL = {}
PR = {}                                                                                             # the twelve problems of this footing (Newton's web)
for L, s in BOX:
    M = LB[L]
    for a in AK:
        z = np.load(os.path.join(D, f"maps_off_L{L}_N128_M256_s{s}_a{a}.npz")); T = lambda x: torch.tensor(x, device=M["DEV"]); Q = M["Grid"](128); one = np.ones(len(M["EDG"]) - 1); q0 = M["Least"](Q, T(M["FB"] * z["b"] + M["FC"] * z["c"]), one); PN = q0.R(q0.F_k); y = z if WEB == "off" else np.load(os.path.join(D, f"maps_{WEB}_L{L}_N128_M256_s{s}_a{a}.npz")); REL[L, s, a] = M["Least"](Q, T(y["b"]), one).R(T(y["b"])) / M["Least"](Q, T(z["b"]), one).R(T(z["b"])); q = M["Least"](Q, M["FB"] * T(y["bs" if SM else "b"]) - W * T(y[("us_" if SM else "u_") + foot]) * Q.k2 * float(z["a"]) / (1.5 * M["Om"]), PN); q.nrm0 = q.nrm.copy(); PR[L, s, a] = q
WT = {}
for L, s in BOX:
    k = PR[L, s, "0.500"].kb; lo, hi = (0.0 if L == 250 else 4 * 2 * math.pi / L), k[-1]; w = np.clip(np.log(KG / max(lo, 1e-9)) / 0.5, 0, 1) * np.clip(np.log(hi / KG) / 0.4, 0, 1); WT[L, s] = np.where((KG >= lo) & (KG <= hi), w, 0) + 1e-9 * (KG <= hi)                         # as acw1_words.py joins them
DEN = sum(WT.values()); IN = DEN > 1e-8
def levels(t): return np.array([np.interp(lKG, KN, t[3 * i:3 * i + 3]) for i in range(3)])                   # ln level at KG for the three redshifts
def table(Rb, t, bump=None):
    """ln R at KG: per box the cold's least power or the level, whichever is higher; joined over boxes"""
    lv = levels(t); o = np.zeros((3, 40))
    for i, a in enumerate(AK):
        for L, s in BOX:
            k = np.log(PR[L, s, a].kb); v = np.maximum(np.log(np.maximum(Rb[L, s, a], 1e-6)), np.interp(k, lKG, lv[i]))
            if bump is not None and bump[0] == (L, s, a): v = v.copy(); v[bump[1]] += bump[2]
            o[i] += WT[L, s] * np.interp(lKG, k, v)
        o[i] = np.where(IN, o[i] / np.maximum(DEN, 1e-30), lv[i])
    return np.vstack([o[0], o, np.full((2, 40), t[9])])
if MOCK: G["DAT"] = G["fit"](np.ones_like(KK), full=True)["model"]                                    # no noise: the data are replaced by the best fit of Newton's web
KEEP, S8, MU = G["KEEP"], G["S8"], G["MU"]; CH = np.linalg.cholesky(np.linalg.inv(G["COV"][np.ix_(KEEP, KEEP)]))
def res(p, Rb, bump=None):
    x, t = p[:9], p[9:]; R = np.exp(on(table(Rb, t, bump), GI, GJ)); r = CH.T @ (G["DAT"] - G["model"](x[:6], x[6], G["pmat"](x[8], x[7]), R))[KEEP]; return np.r_[r, x[:6] - MU, 0.0 if FREE else (x[8] - S8) / 0.02]
LO = np.r_[MU - 5, -6, 7.3, 0.4, np.full(10, math.log(0.05))]; HI = np.r_[MU + 5, 6, 8.3, 1.1, np.full(10, math.log(6.0))]
def fit(Rb, starts):
    b = None
    for p in starts:
        r = least_squares(res, np.clip(p, LO + 1e-6, HI - 1e-6), bounds=(LO, HI), args=(Rb,), x_scale=np.r_[np.ones(6), 0.3, 0.2, 0.02, np.full(10, 0.2)], diff_step=1e-3, ftol=1e-4, xtol=1e-5, max_nfev=40)
        if b is None or 2 * r.cost < b[0]: b = (2 * r.cost, r.x)
    return b
none = {k: np.zeros(len(q.nrm0)) for k, q in PR.items()}; P0 = np.r_[MU, 0.5, 7.8, S8, np.zeros(10)]; Pm = P0.copy(); Pm[6] = -0.5; plain = float((res(P0 * 1.0, none) ** 2).sum()); base = fit(none, (P0, Pm))
P(f"ACW1 match, {foot}, strength of the extra pull {W:g}{', amplitude of clumping free' if FREE else ''}, ordinary matter {WEB}{' smeared over 1 Mpc' if SM else ''}, random numbers {SEEDS}{', data without noise' if MOCK else ''}. Newton's web with every level free: chi^2 {base[0]:.1f} (416.5 without that freedom; {plain:.1f} at the start). Information only; kappa = 1/2, 5.41 and L* FITTED")
def power(q, C): q.nrm = q.nrm0; return q.R(q.F_k + q.G.F(C))
CC, cur = {}, {}
for (L, s, a), q in PR.items():                                                                      # start: flat weights; in the small boxes nothing asked below k 0.4 (the kindest of the graded readings)
    sb = np.where((q.kb > 0.4) | (L > 100), 1.0, 0.0); q.nrm = q.nrm0; q.run(sb / sb.sum(), its=200); CC[L, s, a] = q.C.clone(); cur[L, s, a] = power(q, q.C)
for (L, s, a), v in REL.items():
    if WEB != "off": P(f"   ordinary matter's own power over that in Newton's web, {L} Mpc, seed {s}, z {1 / float(a) - 1:.2f}: " + ", ".join(f"k {k:.2f}: {x:.2f}" for k, x in list(zip(PR[L, s, a].kb, v))[::3]))
best = fit(cur, (base[1],)); P(f"{time.time() - t0:.0f} s, start (weights of A_top, levels free): d {best[0] - base[0]:+.1f}")
sold, warm = {}, True
for step in range(STEPS):
    p = best[1]; lv = levels(p[9:]); c0 = float((res(p, cur) ** 2).sum()); newC = {}
    for (L, s, a), q in PR.items():
        i = AK.index(a); t = np.exp(np.interp(np.log(q.kb), lKG, lv[i])); r = cur[L, s, a]; act = r > t; sb = np.zeros(len(t))
        for b in range(len(t)):
            d = math.log(1.1 if act[b] else 1.3); dR = (0.1 * r[b] if act[b] else 0.3 * t[b]); sb[b] = max((float((res(p, cur, ((L, s, a), b, d)) ** 2).sum()) - c0) / dR, 0.0)
        sb = sb + 1e-3 * sb.max() + 1e-9; sb = sb * t; sb /= sb.sum(); sb = sb if (L, s, a) not in sold else 0.5 * sb + 0.5 * sold[L, s, a]; sb /= sb.sum(); sold[L, s, a] = sb; q.nrm = q.nrm0 * t
        q.run(sb, its=200, warm=warm); newC[L, s, a] = q.C.clone()
    tr = {}
    for gm in (1.0, 0.6, 0.35, 0.15): R = {k: power(PR[k], gm * newC[k] + (1 - gm) * CC[k]) for k in cur}; tr[gm] = (fit(R, (p,)), R)
    gm = min(tr, key=lambda x: tr[x][0][0]); better = tr[gm][0][0] < best[0]
    P(f"{time.time() - t0:.0f} s, step {step + 1}: d " + ", ".join(f"{v[0][0] - base[0]:+.1f} with {k:g} of the new cold" for k, v in tr.items()) + f"; best so far {min(best[0], tr[gm][0][0]) - base[0]:+.1f}")
    gain = best[0] - tr[gm][0][0]
    if better: best, cur = tr[gm]; CC = {k: gm * newC[k] + (1 - gm) * CC[k] for k in cur}
    json.dump(dict(foot=foot, w=W, free=FREE, base=base[0], d=best[0] - base[0], sigma8=float(best[1][8]), logT=float(best[1][7]), A=float(best[1][6]), levels=np.exp(best[1][9:]).tolist(), R={f"{L}|{s}|{a}": v.tolist() for (L, s, a), v in cur.items()}, k={str(L): PR[L, SEEDS[0], "0.500"].kb.tolist() for L in (250, 50)}), open(os.path.join(HERE, "acw1_match_" + foot + (f"_w{W:g}" if W != 1 else "") + ("_free" if FREE else "") + ("" if WEB == "off" else "_" + WEB) + ("_smooth" if SM else "") + ("_mock" if MOCK else "") + ("" if SEEDS == (1, 2) else "_s" + "".join(map(str, SEEDS))) + ".json"), "w"), indent=1)
    if best[0] - base[0] < 3 or (step >= 4 and gain < 0.5): break
p = best[1]; lv = levels(p[9:]); c0 = float((res(p, cur) ** 2).sum()); room = 0.0
for (L, s, a), q in PR.items():                                                                      # how much lower could any cold bring it, the fit's other settings held? chi^2 lies above its tangent, and the certificate bounds the tangent
    i = AK.index(a); t = np.exp(np.interp(np.log(q.kb), lKG, lv[i])); r = cur[L, s, a]; sl = np.array([max((c0 - float((res(p, cur, ((L, s, a), b, math.log(0.95))) ** 2).sum())) / (0.05 * r[b]), 0.0) if r[b] > t[b] else 0.0 for b in range(len(t))])
    if sl.sum() * r.max() < 0.02: continue
    S = sl.sum(); q.nrm = q.nrm0 * 0.01; o = q.run(sl / S + 1e-6, its=400, warm=True); room += max(float((sl * r).sum()) - S * (o["low"] + 1) / 100, 0.0)
P(f"{time.time() - t0:.0f} s, with the fit's other settings held no cold component at all brings chi^2 down by more than {room:.1f} from here, so d stays above {best[0] - base[0] - room:+.1f}")
f_ = os.path.join(HERE, "acw1_match_" + foot + (f"_w{W:g}" if W != 1 else "") + ("_free" if FREE else "") + ("" if WEB == "off" else "_" + WEB) + ("_smooth" if SM else "") + ("_mock" if MOCK else "") + ("" if SEEDS == (1, 2) else "_s" + "".join(map(str, SEEDS))) + ".json"); q_ = json.load(open(f_)); q_["room"] = room; json.dump(q_, open(f_, "w"), indent=1)
P("light's power over Newton's with the best cold found, z 0.5: " + ", ".join(f"k {k}: {math.exp(np.interp(math.log(k), lKG, table(cur, best[1][9:])[2])):.2f}" for k in (0.1, 0.3, 0.6, 1, 2)) + "; z 0.25: " + ", ".join(f"k {k}: {math.exp(np.interp(math.log(k), lKG, table(cur, best[1][9:])[1])):.2f}" for k in (0.1, 0.3, 0.6, 1, 2)))
P(f"best fit: sigma8 {best[1][8]:.3f}, log T {best[1][7]:.2f}, alignment {best[1][6]:.2f}; levels beyond z 1.5 {math.exp(best[1][18]):.2f}"); P(f"RESULT {foot} w {W:g}{' free' if FREE else ''} {WEB}{' smooth' if SM else ''}{' mock' if MOCK else ''} seeds {SEEDS}: the kindest cold found leaves d = {best[0] - base[0]:+.1f}")
open(os.path.join(HERE, "acw1_match_" + foot + (f"_w{W:g}" if W != 1 else "") + ("_free" if FREE else "") + ("" if WEB == "off" else "_" + WEB) + ("_smooth" if SM else "") + ("_mock" if MOCK else "") + ("" if SEEDS == (1, 2) else "_s" + "".join(map(str, SEEDS))) + ".out"), "w").write("\n".join(OUT) + "\n")
