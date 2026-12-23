"""CKP1 ROOM, lone pairs. WGH1's draws, rows and score; the push has no range of its own. See board/ROOM.md PLAN.
A setting is (foot, kind, R1, q): kind 'all' = the share q of all charge inside the pair's distance pushes (held part: rule 6's, WGH1's own row at q 1);
'FIXED' / 'SCALED' = the share q of the law's charge inside R1 (held part: the law's inside R1). Ordinary mass 1.3 times the stars, as WGH1; another N moves the law's charge as R1 does (FIXED: R1 times sqrt(N/1.3)).
python3 -B room_pairs.py time | known | run k n | grade -> pairs.jsonl (one line per job, kept), room_pairs_*.out"""
import os, sys, json, math, time; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(os.path.dirname(HERE)); ME = HERE
_a = sys.argv; sys.argv = ["x"]; sys.path[:0] = [os.path.join(UP, "CLF5_lone_galaxies_weigh_the_clock")]; import clf5_pairs as C5; sys.argv = _a
from clf5_pairs import *; HERE = ME; END = "CKP1 ROOM; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
STO = HERE + "/pairs.jsonl"; MP = 5e10; lawX = lambda x: -.5 + np.sqrt(.25 + x * x); Z = np.load(os.path.join(EXT, "wgh1", "score.npz")); DD, P0 = Z["D"], np.log(Z["p"])
x1 = lambda b, R, kind, f: R * (np.sqrt(b / MP) if kind == "SCALED" else 1.) / rM(b, f)
def runR(T, t, f, kind, R, q, ton=0., held=None, dt=.004, eps=5.):
    b1, b2 = 1.3 * 10 ** T["l1"], 1.3 * 10 ** T["l2"]; r, v = T["r"].copy(), T["v"].copy(); n = int(round(t / dt)); h = t / n * GYR
    if kind == "all": H1, H2, L1, L2 = m6(b1, f), m6(b2, f), None, None
    else: H1, H2 = lawX(x1(b1, R, kind, f)), lawX(x1(b2, R, kind, f)); L1, L2 = b1 * H1, b2 * H2
    def acc(r, i):
        d = np.sqrt((r * r).sum(1)); m1, m2 = np.maximum(menc(T["M1"], T["Rv1"], d), b1), np.maximum(menc(T["M2"], T["Rv2"], d), b2); p = m1 + m2
        if q and i * t / n >= ton - 1e-9:
            Q1, Q2 = m1 - b1, m2 - b2
            if L1 is not None: Q1, Q2 = np.minimum(Q1, L1), np.minimum(Q2, L2)
            if held is None: h1, h2 = np.minimum(H1, d * np.sqrt(A0K[f] / (G * np.maximum(Q2, 1e6)))), np.minimum(H2, d * np.sqrt(A0K[f] / (G * np.maximum(Q1, 1e6))))
            else: h1 = h2 = np.full(len(d), float(held))
            p = p - q * (Q1 * h2 / (1 + h2) + Q2 * h1 / (1 + h1))
        return r * (-G * p / (d * d + eps * eps) / d + ML.OL * ML.H0 ** 2)[:, None]
    a = acc(r, 0)
    for i in range(n): v += .5 * h * a; r += h * v; a = acc(r, i + 1); v += .5 * h * a
    return dict(T, r=r, v=v)
FRN = ("main", "held 3", "lag 0.5 Gyr", "back first"); DRN = list(WS.DR)
def job(j):
    """widths in 13 draws. j = foot, forecast row, kind, R1, q, weight"""
    f, nm, kind, R, q, al = j; T = ML.truepairs(); T = dict(T, M1=T["M1"] * al, M2=T["M2"] * al, Rv1=T["Rv1"] * al ** (1 / 3), Rv2=T["Rv2"] * al ** (1 / 3)); o = dict(WS.FR[nm]); b = o.pop("back", False)
    if b: T = ML.run(T, T8, dt=.004, back=True)
    z = runR(T, T8, f, kind, R, q, **o); return [ML.widths(ML.project(z, seed=5 if k == 0 else 4 + k))[0][0].tolist() for k in WS.SD]
def stored():
    o = {}
    if os.path.exists(STO):
        for l in open(STO):
            try: a, b = json.loads(l); o[tuple(a)] = b
            except ValueError: pass
    return o
def keep(j, v): open(STO, "a").write(json.dumps([list(j), v]) + "\n")
def jobs(s, full=True): f, kind, R, q = s; return [(f, n, kind, R, q, 1.) for n in (FRN if full else ("main", "lag 0.5 Gyr"))] + ([(f, "main", kind, R, q, al) for _, al, _e in ALPHA] if full else [])
BASE = [("canonical", "main", "all", 0., 0., al) for _, al, _e in ALPHA]
RG_ = (30., 50., 70., 100., 140., 200., 300.); QG_ = (.25, .5, .75, 1.)
SETS = [(f, "all", 0., q) for q in (.5, .25, .75) for f in FT] + [(f, "FIXED", R, 1.) for R in (100., 50., 200., 140., 70., 300.) for f in FT] + [(f, "SCALED", R, 1.) for R in (50., 100., 30., 200.) for f in FT] + [(f, "FIXED", R, .5) for R in (100., 200., 300.) for f in FT]      # two forecast rows each (main, lag 0.5 Gyr): the computer is crowded; the rows that decide get all six later
FULL = [(f, *x) for x in json.load(open(HERE + "/pairs_full.json")) for f in FT] if os.path.exists(HERE + "/pairs_full.json") else []
def grade(R, s, alphas=ALPHA, part=False, ring=1.):
    """KWH1's grade: weakest row, published draw or the mean of the others, over the halo weights; score beyond no slow fall"""
    f, kind, R_, q = s; i = FT.index(f); c = []; o0 = np.zeros(4)
    for nm, al, er in alphas:
        a, e = .5 * math.log(al), .5 * er / al; X = []; hv = not part and (f, "main", kind, R_, q, al) in R and BASE[0][:5] + (al,) in R
        for k in WS.SD:
            lp = {r: ring * (np.log(R[f, n, kind, R_, q, 1.][k]) - P0[i, r, 0, k]) for r, n in enumerate(FRN) if (f, n, kind, R_, q, 1.) in R and not (part and n not in ("main", "lag 0.5 Gyr"))}; N = [WS.score(DD[r, k, 0], DD[r, k, 1], o0, a, e) for r in range(len(DRN))]
            w = {**{n: (WS.score(DD[r, k, 0], DD[r, k, 1], lp[0], a, e), N[r]) for r, n in enumerate(DRN)}, **{n: (WS.score(DD[0, k, 0], DD[0, k, 1], lp[r], a, e), N[0]) for r, n in enumerate(FRN) if r and r in lp}}
            if hv: g = np.log(R[f, "main", kind, R_, q, al][k]) - np.log(R["canonical", "main", "all", 0., 0., al][k]); w["halos times alpha"] = (WS.score(DD[0, k, 0], DD[0, k, 1], g, a, e), N[0])
            X.append(pick(w))
        c += [(math.copysign(abs(X[0][2]) ** .5, X[0][2]), f"published draw, {X[0][0]}, {nm}"), (math.copysign(abs(np.mean([x[2] for x in X[1:]])) ** .5, np.mean([x[2] for x in X[1:]])), f"other draws, {nm}")]
    return min(c), c
if __name__ == "__main__":
    mode = sys.argv[1]; LG = []
    def P(s): print(s, flush=True); LG.append(s)
    if mode == "time": t = time.time(); T = ML.truepairs(); z = runR(T, T8, "canonical", "all", 0., 1.); t1 = time.time(); ML.widths(ML.project(z)); print(len(T["l1"]), "replay", t1 - t, "one draw", time.time() - t1)
    if mode == "known":
        o = stored(); bad = 0
        for f in FT:
            s = (f, "all", 0., 1.)
            for j in jobs(s) + BASE:
                if j not in o: v = job(j); keep(j, v); o[j] = v
            w = np.abs(np.log([o[f, n, "all", 0., 1., 1.] for n in FRN]) - P0[FT.index(f), :, 1]).max(); g = grade(o, s); bad += w > 1e-6; P(f"{'PASS' if w <= 1e-6 else 'FAIL'} {f}: q = 1 of all charge gives WGH1's stored widths at stiffness 0: largest difference {w:.1e} in ln; score beyond no slow fall {g[0][0]:.2f} ({g[0][1]}); from the two quick rows alone {grade(o, s, part=True)[0][0]:.2f}")
        open(HERE + "/room_pairs_known.out", "w").write("\n".join(LG) + "\nTermination line: " + END + "\n"); sys.exit(int(bad))
    if mode == "run":
        t = time.time(); o = stored(); J = BASE + [j for s in FULL for j in jobs(s)] + [j for s in SETS for j in jobs(s, False)]; J = [j for j in dict.fromkeys(J) if j not in o]; k, n = int(sys.argv[2]), int(sys.argv[3]); print(len(J), "to do", flush=True)
        for j in J[k::n]:
            if time.time() - t > 75: break
            keep(j, job(j))
        print("left about", len(J) - J[k::n].index(j) * n if J else 0)
    if mode == "verify":                                          # this lane's own integrator against LABEL's run of WGH1's program
        o = stored(); w = max(float(np.abs(np.log(job(j)) - np.log(o[j])).max()) for j in (("alt", "main", "all", 0., 1., 1.), ("canonical", "lag 0.5 Gyr", "all", 0., .5, 1.))); open(HERE + "/room_pairs_verify.out", "w").write(f"{'PASS' if w < 1e-6 else 'FAIL'} this program and WGH1's own, two jobs, 13 draws: largest difference in ln(width) {w:.1e}\nTermination line: " + END + "\n"); sys.exit(int(w >= 1e-6))
