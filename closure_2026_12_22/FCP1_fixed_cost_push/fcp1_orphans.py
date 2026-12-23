"""FCP1 addendum: FCP1's fall on OPR12's lists of pairs, scored in the sky as it is, with orphans as fast as others, and without their pairs. ADDENDUM_LOST_HALOS.md.
python3 -B fcp1_orphans.py -> fcp1_orphans.out, .json. Information only; no vote; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, tempfile; sys.dont_write_bytecode = True; ME_ = os.path.dirname(os.path.abspath(__file__)); sys.argv = ["x"]; sys.path[:0] = [ME_, os.path.join(os.path.dirname(ME_), "OPR12_what_the_clock_verdicts_assume")]
import fcp1_pairs as F; sys.argv = ["x"]; import opr12_pairs as O; import numpy as np; from concurrent.futures import ProcessPoolExecutor; KP, ML, WS, FT, SKY = O.KP, O.ML, O.WS, O.FT, O.SKY; YS = (.03, .04, .05, .065, .08, .10, .13, .185); KEEP = os.path.join(os.path.dirname(F.KEEP), "orphans"); os.makedirs(KEEP, exist_ok=True); LG = []; BAD = 0; AL0 = KP.ALPHA; EX0 = KP.EXT
def P(s=""): print(s, flush=True); LG.append(s)
def ck(ok, s):
    global BAD; BAD += not ok; P(("PASS " if ok else "FAIL ") + s)
path = lambda f, n, y, al, sh: f"{KEEP}/{f}_{n.replace(' ', '-')}_{y:g}_{al:g}_{sh}.json"
def move(j):
    f, nm, y, al, sh = j; p = path(*j)
    if os.path.exists(p): return
    z = np.load(O.ST + "/prep.npz"); T = {k: z[k] for k in ("r", "v", "l1", "l2", "M1", "M2", "Rv1", "Rv2")}; T = dict(T, M1=T["M1"] * al, M2=T["M2"] * al, Rv1=T["Rv1"] * al ** (1 / 3), Rv2=T["Rv2"] * al ** (1 / 3)); o = dict(WS.FR[nm]); b = o.pop("back", False); T = ML.run(T, O.T8, dt=.004, back=True) if b else T; q = F.runF(T, O.T8, y, f, sh, **o)
    out = {s: [ML.widths(ML.project(t, seed=5 if k == 0 else 4 + k))[0][0].tolist() for k in WS.SD] for s, t in O.tabs(q, z["o"]).items()}; json.dump(out, open(p + ".tmp", "w")); os.replace(p + ".tmp", p)
JM = [(f, n, y, 1., sh) for sh in ("main", "strict") for y in YS for f in FT for n in WS.FR] + [(f, "main", y, al, sh) for sh in ("main", "strict") for y in YS for _, al, _e in AL0 for f in FT]
if __name__ == "__main__":
    with ProcessPoolExecutor(int(os.environ.get("NPROC", 6))) as ex: list(ex.map(move, JM))
    none = lambda n, al, s: json.load(open(f"{O.ST}/mv/canonical_{n.replace(' ', '-')}_none_0_{al:g}.json"))[s]; rd = lambda *a: json.load(open(path(*a[:-1])))[a[-1]]; Z = np.load(os.path.join(EX0, "wgh1", "score.npz")); S = np.load(O.ST + "/sky.npz")["w"]; r = [float(l.split(":")[1]) for l in open(O.HERE + "/opr12_score.out") if l.startswith("model light")][0]; LI = json.load(open(ME_ + "/fcp1_light_real.json"))["light"]; C = {f: json.load(open(ME_ + "/fcp1_rest.json"))[f]["C"] for f in FT}; old = {"main": json.load(open(ME_ + "/fcp1_pairs_run.json")), "strict": json.load(open(ME_ + "/fcp1_pairs_strict.json"))}; out = {}; word = lambda t: "OPEN" if t < 3 else "ONLY STRAINED" if t < 5 else "SHUT"; KW = dict(canonical=(3.36, 2.27, .49), alt=(4.09, 3.02, 2.08)); P("y0: " + " ".join(f"{y:g}" for y in YS) + f"; model light of the pairs without orphans over with (OPR12) {r:.4f}")
    for wn, AW in (("FCP1's weight", AL0), ("WGH2's joined weight", (("main", .8784, .1114), ("blindalpha", .874, .098)))):
        for i, s in enumerate(SKY):
            D = Z["D"].copy(); D[:, :, 0] += np.log(S[:, :, 0]) - np.log(S[:, :, i]); p = np.array(Z["p"], float)
            for a, n in enumerate(WS.FR): p[:, a, 0] = np.array(none("back first" if n == "back first" else "main", 1., s))
            d = tempfile.mkdtemp(); os.makedirs(d + "/wgh1"); np.savez(d + "/wgh1/score.npz", D=D, p=p); KP.EXT = d; fac = 1 / r if s == "OUT" else 1.; KP.ALPHA = tuple((n, al * fac, er) for n, al, er in AW); a_, e_ = KP.ALPHA[0][1:]; nn = [WS.score(D[0, k, 0], D[0, k, 1], np.zeros(4), .5 * math.log(a_), .5 * e_ / a_) for k in WS.SD]; ck(max(nn[0], np.mean(nn[1:])) < 3, f"{wn}, {s}: no clock at all, main row {nn[0]:.2f}, other draws {np.mean(nn[1:]):.2f}")
            for sh in ("main", "strict"):
                for f in FT:
                    g = []
                    for y in YS:
                        R = {(f, n, y, 1., sh, False): rd(f, n, y, 1., sh, s) for n in WS.FR}
                        for (_, a0, _e), (_, a1, _e1) in zip(AL0, KP.ALPHA): R[f, "main", y, a1, sh, False] = rd(f, "main", y, a0, sh, s); R["canonical", "main", None, a1, 0, False] = none("main", a0, s)
                        g.append(KP.grade(R, f, y, sh)[0][0])
                    l = [LI[f][f"{y:g}"] for y in YS]; t = np.hypot(l, g); k = int(t.argmin()); out[f"{wn}|{s}|{sh}|{f}"] = dict(pairs=g, T=t.tolist(), best=float(t[k]), y0=YS[k], T3=math.hypot(t[k], C[f]))
                    if s == "ASIS" and wn[0] == "F": q = [old[sh]["S"][f"{f}|{sh}"][old[sh]["y0"].index(y)] for y in YS]; ck(max(abs(np.array(q) - g)) < .1, f"{sh}, {f}: the sky as it is returns FCP1's pair scores, largest difference {max(abs(np.array(q) - g)):.3f}")
            KP.EXT, KP.ALPHA = EX0, AL0
        P(f"\n{wn}; three skies: as it is, orphans fast, orphan pairs out")
        for sh in ("main", "strict"):
            for f in FT:
                q = [out[f"{wn}|{s}|{sh}|{f}"] for s in SKY]
                for s, x in zip(SKY, q): P(f"  {sh}, {f}, {s}: pairs " + " ".join(f"{v:.2f}" for v in x["pairs"]) + "; with light " + " ".join(f"{v:.2f}" for v in x["T"]))
                w = [word(x["best"]) for x in q]; n = (w[1] != w[0]) + (w[2] != w[0]); P(f"{'FROZEN ROW' if sh == 'main' else 'strict row'} {f}: " + ", ".join(f"{x['best']:.2f} {y} (y0 {x['y0']:g})" for x, y in zip(q, w)) + f" -> {('DOES NOT REST', 'LEANS', 'RESTS')[n]} on the lost halos; with clusters " + " ".join(f"{x['T3']:.2f}" for x in q) + ("; more than 1 below KWH1 in the same sky: " + " ".join("yes" if x["best"] < k - 1 else "no" for x, k in zip(q, KW[f])) if wn[0] == "F" else ""))
    json.dump(out, open(ME_ + "/fcp1_orphans.json", "w"), indent=0); P("ALL PASS" if not BAD else f"{BAD} FAIL"); P("No vote. Termination line: FCP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(ME_ + "/fcp1_orphans.out", "w").write("\n".join(LG) + "\n"); sys.exit(BAD > 0)
