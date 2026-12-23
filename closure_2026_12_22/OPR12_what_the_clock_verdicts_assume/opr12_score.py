"""OPR12 A1, last step: the scores in the three skies. python3 -B opr12_score.py [joined] -> opr12_score[_joined].out/.json (joined, after the fact: WGH2's weight of KiDS and DECADE together, .878 +- .111, blind .874 +- .098). Reads _external_data/opr12 (opr12_pairs.py sky, move). KWH1's grade unchanged; this sky's ratio and replay without a clock put in the place of WGH1's file. Information only."""
import sys; JO = sys.argv[1:] == ["joined"]; TAG = "_joined" if JO else ""; sys.argv = ["x"]; import opr12_pairs as O, os, json, math, tempfile, numpy as np; from opr12_pairs import *
O.LG.clear(); P, ck = O.P, O.ck; Z = np.load(os.path.join(KP.EXT, "wgh1", "score.npz")); S = np.load(ST + "/sky.npz")["w"]; EX0, AL0 = KP.EXT, KP.ALPHA; rd = lambda f, n, c, al, s: json.load(open(f"{ST}/mv/{f}_{n.replace(' ', '-')}_{c[0]}_{c[1]:g}_{al:g}.json"))[s]
L1 = json.load(open(UP + "/CLF5_lone_galaxies_weigh_the_clock/clf5_real.json")); KL = json.load(open(UP + "/KWH1_whole_halo_of_the_soft_clock/kwh1_light_real.json"))["light"]; OL = json.load(open(UP + "/OPR11_two_more_clocks/opr11_light_real.json"))["light"]
word = lambda t: "OPEN" if t < 3 else "STRAINED" if t < 5 else "SHUT"
def weight():
    """how much less the model's light is without the orphan pairs, on the rings of WGH1 (reader's way: main row, seed 1)"""
    z = np.load(ST + "/prep.npz"); T = ML.sim(seed=1); mo = np.load(os.path.join(EX0, "wgh1", "model.npz")); pr = np.load(os.path.join(EX0, "wgh1", "pairs.npz")); assert np.allclose(mo["R"], T["R"], rtol=1e-4); near = {k: np.concatenate([pr[g + "_" + k] for g in ("near", "mid", "far")]) for k in ("R", "l1", "l2")}
    o = z["orp"][T["a"]] | z["orp"][T["b"]]; Tm = mo["T"][0][:, :11]; w = 1 / np.array([21.4, 16.9, 15.1, 13.3, 11.3, 9.8, 8.5, 7.3, 6.3, 2.7, 1.9]) ** 2; a = lambda k: np.average(Tm[k], axis=0, weights=ML.weights(cut(T, k), near)); t0, t1 = a(np.ones(len(o), bool)), a(~o); return float((w * t0 * t1).sum() / (w * t0 * t0).sum())
if __name__ == "__main__":
    NEWW = (("main", .8784, .1114), ("blindalpha", .874, .098)) if JO else AL0; r = weight(); P(f"model light of the pairs without orphans over with: {r:.4f}"); out = {}; D0 = Z["D"]
    for i, s in enumerate(SKY):
        D = D0.copy(); D[:, :, 0] += np.log(S[:, :, 0]) - np.log(S[:, :, i]); p = np.array(Z["p"], float)
        for a, n in enumerate(WS.FR): p[:, a, 0] = np.array(rd("canonical", "back first" if n == "back first" else "main", ("none", 0), 1., s))
        d = tempfile.mkdtemp(); os.makedirs(d + "/wgh1"); np.savez(d + "/wgh1/score.npz", D=D, p=p); KP.EXT = d; fac = 1 / r if s == "OUT" else 1.; KP.ALPHA = tuple((n, al * fac, er) for n, al, er in NEWW)
        nn = [WS.score(D[0, k, 0], D[0, k, 1], np.zeros(4), .5 * math.log(KP.ALPHA[0][1]), .5 * KP.ALPHA[0][2] / KP.ALPHA[0][1]) for k in WS.SD]; P(f"\n{s}: no clock, main row: published draw {nn[0]:.2f}, mean of the others {np.mean(nn[1:]):.2f}"); ck(max(nn[0], np.mean(nn[1:])) < 3, "no clock at all is allowed")
        for f in FT:
            for c in CL[1:]:
                R = {(f, n, c, 1., 0, False): rd(f, n, c, 1., s) for n in WS.FR}
                for (_, a0, _e), (_, a1, _e1) in zip(AL0, KP.ALPHA): R[f, "main", c, a1, 0, False] = rd(f, "main", c, a0, s); R["canonical", "main", None, a1, 0, False] = rd("canonical", "main", ("none", 0), a0, s)
                g, all_ = KP.grade(R, f, c, 0); lp = np.log(np.array(R[f, "main", c, 1., 0, False])) - np.log(p[0, 0, 0]); a, e = .5 * math.log(KP.ALPHA[0][1]), .5 * KP.ALPHA[0][2] / KP.ALPHA[0][1]; m = [WS.score(D[0, k, 0], D[0, k, 1], lp[k], a, e) for k in WS.SD]; mr = min(math.sqrt(max(m[0] ** 2 - nn[0] ** 2, 0)), math.sqrt(max(np.mean(np.square(m[1:]) - np.square(nn[1:])), 0)))
                li = None if c[0] == "one" else KL[f]["0.5"][KP.MU7.index(c[1])] if c[0] == "kwh" else OL[f][f"{c[1]:g}"][0]; out[f"{s}|{f}|{c[0]}|{c[1]:g}"] = dict(S=g[0], raw=min(m[0], float(np.mean(m[1:]))), main=mr, light=li, T=None if li is None else math.hypot(li, g[0]), row=g[1])
        KP.EXT, KP.ALPHA = EX0, AL0
    P("\nS = score beyond no slow fall, weakest row, in the three skies ASIS FAST OUT; [main row]; T = with light")
    for f in FT:
        for c in CL[1:]:
            q = [out[f"{s}|{f}|{c[0]}|{c[1]:g}"] for s in SKY]; P(f"{f:9s} {c[0]} {c[1]:<4g} S " + " ".join(f"{x['S']:.2f}" for x in q) + "  [" + " ".join(f"{x['main']:.2f}" for x in q) + "]  WGH1's raw main row " + " ".join(f"{x['raw']:.2f}" for x in q) + ("" if q[0]["T"] is None else f"  light {q[0]['light']:.2f}  T " + " ".join(f"{x['T']:.2f}" for x in q)))
    json.dump(out, open(HERE + f"/opr12_score{TAG}.json", "w"), indent=0); rec = {"canonical|kwh|6.3": 2.81, "alt|kwh|6.3": 2.97, "canonical|own|0.13": 2.60, "alt|own|0.13": 2.25, "canonical|own|0.08": 3.79, "alt|own|0.08": 3.62}
    if not JO: ck(max(abs(out["ASIS|" + k]["S"] - v) for k, v in rec.items()) < .1, "the sky as it is returns the scores on record: " + " ".join(f"{out['ASIS|' + k]['S']:.2f}/{v:.2f}" for k, v in rec.items()))
    for f in FT:
        for nm, kd in (("KWH1's clock", "kwh"), ("OPR11's threshold clock (y0 0.08 to 0.13)", "own")): t = [min(out[f"{s}|{f}|{kd}|{c[1]:g}"]["T"] for c in CL if c[0] == kd) for s in SKY]; w = [word(x) for x in t]; n = (w[1] != w[0]) + (w[2] != w[0]); P(f"{f} {nm}: least T " + " ".join(f"{x:.2f} {y}" for x, y in zip(t, w)) + f" -> {('DOES NOT REST', 'LEANS', 'RESTS')[n]} on the lost halos")
        for m in (0., 2., 3.5): t = [out[f"{s}|{f}|one|{m:g}"]["raw"] for s in SKY]; w = [word(x).replace("SHUT", "RULED OUT").replace("OPEN", "ALLOWED") for x in t]; n = (w[1] != w[0]) + (w[2] != w[0]); P(f"{f} one stiffness {m:g} (raw, main row, 5 = ruled out): " + " ".join(f"{x:.2f} {y}" for x, y in zip(t, w)) + f" -> {('DOES NOT REST', 'LEANS', 'RESTS')[n]} on the lost halos")
    P("Termination line: OPR12 A1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); P("ALL PASS" if not O.BAD else f"{O.BAD} FAIL"); open(HERE + f"/opr12_score{TAG}.out", "w").write("\n".join(O.LG) + "\n"); sys.exit(O.BAD > 0)
