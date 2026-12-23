"""LHL1B last step: checks (a), (e), then W1 and W2 at the t of each row. python3 -B lhl1b_score.py -> lhl1b_score.out/.json. OPR12's grade and joined weight. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import lhl1b_pairs as Q; from lhl1b_pairs import *; import math, tempfile, re
LG = []; BAD = 0
def P(s=""): print(s, flush=True); LG.append(s)
def ck(ok, s):
    global BAD; BAD += not ok; P(("PASS " if ok else "FAIL ") + s)
EX0, AL0 = KP.EXT, KP.ALPHA; NEWW = (("main", .8784, .1114), ("blindalpha", .874, .098))
ST0 = json.load(open(UP + "/OPR12_what_the_clock_verdicts_assume/opr12_score_joined.json")); KL = json.load(open(UP + "/KWH1_whole_halo_of_the_soft_clock/kwh1_light_real.json"))["light"]; OL = json.load(open(UP + "/OPR11_two_more_clocks/opr11_light_real.json"))["light"]
fn = lambda f, n, c, al: OWN + "/mv/" + "_".join([f, n.replace(" ", "-"), c[0], "%g" % c[1], "%g" % al]) + ".json"
_c = {}
def rd(f, n, c, al, s):
    p = fn(f, n, c, al)
    if p not in _c: _c[p] = json.load(open(p))
    return _c[p][s]
have = [c for c in CL[1:] if all(os.path.exists(fn(f, n, c, 1.)) for f in FT for n in WS.FR) and all(os.path.exists(fn(f, "main", c, al)) for f in FT for _, al, _e in AL0)]
def light():
    """how much the model's light changes when orphan pairs carry the weight q (OPR12's weight(), with q)"""
    z = np.load(OWN + "/prep.npz"); T = sim_(ML.simbase()["V"], seed=1); mo = np.load(os.path.join(EX0, "wgh1", "model.npz")); pr = np.load(os.path.join(EX0, "wgh1", "pairs.npz")); assert np.allclose(mo["R"], T["R"], rtol=1e-4)
    near = {k: np.concatenate([pr[g + "_" + k] for g in ("near", "mid", "far")]) for k in ("R", "l1", "l2")}; o = z["orp"][T["a"]] | z["orp"][T["b"]]; Tm = mo["T"][0][:, :11]; w = 1 / np.array([21.4, 16.9, 15.1, 13.3, 11.3, 9.8, 8.5, 7.3, 6.3, 2.7, 1.9]) ** 2
    a = lambda q: np.average(Tm, axis=0, weights=wts(T, near, np.where(o, qd(T["d"], q), 1.))); t0 = a("one"); r = {q: float((w * t0 * a(q)).sum() / (w * t0 * t0).sum()) for q in QN}; r["twin"] = 1.; return r
w1 = lambda x: "OPEN AGAIN" if x < 3 else "ONLY STRAINED" if x < 5 else "STAYS SHUT"
w2 = lambda x: "FLOOR STANDS" if x >= 5 else "FLOOR LOWERED"
key = lambda f, c: f + "|" + c[0] + "|" + "%g" % c[1]
vv = lambda c: "raw" if c[0] == "one" else "T"
def clusters():
    CC = {}; f = None
    for l in open(UP + "/KWH1_whole_halo_of_the_soft_clock/kwh1_joint.out").read().split("\n"):
        m = re.match(r"(canonical|alt): theta, mu", l); f = m.group(1) if m else f; q = [x.strip() for x in l.split("|")]
        if len(q) >= 5 and f:
            a = re.findall(r"[-\d.]+", q[0])
            if len(a) == 2 and a[0] == "0.5" and (f, float(a[1])) not in CC: CC[f, float(a[1])] = float(re.findall(r"[\d.]+", q[4])[0])
    return CC
def main():
    r = light(); P("model light with the weights over with all: " + " ".join(f"{k} {v:.4f}" for k, v in r.items()))
    Z = np.load(os.path.join(EX0, "wgh1", "score.npz")); D0 = Z["D"]; SK = [[json.load(open(f"{OWN}/sky_{i}_{k}.json")) for k in WS.SD] for i in range(len(WS.DR))]; ar = lambda s: np.log(np.array([[x[s] for x in y] for y in SK])); S0 = ar("one|0"); out = {}
    for a_, t_ in SET:
        s = f"{a_}|{t_:g}"; D = D0.copy(); D[:, :, 0] += S0 - ar(s); p = np.array(Z["p"], float)
        for a, n in enumerate(WS.FR): p[:, a, 0] = np.array(rd("canonical", "back first" if n == "back first" else "main", ("none", 0), 1., s))
        d = tempfile.mkdtemp(); os.makedirs(d + "/wgh1"); np.savez(d + "/wgh1/score.npz", D=D, p=p); KP.EXT = d; KP.ALPHA = tuple((n, al / r[a_], er) for n, al, er in NEWW); a, e = .5 * math.log(KP.ALPHA[0][1]), .5 * KP.ALPHA[0][2] / KP.ALPHA[0][1]
        out[s + "|none"] = [WS.score(D[0, k, 0], D[0, k, 1], np.zeros(4), a, e) for k in WS.SD]
        for f in FT:
            for c in have:
                R = {(f, n, c, 1., 0, False): rd(f, n, c, 1., s) for n in WS.FR}
                for (_, a0, _e), (_, a1, _e1) in zip(AL0, KP.ALPHA): R[f, "main", c, a1, 0, False] = rd(f, "main", c, a0, s); R["canonical", "main", None, a1, 0, False] = rd("canonical", "main", ("none", 0), a0, s)
                g, _x = KP.grade(R, f, c, 0); lp = np.log(np.array(R[f, "main", c, 1., 0, False])) - np.log(p[0, 0, 0]); m = [WS.score(D[0, k, 0], D[0, k, 1], lp[k], a, e) for k in WS.SD]; li = None if c[0] == "one" else KL[f]["0.5"][KP.MU7.index(c[1])] if c[0] == "kwh" else OL[f]["%g" % c[1]][0]
                out[s + "|" + key(f, c)] = dict(S=g[0], raw=min(m[0], float(np.mean(m[1:]))), T=None if li is None else math.hypot(li, g[0]))
    KP.EXT, KP.ALPHA = EX0, AL0
    def at(q, t, f, c, w):
        if q == "none": return out["none|0|" + key(f, c)][w]
        return float(np.polyval(np.polyfit(TG, [out[f"{q}|{x:g}|" + key(f, c)][w] for x in TG], 3), t))
    P("clocks run: " + ", ".join(f"{a} {b:g}" for a, b in have))
    for nm, q, t in (("ASIS", "one", 0.), ("FAST", "one", 1.), ("OUT", "none", 0.)):
        L = [(abs(at(q, t, f, c, vv(c)) - ST0[nm + "|" + key(f, c)][vv(c)]), f, c) for f in FT for c in have]; x = max(L); ck(x[0] < .1, f"(a) {nm}: OPR12's stored scores come back; largest difference {x[0]:.3f} ({x[1]} {x[2]})"); P("     mine/stored: " + ", ".join(f"{f} {c[0]} {c[1]:g} {at(q, t, f, c, vv(c)):.2f}/{ST0[nm + '|' + key(f, c)][vv(c)]:.2f}" for f in FT for c in have))
    L = [abs(out["twin|1|" + key(f, c)][vv(c)] - ST0["FAST|" + key(f, c)][vv(c)]) for f in FT for c in have]; ck(max(L) > .1, f"(e) the wrong twin misses FAST: largest difference {max(L):.2f}, median {np.median(L):.2f}")
    P("no clock at all, main row, mean of draws: " + " ".join(f"{k[:-5]} {np.mean(v[1:]):.2f}" for k, v in out.items() if k.endswith("|none")))
    S, C = json.load(open(HERE + "/lhl1b_s.json")), json.load(open(HERE + "/lhl1b_c.json")); cl = S["main"]; ot = "A" if cl == "P" else "P"; cp = lambda t: float(np.clip(t, -.5, 2.)); T0, E0 = S[cl + "|main"]["t"], S[cl + "|main"]["err"]; To, Eo = S[ot + "|main"]["t"], S[ot + "|main"]["err"]
    ROW = [("best t", "main", T0), ("t - error", "main", T0 - E0), ("t + error", "main", T0 + E0), ("q = 1, own t", "one", S[cl + "|one"]["t"]), ("q half, own t", "half", S[cl + "|half"]["t"]), ("t of source C", "main", C["main"]["t"]), (f"t of class {ot}", "main", To)]
    MORE = [(f"class {ot} t - error", "main", To - Eo), (f"class {ot} t + error", "main", To + Eo), (f"class {ot} q = 1", "one", S[ot + "|one"]["t"]), (f"class {ot} q half", "half", S[ot + "|half"]["t"]), ("source C q = 1", "one", C["one"]["t"]), ("source C q half", "half", C["half"]["t"]), ("source C t - error", "main", C["main"]["lo"]), ("source C t + error", "main", C["main"]["hi"])]
    B2 = dict(canonical=5.87, alt=6.07); two = ("one", 2.); kw = [c for c in have if c[0] == "kwh"]; ow = [c for c in have if c[0] == "own"]; J = {}; CC = clusters()
    for f in FT:
        P(f"\n{f}: row | q, t | W1 (at stiffness) | W2 | beside: W1 with standing clusters; threshold clock; stiffness 0; 3.5"); ws = []
        for i, (nm, q, t) in enumerate(ROW + MORE):
            tt = cp(t); a = min((at(q, tt, f, c, "T"), c[1]) for c in kw); b = B2[f] + at(q, tt, f, two, "raw") - at("one", 0., f, two, "raw"); J[f + "|" + nm] = dict(q=q, t=tt, W1=a[0], W2=b); cs = min(math.hypot(at(q, tt, f, c, "T"), CC[f, c[1]]) for c in kw); o_ = f"{min(at(q, tt, f, c, 'T') for c in ow):.2f}" if ow else "not run"; oz = [f"{at(q, tt, f, c, 'raw'):.2f}" if c in have else "not run" for c in (("one", 0.), ("one", 3.5))]
            if i < len(ROW): ws.append((w1(a[0]), w2(b)))
            P(f"{'  ' if i < len(ROW) else '  (no vote) '}{nm} | {q}, {t:+.2f}{'' if tt == t else ' cut to %+.2f' % tt} | {a[0]:.2f} {w1(a[0])} ({a[1]:g}) | {b:.2f} {w2(b)} | {cs:.2f}; {o_}; {oz[0]}; {oz[1]}")
        P(f"  without the CANNOT TELL lines the word would be: {'SETTLED' if len(set(ws)) == 1 else 'HANGS ON THE LOST GALAXIES'}; words met: {sorted(set(ws))}")
    d1 = abs(T0 - To) / math.hypot(E0, Eo); d2 = abs(T0 - C["main"]["t"]) / math.hypot(E0, C["main"]["err"]); d3 = abs(To - C["main"]["t"]) / math.hypot(Eo, C["main"]["err"]); P(f"\nclass {cl} against {ot}: {d1:.1f} joint errors; S (class {cl}) against C: {d2:.1f}; class {ot} against C: {d3:.1f}. The line is 2"); P("LANE WORD on both footings: " + ("CANNOT TELL" if d2 > 2 else "see above"))
    json.dump(dict(rows=J, all=out), open(HERE + "/lhl1b_score.json", "w"), indent=0); P("ALL PASS" if not BAD else f"{BAD} FAIL"); open(HERE + "/lhl1b_score.out", "w").write("\n".join(LG) + "\n")
if __name__ == "__main__": main()
