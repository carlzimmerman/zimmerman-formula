"""SRT1, second program: attack on its own word, after the reading. No votes. Refuses without a valid seal and a finished reading.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_k] = "1"
import numpy as np, srt1b as B
P, PL, NP, CL, ten, row = print, B.PL, B.NP, B.CL, B.ten, B.row; ALL = np.arange(10); MT = PL[:, 0] == 0

def brief(o, hi, lo): return f"{B.word(o, hi, lo):<12} C {o['C']:6.1f} at {B.pname(o['at']):<9} G {o['G']:6.1f} (loss {o['loss']:+.3f}) none {o['none']:6.1f} trend {o['trend']:+.1f}"
def main(ft):
    L = B.load(); a = B.A0[ft]; C = np.load(B.F_("cal", ft)); C = {k: C[k] for k in C.files}; S = B.skies(ft); sg = np.load(B.F_("pre", ft))["sg"]; lv = B.measured(L); R = B.weigh(L, lv, a); ck = B.clock(L, a); J = np.arange(L.n); rng = np.random.default_rng([99, B.FT.index(ft)])
    n = ten(L, R, sg, ck, J); Bt = B.scatter(L, [x[:, :1] for x in R], sg, ck, J, rng); Cr = np.cov(C["Q"][:, 0].T); up = np.maximum(1, np.sqrt(np.diag(Bt) / np.diag(Cr))); extra = Cr * np.outer(up, up) - Cr; K, ln, Js = B.lines(C, S, 0, extra); hi, lo = ln["hi"], ln["lo"]; o = B.judge(n, K); w0 = B.word(o, hi, lo)
    P(f"\n==== {ft}: {brief(o, hi, lo)} | lines {hi:.1f} / {lo:.1f} ====")

    P(" 1. one number left out at a time (same lines; misfit falls by about 1 for a number that says nothing)")
    for i in ALL: q = B.judge(n, B.ruler(C, 0, extra, np.delete(ALL, i))); P(f"    without {B.NAMES[i]:<11} C {q['C']:6.1f} at {B.pname(q['at']):<9} G {q['G']:6.1f} none {q['none']:6.1f}  C - G {q['C'] - q['G']:+.1f}")
    P(" 2. parts of the ten numbers alone, each with its own lines and power")
    for tag, use in (("slopes, no levels", [1, 2, 3, 5, 6, 8, 9]), ("levels alone", [0, 4, 7]), ("edge alone", [0, 1, 2, 3]), ("without the clock", [0, 1, 2, 4, 5, 6, 7, 8, 9]), ("edge gas and clock", [1, 3])):
        if 1 not in use: q = B.judge(n, B.ruler(C, 0, extra, np.array(use))); P(f"    {tag:<20} C {q['C']:6.1f} at {B.pname(q['at'])} G {q['G']:6.1f} none {q['none']:6.1f}"); continue
        k, l2, _ = B.lines(C, S, 0, extra, np.array(use)); q = B.judge(n, k); pw = l2["power"]; P(f"    {tag:<20} {brief(q, l2['hi'], l2['lo'])} | DO NOT over {l2['hi']:.1f}, DO IT under {l2['lo']:.1f} | told DO IT when true {100 * np.mean([pw[c]['DO IT'] for c in B.UNS]):.0f} %, told DO NOT under a loss {100 * pw['loss']['DO NOT']:.0f} %")
    P(" 3. the clock slope alone, dex per factor ten in settling time beside gas share and mass"); d, sd = o["d"][CL], K["sd"][CL]
    P(f"    read by the law at rest {d[0]:+.4f} +- {sd[0]:.4f}. Left over at MEET X: " + "  ".join(f"{PL[p, 1]:g} {d[p]:+.3f}" for p in range(NP) if MT[p] and 0 < p < NP - 1)); P("    at TURN X: " + "  ".join(f"{PL[p, 1]:g} {d[p]:+.3f}" for p in range(NP) if not MT[p]))
    P("    what each made-up cause gives for it, middle and spread: " + "  ".join(f"{c} {np.median(S[c][:, 0, CL, 0]) - K['z'][CL, 0]:+.3f} ({S[c][:, 0, CL, 0].std():.3f})" for c in B.CAUSES)); ch = (d / sd) ** 2
    P("    settled numbers alone allow (one number, 4 above the lowest):", "MEET X up to", max([PL[p, 1] for p in range(NP - 1) if MT[p] and ch[p] < ch[MT].min() + 4]), "| TURN X up to", max([PL[p, 1] for p in range(NP) if not MT[p] and ch[p] < ch[~MT].min() + 4] + [0]))
    for tag, v in (("log last radius", np.log10(L.r[-L.n:])), ("log last radius in disc lengths", np.log10(L.r[-L.n:] / L.Rd)), ("log disc length", np.log10(L.Rd)), ("log TURN time", np.log10(L.r[-L.n:] / np.sqrt(B.law2(np.maximum(L.st + L.gs, 1.), L.r, a)[0])[-L.n:]))): P(f"    the same place given to {tag:<32}: {ten(L, R, sg, v, J)[CL, 0]:+.4f} raw (clock raw {n[CL, 0]:+.4f}, its zero {K['z'][CL, 0]:+.4f})")
    X = np.column_stack([np.ones(L.n), L.x, L.m - L.m.mean()]); e_ = np.sqrt(sg[0] ** 2 + .03 ** 2); left = ck - X @ np.linalg.lstsq(X, ck, rcond=None)[0]; rr = R[0][:, 0] - X[:, 1:] @ B.huber(X, e_, R[0][:, :1])[1:, 0]; q = np.argsort(left); P("    edge miss at rest beside gas share and mass, five groups by settling time at one gas share and mass:", " ".join(f"{np.median(ck[g]):.2f}:{np.median(rr[g]):+.3f}" for g in np.array_split(q, 5)))
    for s, nm in enumerate(("SPARC", "Apertif", "WALLABY")): j = np.where(L.src == s)[0]; T = ten(L, R, sg, ck, j)[:, 0]; Bs = np.sqrt(np.diag(B.scatter(L, [x[:, :1] for x in R], sg, ck, j, rng, 200))); P(f"    {nm:<8}{len(j):4d} discs: edge gas {T[1]:+.3f} +- {Bs[1]:.3f}, clock {T[CL]:+.3f} +- {Bs[CL]:.3f} (redraws; no zero taken off)")
    P(" 4. the largest X beside a free loss by gas share (4 above the lowest misfit)"); H = o["H"]
    for nm, m in (("MEET", MT), ("TURN", (~MT) | (np.arange(NP) == 0))): idx = np.where(m)[0]; b = idx[np.argmin(H[idx])]; ok = idx[H[idx] <= H[b] + 4]; P(f"    {nm}: lowest {H[b]:.1f} at {B.pname(b)} with loss {o['loss_at'][b]:+.3f}; allowed up to {B.pname(max(ok))}, from {B.pname(min(ok))}; misfit at rest {H[0]:.1f}")
    P(f" 5. what would have to be wrong for another word than {w0}")
    for i in ALL:
        got = []
        for sgn in (1, -1):
            for s in np.arange(.25, 8.01, .25):
                m = n.copy(); m[i] += sgn * s * K["sd"][i, 0]; w = B.word(B.judge(m, K), hi, lo)
                if w != w0: got.append(f"{sgn * s:+.2f} errors ({sgn * s * K['sd'][i, 0]:+.3f} dex): {w}"); break
        P(f"    {B.NAMES[i]:<11} moved by " + ("; or ".join(got) if got else "up to 8 errors: the word stays"))
    for tag, i in (("clock slope", [CL]), ("clock and mass slopes of the edge", [CL, 2])):
        got = None
        for s in np.arange(.25, 12.01, .25):
            m = n.copy(); m[CL] -= s * K["sd"][CL, 0]
            if 2 in i: m[2] = K["z"][2]
            q = B.judge(m, K)
            if B.word(q, hi, lo) == "DO IT": got = (s, q); break
        P(f"    to reach DO IT by the {tag}" + (" (mass slope put to zero)" if 2 in i else "") + (f": clock lower by {got[0]:.2f} errors ({-got[0] * K['sd'][CL, 0]:+.3f} dex); then {brief(got[1], hi, lo)}" if got else ": not within 12 errors"))
    h_ = [max(np.percentile(rng.choice([x["C"] for x in Js[c]], 240), 97.5) for c in B.UNS) for _ in range(200)]; P(f"    the line itself: {hi:.1f}, redraws of the skies give 16/50/84 per cent {np.round(np.percentile(h_, (16, 50, 84)), 1)}; measured C {o['C']:.1f}")
    for tag, f in (("errors 1.3 times larger", 1.3), ("errors 1.3 times smaller", 1 / 1.3)): q = {k: (v / f ** 2 if k in ("C", "G", "none") else v / f if k == "trend" else v) for k, v in o.items()}; P(f"    {tag}, same lines: {brief(q, hi, lo)}")
    P(" 6. one disc left out at a time"); W = []
    for k in J: q = B.judge(ten(L, R, sg, ck, np.delete(J, k)), K); W.append((q["C"], q["G"], q["none"], B.word(q, hi, lo), q["trend"], q["clock"]))
    c = np.array([w[0] - w[1] for w in W]); P(f"    C runs {min(w[0] for w in W):.1f} to {max(w[0] for w in W):.1f}, C - G {c.min():+.1f} to {c.max():+.1f}; words", {w: sum(x[3] == w for x in W) for w in {x[3] for x in W}}); T = np.argsort(-abs(c - (o["C"] - o["G"])))[:5]; P("    the five that move C - G most:", "; ".join(f"{str(L.name[k])} (C {W[k][0]:.1f}, G {W[k][1]:.1f}, {W[k][3]})" for k in T)); T = np.argsort(-abs(np.array([w[5] for w in W]) - o["clock"]))[:5]; P("    the five that move the clock slope most:", "; ".join(f"{str(L.name[k])} (clock {W[k][5]:+.2f} errors)" for k in T))
    P(" 7. the difference C - G as the judge, where the made-up skies put it (share of skies with a larger C - G than measured)"); D = o["C"] - o["G"]; P(f"    measured {D:+.1f}: " + "  ".join(f"{c} {100 * np.mean([x['C'] - x['G'] > D for x in Js[c]]):.0f} %" for c in B.CAUSES)); P(f"    and share with a larger C than measured ({o['C']:.1f}): " + "  ".join(f"{c} {100 * np.mean([x['C'] > o['C'] for x in Js[c]]):.0f} %" for c in B.CAUSES)); P(f"    and share with a clock slope above the measured: " + "  ".join(f"{c} {100 * np.mean([x['clock'] > o['clock'] for x in Js[c]]):.0f} %" for c in B.CAUSES))
    P(" 8. outside the 354: discs below 10^9 suns, tilt 30 and over, not interacting (thin charge, should slow most)"); T = B.load(small=True); lt = B.measured(T); sm = []
    for i in range(200): r_ = B.rngs(ft, 40, i); O, v = B.observe(T, B.truth(T, "law", ft), r_[1], B.shared(r_[2])); sm.append(B.weigh(O, v, a, PL[:1])[0][:, 0])
    sm = np.array(sm); w = 1 / (sm.std(0) ** 2 + .05 ** 2); mean = lambda y: B.huber(np.ones((T.n, 1)), 1 / np.sqrt(w), y)[0]; z = np.array([mean(x[:, None])[0] for x in sm]); E = B.weigh(T, lt, a)[0]; t = 10 ** B.clock(T, a); bs = np.std([mean(E[rng.integers(0, T.n, T.n)][:, :1])[0] for _ in range(300)]); m = mean(E) - z.mean(); err = float(np.hypot(max(bs, 0), z.std()))
    P(f"    {T.n} discs, settling time 16/50/84: {np.round(np.percentile(t, (16, 50, 84)), 2)} Gyr; edge miss less zero, law at rest {m[0]:+.3f} +- {err:.3f}; left at MEET " + "  ".join(f"{PL[p, 1]:g} {m[p]:+.3f}" for p in range(NP) if MT[p] and 0 < p < NP - 1 and PL[p, 1] in (2, 4, 7, 12, 30)) + " | TURN " + "  ".join(f"{PL[p, 1]:g} {m[p]:+.3f}" for p in range(NP) if not MT[p] and PL[p, 1] in (15, 30, 60)))

    own = lambda M, f: B.clock(B.copy(M, st=M.st * 10 ** f[M.D]), a); z2 = []
    for i in range(120): O, v = B.observe(L, B.truth(L, "law", ft), B.rngs(ft, 43, i)[1]); r_ = B.weigh(O, v, a, PL[:1]); z2.append(ten(O, r_, sg, own(O, r_[2][:, 0]), J)[CL, 0])
    P(f"    aside: settling time worked out with each disc's own fitted stars in place of the listed ones: clock slope less its zero {ten(L, [x[:, :1] for x in R], sg, own(L, R[2][:, 0]), J)[CL, 0] - np.mean(z2):+.4f} +- {np.std(z2):.4f}")
    P(" 9. if the listed errors of the discs were smaller or larger than I took them: what the law at rest would leave over by itself (120 skies each, no shared errors), dex"); keep = dict(B.OWN)
    for tag, f in (("as taken", {}), ("star mass error halved", dict(star=.5)), ("star mass error 1.5 times", dict(star=1.5)), ("gas mass error halved", dict(gas=.5)), ("gas mass error doubled", dict(gas=2.)), ("distance error halved", dict(D=.5)), ("distance error 1.5 times", dict(D=1.5)), ("star size error doubled", dict(size=2.))):
        B.OWN.update({k: keep[k] * f.get(k, 1.) for k in keep}); M = B.copy(L, eD=L.eD * f.get("D", 1.)); T = []
        for i in range(120): O, v = B.observe(M, B.truth(M, "law", ft), B.rngs(ft, 41, i)[1]); T.append(ten(O, B.weigh(O, v, a, PL[:1]), sg, B.clock(O, a), J)[:, 0])
        B.OWN.update(keep); z = np.mean(T, 0); P(f"    {tag:<27} edge gas {z[1]:+.4f}, clock {z[CL]:+.4f}, 0.7 gas {z[5]:+.4f}; the measured clock slope would then be {n[CL, 0] - z[CL]:+.4f}, the gas trend {n[1, 0] - z[1]:+.4f}")
    P(" 10. MY OWN MISTAKE in the sealed program, one row only: for 'slower creep to rest' the place X = 0 was fitted wrongly (exponent cut at 600, its slope not), so that row's G and none are wrong. Found after the reading. The row with X = 0 taken from the law at rest, as it must be:")
    Rs = B.weigh(L, lv, a, PL, rule=dict(creep="slow")); bad = B.judge(ten(L, Rs, sg, ck, J), K); Rs = [np.column_stack([x[:, :1], y[:, 1:]]) for x, y in zip(R, Rs)]; q = B.judge(ten(L, Rs, sg, ck, J), K); P(f"    as sealed: {brief(bad, hi, lo)}\n    mended:    {brief(q, hi, lo)}; C by MEET X " + " ".join(f"{PL[p, 1]:g}:{q['curve'][p]:.0f}" for p in range(NP - 1) if MT[p])); far = max(abs(x[:, 1:] - B.weigh(L, lv, a, PL[1:], rule=dict(creep="slow"))[i][:, :]).max() for i, x in enumerate(Rs)); P(f"    the other places do not lean on X = 0 (largest change {far:.1e} dex)")
    P(" 11. if the rate also differed from disc to disc by chance: MEET 7 true, 120 skies each, what the clock slope at rest and C would be"); keep = dict(B.MIX)
    for sc in (.15, .3, .5, .8):
        B.MIX["rate"] = sc; T = []
        for i in range(120): r_ = B.rngs(ft, 42, i); O, v = B.observe(L, B.truth(L, "MEET7", ft, r_[0]), r_[1], B.shared(r_[2])); T.append(B.judge(ten(O, B.weigh(O, v, a), sg, B.clock(O, a), J), K))
        B.MIX.update(keep); P(f"    scatter {sc:.2f} dex: clock slope {np.median([t['d'][CL, 0] for t in T]):+.3f} (measured {d[0]:+.3f}; {100 * np.mean([t['d'][CL, 0] >= d[0] for t in T]):.0f} % of skies reach it), gas trend {np.median([t['d'][1, 0] for t in T]):+.3f}, middle C {np.median([t['C'] for t in T]):.1f}, {100 * np.mean([t['C'] >= o['C'] for t in T]):.0f} % above the measured {o['C']:.1f}")
    P(" 12. fairness: may the clock slope hide behind another number? Misfit at MEET 4 and 7 if each of these is set free as well")
    for tag, free in (("loss by gas share", None), ("all three levels", [0, 4, 7]), ("all three mass slopes", [2, 6, 9]), ("all star factor numbers", [7, 8, 9]), ("all three levels and mass slopes", [0, 2, 4, 6, 7, 9]), ("everything but gas and clock slopes of the edge", [0, 2, 4, 5, 6, 7, 8, 9])):
        if free is None: P(f"    {tag:<50} at rest {o['H'][0]:.1f}, MEET 4 {o['H'][B.place(0, 4)]:.1f}, MEET 7 {o['H'][B.place(0, 7)]:.1f}, TURN 30 {o['H'][B.place(1, 30)]:.1f}"); continue
        x = B.judge(n, B.ruler(C, 0, extra, np.delete(ALL, free)))["curve"]; P(f"    {tag:<50} at rest {x[0]:.1f}, MEET 4 {x[B.place(0, 4)]:.1f}, MEET 7 {x[B.place(0, 7)]:.1f}, TURN 30 {x[B.place(1, 30)]:.1f} ({10 - len(free)} numbers left)")

if __name__ == "__main__":
    P("sealed", B.sealed()); assert os.path.exists(os.path.join(B.HERE, "srt1b.json")), "read first"
    for ft in B.FT: main(ft)
    P("\nInformation only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
