"""TNG1B: the one reading. t of TNG300's satellites in classes P, A, F, the rows of the page and the direct reading t_d; checks (d) to (f); word A.
  python3 -W ignore -B tng1b_real.py      -> tng1b_real.out, _external_data/tng1_blind/real.json and rows_in.json for the scores
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from tng1b_core import *
import json
LG, OUT = [], {}
def P(s=""): print(s, flush=True); LG.append(s)
U = um(); S = tng("TNG300-1_84"); N3, N0, H1, H0, EA = tng("TNG300-1_78"), tng("TNG300-1_99"), tng("TNG100-1_84"), tng("TNG100-1_99"), eagle(); TT = tng("TNG300-1_84", total=True)
NM = {"TNG300 z 0.2": S, "TNG300 z 0": N0, "TNG300 z 0.3": N3, "TNG100 z 0.2": H1, "TNG100 z 0": H0, "EAGLE z 0.18": EA}
def show(n, r, more=True):
    OUT[n] = {k: (v.tolist() if hasattr(v, "tolist") else v) for k, v in r.items() if k not in ("m", "T", "share")}
    s = f"{n}: t {r['t']:.2f} +- {r['err']:.2f} (rooms {r['eS']:.2f}, UM {r['eU']:.2f}), chi-square {r['chi2']:.1f}" + (f", common factor {math.exp(r['K']):.3f}" if "K" in r else "") + (" AT THE EDGE of the grid" if r["edge"] else ""); P(s)
    if more: j = [int(np.abs(r["T"] - x).argmin()) for x in (0., 1., r["t"])]; P(f"     n {r['N'].astype(int).tolist()}; s {f3(np.exp(r['y']))} +- {f3(np.exp(r['y']) * r['e'])}; UM at t 0 | 1 | best: " + " | ".join(f3(np.exp(r["m"][:, i])) for i in j))
    return r
for n, X in NM.items(): P(f"{n}: centres above 10.6 {X['ncen']}, per volume over UM's {X['ncen'] / X['vol'] / (float(U['ncen']) / UVOL):.3f}; lowest log star mass on UM's scale {X['lowest']:.2f}; share of centres whose stars were capped {X['capped']:.3f}")
P("\n== classes, main q")
R = {}
for n, X in NM.items():
    for c in "PAF": R[n, c] = show(f"{n}, class {c}", solve(X, U, c))
M = R["TNG300 z 0.2", "P"]; t, e = M["t"], M["err"]
P("\n== the direct reading t_d, class P (TNG300 z 0.2)")
def dshow(n, r): OUT[n] = {k: (v.tolist() if hasattr(v, "tolist") else v) for k, v in r.items() if k not in ("m", "T")}; P(f"{n}: t_d {r['t']:.2f} +- {r['err']:.2f} (rooms {r['eS']:.2f}, UM {r['eU']:.2f}), chi-square {r['chi2']:.1f}; stripped {r['n'].astype(int).tolist()}, s stripped {f3(r['s_strip'])}, others {f3(r['s_other'])}, ratio {f3(np.exp(r['y']))} +- {f3(np.exp(r['y']) * r['e'])}; UM's ratio at t 0 {f3(np.exp(r['m'][:, np.abs(r['T']).argmin()]))}, at 1 {f3(np.exp(r['m'][:, np.abs(r['T'] - 1).argmin()]))}; t of each bin alone {f3(r['per'], 2)}" + (" AT THE EDGE" if r["edge"] else "")); return r
Dd = dshow("class P, main q", direct(S, U, "P")); dshow("beside: class A", direct(S, U, "A")); dshow("beside: class F", direct(S, U, "F")); dshow("beside: class P, all lost kept", direct(S, U, "P", q="one")); dshow("beside: class P, z 0", direct(N0, U, "P"))
P("\n== rows, class P, TNG300 z 0.2")
sh, lack = missing(S, U, "P"); P("TNG's satellites over what the sky wants, by bin: " + f3(sh, 2) + "; put back: " + f3(lack, 0)); back = (lack, Dd["s_strip"] ** 2)
RW = [("(1) all lost galaxies kept", "one", solve(S, U, "P", q="one")), ("(2) half of the main number", "half", solve(S, U, "P", q="half")), ("(3) t_d", "main", Dd), ("(4) missing satellites put back", "main", solve(S, U, "P", add=back)), ("(5) over the halo's own speed", "main", solve(S, U, "P", key="vv")), ("(6) without the nearest bin", "main", solve(S, U, "P", use=slice(1, None))), ("(7) total star mass", "main", solve(TT, U, "P")), ("(8) UM's hosts weighted", "main", solve(S, U, "P", w=hostweights(S, U, "P"))), ("(9) common factor free to 15 per cent", "main", solve(S, U, "P", prior=.15)), ("(10) TNG300 at z 0", "main", R["TNG300 z 0", "P"])]
for n, q, r in RW:
    if n[:3] == "(3)": P(f"{n}: t {r['t']:.2f} +- {r['err']:.2f}")
    else: show(n, r, more=n[:3] in ("(4)", "(5)", "(7)", "(8)"))
P("\n== beside, no vote")
for n, kw in (("UM's own bin errors in the chi-square", dict(both=True)), ("no limit on the common factor", dict(prior=10.)), ("t free from -1.5 to 4", dict(T=TWIDE)), ("three outer bins, common factor free to 15 per cent", dict(prior=.15, use=slice(1, None)))): show("P, " + n, solve(S, U, "P", **kw), more=False)
y, m = M["y"], M["m"]; P("P, t of each bin alone, no common factor (grid -0.5 to 2): " + f3([TGRID[np.abs(y[i] - m[i]).argmin()] for i in range(4)], 2) + "; with the best common factor taken off: " + f3([TGRID[np.abs(y[i] - M["K"] - m[i]).argmin()] for i in range(4)], 2))
kp, ku = cls(S, "P"), cls(U, "P"); P(f"median log M200 of hosts, class P: TNG {np.median(S['lM'][kp]):.2f}, UM {np.median(U['lM'][ku]):.2f}; by bin TNG " + f3([np.median(S['lM'][kp][bins(S, kp) == i]) for i in range(4)], 2) + ", UM " + f3([np.median(U['lM'][ku][bins(U, ku) == i]) for i in range(4)], 2))
b = bins(S, kp)
for lab, f in (("log M200 below 12.7", S["lM"][kp] < 12.7), ("12.7 to 13.2", (S["lM"][kp] >= 12.7) & (S["lM"][kp] < 13.2)), ("above 13.2", S["lM"][kp] >= 13.2)): P(f"   s by bin, hosts {lab}: TNG " + f3([math.sqrt(S["u2"][kp][f & (b == i)].mean()) if (f & (b == i)).sum() > 5 else float("nan") for i in range(4)]) + f" (n {[int((f & (b == i)).sum()) for i in range(4)]})")
P("\n== checks after the reading")
OK = {}
for c in "PAF":
    r = R["TNG300 z 0.2", c]; j = int(np.abs(r["T"] - r["t"]).argmin()); d = r["y"][3] - r["m"][3, j]; OK[c] = abs(d) < max(.07, 3 * r["e"][3]); P(f"{'PASS' if OK[c] else 'FAIL'} (d) class {c}: outer bin, TNG over UM {math.exp(d):.3f} (+- {r['e'][3]:.3f}; line 7 per cent or three errors)")
a, b_ = R["TNG300 z 0.2", "A"], R["TNG100 z 0.2", "A"]; z = abs(a["t"] - b_["t"]) / math.hypot(a["err"], b_["err"]); RES = z > 2; P(f"{'FAIL' if RES else 'PASS'} (e) class A, TNG100 {b_['t']:.2f} +- {b_['err']:.2f} against TNG300 {a['t']:.2f} +- {a['err']:.2f}: {z:.1f} joint errors" + ("  mark [RESOLUTION]" if RES else "")); r = R["EAGLE z 0.18", "A"]; P(f"(f) EAGLE class A: t {r['t']:.2f} +- {r['err']:.2f}")
P("\n== word A")
n0, n1 = t / e, (t - 1) / e; A = "CANNOT TELL" if not OK["P"] else "FAST" if n0 >= 3 and n1 > -3 else "BETWEEN" if n0 >= 3 else "SLOW" if n1 <= -3 else "CANNOT TELL"
F = R["TNG300 z 0.2", "F"]; mk = [("class F against DESI's faint companions -0.11 +- 0.31", (F["t"] + .11) / math.hypot(F["err"], .31)), ("class P against LHL2's heavy ones 0.49 (+0.28)", (t - .49) / math.hypot(e, .28)), ("class P against LHL2's blind 0.19 (+0.28)", (t - .19) / math.hypot(e, .28))]
for n, v in mk: P(f"   {n}: {v:.1f} joint errors" + (", sets the mark" if v > 2 else ""))
MARK = max(v for _, v in mk) > 2; P(f"main number: t of class P {t:.2f} +- {e:.2f}; n0 {n0:.1f}, n1 {n1:.1f}. WORD A: {A}" + (" [THE REAL SKY IS SLOWER]" if MARK else "") + (" [RESOLUTION]" if RES else ""))
OUT["word"] = dict(A=A, mark=bool(MARK), marks=mk, res=bool(RES), t=t, err=e, d_ok=bool(OK["P"]))
W = (.8821, .1078); J = [["t", "main", t, *W], ["t less its error", "main", t - e, *W], ["t and its error", "main", t + e, *W]] + [[n, q, r["t"], *W] for n, q, r in RW] + [["(11) Simba's 1.56", "main", 1.56, *W]] + [["as it is", "one", 0., *W], ["beside: DESI's faint companions -0.11", "main", -.11, *W], ["beside: DESI's heavy ones 0.49", "main", .49, *W], ["beside: the blind 0.19", "main", .19, *W], ["beside: TNG100, class P", "main", R["TNG100 z 0.2", "P"]["t"], *W], ["beside: class A of TNG300", "main", R["TNG300 z 0.2", "A"]["t"], *W], ["beside: t_d less its error", "main", Dd["t"] - Dd["err"], *W]]
json.dump(J, open(BIG + "/rows_in.json", "w"), indent=0, default=float); json.dump(OUT, open(BIG + "/real.json", "w"), indent=0, default=float); P("TNG1B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/tng1b_real.out", "w").write("\n".join(LG) + "\n")
