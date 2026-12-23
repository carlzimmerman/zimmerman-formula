"""TNG1B, second part: the mended reading of TNG300 (amendments A1, A2): classes P, A, F, the rows, t_d, check (d), word A.
  python3 -W ignore -B tng1b_mend_real.py      -> tng1b_mend_real.out, _external_data/tng1_blind/mend_real.json and mend_rows_in.json
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from tng1b_mend import *
import json
LG, OUT = [], {}
def P(s=""): print(s, flush=True); LG.append(s)
U = um(); S = pair(84, 85); S0 = pair(78, 79); SW = pair(84, 85, sat="way"); ST = pair(84, 85, total=True); SN = pair(84, 85, nojump=True)
clean = lambda r: {k: (v.tolist() if hasattr(v, "tolist") else v) for k, v in r.items() if k not in ("m", "T", "share")}
def show(n, r, more=True):
    OUT[n] = clean(r); P(f"{n}: t {r['t']:.2f} +- {r['err']:.2f} (rooms {r['eS']:.2f}, UM {r['eU']:.2f}), chi-square {r['chi2']:.1f}, common factor {math.exp(r['K']):.3f}" + (" AT THE EDGE of the grid" if r["edge"] else ""))
    if more: j = [int(np.abs(r["T"] - x).argmin()) for x in (0., 1., r["t"])]; P(f"     n {r['N'].round().astype(int).tolist()}; s {f3(np.exp(r['y']))} +- {f3(np.exp(r['y']) * r['e'])}; UM at t 0 | 1 | best: " + " | ".join(f3(np.exp(r["m"][:, i])) for i in j))
    return r
P("== mended, main q"); R = {}
for n, X in (("TNG300 z 0.19 (84, 85)", S), ("TNG300 z 0.29 (78, 79)", S0)):
    for c in "PAF": R[n[:12], c] = show(f"{n}, class {c}", solve(X, U, c))
M = R["TNG300 z 0.1", "P"]; t, e = M["t"], M["err"]
def dshow(n, r): OUT[n] = clean(r); P(f"{n}: t_d {r['t']:.2f} +- {r['err']:.2f} (rooms {r['eS']:.2f}, UM {r['eU']:.2f}), chi-square {r['chi2']:.1f}; readings of stripped ones {r['n'].astype(int).tolist()}, s stripped {f3(r['s_strip'])}, others {f3(r['s_other'])}, ratio {f3(np.exp(r['y']))} +- {f3(np.exp(r['y']) * r['e'])}; UM's ratio at t 0 {f3(np.exp(r['m'][:, np.abs(r['T']).argmin()]))}, at 1 {f3(np.exp(r['m'][:, np.abs(r['T'] - 1).argmin()]))}; t of each bin alone {f3(r['per'], 2)}" + (" AT THE EDGE" if r["edge"] else "")); return r
P("\n== the direct reading t_d"); Dd = dshow("class P, main q", direct(S, U, "P")); dshow("beside: class A", direct(S, U, "A")); dshow("beside: class F", direct(S, U, "F")); dshow("beside: class P, 78 and 79", direct(S0, U, "P"))
P("\n== rows, class P"); sh, lack = missing2(S, U, "P"); P("TNG's satellites over what the sky wants, by bin: " + f3(sh, 2) + "; put back: " + f3(lack, 0)); back = (lack, Dd["s_strip"] ** 2)
RW = [("(1) all lost galaxies kept", "one", solve(S, U, "P", q="one")), ("(2) half of the main number", "half", solve(S, U, "P", q="half")), ("(3) t_d", "main", Dd), ("(4) missing satellites put back", "main", solve(S, U, "P", add=back)), ("(5) over the halo's own speed", "main", solve(S, U, "P", key="vv")), ("(6) without the nearest bin", "main", solve(S, U, "P", use=slice(1, None))), ("(7) total star mass", "main", solve(ST, U, "P")), ("(8) UM's hosts weighted", "main", solve(S, U, "P", w=hostweights(S, U, "P"))), ("(9) common factor free to 15 per cent", "main", solve(S, U, "P", prior=.15)), ("(10) outputs 78 and 79", "main", R["TNG300 z 0.2", "P"]), ("(13) satellites by their core's way", "main", solve(SW, U, "P"))]
for n, q, r in RW:
    if n[:3] == "(3)": P(f"{n}: t {r['t']:.2f} +- {r['err']:.2f}")
    else: show(n, r, more=n[:3] in ("(4)", "(5)", "(7)", "(8)", "(13"))
P("\n== beside, no vote")
for n, X, kw in (("UM's own bin errors in the chi-square", S, dict(both=True)), ("t free from -1.5 to 4", S, dict(T=TWIDE)), ("centres that jump by more than V200 left out", SN, {}), ("first output alone, mended centre", pair(84, 85, one=True), {})): show("P, " + n, solve(X, U, "P", **kw), more="output" in n or "jump" in n)
y, m = M["y"], M["m"]; P("P, t of each bin alone, no common factor (grid -0.5 to 2): " + f3([TGRID[np.abs(y[i] - m[i]).argmin()] for i in range(4)], 2))
P("\n== checks after the reading"); OK = {}
for c in "PAF":
    r = R["TNG300 z 0.1", c]; j = int(np.abs(r["T"] - r["t"]).argmin()); d = r["y"][3] - r["m"][3, j]; OK[c] = abs(d) < max(.07, 3 * r["e"][3]); P(f"{'PASS' if OK[c] else 'FAIL'} (d) class {c}: outer bin, TNG over UM {math.exp(d):.3f} (+- {r['e'][3]:.3f}; line 7 per cent or three errors; before the common factor)")
P("(e) rests on the first reading: 1.1 joint errors, PASS"); P("\n== word A"); n0, n1 = t / e, (t - 1) / e; word = "FAST" if n0 >= 3 and n1 > -3 else "BETWEEN" if n0 >= 3 else "SLOW" if n1 <= -3 else "CANNOT TELL"; A = word if OK["P"] else "CANNOT TELL"; F = R["TNG300 z 0.1", "F"]
mk = [("class F against DESI's faint companions -0.11 +- 0.31", (F["t"] + .11) / math.hypot(F["err"], .31)), ("class P against LHL2's heavy ones 0.49 (+0.28)", (t - .49) / math.hypot(e, .28)), ("class P against LHL2's blind 0.19 (+0.28)", (t - .19) / math.hypot(e, .28))]
for n, v in mk: P(f"   {n}: {v:.2f} joint errors" + (", sets the mark" if v > 2 else ""))
MARK = max(v for _, v in mk) > 2; P(f"main number: t of class P {t:.2f} +- {e:.2f}; n0 {n0:.1f}, n1 {n1:.1f}. WORD A: {A} [AFTER A MEND]" + (" [THE REAL SKY IS SLOWER]" if MARK else "") + ("" if OK["P"] else f"; without check (d): {word}"))
OUT["word"] = dict(A=A, mark=bool(MARK), marks=mk, res=False, t=t, err=e, d_ok=bool(OK["P"]))
W = (.8821, .1078); J = [["t", "main", t, *W], ["t less its error", "main", t - e, *W], ["t and its error", "main", t + e, *W]] + [[n, q, r["t"], *W] for n, q, r in RW] + [["(11) Simba's 1.56", "main", 1.56, *W]] + [["as it is", "one", 0., *W], ["beside: DESI's faint companions -0.11", "main", -.11, *W], ["beside: DESI's heavy ones 0.49", "main", .49, *W], ["beside: the blind 0.19", "main", .19, *W], ["beside: class A", "main", R["TNG300 z 0.1", "A"]["t"], *W]]
json.dump(J, open(BIG + "/mend_rows_in.json", "w"), indent=0, default=float); json.dump(OUT, open(BIG + "/mend_real.json", "w"), indent=0, default=float); P("TNG1B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/tng1b_mend_real.out", "w").write("\n".join(LG) + "\n")
