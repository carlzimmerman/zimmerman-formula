#!/usr/bin/env python3
"""LDR3 fits for the final look (A2 to A4). python3 -W ignore -B ldr3_real3.py <B|C|D|E> <row, _ for blanks> -> tmp/line_real_*.json. Rows: those of ldr3_line, redshift errors 10 / 35, hosts of A / B, nearer hosts, farther hosts (split at the middle redshift at their star mass), masses with drift (needs LDR3_DRIFT=0.055). kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing"""
import ldr3_line as ln; from ldr3_line import *
if __name__ == "__main__":
    nm, row = sys.argv[1], sys.argv[2].replace("_", " "); tag = "_" + row.replace(" ", "_"); assert (DRIFT > 0) == (row == "masses with drift"); S = real(nm, True); own = {"redshift errors 10": 10., "redshift errors 35": 35.}
    def keep(u): S["ok"] = S["ok"] & u; k = S["ok"][S["i"]]; [S.__setitem__(x, S[x][k]) for x in ("i", "R", "dv", "dl")]; return ready(S)
    if row in own: ln.ZERR[nm] = own[row]
    elif row in ("hosts of A", "hosts of B"): S = keep(S["nospeed"] == (row == "hosts of B"))
    elif row in ("nearer hosts", "farther hosts"): k = S["has"] & S["ok"]; p = np.polyfit(S["lm"][k] - 11, S["z"][k], 2); far = S["z"] > np.polyval(p, S["lm"] - 11); S = keep(far if row == "farther hosts" else ~far)
    elif row != "masses with drift": tag = setrow(row)
    o = {f: line3(S, heldln(S, f, g=ln.GAS, nb=0)[0], f, nm, nb=60).tolist() for f in FT}; k, _ = cells(S, USE[nm]); o["pairs"] = int(k.sum()); o["hosts"] = int(len(np.unique(S["i"][k])))
    if row == "main":
        for f in FT: q, inf = qs(S, heldln(S, f, nb=60), f, USE[nm]); o["bins " + f] = [[float(np.exp(x[0])), float(x[1:].std())] for x in q]; o["info"] = inf
    json.dump(o, open(os.path.join(T3, f"line_real_{nm}{tag}.json"), "w")); print(nm, row, "hosts", o["hosts"], "pairs", o["pairs"], " ".join(f"[{f}] level {np.exp(o[f][0][0]):.2f} +- {np.std(np.array(o[f])[1:, 0]):.2f} slope {o[f][0][1]:+.2f} +- {np.std(np.array(o[f])[1:, 1]):.2f}" for f in FT), flush=True)
