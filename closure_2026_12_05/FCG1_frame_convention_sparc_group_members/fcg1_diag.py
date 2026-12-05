"""FCG1 diagnostics (information only, not a graded quantity): which of PD1's four G10a conditions fail in the failing cells
(from fcg1.json), and at the primary cell of L-A and L-ACT each mover's share of the rise (weighted chi^2 change, Upsilon before
/ after, median Newtonian residual of its moved points at the law's best Upsilon). gal_row is exec'd from fcg1.py's own source.
Run: caffeinate -i nice -n 17 python3 -B fcg1_diag.py -> fcg1_diag.out
POST HOC, information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import os, sys, json, math
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True
import numpy as np
import pd1_lib as L1
src = open(os.path.join(HERE, "fcg1.py")).read(); a = src.index("IU50 = "); b = src.index("MASSIVE = ")
ns = dict(L1=L1, np=np, math=math, G=L1.G, MS=L1.MS, GALS=L1.GALS, PRE=L1.PRE); exec(src[a:b], ns); gal_row = ns["gal_row"]
J = json.load(open(os.path.join(HERE, "fcg1.json")))
OUT = []
def P(s=""): print(s); OUT.append(s)
P("FCG1 diagnostics. POST HOC, information only.")
for f in L1.FOOTS:
    base = J["base"][f]; la = base["all"]["rms"] + 0.010; lm = base["massive"]["rms"] + 0.010
    for rd, cells in J["cells"][f].items():
        fails = [c for c in cells.values() if c["word"] == "FAILS"]
        if not fails: continue
        na = sum(c["rms"] > la for c in fails); nm = sum(c["mrms"] > lm for c in fails); nme = sum(abs(c["mean"]) > 0.05 or abs(c["mmean"]) > 0.05 for c in fails)
        only_m = sum(c["mrms"] > lm and not c["rms"] > la for c in fails)
        P(f"[{f}] {rd}: {len(fails)} failing cells: all-rms over line in {na}, massive-rms over line in {nm} (massive only: {only_m}), a mean over 0.05 in {nme}")
MASS = [q["name"] for q in L1.GALS if q["meta"]["Vflat"] >= 250.0]
P(f"massive subset (Vflat >= 250, {len(MASS)}): {MASS}")
IDX = {q["name"]: i for i, q in enumerate(L1.GALS)}
for f in L1.FOOTS:
    B = L1.footing_bg(f); a0 = L1.A0[f]; T = L1.share_table(B, a0, 0.0)
    rows0 = [gal_row(f, a0, T, i) for i in range(len(L1.GALS))]; ws_all = sum(r[2] for r in rows0); wr2_all = sum(r[0] for r in rows0)
    P(f"\n[{f}] law total weighted sum of squares {wr2_all:.1f}, weight {ws_all:.1f}, rms {math.sqrt(wr2_all / ws_all):.5f}")
    for rd in ("L-A", "L-ACT"):
        prim = J["words"][f][rd]["primary"]; cuts = {}
        for m in J["members"][f]:
            if m["name"] in prim["moved"]: cuts[m["name"]] = m["RA"] if rd == "L-ACT" else m["RA"]
        tot = 0.0; lines = []
        for nm, rc in cuts.items():
            i = IDX[nm]; r0 = rows0[i]; r1 = gal_row(f, a0, T, i, rcut=rc); dchi = r1[0] - r0[0]; tot += dchi
            k0 = r0[3]; sel = L1.GALS[i]["R"] > rc; newt = np.median((np.log10(L1.GALS[i]["GO"]) - np.log10(L1.GALS[i]["GB"][:, k0]))[sel & L1.GALS[i]["OK"][:, k0]])
            lines.append((dchi, f"    {nm:12s} d(w chi2) {dchi:8.1f} ({100 * dchi / max(wr2_all, 1e-9):5.1f} % of the law's total); Upsilon {L1.Q8.UPS[k0]:.2f} -> {L1.Q8.UPS[r1[3]]:.2f}; "
                                f"points moved {int(sel.sum())}/{len(sel)}; median Newtonian residual there {newt:+.2f} dex; Vflat {L1.GALS[i]['meta']['Vflat']:.0f}"))
        P(f"  [{f}] {rd} primary cell (HP1 D1 Mb W1 T1): rms {prim['rms']:.4f}; summed d(w chi2) {tot:.1f} -> rms sqrt((wr2 + d) / ws) = {math.sqrt((wr2_all + tot) / ws_all):.4f}")
        for _, s in sorted(lines, reverse=True): P(s)
P("\nkappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
open(os.path.join(HERE, "fcg1_diag.out"), "w").write("\n".join(OUT) + "\n")
