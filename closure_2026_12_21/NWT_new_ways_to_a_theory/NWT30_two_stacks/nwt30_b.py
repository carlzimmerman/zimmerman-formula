#!/usr/bin/env python3
"""NWT30 part B: one change at a time from RAW11's estimator, the test of agreement, the word.
   nice -n 10 python3 -B nwt30_b.py -> nwt30_b.out / .json ; NWT30_MUTATE=1: raw ellipticities x 1.2 -> nwt30_b_MUTATE.*, exit 1 if the word changes
No model is loaded. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json
from nwt30_lib import *
TAG = "_MUTATE" if MUT else ""; OUT = []; RES = {}
def P(s=""): print(s, flush=True); OUT.append(s)
def R(nm, *a, **k):
    if MUT and a[0] not in ("W", "B_om", "V8", "V8_om"): return None
    e = Est(*a, **k); l, g = row(nm, e); P("  " + l); RES[nm] = dict(L=g["L"].tolist(), s=g["s"].tolist(), chi2=g["chi2"], p=g["p"], ok=g["ok"].tolist(), rho=rho_of(e), agrees=g["pass_"]); return e, g
P("NWT30 part B" + (" MUTATE: raw ellipticities x 1.2" if MUT else "") + ". L = published / ours per lens bin; * = off by more than 5 per cent and 2 sigma; shape on 44 degrees of freedom; rho_x = noise shared, from the cross shears.")
P("\n one change at a time from RAW11's estimator (W10, point Z_B, one random per lens, boost)")
b0 = R("0 Base (RAW11 central cell)", "W", "pt", "Wr1", True)
for n, v in (("1a n(z) of the source's bin", "tomo"), ("1b one n(z) behind each lens", "mix"), ("1c n(z) of the bin shifted by Z_B", "shift"), ("1d as 1b, lens photo-z width 0.02", "mixpz"), ("1e whole-sample n(z)", "all")): R(n, "W", v, "Wr1", True)
R("2 m per tomographic bin", "W", "pt", "Wr1", True, m="tomo"); R("2 published 1 + mu = 0.985", "W", "pt", "Wr1", True, m=-0.01469)
R("3 source cut 0.1", "W", "dz0.1", "Wr1", True); R("3 source cut 0.3", "W", "dz0.3", "Wr1", True)
R("4 Omega_m 0.2793", "W_om", "pt", "Wr1_om", True); R("4 comoving R", "W_rc", "pt", "Wr1_rc", True); R("4 comoving critical density", "W", "scom", "Wr1", True); R("4 both comoving", "W_rc", "scom", "Wr1_rc", True)
R("5a W10 with the published mass scale", "WmB_om", "pt", "WrM_om", True); R("5b published list, rebuilt (B)", "B", "pt", "Br1", True); R("5c published list, second flux scale (V8)", "V8", "pt", "Br1", True); R("5e lenses in both lists", "both_om", "pt", "Br1_om", True)
R("6 rings moved by a tenth of a ring", "W_ed", "pt", "Wr1_ed", True)
R("7 no randoms (boost off too)", "W", "pt"); R("7 many randoms, boost kept", "W", "pt", "WrM", True); R("8 boost off", "W", "pt", "Wr1"); R("7+8 many randoms, boost off", "W", "pt", "WrM")
R("9 lens weighted by M*", "W", "Mw", "Wr1", True); R("9 pair weight w alone", "W", "wonly", "Wr1", True)
P("\n the same from the quiet estimator (many randoms, boost off), W10")
for n, v in (("point Z_B", "pt"), ("1a", "tomo"), ("1b", "mix"), ("1c", "shift"), ("1d", "mixpz"), ("1e", "all"), ("cut 0.1", "dz0.1"), ("cut 0.3", "dz0.3"), ("lens weighted by M*", "Mw")): R("W10 quiet, " + n, "W", v, "WrM")
P("\n the published list rebuilt (B), quiet")
for n, v in (("point Z_B", "pt"), ("1a", "tomo"), ("1b", "mix"), ("1c", "shift"), ("1d", "mixpz"), ("1e", "all"), ("cut 0.1", "dz0.1"), ("cut 0.3", "dz0.3"), ("lens weighted by M*", "Mw"), ("comoving critical density", "scom")): R("B quiet, " + n, "B", v, "BrM")
P("\n the published list with the second flux scale (V8), quiet")
for n, v in (("point Z_B", "pt"), ("1a", "tomo"), ("1b", "mix"), ("1c", "shift"), ("1d", "mixpz"), ("1e", "all"), ("cut 0.1", "dz0.1"), ("cut 0.3", "dz0.3"), ("lens weighted by M*", "Mw"), ("pair weight w alone", "wonly"), ("comoving critical density", "scom")): R("V8 quiet, " + n, "V8", v, "BrM")
P("\n published-like, Omega_m 0.2793, m per bin, many randoms, no boost")
best = {}
for n, j, r, v in (("P* = B, 1b", "B_om", "BrM_om", "mix"), ("B, 1a", "B_om", "BrM_om", "tomo"), ("B, 1d", "B_om", "BrM_om", "mixpz"), ("B, point", "B_om", "BrM_om", "pt"), ("B, 1b, weighted by M*", "B_om", "BrM_om", "mixMw"), ("V8 list, 1b", "V8_om", "BrM_om", "mix"), ("B without +0.056 in the bins, 1b", "Bm0_om", "BrM_om", "mix"), ("V8, 1a", "V8_om", "BrM_om", "tomo"), ("V8, 1d", "V8_om", "BrM_om", "mixpz"), ("V8, point", "V8_om", "BrM_om", "pt"), ("V8 without +0.056 in the bins, 1b", "Vm0_om", "BrM_om", "mix"), ("both W10 and V8, 1b", "WV_om", "BrM_om", "mix"), ("both lists, 1b", "both_om", "BrM_om", "mix"), ("W10, 1b", "W_om", "WrM_om", "mix"), ("W10 published masses, 1b", "WmB_om", "WrM_om", "mix")): best[n] = R(n, j, v, r, m="tomo")
P("\n  the nearest list (V8, 1b) and P* with other allowances (no word)")
for q in ("V8 list, 1b", "P* = B, 1b"):
    e = best[q][0]; r, er = rho_of(e)
    for n, k in ((f"rho {r - er:.2f}", dict(rho=r - er)), (f"rho {r + er:.2f}", dict(rho=r + er)), ("rho 0", dict(rho=0.0)), ("jackknife errors for ours", dict(jack=True))): P("    " + row(q + ", " + n, e, **k)[0])
P("  base with other allowances (no word)"); r, er = rho_of(b0[0])
for n, k in ((f"rho {r - er:.2f}", dict(rho=r - er)), (f"rho {r + er:.2f}", dict(rho=r + er)), ("rho 0", dict(rho=0.0)), ("jackknife errors for ours", dict(jack=True))): P("    " + row(n, b0[0], **k)[0])
P("\n THE COMBINATION: published list (V8), one calibrated n(z) behind each lens (1b), no random points and no boost; then one member put back at a time (all from CANDIDATES.md; put together after the first numbers, DEPARTURES D5)")
F = {}
F["all"] = R("F  V8 + 1b + no randoms", "V8", "mix"); F["m"] = R("F with m per bin and Omega_m 0.2793", "V8_om", "mix", m="tomo"); F["pz"] = R("F with lens photo-z width", "V8", "mixpz"); F["1a"] = R("F with 1a instead of 1b", "V8", "tomo"); F["list"] = R("F but W10's list", "W", "mix"); F["listB"] = R("F but list B", "B", "mix"); F["sigc"] = R("F but point Z_B", "V8", "pt"); F["rand"] = R("F but one random per lens and boost", "V8", "mix", "Br1", True); F["randM"] = R("F but many randoms near lenses", "V8", "mix", "BrM"); R("F but many randoms anywhere in the footprint", "V8_om", "mix", "VrU_om"); R("Base but many randoms anywhere, boost on", "W", "pt", "WrU", True); R("Base but many randoms anywhere, boost off", "W", "pt", "WrU")
R("two together: list + no randoms", "V8", "pt"); R("two together: list + 1b", "V8", "mix", "Br1", True); R("two together: 1b + no randoms", "W", "mix")
e, g = F["all"]; r, er = rho_of(e)
for n, k in ((f"rho {r - er:.2f}", dict(rho=r - er)), (f"rho {r + er:.2f}", dict(rho=r + er)), ("rho 0", dict(rho=0.0)), ("jackknife errors for ours", dict(jack=True))): P("    " + row("F, " + n, e, **k)[0])
a1 = agree(e); P("  F, published - level x ours, in sigma of the difference (0.09 to 2.6 Mpc):"); [P("    lens bin %d " % (b + 1) + " ".join(f"{x:+5.1f}" for x in a1["res"][12 * b:12 * b + 12])) for b in range(4)]
if not MUT:
    P("\n do the random points carry signal? tangential signal around them, Msun/pc^2 (sigma), 0.30 0.56 1.04 1.92 2.60 Mpc, point Z_B; lens signal of W10 beside")
    for n, j in (("one per lens (RAW11), within 0.05 deg of a lens", "Wr1"), ("many, same rule", "WrM"), ("many, same rule, second set", "BrM"), ("many, anywhere in the footprint", "WrU"), ("lenses W10", "W")):
        q = Est(j, "pt"); d_ = q.d.reshape(4, 15); s_ = q.sh.reshape(4, 15); w_ = 1 / s_ ** 2; m_ = (d_ * w_).sum(0) / w_.sum(0); z_ = w_.sum(0) ** -0.5; P(f"    {n:50s} " + " ".join(f"{m_[i]:+.3f} ({m_[i] / z_[i]:+.1f})" for i in (7, 9, 11, 13, 14))); RES["randoms " + n] = [m_.tolist(), z_.tolist()]
single = [k for k in RES if isinstance(RES[k], dict) and RES[k].get("agrees") and k[0] in "123456789" and k.split()[0] != "7+8"] ; two = [k for k in RES if k.startswith("two together") and RES[k]["agrees"]]; FA = RES["F  V8 + 1b + no randoms"]["agrees"]
WORD = "CAUSE FOUND" if single or two or FA else "NOT FOUND"
P(f"\n single changes from Base that agree by the letter: {single}"); P(f" pairs that agree: {two}; the combination agrees: {FA}"); P(f" WORD BY THE LETTER: {WORD}; THE COMBINATION: {'AGREES' if FA else 'DOES NOT AGREE'}"); RES["single"], RES["two"], RES["F"] = single, two, FA
if not MUT:
    P("\n which list and which critical density return the published pair weights? wk2 published / ours, median ring, per lens bin; the same for bin 1.04 to 0.09 Mpc")
    for n, j, v in [(f"{l}, {v}", j, v) for l, j in (("W10", "W_om"), ("B", "B_om"), ("V8", "V8_om"), ("V8 without +0.056", "Vm0_om")) for v in ("pt", "tomo", "mix", "mixpz")] + [("V8, whole-sample n(z)", "V8", "all"), ("V8, comoving critical density", "V8", "scom"), ("V8, cut 0.1", "V8", "dz0.1"), ("V8, cut 0.3", "V8", "dz0.3")]:
        e = Est(j, v); q = WK2 / e.W; P(f"    {n:32s} " + " ".join(f"{x:.3f}" for x in np.median(q[:, 3:], 1)) + "   radial " + " ".join(f"{x:.3f}" for x in q[:, 10] / q[:, 3]) + f"   lenses {e.n.astype(int).tolist()}"); RES["wk2 " + n] = np.median(q[:, 3:], 1).tolist()
    P("\n noise shared between our own stacks, same measure (cross shear, 48 points): " + "; ".join(f"{a} with {b} {np.corrcoef(Est(ja, 'mix').x[IX] / Est(ja, 'mix').sh[IX], Est(jb, 'mix').x[IX] / Est(jb, 'mix').sh[IX])[0, 1]:+.2f}" for a, ja, b, jb in (("V8", "V8_om", "B", "B_om"), ("V8", "V8_om", "W10", "W_om"), ("B", "B_om", "W10", "W_om"), ("V8", "V8_om", "V8 point", "V8"))))
json.dump(RES, open(os.path.join(H, f"nwt30_b{TAG}.json"), "w"), indent=1); open(os.path.join(H, f"nwt30_b{TAG}.out"), "w").write("\n".join(OUT) + "\n")
if MUT: sys.exit(0 if FA else 1)
