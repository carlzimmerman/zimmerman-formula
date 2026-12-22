#!/usr/bin/env python3
"""NWT27: the word of step 1 from the stored rows, and three information blocks (share needed, what the step is tested by, nearest pair).
    python3 -B nwt27_hot.py; nwt27_g11a.py; nwt27_g13a.py run ...; nwt27_g13a.py      (inputs)
    nice -n 10 python3 -B nwt27.py            -> nwt27.out / .json     (exit 0 iff controls pass)
    MUTATE=1 nice -n 10 python3 -B nwt27.py   -> nwt27_MUTATE.*        (the two sides of v_c swapped; exit 1)
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math
MUT = os.environ.pop("MUTATE", "") == "1"; TAG = "_MUTATE" if MUT else ""
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import nwt27_hot as H
OUT = []; RES = {}; BAD = []; L = lambda n: json.load(open(os.path.join(HERE, n)))
def P(s=""): print(s, flush=True); OUT.append(str(s))
J11, J13, JH = L("nwt27_g11a.json"), L("nwt27_g13a.json"), L("nwt27_hot.json"); FEET, VC, COLD = H.FEET, H.VC, H.COLD; HH = ("h0672", "h0686"); LAW11 = {"canonical": 127.0285, "alt": 95.0820}
for n, ok in (("hot", not JH["controls_bad"]), ("g11a", J11["controls_ok"]), ("g13a", J13["controls_ok"])):
    if not ok: BAD.append(n)
z13 = lambda nm, f: [J13[nm]["keys"][f][h]["G-OUT-M3"] for h in HH]
# the graded key uses the top mass tercile only, all above every v_c of the grid: one number per reading; checked on the arms that were run at v_c = 353 / 372 and 500
for rd in "LH":
    for nm in J13:
        if nm.startswith(rd + "_") and not nm.endswith("swap") and "inf" not in nm and "zero" not in nm:
            for f in FEET:
                d = max(abs(a - b) for a, b in zip(z13(nm, f), z13(rd + "_zero_none", f)))
                if d > 0.02: BAD.append("g13a_side_" + nm + f)
                RES.setdefault("g13a_indep", {})[nm + "|" + f] = d
P(f"NWT27{' MUTATE: the two sides of v_c swapped' if MUT else ''}. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
P(f"G13a does not depend on v_c or on the cold below it on this grid: largest change of Z over the arms run {max(RES['g13a_indep'].values()):.4f}")
WORD = {}
for f in FEET:
    a0 = H.A0[f]
    for rd in "LH":
        rows = []
        for i, vc in enumerate(VC[f]):
            if MUT and i != 2: continue
            for c in COLD:
                if MUT and c not in ("none", "core100"): continue
                kw = dict(mode=rd, swap=MUT); g10 = H.rms(vc, c, a0, swap=MUT); x = float(H.xcop(a0, vc, c, **kw).mean()); B, w = H.gline(lambda **k: H.group_E(a0, vc, c, **kw, **k)); a = J11["arms"][f"swap2|{c}" if MUT else f"{i}|{c}"][f]
                z = z13(f"{rd}_2_none_swap" if MUT else rd + "_zero_none", f)     # the swapped arm was run without cold; a core only adds mass below its own wall and is not needed for the word
                ok = dict(G10a=g10 <= .0660, G13a=max(map(abs, z)) <= 2, XCOP=abs(x) <= .05, groups=w == "FOLLOW"); gr = B["s 0.75"]; lim = max(.10, 2 * gr[1])
                ex = max(g10 / .066 - 1, 0) + max(max(map(abs, z)) / 2 - 1, 0) + max(abs(x) / .05 - 1, 0) + max(abs(gr[0]) / lim - 1, 0); rows.append(dict(vc=vc, cold=c, g10=g10, z=z, x=x, gr=gr, s1=B["s 1"], gw=w, krr=a["krr"], raw=a["raw"], ok=ok, four=all(ok.values()), nf=sum(not v for v in ok.values()) + (a["krr"] > 73.68), ex=ex + max(a["krr"] / 73.68 - 1, 0)))
        best = min(rows, key=lambda q: (q["nf"], q["ex"])); word = "SPEC FOUND" if any(q["four"] and q["krr"] <= 73.68 for q in rows) else "PARTLY" if any(q["four"] and q["krr"] < LAW11[f] for q in rows) else "NO SPEC"; WORD[f"{f}|{rd}"] = word
        P(f"\n[{f}] reading {rd}{' (sets the word)' if rd == 'L' else ' (information)'}: {word}\n   v_c  cold    | G10a .0660 | G11a KRR 73.68 | raw D7 68.71 | G13a Z (2)      | X-COP .05 | groups R2500 FOLLOW")
        for q in rows: P(f"   {q['vc']} {q['cold']:7s} | {q['g10']:.4f} {'ok' if q['ok']['G10a'] else 'X '} | {q['krr']:7.2f} {'ok' if q['krr'] <= 73.68 else 'beats law' if q['krr'] < LAW11[f] - .5 else 'as law' if q['krr'] < LAW11[f] + .5 else 'worse'} | {q['raw']:6.2f} {'ok' if q['raw'] <= 68.71 else 'X'} | {q['z'][0]:+.2f} / {q['z'][1]:+.2f} {'ok' if q['ok']['G13a'] else 'X '} | {q['x']:+.3f} {'ok' if q['ok']['XCOP'] else 'X '} | {q['gr'][0]:+.3f} +- {q['gr'][1]:.3f}, s 1 {q['s1'][0]:+.3f} {q['gw']}")
        P(f"   nearest: v_c {best['vc']}, {best['cold']}; rows missed: " + ", ".join([k for k, v in best["ok"].items() if not v] + (["G11a"] if best["krr"] > 73.68 else []))); RES[f"{f}|{rd}"] = dict(word=word, rows=rows, nearest=[best["vc"], best["cold"]])
if not MUT:
    P("\n== information: how much cold per baryon would the hot rows need? One factor on the share 5.41 M_b(R200), law off (v_c 353 / 372), same for every system")
    for k in (1.0, 1.1, 1.2, 1.3, 1.4, 1.6, 1.8):
        f = "canonical"; a0 = H.A0[f]; h0 = H.halo; H.halo = lambda *a, **q: (lambda r_: ((lambda x: k * r_[0](x)),) + r_[1:])(h0(*a, **q))
        x = float(H.xcop(a0, 353, "none").mean()); B, w = H.gline(lambda **q: H.group_E(a0, 353, "none", **q)); H.halo = h0
        sL, sH = (J13[n]["clusters"][f]["share"] for n in ("L_zero_none", "H_zero_none")); t = (5.41 * k - sL) / (sH - sL); z = z13("L_zero_none", f)[0] * (1 - t) + z13("H_zero_none", f)[0] * t
        P(f"   x {k:.1f} (share {5.41*k:.2f}): X-COP {x:+.3f} {'ok' if abs(x) <= .05 else 'X'}; groups {B['s 0.75'][0]:+.3f}, s 1 {B['s 1'][0]:+.3f} {w}; G13a Z about {z:+.2f} {'ok' if abs(z) <= 2 else 'X'} (straight line between the two readings)"); RES.setdefault("share", {})[k] = (x, B["s 0.75"][0], w, z)
P("\n== words"); [P(f"   {k}: {v}") for k, v in WORD.items()]; P(f"controls failed: {BAD}"); RES["WORD"] = WORD
json.dump(RES, open(os.path.join(HERE, f"nwt27{TAG}.json"), "w"), indent=0, default=float); open(os.path.join(HERE, f"nwt27{TAG}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD or MUT else 0)
