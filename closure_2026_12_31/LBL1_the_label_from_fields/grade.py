#!/usr/bin/env python3
"""LBL1 grades of FROZEN_CRITERIA.md, tests A, B, D, sabotage S1, S2, S4 and known answer K4, from _external_data/lbl1/runs. Test C: test_c.py. python3 -B grade.py
Written while the runs were going, before any of their outcomes was read."""
import glob, json, os, re
import numpy as np
RUN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "_external_data", "lbl1", "runs"); R = {}
for f in glob.glob(RUN+"/*.json"):
    m = re.match(r"P_(\w+?)_(\w+)_d(\d)_(orig|place_t|sph_t|deep_t|lock_t)\.json", os.path.basename(f))
    if m: R[m[1], m[2], int(m[3]), m[4]] = json.load(open(f))          # rule M's runs lie in the same folder and are graded in rule_m/
CL = [(g, o, d) for d in (1, 2) for g in ("1e11", "3e10") for o in ("o1000_150", "round500")]
draws = [d for d in (1, 2) if all((g, o, d, "orig") in R for g in ("1e11", "3e10") for o in ("alone", "o1000_150", "round500"))]
M = lambda r: np.array([x["all"][0] for x in r["out"]]); word = {}
snap = lambda k, t: np.load(f"{RUN}/P_{k[0]}_{k[1]}_d{k[2]}_{k[3]}_t{t}.npz")
print(f"runs in: {len(R)} of 41; draws complete for orig: {draws}\n\nA. share of the cold bits inside 100 kpc for which 'held by the galaxy' comes out the same as by RULES.md. Each cell: lowest of the snapshots at 1 to 5 billion years")
print(f"  {'run':28s} | {'bits':>6s} | calm: lead  spheres  place | all: lead  spheres  place | broken: lead  spheres  place")
def rows(k):
    r = R[k]; a = np.array([[x["agree"][z] for z in ("calm", "all", "X")] for x in r["out"][10::10]], float); return a
A = {}
for rule in ("orig", "place_t", "sph_t"):
    for k in sorted(R):
        if k[3] != rule or k[1] not in ("alone", "o1000_150", "round500"): continue
        a = rows(k); A[k] = a; lo = a.min(0); print(f"  {k[0]:5s}{k[1]:10s} draw {k[2]} {rule:7s} | {int(a[:, 1, 0].min()):6d} | {lo[0, 1]:9.3f} {lo[0, 2]:8.3f} {lo[0, 3]:6.3f} | {lo[1, 1]:8.3f} {lo[1, 2]:8.3f} {lo[1, 3]:6.3f} | {lo[2, 1]:11.3f} {lo[2, 2]:8.3f} {lo[2, 3]:6.3f}")
v = np.array([A[k] for k in A if k[3] == "orig" and k[2] in draws])          # runs, snapshots, rows, numbers
if len(v):
    a1 = v[:, :, 0, 2].min() >= .98 and v[:, :, 1, 2].min() >= .95; a2 = v[:, :, 0, 3].min() >= .98 and v[:, :, 1, 3].min() >= .95
    word["A"] = "HOLDS" if a1 and a2 else "ON SPHERES ONLY" if a1 else "FAILS"; s1 = v[:, :, 0, 1].min() < .98
    n = v[:, :, 1, 0].sum(); w = lambda row, c: (v[:, :, row, c]*v[:, :, row, 0]).sum()/max(v[:, :, row, 0].sum(), 1)
    print(f"  orig runs, all snapshots: lowest calm {v[:,:,0,2].min():.4f} spheres, {v[:,:,0,3].min():.4f} place, {v[:,:,0,1].min():.4f} lead; lowest all {v[:,:,1,2].min():.4f}, {v[:,:,1,3].min():.4f}, {v[:,:,1,1].min():.4f}")
    print(f"  over all bits of those snapshots ({int(n)}): calm {w(0,2):.4f} spheres, {w(0,3):.4f} place, {w(0,1):.4f} lead; all {w(1,2):.4f}, {w(1,3):.4f}, {w(1,1):.4f}; broken {w(2,2):.4f}, {w(2,3):.4f}, {w(2,1):.4f}")
    print(f"  WORD A: {word['A']}   (A1 spheres {'yes' if a1 else 'no'}, A2 place {'yes' if a2 else 'no'}; kill line {'CROSSED' if v[:,:,0,2].min() < .95 else 'not crossed'})   S1, the lead must miss: {'REFUSED as it must be' if s1 else 'NOT REFUSED, test A has no teeth'}")
    print("  where the bits that differ sit (orig runs in the cluster, all snapshots): radius | calm: bits, differ on spheres, differ at the place (of them held at the place only) | broken: the same")
    T = {}
    for k in A:
        if k[3] != "orig" or k[1] == "alone" or k[2] not in draws: continue
        for t in range(1, 6):
            z = snap(k, t); ns = len(z["st"])-len(z["hg"]); st, h, hh = z["st"][ns:], z["held"][ns:] > 0, z["l_holds"] > 0; r = np.linalg.norm(z["x"][ns:], axis=1)
            for lo, hi in ((0, 10), (10, 30), (30, 60), (60, 100), (100, 1e9)):
                b = (r >= lo) & (r < hi); q = T.setdefault((lo, hi), np.zeros(8))
                for j, m in ((0, b & (st == 1)), (4, b & (st == 3))): q[j:j+4] += [m.sum(), (hh[1] != h)[m].sum(), (hh[2] != h)[m].sum(), (hh[2] & ~h)[m].sum()]
    for (lo, hi), q in T.items(): print(f"    {lo:3.0f} to {hi if hi < 1e8 else np.inf:4.0f} kpc | {q[0]:6.0f} {q[1]/max(q[0],1):7.4f} {q[2]/max(q[0],1):7.4f} ({q[3]/max(q[2],1):.2f}) | {q[4]:6.0f} {q[5]/max(q[4],1):7.4f} {q[6]/max(q[4],1):7.4f} ({q[7]/max(q[6],1):.2f})")
print("\nB. mass inside 4/3 Re, log10 of cluster over alone, mean of the last five outputs; in brackets less orig with the same draw")
B = {}
for g, o, d in CL:
    al = R.get((g, "alone", d, "orig"))
    if al is None: continue
    line = f"  {g:5s}{o:10s} draw {d} |"
    for rule in ("orig", "sph_t", "place_t", "deep_t"):
        r = R.get((g, o, d, rule))
        if r is None: line += f" {rule:7s}        -          |"; continue
        B[g, o, d, rule] = np.log10(M(r)/M(al))[-5:].mean(); line += f" {rule:7s} {B[g, o, d, rule]:+.3f} ({B[g, o, d, rule]-B.get((g, o, d, 'orig'), np.nan):+.3f}) |"
    s = [R[g, o, d, x]["out"][-1]["share"] for x in ("orig", "sph_t", "place_t") if (g, o, d, x) in R]; print(line+" end shares G/C/broken "+"  ".join("/".join(f"{y:.2f}" for y in x) for x in s))
def b(rule, keys=None):
    k = [x for x in CL if (*x, rule) in B and (*x, "orig") in B and (x in keys if keys else True)]; full = [d for d in (1, 2) if all((g, o, d) in k for g, o, e in CL if e == d)] if not keys else [1]
    k = [x for x in k if x[2] in full]; v = np.array([B[(*x, rule)] for x in k]); e = np.array([B[(*x, rule)]-B[(*x, "orig")] for x in k]); return v, e, full
for rule in ("orig", "sph_t", "place_t"):
    v, e, full = b(rule)
    if not len(v): continue
    ok = -.035 <= v.mean() <= .045 and abs(e.mean()) <= .020; word["B "+rule] = "HOLDS" if ok else "MISSES"
    print(f"  {rule:7s}: {len(v)} runs, draws {full}: mean {v.mean():+.4f} (scatter {v.std(ddof=1):.3f}), less orig {e.mean():+.4f} +- {e.std(ddof=1)/np.sqrt(len(e)) if rule != 'orig' else 0:.4f}, furthest {e[abs(e).argmax()]:+.3f}"+("" if rule == "orig" else f"   WORD B {rule}: {word['B '+rule]}"+("  KILL LINE CROSSED" if v.mean() < -.1 else "")))
v, e, _ = b("deep_t", [("1e11", "o1000_150", 1), ("3e10", "round500", 1)])
if len(v) == 2: s2 = v.mean() < -.035 or abs(e.mean()) > .020; print(f"  S2, deep_t must miss: mean {v.mean():+.3f}, less orig {e.mean():+.3f}: {'REFUSED as it must be' if s2 else 'NOT REFUSED, test B has no teeth'}")
if ("1e11", "alone", 1, "place_t") in R: q = np.log10(M(R["1e11", "alone", 1, "place_t"])/M(R["1e11", "alone", 1, "orig"]))[-5:].mean(); print(f"  K4, alone, place_t less orig: {q:+.4f} {'HOLDS' if abs(q) < .01 else 'FAILS'}")
for rule in ("sph_t", "place_t"):
    q = np.array([R[k]["out"][-1]["letgo"] for k in R if k[3] == rule and k[1] in ("o1000_150", "round500")])
    if len(q): print(f"  {rule:7s}: let go per run {q[:,0].mean():.0f} of 10000 bits, paid for it {(q[:,2].sum()/max(q[:,0].sum(),1)):.0f} (km/s)^2 a bit")
print("\nD. two kinds in one lone galaxy, 1e11, at 5 billion years. Share of the smaller kind in the calm charge inside 146.7 kpc; log10 of the mass inside 4/3 Re, 10, 30, 100 kpc over the start (the law), mean of the last five outputs")
dok, have, teeth = True, 0, None
for k in sorted(R):
    if k[1][:3] not in ("two", "one"): continue
    st = []; 
    for t in range(1, 6): z = snap(k, t); ns = len(z["st"])-len(z["hg"]); r = np.linalg.norm(z["x"][ns:], axis=1) < 146.7; n = [(z["st"][ns:][r] == i).sum() for i in (1, 2)]; st.append(min(n)/max(sum(n), 1))
    o = np.array([x["all"][:4] for x in R[k]["out"]]); q = np.log10(o[-5:].mean(0)/o[0]); near = abs(q).max() <= .10
    print(f"  {k[1]} draw {k[2]} {k[3]:7s} | smaller kind at 1..5: "+" ".join(f"{x:.4f}" for x in st)+f" | mass {' '.join(f'{x:+.3f}' for x in q)} {'on the law' if near else 'OFF the law'} | calm and broken at the end {1-R[k]['out'][-1]['share'][2]:.3f} {R[k]['out'][-1]['share'][2]:.3f}")
    if k[1][:3] == "two" and k[3] == "place_t":
        c = R.get((k[0], "one"+k[1][3:], k[2], k[3])); have += 1; dok &= st[-1] <= .05 and near
    if k[3] == "lock_t": teeth = st[-1] > .05
if have: word["D"] = ("HOLDS" if dok else "MISSES")+f" ({have} of 4 runs in)"; print(f"  WORD D: {word['D']}   S4, lock_t must keep two kinds: {'-' if teeth is None else 'REFUSED as it must be' if teeth else 'NOT REFUSED, test D has no teeth'}")
print("\nwords:", word)
