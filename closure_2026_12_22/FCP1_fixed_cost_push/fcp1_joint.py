"""FCP1 step 5: the words of section 5. Reads fcp1_light_real.json, fcp1_pairs_run.json, fcp1_pairs_rows.json, fcp1_rest.json; the price from SPARC with CLF3's sample and masses. python3 -B fcp1_joint.py -> fcp1_joint.out, .json. Written before any pair number was seen."""
import os, json, math, numpy as np; ME = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(ME, "..", "..")); LG = []; FT = ("canonical", "alt"); A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); GMS, KPC = 6.6743e-11 * 1.98892e30, 3.0856776e19; J = {}
def P(s=""): print(s, flush=True); LG.append(s)
R = lambda n: json.load(open(f"{ME}/{n}.json")); LI, PA, PR, RE = R("fcp1_light_real"), R("fcp1_pairs_run"), R("fcp1_pairs_rows"), R("fcp1_rest"); Y = LI["y0"]; YR = PR["y0"]; gal = lambda t: "OPEN" if t < 3 else "ONLY STRAINED" if t < 5 else "SHUT"; ev = lambda t: "ONE WINDOW" if t < 3 else "STRAINED" if t < 5 else "SHUT"
D_ = os.path.join(REPO, "real_research", "data"); SP = {}; GA = []
for line in open(D_ + "/SPARC_Lelli2016c.mrt"):
    t = line.split()
    if len(t) != 19: continue
    try: v = [float(q) for q in t[1:18]]; SP[t[0]] = dict(inc=v[4], L=v[6], HI=v[12], Q=v[16])
    except ValueError: pass
for n, q in SP.items():
    f = f"{D_}/sparc_data/{n}_rotmod.dat"
    if q["Q"] > 2 or q["inc"] < 30 or not os.path.exists(f): continue
    a = np.loadtxt(f, comments="#", ndmin=2); a = a[a[:, 1] > 0]; GA.append(((.5 * q["L"] + 1.33 * q["HI"]) * 1e9, a[-1, 0]))
GA = np.array(GA); MID = np.array((10.5, 10.85, 11.1, 11.35)); P(f"{len(GA)} SPARC galaxies of CLF3's sample; y0: " + " ".join(f"{y:g}" for y in Y))
def beyond(f, N, X): lx = np.interp(np.log10(GA[:, 0]), MID + np.log10(N), np.log(X)); x = np.exp(lx); return float((GA[:, 1] > np.sqrt(GMS * GA[:, 0] / A0[f]) / KPC * np.sqrt(x * (x + 1))).mean())
for f in FT:
    p = np.array(PA["S"][f"{f}|main"]); c, c3 = RE[f]["C"], RE[f]["C3"]; J[f] = dict(C=c)
    for ver, key in (("MAIN", "light"), ("FILLED", "filled")):
        l = np.array([LI[key][f][f"{y:g}"] for y in Y]); T = np.hypot(l, p); i = int(T.argmin()); T3 = math.hypot(T[i], c); v = LI["rows"]["main"][f]["y"][f"{Y[i]:g}"]; N, X = (v["N"], v["X"]) if ver == "MAIN" else (v["fullN"], [1 / Y[i]] * 4); s = beyond(f, N, X); P(f"\n{ver}, {f}: light " + " ".join(f"{x:.2f}" for x in l)); P("    pairs " + " ".join(f"{x:.2f}" for x in p)); P("    together " + " ".join(f"{x:.2f}" for x in T)); al = {}
        for r in ("R x 0.85", "R x 1.15", "kept to 1.2"): q = np.array(PR["S"][f"{f}|{r}"]); t = np.hypot([l[Y.index(y)] for y in YR], q); al[r] = float(t.min()); P(f"    {r}: pairs at y0 {' '.join(f'{y:g}' for y in YR)}: " + " ".join(f"{x:.2f}" for x in q) + f"; least together {t.min():.2f} {gal(t.min())}{' CHANGES' if gal(t.min()) != gal(T[i]) else ''}")
        t3 = math.hypot(T[i], c3); g = gal(T[i]) + (" [ROTATION CURVES AGAINST]" if s > .05 else ""); fr = [k for k, x in al.items() if gal(x) != gal(T[i])]; fr3 = [k for k, x in al.items() if ev(math.hypot(x, c)) != ev(T3)] + (["common cluster error 0.3"] if ev(t3) != ev(T3) else []); open_ = [Y[k] for k in np.flatnonzero(T < 3)]
        P(f"    best y0 {Y[i]:g}: together {T[i]:.2f}, clusters {c:.2f}, everything {T3:.2f} ({t3:.2f} with common cluster error 0.3); below 3 at y0 {open_}; mass factor {np.round(N, 2).tolist()}, share {np.round(X, 1).tolist()}; SPARC beyond the rim {100 * s:.1f} per cent"); P(f"WORD {ver} {f}: galaxies {g}{', FRAGILE (' + ', '.join(fr) + ')' if fr else ''}; everything {ev(T3)}{', FRAGILE (' + ', '.join(fr3) + ')' if fr3 else ''}")
        J[f][ver] = dict(T=float(T[i]), y0=Y[i], T3=T3, T3c=t3, word=g, everything=ev(T3), fragile=fr, fragile3=fr3, light=l.tolist(), pairs=p.tolist(), together=T.tolist(), beyond=s, rows=al, open=open_)
    old = dict(canonical=3.36, alt=4.09)[f]; P(f"    against KWH1's {old}: least here {J[f]['MAIN']['T']:.2f}, {'more than 1 below: better, if the blind program agrees' if J[f]['MAIN']['T'] < old - 1 else 'NOT BETTER'}")
json.dump(J, open(ME + "/fcp1_joint.json", "w"), indent=0); P("\nTermination line: FCP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(ME + "/fcp1_joint.out", "w").write("\n".join(LG) + "\n")
