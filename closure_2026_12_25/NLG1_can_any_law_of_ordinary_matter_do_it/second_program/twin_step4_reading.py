"""The reading.  Restartable: every row is one json line in twin_step4_rows.jsonl.  usage: twin_step4_reading.py cls room"""
import sys, os, json, math, numpy as np, twin_common as t
cls = int(sys.argv[1]); rname = sys.argv[2]; dex = dict(full=t.FULL, half=t.HALF)[rname]; rm = t.room(dex)
out = os.path.join(t.HERE, f"twin_step4_c{cls}_{rname}.jsonl")
done = {r["row"]: r for r in map(json.loads, open(out))} if os.path.exists(out) else {}
def put(row, q, **kw):
    r = dict(row=row, cls=cls, room=rname, **{k: q[k] for k in ("T", "chi_all", "chi_c", "chi_d", "k", "n", "viol", "gap", "Tmed", "T99")}, **kw)
    open(out, "a").write(json.dumps(r)+"\n"); done[row] = r; print(row, f"T {r['T']:.2f} k {r['k']}/{r['n']}", kw, flush=True)
def run(row, S, r=rm, **kw):
    if row not in done: put(row, t.test(S, cls, r), nd=int(S.d.sum()), nc=int((~S.d).sum()), **kw)
    return done[row]
D = t.load_dwarfs(); C, _ = t.load_clusters(); S = t.Set(C+D); nm = np.array(S.name); n = len(nm); allb = np.ones(n, bool)
base = run("all bodies", S)
q = t.test(S, cls, rm, ns=1); w = 1/S.e**2
j = w*(q["x"]-S.y)**2; a = np.empty(n); a[~S.d] = w[~S.d]*(q["xc"]-S.y[~S.d])**2; a[S.d] = w[S.d]*(q["xd"]-S.y[S.d])**2
carry = np.nonzero((j > 1e-4) | (a > 1e-4))[0]
json.dump([dict(name=nm[i], dwarf=bool(S.d[i]), chi_joint=j[i], chi_alone=a[i], S=math.exp(S.y[i]), S_best=math.exp(q["x"][i])) for i in np.argsort(-j) if i in set(carry)],
          open(os.path.join(t.HERE, f"twin_step4_c{cls}_{rname}_bodies.json"), "w"), indent=0)
for i in carry:
    k = allb.copy(); k[i] = False; run("out: "+nm[i], S.sub(k))
dd = [i for i in carry if S.d[i]]
drop = {i: base["T"]-done["out: "+nm[i]]["T"] for i in dd}
for lab, order in (("by the fall in T", sorted(dd, key=lambda i: -drop[i])), ("by chi2 carried", sorted(dd, key=lambda i: -j[i]))):
    k = allb.copy(); k[order[:3]] = False; run("three dearest dwarfs out, "+lab, S.sub(k), who=[nm[i] for i in order[:3]])
MV = np.array([b.get("MV", 0) for b in S.b])
run("dwarfs brighter than M_V -7 only", S.sub(~S.d | (MV < -7)))
run("dwarfs fainter than M_V -7 only (extra)", S.sub(~S.d | (MV >= -7)))
f3 = math.log10(3)*(1 if rname == "full" else 0.5)
run("room in mass a factor 3" if rname == "full" else "room in mass a factor root 3", S, t.room((f3, dex[1], dex[2])))
run("no clusters inside 30 kpc", S.sub(S.d | (np.exp(S.lR) >= 30)))
# doubles
MAP = {"Boo I": "bootes_1", "Car II": "carina_2", "Cra II": "crater_2", "Hyd I": "hydrus_1", "Leo IV": "leo_4", "Leo V": "leo_5", "Ret II": "reticulum_2", "Seg 1": "segue_1", "Wil 1": "willman_1"}
L = [l.rstrip("\n").split("\t") for l in open(os.path.join(t.REPO, "real_research/data/arroyopolonio2026_ufd_binary_corrected.tsv")) if not l.startswith("#")]
tab = {MAP[r[0]]: dict(zip(L[0], r)) for r in L[1:] if r[0] in MAP}
for col, lab in (("sig_f", "share of doubles free"), ("sig_f7", "70 in 100 doubles")):
    B = [dict(b) for b in S.b]
    for b in B:
        if b["name"] in tab:
            s, m = float(tab[b["name"]][col]), float(tab[b["name"]][col+"_m1"]); b["S"] = s; b["e"] = math.hypot(math.log(s/(s-m)), .1)
    run("nine dwarfs corrected for doubles, "+lab, t.Set(B))
# choices where the page is silent
run("extra: errors as em/S, not ln", t.Set(t.load_clusters("lin")[0]+t.load_dwarfs("lin")))
run("extra: clusters with 30 stars or more", S.sub(S.d | np.array([b.get("N", 1e9) >= 30 for b in S.b])))
B = [dict(b, M=b["Mdyn"]) if b["kind"] == "c" else b for b in S.b]; run("extra: clusters' own weighed masses", t.Set(B))
sat = {"carina_2", "carina_3", "hydrus_1", "horologium_1", "reticulum_2", "phoenix_2", "delve_2", "pictor_2"}
sag = {"NGC 6715", "Ter 7", "Ter 8", "Arp 2", "Pal 12", "NGC 2419", "NGC 5634", "NGC 4147"}
run("extra: LMC's dwarfs and Sagittarius' clusters out", S.sub(np.array([x not in sat and x not in sag for x in nm])))
tid = {"antlia_2", "crater_2", "bootes_3", "tucana_3", "willman_1", "segue_1", "hercules_1", "tucana_4", "carina_3", "ursa_major_2", "Pal 5", "Pal 14", "Pal 13", "Pal 12", "NGC 5466", "NGC 5053", "E 3", "NGC 7492", "NGC 6101"}
run("extra: bodies with known or suspected tidal wounds out", S.sub(np.array([x not in tid for x in nm])))
# least kind null: every dwarf at the ceiling the clusters give it
if "extra: null with every dwarf at its ceiling" not in done:
    c = t.cost(S.lM, S.lr, S.lR, cls, rm); x0 = q["x"].copy(); x0[S.d] = (x0[~S.d][None, :]+c[np.ix_(S.d, ~S.d)]).min(1)
    k, m, Ts, v, g = t.chance(x0, S.e, c, S.d, base["T"]); feas = (x0[:, None]-x0[None, :]-c).max()
    put("extra: null with every dwarf at its ceiling", dict(base, k=k, n=m, viol=v, gap=g, Tmed=float(np.median(Ts)), T99=float(np.quantile(Ts, .99))), nd=43, nc=131, feasible=float(feas))
# how many dwarfs must be caught out of balance
k = allb.copy(); gone = []
for step in range(1, 25):
    lab = f"dwarfs taken out one after another: {step}"
    if lab in done: k[nm == done[lab]["who"][-1]] = False; gone = done[lab]["who"]; 
    else:
        Z = S.sub(k); T0 = t.test(Z, cls, rm, ns=1)["T"]; best = None
        for i in np.nonzero(k & S.d)[0]:
            kk = k.copy(); kk[i] = False; Q = S.sub(kk); cc = t.cost(Q.lM, Q.lr, Q.lR, cls, rm); T1 = t.three(Q.y, 1/Q.e**2, cc, Q.d)[0]
            if best is None or T1 < best[0]: best = (T1, i)
        k[best[1]] = False; gone = gone+[str(nm[best[1]])]; run(lab, S.sub(k), who=gone)
    if done[lab]["k"] > 50: break
print("DONE")
