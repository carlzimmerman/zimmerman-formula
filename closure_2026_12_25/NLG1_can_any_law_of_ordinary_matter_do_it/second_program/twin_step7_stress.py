"""Stress rows of my own (no word): (a) word rows with 10,000 sets and with the least kind null (every dwarf at its ceiling);
(b) the clusters' spread defined otherwise; (c) the bright-dwarf row without NGC 2419; (d) all doubts at once."""
import sys, os, json, math, numpy as np, twin_common as t
out = os.path.join(t.HERE, "twin_step7.jsonl"); done = {(r["row"], r["cls"]): r for r in map(json.loads, open(out))} if os.path.exists(out) else {}
D = t.load_dwarfs(); C, _ = t.load_clusters(); S = t.Set(C+D); nm = np.array(S.name); MV = np.array([b.get("MV", 0) for b in S.b]); N = np.array([b.get("N", 1e9) for b in S.b])
def run(row, Z, cls, rm=t.room(t.FULL), ns=10000):
    if (row, cls) in done: r = done[row, cls]
    else:
        c = t.cost(Z.lM, Z.lr, Z.lR, cls, rm); w = 1/Z.e**2; T, A, _, _ = t.three(Z.y, w, c, Z.d)
        k, n, Ts, v, g = t.chance(A["x"], Z.e, c, Z.d, T, ns, 5, block=1000)
        x0 = A["x"].copy(); x0[Z.d] = (x0[~Z.d][None, :]+c[np.ix_(Z.d, ~Z.d)]).min(1)
        k2, n2, Tc, v2, g2 = t.chance(x0, Z.e, c, Z.d, T, ns, 6, block=1000)
        r = dict(row=row, cls=cls, T=T, k=k, n=n, k_ceiling=k2, viol=max(v, v2)); open(out, "a").write(json.dumps(r)+"\n")
    print(f"class {cls} {row:75s} T {r['T']:7.2f} chance {r['k']/r['n']:.4f}  with every dwarf at its ceiling {r['k_ceiling']/r['n']:.4f}", flush=True)
f3 = t.room((math.log10(3), .1, .05))
# other spreads for the clusters
p = os.path.join(t.REPO, "real_research/data/globular_clusters/"); prof = {}; s0 = {}; Rs = {}
for l in open(p+"baumgardt_gc_veldisp_profiles.tsv", encoding="utf-8"):
    f = l.rstrip("\n").split("\t")
    if len(f) == 7 and f[6].strip() == "RV": prof.setdefault(f[0].strip(), []).append([float(q) for q in f[1:6]])
import re
rows = [l.rstrip("\n").split("\t") for l in open(p+"baumgardt_gc_parameters.tsv", encoding="utf-8") if not l.startswith("#")]; H = rows[0]
for l in rows[1:]:
    q = re.split(r"\s{2,}", l[0].strip())[0]; s0[q] = float(l[H.index("sigma0[km/s]")]); Rs[q] = t._num(l[H.index("R_sun[kpc]")])
alt = {}
for b in C:
    a = np.array(prof[b["name"]]); q = t.NAMEFIX.get(b["name"], b["name"]); R = a[:, 0]/206265*Rs[q]*1e3/b["r"]; o = np.argsort(R); a, R = a[o], R[o]
    P = (1+R**2)**-.25; e = .5*(a[:, 3]+a[:, 4]); amp = (P*a[:, 2]/e**2).sum()/(P**2/e**2).sum()               # Plummer curve through the bins
    ed = np.r_[0, .5*(R[1:]+R[:-1]), np.inf]; F = 1-1/(1+ed**2); L = np.diff(F); lw = math.sqrt((L*a[:, 2]**2).sum())        # bins weighted by the light they stand for
    alt[b["name"]] = dict(plum=amp*math.sqrt(2/3), light=lw, s0=s0[q], out=a[R > 1, 1].sum()/a[:, 1].sum())
def new(key): return t.Set([dict(b, S=alt[b["name"]][key]) if b["kind"] == "c" else b for b in S.b])
def newmax(): return t.Set([dict(b, S=max(b["S"], *[alt[b["name"]][k] for k in ("plum", "light", "s0")])) if b["kind"] == "c" else b for b in S.b])
if __name__ == "__main__":
    print("share of the measured stars outside the half-light radius, and other spreads, for the clusters that carry the price")
    for q in ("Pal 14", "Pal 4", "Pal 3", "Pal 5", "Pal 13", "Pyxis", "Sgr 2", "Ter 7", "NGC 2419", "NGC 5053", "NGC 5466", "NGC 7492"):
        b = next(b for b in C if b["name"] == q); print(f"  {q:9s} S {b['S']:.2f}  outside {alt[q]['out']:.2f}  Plummer curve {alt[q]['plum']:.2f}  weighted by light {alt[q]['light']:.2f}  table's central {alt[q]['s0']:.2f}")
    al = [alt[b["name"]] for b in C]; r = np.array([[a[k]/b["S"] for k in ("plum", "light", "s0")] for a, b in zip(al, C)])
    print("  all 131: median share outside", round(float(np.median([a["out"] for a in al])), 2), "; median ratio to the page's spread: Plummer, light, central", np.round(np.median(r, 0), 3))
    for cls in (1, 2):
        run("all bodies", S, cls); run("room in mass a factor 3", S, cls, f3)
        run("dwarfs brighter than -7", S.sub(~S.d | (MV < -7)), cls)
        run("dwarfs brighter than -7, NGC 2419 out", S.sub((~S.d | (MV < -7)) & (nm != "NGC 2419")), cls)
        run("dwarfs brighter than -7, clusters' spread weighted by light", new("light").sub(~S.d | (MV < -7)), cls)
        run("dwarfs brighter than -7, clusters' spread from Plummer curve", new("plum").sub(~S.d | (MV < -7)), cls)
        run("clusters' spread weighted by light", new("light"), cls); run("clusters' spread from Plummer curve", new("plum"), cls)
        run("clusters' spread = the table's central one", new("s0"), cls); run("clusters' spread = largest of the four", newmax(), cls)
        run("Pal 14, Pal 4, Pyxis out", S.sub(~np.isin(nm, ["Pal 14", "Pal 4", "Pyxis"])), cls)
        run("clusters with 50 stars or more", S.sub(N >= 50), cls); run("clusters with 100 stars or more", S.sub(N >= 100), cls)
    # all doubts at once, class 1
    tid = {"antlia_2", "crater_2", "bootes_3", "willman_1", "segue_1", "hercules_1", "tucana_4", "carina_3", "ursa_major_2", "Pal 5", "Pal 14", "Pal 13", "Pal 12", "NGC 5466", "NGC 5053", "E 3", "NGC 7492", "NGC 6101"}
    Z = newmax(); keep = (N >= 30) & np.array([x not in tid for x in nm]); run("largest of the four spreads, 30 stars or more, tidal wounds out", Z.sub(keep), 1); run("the same, room in mass a factor 3", Z.sub(keep), 1, f3)
