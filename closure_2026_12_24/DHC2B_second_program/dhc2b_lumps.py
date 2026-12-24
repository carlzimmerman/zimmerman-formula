"""DHC2B addendum A (ADDENDUM_A.md): a share u of a cluster's charge arrives inside galaxies and cannot break.   python3 -B dhc2b_lumps.py check | run N | grade
The library is dhc2b_lib.py with four more changes to GWP14B's sources, built in a folder of its own (_external_data/dhc2b/lumps). Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, time; sys.dont_write_bytecode = True; H0 = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H0)
s_ = open(H0 + "/dhc2b_lib.py").read(); a_ = 'BIG = ROOT + "/_external_data/dhc2b"'; b_ = "def text(name):"; assert s_.count(a_) == 1 and s_.count(b_) == 1
MORE = '''PATCH["meet.h"].append(("int ci=f[i]==1,cj=f[j]==1;if(!ci&&!cj)continue;", "int ci=f[i]==1,cj=f[j]==1;if(!ci&&!cj)continue;if(x->vc2&&(x->vc2[i]<0||x->vc2[j]<0))continue;"))
PATCH["shell.c"] += [("seed,q,hold;", "seed,q,hold,ush,ufree;"), ("f1[i]=!p->allfree;\\n", "f1[i]=!p->allfree;char*mk=malloc(n);for(int i=0;i<n;i++){mk[i]=p->ush>=1||((uint32_t)(i+1)*2654435761u)/4294967296.<p->ush;if(mk[i]&&p->ufree)f1[i]=0;}\\n"),
    ("vc2[s]=p->G*pm[s]/k[s].r;", "vc2[s]=mk[i]?(p->ufree?-1:1e300):p->G*pm[s]/k[s].r;"), ("free(got);free(vc2);", "free(got);free(vc2);free(mk);")]
PATCH["model.py"] += [("seed q hold'", "seed q hold ush ufree'"), ("rmin=10., hold=0.):", "rmin=10., hold=0., ush=0., ufree=0.):"), ("wid, seed, q, hold, push, 1, 1, 1,", "wid, seed, q, hold, ush, ufree, push, 1, 1, 1,"), ("wid, seed, q, 0., 1, 0, 0, 1,", "wid, seed, q, 0., 0., 0., 1, 0, 0, 1,")]
'''
exec(compile(s_.replace(a_, a_[:-1] + '/lumps"').replace(b_, MORE + b_), H0 + "/dhc2b_lib.py", "exec"), globals())
import json, numpy as np; from multiprocessing import Pool
MAIN = ROOT + "/_external_data/dhc2b"; LG = []; P_ = lambda s="": (print(s, flush=True), LG.append(s)); US = {"7": 1 / 7, "4": .25, "2": .5}
LV = {f"{r}{k}": dict(hold=1 / 6, ush=u, ufree=float(r == "K")) for r in "PK" for k, u in US.items()}; GD.VARS.update(LV); GP.V.update(LV); ours = lambda v: BIG if v in LV else MAIN if v in VAR else OLD
def job(a): t = time.time(); (GD.one if a[0] == "c" else GP.one)(a[1:]); return a, time.time() - t
def agree(g): return min(g) <= .1 and max(g) >= -.1
def cl(v, f): c = SC.hist(v, f); return SC.word({e: c[e] for e in E3}), c
q = lambda K, b: (K / M.Klaw(b)).mean(0)
if __name__ == "__main__":
    md = sys.argv[1]; os.nice(10); F = lambda v: " ".join("%+.2f" % x for x in v)
    if md == "check":
        bad = {}
        def ok(n, c, s): bad[n] = bad.get(n, 0) + (not c); P_(("PASS " if c else "FAIL ") + s)
        a = np.load(name("CLASH", "alt", .25, "h6")); b = M.cluster("CLASH", "alt", .25, hold=1 / 6, **M.SETTING); x = np.abs(a["K"] / b[0] - 1).max(); ok("all", x == 0, f"u = 0 gives DHC2B's own run back, CLASH-like, alt, 0.25: {x:.1e}")
        for f, k in (("canonical", "XCOP"), ("alt", "CLASH")):
            a = np.load(name(k, f, .4, "nobreak")); b = M.cluster(k, f, .4, hold=1 / 6, ush=1., **M.SETTING); x = np.log10(q(b[0], b[1]) / q(a["K"], a["b"])); ok("P", np.abs(x[1:]).max() < .05, f"reading P, u = 1 against GWP14B's run in which nothing breaks, {k} {f} 0.4, dex at 50 100 150 200 300 500 700 1000 kpc: {F(x)} (0.05 allowed from 100 on)")
            b = M.cluster(k, f, .4, hold=1 / 6, ush=1., **{**M.SETTING, "wb": 1e30}); x = np.abs(a["K"] / b[0] - 1).max(); ok("P2", x < 1e-9, f"    D1: the same with the breaking speed out of reach gives that run back: {x:.1e} of the pull (1e-9 allowed)")
        for k in KD:
            a = np.load(name(k, "canonical", .4, "ctrl")); b = M.cluster(k, "canonical", .4, hold=1 / 6, ush=1., ufree=1., **M.SETTING); x = np.log10(b[0].mean(0) / a["K"].mean(0))[[1, 4]]; ok("K", np.abs(x).max() < .05, f"reading K, u = 1 against GWP14B's ordinary halo, {k} 0.4, dex at 100 and 300 kpc: {F(x)} (0.05 allowed)")
        P_("ALL PASS" if not any(bad.values()) else "FAILED: " + ", ".join(n for n, c in bad.items() if c)); P_(END); open(HERE + "/dhc2b_lumps_check.out", "w").write("\n".join(LG) + "\n"); sys.exit(int(any(bad.values())))
    known = open(HERE + "/dhc2b_lumps_check.out").read(); fail = known.split("FAILED: ")[1].split("\n")[0].split(", ") if "FAILED: " in known else []; assert "all" not in fail
    if "P2" not in fail: fail = [x for x in fail if x != "P"]   # DEPARTURES.md, D1
    if md == "run":
        J = [("c", k, f, e, r + u) for u in "472" for r in "PK" for e in E3 for f in FO for k in KD] + [("g", r + "4", st, f, e) for r in "PK" for e in (.4, .25) for f in FO for st in (1, 2)]; t = time.time()
        with Pool(int(sys.argv[2])) as p:
            for i, (a, s) in enumerate(p.imap(job, J, 1)): print(f"{i + 1} of {len(J)}, {time.time() - t:.0f} s | {a} {s:.0f} s", flush=True)
        print("done"); sys.exit()
    OUT = {}; C3 = lambda c, i: " ".join("%+.2f" % c[e][i][0] for e in E3); L = {"P": "one push for all, marked charge never breaks", "K": "each halo keeps to itself"}
    for f in FO:
        P_(f"\n{f}"); w, c = cl("h6", f); P_(f"  no share (DHC2B's vote): clusters {w}: in errors at 100 | 300 kpc, histories 0.4 0.25 0.6: {C3(c, 0)} | {C3(c, 1)}")
        for r in "PK":
            W = {}
            for u in "742": W[u], c = cl(r + u, f); P_(f"  reading {r}, share 1/{u}: clusters {W[u]}: {C3(c, 0)} | {C3(c, 1)}; alone at 100 kpc X-COP {F(c[e][0][1] for e in E3)}, CLASH {F(c[e][0][2] for e in E3)}")
            z = lambda v, k, e: (lambda z: q(z["K"], z["b"]))(np.load(name(k, f, e, v)))
            for u in "742": P_(f"    share 1/{u}, cold pull against no share, dex, 50 100 150 200 300 500 700 1000 kpc: " + "; ".join(f"{k} {e} {F(np.log10(z(r + u, k, e) / z('h6', k, e)))}" for k in KD for e in E3))
            g = [[GP.miss(r + "4", st, f, e)[0] for st in (1, 2)] for e in (.4, .25)]; P_(f"    groups, share 1/4, gas alone and doubled, 0.4: {F(g[0])} {'agree' if agree(g[0]) else 'MISS'}; 0.25: {F(g[1])} {'agree' if agree(g[1]) else 'MISS'}")
            word = "NO WORD (known answer)" if r in fail or r + "2" in fail else "NO PRICE" if W["7"] == W["4"] == "FITS" else "A PRICE"; OUT[f"{f} {r}"] = dict(word=word, half=W["2"], groups=[bool(agree(x)) for x in g]); P_(f"  WORD {f}, {L[r]}: {word} (at a half: {W['2']})")
    P_("\n" + END); open(HERE + "/dhc2b_lumps.out", "w").write("\n".join(LG) + "\n"); json.dump(OUT, open(HERE + "/dhc2b_lumps.json", "w"), indent=1)
