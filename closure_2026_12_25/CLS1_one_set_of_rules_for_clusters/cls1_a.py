"""CLS1 test A (FROZEN_CRITERIA.md 0d1c74c1dd): round clusters and groups with part of the charge arriving inside galaxies, under the one set of rules.   python3 -B cls1_a.py check | run N | grade
HOD3B's library (GWP14B's program, read only, with settled charge and the speed limit) with DHC2B addendum A's marked share put in; built in _external_data/cls1/a. Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, time, json; sys.dont_write_bytecode = True; H0_ = os.path.dirname(os.path.abspath(__file__)); H1_ = H0_ + "/../HOD3B_second_cluster_program"
s_ = open(H1_ + "/hod3b_lib.py").read(); a_ = 'BIG = ROOT + "/_external_data/hod3b"'; b_ = "def text(name):"; assert s_.count(a_) == 1 and s_.count(b_) == 1
EXTRA = '''
MORE["meet.h"].append(("int ci=f[i]==1,cj=f[j]==1;if(!ci&&!cj)continue;", "int ci=f[i]==1,cj=f[j]==1;if(!ci&&!cj)continue;if(x->vc2&&(x->vc2[i]<0||x->vc2[j]<0))continue;"))
MORE["shell.c"] += [("seed,q,hold,lam,sm,fcon;", "seed,q,hold,lam,sm,fcon,ush,ufree;"), ("f1[i]=!p->allfree;\\n", "f1[i]=!p->allfree;char*mk=malloc(n);for(int i=0;i<n;i++){mk[i]=p->ush>=1||((uint32_t)(i+1)*2654435761u)/4294967296.<p->ush;if(mk[i]&&p->ufree)f1[i]=0;}\\n"),
    ("vc2[s]=p->G*pm[s]/k[s].r;", "vc2[s]=mk[i]?(p->ufree?-1:1e300):p->G*pm[s]/k[s].r;"), ("free(got);free(vc2);", "free(got);free(vc2);free(mk);")]
MORE["model.py"] += [("k wb wid seed q hold lam sm fcon'", "k wb wid seed q hold lam sm fcon ush ufree'"), ("fcon=0., letter=1):", "fcon=0., letter=1, ush=0., ufree=0.):"), ("fcon * VK, push,", "fcon * VK, ush, ufree, push,"), ("seed, q, 0., 0., 0., 0., 1, 0, 0, 1,", "seed, q, 0., 0., 0., 0., 0., 0., 1, 0, 0, 1,")]
'''
ns_ = dict(__file__=os.path.abspath(H1_ + "/hod3b_lib.py"), __name__="cls1_a_lib"); exec(compile(s_.replace(a_, a_[:-6] + 'cls1/a"').replace(b_, EXTRA + b_), "hod3b_lib(cls1)", "exec"), ns_)
M, GD, GP, SC, ROOT, D2, OLD, BIG = (ns_[k] for k in ("M", "GD", "GP", "SC", "ROOT", "D2", "OLD", "BIG")); HB = ROOT + "/_external_data/hod3b"; import numpy as np; from multiprocessing import Pool
assert BIG.endswith("/cls1/a"); END = "CLS1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
FO = ("canonical", "alt"); KD = ("XCOP", "CLASH"); E3 = (.4, .25, .6); E4 = (.33, .5, .3, .55); SH = dict(M=(.18, .42), H=(.35, .81)); LIM = dict(N={}, Y=dict(lam=.2), S=dict(s_v=2.))
VAR = {f"{l}{h}{w}_{'c' if g == 0 else 'g'}": dict(hold=1 / 6, ush=SH[h][g], ufree=1., letter=1, seed=int(w), **LIM[l]) for l in LIM for h in SH for w in "123" for g in (0, 1)}
for k in VAR:
    if VAR[k]["seed"] == 1: del VAR[k]["seed"]
GD.VARS.update(VAR); GP.V.update(VAR)
where = lambda v: BIG if v in VAR else HB if v[:2] in ("Y1", "Y2", "S2") and "_" in v else D2 + "/lumps" if v in ("K7", "K4", "K2") else D2 if v == "h6" else OLD
def name(kind, foot, e, v): return os.path.join(where(v), f'cl_{v}_{kind}_{"canonical" if v.startswith("ctrl") else foot}_{e}.npz')
def gname(v, st, f, e): return os.path.join(where(v), f"grp_{v}_{st}_{f}_{e}.npz")
GD.name = SC.name = name; GP.fn = gname; LG = []; P_ = lambda s="": (print(s, flush=True), LG.append(s))
VOTE = dict(canonical="N", alt="Y")
def job(a): t = time.time(); (GD.one if a[0] == "c" else GP.one)(a[1:]); return a, time.time() - t
agree = lambda g: min(g) <= .1 and max(g) >= -.1
def jobs():
    J = []
    for w, h_ in (("1", E3), ("1", E4), ("2", E3), ("3", E3)):
        for f in FO:
            for h in SH:
                v = VOTE[f] + h + w; J += [("c", k, f, e, v + "_c") for e in h_ for k in KD]
                if h_ is E3: J += [("g", v + "_g", st, f, e) for e in (.4, .25) for st in (1, 2)]
    for l in "NS":
        for h in SH: J += [("c", k, "alt", e, f"{l}{h}1_c") for e in E3 for k in KD] + [("g", f"{l}{h}1_g", st, "alt", e) for e in (.4, .25) for st in (1, 2)]
    return J
def grade1(v, f):
    c = SC.hist(v + "_c", f); w = SC.word({e: c[e] for e in E3}); g = [[GP.miss(v + "_g", st, f, e)[0] for st in (1, 2)] for e in (.4, .25)]; return w, c, g
def word(a, b):
    """two shares, each (clusters' word, numbers, groups)"""
    return "HOLDS" if all(x[0] == "FITS" and all(map(agree, x[2])) for x in (a, b)) else "DOES NOT" if any(x[0].startswith("SHUT") for x in (a, b)) else "CANNOT TELL"
if __name__ == "__main__":
    md = sys.argv[1]; os.nice(8); F = lambda v: " ".join("%+.2f" % x for x in v)
    if md == "check":
        bad = []
        def ok(c, s): P_(("PASS " if c else "FAIL ") + s); bad.extend([] if c else [s])
        a = np.load(name("CLASH", "alt", .25, "Y2L_h6")); b = M.cluster("CLASH", "alt", .25, hold=1 / 6, lam=.2, letter=1, **M.SETTING); x = np.abs(a["K"] / b[0] - 1).max(); ok(x < 1e-9, f"(1) no share, limit Y 0.2: HOD3B's stored CLASH-like cluster, alt, 0.25, back to {x:.1e} of the pull (1e-9)")
        for k, f, e in (("XCOP", "canonical", .4), ("CLASH", "alt", .25)):
            a = np.load(name(k, f, e, "K4")); b = M.cluster(k, f, e, hold=1 / 6, ush=.25, ufree=1., **M.SETTING); x = np.abs(a["K"] / b[0] - 1).max(); ok(x < 1e-9, f"(2) no limit, a quarter in galaxies: DHC2B addendum A's stored {k} {f} {e} back to {x:.1e} (1e-9)")
        t, Mt = GP.body(1)[:2]; a = np.load(gname("K4", 1, "alt", .4))["K"]; b = M.cluster("XCOP", "alt", .4, table=t, Mt=Mt, Rb0=2000., R=GP.GRID, z=.02, hold=1 / 6, ush=.25, ufree=1., **M.SETTING)[0]; x = np.abs(a / b - 1).max(); ok(x < 1e-9, f"    group 1, alt, 0.4: {x:.1e}")
        for f in FO: c = SC.hist("nobreak", f); w = SC.word({e: c[e] for e in E3 if e in c}); ok(w != "FITS", f"(3) sabotage, nothing ever breaks, {f}: clusters {w}")
        P_("ALL PASS" if not bad else "FAILED"); P_(END); open(H0_ + "/cls1_a_check.out", "w").write("\n".join(LG) + "\n"); sys.exit(int(bool(bad)))
    assert "ALL PASS" in open(H0_ + "/cls1_a_check.out").read()
    if md == "run":
        J = jobs(); t = time.time()
        with Pool(int(sys.argv[2])) as p:
            for i, (a, s) in enumerate(p.imap(job, J, 1)): print(f"{i + 1} of {len(J)}, {time.time() - t:.0f} s | {a} {s:.0f} s", flush=True)
        print("done"); sys.exit()
    OUT = {}; C3 = lambda c, i, E=E3: " ".join("%+.2f" % c[e][i][0] for e in E if e in c)
    P_("Test A. Clusters: measured less run, in errors (plus: too light), histories 0.4 0.25 0.6 | groups: dex, gas alone and doubled, histories 0.4 | 0.25\n")
    for f in FO:
        P_(f"{f}"); W = {}
        for lab, l, w in [("the vote", VOTE[f], "1"), ("seed 2", VOTE[f], "2"), ("seed 3", VOTE[f], "3")] + ([("no speed limit", "N", "1"), ("limit S 2", "S", "1")] if f == "alt" else []):
            R = [grade1(l + h + w, f) for h in SH]; W[lab] = word(*R); P_(f"  {lab}: {W[lab]}")
            for h, (w_, c, g) in zip(SH, R):
                P_(f"    share {SH[h][0]} / {SH[h][1]}: clusters {w_}: at 100 kpc {C3(c, 0)} | at 300 {C3(c, 1)}" + (f" | alone at 100 kpc X-COP {F(c[e][0][1] for e in E3)}, CLASH {F(c[e][0][2] for e in E3)}" if lab == "the vote" else "") + f" | groups {F(g[0])} | {F(g[1])} {'agree' if all(map(agree, g)) else 'MISS'}")
                if lab == "the vote": P_(f"      other histories 0.33 0.5 0.3 0.55: at 100 kpc {C3(c, 0, E4)} | at 300 {C3(c, 1, E4)}")
        fr = [k for k in W if W[k] != W["the vote"]]; OUT[f] = dict(word=W["the vote"], rows=W, fragile=fr); P_(f"  WORD {f}: {W['the vote']}{', FRAGILE: ' + ', '.join(fr) if fr else ', every row agrees'}\n")
    P_(END); open(H0_ + "/cls1_a.out", "w").write("\n".join(LG) + "\n"); json.dump(OUT, open(H0_ + "/cls1_a.json", "w"), indent=1)
