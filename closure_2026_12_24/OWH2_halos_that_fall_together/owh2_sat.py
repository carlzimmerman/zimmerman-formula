"""OWH2 addendum A: the satellites under the whole rule. HOP1's mended program (read only) with rule 2 and 3 added by named replacements; path and unattached charge as in OWH1, the Galaxy's own moving charge from OBY1's table.
  python3 -W ignore -B owh2_sat.py run <set,set> N [foot,foot] | grade      sets: main (addendum A, own line), joint (addendum B, the line of the two together), empty1 (nothing around), all (known answer: the second wind touches everything, Tucana 4 and Reticulum 2 only)
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, sys, json, time, subprocess, inspect; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, HERE + "/../OWH1_each_halo_keeps_to_itself"]
import owh1 as w1; import numpy as np; from concurrent.futures import ProcessPoolExecutor, as_completed
h, b, o, y1, g, FT = w1.h, w1.b, w1.o, w1.y1, w1.g, w1.FT; E = HERE + "/../../_external_data/owh2"; BIN = E + "/sim"; SETS = dict(main={}, joint=dict(joint=1), empty1=dict(alone=1), all=dict(all=1))
def build():
    s = open(HERE + "/../HOP1_each_halo_its_own_push/hop1_sim.c").read()
    def rep(a, c):
        nonlocal s
        assert s.count(a) == 1, (s.count(a), a); s = s.replace(a, c)
    rep("static int MEND=1,KEEP;", "static int NEW;static double VC[3],LINE,SHA;static long skipped;static int MEND=1,KEEP;")
    # rule 2: a bit of the Galaxy's own halo (n 0) and a bit of the satellite touch only if the latter moves in its own halo
    rep("static void touch(P*a,P*b){", "static void touch(P*a,P*b){if(NEW&&a->o!=b->o){P*S0=a->o?a:b,*H0=a->o?b:a;if(!H0->n){double d=0;for(int k=0;k<3;k++){double y=S0->v[k]-VC[k];d+=y*y;}if(d<LINE*LINE){skipped++;return;}}}int PAIR=NEW&&a->o!=b->o&&!(a->o?b:a)->n;")
    # rule 3: between the two halos the pair pays, from inside its own push too
    rep("if(S->u>=Y&&!(KEEP&&ys>0)){S->u-=Y;pay=Y;S->o=0;if(S->b)over++;else taken--;}else if(ys<=0){", "if(S->u>=Y&&(PAIR||!(KEEP&&ys>0))){S->u-=Y;pay=Y;S->o=0;if(S->b)over++;else taken--;}else if(PAIR?S->u+H->u>=Y:ys<=0){")
    rep("else{H->u+=2*du;if(H->u>=-Y&&!KEEP){", "else{H->u+=2*du;if(PAIR&&H->u<-Y&&H->u+S->u>=-Y){S->u-=-Y-H->u;H->u=0;pay=-Y;H->o=1;if(H->b)over--;else taken++;}else if(H->u>=-Y&&(PAIR||!KEEP)){")
    rep("MEND=h[20]<=0;", "MEND=h[20]<=0;SHA=h[21];LINE=h[22];NEW=h[23]>0;"); rep("a->o=a->b=0;a->n=0;}", "a->o=a->b=0;a->n=NEW&&U()<SHA;}"); rep("Yh=L[11];for(int k=0;k<3;k++)CC[k]=cc[k];", "Yh=L[11];for(int k=0;k<3;k++){CC[k]=cc[k];VC[k]=vc[k];}")
    os.makedirs(E, exist_ok=True); open(E + "/owh2_sim.c", "w").write(s); subprocess.run(["cc", "-O3", "-march=native", "-Wno-unused-result", "-o", BIN, E + "/owh2_sim.c", "-lm"], check=True)
SRC = inspect.getsource(h.body); assert SRC.count("[0.] * 4") == 1 and SRC.count("[\"nice\", \"-n\", \"10\", BIN,") == 1; NS = dict(vars(h)); exec(SRC.replace("[0.] * 4", "[0.] + XX").replace("[\"nice\", \"-n\", \"10\", BIN,", "[\"nice\", \"-n\", \"3\", BB,"), NS); NS["BB"] = BIN
def pth(f, s): return E + "/sat_%s_%s.jsonl" % (f, s)
def load(f, s): return {json.loads(l)["name"]: json.loads(l) for l in open(pth(f, s))} if os.path.exists(pth(f, s)) else {}
def one(a):
    f, s, i = a; z = o.satellites()[i]; k = SETS[s]; H = o.Host(f); t0 = time.time(); s1, s2, R = w1.share(f); Rh = R * (6.6e10 / 1e11) ** .5; r0 = H.r; d0 = H.rho * np.minimum(1., 2. * np.where(H.r < Rh / 2, s1, s2)); H.rho = d0.copy(); rho = lambda r, age: np.interp(r, r0, d0, right=0.)
    q = y1.path(z, H, rho, None)
    if q is None: return a, dict(name=z["name"], broken=False, kind="not touched")
    tab, m, T, kind, near = q; hh = np.linalg.norm(tab[:, 8:11], axis=1); I = (H.r > 10) & (H.gc > 0); r = np.where(hh > 0, np.interp(-hh, -H.gc[I], H.r[I]), H.edge); y = np.concatenate([np.cumsum((.5 * (H.gc[1:] + H.gc[:-1]) * np.diff(H.r))[::-1])[::-1], [0]]); t = np.c_[tab, np.interp(r, H.r, y)]
    A = y1.loose(f); mv = y1.dens(A, r, (tab[-1, 0] - tab[:, 0]) * o.TU); un = t[:, 1].copy(); t[:, 1] = un + mv; line = (h.G * (z["Ms"] + (6.6e10 if k.get("joint") else 0.)) * h.A0[f]) ** .25 / 6;      # joint: addendum B, the line of the two together
    sha = float(un.sum() / max(t[:, 1].sum(), 1e-30))
    if k.get("alone"): t[:, 1] = 0; t[:, 5:] = 0
    NS["XX"] = [sha, 0. if k.get("all") else line, 1.]; b.gift = lambda *x: h.A0[f]; d = NS["body"](z["Ms"], z["Rh"], z["sig"], t, f, N=2000, seed=1, keep=1., uh=1.1 * np.sqrt(h.G * 6.6e10 * h.A0[f]))
    d.update(name=z["name"], kind=kind, met=m, gyr=T, near=near, sec=time.time() - t0, line=line, unattached=sha, more=float(t[:, 1].sum() / max(un.sum(), 1e-30)), broken=bool(b.broken(d, d["start"]))); return a, {x: float("%.5g" % v) if isinstance(v, float) else v for x, v in d.items()}
if __name__ == "__main__":
    Z = [z["name"] for z in o.satellites()]
    if sys.argv[1] == "run":
        build() if not os.path.exists(BIN) else None; slow = ("segue_1", "willman_1", "pegasus_4", "reticulum_2", "tucana_4"); J = [(f, s, i) for s in sys.argv[2].split(",") for f in (sys.argv[4].split(",") if len(sys.argv) > 4 else FT) for i, n in enumerate(Z) if n not in load(f, s) and (s != "all" or n in ("tucana_4", "reticulum_2"))]; J.sort(key=lambda j: Z[j[2]] in slow)
        with ProcessPoolExecutor(int(sys.argv[3])) as ex:
            for x in as_completed([ex.submit(one, j) for j in J]):
                (f, s, i), r = x.result(); open(pth(f, s), "a").write(json.dumps(r) + "\n")
    if sys.argv[1] == "grade":
        for f in FT:
          for S in ("main", "joint"):
            m, e, k = load(f, S), {**w1.load(f, "empty1"), **load(f, "empty1")}, load(f, "all"); B = [n for n in m if m[n]["broken"]]; print(("%-9s " + S + " %d of 26 run, broken: %s | alone broken: %s (%d run) | known answer, second wind touches everything: %s") % (f, len(m), ", ".join("%s (size %.2f, own %.2f)" % (n, m[n]["size"], m[n]["own"]) for n in B) or "none", ", ".join(n for n in e if e[n]["broken"]) or "none", len(e), ", ".join("%s %s" % (n, "broken" if k[n]["broken"] else "holds") for n in k) or "not run"))
