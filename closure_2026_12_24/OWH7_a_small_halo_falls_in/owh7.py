"""OWH7: a small halo (share f = 0.15) falls into a big one, under two rules. FROZEN_CRITERIA.md.

    python3 -B owh7.py build [grown]
    python3 -B owh7.py run SETS [WORKERS]     SETS: alone,sabotage,M,P,Pg,alonePg
    python3 -B owh7.py grade                  writes owh7.out

The program is OWH3's owh3.c with one start added at build time (owh7.c is written out, so that it can be read). Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "OWH3_a_real_collision"))
import owh3

E = os.path.join(HERE, "..", "..", "_external_data", "owh7")
RUNS = os.path.join(E, "runs")
EXE = os.path.join(E, "owh7")
EXG = os.path.join(E, "owh7_grown")  # D3: built after owh3.c learnt prof=1
RULE = {"M": " motion=1", "P": "", "Pg": " prof=1"}
SAY = {"M": "only motion pays", "P": "the pair pays", "Pg": "the pair pays, warmth of grown halos; row, no vote"}
FINE = {"1e10": "", "1e11": " resp=1"}
F = .15

START = r"""  else if(FS>0){two=1;NCT=2;double M_[3]={0,MB*(1-FS),MB*FS},h_[3],T_[3],E_[3];int n1=0,c2=2*(int)(nc*FS+.5),s2=2*(int)(ns*FS+.5),c1=2*(int)nc-c2,s1=2*(int)ns-s2;double bit=0;
    for(int g=1;g<3;g++){double z=M_[g];h_[g]=(ah>0?ah:z<3e9?2.:z<3e10?4.:z<2e11?8.:11.)/(1+sqrt(2.));int n0=N;T_[g]=galaxy(z,h_[g],g==1?c1:c2,g==1?s1:s2,uf*sqrt(G*z*A0),g);E_[g]=edge(z,h_[g]);
      if(g==1){bit=m[n0];n1=N;}else{double was=0,now=0;for(int i=n0;i<N;i++)if(t[i]==1){was+=m[i];m[i]=bit;now+=bit;}printf("lesser halo: %d bits, laid out %.4e, with equal bits %.4e\n",c2,was,now);T_[2]+=now-was;}}
    double d0=E_[1]+E_[2],R0=rp*RL,S=T_[1]+T_[2],vv=sqrt(2*G*S/d0),vt=sqrt(2*G*S*R0)/d0,vr=sqrt(vv*vv-vt*vt),w1=T_[2]/S,w2=T_[1]/S;
    for(int i=0;i<N;i++){double s=i<n1?-w1:w2;x[i][0]+=s*d0;v[i][0]-=s*vr;v[i][1]+=s*vt;}c[1][0]=-w1*d0;c[2][0]=w2*d0;}
"""


def source():
    s = open(os.path.join(HERE, "..", "OWH3_a_real_collision", "owh3.c")).read()
    for a, b in (("  else{two=1;NCT=2;double Mh=MB/2", START + "  else{two=1;NCT=2;double Mh=MB/2"), ('P_("calm0",tq)', 'P_("calm0",tq)P_("f",FS)'), ("resp=2,tq=0;", "resp=2,tq=0,FS=0;")):
        assert s.count(a) == 1, a
        s = s.replace(a, b)
    return s


def jobs(s):
    o = {}
    for f, a in owh3.FT.items():
        for m in owh3.MASS:
            b = "tend=6.5 tr=.25 mb=%s a0=%s f=%g%s " % (m, a, F, FINE[m])
            if s in RULE:
                for q, r in owh3.ORB.items():
                    o["%s_%s_%s_%s" % (s, f, m, q)] = b + r + RULE[s]
            elif s in ("alone", "alonePg"):
                o["%s_%s_%s" % (s, f, m)] = "tend=6.5 tr=.25 mb=%g a0=%s one=1 nc=1200 ns=1200%s%s" % (float(m) * F, a, FINE[m], RULE["Pg"] if s != "alone" else "")
            elif f == "canonical":
                o["sabotage_%s_%s" % (f, m)] = b + owh3.ORB["tenth_1"] + " nojoin=1"
    return o


def one(j):
    p = os.path.join(RUNS, j[0] + ".txt")
    if os.path.exists(p) and "\nRUN" in open(p).read():
        return
    with open(p, "w") as g:
        subprocess.run([EXG if "prof=1" in j[1] else EXE] + j[1].split(), stdout=g, stderr=subprocess.STDOUT)
    print(j[0], "in", flush=True)


def load(n):
    owh3.RUNS = RUNS
    r = owh3.load(n)
    if r:
        s = open(os.path.join(RUNS, n + ".txt")).read()
        for k in ("owed", "owmax", "poor", "fell", "farmost"):
            r[k] = float(re.search(r"\b%s=(\S+)" % k, s)[1])
        L = [l for l in s.split("\n") if l.startswith("t ")]
        r["apart"] = [(float(l.split()[1]), float(l.split()[3])) for l in L]
        r["last"] = L[-1]
        T = min((t for t, d in r["apart"][1:-1] if d <= min(z for t_, z in r["apart"] if t_ <= t) and any(z > d for t_, z in r["apart"] if t_ > t)), default=0)
        r["first"] = T
        w = [l for l in L if abs(float(l.split()[1]) - T - 2) < .13]
        r["then"] = w[0].split("miss")[1].split() if w and "miss" in w[0] else []
    return r


def grade():
    O = []
    say = lambda s: (O.append(s), print(s))
    say("OWH7: a small halo, share %.2f, falls into a big one. Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled" % F)
    for n in {**jobs("alone"), **jobs("alonePg")}:
        r = load(n)
        say("known    %-24s %s" % (n, "%s worst %+.3f at %.1f kpc, energy strays %.4f" % ("PASS" if max(abs(z) for z in r["lm"][:10]) <= .05 else "FAIL", r["worst"], r["at"], r["stray"]) if r else "not run"))
    for n in jobs("sabotage"):
        r = load(n)
        say("sabotage %-24s %s" % (n, "%s worst %+.3f at %.1f kpc, all ten: %s" % ("OFF, as it must" if not r["ok"] else "FAIL", r["worst"], r["at"], " ".join("%+.2f" % z for z in r["lm"])) if r else "not run"))
    for f in owh3.FT:
        for s in RULE:
            h, full = {}, True
            for m in owh3.MASS:
                yes = no = open_ = 0
                for q in owh3.ORB:
                    r = load("%s_%s_%s_%s" % (s, f, m, q))
                    if not r:
                        full = False
                        open_ += 1
                        say("  %s %-9s %s %-8s not run" % (s, f, m, q))
                        continue
                    bad = r["stray"] >= .05 or r["fell"] > 0 or (s == "M" and abs(r["owed"]) >= .01)
                    open_ += bad
                    yes += r["ok"] and not bad
                    no += not r["ok"] and not bad
                    o = r["others"][r["lm"].index(r["worst"])]
                    say("  %s %-9s %s %-8s %s %+.3f at %.0f (of it never gone over %+.3f), edge %+.2f, bits left %s/%s, cores %.0f kpc apart at most in the last Gyr, strays %.4f, broke %d%s; first pass %.2f Gyr, 2 Gyr later: %s"
                        % (s, f, m, q, "on the law" if r["ok"] else "OFF", r["worst"], r["at"], o, r["edge"], *r["left"], r["farmost"], r["stray"], r["broke"], ", DOES NOT COUNT" if bad else "", r["first"], " ".join(r["then"][:11])))
                h[m] = True if yes >= 3 else False if no >= 2 else None
                say("  %s %-9s %s: %d on the law, %d off, %d open: %s" % (s, f, m, yes, no, open_, {True: "HOLDS", False: "DOES NOT", None: "not settled"}[h[m]]))
            v = list(h.values())
            w = "NO WORD" if None in v and full else "not settled" if None in v else "SMALL HALOS JOIN" if all(v) else "THEY DO NOT" if not any(v) else "ONE MASS ONLY (%s)" % [m for m in h if h[m]][0]
            say("WORD rule %s (%s) %s: %s%s; one program" % (s, SAY[s], f, w, "" if full else " (not all run)"))
    open(os.path.join(HERE, "owh7.out"), "w").write("\n".join(O) + "\n")


if __name__ == "__main__":
    if sys.argv[1] == "build":
        os.makedirs(RUNS, exist_ok=True)
        c = os.path.join(HERE, "owh7.c")
        open(c, "w").write(source())
        subprocess.run(["clang", "-O3", "-mcpu=native", "-ffast-math", "-w", "-I", os.path.join(HERE, "..", "..", "closure_2026_12_23", "GWP14B_blind_drag_and_breaking"), "-o", EXG if sys.argv[2:] == ["grown"] else EXE, c, "-lm"], check=True)
    elif sys.argv[1] == "run":
        J = [j for s in sys.argv[2].split(",") for j in jobs(s).items()]
        with ThreadPoolExecutor(int(sys.argv[3]) if len(sys.argv) > 3 else 8) as p:
            list(p.map(one, J))
    else:
        grade()
