"""OWH10: two halos and one local energy: empty space lies lower where a halo's own calm pull is above the push's threshold. FROZEN_CRITERIA.md.

    python3 -B owh10.py build
    python3 -B owh10.py test NAME [ARGS]      NAME: same, slope, volume, knot (known answers 1 to 4; one line each)
    python3 -B owh10.py run SETS [WORKERS]    SETS: lone, head_on, others
    python3 -B owh10.py grade                 writes owh10.out

The program is OWH9's owh9.m; patch() puts the new term into its one energy and makes the cubes smaller where the step lies (owh10.m is written out, so that it can be read). The separate energy of size is off (alpha = 0).
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; B set by hand; footings never pooled."""
import os
import re
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
OLD = os.path.join(HERE, "..", "..", "closure_2026_12_24")
sys.path[:0] = [os.path.join(OLD, d) for d in ("OWH3_a_real_collision", "OWH7_a_small_halo_falls_in", "OWH8_the_bigger_halo_lies_lower", "OWH9_a_push_that_sees_every_lump")]
import owh3
import owh8
import owh8k
import owh9

E = os.path.join(HERE, "..", "..", "_external_data", "owh10")
RUNS = os.path.join(E, "runs")
EXE = os.path.join(E, "owh10")
BAG = .0752216184  # section 2: a round halo has OWH8's energy with alpha = 3

CPU = r"""/* OWH10: a0^2/(4 pi G) (-BG S(D/D0)) more energy at a point; its slope in D, and the like for the chip below */
static double BG=0,LH=.27;static int LAY=0;
static double Ubag(double D){double t=2*D/D0-1;return t<=0?0:t>=1?-BG:-BG*t*t*(3-2*t);}
#define UON(y) ((y)>(BG>0?.5*D0:D0))
"""
CHIP = r""""static inline float EB(float D,float D0,float b){float t=2*D/D0-1;return (b<=0||t<=0||t>=1)?0:-b*12*t*(1-t)/D0;}\n"
"static inline float UB(float D,float D0,float b){float t=2*D/D0-1;return (b<=0||t<=0)?0:t>=1?-b:-b*t*t*(3-2*t);}\n"
"""
LAYER = r"""/* smaller cubes where the step of a halo's own pull lies: at most LH of its edge, between 0.85 and 1.6 of it, about the middle of its bits */
static double lyR[3],lyC[3][3];static void layer(void){for(int q=1;q<3;q++){double M=0;for(int i=0;i<N;i++)if(t[i]==1&&k[i]==q)M+=m[i];lyR[q]=sqrt(G*M/(D0*A0));for(int d=0;d<3;d++)lyC[q][d]=c[q][d];if(M<=0)continue;
  for(int g=0;g<8;g++){double w=0,s[3]={0};const double r2=(g<3?9:1)*lyR[q]*lyR[q];for(int i=0;i<N;i++)if(t[i]==1&&k[i]==q){double e=0;for(int d=0;d<3;d++)e+=(x[i][d]-lyC[q][d])*(x[i][d]-lyC[q][d]);if(e<r2){w+=m[i];for(int d=0;d<3;d++)s[d]+=m[i]*x[i][d];}}if(w>0)for(int d=0;d<3;d++)lyC[q][d]=s[d]/w;}}}
static int inlay(int L,int64_t a,int64_t b,int64_t e){if(BG<=0||L>=11)return 0;const double h=2*HALF/(1<<L),X[3]={-HALF+(a+.5)*h,-HALF+(b+.5)*h,-HALF+(e+.5)*h};
  for(int q=1;q<3;q++)if(lyR[q]>0&&h>LH*lyR[q]&&lyR[q]>8){double r=0;for(int d=0;d<3;d++)r+=(X[d]-lyC[q][d])*(X[d]-lyC[q][d]);r=sqrt(r);if(r-.87*h<1.6*lyR[q]&&r+.87*h>.85*lyR[q])return 1;}return 0;}
"""
VOLUME = r"""  /* known answer 3: the new energy of a lone round halo, and what one more bit costs, by where it is put */
  if(test==5){NCT=1;double R_=edge(MB,8/(1+sqrt(2.)));{double z=MB;double a_=(z<3e9?2.:z<3e10?4.:z<2e11?8.:11.)/(1+sqrt(2.));R_=edge(z,a_);galaxy(z,a_,(int)nc,200,0,1);}double sh[3];for(int d=0;d<3;d++)sh[d]=R_*(U01()-.5);for(int i=0;i<N;i++)for(int d=0;d<3;d++)x[i][d]+=sh[d];for(int d=0;d<3;d++)c[1][d]=sh[d];
    int n1=N;const double mb=m[0];double rr[12];for(int g=0;g<12;g++){rr[g]=g<10?R_*(.05+.1*g):g==10?1.6*R_:2.5*R_;double z=2*U01()-1,ph=2*M_PI*U01(),q=sqrt(1-z*z);x[N][0]=sh[0]+rr[g]*q*cos(ph);x[N][1]=sh[1]+rr[g]*q*sin(ph);x[N][2]=sh[2]+rr[g]*z;v[N][0]=v[N][1]=v[N][2]=0;m[N]=mb*1e-6;u[N]=0;t[N]=1;k[N]=1;N++;}
    lists();cut();double M=0,Mr=0;for(int i=0;i<n1;i++)if(t[i]==1)M+=m[i];own();prices(0);static double y1[12];double e1=eF[1];for(int g=0;g<12;g++)y1[g]=PO[1][pos[n1+g]];double b_=BG;BG=0;own();prices(0);double e0=eF[1],s=sqrt(G*A0*M);BG=b_;
    printf("VOLUME edge %.1f, points %d: energy over 2 (G a0)^(1/2) N^(3/2) %.4f; one more bit over 3 (G a0 N)^(1/2):",R_,np_,-(e1-e0)/(2*s*M));for(int g=0;g<12;g++)printf(" %.3f",-(y1[g]-PO[1][pos[n1+g]])/(3*s));printf("\n");return 0;}
"""


def rep(s, a, b, n=1):
    assert s.count(a) == n, (s.count(a), a)
    return s.replace(a, b)


def patch(s):
    s = rep(s, "static int NCT=1,EPT=8", CPU + "static int NCT=1,EPT=8")
    s = rep(s, "float a0,D0,SL,G,c,w;}PM;", "float a0,D0,SL,G,c,w,bg;}PM;")
    s = rep(s, "float a0,D0,SL,G,c,w;};", "float a0,D0,SL,G,c,w,bg;};")
    s = rep(s, '"static inline float KK(float r,float e)', CHIP + '"static inline float KK(float r,float e)')
    s = rep(s, "Ea=EE(A/p.a0,p.D0,p.SL),Eb=EE(C/p.a0,p.D0,p.SL),c=W[i]*p.c;", "Ea=EE(A/p.a0,p.D0,p.SL),Eb=EE(C/p.a0,p.D0,p.SL),c=W[i]*p.c,Fa=Ea+EB(A/p.a0,p.D0,p.bg),Fb=Eb+EB(C/p.a0,p.D0,p.bg);")
    s = rep(s, "float fa=c*p.a0*Ea/A,fb=c*p.a0*Eb/C;", "float fa=c*p.a0*Fa/A,fb=c*p.a0*Fb/C;")
    s = rep(s, "o+=W[j]*r;}", 'if(p.bg>0)r+=UB(length(u-s),p.D0,p.bg)-UB(U,p.D0,p.bg)+EB(U,p.D0,p.bg)*dot(u,s)/U+UB(length(v+s),p.D0,p.bg)-UB(V,p.D0,p.bg)-EB(V,p.D0,p.bg)*dot(v,s)/V;o+=W[j]*r;}')
    s = rep(s, "pm_.SL=SL;", "pm_.SL=SL;pm_.bg=NOPUSH?0:BG;")
    # the sums on the processor
    a, b = s.index("static void sums(void)"), s.index("static void own(void){if(!np_)cut();")
    z = rep(rep(s[a:b], "if(y>D0)", "if(UON(y))", 2), "Ueng(y)", "(Ueng(y)+Ubag(y))", 2)
    s = s[:a] + z + s[b:]
    a, b = s.index("static double shift(int i,int q)"), s.index("static void carry(int i,int q)")
    z = s[a:b]
    for q in range(4):
        z = rep(z, "Ueng(v[%d][n])" % q, "(Ueng(v[%d][n])+Ubag(v[%d][n]))" % (q, q))
        z = rep(z, "v[%d][n]>D0" % q, "UON(v[%d][n])" % q)
    s = s[:a] + z + s[b:]
    # the slope test sums the energy itself
    for c in ("sqrt(a)/A0", "sqrt(c_)/A0"):
        s = rep(s, "Ueng(%s)" % c, "(Ueng(%s)+Ubag(%s))" % (c, c))
    # the cubes
    s = rep(s, "static int Lmax_=0;", LAYER + "static int Lmax_=0;")
    s = rep(s, "if(n<=(was?KEEP*NREF:NREF))return;}", "if(n<=(was?KEEP*NREF:NREF)&&!inlay(L,a,b,c))return;}")
    s = rep(s, "efl=EM*sqrt(G*mx/A0);", "efl=EM*sqrt(G*mx/A0);if(BG>0)layer();")
    s = rep(s, 'P_("hm",HM)', 'P_("bag",BG)P_("lh",LH)P_("hm",HM)')
    # the binding that the energy books are measured against: without the new term, as in OWH9
    s = rep(s, "double bind=fabs(o[1]+o[2]);", "double bind;{double b_=BG,q_[4];BG=0;books(q_);bind=fabs(q_[1]+q_[2]);BG=b_;own();}")
    s = rep(s, "  if(test==1){N=(int)nc;", VOLUME + "  if(test==1){N=(int)nc;")
    return s


def build():
    os.makedirs(RUNS, exist_ok=True)
    c = os.path.join(HERE, "owh10.m")
    s = patch(open(os.path.join(OLD, "OWH9_a_push_that_sees_every_lump", "owh9.m")).read())
    open(c, "w").write(s)
    subprocess.run(["clang", "-O3", "-mcpu=native", "-ffast-math", "-fobjc-arc", "-w", "-I", os.path.join(HERE, "..", "..", "closure_2026_12_23", "GWP14B_blind_drag_and_breaking"), "-framework", "Metal", "-framework", "Foundation", "-o", EXE, c], check=True)


SET = owh9.SET + " bag=%.10f" % BAG


def ask(a, x=EXE, snap="/dev/null"):
    return subprocess.run([x] + a.split(), capture_output=True, text=True, env={**os.environ, "SNAP": snap}).stdout


def test(n, *a):
    if n == "same":
        for q in ("test=4 mb=1e11 lump=.5 nc=8000 lr=40 seed=7", owh9.jobs("sabotage")["sabotage_canonical_1e10"].replace("tend=6.5", "tend=.05").replace("tr=.25", "tr=.05")):
            q = q if "bl=" in q else q + owh9.SET
            x, y = ask(q), ask(q, owh9.EXE)
            print("1. b = 0, %-60s %s" % (q[:60], "the same, byte for byte (%d letters)" % len(x) if x == y and len(x) > 50 else "NOT THE SAME"), flush=True)
    elif n == "slope":
        for M in owh3.MASS:
            for i in a or ("1", "2"):
                x = ask("test=3 mb=%s nc=2000 rp=1 seed=%s" % (M, i) + SET).strip().split("\n")
                w = [float(m) for m in re.findall(r"off by (\S+);", "\n".join(x))]
                print("2. mb %s seed %s: %s; over 1e-3: %d of %d" % (M, i, x[-1], sum(z > 1e-3 for z in w), len(w)), flush=True)
    elif n == "volume":
        for f, z in owh3.FT.items():
            for M in owh3.MASS:
                for i in a or ("1", "2", "3"):
                    print("3. %s %s seed %s: %s" % (f, M, i, ask("test=5 mb=%s a0=%s nc=8000 seed=%s" % (M, z, i) + SET).strip()), flush=True)
    elif n == "knot":
        import numpy as np
        owh8k.D = RUNS
        for M, r in (("1e10", ""), ("1e11", " resp=1")):
            q = "knot_%s" % M
            ask("mb=%s a0=9.3603e-11 tend=.5 tr=.25 one=1 nc=8000 ns=4000 knot=.1%s%s" % (M, r, SET), snap=os.path.join(RUNS, q + ".snap"))
            for h, f in owh8k.frames(q):
                s, top = owh8k.knots(h, f, 9.3603e-11)
                b, calm = f[-800:, :3], int((f[-800:, 7] // 10 == 1).sum())
                print("4. knot by a galaxy of %s, t %.2f: %d of its 800 bits still calm, half of the 800 within %.1f kpc, strongest own pull away from the galaxy %.2f a0, share in forbidden balls %.3f" % (M, h[0], calm, np.median(np.linalg.norm(b - np.median(b, 0), axis=1)), top, s), flush=True)


HALF = owh9.HALF
A0 = owh9.A0


def jobs(s):
    """OWH9's own runs: the separate energy of size off, the new term on"""
    z = " bag=%.10f" % BAG
    if s == "lone":
        return {n: a + z for n, a in owh9.jobs("lone").items()}
    J = {n.replace("size_", "vol_", 1): a.replace("alpha=3", "alpha=0") + z for n, a in owh9.jobs("size").items()}
    assert len(J) == 32 and all(" size=1 alpha=0 " in a for a in J.values())
    return {n: a for n, a in J.items() if n.endswith("head_on") == (s == "head_on")}


def read(n, where=RUNS):
    owh9.RUNS = where
    return owh9.best(n)


def one(j):
    """a run; once more with half of every step if its energy strays by 5 per cent"""
    n, a = j
    for q, z in (("", ""), ("_half", HALF)):
        p = os.path.join(RUNS, n + q)
        if not (os.path.exists(p + ".txt") and "\nRUN" in open(p + ".txt").read()):
            with open(p + ".txt", "w") as f:
                subprocess.run([EXE] + (a + z).split(), stdout=f, stderr=subprocess.STDOUT, env={**os.environ, "SNAP": p + ".snap"})
            print(time.strftime("%H:%M"), n + q, "in", flush=True)
        s = open(p + ".txt").read()
        if max([abs(float(x)) for x in re.findall(r"strays (\S+)", s) + re.findall(r"\bstray=(\S+)", s)] + [0]) < .05:
            return


def grade():
    O = []
    say = lambda s: (O.append(s), print(s, flush=True))
    say("OWH10: two halos and one local energy, empty space lower inside a halo. Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; B set by hand; footings never pooled")
    T = lambda r: "%s %+.3f at %.0f, edge %+.2f, bits left %s/%s, strays %.4f, knots %.3f (ever %.3f, own pull up to %.1f a0)%s" % ("on the law" if r["ok"] else "OFF", r["worst"], r["at"], r["edge"], *r["left"], r["stray"], r["knots"], r["ever"], r["top"], ", half step" if r["half"] else "")
    old = os.path.join(owh9.E, "runs")
    for n in jobs("lone"):
        r = read(n)
        say("known    %-24s %s" % (n, "%s %s" % ("PASS" if abs(r["worst"]) <= .05 and r["stray"] < .05 else "FAIL", T(r)) if r else "not run"))
    for n in ("sabotage_canonical_1e10", "sabotage_canonical_1e11"):
        r = read(n, old)
        say("sabotage %-24s %s (OWH9's run)" % (n, "%s %s" % ("OFF, as it must" if not r["ok"] or min(map(int, r["left"])) > .05 * sum(map(int, r["left"])) else "FAIL", T(r)) if r else "not run"))
    for f in A0:
        H = {}
        for M in owh3.MASS:
            c = {"yes": 0, "no": 0, "none": 0, "open": 0}
            for h in owh8.SHARE:
                for q in owh8.FALL:
                    k = "%s_%s_%s_%s" % (f, M, h, q)
                    r, j, z = read("vol_" + k), read("joint_" + k, old), read("size_" + k, old)
                    b = "; OWH9's: %s" % ("%+.3f" % z["worst"] if z else "not in")
                    if not r or not j:
                        c["open"] += 1
                        say("  %-34s %s; control: %s%s" % (k, T(r) if r else "not in", T(j) if j else "not in", b))
                        continue
                    why = [w for w, v in (("energy strays", max(r["stray"], j["stray"]) >= .05), ("warmth paid", r["fells"] >= .01), ("knots", r["knots"] >= owh8k.SHARE), ("knots in the control", j["knots"] >= owh8k.SHARE), ("the control is off", not j["ok"])) if v]
                    c["none" if why else "yes" if r["ok"] else "no"] += 1
                    say("  %-34s %s; control %s%s%s" % (k, T(r), T(j), "; NO READING: " + ", ".join(why) if why else "", b))
            H[M] = None if c["open"] and c["no"] < 2 else False if c["no"] >= 2 else True if c["yes"] + c["no"] >= 6 else None
            H[M, "open"] = c["open"] > 0
            say("  %s %s: %d on the law, %d off, %d without a reading, %d not in: %s" % (f, M, c["yes"], c["no"], c["none"], c["open"], {True: "HOLDS", False: "DOES NOT", None: "not all in" if c["open"] else "NO READING"}[H[M]]))
        v = [H[M] for M in owh3.MASS]
        w = "not all run" if any(H[M, "open"] and H[M] is None for M in owh3.MASS) else "THE TWO BECOME ONE" if all(v) else "THEY DO NOT" if v == [False, False] else "NO WORD" if None in v else "ONE MASS ONLY (%s)" % [M for M in owh3.MASS if H[M]][0]
        say("WORD of the vote, %s: %s; one program" % (f, w))
    open(os.path.join(HERE, "owh10.out"), "w").write("\n".join(O) + "\n")



if __name__ == "__main__":
    if sys.argv[1] == "build":
        build()
    elif sys.argv[1] == "test":
        test(*sys.argv[2:])
    elif sys.argv[1] == "list":
        for s in sys.argv[2].split(","):
            for n, a in jobs(s).items():
                print(n, "|", a)
    elif sys.argv[1] == "run":
        J = [j for s in sys.argv[2].split(",") for j in jobs(s).items()]
        with ThreadPoolExecutor(int(sys.argv[3]) if len(sys.argv) > 3 else 2) as p:
            list(p.map(one, J))
        print("all in", flush=True)
    else:
        grade()
