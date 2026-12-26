"""OWH9: OWH8's falls in a program whose push sees every lump of calm charge. FROZEN_CRITERIA.md.

    python3 -B owh9.py build
    python3 -B owh9.py list SETS
    python3 -B owh9.py run SETS [WORKERS]     SETS: lone, sabotage, size, joint
    python3 -B owh9.py known                  writes owh9_known.out
    python3 -B owh9.py grade                  writes owh9.out

The program is OWH8's owh8.c; patch() takes out its harmonics and puts in owh9_own.m (owh9.m is written out, so that it can be read). Everything about bits, touches, going over, breaking, starts and readings is OWH8's.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", d) for d in ("OWH3_a_real_collision", "OWH7_a_small_halo_falls_in", "OWH8_the_bigger_halo_lies_lower")]
import owh8
import owh3
import owh7
import owh8k
import saves

E = os.path.join(HERE, "..", "..", "_external_data", "owh9")
RUNS = os.path.join(E, "runs")
EXE = os.path.join(E, "owh9")

GOES = r"""/* what is set free if bit i goes over to halo q, its own push included; y: what the push's energy costs. Undone if nothing is */
static long undone=0,joins;static double RF=0;
static double goes(int i,int q,double*y){if(pos[i]<0)return 0;const int l=k[i];double z=m[i]*dcs(l,q,m[i]);*y=shift(i,q);z-=*y;
  if(z>0){carry(i,q);k[i]=q;MN_[l]-=m[i];MN_[q]+=m[i];joins++;RF+=*y;PR_[pos[i]]=-*y/m[i];return z;}PR_[pos[i]]=*y/m[i];undone++;return 0;}
"""

TESTS = r"""  /* known answer 1: the slope of the energy */
  if(test==3){NCT=2;galaxy(MB,8/(1+sqrt(2.)),(int)nc,200,0,1);int n1=N;galaxy(MB*.6,8/(1+sqrt(2.)),(int)nc,200,0,2);double off=rp*20;for(int i=n1;i<N;i++){x[i][0]+=off;x[i][1]-=.3*off;}for(int i=0;i<N;i++)if(t[i]==1&&U01()<.3)k[i]=3-k[i];
#define KD(r,e) (((r)+2.5*(e))/(((r)+(e))*((r)+(e))*sqrt((r)+(e))))
    for(int i=0;i<N;i++)if(t[i]==1){x[i][0]*=1.1;x[i][1]+=.002*x[i][0]*x[i][0];x[i][2]*=.8;}lists();cut();RAW=1;fastf();double (*Z)[6]=calloc(np_,48);
    for(int n=0;n<np_;n++)for(int j=0;j<ncb;j++){int i=cb[j];double s[3],r=0;for(int d=0;d<3;d++){s[d]=x[i][d]-fN[4*n+d];r+=s[d]*s[d];}r=G*m[i]*KD(r,fN[4*n+3]);for(int d=0;d<3;d++)Z[n][3*(k[i]-1)+d]+=r*s[d];}
    double worst=0,wy=0;for(int g=0;g<16;g++){int j=(int)(U01()*ncb),i=cb[j],o=3*(k[i]-1);double b[3],nn=0,dd=0,R=sqrt(x[i][0]*x[i][0]+x[i][1]*x[i][1]+x[i][2]*x[i][2]),e=1e-3*R;
      for(int d=0;d<3;d++){double W[2]={0,0};for(int n=0;n<np_;n++){double p0[3],r0=0;for(int h_=0;h_<3;h_++){p0[h_]=x[i][h_]-fN[4*n+h_];r0+=p0[h_]*p0[h_];}r0=G*m[i]*KD(r0,fN[4*n+3]);
            for(int u=0;u<2;u++){double p1[3],r1=0,q_[6];for(int h_=0;h_<3;h_++){p1[h_]=p0[h_]+(h_==d?(u?e:-e):0);r1+=p1[h_]*p1[h_];}r1=G*m[i]*KD(r1,fN[4*n+3]);memcpy(q_,Z[n],48);for(int h_=0;h_<3;h_++)q_[o+h_]+=r1*p1[h_]-r0*p0[h_];
              double s=0,a=0,c_=0;for(int h_=0;h_<3;h_++){s+=(q_[h_]+q_[3+h_])*(q_[h_]+q_[3+h_]);a+=q_[h_]*q_[h_];c_+=q_[3+h_]*q_[3+h_];}W[u]+=fW[n]/(4*M_PI*G)*(A0*A0*(Ueng(sqrt(a)/A0)+Ueng(sqrt(c_)/A0))-.5*s);}}
        b[d]=-(W[1]-W[0])/(2*e*m[i]);dd+=(as_[i][d]-b[d])*(as_[i][d]-b[d]);nn+=b[d]*b[d];}
      double q=sqrt(dd/nn);if(q>worst)worst=q;prices(1);double y=shift(i,3-k[i])/m[i],p=PR_[j],w=fabs(y/p-1);if(w>wy)wy=w;printf("  r %.1f force against slope off by %.1e; price of going over, summed anew %.4e, from the chip %.4e\n",R,q,y,p);}
    printf("SLOPE worst %.2e, price %.1e, points %d\n",worst,wy,np_);return 0;}
  /* known answer 2: a round lump far from a galaxy, pull and push against the round sums. lump: its share of the galaxy's calm charge, lr: its edge */
  if(test==4){NCT=1;galaxy(MB,8/(1+sqrt(2.)),(int)nc,200,0,1);int n1=N;double mb=m[0],C[2][3]={{0,0,0},{250,0,0}};int nl=(int)(lump*nc);if(one)n1=0,N=0;C[1][0]=one?0:250;for(int i=0;i<nl;i++){double r=lr*sqrt((i+.5)/nl),z=2*U01()-1,ph=2*M_PI*U01(),q=sqrt(1-z*z);x[N][0]=C[1][0]+r*q*cos(ph);x[N][1]=r*q*sin(ph);x[N][2]=r*z;v[N][0]=v[N][1]=v[N][2]=0;m[N]=mb;u[N]=0;t[N]=1;k[N]=1;N++;}
    lists();cut();RAW=1;static double al[NM][3],pl[NM][3];fastf();memcpy(al,as_,sizeof(al));NOPUSH=1;fastf();memcpy(pl,as_,sizeof(pl));printf("points %d, cubes %d\n",np_,nleaf);double worst=0;
    for(int o=0;o<2;o++){int a=o?n1:0,b=o?N:n1,n=0;static int id[NM];static double rr[NM];for(int i=a;i<b;i++)if(t[i]==1){id[n]=i;rr[i]=0;for(int d=0;d<3;d++)rr[i]+=(x[i][d]-C[o][d])*(x[i][d]-C[o][d]);rr[i]=sqrt(rr[i]);n++;}for(int i=1;i<n;i++){int z=id[i],j=i-1;while(j>=0&&rr[id[j]]>rr[z]){id[j+1]=id[j];j--;}id[j+1]=z;}
      for(int g=0;g<n;){int e=g<100?100:(int)(g*1.35);if(e>n||n-e<.1*n)e=n;double P=0,Q=0,p=0,q=0,R=0,sc=0;for(int j=g;j<e;j++){int i=id[j];double r=rr[i],D=G*(j+.5)*mb/(r*r),w=0,s=0;for(int d=0;d<3;d++){double n_=(x[i][d]-C[o][d])/r;w+=pl[i][d]*n_;s+=(al[i][d]-pl[i][d])*n_;}P+=w;Q+=s;p-=D;q+=A0*xE(D/A0,D0,SL);R+=r;double t2=0;for(int d=0;d<3;d++)t2+=al[i][d]*al[i][d];sc+=t2;}int c=e-g;
        printf("  %s r %.1f kpc, bits within %d: pull %.4f a0 (round %.4f, off %+.3f), push %.4f (round %.4f, off %+.3f); push less pull %+.4f (round %+.4f), scatter of one bit %.4f\n",o?"lump":"galaxy",R/c,g+c/2,P/c/A0,p/c/A0,P/p-1,Q/c/A0,q/c/A0,q>0?Q/q-1:0,(P+Q)/c/A0,(p+q)/c/A0,sqrt(sc/c)/A0);if(o&&g>=100){if(fabs(P/p-1)>worst)worst=fabs(P/p-1);if(q>0&&fabs(Q/q-1)>worst)worst=fabs(Q/q-1);}g=e;}}
    printf("LUMP worst beyond 100 bits %.3f\n",worst);return 0;}
"""

KNOT = "if(knot>0){int nl=(int)(knot*nc);double mb=0;for(int i=0;i<N;i++)if(t[i]==1){mb=m[i];break;}for(int i=0;i<nl;i++){double r=3*sqrt((i+.5)/nl),z=2*U01()-1,ph=2*M_PI*U01(),q=sqrt(1-z*z);x[N][0]=250+r*q*cos(ph);x[N][1]=r*q*sin(ph);x[N][2]=r*z;v[N][0]=v[N][1]=v[N][2]=0;m[N]=mb;u[N]=0;t[N]=1;k[N]=1;N++;}}"


def rep(s, a, b, n=1):
    assert s.count(a) == n, (s.count(a), a)
    return s.replace(a, b)


def common(s):
    """the same in OWH8's program and in this one: places written out, and known answer 3's start"""
    s = rep(s, "if(show){books(o);", owh8k.DUMP)
    s = rep(s, "FS=0;", "FS=0,knot=0,lump=0,lr=40;")
    s = rep(s, 'P_("f",FS)', 'P_("f",FS)P_("knot",knot)P_("lump",lump)P_("lr",lr)')
    return rep(s, "  if(JOINT)for(int i=0;i<N;i++)if(t[i]==1)k[i]=1;", "  " + KNOT + "\n  if(JOINT)for(int i=0;i<N;i++)if(t[i]==1)k[i]=1;")


def patch(s):
    a, b = s.index("/* ---- the calm charge's own part."), s.index("static double itp(")
    s = s[:a] + open(os.path.join(HERE, "owh9_own.m")).read() + s[b:]
    a, b = s.index("/* what is set free if bit i goes over to halo q"), s.index("static long pairs=0;static int chg[NM]")
    s = s[:a] + GOES + s[b:]
    s = rep(s, "double Yi=dep(k[j],i)-dep(k[i],i),Yj=dep(k[i],j)-dep(k[j],j);if(SIZE)", "double Yi=prc(i),Yj=prc(j);if(SIZE)")
    s = rep(s, "double Y=dep(g,i)-dep(l,i);", "double Y=prc(i);")
    s = rep(s, "const double F0=eF[1]+eF[2];double mm=0;", "RF=0;const double F0=0;double mm=0;")
    s = rep(s, "t[i]=t[j]=2;brk++;ch=1;if(SIZE){lists();own();}continue;}", "{sums();double b_=eF[1]+eF[2];t[i]=t[j]=2;brk++;ch=1;lists();own();RF+=eF[1]+eF[2]-b_;}continue;}")
    s = rep(s, "if(ch){lists();own();double F1=eF[1]+eF[2];", "if(ch){lists();double F1=RF;")
    s = rep(s, "  while(tt<tend){for(int i=0;i<N;i++)", "  while(tt<tend){if(step&&step%RC==0){recut();fastf();}for(int i=0;i<N;i++)")
    s = rep(s, '  if(test==1){N=(int)nc;', TESTS + '  if(test==1){N=(int)nc;')
    s = rep(s, 'P_("eps",EPS)', 'P_("eps",EPS)P_("hm",HM)P_("bl",BL)P_("bv",BV)P_("nref",NREF)P_("rc",RC)P_("em",EM)P_("ep",EPT)P_("keep",KEEP)')
    s = rep(s, 'printf("\\n");return 0;}', 'printf("\\nCUBES cut %d times, %d points at the end, energy moved by the cuts %+.5f of binding in all, %.5f summed without sign\\n",CUTS,np_,jump/bind,jumpa/bind);return 0;}')
    return "#import <Metal/Metal.h>\n#define brk broken_\n" + common(s)


def build():
    os.makedirs(RUNS, exist_ok=True)
    s = open(os.path.join(HERE, "..", "OWH8_the_bigger_halo_lies_lower", "owh8.c")).read()
    inc = ["-I", os.path.join(HERE, "..", "..", "closure_2026_12_23", "GWP14B_blind_drag_and_breaking")]
    c = os.path.join(HERE, "owh9.m")
    open(c, "w").write(patch(s))
    subprocess.run(["clang", "-O3", "-mcpu=native", "-ffast-math", "-fobjc-arc", "-w"] + inc + ["-framework", "Metal", "-framework", "Foundation", "-o", EXE, c], check=True)
    c = os.path.join(E, "owh8knot.c")
    open(c, "w").write(common(s))
    subprocess.run(["clang", "-O3", "-mcpu=native", "-ffast-math", "-w"] + inc + ["-o", os.path.join(E, "owh8knot"), c, "-lm"], check=True)


SET = " nref=3 bl=.57 bv=.4 em=2.5 ep=8 rc=8"  # D1, D5
HALF = " h=2.5e-4 eta=.15 hmin=1e-5"
FINE = " nref=2 bl=.65 bv=.4 em=2.5 ep=8 rc=8" + HALF  # after the vote: smaller cubes and half of every step
A0 = {f: float(a) for f, a in owh3.FT.items()}


def jobs(s):
    """OWH8's own runs with twice its calm bits (D1)"""
    return {n: a.replace("nc=4000", "nc=8000").replace("nc=2000", "nc=4000") + SET for n, a in owh8.jobs(s).items()}


def one(j):
    """a run; once more with half of every step if its energy strays by 5 per cent"""
    n, a = j
    for q, z in (("", ""), ("_half", HALF)):
        p = os.path.join(RUNS, n + q)
        if not (os.path.exists(p + ".txt") and "\nRUN" in open(p + ".txt").read()):
            saves.run("owh9", a + z, p)  # D8
            print(time.strftime("%H:%M"), n + q, "in", flush=True)
        r = read(n + q)
        if not r or r["stray"] < .05:
            return


def read(n):
    import re
    import numpy as np
    p = os.path.join(RUNS, n + ".txt")
    if not os.path.exists(p) or "\nRUN" not in open(p).read():
        return None
    s = open(p).read()
    z = s[s.index("\nRUN"):]
    g = lambda k: re.search(r"\b%s=(\S+)" % k, z)[1]
    R, lm = float(g("R")), [float(x) for x in g("lm").split(",")]
    rm = [2 * (R / 4) ** (i / 9.) for i in range(10)]
    I = [i for i in range(10) if rm[i] >= 3]
    w = max(I, key=lambda i: abs(lm[i]))
    r = {"worst": lm[w], "at": rm[w], "edge": lm[10], "ok": abs(lm[w]) <= .1, "fells": float(g("fells")), "farmost": float(g("farmost")), "brk": float(g("brk"))}
    r["stray"] = max(abs(float(x)) for x in re.findall(r"strays (\S+)", s) + re.findall(r"\bstray=(\S+)", z))
    r["left"] = [l for l in s.split("\n") if l.startswith("t ")][-1].split()[5:7]
    a0 = A0["alt" if "alt" in n else "canonical"]
    owh8k.D = RUNS
    K = [(h[0],) + owh8k.knots(h, f, a0) for h, f in owh8k.frames(n)]
    r["knots"], r["ever"], r["top"] = np.mean([k[1] for k in K if k[0] > K[-1][0] - 1.01]), max(k[1] for k in K), max(k[2] for k in K)
    return r


def best(n):
    h = read(n + "_half")
    r = h or read(n)
    if r:
        r["half"] = bool(h)
    return r


def known():
    """known answers 1, 2, 3 and 5; writes owh9_known.out"""
    import re
    import numpy as np
    O = []
    say = lambda s: (O.append(s), print(s, flush=True))
    ask = lambda a, x=EXE, e={}: subprocess.run([x] + a.split(), capture_output=True, text=True, env={**os.environ, **e}).stdout
    say("OWH9, known answers 1, 2, 3 and 5. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED")
    for M in owh3.MASS:
        for i in (1, 2):
            say("1. mb %s seed %d: %s" % (M, i, ask("test=3 mb=%s nc=2000 rp=1 seed=%d" % (M, i) + SET).strip().split("\n")[-1]))
    for lr in (40, 80):
        Q = []
        for i in range(301, 325):
            s = ask("test=4 mb=1e11 lump=.5 nc=8000 lr=%d seed=%d" % (lr, i) + SET)
            Q.append([(float(m[1]), int(m[2]), float(m[3]), float(m[4])) for m in re.finditer(r"lump r (\S+) kpc, bits within (\d+): pull \S+ a0 \(round \S+, off (\S+)\), push \S+ \(round \S+, off (\S+)\)", s)])
        for z in zip(*Q):
            z = np.array(z)
            say("2. lump to %d kpc, at %.0f kpc, %d bits inside: pull off by %+.4f, push by %+.4f (mean of 24 seeds not used in choosing; spread of one %.3f and %.3f)" % (lr, z[0, 0], z[0, 1], z[:, 2].mean(), z[:, 3].mean(), z[:, 2].std(), z[:, 3].std()))
    owh8k.D = RUNS
    for M, r in (("1e10", ""), ("1e11", " resp=1")):
        for w, x, st in (("this program", EXE, SET), ("OWH8's", os.path.join(E, "owh8knot"), "")):
            n = "knot_%s_%s" % (M, w[0])
            ask("mb=%s a0=9.3603e-11 tend=.5 tr=.25 one=1 nc=8000 ns=4000 knot=.1%s%s" % (M, r, st), x, {"SNAP": os.path.join(RUNS, n + ".snap")})
            for h, f in owh8k.frames(n):
                s, top = owh8k.knots(h, f, 9.3603e-11)
                b, calm = f[-800:, :3], int((f[-800:, 7] // 10 == 1).sum())
                say("3. knot by a galaxy of %s, %s, t %.2f: %d of its 800 bits still calm, half of the 800 within %.1f kpc, strongest own pull away from the galaxy %.2f a0, share in forbidden balls %.3f" % (M, w, h[0], calm, np.median(np.linalg.norm(b - np.median(b, 0), axis=1)), top, s))
    for i in (1, 2, 3, 4):
        say("5. " + ask("test=1 nc=4000 seed=%d" % i).strip())
    open(os.path.join(HERE, "owh9_known.out"), "w").write("\n".join(O) + "\n")


def grade():
    O = []
    say = lambda s: (O.append(s), print(s, flush=True))
    say("OWH9: OWH8's falls in a program whose push sees every lump. Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; alpha set by hand; footings never pooled")
    T = lambda r: "%s %+.3f at %.0f, edge %+.2f, bits left %s/%s, strays %.4f, knots %.3f (ever %.3f, own pull up to %.1f a0)%s" % ("on the law" if r["ok"] else "OFF", r["worst"], r["at"], r["edge"], *r["left"], r["stray"], r["knots"], r["ever"], r["top"], ", half step" if r["half"] else "")
    for n in jobs("lone"):
        r = best(n)
        say("known    %-24s %s" % (n, "%s %s" % ("PASS" if abs(r["worst"]) <= .05 and r["stray"] < .05 else "FAIL", T(r)) if r else "not run"))
    for n in jobs("sabotage"):
        r = best(n)
        say("sabotage %-24s %s" % (n, "%s %s" % ("OFF, as it must" if not r["ok"] or min(map(int, r["left"])) > .05 * sum(map(int, r["left"])) else "FAIL", T(r)) if r else "not run"))
    for f in A0:
        H = {}
        for M in owh3.MASS:
            c = {"yes": 0, "no": 0, "none": 0, "open": 0}
            for h in owh8.SHARE:
                for q in owh8.FALL:
                    k = "%s_%s_%s_%s" % (f, M, h, q)
                    r, j = best("size_" + k), best("joint_" + k)
                    if not r or not j:
                        c["open"] += 1
                        say("  %-34s rule: %s; control: %s" % (k, T(r) if r else "not in", T(j) if j else "not in"))
                        continue
                    why = [w for w, b in (("energy strays", max(r["stray"], j["stray"]) >= .05), ("warmth paid", r["fells"] >= .01), ("knots", r["knots"] >= owh8k.SHARE), ("knots in the control", j["knots"] >= owh8k.SHARE), ("the control is off", not j["ok"])) if b]
                    c["none" if why else "yes" if r["ok"] else "no"] += 1
                    say("  %-34s %s; control %s%s" % (k, T(r), T(j), "; NO READING: " + ", ".join(why) if why else ""))
            H[M] = None if c["open"] and c["no"] < 2 else False if c["no"] >= 2 else True if c["yes"] + c["no"] >= 6 else None
            H[M, "open"] = c["open"] > 0
            say("  %s %s: %d on the law, %d off, %d without a reading, %d not in: %s" % (f, M, c["yes"], c["no"], c["none"], c["open"], {True: "HOLDS", False: "DOES NOT", None: "not all in" if c["open"] else "NO READING"}[H[M]]))
        v = [H[M] for M in owh3.MASS]
        w = "not all run" if any(H[M, "open"] and H[M] is None for M in owh3.MASS) else "THE TWO BECOME ONE" if all(v) else "THEY DO NOT" if v == [False, False] else "NO WORD" if None in v else "ONE MASS ONLY (%s)" % [M for M in owh3.MASS if H[M]][0]
        say("WORD of the vote, %s: %s; one program, third settings (D5)" % (f, w))
    open(os.path.join(HERE, "owh9.out"), "w").write("\n".join(O) + "\n")


if __name__ == "__main__":
    if sys.argv[1] == "build":
        build()
    elif sys.argv[1] == "list":
        for s in sys.argv[2].split(","):
            for n, a in jobs(s).items():
                print(n, "|", a)
    elif sys.argv[1] == "run":
        J = [j for s in sys.argv[2].split(",") for j in jobs(s).items()]
        off = lambda n: ("lone" in n or "sabotage" in n or "head_on" in n) and (0, 0) or ("joint" not in n, "1e11" not in n)  # D9: controls first, they serve OWH10 too
        J.sort(key=lambda j: ("lone" not in j[0], "sabotage" not in j[0], "head_on" not in j[0], *off(j[0]), j[0][j[0].index("_"):], "joint" in j[0]))
        with ThreadPoolExecutor(int(sys.argv[3]) if len(sys.argv) > 3 else 4) as p:
            list(p.map(one, J))
        print("all in", flush=True)
    elif sys.argv[1] == "known":
        known()
    else:
        grade()
