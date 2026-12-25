"""OWH8: a bigger halo lies lower in energy; do two halos become one with heat never paying? FROZEN_CRITERIA.md.

    python3 -B owh8.py build
    python3 -B owh8.py list SETS              names of the runs
    python3 -B owh8.py run SETS [WORKERS]     SETS: lone,known,sabotage,size,joint,a1.5,a6
    python3 -B owh8.py grade                  writes owh8.out

The program is OWH3's owh3.c with OWH7's start and the changes named in patch() (owh8.c is written out, so that it can be read). size=1 turns the energy of size on, joint=1 gives all calm charge one push (the law on record), vf=0 lets the halos go from rest, eps is the step for the force on the cores (D7).
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "OWH3_a_real_collision"), os.path.join(HERE, "..", "OWH7_a_small_halo_falls_in")]
import owh3
import owh7

E = os.path.join(HERE, "..", "..", "_external_data", "owh8")
RUNS = os.path.join(E, "runs")
EXE = os.path.join(E, "owh8")
BITS = " nc=2000 ns=2000"
FALL = {**{q: owh3.ORB[q] + " tend=6.5" for q in ("head_on", "tenth_1", "fifth")}, "rest": "rp=0 vf=0 seed=5 tend=10"}
SHARE = {"small": " f=.15", "equal": ""}
RULE = {"size": " size=1 alpha=3", "joint": " joint=1", "a1.5": " size=1 alpha=1.5", "a6": " size=1 alpha=6"}

SIZE = r"""/* OWH8: a halo of calm mass N has the energy -csz(N), the same for every bit wherever it lies. SIZE: a bit goes over if that sets energy free; what is free becomes warmth; warmth never pays */
static int SIZE=0,JOINT=0;static double ALPHA=0,VF=1,MN_[3],fells=0;static long back=0,held=0;
static double csz(double n){return n>0?2./3*ALPHA*sqrt(G*A0)*n*sqrt(n):0;}
static void masses(void){MN_[1]=MN_[2]=0;for(int i=0;i<N;i++)if(t[i]==1)MN_[k[i]]+=m[i];}
static double dcs(int a,int b,double q){return (csz(MN_[b]+q)+csz(MN_[a]-q)-csz(MN_[b])-csz(MN_[a]))/q;}
static double lone_(int a,double q){return (csz(MN_[a])-csz(MN_[a]-q))/q;}
"""


GOES = r"""/* what is set free if bit i goes over to halo q, its own push included; y: what the push's energy costs. Undone if nothing is */
static long undone=0,joins;
static double goes(int i,int q,double*y){static SH P_s[3][3];const double F[4]={eP,eF[1],eF[2],stiff};const int l=k[i];double z=m[i]*dcs(l,q,m[i]);memcpy(P_s,Ps,sizeof(Ps));k[i]=q;lists();own_(1);*y=eF[1]+eF[2]-F[1]-F[2];z-=*y;
  if(z>0){own();MN_[l]-=m[i];MN_[q]+=m[i];joins++;return z;}k[i]=l;lists();memcpy(Ps,P_s,sizeof(Ps));eP=F[0];eF[1]=F[1];eF[2]=F[2];stiff=F[3];undone++;return 0;}
"""


def patch(s):
    def rep(a, b, n=1):
        nonlocal s
        assert s.count(a) == n, (s.count(a), a)
        s = s.replace(a, b)
    rep("static long pairs=0;static int chg[NM]", SIZE + "static long pairs=0;static int chg[NM]")
    rep("if(NOTOUCH)return;mk(&Q,3,12);", "if(NOTOUCH)return;static double uw[NM];if(SIZE){masses();memcpy(uw,u,sizeof(double)*N);}mk(&Q,3,12);")
    # breaking has to pay for leaving the halo too
    rep("if(w2>=X.wb*X.wb){double a=dep(k[i],i),o=dep(k[j],j);u[i]+=a;u[j]+=o;",
        "double need=0;if(SIZE&&w2>=X.wb*X.wb){need=lone_(k[i],m[i])+lone_(k[j],m[j]);if(.25*w2<need-dep(k[i],i)-dep(k[j],j)){held++;need=-1;}}"
        "if(w2>=X.wb*X.wb&&need>=0){double a=dep(k[i],i),o=dep(k[j],j);if(SIZE){double le=need-a-o;if(le<0)le=0;double f=1-sqrt(1-4*le/w2);for(int q=0;q<3;q++){v[i][q]-=.5*f*dv[q];v[j][q]+=.5*f*dv[q];}MN_[k[i]]-=m[i];MN_[k[j]]-=m[j];if(need<a+o){u[i]+=.5*(a+o-need);u[j]+=.5*(a+o-need);}}else{u[i]+=a;u[j]+=o;}")
    # going over in a touch
    rep("double Yi=dep(k[j],i)-dep(k[i],i),Yj=dep(k[i],j)-dep(k[j],j);int S=Yi>Yj?i:j,P=S==i?j:i;double Y=S==i?Yi:Yj;u[S]+=E;",
        "double Yi=dep(k[j],i)-dep(k[i],i),Yj=dep(k[i],j)-dep(k[j],j);"
        "if(SIZE){u[i]+=.5*E;u[j]+=.5*E;double gi=dcs(k[i],k[j],m[i])-Yi,gj=dcs(k[j],k[i],m[j])-Yj,g=gi>gj?gi:gj,b=gi>gj?gj:gi;int S=gi>gj?i:j,P=S==i?j:i;if(b<0&&.25*w2>=-b)back++;"
        "if(!NOJOIN&&g>0){u[S]+=.5*g;u[P]+=.5*g*m[S]/m[P];paid+=m[S]*(S==i?Yi:Yj);chg[nch++]=S;MN_[k[S]]-=m[S];MN_[k[P]]+=m[S];k[S]=k[P];joins++;ch=1;}continue;}"
        "int S=Yi>Yj?i:j,P=S==i?j:i;double Y=S==i?Yi:Yj;u[S]+=E;")
    # at rest in both halos
    rep("if(t[i]!=1||k[i]!=l||moves(i))continue;double Y=dep(g,i)-dep(l,i);",
        "if(t[i]!=1||k[i]!=l||moves(i))continue;double Y=dep(g,i)-dep(l,i);if(SIZE){double w=0;for(int d=0;d<3;d++){double e=v[i][d]-V[g][d];w+=e*e;}double z_=dcs(l,g,m[i])-Y;if(w<LINE*LINE&&z_>0){u[i]+=z_;paid+=m[i]*Y;chg[nch++]=i;MN_[l]-=m[i];MN_[g]+=m[i];k[i]=g;joins++;ch=1;}continue;}")
    rep("o-=f*w;}owed=o;}}", "o-=f*w;}owed=o;}if(SIZE)for(int i=0;i<N;i++)if(u[i]<uw[i])fells+=m[i]*(uw[i]-u[i]);}")
    rep("own();o[0]=K;", "own();if(SIZE){masses();W-=csz(MN_[1])+csz(MN_[2]);}o[0]=K;")
    rep("v[i][0]-=s*vr;v[i][1]+=s*vt;", "v[i][0]-=VF*s*vr;v[i][1]+=VF*s*vt;", 2)
    rep('P_("f",FS)', 'P_("f",FS)P_("size",SIZE)P_("alpha",ALPHA)P_("vf",VF)P_("joint",JOINT)')
    rep("  lists();middles();slowf();fastf();static int st[NM];", "  if(JOINT)for(int i=0;i<N;i++)if(t[i]==1)k[i]=1;\n  lists();middles();slowf();fastf();static int st[NM];")
    rep(' cross=%ld soft=%ld brk=%ld stray=%.4f lm="', ' cross=%ld soft=%ld brk=%ld back=%ld held=%ld fells=%.5f stray=%.4f lm="')
    rep("joins,cross,soft,brk,(o[0]", "joins,cross,soft,brk,back,held,fells/bind,(o[0]")
    # D7: the force on the cores is a slope taken by a small step; with 0.002 kpc its error was some 0.1 a0, always the same way
    rep("static void fastf(void){double q_[3];const double e_=.002;", "static double EPS=2e-5;static void fastf(void){double q_[3];const double e_=EPS;")
    rep('P_("size",SIZE)', 'P_("size",SIZE)P_("eps",EPS)')
    # D7: a bit goes over only if the whole energy, its own push included, is lower afterwards: the push is solved with the bit gone over, and undone if nothing is set free
    rep("static long pairs=0;static int chg[NM]", GOES + "static long pairs=0;static int chg[NM]")
    rep("if(!NOJOIN&&g>0){u[S]+=.5*g;u[P]+=.5*g*m[S]/m[P];paid+=m[S]*(S==i?Yi:Yj);chg[nch++]=S;MN_[k[S]]-=m[S];MN_[k[P]]+=m[S];k[S]=k[P];joins++;ch=1;}continue;}",
        "if(!NOJOIN&&g>0){double y,z=goes(S,k[P],&y);if(z>0){u[S]+=.5*z/m[S];u[P]+=.5*z/m[P];paid+=y;chg[nch++]=S;ch=1;}}continue;}")
    rep("if(w<LINE*LINE&&z_>0){u[i]+=z_;paid+=m[i]*Y;chg[nch++]=i;MN_[l]-=m[i];MN_[g]+=m[i];k[i]=g;joins++;ch=1;}continue;}",
        "if(w<LINE*LINE&&z_>0){double y,z=goes(i,g,&y);if(z>0){u[i]+=z/m[i];paid+=y;chg[nch++]=i;ch=1;}}continue;}")
    rep("t[i]=t[j]=2;brk++;ch=1;continue;}", "t[i]=t[j]=2;brk++;ch=1;if(SIZE){lists();own();}continue;}")
    rep(" back=%ld held=%ld fells", " undone=%ld back=%ld held=%ld fells")
    rep("joins,cross,soft,brk,back,held,", "joins,cross,soft,brk,undone,back,held,")
    return s


def jobs(s):
    o = {}
    for f, a in owh3.FT.items():
        for M in owh3.MASS:
            b = "tr=.25 mb=%s a0=%s%s" % (M, a, owh7.FINE[M])
            if s in RULE:
                for h, z in SHARE.items():
                    for q, r in FALL.items():
                        if s[0] == "a" and (f, M) != ("canonical", "1e11") or s[0] == "a" and q in ("head_on", "fifth"):
                            continue
                        o["%s_%s_%s_%s_%s" % (s, f, M, h, q)] = "%s %s%s%s%s" % (b, r, z, BITS, RULE[s])
            elif s == "lone":
                o["lone_%s_%s" % (f, M)] = b + " tend=6.5 one=1 nc=4000 ns=4000"  # the bits of the whole galaxy: twice nc=2000
            elif f == "canonical" and s == "sabotage":
                o["sabotage_%s_%s" % (f, M)] = "%s %s f=.15%s size=1 alpha=0" % (b, FALL["tenth_1"], BITS)
            elif s == "known" and M == "1e10":
                n = "P_%s_1e10_fifth" % f
                o["known_%s" % n] = owh7.jobs("P")[n] + " eps=.002"  # OWH7's own step for the force on the cores
    return o


def one(j):
    p = os.path.join(RUNS, j[0] + ".txt")
    if os.path.exists(p) and "\nRUN" in open(p).read():
        return
    with open(p, "w") as g:
        subprocess.run([EXE] + j[1].split(), stdout=g, stderr=subprocess.STDOUT)
    print(j[0], "in", flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "build":
        os.makedirs(RUNS, exist_ok=True)
        c = os.path.join(HERE, "owh8.c")
        open(c, "w").write(patch(owh7.source()))
        subprocess.run(["clang", "-O3", "-mcpu=native", "-ffast-math", "-w", "-I", os.path.join(HERE, "..", "..", "closure_2026_12_23", "GWP14B_blind_drag_and_breaking"), "-o", EXE, c, "-lm"], check=True)
    elif sys.argv[1] == "list":
        for s in sys.argv[2].split(","):
            for n, a in jobs(s).items():
                print(n, "|", a)
    elif sys.argv[1] == "run":
        J = [j for s in sys.argv[2].split(",") for j in jobs(s).items()]
        with ThreadPoolExecutor(int(sys.argv[3]) if len(sys.argv) > 3 else 8) as p:
            list(p.map(one, J))
    else:
        import owh8g
        owh8g.grade()
