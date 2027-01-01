"""LBL2: OWH10's falls of two halos with the label of a bit read off fields. FROZEN_CRITERIA.md.

    python3 -B lbl2.py build
    python3 -B lbl2.py list SETS
    python3 -B lbl2.py run SETS [WORKERS]
    python3 -B lbl2.py grade

The program is OWH10's owh10.m; patch() puts the rule of LBL1 (rule=1), rule M (rule=2) and two sabotages (rule=3, a bit never goes over; rule=4, the label follows only who is deeper) into its routine of touches
and writes lbl2.m out, so that it can be read. rule=0 is OWH10's own.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os
import re
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")
OLD = os.path.join(ROOT, "closure_2026_12_25", "OWH10_empty_space_lies_lower_in_a_halo")
sys.path.insert(0, OLD)
E = os.path.join(ROOT, "_external_data", "lbl2")
RUNS = os.path.join(E, "runs")
EXE = os.path.join(E, "lbl2")

FIELDS = r"""/* ---- LBL2: whose is a bit? Everything is read at the head of a round of touches, from the calm charge of each halo alone, at the place of the bit:
   P the climb out of the halo's own calm charge (Newton), u the frame that its push carries (its bits' speeds, weighted with mass x depth of push over distance), D its own pull over a0, vr^2 = r a0 E(D), r from the halo's middle;
   Y the depth of its push without the wall, H (dep) the height of a bit of that halo there, wall included */
static int RULE=0,YOK=0;static double YO[3][NM];static float SA[3][8][NM];static int SI[3][NM],SN[3];static long letgo=0,bothrest=0,opens=0,notheld=0,heals=0,even7=0;
typedef struct{double P,D,vr,u[3];}OF_;
static void heads(void){if(YOK)return;float b=pm_.bg;pm_.bg=0;run(1,1,0);for(int j=0;j<ncb;j++){double a=0,c_=0;for(int g=0;g<CH;g++){a+=fO[2*(j*CH+g)];c_+=fO[2*(j*CH+g)+1];}YO[1][cb[j]]=a;YO[2][cb[j]]=c_;}pm_.bg=b;run(1,0,0);
  for(int q=1;q<3;q++){int n=0;for(int j=0;j<no[q];j++){int i=ord[q][j];if(pos[i]<0)continue;for(int d=0;d<3;d++){SA[q][d][n]=x[i][d];SA[q][4+d][n]=v[i][d];}SA[q][3][n]=m[i];SA[q][7][n]=m[i]*YO[q][i];SI[q][n]=i;n++;}SN[q]=n;}YOK=1;}
static void ownf(const double*z,int q,OF_*o){const float X0=z[0],Y0_=z[1],Z0=z[2],e2=ES*ES;const float*restrict a=SA[q][0],*restrict b=SA[q][1],*restrict c_=SA[q][2],*restrict M=SA[q][3],*restrict p=SA[q][4],*restrict r=SA[q][5],*restrict s=SA[q][6],*restrict y=SA[q][7];float f=0,e=0,J0=0,J1=0,J2=0,g0=0,g1=0,g2=0;const int n=SN[q];
#pragma clang loop vectorize(enable) interleave_count(4)
  for(int j=0;j<n;j++){float ex=a[j]-X0,ey=b[j]-Y0_,ez=c_[j]-Z0,q2=ex*ex+ey*ey+ez*ez,w=q2>0?1.f/sqrtf(q2+e2):0,h=M[j]*w,l=y[j]*w,t_=h*w*w;f+=h;e+=l;J0+=l*p[j];J1+=l*r[j];J2+=l*s[j];g0+=t_*ex;g1+=t_*ey;g2+=t_*ez;}
  o->P=G*f;if(!(e>0)){o->u[0]=V[q][0];o->u[1]=V[q][1];o->u[2]=V[q][2];}else{o->u[0]=J0/e;o->u[1]=J1/e;o->u[2]=J2/e;}o->D=G*sqrt((double)g0*g0+(double)g1*g1+(double)g2*g2)/A0;double R2=0;for(int d=0;d<3;d++)R2+=(z[d]-c[q][d])*(z[d]-c[q][d]);o->vr=sqrt(sqrt(R2)*A0*xE(o->D,D0,SL));}
static inline double sq3(const double*a,const double*b){double s=0;for(int d=0;d<3;d++)s+=(a[d]-b[d])*(a[d]-b[d]);return s;}
"""

LOCAL = r"""      if(RULE&&ot){const int A=k[i],B=k[j];int mi=0,mj=0,li=0,lj=0,dd=0;OF_ ia,ib,ja,jb;heads();
        if(RULE==2){double ya=.5*(YO[A][i]+YO[A][j]),yb=.5*(YO[B][i]+YO[B][j]);if(!(.5*w2<(ya<yb?ya:yb))){rests++;continue;}mi=mj=1;}
        else{ownf(x[i],A,&ia);ownf(x[i],B,&ib);ownf(x[j],B,&jb);ownf(x[j],A,&ja);
          int hi=.5*sq3(v[i],ia.u)+dep(A,i)<ia.P,hi2=.5*sq3(v[i],ib.u)<ib.P,hj=.5*sq3(v[j],jb.u)+dep(B,j)<jb.P,hj2=.5*sq3(v[j],ja.u)<ja.P;
          int oi=36*sq3(ia.u,ib.u)<=pow(fmin(ia.vr,ib.vr),2),oj=36*sq3(ja.u,jb.u)<=pow(fmin(ja.vr,jb.vr),2);if(RULE==3)oi=oj=0;
          int ri=36*sq3(v[i],ia.u)<=ia.vr*ia.vr,rj=36*sq3(v[j],jb.u)<=jb.vr*jb.vr;if((ri||rj)&&!(oi&&oj)){bothrest++;continue;}
          if(oi&&oj)opens++;if(!hi||!hj)notheld++;mi=hi2&&(!hi||oi);mj=hj2&&(!hj||oj);if(RULE==3)mi=mj=0;if(RULE==4){mi=mj=1;}
          li=!hi&&!mi&&ia.D<.5*D0;lj=!hj&&!mj&&jb.D<.5*D0;dd=1;}
        for(int q=0;q<3;q++){v[i][q]-=.5*X.q*dv[q];v[j][q]+=.5*X.q*dv[q];}double E=.25*X.q*(2-X.q)*w2;soft++;warmth+=m[i]*E;cross++;u[i]+=.5*E;u[j]+=.5*E;
        if(NOJOIN||RULE==3)mi=mj=0;if(mi||mj){double Yi=prc(i),Yj=prc(j);int f7=0;
          if(dd&&RULE==1){if(mi&&fabs(PO[B][pos[i]]-PO[A][pos[i]])<KMS*KMS){if(ib.P>ia.P)f7|=1;else mi=0;}if(mj&&fabs(PO[A][pos[j]]-PO[B][pos[j]])<KMS*KMS){if(ja.P>jb.P)f7|=2;else mj=0;}}
          double gi=mi?-Yi:-1e300,gj=mj?-Yj:-1e300;int S=gi>gj?i:j,P=S==i?j:i,force=S==i?f7&1:f7&2;if((S==i?mi:mj)&&((S==i?gi:gj)>0||force)){double y,z;FORCE=force!=0;int was=k[S];z=goes(S,k[P],&y);FORCE=0;if(k[S]!=was){if(force)even7++;u[S]+=.5*z/m[S];u[P]+=.5*z/m[P];paid+=y;chg[nch++]=S;ch=1;if(S==i)li=0;else lj=0;}}}
        if(RULE==1){if(li)LG[nlg++]=i;if(lj)LG[nlg++]=j;}continue;}
"""

END = r"""  /* LBL2: let go, all of a round at once. rule 1: those noted above. rule 2: every calm bit outside the outermost sphere about its halo's middle where the halo's own pull is half the threshold */
  if(RULE==2&&!NOJOIN)for(int q=1;q<3;q++){static double rr[NM];static int id[NM];int n=0;for(int j=0;j<no[q];j++){int i=ord[q][j];if(k[i]==q&&t[i]==1){id[n++]=i;rr[i]=sqrt(sq3(x[i],c[q]));}}if(!n)continue;qsort_b(id,n,sizeof(int),^(const void*a,const void*b){double z=rr[*(int*)a]-rr[*(int*)b];return z<0?-1:z>0;});double M=0,RO=0;for(int j=0;j<n;j++){M+=m[id[j]];if(G*M/(rr[id[j]]*rr[id[j]]+1e-12)/A0>=.5*D0)RO=rr[id[j]];}for(int j=n-1;j>=0&&rr[id[j]]>RO;j--)LG[nlg++]=id[j];}
  if(nlg){int any=0;double b_=0;for(int g=0;g<nlg;g++){int i=LG[g];if(t[i]!=1)continue;if(!any){lists();own();sums();b_=eF[1]+eF[2];any=1;}}
    for(int g=0;g<nlg;g++){int i=LG[g];if(t[i]!=1)continue;double a=dep(k[i],i);if(a<0){if(u[i]>=-a){u[i]+=a;paid-=m[i]*a;}}else{u[i]+=a;paid-=m[i]*a;}t[i]=2;letgo++;chg[nch++]=i;}
    if(any){lists();own();RF+=eF[1]+eF[2]-b_;ch=1;}}
"""


def rep(s, a, b, n=1):
    assert s.count(a) == n, (s.count(a), a[:90])
    return s.replace(a, b)


def patch(s):
    s = rep(s, "static double goes(int i,int q,double*y){if(pos[i]<0)return 0;const int l=k[i];double z=m[i]*dcs(l,q,m[i]);*y=shift(i,q);z-=*y;\n  if(z>0){",
            "static int FORCE=0,LG[2*NM],nlg=0;\nstatic double goes(int i,int q,double*y){if(pos[i]<0)return 0;const int l=k[i];double z=m[i]*dcs(l,q,m[i]);*y=shift(i,q);z-=*y;\n  if(z>0||FORCE){")
    s = rep(s, "static void touch(double h){if(NOTOUCH)return;", FIELDS + "static void touch(double h){if(NOTOUCH)return;nlg=0;YOK=0;if(RULE&&no[1]&&no[2])heads();")
    s = rep(s, "      int ot=k[i]!=k[j];if(ot&&!(moves(i)&&moves(j))){rests++;continue;}", "      int ot=k[i]!=k[j];\n" + LOCAL + "      if(ot&&!(moves(i)&&moves(j))){rests++;continue;}")
    s = rep(s, "    if(!NOJOIN&&!MOTION){int z[3]={0};", "    if(!NOJOIN&&!MOTION&&!RULE){int z[3]={0};")
    s = rep(s, "  if(MOTION){double o=owed,W=0;if(ch){lists();own();", END + "  if(MOTION){double o=owed,W=0;if(ch){lists();own();")
    s = rep(s, 'P_("size",SIZE)', 'P_("size",SIZE)P_("rule",RULE)')
    s = rep(s, "static int chg[NM],nch=0;", "static int chg[4*NM],nch=0;")
    # known answer 2: the fields that the rule reads, at 12 bits of each halo at the start of a fall
    s = rep(s, "lists();middles();slowf();fastf();static int st[NM];", r"""lists();middles();slowf();fastf();if(test==7){heads();for(int q=1;q<3;q++)for(int g=0;g<12;g++){int i=ord[q][(int)((g+.5)/12*no[q])];OF_ o;ownf(x[i],q,&o);double W[3]={0},M=0;for(int j=0;j<no[q];j++){int e=ord[q][j];M+=m[e];for(int d=0;d<3;d++)W[d]+=m[e]*v[e][d];}for(int d=0;d<3;d++)W[d]/=M;printf("FIELD %d %.6e %.6e %.6e %.6e %.6e %.6e %.6e\n",q,sqrt(sq3(x[i],c[q])),o.P/(KMS*KMS),YO[q][i]/(KMS*KMS),dep(q,i)/(KMS*KMS),o.D,o.vr/KMS,sqrt(sq3(o.u,W))/KMS);}return 0;}static int st[NM];""")
    # what the labels did, beside the old line of counts
    s = rep(s, 'printf("RUN R=%.1f OK=%d', 'printf("LABELS rule %d: let go %ld, at rest in their own %ld, open %ld, not held %ld, no field %ld\\n",RULE,letgo,bothrest,opens,notheld,even7);printf("RUN R=%.1f OK=%d')
    return s


def build():
    os.makedirs(RUNS, exist_ok=True)
    c = os.path.join(HERE, "lbl2.m")
    open(c, "w").write(patch(open(os.path.join(OLD, "owh10.m")).read()))
    subprocess.run(["clang", "-O3", "-mcpu=native", "-ffast-math", "-fobjc-arc", "-w", "-I", os.path.join(ROOT, "closure_2026_12_23", "GWP14B_blind_drag_and_breaking"), "-framework", "Metal", "-framework", "Foundation", "-o", EXE, c], check=True)


SET = " a0=1.1312e-10 rp=0 seed=1 tend=4 nc=2000 ns=1000 size=1 alpha=0 nref=3 bl=.57 bv=.4 em=2.5 ep=8 rc=8 bag=0.0752216184"


def jobs(s):
    """OWH10's head-on starts on alt, half its bits, 4 billion years. SETS: vote, sabotage, rulem, old (rule 0, the record's own, as a control)"""
    F = {"%s_%s" % (M, h): "tr=.1 mb=%s%s%s" % (M, " resp=1" if M == "1e11" else "", f) + SET for M in ("1e10", "1e11") for h, f in (("equal", ""), ("small", " f=.15"))}
    if s == "vote":
        return {n + "_field": a + " rule=1 wb=750" for n, a in F.items()}
    if s == "sabotage":
        return {"1e10_equal_lock": F["1e10_equal"] + " rule=3 wb=750"}
    if s == "rulem":
        return {n + "_rulem": a + " rule=2 wb=1e9" for n, a in F.items()}
    if s == "old":
        return {n + "_old": a + " rule=0" for n, a in F.items()}


def one(j):
    n, a = j
    p = os.path.join(RUNS, n)
    if not (os.path.exists(p + ".txt") and "\nRUN" in open(p + ".txt").read()):
        with open(p + ".txt", "w") as f:
            subprocess.run([EXE] + a.split(), stdout=f, stderr=subprocess.DEVNULL, env={**os.environ, "SNAP": p + ".snap"})
        print(time.strftime("%H:%M"), n, "in", flush=True)


def read(n):
    s = open(os.path.join(RUNS, n + ".txt")).read()
    if "\nRUN" not in s:
        return None
    L = [l for l in s.split("\n") if l.startswith("t ")]
    f = lambda l: [int(z) for z in re.search(r"marks (\d+) (\d+)", l).groups()]
    sh = [(float(l.split()[1]), min(f(l)) / max(1, sum(f(l)))) for l in L]
    g = lambda k: re.search(r"\b%s=(\S+)" % k, s).group(1)
    return dict(ok=g("OK") == "1", worst=float(g("worst")), at=float(g("at")), stray=max(abs(float(z)) for z in re.findall(r"strays (\S+)", s)), share=sh[-1][1], calm=sum(f(L[-1])) / sum(f(L[0])),
                when=next((t for t, z in sh if z <= .05), None), apart=float(L[-1].split()[3]), labels=re.search(r"LABELS .*", s).group(0), brk=int(g("brk")))


def grade():
    O = []
    say = lambda s: (O.append(s), print(s, flush=True))
    say("LBL2: two halos fall together, the halo of each bit read off fields. Alt. Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; B, D0, the sixth, 750 km/s and 0.85 set by hand; footings never pooled")
    T = lambda r: "%s, worst %+.3f at %.0f kpc; smaller kind %.3f of the calm bits (0.05 at t = %s); calm %.3f of the start; galaxies %.1f kpc apart; energy strays %.4f; %s, broken in %d fast touches" % (
        "on the law" if r["ok"] else "OFF", r["worst"], r["at"], r["share"], r["when"], r["calm"], r["apart"], r["stray"], r["labels"], r["brk"])
    H = {}
    for n in jobs("vote"):
        r = read(n)
        v = None if r is None or r["stray"] >= .05 else r["ok"] and r["share"] <= .05
        H.setdefault(n[:4], []).append(v)
        say("  %-18s %s: %s" % (n, {True: "HOLDS", False: "DOES NOT", None: "NO READING" if r else "not in"}[v], T(r) if r else ""))
    s = read("1e10_equal_lock")
    bite = s is not None and not s["ok"] and s["share"] > .05
    say("  sabotage, a bit never goes over: %s: %s" % ("seen, two labels and off the law" if bite else "NOT SEEN", T(s) if s else "not in"))
    m = {M: False if False in v else None if None in v else True for M, v in H.items()}
    w = "NO WORD" if not bite or None in m.values() and not all(v is False for v in m.values()) else "THE TWO BECOME ONE" if all(m.values()) else "ONE MASS ONLY (%s)" % [M for M in m if m[M]][0] if any(m.values()) else "THEY DO NOT"
    say("WORD: %s; one program" % w)
    for k in ("rulem", "old"):
        for n in jobs(k):
            if os.path.exists(os.path.join(RUNS, n + ".txt")) and read(n):
                say("  told, no vote: %-16s %s" % (n, T(read(n))))
    open(os.path.join(HERE, "lbl2.out"), "w").write("\n".join(O) + "\n")


if __name__ == "__main__":
    if sys.argv[1] == "build":
        build()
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
