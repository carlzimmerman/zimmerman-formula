"""WDS1, added after the four falls of wds1_falls.py were in (DEPARTURES.md, 6): the same program with two repairs.
1. A bit that is let go pays once. In wds1_falls.py it could pay again in every further touch of the same round (1,067 payments for 18 bits in one fall), and each payment takes motion from a pair.
2. Broken charge can heal, as RULES.md, section 4, number 2, has it: a broken bit that touches a calm one with less than 375 km/s settles in its halo, if that is its home (it holds the bit, the way down leads to its stars, and of two such halos it is the one against which the bit moves slowest); w'^2 = (0.85 w)^2 - 4 max(H, 0). LBL2's program had left this out.

    python3 -B wds1_falls2.py build | run [WORKERS] [NAMES] | grade

Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import wds1_falls as W

B = W.B
E = W.E
B.RUNS, B.EXE = os.path.join(E, "falls2"), os.path.join(E, "wds1_falls2")

HEALS = r"""/* ---- WDS1, second program: broken charge heals (RULES.md 4, number 2). Neighbours: the 16 nearest cold bits of every state, the partner one of them at random; odds 1 - exp(-k rho h) */
static int HEAL=0,HB[NM],HK_[NM],nhb=0;static double WH=375,HA_[NM];static long healed=0,hfast=0,hpoor=0,hhome=0;
static void healing(double h,int ON){nhb=0;if(!HEAL||RULE!=1)return;int nb=0;for(int i=0;i<N;i++)nb+=t[i]==2;if(!nb)return;heads();static int ci[NM];int nc_=0;for(int i=0;i<N;i++)if(t[i]==1||t[i]==2)ci[nc_++]=i;
  for(int e=0;e<nc_;e++){int i=ci[e];if(t[i]!=2)continue;double top[16];int ti[16],c_=0;for(int g=0;g<nc_;g++){int j=ci[g];if(j==i)continue;double d=sq3(x[i],x[j]);if(c_==16&&d>=top[15])continue;int l=c_<16?c_++:15;while(l>0&&top[l-1]>d){top[l]=top[l-1];ti[l]=ti[l-1];l--;}top[l]=d;ti[l]=j;}
    if(c_<16)continue;double R=sqrt(top[15]),rho=(R>.3?15:16)*m[i]/(4./3*M_PI*pow(fmax(R,.3),3));if(U01()>=1-exp(-X.k*rho*h))continue;int j=ti[(int)(U01()*16)];if(t[j]!=1||pos[j]<0)continue;double w2=sq3(v[i],v[j]);if(w2>=WH*WH*KMS*KMS){hfast++;continue;}
    int hq=0;double best=1e300;for(int q=1;q<3;q++){if(!SN[q])continue;OF_ o;ownf(x[i],q,&o);double z=sq3(v[i],o.u);if(.5*z<o.P&&z<best&&(!ON||DN[q][j])){best=z;hq=q;}}
    if(hq!=k[j]){hhome++;continue;}double a=dep(k[j],j),z2=w2*(1-X.q)*(1-X.q)-4*(a>0?a:0);if(z2<0){hpoor++;continue;}double f=1-sqrt(z2/w2);for(int d=0;d<3;d++){double z=v[i][d]-v[j][d];v[i][d]-=.5*f*z;v[j][d]+=.5*f*z;}
    double L=.25*X.q*(2-X.q)*w2;u[i]+=.5*L;u[j]+=.5*L;warmth+=m[i]*L;HB[nhb]=i;HK_[nhb]=hq;HA_[nhb++]=a;}}
"""
SET = r"""  if(nhb){lists();own();double b_=eF[1]+eF[2];for(int g=0;g<nhb;g++){int i=HB[g];if(t[i]!=2)continue;t[i]=1;k[i]=HK_[g];paid+=m[i]*HA_[g];if(HA_[g]<0)u[i]-=HA_[g];healed++;chg[nch++]=i;}lists();own();RF+=eF[1]+eF[2]-b_;ch=1;}
"""


def patch(s):
    s = W.patch(s)
    s = B.rep(s, "static int pays(int i,int j,double w2_){double a=dep(k[i],i);if(a>=0){wgo++;return 1;}", "static int PD[NM],PDn=1;static int pays(int i,int j,double w2_){if(PD[i]==PDn)return 0;double a=dep(k[i],i);if(a>=0){PD[i]=PDn;wgo++;return 1;}")
    s = B.rep(s, "u[i]-=a;wgo++;return 1;}", "u[i]-=a;PD[i]=PDn;wgo++;return 1;}")
    s = B.rep(s, "static void touch(double h){if(NOTOUCH)return;nlg=0;YOK=0;", HEALS + "static void touch(double h){if(NOTOUCH)return;nlg=0;nhb=0;PDn++;YOK=0;")
    s = B.rep(s, "  /* LBL2: let go, all of a round at once.", "  healing(h,ON);\n  /* LBL2: let go, all of a round at once.")
    s = B.rep(s, "  if(MOTION){double o=owed,W=0;", SET + "  if(MOTION){double o=owed,W=0;")
    s = B.rep(s, "int j0=joins+brk;", "int j0=joins+brk+letgo+healed;")
    s = B.rep(s, "if(joins+brk!=j0)fastf();", "if(joins+brk+letgo+healed!=j0)fastf();")
    s = B.rep(s, 'P_("way",WAY)', 'P_("way",WAY)P_("heal",HEAL)')
    return B.rep(s, 'printf("WAY %d:', 'printf("HEAL %d: healed %ld, too fast %ld, not at home %ld, could not pay %ld\\n",HEAL,healed,hfast,hhome,hpoor);printf("WAY %d:')


def build():
    os.makedirs(B.RUNS, exist_ok=True)
    c = os.path.join(E, "wds1_falls2.m")
    open(c, "w").write(patch(open(os.path.join(B.OLD, "owh10.m")).read()))
    subprocess.run(["clang", "-O3", "-mcpu=native", "-ffast-math", "-fobjc-arc", "-w", "-I", os.path.join(B.ROOT, "closure_2026_12_23", "GWP14B_blind_drag_and_breaking"), "-framework", "Metal", "-framework", "Foundation", "-o", B.EXE, c], check=True)


def jobs():
    V = {n.replace("_field", ""): a for n, a in B.jobs("vote").items()}
    J = {n + "_heal": a + " way=1 heal=1" for n, a in V.items()}
    J["1e11_small_once"] = V["1e11_small"] + " way=1"
    return J


if __name__ == "__main__":
    a = sys.argv[1:] or [""]
    if a[0] == "build":
        build()
    elif a[0] == "run":
        J = [(n, j) for n, j in jobs().items() if len(a) < 3 or n in a[2:]]
        with ThreadPoolExecutor(int(a[1]) if len(a) > 1 else 2) as ex:
            list(ex.map(B.one, J))
    elif a[0] == "grade":
        print("WDS1, the four falls again: paid once, and broken charge can heal (last row: paid once alone). Alt. LBL2's lines: 0.10 dex at ten radii, smaller kind 0.05 or less, energy 0.05. No vote. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled")
        for n in jobs():
            r = B.read(n) if os.path.exists(os.path.join(B.RUNS, n + ".txt")) else None
            if r is None:
                print("  %-18s not in" % n)
                continue
            s = [l.strip() for l in open(os.path.join(B.RUNS, n + ".txt")) if l.startswith(("HEAL", "WAY", "LABELS"))]
            w = "NO READING" if r["stray"] >= .05 else "INSIDE" if r["ok"] and r["share"] <= .05 else "OUTSIDE"
            print("  %-16s %s: worst %+.3f dex at %.0f kpc; smaller kind %.3f of the calm bits (0.05 at t = %s); calm %.3f of the start; energy strays %.4f; fast touches %d; %s" % (n, w, r["worst"], r["at"], r["share"], r["when"], r["calm"], r["stray"], r["brk"], "; ".join(s)))
    else:
        sys.exit(__doc__)
