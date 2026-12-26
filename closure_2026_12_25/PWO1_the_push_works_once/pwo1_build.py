"""PWO1: builds the programs. The stage before the hand-over is the record's round program (GWP14B's galaxies as HOP4 built it, text read only) with two switches: `push=` the push's strength over a0,
and PWO1_T / PWO1_OUT in the surroundings: write all shells when these times are reached. The stage after it is pwo1_orbits.c. Every replaced line must be found exactly once.
python3 -B pwo1_build.py. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, subprocess
H = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(H + '/../..'); X = ROOT + '/_external_data'; E = X + '/pwo1'; os.makedirs(E + '/dump', exist_ok=True)
CC = ['/usr/bin/clang', '-O3', '-mcpu=native', '-ffast-math', '-w']
def rep(s, a, b):
    assert s.count(a) == 1, (s.count(a), a[:80]); return s.replace(a, b)
def halo_text():
    s = open(X + '/hop4/halo.c').read()
    s = rep(s, 'static double REST=1./6;', 'static double REST=1./6,PUSH_=1;')
    s = rep(s, 'X.a0=A0;X.e2=EPS*EPS;X.bg=', 'X.a0=PUSH_*A0;X.e2=EPS*EPS;X.bg=')
    s = rep(s, 'e=A0*xEr(&X,', 'e=PUSH_*A0*xEr(&X,')
    s = rep(s, 'P("n",N)P("mb",MB)', 'P("push",PUSH_)P("n",N)P("mb",MB)')
    s = rep(s, 'meetall(dt);accel(an,wn);t+=dt;st++;', '''meetall(dt);accel(an,wn);t+=dt;st++;
    {static double T_[40];static int nT=-1,iT=0;static char*O_=0;if(nT<0){nT=0;char*e=getenv("PWO1_T");O_=getenv("PWO1_OUT");while(e&&O_&&*e&&nT<40){T_[nT++]=strtod(e,&e);if(*e==',')e++;}}
    if(iT<nT&&t>=T_[iT]-1e-12){char q[900];snprintf(q,sizeof q,"%s_%g.txt",O_,T_[iT++]);FILE*g=fopen(q,"w");fprintf(g,"# %.10g %.10g %.8g %g\\n",t,Dn,X.warm+X.heat,PUSH_);for(int i=0;i<N;i++)fprintf(g,"%.9g %.9g %.9g %.9g %g %.9g %d\\n",s[i].r,s[i].v,s[i].L,s[i].m,s[i].f,s[i].u,s[i].st);fclose(g);if(iT==nT&&getenv("PWO1_STOP"))return 0;}}''')
    return s
GB = ROOT + '/closure_2026_12_23/GWP14B_blind_drag_and_breaking'
def shell_text():
    """the clusters: GWP14B's shell.c with a push of strength PWO_S and one hand-over at PWO_TH (0: never)"""
    s = open(GB + '/shell.c').read()
    s = rep(s, '#define NT 16000\n', '#define NT 16000\n#include "pwo1_hand_shell.h"\n')
    s = rep(s, 'KEY*k=malloc(n*sizeof(KEY)),', 'int handed=0;memset(PWO_OUT,0,sizeof PWO_OUT);KEY*k=malloc(n*sizeof(KEY)),')
    s = rep(s, 'X.G=p->G;X.a0=p->a0;', 'X.G=p->G;X.a0=PWO_S*p->a0;')
    s = rep(s, 'g+=p->a0*E;', 'g+=X.a0*E;')
    return rep(s, "      if(!p->push)break;   /* control: no push, no meetings */", "      if(PWO_TH>0&&!handed&&p->push&&t>=PWO_TH-1e-9){handed=1;pwo_hand(&X,k,n,r,v,m,L,f1,st,rt);PWO_OUT[5]=t;continue;}\n      if(!p->push)break;   /* control: no push, no meetings */")
def flat_text():
    s = open(ROOT + '/closure_2026_12_24/FDS1_flat_disc_run_forward/fds1.c').read()
    s = rep(s, '#define NB 1500\n', '#define NB 1500\n#include "pwo1_hand_flat.h"\n')
    s = rep(s, 'P("a0",a0)P("k",K)', 'P("hand",TH)P("dtf",DTF)P("hmode",HMODE)P("efh",EFH)P("a0",a0)P("k",K)')
    s = rep(s, 'P("hand",TH)', 'P("hand",TH)P("ads",ADS)')
    s = rep(s, 'if(!first){for(int p=0;p<N;p++){vR[p]+=.5*dt*aR[p];', 'SUBON=!first&&ADS>0&&!pushon;if(SUBON)fast_pick(dt);if(!first){for(int p=0;p<N;p++){if(SUBON&&nsub[p]>1)continue;vR[p]+=.5*dt*aR[p];')
    s = rep(s, '}}t+=dt;steps++;}', '}}if(SUBON)fast_first(dt);t+=dt;steps++;}')
    s = rep(s, 'D0=Y0/(1+Y0)*(rest?1:Hof(a)/H0);E0=D0/(1-D0);', 'D0=Y0/(1+Y0)*(rest?1:Hof(a)/H0);E0=D0/(1-D0);LAM_=lam;')
    s = rep(s, '      if(!first){vR[p]+=.5*dt*aR[p];', '      if(!first&&!(SUBON&&nsub[p]>1)){vR[p]+=.5*dt*aR[p];')
    s = rep(s, '    if(rest){double k_=0;', '    if(SUBON)fast_again(dt);\n    if(rest){double k_=0;')
    return rep(s, 'if(t>=T-1e-9)break;if(K>0)meet(dt);}', 'if(t>=T-1e-9)break;if(TH>0&&!handed&&pushon&&t>=TH-1e-9){hand_over(t,UK);pushon=0;K=0;dt=DTF;}if(K>0)meet(dt);}')
def cc(src, out, *a):
    subprocess.check_call(CC + ['-o', out + '.new', src, *a]); os.replace(out + '.new', out)
if __name__ == '__main__':
    open(E + '/halo.c', 'w').write(halo_text())
    cc(E + '/halo.c', E + '/halo', '-I', ROOT + '/closure_2026_12_23/GWP14B_blind_drag_and_breaking', '-I', ROOT + '/closure_2026_12_24/HOP3_two_halos_become_one', '-lm'); cc(H + '/pwo1_orbits.c', E + '/orbits', '-lm')
    open(E + '/flat.c', 'w').write(flat_text()); cc(E + '/flat.c', E + '/flat', '-I', H, '-DACCELERATE_NEW_LAPACK', '-framework', 'Accelerate', '-lm'); open(E + '/shell.c', 'w').write(shell_text()); subprocess.check_call(['/usr/bin/clang', '-O3', '-mcpu=native', '-w', '-shared', '-o', E + '/shell.so.new', E + '/shell.c', '-I', H, '-I', GB]); os.replace(E + '/shell.so.new', E + '/shell.so'); print('built')
