"""HOP3: builds the galaxy program with a push for every mark from HOP2's built source (read-only) by named replacements, each found exactly once. share: part of the charge that takes the second mark at time tm (Gyr); tm=0: from the beginning. Information only; adopts nothing"""
import os, subprocess, sys
H = os.path.dirname(os.path.abspath(__file__)); D = H + '/../../_external_data'; E = D + '/hop3'; S = H + '/../../closure_2026_12_23/GWP14B_blind_drag_and_breaking'; os.makedirs(E, exist_ok=True); g = open(D + '/hop2/hop2_gal.c').read()
def rep(a, b):
    global g
    assert g.count(a) == 1, (g.count(a), a); g = g.replace(a, b)
rep('#include "hop2_meet.h"', '#include "hop3_meet.h"\nstatic double SHARE=0,TM=7,KICK=0,PART=.29;static int merged=0;')
rep('P("rest",REST)', 'P("rest",REST)P("share",SHARE)P("tm",TM)P("help",HELP)P("kick",KICK)P("part",PART)P("own",OWN)')
rep('double z=0,zf=0,L=BAL', 'double z=0,zk[NK]={0},L=BAL')
rep('double fk=q->f*q->k,e=A0*xEr(&X,zf+.5*q->m*fk,q->r);zf+=q->m*fk;ee[i]=e*fk;', 'int kq=q->k;double fk=q->f*(kq>0),e=A0*xEr(&X,zk[kq]+.5*q->m*fk,q->r);zk[kq]+=q->m*fk;ee[i]=e*fk;')
rep('aw[i]=q->f*q->k;', 'aw[i]=q->f*(q->k==1);')
rep('double k=0,g=0,z=0;for(int i=0;i<N;i++){double r=ar[i];k+=', 'double k=0,g=0,z=0,U2=0;if(NM_>1){static double y2[NM],C2[NM],w2[NM];for(int i=0;i<N;i++)w2[i]=af[i]*(ak[i]==2);xdepth(&X,N,ar,am,w2,C2,y2);U2=xfield(&X,N,ar,C2);}for(int i=0;i<N;i++){double r=ar[i];k+=')
rep('o[2]=xfield(&X,N,ar,aC);', 'o[2]=xfield(&X,N,ar,aC)+U2;')
rep('if(test==6){', 'if(test==6){if(SHARE>0){NM_=2;for(int i=0;i<N;i++)if(s[i].k==1&&xrnd(&X)<SHARE)s[i].k=2;}')
KICK = """    if((SHARE>0||KICK>0)&&!merged&&t+dt>=TM){merged=1;static double K0[NM],K1[NM],K2[NM];double e=0,z=0,M=0,U0=0,U1=0,lost=0,k0=0,k1=0;xout();
      if(KICK>0){for(int i=0;i<N;i++){double r=ar[i],q=am[i];if(r<RL&&af[i]>0){e+=.5*q*(av_[i]*av_[i]+aL[i]*aL[i]/(r*r+EPS*EPS))-G*q*(z+.5*q)*(M_PI/2-atan(r/EPS))/EPS-G*q*MB*wn/(r+AH);M+=q;}z+=q;K0[i]=af[i]*(ak[i]>0);}xdepth(&X,N,ar,am,K0,K1,K2);U0=xfield(&X,N,ar,K1);e+=U0;}
      if(SHARE>0){NM_=2;for(int i=0;i<N;i++)if(s[i].k==1&&xrnd(&X)<SHARE)s[i].k=2;}
      if(KICK>0){for(int g=1;g<=NM_;g++){for(int i=0;i<N;i++)K0[i]=s[i].f*(s[i].k==g);xdepth(&X,N,ar,am,K0,K1,K2);U1+=xfield(&X,N,ar,K1);}lost=U0-U1;double dE=KICK*(lost+PART*fabs(e)),sg=sqrt(2*dE/3/M);
        for(int i=0;i<N;i++){S*q=s+i;if(q->r>=RL||q->f<=0)continue;double R2=sqrt(q->r*q->r+EPS*EPS),u=q->L/R2,a=sg*gau(),b=sg*gau(),c=sg*gau();k0+=.5*q->m*(q->v*q->v+u*u);q->v+=a;u=sqrt((u+b)*(u+b)+c*c);q->L=u*R2;k1+=.5*q->m*(q->v*q->v+u*u);}
        if(TR)printf("KICK binding %.4e field %.4e lost %.4e asked %.4e given %.4e spread %.2f km/s\\n",e,U0,lost,dE,k1-k0,sg/KMS);}
      accel(an,wn);}
"""
rep('    meetall(dt);accel(an,wn);', KICK + '    meetall(dt);accel(an,wn);')
rep('double lsR=0,lsH=0,', 'double mnR=0,mnH=0,mnC=0;static char bm[4000];int bk=0;double lsR=0,lsH=0,')
rep('nb+=1;}', '{double a[3]={0,0,0};for(int i=0;i<N&&s[i].r<RL;i++)if(s[i].f>0)a[(int)s[i].k]+=s[i].m;bk+=snprintf(bm+bk,sizeof(bm)-bk,"%s%.3f",bk?",":"",fmin(a[1],a[2])/fmax(a[0]+a[1]+a[2],1e-9));}nb+=1;}')
rep('lsR+=a/MB;', '{double c[3][3]={{0}};for(int i=0;i<N&&s[i].r<RL;i++)if(s[i].f>0&&s[i].k>0){int k=s[i].k;c[0][k]+=s[i].m;if(s[i].r<RL/2)c[1][k]+=s[i].m;if(s[i].r<RL/10)c[2][k]+=s[i].m;}mnR+=fmin(c[0][1],c[0][2])/MB;mnH+=fmin(c[1][1],c[1][2])/MB;mnC+=fmin(c[2][1],c[2][2])/MB;}lsR+=a/MB;')
rep('joins=%ld lm=', 'joins=%ld minor=%.4f minorh=%.4f minorc=%.4f mhist=%s lm='); rep('nrest,HX.joins);', 'nrest,HX.joins,mnR/ns,mnH/ns,mnC/ns,bm);')
open(E + '/hop3_gal.c', 'w').write(g)
subprocess.check_call(['/usr/bin/clang', '-O3', '-mcpu=native', '-ffast-math', '-w', '-I', S, '-I', H, '-o', E + '/' + (sys.argv[1] if len(sys.argv) > 1 else 'gal'), E + '/hop3_gal.c', '-lm'])
