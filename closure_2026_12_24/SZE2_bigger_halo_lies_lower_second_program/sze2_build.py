"""SZE2: OWH8's law in HOP4's collision program (hop4a.c by way of CLB1's text, both read only). Every change is made here, on a text that must be found exactly once.
size=1: a halo of calm mass N has the energy -(2/3) alpha (G a0)^(1/2) N^(3/2). In a touch the bit that sets the more energy free by going over goes, if it sets any free; what is free becomes warmth, and warmth never pays (3'');
  a bit at rest in both halos goes to the one with the greater part of the calm charge at its place if that sets energy free (4''); a breaking has to pay for leaving the halo, from the motion of the two (D1 of OWH8). size=0: HOP4's program.
"freed" keeps the books of the energy of size too. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, subprocess, sys
H = os.path.dirname(os.path.abspath(__file__)); E = os.path.normpath(H + '/../../_external_data/sze2'); sys.path.insert(0, H + '/../CLB1_two_repairs_together')
import clb1_build
from clb1_build import halo, HAL
HEAD = r'''static long brk0=0;static int SIZE=0;static double FINE=1e-11,ALPHA=3,MN[3],sized=0;static long held=0,back=0,sat=0;
static double csz(double x){return x>0?2./3*ALPHA*sqrt(G*A0)*x*sqrt(x):0;}
static double cout_(int q){return (csz(MN[q])-csz(MN[q]-mc))/mc;}static double cin_(int q){return (csz(MN[q]+mc)-csz(MN[q]))/mc;}
static void goes(int s,int t,int g,double Y,double gain){MN[(int)k[s]]-=mc;MN[g]+=mc;freed-=mc*(gain+Y);warm+=mc*gain;paid+=mc*Y;k[s]=g;fl[s]=1;jl[nj]=s;jo_[nj]=t;jpay[nj++]=Y;joins++;}
static void leaf('''
BRK = r'''    int hs=0;if(SIZE&&w2>=WB2){double yi=k[i]==1?dep1[i]:dep2[i],yj=k[j]==1?dep1[j]:dep2[j],need=(ci?cout_(k[i])-yi:0)+(cj?cout_(k[j])-yj:0);
      if(.25*w2>=need){double le=need>0?need:0,q=1-sqrt(1-4*le/w2);vR[i]-=.5*q*dR;vz[i]-=.5*q*dz;vp[i]-=.5*q*dp;vR[j]+=.5*q*dR;vz[j]+=.5*q*dz;vp[j]+=.5*q*dp;sized+=mc*le;freed+=mc*((ci?cout_(k[i]):0)+(cj?cout_(k[j]):0)+(need<0?-need:0));nbrk++;if(ci){f[i]=0;MN[(int)k[i]]-=mc;}if(cj){f[j]=0;MN[(int)k[j]]-=mc;}continue;}
      held++;hs=1;}
    if(!hs&&w2>=WB2){if(BXX<1'''
JON = r'''cross++;if(SIZE){u[i]+=.5*E;u[j]+=.5*E;if(NOGO)continue;double Yi=k[i]==1?dep2[i]-dep1[i]:dep1[i]-dep2[i],Yj=k[j]==1?dep2[j]-dep1[j]:dep1[j]-dep2[j],a_=cin_(k[j])-cout_(k[i]),b_=cin_(k[i])-cout_(k[j]),gi=fl[i]?-1e30:a_-Yi,gj=fl[j]?-1e30:b_-Yj,g_=gi>gj?gi:gj,l_=gi>gj?gj:gi;
      if(l_>-1e29&&l_<0&&.25*w2>=-l_)back++;if(g_>0){int s=gi>gj?i:j,t=s==i?j:i;u[s]+=.5*g_;u[t]+=.5*g_;goes(s,t,k[t],s==i?Yi:Yj,g_);}continue;}int S=-1;'''
RST = r'''#define SPO(p,a) ({double x_=vR[p],y_=vz[p],w_=vp[p];if(READ==1)y_-=Vk[a];else{double*w=sv[a];double n_=w[3]>0?w[3]:1;x_-=w[0]/n_;y_-=w[1]/n_;w_-=w[2]/n_;}x_*x_+y_*y_+w_*w_;})
  if(SIZE&&!ONE&&!NOGO){int c[3]={0};for(int s=lo;s<hi;s++){int p=kp[s].p;if(f[p])c[(int)k[p]]++;}int g=c[1]>=c[2]?1:2,l=3-g;if(c[l]>0&&c[g]>c[l])for(int s=lo;s<hi;s++){int p=kp[s].p;if(f[p]&&!fl[p]&&k[p]==l&&SPD(p,l)<REST2&&SPO(p,g)<REST2){double Y=g==1?dep1[p]-dep2[p]:dep2[p]-dep1[p],z_=cin_(g)-cout_(l)-Y;if(z_>0){u[p]+=z_;goes(p,-1,g,Y,z_);rested++;}}}}
  if(!ONE&&!NOGO&&!SIZE){int c[3]'''
# known answer: 40 bits in one place, 30 of halo 1 (deep) and 10 of halo 2; all calm; boxv: speed of every bit of halo 2 against halo 1's, the bits of a halo at rest in it
BOX = r'''  if(test==12){Zk[1]=Zk[2]=0;Vk[1]=0;Vk[2]=boxv*KMS;nj=0;SIZE=1;MN[1]=3e11;MN[2]=1e11;double c1=cout_(1),c2=cout_(2),yd=boxy*(c1-c2),e0=0,e1=0,w0=0,w1=0;long go=0,wrong=0;double s0=csz(MN[1])+csz(MN[2]);dtm=1e-12;
    for(int s=0;s<40;s++){kp[s].p=s;f[s]=1;fl[s]=0;k[s]=s<30?1:2;u[s]=0;dep1[s]=yd;dep2[s]=0;vR[s]=vp[s]=0;vz[s]=k[s]==2?Vk[2]:0;e0+=.5*mc*vz[s]*vz[s];}
    leaf(0,40,0,1,0,1);for(int s=0;s<40;s++){e1+=.5*mc*(vR[s]*vR[s]+vz[s]*vz[s]+vp[s]*vp[s]);w1+=mc*u[s];if(s>=30&&k[s]==1)go++;if(s<30&&k[s]!=1)wrong++;}double s1=csz(MN[1])+csz(MN[2]);
    printf("BOX3 at %.0f km/s, line %.1f, push takes %.2f of the gain: %ld of 10 go to the greater halo, %ld of 30 the other way; warmth over (energy of size set free less energy of the push) %.9f; books %.3e of it\n",boxv,sqrt(REST2)/KMS,boxy,go,wrong,go+wrong?w1/((s1-s0)-paid):1,(e1-e0+warm+freed+paid)/fmax(fmax(w1,e0),1e-99));return 0;}
  if(test==13){ /* the price of a breaking: pairs of one halo at boxv km/s */
    int m=400;long tb=0;double w=boxv*KMS;SIZE=1;MN[1]=boxn;MN[2]=0;Vk[1]=Vk[2]=0;dtm=1e-4;double Vv=M_PI*1.;double pr=.5*m*(m-1.)*KR*mc*dtm/Vv;while(pr>1){dtm*=.5;pr*=.5;}double d=0;for(int rep=0;rep<4000;rep++){MN[1]=boxn;freed=warm=sized=0;double e0=0,e1=0;for(int s=0;s<m;s++){kp[s].p=s;k[s]=1;f[s]=1;fl[s]=0;u[s]=0;dep1[s]=boxy*KMS*KMS;dep2[s]=0;vz[s]=vp[s]=0;vR[s]=s%2?w:0;e0+=.5*mc*vR[s]*vR[s];}long b0=nbrk;leaf(0,m,0,1,0,1);for(int s=0;s<m;s++)e1+=.5*mc*(vR[s]*vR[s]+vz[s]*vz[s]+vp[s]*vp[s]);double nb=0;for(int s=0;s<m;s++)if(!f[s])nb++;d+=fabs(e1-e0+warm+freed-nb*mc*boxy*KMS*KMS);tb+=nbrk-b0;}
    double need=2*(cout_(1)-boxy*KMS*KMS);printf("BOX4 at %.0f km/s, two can pay from %.1f km/s on: %ld broke, %ld held; books off by %.2e of the motion\n",boxv,need>0?2*sqrt(need)/KMS:0,tb,held,d/4000/(.5*mc*m/2*w*w));return 0;}
'''
# D6: when many bits go over at once the depths they were priced with are stale. The meetings of a step are then drawn in shorter pieces, the push solved anew after each, so that no piece carries more than about CAPJ of the calm bits
SUB = r'''static double CAPJ=1e-3;static long pieces=0;
static void meet(double dt){if(!SIZE||CAPJ<=0){meet1(dt);return;}static double s=0;int calm=0,c=0,many=0;for(int p=0;p<N;p++)calm+=k[p]&&f[p];double cap=CAPJ*calm,left=dt;if(s<=0||s>dt)s=dt;
  while(left>1e-9*dt){double h=s<left?s:left;meet1(h);pieces++;c++;left-=h;many+=nj;if(nj>cap)s*=fmax(.1,.7*cap/nj);else if(nj<.5*cap)s=fmin(2*s,dt);if(left>1e-9*dt&&nj>0)depth();}
  if(many>0)force();}
'''
PATCH = [('static void leaf(', HEAD), ('    if(w2>=WB2){if(BXX<1', BRK), ('cross++;int S=-1;', JON), ('  if(!ONE&&!NOGO){int c[3]', RST), ('P("brest",brest)', 'P("brest",brest)P("size",SIZE)P("alpha",ALPHA)P("boxv",boxv)P("boxy",boxy)P("boxn",boxn)'), ('double brest=0,', 'double boxv=0,boxy=0,boxn=1e12,brest=0,'),
 ('  if(test==9||test==10){', BOX + '  if(test==9||test==10){'), ('dtm=dt;nj=0;tree(', 'dtm=dt;nj=0;if(SIZE){MN[1]=MN[2]=0;for(int p=0;p<N;p++)if(k[p]&&f[p])MN[(int)k[p]]+=mc;}tree('),
 ('if(nj>NJ*m){deposit();pushes(2);', 'if(SIZE?nj>0:nj>NJ*m){deposit();if(SIZE){UK[1]=push(Y[1],rh[1],12,FINE);UK[2]=push(Y[2],rh[2],12,FINE);}else pushes(2);'), ('u[p]-=e;warm-=mc*e;paid+=mc*e;', 'if(SIZE&&t>=0){u[p]-=.5*e;u[t]-=.5*e;}else u[p]-=e;warm-=mc*e;paid+=mc*e;'), ('if(u[p]<0&&t>=0){u[t]+=u[p];', 'if(!SIZE&&u[p]<0&&t>=0){u[t]+=u[p];'),
 ('static void meet(double dt){int m=0;', 'static double heatpays=0,rest_=0;static void meet1(double dt){double U0=UK[1]+UK[2],P0=paid;int m=0;'),
 ('  for(int s=0;s<nj;s++)fl[jl[s]]=0;}', '  if(SIZE&&nj>0&&nbrk==brk0){double r=UK[1]+UK[2]-U0-(paid-P0);rest_+=r;if(r>0)heatpays+=r;warm-=r;for(int s=0;s<nj;s++)u[jl[s]]-=r/nj/mc;}brk0=nbrk;\n  for(int s=0;s<nj;s++)fl[jl[s]]=0;}'), ('/* ---- */\nstatic double hern(', SUB + '/* ---- */\nstatic double hern('), ('P("brest",brest)P("size",SIZE)', 'P("brest",brest)P("capj",CAPJ)P("fine",FINE)P("size",SIZE)'),
 ('printf("CLAUSE spared=%ld', 'printf("PIECES %ld heatpays=%.4e rest=%.4e of binding %.4e\\n",pieces,heatpays,rest_,fabs(UG+kin()+UK[1]+UK[2]));printf("SIZE alpha=%.2f held=%ld back=%ld sized=%.3e at the end %.3e and %.3e calm\\n",ALPHA,held,back,sized,MN[1],MN[2]);printf("CLAUSE spared=%ld')]
# D9: a bit that would go over at a loss is put back. After the push is solved with a whole piece gone over, each bit's gain is its gain of size less the mean of the push's depths before and after; those below zero go back, the push is solved again, until none loses.
# What bits still lose, and what closing the books takes from warmth, is added up and printed as heatpays. The piece is measured by the bits drawn, not by those that stay over
BACK = r'''drawn=nj;if(SIZE&&nj>0&&UNDO)for(int it=0;it<12;it++){deposit();UK[1]=push(Y[1],rh[1],12,FINE);UK[2]=push(Y[2],rh[2],12,FINE);int w=0;for(int s=0;s<nj;s++){int p=jl[s],t=jo_[s],g=(int)k[p],l=3-g;double y=g==1?at(Y[1],p)-at(Y[2],p):at(Y[2],p)-at(Y[1],p);
      if(jg_[s]-.5*(y-jpay[s])<0){double b=cout_(g)-cin_(l),du=jpay[s]-b;MN[g]-=mc;MN[l]+=mc;freed+=mc*b;paid-=mc*jpay[s];warm+=mc*du;if(t>=0){u[p]+=.5*du;u[t]+=.5*du;}else{u[p]+=du;rested--;}k[p]=l;fl[p]=0;undone++;joins--;}
      else{jl[w]=p;jo_[w]=t;jg_[w]=jg_[s];jpay[w++]=jpay[s];}}if(w==nj)break;nj=w;if(!nj){deposit();UK[1]=push(Y[1],rh[1],12,FINE);UK[2]=push(Y[2],rh[2],12,FINE);break;}}
  '''
PATCH += [('static void goes(int s,int t,int g,double Y,double gain){', 'static double*jg_=0,LOSS=0,WON=0;static long nlose=0,undone=0;static int UNDO=1,drawn=0;\nstatic void goes(int s,int t,int g,double Y,double gain){if(!jg_)jg_=malloc(((size_t)N+1048576)*8);jg_[nj]=gain;'),
 ('if(SIZE?nj>0:nj>NJ*m){deposit();if(SIZE){', BACK + 'if(SIZE?nj>0:nj>NJ*m){deposit();if(SIZE){'), ('e=.5*(g-jpay[s]);if(SIZE&&t>=0)', 'e=.5*(g-jpay[s]);if(SIZE){double q_=jg_[s]-e;if(q_<0){LOSS-=mc*q_;nlose++;}else WON+=mc*q_;}if(SIZE&&t>=0)'),
 ('if(nj>cap)s*=fmax(.1,.7*cap/nj);else if(nj<.5*cap)', 'if(drawn>cap)s*=fmax(.1,.7*cap/drawn);else if(drawn<.5*cap)'), ('P("capj",CAPJ)', 'P("capj",CAPJ)P("undo",UNDO)'), ('CAPJ=1e-3', 'CAPJ=4e-3'),
 ('of binding %.4e\\n",pieces,heatpays,rest_,', 'of binding %.4e putback=%ld won=%.4e lost=%.4e in %ld\\n",pieces,heatpays+LOSS,rest_,'), ('fabs(UG+kin()+UK[1]+UK[2]));printf("SIZE', 'fabs(UG+kin()+UK[1]+UK[2]),undone,WON,LOSS,nlose);printf("SIZE')]
# D11: two switches, both off by default (off: every digit as before). book=1: a bit that leaves the grid takes its energy with it, and the books say so. foll=1: the fine cells along the line follow the two bodies of stars; new cells are made
# whenever one of them has moved ten cells from where they were made for. What new cells change in the energy is not booked: it counts as stray
FOLL = r"""static int FOLL=0,BOOK=0,NZF=341;static double gone=0,cb[3],pc[3],jump=0,jumpa=0,wfine=0,wleast=1e9;static long regrids=0;static double*YB=0,*zo=0;
static void body(void){for(int q=1;q<3;q++){double c=cb[q],w=.3*RR[q];for(int it=0;it<12;it++){double s=0;long m=0;for(int p=0;p<N;p++)if(!k[p]&&home[p]==q){double d=z[p]-c;if(R[p]*R[p]+d*d<w*w){s+=z[p];m++;}}if(m<50)break;c=s/m;if(it>3)w=fmax(.8*w,6*hf);}cb[q]=c;}}
static double cells(double w,double L,double*out,int m){double x=-L,S_=0;int j=1;if(out)out[0]=-L;while(x<L){double a=fmin(fabs(x-pc[1]),fabs(x-pc[2])),s=hf+.12*fmax(0,a-w),dx=fmin(.05*s+1e-12,L-x),am=fmin(fabs(x+.5*dx-pc[1]),fabs(x+.5*dx-pc[2])),dI=dx/(hf+.12*fmax(0,am-w));if(out)while(j<m-1&&S_+dI>=j*out[m]){out[j]=x+dx*(j*out[m]-S_)/dI;j++;}S_+=dI;x+=dx;}if(out)while(j<m)out[j++]=L;return S_;}
static void newz(void){double L=zn[nz-1],a=0,b=L;/* the widest fine stretch that fits the cells there are */for(int i=0;i<40;i++){double w=.5*(a+b);if(cells(w,L,0,0)<=nz-1)a=w;else b=w;}if(a<30*hf){printf("TOO FEW CELLS %g\n",a/hf);exit(5);}wfine=a/hf;if(wfine<wleast)wleast=wfine;
  static double*o=0;if(!o)o=malloc((nz+2)*8);o[nz]=cells(a,L,0,0)/(nz-1);cells(a,L,o,nz);o[0]=-L;o[nz-1]=L;memcpy(zn,o,nz*8);z0=zn[0];for(int k_=0,i=0;k_<nz_;k_++){while(i<nz-2&&z0+k_*hf>=zn[i+1])i++;tz[k_]=i;}}
static void follow(void){body();if(fabs(cb[1]-pc[1])<10*hf&&fabs(cb[2]-pc[2])<10*hf)return;double u0=UG+UK[1]+UK[2];if(!zo){zo=malloc(nz*8);YB=malloc(n*8);}memcpy(zo,zn,nz*8);pc[1]=cb[1];pc[2]=cb[2];newz();
  for(int q=1;q<3;q++){memcpy(YB,Y[q],n*8);int o=0;for(int j=0;j<nz;j++){while(o<nz-2&&zn[j]>=zo[o+1])o++;double b=(zn[j]-zo[o])/(zo[o+1]-zo[o]);for(int i=0;i<nr;i++)Y[q][j*nr+i]=bnd(i,j)?0:(1-b)*YB[o*nr+i]+b*YB[(o+1)*nr+i];}}
  memset(PH,0,n*8);field(PH,0,GB,1);fac(GB);locate();deposit();gravity();pushes(80);force();depth();{double d=UG+UK[1]+UK[2]-u0;jump+=d;jumpa+=fabs(d);regrids++;}}
"""
PATCH += [('/* ---- meetings */', FOLL + '/* ---- meetings */'), ('home[p]=-1;lostm+=k[p]?mc:ms;', 'if(BOOK){double m_=k[p]?mc:ms;gone+=m_*(.5*(vR[p]*vR[p]+vz[p]*vz[p]+vp[p]*vp[p])+at(PH,p)+(k[p]&&f[p]?at(Y[ONE?1:k[p]],p):0));}home[p]=-1;lostm+=k[p]?mc:ms;'),
 ('P("box",BOX)', 'P("box",BOX)P("foll",FOLL)P("book",BOOK)P("nzf",NZF)'), ('  while(t<T){double cl=now();', '  while(t<T){if(FOLL&&t>0)follow();double cl=now();'), ('double E=kin()+UG+UK[1]+UK[2]+warm+freed-Ein;', 'double E=kin()+UG+UK[1]+UK[2]+warm+freed+gone-Ein;'),
 ('printf("SIZE alpha=%.2f held', 'printf("FOLLOW %d book %d regrids=%ld jump=%.4e all=%.4e gone=%.4e bodies %.1f %.1f fine %.0f least %.0f\\n",FOLL,BOOK,regrids,jump,jumpa,gone,cb[1],cb[2],wfine,wleast);printf("SIZE alpha=%.2f held'),
 ('fmax(far*1.02,BOX*RL),gr);\n', 'fmax(far*1.02,BOX*RL),gr);if(FOLL&&M2>0){double L_=zn[nz-1];nz=NZF;n=nr*nz;zn[nz-1]=L_;cb[1]=pc[1]=z1;cb[2]=pc[2]=z2;newz();}else FOLL=0;\n')]
def text():
    s = clb1_build.text()
    for a, b in PATCH: assert s.count(a) == 1, (s.count(a), a); s = s.replace(a, b)
    return s
if __name__ == '__main__':
    os.makedirs(E, exist_ok=True); open(E + '/sze2.c', 'w').write(text())
    subprocess.check_call(['/usr/bin/clang', '-O3', '-mcpu=native', '-ffast-math', '-w', '-DACCELERATE_NEW_LAPACK', '-o', E + '/sze2.new', E + '/sze2.c', '-framework', 'Accelerate', '-lm']); os.replace(E + '/sze2.new', E + '/sze2'); print('built')
