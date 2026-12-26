"""TRN1B: makes my changed copy of fds1.c (flat_b.c) and builds it with the round start program.
Changes: touches keep L to rounding; the halo's spin is given shell by shell, j = dJ/dM with J = sqrt2 lam M V R; own discs; b, speed and spin are read at the last ring."""
import os, re, subprocess
H = os.path.dirname(os.path.abspath(__file__)); S = os.path.join(H, '../../closure_2026_12_24/FDS1_flat_disc_run_forward'); s = open(S+'/fds1.c').read(); n = 0
def sub(a, b, k=1):
    global s, n
    assert s.count(a) == k, (a, s.count(a)); s = s.replace(a, b); n += 1
# touches: the turning part is shared so that R v_phi is kept
sub("double dR=vR[i]-vR[j],dz=vz[i]-vz[j],dp=vp[i]-vp[j],w2=", "double Rm=2*R[i]*R[j]/(R[i]+R[j]),dR=vR[i]-vR[j],dz=vz[i]-vz[j],dp=Rm*(vp[i]/R[i]-vp[j]/R[j]),w2=")
sub("vp[i]-=h*dp;vR[j]+=h*dR;vz[j]+=h*dz;vp[j]+=h*dp;", "vp[i]-=h*dp*Rm/R[i];vR[j]+=h*dR;vz[j]+=h*dz;vp[j]+=h*dp*Rm/R[j];")
# spin by shells
sub("int main(int c,char**v){", """static double LAM=0,AGR=1,MH0,RLST=30;static float*jj;static double Jof(double M){double z=M<MH0?log(MH0/M)/AGR:0,H=H0*sqrt(OM*pow(1+z,3)+OL),R_=cbrt(G*M/(100*H*H)),V=sqrt(G*M/R_);return sqrt(2)*LAM*M*V*R_;}static double jof(double M){double h=.01*M;return (Jof(M+h)-Jof(M-h))/(2*h);}
int main(int c,char**v){""")
sub('W("shells",sh)', 'P("lam",LAM)P("agr",AGR)P("rl",RLST)W("shells",sh)')
sub("AL(R);AL(z);", "AL(jj);AL(R);AL(z);")
sub("static double S[7][70000];", "static double S[8][70000];MH0=rat*MB*(1+FC)/FC;")
sub('while(fscanf(g,"%lf %lf %lf %lf %lf %lf %lf",S[0]+m,S[1]+m,S[2]+m,S[3]+m,S[4]+m,S[5]+m,S[6]+m)==7)', 'while(fscanf(g,"%lf %lf %lf %lf %lf %lf %lf %lf",S[0]+m,S[1]+m,S[2]+m,S[3]+m,S[4]+m,S[5]+m,S[6]+m,S[7]+m)==8)')
sub("vp[N]=vt*sin(q);if(spin>0&&rn()<spin)vp[N]=fabs(vp[N]);/* this share of the bits goes round the same way */", "vp[N]=vt*sin(q);jj[N]=LAM>0?jof(S[7][i]*(1+FC)/FC):0;if(S[6][i]>0)vp[N]+=1.5*jj[N]*s/r;")
sub("if(spin>0&&rn()<spin)sq=fabs(sq);", "")
sub("vp[p]+=vt*sq;", "vp[p]+=vt*sq+1.5*jj[p]*s/r;")
# sideways pushes of many lengths (bell-shaped, same mean square) in place of one length for all
sub("vm=vt*cos(q);R[N]=", "vk_=vt*gau()*M_SQRT1_2,vm=vt*gau()*M_SQRT1_2;if(same){vm=vt*cos(q);vk_=vt*sin(q);}R[N]=")
sub("vp[N]=vt*sin(q);jj[N]", "vp[N]=vk_;jj[N]")
sub("vm_=vt*cos(q);double sq=sin(q);", "vm_=same?vt*cos(q):vt*gau()*M_SQRT1_2;double sq=same?sin(q):gau()*M_SQRT1_2;")
sub("ref=0,outer=0,spin=0;", "ref=0,outer=0,spin=0,same=0;")
sub('P("lam",LAM)', 'P("lam",LAM)P("same",same)')
# reading at the last ring
sub("double sz[2]={0},", "static double qL[8],qm[8],qv[8],qg[8],qh[8],xs[8]={.25,.5,.75,1,1.5,2,3,4};double lamsum=0,jr=0;double sz[2]={0},")
sub("nh++;", """nh++;for(int k=0;k<8;k++){double Q=xs[k]*RLST,d=fmax(.3,.06*Q),g=(val(PH,Q+d,0)-val(PH,Q-d,0))/(2*d),V=sqrt(fmax(g*Q,0));qv[k]+=V;for(int p=0;p<N;p++)if(in[p]&&st[p]&&f[p]&&fabs(R[p]-Q)<.15*Q){if(z[p]<.3*Q){qL[k]+=vp[p]/V;qm[k]++;}else if(z[p]<Q){qg[k]+=vp[p]/V;qh[k]++;}}}
        {static double hh[2001];memset(hh,0,sizeof hh);static double hl[2001];memset(hl,0,sizeof hl);for(int p=0;p<N;p++){double r=sqrt(R[p]*R[p]+z[p]*z[p]);int k=r;if(k<2000){hh[k+1]+=mc;hl[k+1]+=mc*R[p]*vp[p];}}double M=0,L=0,M2=1,L2=0,R2=1;for(int k=1;k<=2000;k++){M+=hh[k];L+=hl[k];if(M*(1+FC)/FC/(4*M_PI/3*k*k*(double)k)>200*3*H0*H0/(8*M_PI*G)){M2=M;L2=L;R2=k;}}lamsum+=L2/(M2*sqrt(2*G*M2*(1+FC)/FC*R2));jr=R2;}""")
sub('printf(" hist=");', """printf(" LAST lam=%.3f measured=%.4f R200=%.0f RL=%.1f b=",LAM,lamsum/nh,jr,RLST);for(int k=0;k<8;k++)printf("%s%.4f",k?",":"",qL[k]/fmax(qm[k],1));printf(" bhigh=");for(int k=0;k<8;k++)printf("%s%.4f",k?",":"",qg[k]/fmax(qh[k],1));printf(" V=");for(int k=0;k<8;k++)printf("%s%.2f",k?",":"",qv[k]/nh/KMS);printf(" bits=");for(int k=0;k<8;k++)printf("%s%.0f",k?",":"",qm[k]/nh);{double L=0;for(int p=0;p<N;p++)L+=mc*R[p]*vp[p];printf(" Lz=%.4e",L);}printf(" hist=");""")
sub("PR[11]=8.122;PR[12]=20;PR[13]=50;", "PR[11]=RLST*.5;PR[12]=RLST;PR[13]=2*RLST;for(int k=0;k<11;k++)PR[k]=RLST*(.3+.1*k);")
open(H+'/flat_b.c', 'w').write(s)
r = open(S+'/inputs/round_galaxy.c').read(); a = 'fprintf(g,"%.9g %.9g %.9g %.9g %g %.9g %d\\n",s[i].r,s[i].v,s[i].L,s[i].m,s[i].f,s[i].u,s[i].st)'; assert r.count(a) == 1
r = r.replace(a, 'fprintf(g,"%.9g %.9g %.9g %.9g %g %.9g %d %.9g\\n",s[i].r,s[i].v,s[i].L,s[i].m,s[i].f,s[i].u,s[i].st,M00[s[i].id])').replace("Mc[i]=M*fc;s[i].r=", "M00[i]=M*fc;Mc[i]=M*fc;s[i].r=").replace("static double Mc[NM]", "static double M00[NM];static double Mc[NM]")
assert r.count('M00') == 3; open(H+'/start_b.c', 'w').write(r)
cc = ['clang', '-O3', '-ffast-math', '-mcpu=native', '-w']; subprocess.check_call(cc+['-I', S+'/inputs', '-o', H+'/start_b', H+'/start_b.c', '-lm']); subprocess.check_call(cc+['-DACCELERATE_NEW_LAPACK', '-o', H+'/flat_b', H+'/flat_b.c', '-framework', 'Accelerate', '-lm']); print('changed', n, 'places; built')
