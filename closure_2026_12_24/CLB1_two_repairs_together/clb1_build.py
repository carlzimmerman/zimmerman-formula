"""CLB1: HOP4's collision program (hop4a.c, read only) with rule 6': settled charge does not break. Every change is made here, on a text that must be found exactly once.
brest: line for breaking in units of the flat speed (0 = clause off); bx=0: charge of two halos never breaks each other; test=9, 10: the boxes of known answer 2 and of addendum A. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import hashlib, os, subprocess
H = os.path.dirname(os.path.abspath(__file__)); E = os.path.normpath(H + '/../../_external_data/clb1'); SRC = H + '/../HOP4_two_halos_collide/hop4a.c'; HAL = os.path.normpath(H + '/../../_external_data/hop4')
SHA = '471fee12c1e9dd0397b580b25eca306831cbf2798567f3536bc61f4da4239b61'
def halo(foot, m, hist):
    f = '%s/halo_%s_%s_%d.txt' % (HAL, foot, m, hist); assert os.path.exists(f), f; return f
BOX9 = r'''  if(test==9||test==10){ /* known answer 2: one leaf, half at rest in its halo, half moving at 1000 km/s across; calm; all of mark 1, or (10) the moving half of mark 2 */
    int m=400;long bs=0,bm=0,ex=0;double w=1000*KMS;dtm=1e-4;double Vv=M_PI*1.;Vk[1]=Vk[2]=0;double pr=.5*m*(m-1.)*KR*mc*dtm/Vv;while(pr>40){dtm*=.5;pr*=.5;}while(pr<20){dtm*=2;pr*=2;}
    for(int rep=0;rep<20000;rep++){for(int s=0;s<m;s++){kp[s].p=s;k[s]=test==10&&s>=m/2?2:1;f[s]=1;fl[s]=0;u[s]=0;dep1[s]=dep2[s]=0;vz[s]=vp[s]=0;vR[s]=s<m/2?0:w;}leaf(0,m,0,1,0,1);for(int s=0;s<m;s++)if(!f[s]){if(s<m/2)bs++;else bm++;}}
    double hit=pr*((m/2.)*(m/2.))/(.5*m*(m-1.));hit=20000*(m/2.)*(1-pow(1-2./m,hit));/* a bit already broken is not counted twice */printf("BOX rest %ld moving %ld expected %.1f spared %ld\n",bs,bm,hit,spared);return 0;}
'''
PATCH = [
 ('static double REST2,', 'static double BR2=0,BXX=1;static long spared=0;static double t_now=0,f1st=-1;static double REST2,'),
 ('    if(w2>=WB2){nbrk++;', '    if(w2>=WB2){if(BXX<1&&!ONE&&k[i]!=k[j])continue;if(BR2>0&&!ONE){if(ci&&SPD(i,(int)k[i])<BR2){ci=0;spared++;}if(cj&&SPD(j,(int)k[j])<BR2){cj=0;spared++;}if(!ci&&!cj)continue;}nbrk++;'),
 ('P("tr",tr)', 'P("tr",tr)P("brest",brest)P("bx",BXX)'),
 ('double M1=5e10,', 'double brest=0,M1=5e10,'),
 ('REST2=rest*rest*sqrt(G*MB*A0);', 'REST2=rest*rest*sqrt(G*MB*A0);BR2=brest*brest*sqrt(G*MB*A0);'),
 ('  if(test==1){', BOX9 + '  if(test==1){'),
 ('broken %ld its %.2f', 'broken %ld spared %ld its %.2f'), ('soft,nbrk,newtons/(2*t/dt)', 'soft,nbrk,spared,newtons/(2*t/dt)'),
 ('  if(tr>0)printf("seconds:', '  printf("CLAUSE spared=%ld broken=%ld brest=%.4f bx=%.0f\\n",spared,nbrk,brest,BXX);if(tr>0)printf("seconds:')]
def text():
    s = open(SRC).read(); got = hashlib.sha256(s.encode()).hexdigest(); assert got == SHA, 'hop4a.c is not the one this lane was built on: ' + got
    for a, b in PATCH: assert s.count(a) == 1, (s.count(a), a); s = s.replace(a, b)
    return s
if __name__ == '__main__':
    os.makedirs(E, exist_ok=True); open(E + '/clb1.c', 'w').write(text())
    subprocess.check_call(['/usr/bin/clang', '-O3', '-mcpu=native', '-ffast-math', '-w', '-DACCELERATE_NEW_LAPACK', '-o', E + '/clb1.new', E + '/clb1.c', '-framework', 'Accelerate', '-lm']); os.replace(E + '/clb1.new', E + '/clb1'); print('built')
