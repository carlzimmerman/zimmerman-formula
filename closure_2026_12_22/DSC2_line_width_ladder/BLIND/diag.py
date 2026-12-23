# internal checks: does the miss at given mass hang on tilt, distance, neighbours, type, gas share, line quality; calibrators through the same pipe
from model import *
from attack import early, r50kpc
r=Run('logmean'); r.go(mocks=False); x=r.x
def split(lab,v,edges,mass=((9,10),(10,10.75),(10.75,11.75))):
    print(lab)
    for lo,hi in zip(edges[:-1],edges[1:]):
        s=f"   {lo:8.2f} to {hi:8.2f}: "
        for a,b in mass:
            m=(v>=lo)&(v<hi)&(r.lmb>=a)&(r.lmb<b)
            if m.sum()<12: s+=f" [{a}-{b}] n {m.sum():4d}        -       "; continue
            yy=[(r.lv-r.F[k])[m] for k in (('law','canonical'),('lensing',None),('count',None))]; e=1.2533*1.4826*np.median(np.abs(yy[0]-np.median(yy[0])))/np.sqrt(m.sum())
            s+=f" [{a}-{b}] n {m.sum():4d} law {np.median(yy[0]):+.3f}+-{e:.3f} len {np.median(yy[1]):+.3f} cnt {np.median(yy[2]):+.3f}"
        print(s)
split('tilt',x.inc.values,[45,52,59,66,73,80.1]); split('distance',x.Dist.values,[15,40,70,100,130,160,260]); split('gas over stars (log MHI-M*)',r.lmhi-r.lms,[-2.5,-1,-.7,-.4,-.1,.3,2])
split('neighbours in 3.5 arcmin',(x.nbB+x.nbB2).values,[0,1,2,20]); split('g-i',x['g-i'].fillna(-9).values,[-1,.5,.7,.9,1.1,1.3,3]); split('ring over half-light radius',r.r/r50kpc(x),[0,3,4,5,7,30])
split('line quality',x.lq.values,[12,15,20,30,1000]); split('sersic',x.S_sersic.values,[0,1,1.5,2.5,8]); split('early',early(x).astype(float),[0,.5,1.5]); split('width error share',x.e_W50.values/x.W50.values,[0,.02,.04,.08,.2])
split('extinction E(B-V)',x.S_ebv.values,[0,.03,.05,.08,1])
print('own scatter by bin',np.round([1.4826*np.median(np.abs(r.S[('law','canonical')]['res'][i])) for i in r.idx],3))
print('median speed by bin',np.round(10**r.med(r.lv)), 'width/2sin i',np.round(150*10**r.med(r.xw)),'share outside 60-230:',np.round([np.mean((10**r.lv[i]<60)|(10**r.lv[i]>230)) for i in r.idx],2))
print('median distance',np.round([np.median(x.Dist.values[i]) for i in r.idx]),'log(1+z)',np.round([np.median(np.log10(1+x.Vhel.values[i]/299792.458)) for i in r.idx],4))
# calibrators
d=ALL.copy(); d['cal']=~d.cal
for lab,o in (('calibrators, sample cuts',{}),('calibrators, loose cuts',dict(lq=0,Dmin=0,imin=40,ditilt=90))):
    q=Run('logmean',{**o,'mlo':7.5},data=d) if False else None
    m=~d.cal&(d.sga>=0)&d.lMs1.notna()&(d.i1>40)
    if not o: m&=(d.HI==1)&(d.lq>=12)&(d.i1>=45)&(d.i1<=80)&((d.i1-d.i2).abs()<=8)
    c=d[m]; lms=c.lMs1.values+2*np.log10(c.Dist.values); lh=c.logMHI.values; rr=1.1*.5*10**(0.506*lh-3.293); lv=np.log10(150)+PR['p0']+PR['p1']*(np.log10(c.W50.values/2/np.sin(np.radians(c.i1.values)))-np.log10(150))
    y=lv-logV('law',lms,lh,rr,9.36e-11,r.T); print(lab,'n',len(c),'median law miss, canonical',round(float(np.median(y)),3),'+-',round(1.25*float(np.std(y))/np.sqrt(len(c)),3),'log ordinary mass',round(float(np.median(np.log10(10**lms+1.33*10**lh))),2))
