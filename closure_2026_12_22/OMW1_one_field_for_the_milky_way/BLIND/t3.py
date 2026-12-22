import lib as L, time, math, json
from lib import *
np.set_printoptions(precision=3,suppress=True,linewidth=180)
ET=json.load(open(WK+'epstau.json')); E,T=ET['eps'],ET['tau']
base=Data(E,T); out={}
rng=np.random.default_rng(20261222)
def mock(f,s,e=0.):
    vp,lh,_=formB(f,s=s,e=e)
    V=vp[:17]+np.linalg.cholesky(base.C)@rng.standard_normal(17)
    d2=vp[17]+math.hypot(2.8,3)*rng.standard_normal(); z=rng.standard_normal(); d3=vp[18]+z*math.hypot(3.6 if z>0 else 3.4,3)
    q=lh.copy(); q[0]+=math.hypot(EH[0],T)*rng.standard_normal(); q[1:4]+=np.linalg.inv(base.L2)@rng.standard_normal(3); q[4]+=math.hypot(EH[4],T)*rng.standard_normal()
    z=rng.standard_normal(); q[5]+=z*math.hypot(H4m if z>0 else H4p,T); q[6]+=math.hypot(EH[6],T)*rng.standard_normal(); q[7]+=math.hypot(EH[7],T)*rng.standard_normal()
    D=Data(E,T,V=V,LHv=q,d23=(d2,d3),drop=('H5',)); return D
for f in ('alt','canonical'):
    B=[];C=[];LA=[]
    for i in range(300):
        D=mock(f,1+.105*rng.standard_normal()); x,c,ch,_=fitB(D,f); y,cy,ch2,_=fitBab(D,f)
        B.append((y[2],math.sqrt(cy[2,2])));LA.append((y[1],math.sqrt(cy[1,1])));C.append(ch)
    B=np.array(B);LA=np.array(LA);C=np.array(C); nb=B[:,0]/B[:,1]; nl=LA[:,0]/LA[:,1]
    r=dict(frac_b_gt2=float((abs(nb)>2).mean()),mean_b_over_err=float(nb.mean()),sd_nb=float(nb.std()),frac_l_gt2=float((abs(nl)>2).mean()),mean_l_over_err=float(nl.mean()),chi2_mean=float(C.mean()),chi2_p_below_05=float((chi2d.sf(C,27)<.05).mean()),chi2_frac_below_0027=float((chi2d.sf(C,27)<.0027).mean()))
    print('K3',f,r); out['K3_'+f]=r
    w=[]
    for i in range(150):
        D=mock(f,1+.105*rng.standard_normal(),e=.02)
        x,c,ch,_=fit(D,lambda x:formB(f,s=x[0],e=x[1]),[1.,.02],[.05,.005],PRI); w.append((x[1],math.sqrt(c[1,1])))
    w=np.array(w); print('K4',f,'planted .02, mean %.4f median %.4f sd %.4f mean err %.4f'%(w[:,0].mean(),np.median(w[:,0]),w[:,0].std(),np.median(w[:,1]))); out['K4_'+f]=dict(mean=float(w[:,0].mean()),median=float(np.median(w[:,0])),sd=float(w[:,0].std()))
for f in FT:
    b0=lane(base,f)
    q=LH.copy();
    for i in (0,1,2,3,5,7): q[i]+=.5*math.log(1.5)
    m1=lane(Data(E,T,LHv=q),f); m2=lane(base,f,a0=2.)
    mo=formB(f,s=b0['s']); D=Data(E,T,V=2*mo[0][:17]-V1,d23=(2*mo[0][17]-217.9,2*mo[0][18]-214.9)); m3=lane(D,f)
    print('M1',f,'dchi2 %.1f'%(m1['chi2']-b0['chi2']),'M2 %.1f'%(m2['chi2']-b0['chi2']),'M3 b %.4f -> %.4f (err %.4f)'%(b0['b'],m3['b'],b0['eb']))
    out['M_'+f]=dict(M1=m1['chi2']-b0['chi2'],M2=m2['chi2']-b0['chi2'],M3_b=(b0['b'],m3['b'],b0['eb']))
    # star mass held at its best value while A,b are fitted
    s=b0['s']; y,c,ch,_=fit(base,lambda x:formB(f,s=s,A=math.exp(x[0]),b=x[1]),[0.01,-.02],[.02,.02])
    print('s held at %.3f: b %+.4f+-%.4f (%.1f) lnA %+.4f+-%.4f (%.1f) chi2 %.1f'%(s,y[1],c[1,1]**.5,y[1]/c[1,1]**.5,y[0],c[0,0]**.5,y[0]/c[0,0]**.5,ch+((s-1)/.105)**2))
    out['sheld_'+f]=dict(b=y[1],eb=c[1,1]**.5,lnA=y[0],elnA=c[0,0]**.5,chi2=ch)
    y,c,ch,_=fit(base,lambda x:formB(f,s=1.,A=math.exp(x[0]),b=x[1]),[0.01,-.02],[.02,.02])
    print('s held at 1: b %+.4f+-%.4f (%.1f) lnA %+.4f+-%.4f (%.1f) chi2 %.1f'%(y[1],c[1,1]**.5,y[1]/c[1,1]**.5,y[0],c[0,0]**.5,y[0]/c[0,0]**.5,ch))
    out['s1_'+f]=dict(b=y[1],eb=c[1,1]**.5,lnA=y[0],elnA=c[0,0]**.5,chi2=ch)
    # zones
    for s in (b0['s'],1.):
        vp,lh,_=formB(f,s=s); d=np.concatenate([np.log(V1/vp[:17]),np.log(np.array([217.9,214.9])/vp[17:])])
        Cz=np.zeros((19,19)); Cz[:17,:17]=base.C/np.outer(V1,V1); Cz[17,17]=(4.104/217.9)**2; Cz[18,18]=(4.6/214.9)**2
        h=LH-lh; Ch=np.diag(EH**2+T**2); Ch[1:4,1:4]=C2*np.outer(EH[1:4],EH[1:4])+T**2; Ch[5,5]=(.5*(H4p+H4m))**2+T**2
        def gls(d,C): i=np.linalg.inv(C); w=i.sum(0)/i.sum(); return math.exp(w@d),math.sqrt(1/i.sum()),math.exp(d.mean())
        z={'8-20':gls(d,Cz),'30-60':gls(h[[0,1,2,4,5]],Ch[np.ix_([0,1,2,4,5],[0,1,2,4,5])]),'80-230':gls(h[[3,6,7]],Ch[np.ix_([3,6,7],[3,6,7])])}
        print('zones',f,'s=%.3f'%s,{k:'weighted %.3f+-%.3f plain mean %.3f'%v for k,v in z.items()}); out['zones_%s_s%.2f'%(f,s)]=z
json.dump(out,open(WK+'known.json','w'),indent=1)
