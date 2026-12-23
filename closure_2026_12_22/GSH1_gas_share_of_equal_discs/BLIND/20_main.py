from core import *
n=load(); m=main_cut(n); pool=(~n.nb).values
S=mk(n,m,pool_ms=n.ms.values[pool],pool_mg=n.mg.values[pool]); print('n',m.sum())
sh=S.g*np.c_[np.full(m.sum(),.12**2),S.sg**2]; print('shift stars mean/std',sh[:,0].mean(),sh[:,0].std(),'gas',sh[:,1].mean(),sh[:,1].std())
R={}
for ft in A0:
    for mo in['law']+HAL:
        if mo!='law' and ft=='alt': 
            R[ft,mo]=R['canonical',mo]; continue
        b,sy=S.syst(mo,ft); ch=S.boot(mo,ft); e=np.sqrt(ch**2+sum(v*v for v in sy.values())); z=b/e
        R[ft,mo]=dict(beta=b,chance=ch,err=e,z=z,word=word(z),sy=sy)
        print(ft,mo,'beta %.4f chance %.4f err %.4f z %.2f %s'%(b,ch,e,z,word(z)),{k:round(v,4) for k,v in sy.items()},flush=True)
    print(ft,'uncorrected for mass errors',S.beta('law',ft,ems=0.),'no lean',S.beta('law',ft,uselean=0))
    b,mt,x,y,A,bb,r,sc=S.beta('law',ft,full=True)
    q=np.quantile(x,[0,1/3,2/3,1]); print(ft,'thirds in x',[round(v,2) for v in q],'miss median',[round(float(np.median(y[(x>=q[i])&(x<=q[i+1])])),4) for i in range(3)],'mean x',[round(float(x[(x>=q[i])&(x<=q[i+1])].mean()),3) for i in range(3)],'scatter',sc)
    print(ft,'by mass: median miss',[round(float(np.median(y[(mt>=a)&(mt<a+.5)])),3) for a in np.arange(9,11.5,.5)])
    print(ft,'beta by mass step',[ (round(a,2),round(float(huber(design(mt[(mt>=a)&(mt<a+.5)],x[(mt>=a)&(mt<a+.5)])[0],y[(mt>=a)&(mt<a+.5)])[0][-1]),4)) for a in np.arange(9,11.5,.5)])
import pickle; pickle.dump(R,open('main.pkl','wb'))
