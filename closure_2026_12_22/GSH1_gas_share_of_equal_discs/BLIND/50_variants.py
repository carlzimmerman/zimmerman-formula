from core import *
import sys
n=load(); n['sg']=np.hypot(n.mass_err,.05); base=main_cut(n)
def grade(S,P=None,nb=60,feet=A0):
    o={}
    for ft in feet:
        b,sy=S.syst('law',ft,P); ch=S.boot('law',ft,P,n=nb); e=np.sqrt(ch**2+sum(v*v for v in sy.values())); o[ft]=(b,ch,e,b/e,word(b/e))
    return o
def make(n,m,pool=None,ms='ms',mg='mg',w='W_50',**kw):
    a=n[ms].values;b=n[mg].values; p=((~n.nb).values if pool is None else pool); p=p&np.isfinite(a)&np.isfinite(b)
    return Sample(a[m],b[m],n.sg.values[m],n[w].values[m],n.s_inc.values[m],pool_ms=a[p],pool_mg=b[p],**kw)
def refit(wnew,wold,inc):
    s=2*np.sin(np.radians(inc)); X=np.log10(wnew/s)-L150; Y=P0+P1*(np.log10(wold/s)-L150)
    b,_,_,_=huber(np.c_[np.ones(len(X)),X],Y); return b
R={}
def rec(k,S,P=None):
    R[k]=grade(S,P); print('%-34s n %5d '%(k,len(S.ms))+' | '.join('%s %.4f +-%.4f(ch %.4f) z %.2f %s'%(f[:3],o[0],o[2],o[1],o[3],o[4]) for f,o in R[k].items()),flush=True)
if __name__=='__main__':
    al=np.ones(len(n),bool); nn=(~n.nb).values
    rec('main',make(n,base))
    m=main_cut(n,nb=True); rec('x1 neighbours kept',make(n,m,al))
    q=(n.distance>60).values; rec('x2 D>60',make(n,base&q,nn&q))
    q=(n.s_inc>=60).values; rec('x3 tilt 60-80',make(n,base&q,nn&q))
    n['msz']=n.s_lz+2*np.log10(n.distance)+np.log10(.5); mtz=np.log10(10**n.msz+10**n.mg); mz=nn&(mtz>9).values&(mtz<11.5).values
    rec('x4 z light',make(n,mz,ms='msz')); print('   z-r star mass: median',np.nanmedian(n.msz-n.ms),'sd',np.nanstd((n.msz-n.ms)[base]))
    rec('x5 ring 0.7',make(n,base),dict(ring=.7)); rec('x6 ring 1.4',make(n,base),dict(ring=1.4))
    b=refit(n.W_20.values[base],n.W_50.values[base],n.s_inc.values[base]); print('   W20 rule',b); rec('x7 W20',make(n,base,w='W_20',p0=b[0],p1=b[1]))
    q=(n.snr>=30).values; rec('x8 S/N>=30',make(n,base&q,nn&q))
    q=(n.mt>10.25).values; rec('x9 above 10.25',make(n,base&q)); rec('x10 below 10.25',make(n,base&~q))
    rec('x11 lean not applied',make(n,base),dict(uselean=0))
    n['mgs']=n.mg+np.log10(np.clip(n.S_sum,1,None)/n.S_bf); mts=np.log10(10**n.ms+10**n.mgs); rec('x12 direct sum flux',make(n,nn&(mts>9).values&(mts<11.5).values,mg='mgs'))
    q=((n.s_gr<.65)&~n.s_morphtype.astype(str).str.match(r'^\s*(E|S0|L)')).values; rec('x13 red and early out',make(n,base&q,nn&q))
    q=(n.s_gr<.65).values; rec('x13b colour cut alone',make(n,base&q,nn&q))
    rec('x14 star-mass error .20',make(n,base),dict(ems=.20))
    n['Wt']=np.sqrt(np.clip(n.W_50**2-(2.355*10)**2,100,None)); b=refit(n.Wt.values[base],n.W_50.values[base],n.s_inc.values[base]); print('   turb rule',b)
    rec('x15 turbulence, rule refitted',make(n,base,w='Wt',p0=b[0],p1=b[1])); rec('x15b turbulence, rule kept',make(n,base,w='Wt'))
    json.dump(R,open('variants.json','w'),indent=1)
