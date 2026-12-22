"""Blind check: colour and company at matched star mass; how pure is the photometric company flag."""
import json
from stacklib import *
def match(m,qa,qb,lo,hi,extra=None,step=0.05):
    """weights that give both samples the same histogram in mass (and in extra), target = smaller count per cell"""
    c=np.floor((np.nan_to_num(m)-lo)/step+1e-9).astype(int); 
    if extra is not None: c=c*1000+extra
    w=np.zeros(len(m)); u=np.unique(c[qa|qb])
    for k in u:
        a=qa&(c==k); b=qb&(c==k); na,nb=a.sum(),b.sum()
        if na and nb: t=min(na,nb); w[a]=t/na; w[b]=t/nb
    return w
res={}
def pair(name,s,m,qa,qb,lo,hi,la,lb,extra=None,**kw):
    r=(np.nan_to_num(m)>=lo)&(np.nan_to_num(m)<hi)&s.meas; qa=qa&r; qb=qb&r; w=match(m,qa,qb,lo,hi,extra)
    a=s.stack(qa&(w>0),w=w,m=m,**kw); b=s.stack(qb&(w>0),w=w,m=m,**kw); row=dict(name=name,na=a.n,nb=b.n,ma=a.mm,mb=b.mm,za=a.z,zb=b.z,dsa=a.ds[RING].tolist(),dsb=b.ds[RING].tolist(),ea=a.err[RING].tolist(),eb=b.err[RING].tolist())
    print('%s [%.1f,%.1f): %s n %d (eff %.0f) <m> %.3f z %.3f DS %s +- %s | %s n %d (eff %.0f) <m> %.3f z %.3f DS %s +- %s | p cross %.2g %.2g'%(name,lo,hi,la,a.n,a.wn,a.mm,a.z,np.round(a.ds[RING],1),np.round(a.err[RING],1),lb,b.n,b.wn,b.mm,b.z,np.round(b.ds[RING],1),np.round(b.err[RING],1),C2(a),C2(b)))
    for f in('can','alt'):
        k=f+'_1000'; A,B=a.A(k),b.A(k); na,nb=a.N(k),b.N(k)
        common=np.array_equal(a.ks,b.ks)
        if common: d=a.Ajack(k)-b.Ajack(k); n=len(d); e=np.sqrt((n-1)/n*np.sum((d-d.mean())**2))
        else: e=np.nan
        eq=np.hypot(A[1],B[1]); 
        # ratio of N from the two chi2 curves treated as independent
        g,ca=a.prof(k); _,cb=b.prof(k); sh=np.arange(-250,251); ch=[]
        for x in sh:
            i=np.arange(max(0,x),min(len(g),len(g)+x)); ch.append(np.min(ca[i]+cb[i-x]))
        ch=np.array(ch); i0=ch.argmin(); l,h=rng(sh*0.01,ch); sig0=np.sqrt(max(0,ch[250]-ch[i0]))
        row[f]=dict(Aa=A[0],eAa=A[1],Ab=B[0],eAb=B[1],dA=A[0]-B[0],e_jack=float(e),e_quad=float(eq),sig=(A[0]-B[0])/max(e if common else 0,eq),Na=na['N'],Na_r=[na['lo'],na['hi']],Nb=nb['N'],Nb_r=[nb['lo'],nb['hi']],ratioN=10**(sh[i0]*0.01),ratio_r=[10**l,10**h],sigN=sig0)
        v=row[f]; print('   %s A %s %.2f +- %.2f, %s %.2f +- %.2f, diff %.2f +- %.2f(jack) %.2f(quad) = %.1f sigma | N %.2f [%.2f,%.2f] vs %.2f [%.2f,%.2f], ratio %.2f [%.2f,%.2f] %.1f sigma'%(f,la,v['Aa'],v['eAa'],lb,v['Ab'],v['eAb'],v['dA'],e,eq,v['sig'],v['Na'],*v['Na_r'],v['Nb'],*v['Nb_r'],v['ratioN'],*v['ratio_r'],sig0))
    res[name+' %.1f-%.1f'%(lo,hi)]=row
from scipy.stats import chi2
def C2(s): return chi2.sf(s.chi_cross(),3)
if __name__=='__main__':
    W=Sample('W'); T=W.T; S=Sample('S'); Q=S.T
    ok=np.isfinite(T['med']); okS=np.isfinite(Q['med'])&(Q['md']>5); mid=(Q['med']+Q['md'])/2
    zb=lambda z:np.floor(z/0.05).astype(int)
    red=T['ur']>2.2; redS=Q['ur']>2.2
    print('--- COLOUR')
    pair('WIDE red/blue',W,T['med'],ok&red,ok&~red,10.6,11.3,'red','blue')
    pair('WIDE red/blue, also matched in z',W,T['med'],ok&red,ok&~red,10.6,11.3,'red','blue',extra=zb(T['z']))
    for a,b in((10.6,10.9),(10.9,11.1),(11.1,11.3)): pair('WIDE red/blue',W,T['med'],ok&red,ok&~red,a,b,'red','blue')
    pair('WIDE lost lenses (BEST) red/blue',W,T['mbest'],~ok&red,~ok&~red,10.6,11.3,'red','blue')
    for n,m in(('mid',mid),('KiDS mass',Q['med']),('LOGMSTAR',Q['md'])): pair('DESI red/blue, '+n,S,m,okS&redS,okS&~redS,10.6,11.3,'red','blue')
    pair('DESI red/blue, mid, also matched in z',S,mid,okS&redS,okS&~redS,10.6,11.3,'red','blue',extra=zb(Q['z']))
    q=ok&(T['med']>=11.3)&(T['med']<12.2)&W.meas; c=np.median(T['ur'][q]); print('median u-r above 11.3',c); pair('WIDE red/blue at median %.2f'%c,W,T['med'],ok&(T['ur']>c),ok&(T['ur']<=c),11.3,12.2,'red','blue')
    q=okS&(mid>=11.3)&S.meas; c=np.median(Q['ur'][q]); pair('DESI red/blue at median %.2f, mid'%c,S,mid,okS&(Q['ur']>c),okS&(Q['ur']<=c),11.3,12.2,'red','blue')
    print('--- COMPANY')
    b=ok&(T['r']<18.7); al=T['alone']
    for lo,hi in((10.6,11.3),(11.3,12.2)):
        r=b&W.meas&(np.nan_to_num(T['med'])>=lo)&(np.nan_to_num(T['med'])<hi); print('WIDE r<18.7 centrals',lo,r.sum(),'alone',(r&al).sum(),'fraction',(r&al).sum()/r.sum())
        pair('WIDE company/alone',W,T['med'],b&~al,b&al,lo,hi,'company','alone')
    pair('WIDE company/alone, also matched in z',W,T['med'],b&~al,b&al,10.6,11.3,'company','alone',extra=zb(T['z']))
    pair('WIDE company/alone, matched in z and colour',W,T['med'],b&~al,b&al,10.6,11.3,'company','alone',extra=zb(T['z'])*10+red)
    b=okS&(Q['r']<18.2); al=Q['alone']
    for lo,hi in((10.6,11.3),(11.3,12.2)):
        r=b&S.meas&(mid>=lo)&(mid<hi); print('DESI r<18.2 centrals',lo,r.sum(),'alone',(r&al).sum(),'fraction',(r&al).sum()/r.sum())
        for n,m in(('mid',mid),('KiDS mass',Q['med']),('LOGMSTAR',Q['md'])): pair('DESI company/alone '+n,S,m,b&~al,b&al,lo,hi,'company','alone')
    pair('DESI company/alone mid, also matched in z',S,mid,b&~al,b&al,10.6,11.3,'company','alone',extra=zb(Q['z']))
    pair('DESI company/alone mid, matched in z and colour',S,mid,b&~al,b&al,10.6,11.3,'company','alone',extra=zb(Q['z'])*10+redS)
    json.dump(res,open(HERE+'part2.json','w'),indent=1)
