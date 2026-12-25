"""Question 1, 2: full patch (metric, clock, y, P, two dusts, slow falling kept). Hand rule for the new action:
al = 2 (a0/k)^2 E^2 s^2/(E' s^2 + (E/D) c^2);  w2/k2 = lam(2-al)/(al(2+3lam)) + [c^2 + (D E'/E) s^2]  (second term: the push's own cost of tilt)."""
import sys
from s1_modes import *
s=lambda x:mp.nstr(mp.chop(x,tol=abs(x)*mp.mpf(10)**-9),6)
def rule(p,k,E):
    E=mp.mpf(str(E)); D=p['D']; Dp=(1/(1+E)**2 if E>D0/(1-D0) else 0)+eps; s2,c2=p['sn']**2,p['cs']**2
    al=2*(a0*E/k)**2*s2/(s2/Dp+E/D*c2); return p['lam']*(2-al)/(al*(2+3*p['lam'])),c2+D/(E*Dp)*s2,al
def P(E,th,**kw):
    p=params(E=E,th=th,**kw); Em=mp.mpf(str(E))
    if 0<Em<D0/(1-D0):      # below the kink: D' = eps (the borrowed W2 and W0 hold above it only)
        p['W2']=4*mp.pi*G/eps; p['W0']=a0**2/(4*mp.pi*G)*eps*Em**2/2
        p['Lam']=8*mp.pi*G*(-p['W0']-p['rc']-p['rs']); v=[p[q] for q in names[:15]]+[mp.mpf(0)]*9
        for q in QN: p[q]=mp.mpf(BGF[q](*v))
    return p
if __name__=='__main__':
    part=sys.argv[1]; k=lambda L:2*mp.pi/(mp.mpf(L)*kpc)
    if part=='count':
        for lam in ('1e-3','1e-9',0):
            for E in (0,'0.3',10):
                for th in (0,1,45,89,90):
                    p=P(E,th,lam=lam); K=k(10)
                    try:
                        d,lo,r,M=modes('A',p,K); big=[s((x/K)**2) for x in r[::2][:3]]; slow=[s((x*c)**2) for x in r[::2][3:]]
                        print(f'lam {lam} E {E} angle {th}: degree {d} = {d//2} motions; w2/k2 {big}; slower, w2 in s^-2 {slow}',flush=True)
                    except Exception as e: print(f'lam {lam} E {E} angle {th}: determinant zero for every w ({type(e).__name__})',flush=True)
    else:
        K0=[('0.3',10,45),('0.3',10,80),(10,1,45)]
        if part=='main': todo=[(l,)+x for l in ('1e-3','1e-9') for x in K0+[('0.3',10,1),('0.3',10,5),('0.3',100,45),('0.0805',10,45),(1,10,45),(100,10,45),(100,100,5)]]
        for lam,E,L,th in todo:
            K=k(L); p=P(E,th,lam=lam); r1,r2,al=rule(p,K,E); out=[]
            for g in 'AB':
                b=series(g,p,K,nmax=5); out.append(-b[4]/b[2]/K**2)
            d,lo,r,M=modes('A',p,K); q=modesign('A',M,r[0]); sg=signature(kinetic('A',M)[0])
            w2=mp.re(out[0]); print(f'lam {lam} E {E} L {L} kpc angle {th}: w2/k2 A {s(out[0])} B {s(out[1])} det {s((r[0]/K)**2)} | rule {s(r1)} + {s(r2)} al {s(al)} | period yr {s(2*mp.pi/(mp.sqrt(abs(w2))*K*c)/yr)} | kinetic sign of it {"+" if q[0]>0 else "-"}, all {sg}',flush=True)
