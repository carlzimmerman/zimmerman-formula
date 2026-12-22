"""WFI3 second program, attack (f) continued: how much does x depend on a covariance known from 27 cells only?"""
from sp_attack_common import *
si=load_simba(C); B=pickle.load(open(C+'/bs.pkl','rb')); BX=pickle.load(open(C+'/boxes.pkl','rb')); d=Lf-v[:18]; iu=np.arange(18)
def blockdiag(M,b=((0,9),(9,18))):
    o=np.zeros_like(M)
    for a,c in b: o[a:c,a:c]=M[a:c,a:c]
    return o
def smooth(Cx,Cr):    # errors of Cx, correlations of Cr
    s=np.sqrt(np.diag(Cx)); t=np.sqrt(np.diag(Cr)); return Cr/np.outer(t,t)*np.outer(s,s)
for lab,sc in (('g-r',-si.gr),('star formation',si.ssfr)):
    L=colour(B,sc); T=[tab_of(b,l,2.) for b,l in zip(B,L)]; S=three(T)[0][:18]+corr
    Q={nc:cov(cell_draws(si,T,400,31,nc)[:,:18])[0] for nc in (3,4,6)}; Qh=cov(host_draws(T,400,31)[:,:18])[0]
    XX=BX['light halos'][1]; Cbx=np.cov(XX.T)
    print('\n==',lab)
    for nm,Cb in (('27 cells as they come',Q[3]),('64 cells',Q[4]),('216 cells',Q[6]),('galaxies redrawn',Qh),('27 cells: errors only, no correlations',np.diag(np.diag(Q[3]))),('27 cells: errors, correlations of galaxies redrawn',smooth(Q[3],Qh)),('27 cells: speeds and places not mixed',blockdiag(Q[3])),('half shrunk to the diagonal',.5*Q[3]+.5*np.diag(np.diag(Q[3]))),('scatter of 27 boxes of the first simulation, errors only',np.diag(np.diag(Cbx))),('the same, correlations of galaxies redrawn',smooth(Cbx,Qh))):
        Ct=Cs+Cb; x,e=xfit(S-v[:18],d,Ct); a,ae=xfit((S-v[:18])[:9],d[:9],Ct[:9,:9]); p,pe=xfit((S-v[:18])[9:],d[9:],Ct[9:,9:]); 
        print('  %-60s x %.2f +- %.2f %-12s speeds %.2f +- %.2f places %.2f +- %.2f | chance sky %.3f line %.3f'%(nm,x,e,word(x,e),a,ae,p,pe,chi(S-v[:18],Ct)[1],chi(S-Lf,Cb+Cu)[1]))
    # true scatter of x when each covariance recipe is used on the 27 boxes of the first simulation: fixed smooth covariance
    Ct=Cs+smooth(Cbx,Qh); xb=[xfit(q-v[:18],d,Ct)[0] for q in XX]; x,e=xfit(S-v[:18],d,Ct); print('  one smooth covariance for all: boxes of the first simulation x mean %.2f scatter %.2f (box part only); Simba %.2f; boxes at or below it %d of 27'%(np.mean(xb),np.std(xb,ddof=1),x,(np.array(xb)<=x).sum()))
    sky_part=np.sqrt((lambda i:i@Cs@i)(np.linalg.solve(Ct,d)/(d@np.linalg.solve(Ct,d)))); print('  error of x: sky part %.2f, box part %.2f, together %.2f'%(sky_part,np.std(xb,ddof=1),np.hypot(sky_part,np.std(xb,ddof=1))))
    for nm,sl in (('speed',slice(0,9)),('place',slice(9,18))):
        w=np.linalg.solve(Cs[sl,sl],np.ones(9)); w/=w.sum(); mb=XX[:,sl]@w; print('  mean %s offset (weights of the sky): sky %+.3f +- %.3f | Simba %+.3f | first simulation %+.3f, boxes of 147 Mpc scatter %.3f | Simba less sky %.1f sigma, less first simulation %.1f sigma'%(nm,v[:18][sl]@w,np.sqrt(w@Cs[sl,sl]@w),S[sl]@w,Lf[sl]@w,mb.std(ddof=1),(S[sl]@w-v[:18][sl]@w)/np.hypot(mb.std(ddof=1),np.sqrt(w@Cs[sl,sl]@w)),(S[sl]@w-Lf[sl]@w)/mb.std(ddof=1)))
