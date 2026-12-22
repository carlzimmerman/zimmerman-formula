"""WFI3 second program, part 2: helpers for the attack rows. Run after part 1 is saved."""
from sp_sims import *
import sys
C=sys.argv[1]; F=lambda v:' '.join('%+.2f'%x for x in v)
sky,skt=pickle.load(open(C+'/sky_tabs.pkl','rb')); _p=pickle.load(open(C+'/part1.pkl','rb'))
v,D,Lf,Lt,corr,Cs,Cu=[_p[k] for k in ('v','D','Lf','Lt','corr','Cs','Cu')]; r=v[18:]; P1=_p['P']; ib=_p['ib']
W=lambda x,C:(np.linalg.solve(C,x).sum()/np.linalg.solve(C,np.ones(len(x))).sum(),np.linalg.solve(C,np.ones(len(x))).sum()**-.5)
def word(x,e):
    a,b=x-2*e,x+2*e
    return 'AS FIRST SIM' if a>0 and b>1 else 'FITS SKY' if b<1 and a<0 else 'BETWEEN' if a>0 and b<1 else 'CANNOT TELL'
def colour(B,sc,shares=None):
    out=[]
    for (n,*_),b in zip(SAMPLES,B):
        bl=np.zeros(len(b['m']),bool); use=np.where(b['m']>10.2)[0]; bl[use]=top_share(sc[use],b['m'][use],share_fn(sky[n]) if shares is None else shares[n]); out.append(bl)
    return out
def row(lab,s,B,labels,depth=2.,cr=None,mode=3,nd=150,line=None,vs=None,Csk=None,sel=None,quiet=False,own_ratio=False):
    cr=corr if cr is None else cr; vs=v if vs is None else vs; Csk=Cs if Csk is None else Csk; L=Lf if line is None else line
    T=[tab_of(b,l,depth,sel=None if sel is None else sel(b)) for b,l in zip(B,labels)]; V=three(T)[0]
    Q=host_draws(T,nd,31) if mode=='hosts' else cell_draws(s,T,nd,31,mode); Cb,n=cov(Q[:,:18]); S=V[:18]+cr; d=L-vs[:18]; Ct=Csk+Cb
    x,e=xfit(S-vs[:18],d,Ct); a,ae=xfit((S-vs[:18])[:9],d[:9],Ct[:9,:9]); b_,be=xfit((S-vs[:18])[9:],d[9:],Ct[9:,9:]); w1=W(S[:9],Csk[:9,:9]+Cb[:9,:9]); w2=W(S[9:],Csk[9:,9:]+Cb[9:,9:])
    ch=chi(S-vs[:18],Ct); cu=chi(S-L,Ct); rr=V[18:]
    if not quiet: print('%-58s x %.2f+-%.2f %-12s speeds %.2f+-%.2f places %.2f+-%.2f | mean y %+.3f p %+.3f | ln company %+.2f | chance: sky %.3f, line (sky errors added) %.3f'%(lab,x,e,word(x,e),a,ae,b_,be,w1[0],w2[0],np.nanmean(rr),ch[1],cu[1]),flush=True)
    return dict(x=x,e=e,S=S,V=V,Q=Q,Cb=Cb,T=T)
