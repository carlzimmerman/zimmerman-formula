# mass steps cut again by gas share (three groups in each step): which forecast keeps level?
from model import *
def regroup(r,v,ng=3,mn=20):
    idx=[]; 
    for i in r.idx:
        q=np.argsort(v[i]); 
        for part in np.array_split(i[q],ng):
            if len(part)>=mn: idx.append(part)
    r.idx=idx; r.nb=np.array([len(i) for i in idx]); r.bins=list(range(len(idx))); r.cen=np.array([np.median(r.lmb[i]) for i in idx])
def chi(r,k,extra=()):
    S=r.S[k]; D=np.vstack([S['D'],S['W']]+[e[0] for e in extra]); n=len(S['D']); P=np.zeros((len(D),len(D))); P[:n,:n]=np.diag(r.prior(k)); P[n:n+2,n:n+2]=r.wcov
    for j,e in enumerate(extra): P[n+2+j,n+2+j]=e[1]**2
    C=np.diag(S['se']**2+S['fl']**2)+D.T@P@D; so=np.linalg.solve(C,S['m']); return float(S['m']@so),P@D@so
if __name__=='__main__':
    for ed in ('2d',None):
      for lab in ('gas share','colour'):
        for rd in ('logmean','meanlog'):
            r=Run(rd,dict(edd=ed)); v=(r.lmhi-r.lms) if lab=='gas share' else r.x.gr.values
            regroup(r,v); r.S={k:r.setup(k) for k in r.models}; c={k:chi(r,k)[0] for k in r.models}
            col=[r.f(k)*0 for k in r.models[:1]]
            print(f"averaging {ed}, {lab}, {rd}, {len(r.idx)} groups:",' '.join(f"{k[0]}{'_'+k[1][:3] if k[1] else ''} {v:.0f}" for k,v in c.items()))
            if rd=='logmean':
                for k in (('law','canonical'),('lensing',None),('count',None)):
                    # free colour term of star mass-to-light and free gas-mass error growing with nothing else
                    e=0.02; ls=r.lms.copy(); cc=np.clip(r.x.gr.values-0.6,-0.4,0.5); r.lms=ls+e*cc; up=r.f(k); r.lms=ls-e*cc; dn=r.f(k); r.lms=ls; d=r.med((up-dn)/(2*e)); x,a=chi(r,k,[(d,3.0)]); print('    with free colour term in star mass:',k[0],f'chi2 {x:.0f} colour term {a[-1]:+.2f} dex per mag, star scale {a[0]:+.3f} drift {a[1]:+.3f} gas {a[2]:+.3f} dist {a[3]:+.3f}')
