"""I1: read raw curves, both sides kept apart, build linear maps speed(nodes)->bins (beam, slit, points in the bin); own gradient field.
run: python3 -I i1_prep.py  (writes i1_data.npz)"""
import sys,os; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); os.chdir(H)
import numpy as np,pickle,csv
from i1_field import hankel,light,G
S=pickle.load(open('../cache/sample.pkl','rb'))
grp={r['name']:r for r in csv.DictReader(open('../SAMPLE.tsv'),delimiter='\t')}
X=np.linspace(.1,6,60); N0=np.r_[0,X]
gh,gw=np.polynomial.hermite_e.hermegauss(9); gw=gw/gw.sum()
def rowmap(rr,ct,wt):
    """rr radii (disc lengths), weights -> row over 61 nodes by linear interpolation"""
    out=np.zeros(61); t=np.clip(rr/.1,0,59.9999); i=t.astype(int); f=t-i
    np.add.at(out,i,wt*ct*(1-f)); np.add.at(out,i+1,wt*ct*f); return out
def beam(x0,rd,inc,fw):
    if fw<=0: return rowmap(np.array([x0/rd]),1.,np.array([1.]))
    s=fw/2.3548; u,v=np.meshgrid(x0+s*gh,s*gh,indexing='ij'); w=np.outer(gw,gw)
    r=np.sqrt(u*u+(v/np.cos(inc))**2)+1e-9; w=w*np.exp(-r/rd); w=w/w.sum()
    return rowmap((r/rd).ravel(),(u/r).ravel(),w.ravel())
def curve(n):
    a=np.genfromtxt(f'../raw/profiles/{n}_rc.prof',delimiter=',',skip_header=2); return a[np.isfinite(a).all(1)]
def build(fw=1.8,onesided=False):
    D=[]
    for g in S:
        n=g['n']; c=curve(n); rd=g['Rd']; inc=np.radians(g['inc']); x,v,e=c.T
        if np.mean(v[x>0])<np.mean(v[x<0]): v=-v
        k=1/np.sin(inc)/(1+g['z']); v=v*k; e=e*k; mx=min(x.max(),-x.min()); wd=max(2.,rd/4); rows=[]
        for sd in (1,-1):
            q=x*sd; edges=np.arange(2.,min(q.max() if onesided else mx,5.9*rd)+wd,wd)
            for b,(lo,hi) in enumerate(zip(edges[:-1],edges[1:])):
                m=(q>=lo)&(q<hi)&(q<=(1e9 if onesided else mx+1e-6))
                if not m.any(): continue
                q_=q[m]; W=np.mean([beam(t,rd,inc,fw) for t in q_],0); W0=np.mean([beam(t,rd,inc,0) for t in q_],0)
                neff=min(m.sum(),max(1.,(hi-lo)/1.8)) if m.sum()>1 else 1.
                rows.append((sd,b,q_.mean(),np.mean(v[m]*sd),np.sqrt(np.mean(e[m]**2)/neff),W,W0))
        if not onesided:   # bins with both sides only
            bs={r[1] for r in rows if r[0]==1}&{r[1] for r in rows if r[0]==-1}; rows=[r for r in rows if r[1] in bs]
        D.append(rows)
    return D
if __name__=='__main__':
    out={}
    gk=[]
    for i,g in enumerate(S):
        r,I,c=light(g); sig=I*10**(np.interp(r,g['r'],np.convolve(np.pad(g['m_g']-g['m_r'],3,'edge'),np.ones(7)/7,'valid')))*1e6
        w=np.gradient(r); M=(sig*r*w).sum(); h=.196*g['rd']**.633
        d=-np.log(10)*r/g['rd']; d=d-(sig*d*r*w).sum()/M
        a=hankel(r,sig,X*g['rd'],h,rb=g['rd']); b=hankel(r,sig*d,X*g['rd'],h,rb=g['rd']); gk.append(b/a)
        if i%200==0: print(i,(b/a)[[0,4,9,19,39,59]],flush=True)
    F={}
    for d in ['','_ball','_sphere','_flat03','_thick','_gaswide','_gastight']:
        z=[np.load(f"../cache/fields{d}/{g['n']}.npz") for g in S]
        F[d]={k:np.array([q[k] for q in z]) for k in ('gs','gt','gg','ms','mt','mg','T')}
    M=dict(n=[g['n'] for g in S],inc=np.array([g['inc'] for g in S]),rd=np.array([g['rd'] for g in S]),Rd=np.array([g['Rd'] for g in S]),
      sD=np.array([g['De']/g['D'] for g in S]),sH=np.array([g['sHI'] for g in S]),lock=np.array([g['group']=='locked' for g in S]),meas=np.array([g['meas'] for g in S]),ex=np.array([g['excess'] for g in S]),bar=[g['bar'] for g in S],survey=[g['survey'] for g in S])
    C={k:build(*k) for k in ((1.8,False),(3.,False),(1.2,False),(1.8,True))}
    pickle.dump((M,F,np.array(gk),C),open('i1_data.pkl','wb')); print('sD',np.percentile(M['sD'],[0,50,100]),'sH',np.unique(M['sH'])[:5],np.unique(M['sH'])[-5:])
    print('done')
