"""A27, before the freeze: light rays of the hole in the lanes' own Cartesian chart (T,x,y,z), M = 1, Lambda = 0, s = +1.
Metric as OPR2's cG: G^TT=-1, G^Ti=N_i, G^ij=delta-N_iN_j, N = sqrt(2M/r) x/r. Christoffels by the closed form cGam and, as a check, by differences.
Follows random rays forward and back and compares with what the theorem will say. Outside the repository."""
import numpy as np
from scipy.integrate import solve_ivp
M=1.0; rng=np.random.default_rng(27); bc=3*np.sqrt(3)*M
def N(x):
    r=np.sqrt(x[1]**2+x[2]**2+x[3]**2); n=np.zeros(4); n[1:]=np.sqrt(2*M/r)/r*x[1:]; return n
def low(x):
    n=N(x); g=np.eye(4); g[0,0]=-1+n@n; g[0,1:]=n[1:]; g[1:,0]=n[1:]; return g
def B(x):
    r=np.sqrt(x[1]**2+x[2]**2+x[3]**2); a=np.sqrt(2*M)*r**-1.5; ap=-1.5*np.sqrt(2*M)*r**-2.5; b=np.zeros((4,4))
    b[1:,1:]=a*np.eye(3)+ap/r*np.outer(x[1:],x[1:]); return b
e0=np.array([1.,0,0,0])
def cGam(x):
    n,b=N(x),B(x); nb=n@b; nbn=n@nb
    G=np.einsum('p,ij->pij',n-e0,b+np.outer(nb,e0)+np.outer(e0,nb)+nbn*np.outer(e0,e0))-np.einsum('p,ij->pij',nb,np.outer(e0,e0)); return G
def numGam(x,h=1e-5):
    d=np.array([(low(x+h*np.eye(4)[q])-low(x-h*np.eye(4)[q]))/(2*h) for q in range(4)]); gi=np.linalg.inv(low(x))
    return 0.5*np.einsum('ad,dbc->abc',gi,np.einsum('bdc->dbc',d)+np.einsum('cdb->dbc',d)-d)
x=np.array([0.3,1.2,-2.0,0.7]); print('closed form against differences:',np.abs(cGam(x)-numGam(x)).max())
def rhs(s,y): x,k=y[:4],y[4:]; return np.concatenate([k,-np.einsum('abc,b,c->a',cGam(x),k,k)])
def quant(x,k):
    g=low(x); p=g@k; E=-p[0]; J=np.cross(x[1:],p[1:]); r=np.linalg.norm(x[1:]); return E,J@J,k@g@k,r,x[1:]@k[1:]/r
def start(r0,b,kT=None):
    """a null, future, inward start at radius r0 with |J|/E = b, in a random plane"""
    e1=rng.normal(size=3); e1/=np.linalg.norm(e1); e2=np.cross(e1,rng.normal(size=3)); e2/=np.linalg.norm(e2); E=np.exp(rng.normal()); v=np.sqrt(2*M/r0); f=1-v*v
    h=1-f*b*b/r0**2
    if h<0: return None
    rp=-E*np.sqrt(h); kT_=(E*E+v*v*b*b*E*E/r0**2)/(E-v*rp); pr=rp+v*kT_; p=pr*e1+b*E/r0*e2; x=np.concatenate([[rng.normal()],r0*e1]); k=np.concatenate([[kT_],p-N(x)[1:]*kT_]); return x,k
stat={}
for name,bs in (('in',lambda:rng.uniform(0,0.999)*bc),('out',lambda:bc*(1+10**rng.uniform(-6,1.5))),('edge',lambda:bc),('radial',lambda:0.0)):
    n=0; bad=[]
    while n<60:
        r0=3*M+10**rng.uniform(-2,2); b=bs(); st=start(r0,b)
        if st is None: continue
        n+=1; x,k=st; y0=np.concatenate([x,k]); E,J2,nul,r,rd=quant(x,k); assert abs(nul)<1e-9*k[0]**2 and rd<=0 and abs(np.sqrt(J2)/E-b)<1e-7*(1+b)
        hit=lambda s,y:np.linalg.norm(y[1:4])-0.02*M; hit.terminal=True; far=lambda s,y:np.linalg.norm(y[1:4])-1e4*M; far.terminal=True; far.direction=1
        L=3e4*M/E; f=solve_ivp(rhs,(0,L if name!='edge' else 8*M/E+ (r0+30)/E),y0,rtol=1e-11,atol=1e-12,events=(hit,far),method='DOP853'); p=solve_ivp(rhs,(0,-L),y0,rtol=1e-10,atol=1e-11,events=(hit,far),method='DOP853')
        rf=np.linalg.norm(f.y[1:4],axis=0); rp=np.linalg.norm(p.y[1:4],axis=0); q=quant(f.y[:4,-1],f.y[4:,-1]); drift=max(abs(q[0]/E-1),abs(q[1]-J2)/(1+J2)); kt=f.y[4].min()
        fell=len(f.t_events[0])>0; esc=len(f.t_events[1])>0; past=len(p.t_events[1])>0
        ok={'in':fell and (np.diff(rf)<0).all(),'radial':fell and abs(f.t[-1]*E-(r0-0.02))<1e-6*(1+r0),'out':esc and rf.min()>3*M,'edge':(not fell) and (np.diff(rf)<1e-12).all() and rf[-1]<3.2*M}[name] and past and kt>0
        if not ok: bad.append((r0,b,fell,esc,past,rf.min(),kt,drift))
        stat.setdefault(name,[]).append(drift)
    print(name,n,'rays as foretold:',n-len(bad),'largest drift of E and J',f'{max(stat[name]):.1e}',bad[:3])
# the old clause: from between the horizon and 3M, inward
for r0 in (2.05,2.5,2.9,2.99):
    for b in (5.4,8.0,20.0):
        st=start(r0,b)
        if st is None: print('r0',r0,'b',b,'no such ray'); continue
        y0=np.concatenate(st); hit=lambda s,y:np.linalg.norm(y[1:4])-0.02; hit.terminal=True; f=solve_ivp(rhs,(0,100),y0,rtol=1e-11,atol=1e-12,events=hit,method='DOP853'); print('r0',r0,'b',b,'falls in:',len(f.t_events[0])>0)
