"""R5: far away the straight line through x along k passes the centre at the impact parameter. R6: rays moving inward at r <= 3M, inside the horizon too. T4: the counterexample in whole numbers."""
import numpy as np
src=open('rays.py').read().split('stat={}')[0]; exec(src)
def go(x,k,L,stop=0.02):
    hit=lambda s,y:np.linalg.norm(y[1:4])-stop*M; hit.terminal=True
    return solve_ivp(rhs,(0,L),np.concatenate([x,k]),rtol=1e-10,atol=1e-11,events=hit,method='DOP853')
miss=lambda x,k:np.linalg.norm(np.cross(x[1:],k[1:]))/np.linalg.norm(k[1:])
w=[]
for _ in range(12):
    b=rng.uniform(0,3)*bc; st=None
    while st is None: st=start(3*M+10**rng.uniform(-1,1.5),b)
    E=quant(*st)[0]; e=[]
    for L in (1e3,1e5): f=go(*st,-L/E); e.append(abs(miss(f.y[:4,-1],f.y[4:,-1])-b)/(1+b))
    w.append(e)
w=np.array(w); print('R5: miss against impact, relative, at 1e3 and 1e5 M back:',w.max(0))
ok=n=neg=0
while n<60:
    r0=rng.uniform(0.3,3.0)*M; v=np.sqrt(2*M/r0); d=rng.normal(size=3); d/=np.linalg.norm(d); e1=rng.normal(size=3); e1/=np.linalg.norm(e1); kT=np.exp(rng.normal()); p=kT*d; x=np.concatenate([[0.],r0*e1]); k=np.concatenate([[kT],p-N(x)[1:]*kT])
    if x[1:]@k[1:]>=-1e-3*r0*kT: continue
    n+=1; E,J2,nul,r,rd=quant(x,k); neg+=E<0; f=go(x,k,500/kT); rr=np.linalg.norm(f.y[1:4],axis=0); ok+=len(f.t_events[0])>0 and (np.diff(rr)<0).all()
print('R6: rays moving inward at r <= 3M:',n,'of which with negative energy',neg,'; fall to the centre, radius always decreasing:',ok)
M=81.0; x=np.array([0,200.,0,0]); k=np.array([5,-.5,3,0]); E,J2,nul,r,rd=quant(x,k); print('T4: M=81, x=(0,200,0,0), k=(5,-1/2,3,0): null',nul,'E',E,'b',np.sqrt(J2)/E,'3 sqrt3 M',3*np.sqrt(3)*M,'r/M',r/M,'inward',rd<0)
f=go(x,k,5e4,0.05); rr=np.linalg.norm(f.y[1:4],axis=0); print('    falls in:',len(f.t_events[0])>0,'radius always decreasing',(np.diff(rr)<0).all())
