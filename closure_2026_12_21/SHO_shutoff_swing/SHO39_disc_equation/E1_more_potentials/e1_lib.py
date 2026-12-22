"""E1: three-potential members (class of arXiv:2305.19986) that share the round law nu = 1/2 + sqrt(1/4+1/y).
psi Newton; chi: lap chi = div(beta grad psi); phi: lap phi = div V, V = nu a - sig J u, a = grad psi, u = grad chi - beta a, J = d(beta a)/da.
From F = Q(a) + sig |b - beta(a) a|^2. u = 0 for every round body and for the Kuzmin disc. Response of phi to a short wave at angle th to the field:
T = nu sin^2 + (nu a)' cos^2 + sig (a beta')^2 sin^2 cos^2. beta = sqrt(K) a^(p-1) (1+a)^(-q), a in units of a0; p = 3/4 is the scale-invariant one."""
import os,sys
H=os.path.dirname(os.path.abspath(__file__)); L=os.path.dirname(H); sys.path[:0]=[L,os.path.join(L,"..","SHO23_disc_field_kappa")]
import numpy as np, sho23_solver as S
A0=9.3603e-11/S.ACC
def faces(g,P):
    """both components of grad P on radial faces (r,t) and on angular faces (r,t); same stencil as sho23_solver.Grid.grads"""
    d=np.empty((g.nr,g.nt)); d[:-1]=np.diff(P,axis=0)/g.dx; d[-1]=-2*P[-1]/g.dx; fr=d/g.rf[1:,None]; ft=np.diff(P,axis=1)/g.dtc/g.rc[:,None]
    T=np.zeros((g.nr,g.nt+1)); T[:,1:-1]=ft; tc=(T[:,1:]+T[:,:-1])/2; tr=np.empty_like(tc); tr[:-1]=(tc[:-1]+tc[1:])/2; tr[-1]=tc[-1]
    F=np.zeros((g.nr+1,g.nt)); F[1:]=fr; rc=(F[1:]+F[:-1])/2; rt=(rc[:,1:]+rc[:,:-1])/2
    return (fr,tr),(rt,ft)
def beta(p,q): return lambda a:a**(p-1)*(1+a)**(-q), lambda a:a**(p-1)*(1+a)**(-q)*(p-1-q*a/(1+a))      # beta and a beta', for K = 1
def extra(g,PN,a0,bf):
    """potential of the extra term for sig K = 1; the field of phi is linear in sig K"""
    b,ab=bf; s=PN/a0; A=[tuple(np.asarray(c) for c in f) for f in faces(g,s)]; m=[np.maximum(np.hypot(*f),1e-12) for f in A]
    chi=g.lu.solve(g.op(b(m[0]),b(m[1]))@s.ravel()).reshape(s.shape); X=faces(g,chi); c1=[]; c2=[]
    for f,x,a in zip(A,X,m):
        be=b(a); du=f[0]*(x[0]-be*f[0])+f[1]*(x[1]-be*f[1]); c1.append(be**2-ab(a)*du/a**2); c2.append(-be)
    return a0*g.lu.solve(g.op(*c1)@s.ravel()+g.op(*c2)@chi.ravel()).reshape(s.shape)
def member(sK,p=.75,q=.75):
    """equation for s39_try.tables: sK = sig K"""
    bf=beta(p,q)
    def eq(g,M,a0): PN=g.newton(M); return g.qumond(M,a0)+sK*extra(g,PN,a0,bf)
    return eq
def Tmin(sK,p,q):
    """smallest response over field strength and angle"""
    a=np.logspace(-6,6,1201)[:,None]; c=np.linspace(0,1,401)[None]; nu=S.nu_s(a); dn=.5+(a+2)/(2*np.sqrt(a*a+4*a)); return float((nu*(1-c)+dn*c+sK*beta(p,q)[1](a)**2*c*(1-c)).min()/1), float(((nu*(1-c)+dn*c+sK*beta(p,q)[1](a)**2*c*(1-c))/nu).min())
