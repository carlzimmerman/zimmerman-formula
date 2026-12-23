"""S4 out of round: div F(grad xi) = -rho (4 pi G = 1, a0 = 1), F(e) = e/(1+|e|), xi = 0 on the walls of a box, on a grid of m^3; energy U = Int w(|D|), w(s) = -s - ln(1-s). Damped Newton on the convex dual  J(xi) = Int w*(|grad xi|) - Int rho xi,  w*(e) = e - ln(1+e)."""
import warnings;warnings.filterwarnings("ignore")
import numpy as np,scipy.sparse as sp,scipy.sparse.linalg as sl
m=26;h=1./m;N=(m-1)**3;d=sp.diags([np.ones(m-1),-np.ones(m-1)],[0,-1],shape=(m,m-1))/h;I=sp.identity(m-1);avg=None
Gx,Gy,Gz=sp.kron(sp.kron(d,I),I).tocsr(),sp.kron(sp.kron(I,d),I).tocsr(),sp.kron(sp.kron(I,I),d).tocsr()
# gradients brought to cell corners: each cell of the box uses the mean of its four edges in each direction
t=sp.diags([np.ones(m-1),np.ones(m-1)],[0,-1],shape=(m,m-1))/2;C=[sp.kron(sp.kron(*p[:2]),p[2]).tocsr() for p in((d,t,t),(t,d,t),(t,t,d))];V=h**3;x=(np.arange(1,m))*h;X,Y,Z=np.meshgrid(x,x,x,indexing="ij")
def solve(rho):
    xi=np.zeros(N);b=rho.ravel()*V;J=lambda z:(lambda e:(e-np.log1p(e)).sum()*V-b@z)(np.sqrt(sum((c@z)**2 for c in C)))
    for it in range(60):
        g=[c@xi for c in C];e=np.sqrt(sum(q*q for q in g));mu=1/(1+e);r=b-sum(c.T@(mu*q) for c,q in zip(C,g))*V
        if abs(r).sum()<1e-9*b.sum():break
        A=sum(c.T@sp.diags(mu)@c for c in C)*V;w=1/((1+e)**2*np.maximum(e,1e-12));op=sl.LinearOperator((N,N),lambda z:(lambda p:sum(c.T@(mu*pi-w*qi*sum(q2*p2 for q2,p2 in zip(g,p))) for c,pi,qi in zip(C,p,g))*V+1e-9*V*z)([c@z for c in C]));dg=A.diagonal();s,_=sl.cg(op,r,rtol=1e-6,maxiter=2000,M=sl.LinearOperator((N,N),lambda z:z/dg));k=1.;J0=J(xi)
        while J(xi+k*s)>J0+1e-15 and k>1e-6:k/=2
        xi=xi+k*s
    g=[c@xi for c in C];e=np.sqrt(sum(q*q for q in g));D=e/(1+e);return float((-D-np.log(1-D)).sum()*V),xi.reshape(X.shape),float(D.max()),float(abs(r).sum()/b.sum())
rng=np.random.default_rng(1);out=[]
def blob(q,c,s,ax):return (lambda u:q*u/(u.sum()*V))(np.exp(-.5*(((X-c[0])/(s*ax[0]))**2+((Y-c[1])/(s*ax[1]))**2+((Z-c[2])/(s*ax[2]))**2)))
for k in range(8):
    p=[(rng.uniform(.03,.35),rng.uniform(.3,.7,3),rng.uniform(.08,.15),rng.uniform(.5,1.6,3)) for _ in range(2)];r1,r2=blob(*p[0]),blob(*p[1]);U1,x1,_,e1=solve(r1);U2,x2,_,e2=solve(r2);U,x,Dm,e3=solve(r1+r2);t=1e-2;Um,_,_,_=solve(r1+(1-t)*r2);Up,_,_,_=solve(r1+(1+t)*r2);sm,_,_,_=solve((r1+r2)/10);mv=(Up-Um)/(2*t)/(V*(r2*x).sum())
    print(f"pair {k}: U1+U2 {U1+U2:.4e} U12 {U:.4e} ratio {U/(U1+U2):.3f} | largest D/a0 {Dm:.2f} | xi12 >= xi1, xi2 everywhere: {bool((x-x1).min()>-1e-9 and (x-x2).min()>-1e-9)} | dU over Int rho2 xi {mv:.4f} | ten equal clocks 10 U(rho/10)/U {10*sm/U:.3f} | residuals {max(e1,e2,e3):.0e}",flush=True)
