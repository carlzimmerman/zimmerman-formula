import sympy as sp, numpy as np, runpy, io, contextlib
s,q=sp.symbols('s q',positive=True)
# series by hand-built Taylor polynomials (no reliance on series() of a quotient of exponentials)
n=9; sh=sum(s**(2*j+1)/sp.factorial(2*j+1) for j in range(n)); ch=sum(s**(2*j)/sp.factorial(2*j) for j in range(n))
D_=sp.expand((s*ch-sh)/s**3); Nn=sp.expand(sh/s)          # s^2/(s coth s-1) = N/D
F=9/(6+s**2+Nn/D_); F=sp.cancel(sp.together(F))
ser=sp.series(F,s,0,7).removeO(); print('weak F(s)=',ser); print('weak F(q)=',sp.expand(ser.subs(s,sp.sqrt(6*q))))
f=lambda v:9/(6+v*v+v*v/(v/np.tanh(v)-1))
print('numeric (1-F)/s^2 at s=.05,.1:',(1-f(.05))/.0025,(1-f(.1))/.01,' 2/15=',2/15)
import warnings; warnings.filterwarnings('ignore')
with contextlib.redirect_stdout(io.StringIO()): M=runpy.run_path(__file__.replace('c_fix','b_numeric'))
sig,fem,one,closed=M['sig'],M['fem'],M['one'],M['closed']
# independent strong-coupling route: Chebyshev collocation of the 1st-order system on two panels
def cheb(q,sg,n=90,panels=(0,.12,.35,.7,1.)):
    k=np.arange(n+1); xc=-np.cos(np.pi*k/n); c=np.r_[2,np.ones(n-1),2]*(-1.)**k
    X=np.tile(xc,(n+1,1)).T; DX=X-X.T; Dm=np.outer(c,1/c)/(DX+np.eye(n+1)); Dm-=np.diag(Dm.sum(1))
    P=len(panels)-1; m=n+1; Nt=4*m*P+2; A=np.zeros((Nt,Nt)); b=np.zeros(Nt); row=0
    I=np.eye(m); ix=lambda p,v: slice(4*m*p+v*m,4*m*p+(v+1)*m)
    # unknowns y=(F=f/r, fp, G=g/r, P)
    for p in range(P):
        L=(panels[p+1]-panels[p])/2; r=panels[p]+L*(xc+1); dD=Dm/L; k2=6*q*sg(r)
        R=np.diag(r); K=np.diag(k2)
        E=[ {0:R@dD+I,1:-I},                              # (rF)'=fp
            {1:R@dD+2*I,0:-2*I,2:-R@R},                   # r fp' = r^2 G -2fp+2F
            {2:R@dD+I,3:-I,1:-K},                          # (rG)' = P - k^2(1-fp)
            {3:R@dD+2*I,2:-2*I,0:2*K} ]                   # r P' = -2P+2G+2k^2(1-F)
        S=[0*r,0*r,-k2,2*k2]
        for e in range(4):
            for j in range(m):
                if j==0 and p>0: continue                 # replaced by continuity
                for v,Mx in E[e].items(): A[row,ix(p,v)]=Mx[j]
                b[row]=S[e][j]; row+=1
        if p>0:
            for v in range(4):
                A[row,4*m*(p-1)+v*m+m-1]=1; A[row,4*m*p+v*m]=-1; row+=1
    # at r=0 the rows are regularity conditions; two are dependent: replace by exterior matching (least squares)
    C,B=Nt-2,Nt-1; ext=np.zeros((4,Nt)); 
    for v,(cc,bb) in enumerate([(1,1),(0,-2),(-2,0),(4,0)]):
        ext[v,4*m*(P-1)+v*m+m-1]=1; ext[v,C]=-cc; ext[v,B]=-bb
    AA=np.vstack([A[:row],ext]); bb_=np.r_[b[:row],np.zeros(4)]
    sc=np.abs(AA).max(1); y,res,rk,sv=np.linalg.lstsq(AA/sc[:,None],bb_/sc,rcond=1e-15)
    return y[C]/q, np.abs(AA/sc[:,None]@y-bb_/sc).max()
print('uniform q=100: closed %.8f cheb %.8f (max resid %.1e)'%((closed(100),)+cheb(100,one)))
print('n=3:   q      cheb      resid     FEM400    FEM800    q*FEM800')
for qq in (.1,1,3,10,21.2,30,100,300,1000):
    c_,rs=cheb(qq,sig); a,b_=fem(qq,sig,400),fem(qq,sig,800); print('%8.3g %.7f %.1e %.7f %.7f %.4f'%(qq,c_,rs,a,b_,qq*b_))
