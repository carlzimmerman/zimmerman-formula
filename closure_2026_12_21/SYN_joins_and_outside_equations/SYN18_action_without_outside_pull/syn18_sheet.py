"""SYN18 after the rows (post hoc, information): is the strong vertical pull a matter of the filter, or of having no outside pull at all?
Deep in the law (extra ~ sqrt(pull x a0)) every filter is normalised on a point mass; how much extra does it then give above a wide flat sheet, compared with sqrt(2 pi G Sigma a0)?
Near a galaxy's plane, and far smaller than its radius, a law blind to a uniform pull sees just such a sheet. -> syn18_sheet.out"""
import sys,numpy as np; sys.dont_write_bytecode=True
from syn18_point import HERE
O=open(HERE+"/syn18_sheet.out","w")
def P(*x): print(*x,flush=True); print(*x,file=O,flush=True)
k=np.exp(np.linspace(np.log(2e-3),np.log(40),900)); dk=np.log(k[1]/k[0]); s=np.concatenate([np.geomspace(2e-3,2,350),np.arange(2.03,60,.03)]); ws=np.gradient(s); u=np.exp(np.arange(-4.5,4.51,.1))
j=lambda x:np.where(x<3e-2,x/3*(1-x*x/10),(np.sin(x)/np.maximum(x,1e-9)-np.cos(x))/np.maximum(x,1e-9))
JS=j(np.outer(k,s)); JU=j(np.outer(u,k)); SS=np.sin(np.outer(k,s)); SU=np.sin(np.outer(u,k)); taper=np.exp(-(s/45)**8)
def consts(w,q=.5):
    w=w/np.sqrt((w*w).sum()*dk); pw=lambda g:np.sign(g)*abs(g)**(1-q)
    gp=2/np.pi*(JS.T@(k**3*w*dk*(1/k)))                    # point mass, field 1/s^2: its transform is 1/k
    V=pw(gp)*taper; H=2/np.pi*(JU*(k**3*w*dk))@(JS@(s*s*ws*V)); cp=(u**(2*(1-q))*H).sum()*.1
    gs=2/np.pi*(SS.T@(w*dk)); V=pw(gs)*taper; H=2/np.pi*(SU*(k*w*dk))@(SS@(ws*V)); cs=(H).sum()*.1       # sheet, field +-1
    return cp,cs
F=[(f"(kl)^{p:g} exp(-(kl)^2/2)"+("  <- frozen" if p==2 else "  second filter" if p==4 else ""),k**p*np.exp(-k*k/2)) for p in (1,1.5,2,3,4,6)]+[(f"log-normal band, half-width {sg:g} in ln(kl)",np.exp(-np.log(k)**2/2/sg**2)) for sg in (.3,.6,1.,1.5)]
P("extra pull above a wide sheet over sqrt(2 pi G Sigma a0), filters normalised on a point mass (1 = the law that reads the pull at one point)")
for n,w in F:
    a,b=consts(w); c,d=consts(w,0.); ok=max(abs(c-1),abs(d-1))<.02; P(f"   {n:48s} "+(f"{b/a:6.3f}" if ok else "   -- ")+f"      check, no law (must be 1, 1): {c:.3f} {d:.3f}"+("" if ok else "  the grid is too short for this wide a band: no number"))
from scipy.integrate import quad
I=sum(quad(lambda R:quad(lambda h:np.sqrt(max(R*R-h*h,0))*(h-1),1-R,R,limit=200)[0]/R**4,a,b,limit=200)[0] for a,b in ((.5,2),(2,50),(50,np.inf)))
P(f"the sibling law on the mass inside balls of every size (BLW, energy ~ sum over balls of M^(3/2)/R^4), same normalisation: {1.5*2**-.5*abs(I):.4f} = pi/(2 sqrt 2)")
x=(66.4+3*2.2-36.9)/(83.9-36.9); P(f"what the Sun's vertical pull allows (canonical, lightest census row, 3 errors): at most {x:.2f} of a sheet's extra pull")
