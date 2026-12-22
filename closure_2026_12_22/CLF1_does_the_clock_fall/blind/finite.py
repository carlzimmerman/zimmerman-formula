"""All orders in the outside pull, both signs of z, L=0.9 and L=1, q=1, h=0.2."""
from family import *; import time
q,h=1.,.2; Rs=np.array([0,1,2,3,5,8.]); t0=time.time(); BOX=2e4
z=edges_sinh(1.2*h,BOX,75); m=Mesh(edges_sinh(3.,BOX,75),np.r_[-z[:0:-1],z])
r=np.hypot(m.RR,m.ZZ); a=phi_sph(q,r,Mdisc,True); b=phi_sph(q,r,Mdisc,False); mid=lambda R:0
import sys
for L in [float(sys.argv[1])]:
    e=1-L; lin=Fam(q,h,L); Zl=lin.bend(); print('L',L,'linear dev/Y',np.round(lin.dev(Rs),4),flush=True)
    for tag,g in [('g=0.02',.02),('g=0.002',.002)]+([('Y=0.02',None)] if L==1 else []):
        if g is None: Y=.02; g=float(g_of(np.array(Y),e))
        gN=g*g/(1+g); Y=e*g+L*gN
        for sg in [0,1]:
            Zq=Zl(np.minimum(m.R,11.999).ravel()).reshape(m.R.shape)*Y*sg if sg else 0*m.R
            K=1/(4*PI*h); rho=K*np.exp(-m.R)*sech2((m.z-Zq)/h)
            pN,_=solve_bg(m,q,rho,a-gN*m.ZZ,True)
            # start and edge value: isolated psi inside, uniform outside; the edge field is the outside pull's
            gi=(b-a); rc=np.sqrt(q)/g; edge=gi/(1+r/rc)-(g-gN)*m.ZZ
            psi,it,n=solve_psi(m,pN,edge,L)
            f=-(m.grad(pN)[1]+m.grad(psi)[1]); W=m.w*rho; mean=(W*f).sum()/W.sum()
            p=[]
            for R in Rs:
                Zr=float(Zl(np.array([min(R,11.999)]))[0])*Y*sg
                w=lambda zz,Zr=Zr:sech2((zz-Zr)/h); p.append(-(m.colz(pN,R,w)+m.colz(psi,R,w)))
            print(' ',tag,'Y %.6f'%Y,'bent by linear Z' if sg else 'flat','it',it,'res %.0e'%n,'mass %.5f mean/g %.5f'%(W.sum(),mean/g),'(ring-mean)/Y',np.round((np.array(p)-mean)/Y,4),flush=True)
print('time',time.time()-t0)
