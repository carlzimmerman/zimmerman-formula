"""Part 2: this review's solver beside the lane's solver (imported read only): Q2 and sphere-averaged one-body boost, sqrt(<g>/g_N)."""
import sys,os; sys.dont_write_bytecode=True
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","NWT6_three_potentials"))
import blind_solver as b, nwt6_lib as L, numpy as np
g=L.Grid(nr=1000,nth=96,lmax=40)
for ft,C in (("canonical",1.03),("alt",1.15)):
    for x in L.FIELDS:
        a0=L.A0[ft]; rM=(b.GM/a0)**.5; n=b.newt(x*1e-10/a0,b.nu_simple); o=b.run(n,b.nu_simple,b.lor()); s=L.solve(g,L.FORMB,n,L.Beta(C,5.,1.,2.,1)); av=g.w@s["Br"]/2
        k=[2,5,10,20]; R=np.log(np.array(k)*1e3*b.AU/rM); me=np.interp(R,np.log(o[0]),(o[3]+C*C*o[4])*o[0]**2)**.5; la=np.interp(R,np.log(g.r),av)**.5
        print(ft,x,"Q2 mine %+.3e lane %+.3e (lane's sign is opposite) | boost at 2 5 10 20 kau mine"%(-3*a0/rM*(o[1]+C*C*o[2]),L.q2_si(g,s,ft)[0]),np.round(me,4),"lane",np.round(la,4))
m=lambda s:np.linalg.eigvalsh(np.array([[0,1,0],[1,-1.5,.4],[0,.4,-s]])); print("eigenvalues of 2xy - F2 (a healthy attractive scalar is +): sigma +1",m(1).round(3),"sigma -1",m(-1).round(3),"(sample p 1.5, u -0.4)")
