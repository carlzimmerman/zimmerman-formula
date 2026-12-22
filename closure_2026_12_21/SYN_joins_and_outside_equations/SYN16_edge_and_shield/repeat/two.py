"""shell pulls against the exact two-body force at covering distances (deep law: exact; general law: none known)"""
import sys; sys.path.insert(0,sys.argv[1]); from pull import *
law=Law("canonical",screen=False); a0=law.a0
for M1,M2,r in ((1e10,1e10,.04),(1e10,1e11,.08),(1e10,1e11,.03),(3e9,1e12,.2),(1e11,1e10,.08)):
    R=np.array([law.h(np.array([[0,0,0],[0,0,r]]),[M1,M2],[M1,M2],np.random.default_rng(k),min(5e-4,.02*r),12.) for k in range(24)]); d,e=twobody(M1,M2,r,a0)
    print("%.0e %.0e r %.2f pull/a0 %.4f over exact(deep - half Newton) %.3f scatter %.3f; Newton part left out/a0 %.4f"%(M1,M2,r,R[:,2].mean()/a0,R[:,2].mean()/e,R[:,2].std()/e,GM*M2/r**2/a0))
